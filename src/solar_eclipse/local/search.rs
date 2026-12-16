//! Taiyin's Meeus / local-probe / exact-contact search with horizon clipping.

use super::{
    complete_contacts, contact_geometry, contacts_from_station_track, days_from,
    fit_local_station_track, gast_at, geometry_with_models, horizon, refine_peak, seed_pair,
    shift_days, CorrectionSeries, LocalPeak, LocalSolarEclipse, Polynomial, Site,
};
use crate::apparent::ECLIPSE_TARGETS;
use crate::eclipse_search::{EclipseModels, EclipseWindow};
use crate::event_root::require_interval;
use crate::solar_eclipse::{meeus_filter, meeus_index, meeus_solar_seed};
use crate::{
    ApparentCorrections, EclipseSearchDirection, Ephemeris, Error, GeodeticObserver, JulianDate,
    LocalEclipseVisibility, LocalEclipseVisibilityOptions, LunarLimbModel, VisibilitySearchMode,
};

#[cfg(test)]
#[path = "peak_trial_tests.rs"]
mod peak_trial_tests;

#[derive(Clone, Copy, PartialEq, Eq)]
enum StationTrackMode {
    #[cfg_attr(not(test), allow(dead_code))]
    Exact,
    #[cfg_attr(not(test), allow(dead_code))]
    Peak,
    PeakAndContacts,
}

/// Which instant supplied the maximum magnitude visible at the site.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LocalSolarVisibleMaximum {
    AtGeometricMaximum,
    AtSunrise,
    AtSunset,
}

/// Geometric contacts clipped to the selected upper-limb visibility window.
/// A clipped contact is absent, not replaced with the time of sunrise or sunset.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VisibleLocalSolarContacts {
    pub c1: Option<JulianDate>,
    pub c2: Option<JulianDate>,
    pub c3: Option<JulianDate>,
    pub c4: Option<JulianDate>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarEclipseSearchResult {
    /// The original, unclipped local geometry, including maximum and contacts.
    pub geometric: LocalSolarEclipse,
    pub visible_contacts: VisibleLocalSolarContacts,
    pub visible_maximum: JulianDate,
    pub visible_maximum_kind: LocalSolarVisibleMaximum,
    pub visible_magnitude: f64,
    /// Eclipse magnitude at sunrise/sunset, or zero when not eclipsed or the
    /// horizon did not need to be evaluated for a fully daytime event.
    pub sunrise_magnitude: f64,
    pub sunset_magnitude: f64,
}

/// A local geometric eclipse, with a visible maximum only when some phase
/// is above the site's horizon.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LocalSolarEclipseSearchMatch {
    Visible(LocalSolarEclipseSearchResult),
    Invisible(LocalSolarEclipse),
}

impl LocalSolarEclipseSearchMatch {
    fn into_visible(self) -> Option<LocalSolarEclipseSearchResult> {
        match self {
            Self::Visible(result) => Some(result),
            Self::Invisible(_) => None,
        }
    }
}

const PROBE_COUNT: usize = 13;
const PROBE_STEP: f64 = 0.125;
const CONTACT_GUARD_DEG: f64 = 0.03;

#[derive(Clone, Copy, Default)]
struct ProbeSample {
    x: f64,
    y: f64,
    sr: f64,
    mr: f64,
}

impl ProbeSample {
    fn magnitude(self) -> f64 {
        (self.mr + self.sr - self.x.hypot(self.y)) / (2.0 * self.sr)
    }
}

fn probe_offset(i: usize) -> f64 {
    (i as f64 - 6.0) * PROBE_STEP
}

fn interpolate(table: &[ProbeSample; PROBE_COUNT], t: f64) -> ProbeSample {
    if t <= probe_offset(0) {
        return table[0];
    }
    if t >= probe_offset(PROBE_COUNT - 1) {
        return table[PROBE_COUNT - 1];
    }
    let start = (((t - probe_offset(0)) / PROBE_STEP).floor() as isize - 1)
        .clamp(0, (PROBE_COUNT - 4) as isize) as usize;
    let mut out = ProbeSample::default();
    for j in start..start + 4 {
        let mut basis = 1.0;
        let xj = probe_offset(j);
        for m in start..start + 4 {
            if m != j {
                let xm = probe_offset(m);
                basis *= (t - xm) / (xj - xm);
            }
        }
        out.x += table[j].x * basis;
        out.y += table[j].y * basis;
        out.sr += table[j].sr * basis;
        out.mr += table[j].mr * basis;
    }
    out
}

fn probe_peak_offset(table: &[ProbeSample; PROBE_COUNT], best_index: usize, best_mag: f64) -> f64 {
    // A central eclipse has a sharp magnitude peak. A parabolic step can
    // stall on the shoulder. Bracket the same interpolant instead, without
    // adding any ephemeris evaluations to the probe.
    let mut lo = probe_offset(best_index.saturating_sub(1));
    let mut hi = probe_offset((best_index + 1).min(PROBE_COUNT - 1));
    const RATIO: f64 = 0.618_033_988_749_894_8;
    let magnitude = |t| interpolate(table, t).magnitude();
    let mut a = hi - RATIO * (hi - lo);
    let mut b = lo + RATIO * (hi - lo);
    let mut fa = magnitude(a);
    let mut fb = magnitude(b);
    for _ in 0..24 {
        if fa < fb {
            lo = a;
            a = b;
            fa = fb;
            b = lo + RATIO * (hi - lo);
            fb = magnitude(b);
        } else {
            hi = b;
            b = a;
            fb = fa;
            a = hi - RATIO * (hi - lo);
            fa = magnitude(a);
        }
    }
    if fa.max(fb) <= best_mag {
        probe_offset(best_index)
    } else if fa < fb {
        b
    } else {
        a
    }
}

fn probe(
    eph: &mut Ephemeris,
    site: &Site,
    conjunction: JulianDate,
    models: EclipseModels<'_>,
) -> Result<Option<JulianDate>, Error> {
    let mut table = [ProbeSample::default(); PROBE_COUNT];
    let mut best_index = 0;
    let mut best_mag = -1e100;
    for (i, element) in table.iter_mut().enumerate() {
        let tt = shift_days(conjunction, probe_offset(i))?;
        let pair = seed_pair(eph, tt, models.corrections)?;
        let mut geo = site.geometry(pair, gast_at(eph, tt)?)?;
        geo.mr = super::degrees(models.moon_radius.km().atan2(super::norm(geo.moon)));
        let (x, y) = geo.xy();
        *element = ProbeSample {
            x,
            y,
            sr: geo.sr,
            mr: geo.mr,
        };
        let m = element.magnitude();
        if m > best_mag {
            best_index = i;
            best_mag = m;
        }
    }
    let tt = shift_days(conjunction, probe_peak_offset(&table, best_index, best_mag))?;
    // The C++ probe table and its peak seed are smooth. Only the final
    // guard, evaluated with exact station rays, uses the selected limb.
    let geo = contact_geometry(eph, site, tt, false, models)?;
    Ok((geo.separation <= geo.sr + geo.mr + CONTACT_GUARD_DEG).then_some(tt))
}

struct Visibility {
    horizon: horizon::Horizon,
    max: Option<(LocalSolarVisibleMaximum, JulianDate, f64)>,
    sunrise: f64,
    sunset: f64,
}

fn visibility(
    eph: &mut Ephemeris,
    site: &Site,
    peak: &LocalPeak,
    observer: GeodeticObserver,
    mode: VisibilitySearchMode,
    models: EclipseModels<'_>,
) -> Result<Visibility, Error> {
    let refraction = models.solar_refraction.unwrap_or(crate::Refraction::None);
    let horizon = match (models.corrections, mode, refraction) {
        (Some(corrections), _, _) => {
            horizon::rise_set_corrected(eph, site, peak.maximum, corrections, refraction)?
        }
        (None, VisibilitySearchMode::Fast, crate::Refraction::None) => {
            horizon::rise_set(eph, site, peak.maximum)?
        }
        (None, _, _) => horizon::rise_set_precise(eph, observer, peak.maximum, refraction)?,
    };
    let mut at_horizon = |tt: Option<_>| -> Result<f64, Error> {
        match tt {
            Some(t) => Ok(geometry_with_models(eph, site, t, models)?
                .magnitude()
                .max(0.0)),
            None => Ok(0.0),
        }
    };
    let sunrise = at_horizon(horizon.rise)?;
    let sunset = at_horizon(horizon.set)?;
    let max = visible_maximum(horizon, peak, sunrise, sunset);
    Ok(Visibility {
        horizon,
        max,
        sunrise,
        sunset,
    })
}

fn visible_maximum(
    horizon: horizon::Horizon,
    peak: &LocalPeak,
    sunrise: f64,
    sunset: f64,
) -> Option<(LocalSolarVisibleMaximum, JulianDate, f64)> {
    use LocalSolarVisibleMaximum::*;
    if horizon.contains(peak.maximum) {
        return Some((AtGeometricMaximum, peak.maximum, peak.magnitude));
    }
    let rise = horizon.rise.filter(|&t| peak.maximum < t && sunrise > 0.0);
    let set = horizon.set.filter(|&t| peak.maximum > t && sunset > 0.0);
    match (rise, set) {
        (Some(t), Some(_)) if sunrise >= sunset => Some((AtSunrise, t, sunrise)),
        (_, Some(t)) => Some((AtSunset, t, sunset)),
        (Some(t), None) => Some((AtSunrise, t, sunrise)),
        (None, None) => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SolarEclipseKind;

    #[test]
    fn narrow_peak_is_seeded_between_coarse_samples() {
        let mut table = [ProbeSample::default(); PROBE_COUNT];
        let peak = -0.032;
        for (i, sample) in table.iter_mut().enumerate() {
            *sample = ProbeSample {
                x: (probe_offset(i) - peak) * 10.0,
                y: 0.002,
                sr: 0.263,
                mr: 0.25,
            };
        }
        let seed = probe_peak_offset(&table, 6, table[6].magnitude());
        assert!((seed - peak).abs() * 86_400.0 < 0.25);
    }

    #[test]
    #[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin local solar oracle"]
    fn annular_topographic_maximum_matches_cpp_at_shared_seed() {
        use std::io::Write;
        use std::path::PathBuf;
        use std::process::{Command, Stdio};

        let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
        let limb_path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
        let mut eph = Ephemeris::load_opm2_parts(
            ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2"))),
            crate::JplRelease::De441,
        )
        .unwrap();
        let limb = LunarLimbModel::load_tll1(&limb_path).unwrap();
        let site = Site::new(GeodeticObserver::wgs84(
            (-106.65_f64).to_radians(),
            35.08_f64.to_radians(),
            1619.0,
        ))
        .unwrap();
        let date = JulianDate::from_jd(2_460_232.25).unwrap();
        let moon = meeus_solar_seed(meeus_index(date)).unwrap();
        let models = EclipseModels::with_limb(&limb);
        let seed = probe(&mut eph, &site, moon, models).unwrap().unwrap();
        let mut samples = Vec::new();
        let peak = super::super::refine_maximum(seed, |tt| {
            let geo = contact_geometry(&mut eph, &site, tt, false, models)?;
            samples.push((tt, [geo.separation, geo.sr, geo.mr]));
            Ok(geo.overlap_magnitude())
        })
        .unwrap();

        let mut oracle = Command::new(std::env::var_os("LUNA_SOLAR_LOCAL_ORACLE").unwrap())
            .arg(root)
            .arg(limb_path)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let (d, f) = moon.parts();
        let (sd, sf) = seed.parts();
        let mut input = oracle.stdin.take().unwrap();
        writeln!(input, "14 {d} {f:.17e} -106.65 35.08 1619 {sd} {sf:.17e}").unwrap();
        for (tt, _) in &samples {
            let (day, fraction) = tt.parts();
            writeln!(input, "15 {day} {fraction:.17e} -106.65 35.08 1619").unwrap();
        }
        drop(input);
        let output = oracle.wait_with_output().unwrap();
        assert!(output.status.success());
        let rows = std::str::from_utf8(&output.stdout)
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let (row, geometry) = rows.split_at(13);
        let mut same_epoch_geometry = [0.0_f64; 3];
        assert_eq!(geometry.len(), samples.len() * 3);
        for ((_, rust), cpp) in samples.iter().zip(geometry.chunks_exact(3)) {
            for (worst, (&a, &b)) in same_epoch_geometry.iter_mut().zip(rust.iter().zip(cpp)) {
                *worst = worst.max((a - b).abs());
            }
        }
        let after_step = samples
            .chunks_exact(3)
            .skip(1)
            .map(|s| s[1].0)
            .chain([peak]);
        let step_deltas: Vec<_> = after_step
            .zip(&row[3..])
            .map(|(t, cpp)| t.seconds_since(moon) - cpp)
            .collect();
        let delta_seed = seed.seconds_since(moon) - row[0];
        let delta_peak = peak.seconds_since(moon) - row[1];
        let shared_seed = peak.seconds_since(moon) - row[2];
        eprintln!("Albuquerque TLL1: probe Δ {delta_seed:e} s, independent maximum Δ {delta_peak:e} s, shared-probe maximum Δ {shared_seed:e} s; shared epochs geometry Δ {same_epoch_geometry:?} degrees, epochs after each parabolic step Δ {step_deltas:?} s");
        assert!(delta_seed.abs() < 1e-5);
        assert!(same_epoch_geometry.into_iter().all(|d| d < 1e-8));
        assert!(shared_seed.abs() < 0.01);
    }

    #[test]
    fn sunset_before_sunrise_bounds_night_not_daylight() {
        use LocalSolarVisibleMaximum::*;
        let at = |hour| JulianDate::from_parts(2_457_101, hour / 24.0).unwrap();
        let horizon = horizon::Horizon {
            rise: Some(at(10.0)),
            set: Some(at(2.0)),
            always_above: false,
        };
        for h in [1.0, 2.0, 10.0, 11.0] {
            assert!(horizon.contains(at(h)));
            assert_eq!(horizon.clip(at(h)), Some(at(h)));
        }
        assert!(!horizon.contains(at(6.0)));
        assert_eq!(horizon.clip(at(6.0)), None);
        let mut peak = LocalPeak {
            kind: SolarEclipseKind::Partial,
            maximum: at(6.0),
            magnitude: 0.9,
            altitude: -0.01,
            obscuration: 0.8,
            profiled_contacts: None,
        };
        assert_eq!(
            visible_maximum(horizon, &peak, 0.7, 0.6),
            Some((AtSunrise, at(10.0), 0.7))
        );
        assert_eq!(
            visible_maximum(horizon, &peak, 0.5, 0.6),
            Some((AtSunset, at(2.0), 0.6))
        );
        peak.maximum = at(11.0);
        assert_eq!(
            visible_maximum(horizon, &peak, 0.7, 0.6),
            Some((AtGeometricMaximum, at(11.0), 0.9))
        );
    }
}

impl LocalSolarEclipse {
    fn into_ut1(mut self, eph: &Ephemeris) -> Result<Self, Error> {
        let to_ut1 = |t| eph.tt_to_ut1(t);
        self.maximum = to_ut1(self.maximum)?;
        let c = &mut self.contacts;
        c.c1 = to_ut1(c.c1)?;
        c.c2 = c.c2.map(to_ut1).transpose()?;
        c.c3 = c.c3.map(to_ut1).transpose()?;
        c.c4 = to_ut1(c.c4)?;
        Ok(self)
    }
}

impl LocalSolarEclipseSearchResult {
    fn into_ut1(mut self, eph: &Ephemeris) -> Result<Self, Error> {
        let to_ut1 = |t| eph.tt_to_ut1(t);
        let optional = |t: Option<JulianDate>| t.map(to_ut1).transpose();
        self.geometric = self.geometric.into_ut1(eph)?;
        let c = &mut self.visible_contacts;
        c.c1 = optional(c.c1)?;
        c.c2 = optional(c.c2)?;
        c.c3 = optional(c.c3)?;
        c.c4 = optional(c.c4)?;
        self.visible_maximum = to_ut1(self.visible_maximum)?;
        Ok(self)
    }
}

impl Ephemeris {
    #[allow(clippy::too_many_arguments)]
    fn search_local_solar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        ut1: bool,
        options: LocalEclipseVisibilityOptions,
        legacy_probe: bool,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse_direction(
            start,
            end,
            observer,
            ut1,
            options,
            legacy_probe,
            models,
            EclipseSearchDirection::Next,
            StationTrackMode::PeakAndContacts,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn search_local_solar_eclipse_direction(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        ut1: bool,
        options: LocalEclipseVisibilityOptions,
        legacy_probe: bool,
        models: EclipseModels<'_>,
        direction: EclipseSearchDirection,
        track_mode: StationTrackMode,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        require_interval(start, end)?;
        let site = Site::new(observer)?;
        let start_tt = if ut1 { self.ut1_to_tt(start)? } else { start };
        let end_tt = if ut1 { self.ut1_to_tt(end)? } else { end };
        // The same bounded coverage contract as the global search. The
        // local solver may need a wider neighborhood for the probe/horizon.
        let coverage_start = shift_days(start_tt, -0.5)?;
        let coverage_end = shift_days(end_tt, 0.5)?;
        let (first, last) = match direction {
            EclipseSearchDirection::Next => (coverage_start, coverage_end),
            EclipseSearchDirection::Previous => (coverage_end, coverage_start),
        };
        self.eclipse_geometric(first, ECLIPSE_TARGETS)?;
        let window = EclipseWindow::for_direction(start, end, direction);
        let mut k = meeus_index(start_tt);
        if meeus_solar_seed(k)? < shift_days(start_tt, -1.0)? {
            k += 1;
        }
        for k in direction.lunations(k..=meeus_index(end_tt) + 1) {
            if !meeus_filter(k) {
                continue;
            }
            let conjunction = meeus_solar_seed(k)?;
            if days_from(conjunction, end_tt) > 5.0 {
                if direction == EclipseSearchDirection::Next {
                    break;
                }
                continue;
            }
            let Some(seed) = probe(self, &site, conjunction, models)? else {
                continue;
            };
            let track = if track_mode != StationTrackMode::Exact {
                fit_local_station_track(self, &site, seed, models)
            } else {
                None
            };
            let Some(peak) = refine_peak(self, &site, seed, models, track.as_ref())? else {
                continue;
            };
            // Check the geometric maximum, including for events first visible
            // at sunrise. Compare in the caller's scale for exact endpoints.
            let output_peak = if ut1 {
                self.tt_to_ut1(peak.maximum)?
            } else {
                peak.maximum
            };
            if !window.contains(output_peak) {
                continue;
            }
            if legacy_probe
                && peak.altitude <= 0.0
                && visibility(self, &site, &peak, observer, options.search_mode, models)?
                    .max
                    .is_none()
            {
                continue;
            }

            let peak_tt = peak.maximum;
            let geometric = if let Some(contacts) = peak.profiled_contacts {
                peak.with_contacts(contacts)
            } else if let Some(found) = track
                .as_ref()
                .filter(|_| track_mode == StationTrackMode::PeakAndContacts)
                .and_then(|track| contacts_from_station_track(self, &site, &peak, track, models))
            {
                found
            } else {
                // Ordinary C++ contact pass: new ±6 h correction grid
                // centered on the refined maximum, then its quadratic seed.
                let mut series = CorrectionSeries::for_targets(
                    self,
                    peak_tt,
                    2,
                    ECLIPSE_TARGETS,
                    models.corrections,
                )?;
                let seed_poly =
                    Polynomial::fit_for_search(peak_tt, models.moon_radius.km(), |tt| {
                        Ok((series.at(tt)?, gast_at(series.eph, tt)?))
                    })?;
                complete_contacts(self, &site, &peak, &seed_poly, models)?
            };
            let c = geometric.contacts;
            // Taiyin checks the two exact station altitudes and the peak
            // before starting a horizon search, even with explicit optics.
            let c1_alt = geometry_with_models(self, &site, c.c1, models)?.altitude(site.lat);
            let c4_alt = geometry_with_models(self, &site, c.c4, models)?.altitude(site.lat);
            let entirely_above = c1_alt > 0.0 && c4_alt > 0.0 && peak.altitude > 0.0;
            let v = if entirely_above {
                Visibility {
                    horizon: horizon::Horizon {
                        always_above: true,
                        ..horizon::Horizon::default()
                    },
                    max: Some((
                        LocalSolarVisibleMaximum::AtGeometricMaximum,
                        peak_tt,
                        geometric.magnitude,
                    )),
                    sunrise: 0.0,
                    sunset: 0.0,
                }
            } else {
                visibility(self, &site, &peak, observer, options.search_mode, models)?
            };
            let Some((visible_maximum_kind, visible_maximum, visible_magnitude)) = v.max else {
                if options.visibility == LocalEclipseVisibility::IncludeInvisible {
                    let geometric = if ut1 {
                        geometric.into_ut1(self)?
                    } else {
                        geometric
                    };
                    return Ok(Some(LocalSolarEclipseSearchMatch::Invisible(geometric)));
                }
                continue;
            };
            let e = LocalSolarEclipseSearchResult {
                geometric,
                visible_maximum,
                visible_maximum_kind,
                visible_magnitude,
                visible_contacts: VisibleLocalSolarContacts {
                    c1: v.horizon.clip(c.c1),
                    c2: c.c2.and_then(|t| v.horizon.clip(t)),
                    c3: c.c3.and_then(|t| v.horizon.clip(t)),
                    c4: v.horizon.clip(c.c4),
                },
                sunrise_magnitude: v.sunrise,
                sunset_magnitude: v.sunset,
            };
            return if ut1 {
                e.into_ut1(self)
                    .map(LocalSolarEclipseSearchMatch::Visible)
                    .map(Some)
            } else {
                Ok(Some(LocalSolarEclipseSearchMatch::Visible(e)))
            };
        }
        self.eclipse_geometric(last, ECLIPSE_TARGETS)?;
        Ok(None)
    }

    /// Last local solar eclipse whose geometric maximum is in `[start, end)` (TT).
    pub fn search_previous_local_solar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse_direction(
            start,
            end,
            observer,
            false,
            options,
            false,
            models,
            EclipseSearchDirection::Previous,
            StationTrackMode::PeakAndContacts,
        )
    }

    /// As [`Self::search_previous_local_solar_eclipse_tt`], in UT1.
    pub fn search_previous_local_solar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse_direction(
            start,
            end,
            observer,
            true,
            options,
            false,
            models,
            EclipseSearchDirection::Previous,
            StationTrackMode::PeakAndContacts,
        )
    }

    /// First locally visible solar eclipse whose geometric maximum is in
    /// `(start, end]` (TT). Sunrise/sunset use the geometric solar upper limb,
    /// without refraction or terrain. An eclipse can be returned even if the
    /// geometric maximum is below the horizon. Missing samples are errors.
    pub fn search_next_local_solar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<LocalSolarEclipseSearchResult>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            false,
            LocalEclipseVisibilityOptions::default(),
            true,
            EclipseModels::default(),
        )
        .map(|m| m.and_then(LocalSolarEclipseSearchMatch::into_visible))
    }

    /// Same search as [`Self::search_next_local_solar_eclipse_tt`], with all
    /// input and output times in UT1 using the loaded DE solution's Delta T.
    pub fn search_next_local_solar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<LocalSolarEclipseSearchResult>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            true,
            LocalEclipseVisibilityOptions::default(),
            true,
            EclipseModels::default(),
        )
        .map(|m| m.and_then(LocalSolarEclipseSearchMatch::into_visible))
    }

    /// Search by geometric maximum in `(start, end]` in TT with an
    /// explicit horizon filter. A solar eclipse must overlap at the site
    /// even if the observer cannot see it above the horizon.
    pub fn search_next_local_solar_eclipse_tt_with_visibility(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        visibility: LocalEclipseVisibility,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_next_local_solar_eclipse_tt_with_options(
            start,
            end,
            observer,
            visibility.into(),
        )
    }

    /// Same explicit horizon filter with UT1 input and output times.
    pub fn search_next_local_solar_eclipse_ut1_with_visibility(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        visibility: LocalEclipseVisibility,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_next_local_solar_eclipse_ut1_with_options(
            start,
            end,
            observer,
            visibility.into(),
        )
    }

    /// Search with independently selected terrain, optics and visibility options.
    pub fn search_next_local_solar_eclipse_tt_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(start, end, observer, false, options, false, models)
    }

    /// Search with independently selected terrain, optics and visibility options.
    pub fn search_next_local_solar_eclipse_ut1_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(start, end, observer, true, options, false, models)
    }

    /// Searches in TT with explicit visibility filtering and horizon search mode.
    pub fn search_next_local_solar_eclipse_tt_with_options(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            false,
            options,
            false,
            EclipseModels::default(),
        )
    }

    /// Searches in UT1 with explicit visibility filtering and horizon search mode.
    pub fn search_next_local_solar_eclipse_ut1_with_options(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            true,
            options,
            false,
            EclipseModels::default(),
        )
    }

    /// As [`Self::search_next_local_solar_eclipse_tt_with_options`], with an
    /// explicit TLL1 model for the contacts and eclipse kind. The maximum
    /// follows [`Self::solve_local_solar_eclipse_tt_with_limb`]. Horizon crossings
    /// and the reported magnitude at sunrise/sunset retain the same model.
    pub fn search_next_local_solar_eclipse_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            false,
            options,
            false,
            EclipseModels::with_limb(limb),
        )
    }

    /// As [`Self::search_next_local_solar_eclipse_tt_with_limb`], with UT1 times.
    pub fn search_next_local_solar_eclipse_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: LocalEclipseVisibilityOptions,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            true,
            options,
            false,
            EclipseModels::with_limb(limb),
        )
    }

    /// Search by geometric maximum in `(start, end]` (TT), using the specified
    /// optics for the conjunction probe, station contacts and precise upper-limb
    /// horizon crossings. No atmospheric refraction or TLL1 profile is applied.
    pub fn search_next_local_solar_eclipse_tt_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        visibility: LocalEclipseVisibility,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            false,
            LocalEclipseVisibilityOptions {
                visibility,
                search_mode: VisibilitySearchMode::Precise,
            },
            false,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::search_next_local_solar_eclipse_tt_with_corrections`], with UT1 times.
    pub fn search_next_local_solar_eclipse_ut1_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        visibility: LocalEclipseVisibility,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LocalSolarEclipseSearchMatch>, Error> {
        self.search_local_solar_eclipse(
            start,
            end,
            observer,
            true,
            LocalEclipseVisibilityOptions {
                visibility,
                search_mode: VisibilitySearchMode::Precise,
            },
            false,
            EclipseModels::with_corrections(corrections)?,
        )
    }
}
