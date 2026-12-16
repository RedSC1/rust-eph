//! Global solar eclipses using the Taiyin direct solver.
mod geometry;
mod limb;
mod local;
mod meridian;
mod route;
mod track;

pub use local::besselian::{
    SolarBesselianCoefficients, SolarBesselianElements, SolarBesselianFitOptions,
    SolarBesselianPolynomial, SolarBesselianResiduals,
};
pub use local::{
    LocalSolarEclipse, LocalSolarEclipseCircumstances, LocalSolarEclipseContacts,
    LocalSolarEclipseSearchMatch, LocalSolarEclipseSearchResult, LocalSolarVisibleMaximum,
    SolarEclipseContactAngles, VisibleLocalSolarContacts,
};
pub use meridian::SolarMeridianTransitFast;
pub use route::{
    LocalSolarEclipseBoundary, SolarEclipseHorizonCurves, SolarEclipseMagnitudeCurves,
    SolarEclipseMap, SolarEclipseMapBounds, SolarEclipseMapEdge, SolarEclipseMapProduct,
    SolarEclipseMapVertex, SolarEclipsePartialContactCurves, SolarEclipsePath,
    SolarEclipsePathPoint, SolarEclipsePolygon, SolarEclipseRoutePoint, SolarEclipseRouteRow,
    SolarEclipseWhere,
};

use std::collections::VecDeque;
use std::f64::consts::PI;
use std::ops::ControlFlow;

use crate::apparent::{ApparentDeltas, ECLIPSE_TARGETS};
use crate::eclipse_search::{EclipseModels, EclipseWindow};
use crate::event_root::require_interval;
use crate::frames::{dot, equator_at, j2000_days, Matrix, Vector};
use crate::{
    ApparentCorrections, EclipseSearchDirection, Ephemeris, Error, JulianDate, LunarLimbModel,
};

use geometry::{axis_distance2, Shadow};

const DAY: f64 = 86_400.0;
const CONTACT_BRACKET_DAYS: f64 = 0.001 / DAY;
const CORRECTION_STEP_S: f64 = 3.0 * 3_600.0;
const MEEUS_SEARCH_PADDING_DAYS: f64 = 5.0;
const COVERAGE_PROBE_PADDING_S: f64 = 0.5 * DAY;
const FAILURE: Error = Error::SolarEclipseDidNotConverge;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SolarEclipseKind {
    Partial,
    Total,
    Annular,
    Hybrid,
}

/// Whether the shadow axis intersects Earth (independent of eclipse type).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SolarEclipseCentrality {
    Central,
    Noncentral,
}

/// A solar eclipse must satisfy both the type and centrality criteria.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct SolarEclipseFilter<'a> {
    /// Allowed types, or all types when empty.
    pub kinds: &'a [SolarEclipseKind],
    /// `None` accepts both central and noncentral eclipses.
    pub centrality: Option<SolarEclipseCentrality>,
}

impl SolarEclipseFilter<'_> {
    fn matches_kind(self, kind: SolarEclipseKind) -> bool {
        self.kinds.is_empty() || self.kinds.contains(&kind)
    }

    fn matches_centrality(self, central: bool) -> bool {
        self.centrality
            .is_none_or(|c| central == (c == SolarEclipseCentrality::Central))
    }
}

/// Global contacts, on the same time scale as the search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseContacts {
    /// First intersection of the penumbra with Earth.
    pub p1: JulianDate,
    /// First intersection of the shadow axis with Earth, when central.
    pub c1: Option<JulianDate>,
    /// Last intersection of the shadow axis with Earth, when central.
    pub c4: Option<JulianDate>,
    /// Last intersection of the penumbra with Earth.
    pub p4: JulianDate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipse {
    pub kind: SolarEclipseKind,
    /// Closest approach of the shadow axis to the geocenter.
    pub maximum: JulianDate,
    pub contacts: SolarEclipseContacts,
    pub geometry: SolarEclipseGeometry,
}

/// Global shadow geometry at greatest eclipse, in the fundamental plane
/// unless noted otherwise.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseGeometry {
    pub axis_distance_km: f64,
    pub penumbra_radius_km: f64,
    /// Positive for umbra, negative for antumbra.
    pub core_radius_km: f64,
    /// Signed clearance; negative means the penumbra reaches Earth.
    pub penumbral_margin_km: f64,
    pub central_margin_km: f64,
    /// Axis intersection with WGS84 at maximum, absent for noncentral events.
    pub axis_location: Option<SolarEclipsePathPoint>,
}

impl SolarEclipse {
    pub fn centrality(&self) -> SolarEclipseCentrality {
        if self.contacts.c1.is_some() {
            SolarEclipseCentrality::Central
        } else {
            SolarEclipseCentrality::Noncentral
        }
    }
}

struct CorrectionSample<const N: usize> {
    tt: JulianDate,
    frame: Matrix,
    bodies: [ApparentDeltas; N],
}

impl<const N: usize> CorrectionSample<N> {
    fn at(
        eph: &mut Ephemeris,
        tt: JulianDate,
        targets: [i32; N],
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Self, Error> {
        Ok(Self {
            tt,
            frame: equator_at(j2000_days(tt), eph.precession_model(), eph.nutation_model()).equator,
            bodies: eph.eclipse_deltas(tt, targets, corrections)?,
        })
    }
}

/// Taiyin's position-only linear series. Interpolates correction deltas
/// and the output matrix, not body positions.
struct CorrectionSeries<'a, const N: usize = 2> {
    eph: &'a mut Ephemeris,
    samples: VecDeque<CorrectionSample<N>>,
    corrections: Option<ApparentCorrections<'a>>,
    targets: [i32; N],
    moon_radius: crate::EclipseMoonRadius,
}

impl<'a> CorrectionSeries<'a, 2> {
    fn new(eph: &'a mut Ephemeris, seed: JulianDate) -> Result<Self, Error> {
        Self::with_sample_radius(eph, seed, 4)
    }

    fn with_sample_radius(
        eph: &'a mut Ephemeris,
        seed: JulianDate,
        radius: i32,
    ) -> Result<Self, Error> {
        Self::for_targets(eph, seed, radius, ECLIPSE_TARGETS, None)
    }
}

impl<'a, const N: usize> CorrectionSeries<'a, N> {
    fn for_targets(
        eph: &'a mut Ephemeris,
        seed: JulianDate,
        radius: i32,
        targets: [i32; N],
        corrections: Option<ApparentCorrections<'a>>,
    ) -> Result<Self, Error> {
        let mut samples = VecDeque::with_capacity((2 * radius + 1) as usize);
        for i in -radius..=radius {
            samples.push_back(CorrectionSample::at(
                eph,
                seed.add_seconds(f64::from(i) * CORRECTION_STEP_S)?,
                targets,
                corrections,
            )?);
        }
        Ok(Self {
            eph,
            samples,
            corrections,
            targets,
            moon_radius: crate::EclipseMoonRadius::default(),
        })
    }

    fn at(&mut self, tt: JulianDate) -> Result<[Vector; N], Error> {
        let (samples, corrections) = (&mut self.samples, self.corrections);
        let required_start = tt.add_seconds(-CORRECTION_STEP_S)?;
        let required_end = tt.add_seconds(CORRECTION_STEP_S)?;
        while required_start < samples[0].tt {
            let t = samples[0].tt.add_seconds(-CORRECTION_STEP_S)?;
            samples.push_front(CorrectionSample::at(
                self.eph,
                t,
                self.targets,
                corrections,
            )?);
        }
        while required_end > samples.back().expect("initialized samples").tt {
            let t = samples
                .back()
                .expect("initialized samples")
                .tt
                .add_seconds(CORRECTION_STEP_S)?;
            samples.push_back(CorrectionSample::at(
                self.eph,
                t,
                self.targets,
                corrections,
            )?);
        }
        let upper = samples.partition_point(|sample| sample.tt < tt);
        let (lo, hi) = (&samples[upper - 1], &samples[upper]);
        // C++'s two-point Lagrange interpolation, evaluated at x=0 after
        // translating both sample epochs to the query.
        let (a, b) = (lo.tt.seconds_since(tt) / DAY, hi.tt.seconds_since(tt) / DAY);
        let (w0, w1) = (-b / (a - b), -a / (b - a));
        let mix = |x: f64, y: f64| x * w0 + y * w1;
        let frame: Matrix =
            std::array::from_fn(|i| std::array::from_fn(|j| mix(lo.frame[i][j], hi.frame[i][j])));
        let mut pair = self.eph.eclipse_geometric(tt, self.targets)?;
        for (body, p) in pair.iter_mut().enumerate() {
            for correction in 0..3 {
                for (axis, component) in p.iter_mut().enumerate() {
                    *component += mix(
                        lo.bodies[body][correction][axis],
                        hi.bodies[body][correction][axis],
                    );
                }
            }
            *p = frame.map(|row| dot(row, *p));
        }
        Ok(pair)
    }
}

impl CorrectionSeries<'_, 2> {
    fn shadow(&mut self, tt: JulianDate) -> Result<Shadow, Error> {
        Shadow::with_moon_radius(self.at(tt)?, self.moon_radius.km())
    }

    fn discriminant(&mut self, tt: JulianDate, central: bool) -> Result<f64, Error> {
        let e = self.shadow(tt)?;
        if central {
            e.central()
        } else {
            e.cone(true)
        }
    }
}

// Private trial controls; external searches keep the legacy path.
#[derive(Clone, Copy)]
enum GlobalSolarEvaluation {
    Legacy,
    #[cfg_attr(not(test), allow(dead_code))]
    Exact,
    #[cfg_attr(not(test), allow(dead_code))]
    NinePoint,
}

enum GlobalSolarSampleSource<'a> {
    Legacy(CorrectionSeries<'a>),
    Exact(&'a mut Ephemeris),
}

struct GlobalSolarSamples<'a, 'fit> {
    source: GlobalSolarSampleSource<'a>,
    fit: Option<&'fit track::ApparentTrack>,
    moon_radius_km: f64,
}

impl GlobalSolarSamples<'_, '_> {
    fn eph(&mut self) -> &mut Ephemeris {
        match &mut self.source {
            GlobalSolarSampleSource::Legacy(series) => series.eph,
            GlobalSolarSampleSource::Exact(eph) => eph,
        }
    }

    fn at(&mut self, tt: JulianDate) -> Result<[Vector; 2], Error> {
        match &mut self.source {
            GlobalSolarSampleSource::Legacy(series) => series.at(tt),
            GlobalSolarSampleSource::Exact(eph) => {
                if let Some(pair) = self.fit.and_then(|fit| fit.at(tt)) {
                    Ok(pair)
                } else {
                    track::full_pair(eph, tt)
                }
            }
        }
    }

    fn shadow(&mut self, tt: JulianDate) -> Result<Shadow, Error> {
        match &mut self.source {
            GlobalSolarSampleSource::Legacy(series) => series.shadow(tt),
            GlobalSolarSampleSource::Exact(_) => {
                Shadow::with_moon_radius(self.at(tt)?, self.moon_radius_km)
            }
        }
    }

    fn discriminant(&mut self, tt: JulianDate, central: bool) -> Result<f64, Error> {
        if let GlobalSolarSampleSource::Legacy(series) = &mut self.source {
            return series.discriminant(tt, central);
        }
        let shadow = self.shadow(tt)?;
        if central {
            shadow.central()
        } else {
            shadow.cone(true)
        }
    }

    fn profiled_penumbra(&mut self, tt: JulianDate, model: &LunarLimbModel) -> Result<f64, Error> {
        match &mut self.source {
            GlobalSolarSampleSource::Legacy(series) => series.profiled_penumbra(tt, model),
            GlobalSolarSampleSource::Exact(_) => Err(FAILURE),
        }
    }
}

fn greatest(
    mut t: JulianDate,
    mut distance2: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<JulianDate, Error> {
    // refine_direct_greatest: the original nine parabolic steps in TT days.
    const STEPS: [f64; 9] = [
        0.5,
        0.125,
        0.03125,
        1.0 / 1440.0,
        0.5 / 1440.0,
        0.25 / 1440.0,
        0.125 / 1440.0,
        0.0625 / 1440.0,
        0.03125 / 1440.0,
    ];
    for step in STEPS {
        let fm = distance2(t.add_seconds(-step * DAY)?)?;
        let f0 = distance2(t)?;
        let fp = distance2(t.add_seconds(step * DAY)?)?;
        let curvature = fm - 2.0 * f0 + fp;
        if curvature.is_finite() && curvature.abs() > 1.0e-12 {
            let offset = (0.5 * (fm - fp) / curvature * step).clamp(-step, step);
            if offset.is_finite() {
                t = t.add_seconds(offset * DAY)?;
            }
        }
    }
    Ok(t)
}

fn contact(
    peak: JulianDate,
    at_peak: f64,
    direction: f64,
    mut evaluate: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Option<JulianDate>, Error> {
    if !at_peak.is_finite() {
        return Err(FAILURE);
    }
    if at_peak < 0.0 {
        return Ok(None);
    }
    let (mut inner, mut fi) = (peak, at_peak);
    let mut bracket = None;
    for hours in [0.5, 1.0, 2.0, 4.0, 8.0, 12.0] {
        let t = peak.add_seconds(direction * hours / 24.0 * DAY)?;
        let f = evaluate(t)?;
        if !f.is_finite() {
            return Err(FAILURE);
        }
        if f <= 0.0 {
            bracket = Some((t, f));
            break;
        }
        (inner, fi) = (t, f);
    }
    let Some((outer, fo)) = bracket else {
        return Ok(None);
    };
    let (mut lo, mut hi, mut flo, mut fhi) = if direction < 0.0 {
        (outer, inner, fo, fi)
    } else {
        (inner, outer, fi, fo)
    };
    if flo * fhi > 0.0 {
        return Err(FAILURE);
    }
    // Taiyin's mixed secant/bisection with Illinois damping. Use the
    // midpoint of the final interval, not the first post-crossing epoch.
    let mut last_replaced = 0;
    for _ in 0..40 {
        let span = hi.seconds_since(lo) / DAY;
        if span <= CONTACT_BRACKET_DAYS {
            break;
        }
        let mut fraction = 0.5;
        if fhi != flo {
            let f = -flo / (fhi - flo);
            if f.is_finite() && f > 0.05 && f < 0.95 {
                fraction = f;
            }
        }
        let candidate = lo.add_seconds(fraction * span * DAY)?;
        let f = evaluate(candidate)?;
        if !f.is_finite() {
            return Err(FAILURE);
        }
        if flo * f <= 0.0 {
            (hi, fhi) = (candidate, f);
            if last_replaced == 1 {
                flo *= 0.5;
            }
            last_replaced = 1;
        } else {
            (lo, flo) = (candidate, f);
            if last_replaced == -1 {
                fhi *= 0.5;
            }
            last_replaced = -1;
        }
    }
    Ok(Some(
        lo.add_seconds(0.5 * (hi.seconds_since(lo) / DAY) * DAY)?,
    ))
}

fn meeus_index(t: JulianDate) -> i32 {
    // Taiyin's solar_meeus_k_for_jd. JulianDate's range fits comfortably in i32.
    (j2000_days(t) / 365.2425 * 12.3685).floor() as i32
}

fn degrees_normalized(x: f64) -> f64 {
    let r = x % 360.0;
    if r < 0.0 {
        r + 360.0
    } else {
        r
    }
}

fn meeus_filter(k: i32) -> bool {
    let k = f64::from(k);
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let f = degrees_normalized(
        160.7108 + 390.67050274 * k - 0.0016341 * t2 - 0.00000227 * t3 + 0.000000011 * t4,
    );
    let f = if f > 180.0 { f - 180.0 } else { f };
    f <= 23.0 || f >= 180.0 - 23.0
}

fn meeus_solar_seed(k: i32) -> Result<JulianDate, Error> {
    // Same approximation as Taiyin's solar_meeus_new_moon_jd. It only
    // chooses a starting epoch; the SPK/OPM2 solver determines the event.
    let k = f64::from(k);
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let m = degrees_normalized(2.5534 + 29.10535669 * k - 0.0000218 * t2 - 0.00000011 * t3);
    let m_prime = degrees_normalized(
        201.5643 + 385.81693528 * k + 0.1017438 * t2 + 0.00001239 * t3 + 0.000000058 * t4,
    );
    let e = 1.0 - 0.002516 * t - 0.0000074 * t2;
    let mean = 0.09765 + 29.530588853 * k + 0.0001337 * t2 - 0.000000150 * t3 + 0.00000000073 * t4;
    let correction = -0.4075 * (m_prime * PI / 180.0).sin() + 0.1721 * e * (m * PI / 180.0).sin();
    // Normalize the mean before adding the correction, as in SplitJulianDate.
    let whole = mean.floor();
    let fraction = (mean - whole) + correction;
    let day_shift = fraction.floor();
    JulianDate::from_parts(
        2_451_550 + whole as i64 + day_shift as i64,
        fraction - day_shift,
    )
}

impl Ephemeris {
    fn solve_filtered_solar_seed(
        &mut self,
        seed: JulianDate,
        window: Option<EclipseWindow>,
        use_ut1: bool,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_global_solar_seed_using(
            seed,
            window,
            use_ut1,
            filter,
            models,
            GlobalSolarEvaluation::NinePoint,
        )
    }

    fn solve_global_solar_seed_using(
        &mut self,
        seed: JulianDate,
        window: Option<EclipseWindow>,
        use_ut1: bool,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
        evaluation: GlobalSolarEvaluation,
    ) -> Result<Option<SolarEclipse>, Error> {
        let evaluation = if models.limb.is_none()
            && models.corrections.is_none()
            && self.can_fit_eclipse_track()
        {
            evaluation
        } else {
            GlobalSolarEvaluation::Legacy
        };
        // Dots' plain nine-point mode: use the old correction window if
        // the nine samples cannot be built. A built track is used for all
        // in-window geometry, including eclipse type and contacts.
        let fit = match evaluation {
            GlobalSolarEvaluation::NinePoint => {
                track::ApparentTrack::fit(seed, |tt| track::full_pair(self, tt)).ok()
            }
            _ => None,
        };
        if let Some(fit) = fit.as_ref() {
            return self
                .solve_global_solar_seed_with_track(
                    seed,
                    window,
                    use_ut1,
                    filter,
                    models,
                    true,
                    Some(fit),
                )
                // An unusable fitted contact bracket must not turn an
                // otherwise computable event into an error.
                .or_else(|_| {
                    self.solve_global_solar_seed_with_track(
                        seed, window, use_ut1, filter, models, true, None,
                    )
                });
        }
        self.solve_global_solar_seed_with_track(
            seed,
            window,
            use_ut1,
            filter,
            models,
            matches!(evaluation, GlobalSolarEvaluation::Exact),
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_global_solar_seed_with_track(
        &mut self,
        seed: JulianDate,
        window: Option<EclipseWindow>,
        use_ut1: bool,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
        exact: bool,
        fit: Option<&track::ApparentTrack>,
    ) -> Result<Option<SolarEclipse>, Error> {
        let source = if exact {
            GlobalSolarSampleSource::Exact(self)
        } else {
            let mut series = match models.corrections {
                Some(corrections) => CorrectionSeries::for_targets(
                    self,
                    seed,
                    4,
                    ECLIPSE_TARGETS,
                    Some(corrections),
                )?,
                None => CorrectionSeries::new(self, seed)?,
            };
            series.moon_radius = models.moon_radius;
            GlobalSolarSampleSource::Legacy(series)
        };
        let mut series = GlobalSolarSamples {
            source,
            fit,
            moon_radius_km: models.moon_radius.km(),
        };
        let limb = models.limb;
        let maximum = greatest(seed, |t| axis_distance2(series.at(t)?))?;
        let at_peak = series.shadow(maximum)?;
        let penumbra = if let Some(model) = limb {
            series.profiled_penumbra(maximum, model)?
        } else {
            at_peak.cone(true)?
        };
        if penumbra < 0.0 {
            return Ok(None);
        }
        // Check the refined maximum in the caller's time scale, not the
        // approximate seed. Contacts may lie outside the search window.
        let output = |eph: &Self, t| if use_ut1 { eph.tt_to_ut1(t) } else { Ok(t) };
        let output_maximum = output(series.eph(), maximum)?;
        if window.is_some_and(|w| !w.contains(output_maximum)) {
            return Ok(None);
        }
        let axis = at_peak.central()?;
        let core = at_peak.cone(false)?;
        let reaches = core >= 0.0;
        let central = axis >= 0.0;
        let peak_kind = if !reaches {
            SolarEclipseKind::Partial
        } else if at_peak.l2 >= 0.0 {
            SolarEclipseKind::Total
        } else {
            SolarEclipseKind::Annular
        };
        // As in Taiyin, reject impossible matches before contact solving.
        // A central total or annular peak can still refine to hybrid.
        let may_match = if central && reaches {
            [
                SolarEclipseKind::Total,
                SolarEclipseKind::Annular,
                SolarEclipseKind::Hybrid,
            ]
            .into_iter()
            .any(|kind| filter.matches_kind(kind))
        } else {
            filter.matches_kind(peak_kind)
        };
        if !filter.matches_centrality(central) || !may_match {
            return Ok(None);
        }
        let mut evaluate_penumbra = |t| match limb {
            Some(model) => series.profiled_penumbra(t, model),
            None => series.discriminant(t, false),
        };
        let p1 = contact(maximum, penumbra, -1.0, &mut evaluate_penumbra)?.ok_or(FAILURE)?;
        let p4 = contact(maximum, penumbra, 1.0, &mut evaluate_penumbra)?.ok_or(FAILURE)?;
        let (c1, c4) = if central {
            let left =
                contact(maximum, axis, -1.0, |t| series.discriminant(t, true))?.ok_or(FAILURE)?;
            let right =
                contact(maximum, axis, 1.0, |t| series.discriminant(t, true))?.ok_or(FAILURE)?;
            (Some(left), Some(right))
        } else {
            (None, None)
        };

        let kind = if !reaches {
            SolarEclipseKind::Partial
        } else if let (Some(c1), Some(c4)) = (c1, c4) {
            let mut has_total = false;
            let mut has_annular = false;
            for (tt, at_contact) in [(maximum, false), (c1, true), (c4, true)] {
                let total = series.shadow(tt)?.central_is_total(at_contact)?;
                if total {
                    has_total = true;
                } else {
                    has_annular = true;
                }
            }
            match (has_total, has_annular) {
                (true, true) => SolarEclipseKind::Hybrid,
                (true, false) => SolarEclipseKind::Total,
                _ => SolarEclipseKind::Annular,
            }
        } else {
            peak_kind
        };
        if !filter.matches_kind(kind) {
            return Ok(None);
        }
        let axis_location = if central {
            let ut1 = series.eph().tt_to_ut1(maximum)?;
            let gast = series.eph().greenwich_apparent_sidereal_time(ut1, maximum);
            at_peak
                .axis_location(gast)
                .map(|(latitude_deg, longitude_deg)| SolarEclipsePathPoint {
                    jd_tt: maximum,
                    jd_ut1: ut1,
                    latitude_deg,
                    longitude_deg,
                })
        } else {
            None
        };
        Ok(Some(SolarEclipse {
            kind,
            maximum: output_maximum,
            geometry: at_peak.event_geometry(penumbra, limb.is_some(), axis_location),
            contacts: SolarEclipseContacts {
                p1: output(series.eph(), p1)?,
                c1: c1.map(|t| output(series.eph(), t)).transpose()?,
                c4: c4.map(|t| output(series.eph(), t)).transpose()?,
                p4: output(series.eph(), p4)?,
            },
        }))
    }

    fn visit_global_solar_eclipses<T>(
        &mut self,
        window: EclipseWindow,
        ut1: bool,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
        evaluation: GlobalSolarEvaluation,
        mut visit: impl FnMut(SolarEclipse) -> ControlFlow<T>,
    ) -> Result<Option<T>, Error> {
        let (start, end) = (window.start, window.end);
        require_interval(start, end)?;
        let start_tt = if ut1 { self.ut1_to_tt(start)? } else { start };
        let end_tt = if ut1 { self.ut1_to_tt(end)? } else { end };
        // The cheap seasonal filter can reject every lunation without
        // touching the ephemeris. Keep the bounded Rust API's coverage
        // checks at the padded start, and at the end if nothing is found.
        let coverage_start = start_tt.add_seconds(-COVERAGE_PROBE_PADDING_S)?;
        let coverage_end = end_tt.add_seconds(COVERAGE_PROBE_PADDING_S)?;
        let (first_probe, last_probe) = match direction {
            EclipseSearchDirection::Next => (coverage_start, coverage_end),
            EclipseSearchDirection::Previous => (coverage_end, coverage_start),
        };
        self.eclipse_geometric(first_probe, ECLIPSE_TARGETS)?;

        // Taiyin's bounded search: filter the lunation first and only then
        // construct a Meeus seed. Neither step needs an ephemeris evaluation.
        for k in direction.lunations((meeus_index(start_tt) - 1)..=(meeus_index(end_tt) + 1)) {
            if !meeus_filter(k) {
                continue;
            }
            let seed = meeus_solar_seed(k)?;
            if start_tt.seconds_since(seed) > MEEUS_SEARCH_PADDING_DAYS * DAY {
                if direction == EclipseSearchDirection::Previous {
                    break;
                }
                continue;
            }
            if seed.seconds_since(end_tt) > MEEUS_SEARCH_PADDING_DAYS * DAY {
                if direction == EclipseSearchDirection::Next {
                    break;
                }
                continue;
            }
            if let Some(event) = self.solve_global_solar_seed_using(
                seed,
                Some(window),
                ut1,
                filter,
                models,
                evaluation,
            )? {
                if let ControlFlow::Break(value) = visit(event) {
                    return Ok(Some(value));
                }
            }
        }
        self.eclipse_geometric(last_probe, ECLIPSE_TARGETS)?;
        Ok(None)
    }

    fn search_global_solar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.visit_global_solar_eclipses(
            EclipseWindow::for_direction(start, end, direction),
            ut1,
            direction,
            filter,
            models,
            GlobalSolarEvaluation::NinePoint,
            ControlFlow::Break,
        )
    }

    /// Search with independently selected lunar limb and apparent optics (TT).
    pub fn search_solar_eclipse_tt_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, false, direction, filter, models)
    }

    /// List all eclipses in the inclusive interval with the selected models (TT).
    pub fn search_solar_eclipses_tt_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, false, filter, models)
    }

    /// Solve one lunation with the selected models (TT).
    pub fn solve_solar_eclipse_at_tt_with_models(
        &mut self,
        near: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(near, false, models)
    }

    /// Search with independently selected lunar limb and apparent optics (UT1).
    pub fn search_solar_eclipse_ut1_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, true, direction, filter, models)
    }

    /// List all eclipses in the inclusive interval with the selected models (UT1).
    pub fn search_solar_eclipses_ut1_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, true, filter, models)
    }

    /// Solve one lunation with the selected models (UT1).
    pub fn solve_solar_eclipse_at_ut1_with_models(
        &mut self,
        near: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(self.ut1_to_tt(near)?, true, models)
    }

    fn collect_global_solar_eclipses(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
        filter: SolarEclipseFilter<'_>,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipse>, Error> {
        let mut events = Vec::new();
        self.visit_global_solar_eclipses(
            EclipseWindow::inclusive(start, end),
            ut1,
            EclipseSearchDirection::Next,
            filter,
            models,
            GlobalSolarEvaluation::NinePoint,
            |event| {
                events.push(event);
                ControlFlow::<()>::Continue(())
            },
        )?;
        Ok(events)
    }

    /// First global solar eclipse with greatest eclipse in `(start, end]` (TT).
    ///
    /// Screens lunations with the Meeus filter before evaluating candidates.
    /// Contacts may fall outside the window. The search checks the ephemeris
    /// half a day before the start and (if no event is found) half a day
    /// after the end. Missing data at either check or any required sample is
    /// an error, not `None`.
    pub fn search_solar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_solar_eclipse_tt_with_filter(
            start,
            end,
            EclipseSearchDirection::Next,
            SolarEclipseFilter::default(),
        )
    }

    /// Same global search as [Self::search_solar_eclipse_tt], with UT1
    /// input and output using the configured DE solution's ΔT.
    pub fn search_solar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_solar_eclipse_ut1_with_filter(
            start,
            end,
            EclipseSearchDirection::Next,
            SolarEclipseFilter::default(),
        )
    }

    /// Find the first or last matching global eclipse in a bounded TT window.
    /// Supply `start < end` in both directions. `Next` uses `(start, end]`;
    /// `Previous` uses `[start, end)`. Contacts can fall outside that window.
    pub fn search_solar_eclipse_tt_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            false,
            direction,
            filter,
            EclipseModels::default(),
        )
    }

    /// As [`Self::search_solar_eclipse_tt_with_filter`], with UT1 input and output.
    pub fn search_solar_eclipse_ut1_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            true,
            direction,
            filter,
            EclipseModels::default(),
        )
    }

    /// Global TT search with explicit deflectors and optional Shapiro delay.
    /// As in the default solver, interpolate the optical deltas, not the
    /// geometric positions. The candidate filter and root solver are unchanged.
    pub fn search_solar_eclipse_tt_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            false,
            direction,
            filter,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::search_solar_eclipse_tt_with_corrections`], with UT1 times.
    pub fn search_solar_eclipse_ut1_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            true,
            direction,
            filter,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::search_solar_eclipse_tt_with_filter`], using TLL1 to find
    /// the penumbral contacts. Model errors are returned without retrying
    /// with the circular limb. The time window still uses greatest eclipse.
    pub fn search_solar_eclipse_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        limb: &LunarLimbModel,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            false,
            direction,
            filter,
            EclipseModels::with_limb(limb),
        )
    }

    /// As [`Self::search_solar_eclipse_tt_with_limb`], with UT1 input and output.
    pub fn search_solar_eclipse_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        filter: SolarEclipseFilter<'_>,
        limb: &LunarLimbModel,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(
            start,
            end,
            true,
            direction,
            filter,
            EclipseModels::with_limb(limb),
        )
    }

    /// All global solar eclipses with greatest eclipse in `[start, end]` (TT),
    /// earliest first. Contacts can lie outside the window. Unlike the
    /// first-event search, this includes the start and scans the entire window.
    pub fn search_solar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.search_solar_eclipses_tt_with_filter(start, end, SolarEclipseFilter::default())
    }

    /// Up to `limit` global solar eclipses with greatest eclipse in
    /// `(start, end]` (TT), earliest first.
    ///
    /// Scans each candidate lunation once and stops after the requested
    /// number of matches. Use this instead of repeatedly starting a new
    /// next-event search. A valid window with no matches or a zero limit
    /// returns an empty vector. Contacts are not clipped to the window.
    pub fn search_first_solar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        limit: usize,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_first_solar_eclipses_tt(start, end, limit, GlobalSolarEvaluation::NinePoint)
    }

    fn collect_first_solar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        limit: usize,
        evaluation: GlobalSolarEvaluation,
    ) -> Result<Vec<SolarEclipse>, Error> {
        if limit == 0 {
            require_interval(start, end)?;
            return Ok(Vec::new());
        }
        let direction = EclipseSearchDirection::Next;
        let mut events = Vec::new();
        self.visit_global_solar_eclipses(
            EclipseWindow::for_direction(start, end, direction),
            false,
            direction,
            SolarEclipseFilter::default(),
            EclipseModels::default(),
            evaluation,
            |event| {
                events.push(event);
                if events.len() == limit {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            },
        )?;
        Ok(events)
    }

    /// As [`Self::search_solar_eclipses_tt`], with input and output in UT1.
    pub fn search_solar_eclipses_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.search_solar_eclipses_ut1_with_filter(start, end, SolarEclipseFilter::default())
    }

    /// All matching global solar eclipses in `[start, end]` (TT), earliest first.
    pub fn search_solar_eclipses_tt_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, false, filter, EclipseModels::default())
    }

    /// As [`Self::search_solar_eclipses_tt_with_filter`], with UT1 input and output.
    pub fn search_solar_eclipses_ut1_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, true, filter, EclipseModels::default())
    }

    /// As [`Self::search_solar_eclipses_tt_with_filter`], with TLL1
    /// penumbral contacts. Includes both endpoints; a model error aborts the scan.
    pub fn search_solar_eclipses_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
        limb: &LunarLimbModel,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(
            start,
            end,
            false,
            filter,
            EclipseModels::with_limb(limb),
        )
    }

    /// As [`Self::search_solar_eclipses_tt_with_limb`], with UT1 input and output.
    pub fn search_solar_eclipses_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        filter: SolarEclipseFilter<'_>,
        limb: &LunarLimbModel,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, true, filter, EclipseModels::with_limb(limb))
    }

    fn solve_solar_eclipse_near(
        &mut self,
        near: JulianDate,
        use_ut1: bool,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        let k = meeus_index(near);
        if !meeus_filter(k) {
            return Ok(None);
        }
        self.solve_filtered_solar_seed(
            meeus_solar_seed(k)?,
            None,
            use_ut1,
            SolarEclipseFilter::default(),
            models,
        )
    }

    /// Solve the global solar eclipse for the Meeus lunation selected by
    /// `near`, a TT instant close to the expected eclipse. This neither
    /// searches subsequent lunations nor clips contacts to a search window.
    pub fn solve_solar_eclipse_at_tt(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(near, false, EclipseModels::default())
    }

    /// As [`Self::solve_solar_eclipse_at_tt`], with input and output in UT1.
    pub fn solve_solar_eclipse_at_ut1(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(self.ut1_to_tt(near)?, true, EclipseModels::default())
    }

    /// Solve one lunation with the same correction sampling as
    /// [`Self::search_solar_eclipse_tt_with_corrections`].
    pub fn solve_solar_eclipse_at_tt_with_corrections(
        &mut self,
        near: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(near, false, EclipseModels::with_corrections(corrections)?)
    }

    /// As [`Self::solve_solar_eclipse_at_tt_with_corrections`], with UT1 times.
    pub fn solve_solar_eclipse_at_ut1_with_corrections(
        &mut self,
        near: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(
            self.ut1_to_tt(near)?,
            true,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::solve_solar_eclipse_at_tt`], using TLL1 for the first and
    /// last contact of the penumbra with the oblate Earth (P1/P4). Central
    /// axis contacts (C1/C4) are independent of the limb. A model error is
    /// returned without retrying with a circular limb.
    pub fn solve_solar_eclipse_at_tt_with_limb(
        &mut self,
        near: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(near, false, EclipseModels::with_limb(limb))
    }

    /// As [`Self::solve_solar_eclipse_at_tt_with_limb`], with UT1 times.
    pub fn solve_solar_eclipse_at_ut1_with_limb(
        &mut self,
        near: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(self.ut1_to_tt(near)?, true, EclipseModels::with_limb(limb))
    }
}

#[cfg(test)]
mod tests;
