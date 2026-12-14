//! Bounded UT1 searches for horizon crossings and meridian transits.

use std::f64::consts::{FRAC_PI_2, TAU};

use crate::event_root::{next_epoch, refine_root, require_interval, sample, Evaluator, Sample};
use crate::solar_horizon_seed::{solar_horizon_seed, SolarHorizonSeed};
use crate::{Ephemeris, Error, GeodeticObserver, HorizontalPosition, JulianDate};

mod refraction;
pub use refraction::Refraction;
use refraction::{RefractionPath, MIN_TRUE_ALTITUDE_RAD, SKYFIELD_MAX_TRUE_RAD};

pub const SUN_MEAN_RADIUS_KM: f64 = 695_700.0;
pub const MOON_MEAN_RADIUS_KM: f64 = 1_737.4;
const MOON: i32 = 301;

const SCAN_STEP_S: f64 = 3600.0;
const EXTREMUM_TOLERANCE_S: f64 = 0.0005;
const GRAZE_TOLERANCE_RAD: f64 = 1e-11;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RiseSet {
    Rise,
    Set,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Disc {
    Center,
    /// Spherical radius used to calculate the angular semidiameter from the
    /// instantaneous topocentric range. The target's ID does not pick a radius.
    UpperLimb {
        radius_km: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizonOptions {
    /// Geometric altitude with `Refraction::None`, apparent altitude otherwise.
    /// Measured from the local tangent plane, radians; no implicit horizon dip.
    pub horizon_altitude_rad: f64,
    pub disc: Disc,
    pub refraction: Refraction,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizonEvent {
    pub ut1: JulianDate,
    /// Unrefracted topocentric body center, regardless of the disc option.
    pub center: HorizontalPosition,
    /// Altitude of the selected point in the same convention as the threshold.
    pub event_altitude_rad: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RiseSetOutcome {
    Found(HorizonEvent),
    /// Stays above the threshold within the search interval.
    AboveHorizon,
    /// Stays below the threshold within the search interval.
    BelowHorizon,
    /// A tangency, not a crossing in either direction.
    Grazes(HorizonEvent),
    /// There is a crossing in the interval, but not in the requested direction.
    NoRequestedCrossing,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TransitKind {
    Upper,
    Lower,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeridianTransit {
    pub ut1: JulianDate,
    /// Unrefracted body center; the event can occur below the horizon.
    pub center: HorizontalPosition,
}

/// Sun crossings in a 24-hour window. `None` means no crossing in that
/// direction, which also covers polar day and polar night.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarRiseSet {
    pub rise_ut1: Option<JulianDate>,
    pub set_ut1: Option<JulianDate>,
}

impl HorizonOptions {
    fn refraction_path(self) -> RefractionPath {
        match self.disc {
            Disc::Center => RefractionPath::ObservedCenter,
            Disc::UpperLimb { .. } => RefractionPath::Visibility,
        }
    }

    pub(crate) fn geometric_threshold(self) -> Result<f64, Error> {
        self.geometric_threshold_with_path(self.refraction_path())
    }

    fn geometric_threshold_with_path(self, path: RefractionPath) -> Result<f64, Error> {
        let threshold = self.horizon_altitude_rad;
        if !(-FRAC_PI_2 < threshold && threshold < FRAC_PI_2)
            || matches!(self.disc, Disc::UpperLimb { radius_km } if !radius_km.is_finite() || radius_km <= 0.0)
        {
            return Err(Error::InvalidHorizonOptions);
        }
        if self.refraction == Refraction::None {
            return Ok(threshold);
        }
        self.refraction.validate()?;
        let apparent = |altitude| self.refraction.apparent(altitude, path);
        let min = apparent(MIN_TRUE_ALTITUDE_RAD);
        if !min.is_finite() {
            return Err(Error::InvalidHorizonOptions);
        }
        if threshold < min {
            return Err(Error::RefractionOutsideModel);
        }
        let hi = if matches!(self.refraction, Refraction::Skyfield { .. }) {
            if threshold > SKYFIELD_MAX_TRUE_RAD {
                // Skyfield jumps back to the uncorrected value above 89.9°.
                // Do not silently choose a root in the overlapping range.
                if threshold <= apparent(SKYFIELD_MAX_TRUE_RAD) {
                    return Err(Error::RefractionOutsideModel);
                }
                return Ok(threshold);
            }
            SKYFIELD_MAX_TRUE_RAD
        } else {
            FRAC_PI_2
        };
        // Invert the requested altitude once. Sampling a piecewise refraction
        // correction would turn its -1° discontinuity into a false crossing.
        let (mut lo, mut hi) = (MIN_TRUE_ALTITUDE_RAD, hi);
        for _ in 0..56 {
            let mid = (lo + hi) * 0.5;
            let value = apparent(mid);
            if !value.is_finite() {
                return Err(Error::InvalidHorizonOptions);
            }
            if value < threshold {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok((lo + hi) * 0.5)
    }

    /// Forward observed altitude, with Taiyin's no-correction region below -1°.
    pub(crate) fn observed_altitude(self, geometric: f64) -> f64 {
        self.refraction.apparent(geometric, self.refraction_path())
    }

    fn geometric_limb(self, position: HorizontalPosition) -> Result<f64, Error> {
        match self.disc {
            Disc::Center => Ok(position.altitude_rad),
            Disc::UpperLimb { radius_km } => {
                let ratio = radius_km / position.distance_km;
                if !(0.0..1.0).contains(&ratio) {
                    return Err(Error::InvalidHorizonOptions);
                }
                Ok((position.altitude_rad + ratio.asin()).min(FRAC_PI_2))
            }
        }
    }
}

impl Ephemeris {
    /// Taiyin's paired solar Fast2 method. Searches `(center_ut1 - 12 h,
    /// center_ut1 + 12 h]`. The normal path uses two position evaluations
    /// per event (three with refraction); uncertain cases use the bounded
    /// horizon search with the same ephemeris and options. Use
    /// [`Self::search_rise_set_ut1`] for full topocentric accuracy or for a
    /// different window.
    pub fn solar_rise_set_fast_ut1(
        &mut self,
        center_ut1: JulianDate,
        observer: GeodeticObserver,
        options: HorizonOptions,
    ) -> Result<SolarRiseSet, Error> {
        const DAY: f64 = 86400.;
        options.geometric_threshold_with_path(RefractionPath::Visibility)?;
        let start = center_ut1.add_seconds(-DAY * 0.5)?;
        let end = center_ut1.add_seconds(DAY * 0.5)?;
        let mut one = |direction| {
            if observer.latitude_rad.abs() <= 65_f64.to_radians() {
                match self.solar_fast2_event(start, end, observer, options, direction) {
                    Ok(Some(t)) => return Ok(Some(t)),
                    Ok(None) | Err(Error::OutOfCoverage(_)) => (),
                    Err(err) => return Err(err),
                }
            }
            match self.search_rise_set_ut1(
                crate::apparent::SUN,
                start,
                end,
                observer,
                direction,
                options,
            )? {
                RiseSetOutcome::Found(event) => Ok(Some(event.ut1)),
                _ => Ok(None),
            }
        };
        Ok(SolarRiseSet {
            rise_ut1: one(RiseSet::Rise)?,
            set_ut1: one(RiseSet::Set)?,
        })
    }

    fn solar_fast2_event(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: HorizonOptions,
        direction: RiseSet,
    ) -> Result<Option<JulianDate>, Error> {
        const DAY: f64 = 86400.;
        let start_tt = self.ut1_to_tt(start)?;
        let end_tt = self.ut1_to_tt(end)?;
        if !observer.longitude_rad.is_finite() {
            return Err(Error::InvalidObserver);
        }
        let offset = (observer.longitude_rad / TAU).rem_euclid(1.) * DAY;
        let (day, fraction) = start_tt.add_seconds(offset)?.parts();
        let noon_index = day + (fraction + 0.5).floor() as i64;
        let lat = observer.latitude_rad;
        let seed = |index| -> Result<Option<JulianDate>, Error> {
            let noon = JulianDate::from_parts(index, 0.)?.add_seconds(-offset)?;
            let SolarHorizonSeed::Crosses {
                equation_of_time_hours,
                hour_angle_hours,
            } = solar_horizon_seed(noon, lat, options.horizon_altitude_rad)
            else {
                return Ok(None);
            };
            let signed_angle = if direction == RiseSet::Rise {
                -hour_angle_hours
            } else {
                hour_angle_hours
            };
            let hour = -equation_of_time_hours + signed_angle;
            Ok(Some(noon.add_seconds(hour * 3600.)?))
        };
        let Some(first) = seed(noon_index)? else {
            return Ok(None);
        };
        let past = start_tt.seconds_since(first);
        let mut solve = |mut t: JulianDate| -> Result<Option<JulianDate>, Error> {
            let refract = options.refraction != Refraction::None;
            for _ in 0..if refract { 3 } else { 2 } {
                if t < start_tt || t > end_tt {
                    return Ok(None);
                }
                let ut = self.tt_to_ut1(t)?;
                let (altitude, distance, slope) =
                    self.fast_solar_horizon_sample(ut, t, observer)?;
                let limb = options.geometric_limb(HorizontalPosition {
                    altitude_rad: altitude,
                    distance_km: distance,
                    azimuth_rad: None,
                    light_time_seconds: 0.,
                })?;
                let apparent = |a: f64| options.refraction.apparent(a, RefractionPath::Visibility);
                let derivative = if refract {
                    (apparent(limb + 1e-5) - apparent(limb - 1e-5)) / 2e-5
                } else {
                    1.
                };
                let slope = slope * derivative;
                let oriented = if direction == RiseSet::Rise {
                    slope
                } else {
                    -slope
                };
                let dt = -(apparent(limb) - options.horizon_altitude_rad) / slope * DAY;
                if !(oriented > 0.2 && dt.abs() <= 0.25 * DAY) {
                    return Ok(None);
                }
                let next = t.add_seconds(dt)?;
                if next.seconds_since(start_tt) < -0.05 * DAY
                    || next.seconds_since(end_tt) > 0.05 * DAY
                {
                    return Ok(None);
                }
                t = next;
            }
            Ok(Some(t))
        };
        // Preserve the origin-day seed selection and the one-hour past-seed
        // guard of Taiyin Fast2. A window-edge answer belongs to the full scan.
        let solved = if past <= 3600. { solve(first)? } else { None };
        let valid = |t: JulianDate| t.seconds_since(start_tt) > 1. && end_tt.seconds_since(t) > 1.;
        let mut root = solved.filter(|&t| valid(t));
        if past > 0. || solved.is_some_and(|t| t <= start_tt) {
            if let Some(next) = seed(noon_index + 1)? {
                if let Some(t) = solve(next)?.filter(|&t| valid(t)) {
                    root = Some(root.map_or(t, |prior| if prior < t { prior } else { t }));
                }
            }
        }
        root.map(|t| self.tt_to_ut1(t)).transpose()
    }

    /// First rise or set in `(start, end]`, using the selected DE solution's
    /// UT1-to-TT model. The site and supplied Earth rotation corrections are
    /// held fixed over the window. Samples never leave that window.
    /// The mesh and extremum refinement are intended for the Sun, Moon and
    /// planets, not rapidly orbiting artificial satellites.
    pub fn search_rise_set_ut1(
        &mut self,
        target: i32,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        direction: RiseSet,
        options: HorizonOptions,
    ) -> Result<RiseSetOutcome, Error> {
        self.search_rise_set_with_samples_ut1(
            target, start, end, observer, direction, options, true, None, None,
        )
    }

    // A lunar eclipse needs both directions over exactly the same few-hour
    // interval. Reuse successful exact samples, not brackets or roots.
    pub(crate) fn search_lunar_eclipse_horizon_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        options: HorizonOptions,
        mode: crate::VisibilitySearchMode,
        corrections: Option<crate::ApparentCorrections<'_>>,
    ) -> Result<[RiseSetOutcome; 2], Error> {
        let mut samples = Vec::new();
        let mut solve = |direction| {
            self.search_rise_set_with_samples_ut1(
                MOON,
                start,
                end,
                observer,
                direction,
                options,
                false,
                (mode == crate::VisibilitySearchMode::Fast).then_some(&mut samples),
                corrections,
            )
        };
        Ok([solve(RiseSet::Rise)?, solve(RiseSet::Set)?])
    }

    #[allow(clippy::too_many_arguments)]
    fn search_rise_set_with_samples_ut1(
        &mut self,
        target: i32,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        direction: RiseSet,
        options: HorizonOptions,
        allow_daily_prediction: bool,
        mut samples: Option<&mut Vec<(JulianDate, f64)>>,
        corrections: Option<crate::ApparentCorrections<'_>>,
    ) -> Result<RiseSetOutcome, Error> {
        let threshold = options.geometric_threshold()?;
        let bracket = if allow_daily_prediction {
            daily_moon_bracket(
                self, target, start, end, observer, direction, options, threshold,
            )
        } else {
            None
        };
        let mut altitude = |ut1| {
            if let Some(cache) = samples.as_deref() {
                if let Some((_, f)) = cache.iter().find(|(epoch, _)| *epoch == ut1) {
                    return Ok(*f);
                }
            }
            let center = self.horizontal_ut1_configured(target, ut1, observer, corrections)?;
            let f = options.geometric_limb(center)? - threshold;
            if let Some(cache) = samples.as_deref_mut() {
                if cache.len() < 128 {
                    cache.push((ut1, f));
                }
            }
            Ok(f)
        };
        let exact_bracket = bracket.and_then(|(lo, hi)| {
            let a = sample(lo, &mut altitude).ok()?;
            let b = sample(hi, &mut altitude).ok()?;
            (crossing_direction(a, b) == Some(direction) && b.f.abs() > GRAZE_TOLERANCE_RAD)
                .then_some((a, b))
        });
        let result = match exact_bracket {
            Some((a, b)) => Crossing::Found(refine_root(a, b, &mut altitude)?),
            None => search_crossing(start, end, direction, &mut altitude)?,
        };
        let event_at = |eph: &mut Self, ut1| -> Result<HorizonEvent, Error> {
            let center = eph.horizontal_ut1_configured(target, ut1, observer, corrections)?;
            let geometric = options.geometric_limb(center)?;
            // Roundoff near the lowest supported refracted horizon is not a
            // reason to switch refraction off at the reported result.
            let geometric = match options.refraction {
                Refraction::None => geometric,
                _ => geometric.max(MIN_TRUE_ALTITUDE_RAD),
            };
            Ok(HorizonEvent {
                ut1,
                center,
                event_altitude_rad: options.observed_altitude(geometric),
            })
        };
        Ok(match result {
            Crossing::Found(t) => RiseSetOutcome::Found(event_at(self, t)?),
            Crossing::Graze(t) => RiseSetOutcome::Grazes(event_at(self, t)?),
            Crossing::Above => RiseSetOutcome::AboveHorizon,
            Crossing::Below => RiseSetOutcome::BelowHorizon,
            Crossing::OtherDirection => RiseSetOutcome::NoRequestedCrossing,
        })
    }

    /// First upper or lower local meridian transit in `(start, end]`.
    /// Solves topocentric hour angle 0 or π, not the maximum or minimum
    /// altitude. Therefore it is independent of refraction and disc options.
    /// `None` means no such transit in this window, not an evaluation failure.
    pub fn search_meridian_transit_ut1(
        &mut self,
        target: i32,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        kind: TransitKind,
    ) -> Result<Option<MeridianTransit>, Error> {
        require_interval(start, end)?;
        let sign = if kind == TransitKind::Upper {
            1.0
        } else {
            -1.0
        };
        let mut evaluate = |ut1| {
            let tt = self.ut1_to_tt(ut1)?;
            Ok(sign
                * self
                    .horizon_geometry_at(target, ut1, tt, observer)?
                    .sin_hour_angle()?)
        };
        let mut a = sample(start, &mut evaluate)?;
        while a.t < end {
            let b = sample(next_epoch(a.t, end, SCAN_STEP_S)?, &mut evaluate)?;
            if crossing_direction(a, b) == Some(RiseSet::Rise) {
                let ut1 = refine_root(a, b, &mut evaluate)?;
                let center = self.horizontal_ut1(target, ut1, observer)?;
                return Ok(Some(MeridianTransit { ut1, center }));
            }
            a = b;
        }
        Ok(None)
    }
}

fn crossing_direction(a: Sample, b: Sample) -> Option<RiseSet> {
    if a.f < 0.0 && b.f >= 0.0 {
        Some(RiseSet::Rise)
    } else if a.f > 0.0 && b.f <= 0.0 {
        Some(RiseSet::Set)
    } else {
        None
    }
}

// This proxy is used only for bracket selection. Match the nine-point daily
// basis in Taiyin and reconstruct the same hourly grid before refining.
fn daily_basis(x: f64) -> [f64; 9] {
    let (s, c) = (TAU * 1.00273790935 * x).sin_cos();
    let x2 = x * x;
    [1., x, x2, c, s, x * c, x * s, x2 * c, x2 * s]
}

fn fit_daily_curve(a: &mut [[f64; 10]; 9]) -> Option<()> {
    for i in 0..9 {
        let mut p = i;
        for j in i + 1..9 {
            if a[j][i].abs() > a[p][i].abs() {
                p = j;
            }
        }
        if a[p][i].abs() <= 1e-13 {
            return None;
        }
        a.swap(i, p);
        let divisor = a[i][i];
        for elem in &mut a[i][i..] {
            *elem /= divisor;
        }
        let pivot = a[i];
        for (r, row) in a.iter_mut().enumerate() {
            if r != i {
                let factor = row[i];
                for (elem, p) in row[i..].iter_mut().zip(&pivot[i..]) {
                    *elem -= factor * p;
                }
            }
        }
    }
    Some(())
}

#[allow(clippy::too_many_arguments)]
fn daily_moon_bracket(
    eph: &mut Ephemeris,
    target: i32,
    start: JulianDate,
    end: JulianDate,
    observer: GeodeticObserver,
    direction: RiseSet,
    options: HorizonOptions,
    threshold: f64,
) -> Option<(JulianDate, JulianDate)> {
    const DAY: f64 = 86400.;
    let guard = 0.2_f64.to_radians();
    let span = end.seconds_since(start) / DAY;
    if target != MOON
        || !(0.95..=1.05).contains(&span)
        || !matches!(
            options.refraction,
            Refraction::None | Refraction::Bennett { .. }
        )
        || observer.latitude_rad.abs() > 65_f64.to_radians()
        || options.horizon_altitude_rad.abs() > 2_f64.to_radians()
        || matches!(options.disc, Disc::UpperLimb { radius_km } if radius_km > 5000.)
    {
        return None;
    }
    // Keep the legacy scan at coverage and file-selection boundaries. Only
    // the OPM2 provider currently opts into the predictor; the SPK provider
    // can have overlapping, independently selected descriptors.
    let lo = eph.ut1_to_tt(start).ok()?.add_seconds(-3600.).ok()?;
    let hi = eph.ut1_to_tt(end).ok()?.add_seconds(3600.).ok()?;
    if !eph.opm_stencil_safe(lo, hi) {
        return None;
    }
    let mut probe = |t: JulianDate| {
        let p = eph.horizontal_ut1(target, t, observer).ok()?;
        let radius = match options.disc {
            Disc::Center => 0.,
            Disc::UpperLimb { radius_km } => (radius_km / p.distance_km).asin(),
        };
        let value = p.altitude_rad.sin() - (threshold - radius).sin();
        value.is_finite().then_some(value)
    };
    let endpoints = [(0., probe(start)?), (span, probe(end)?)];
    if endpoints.iter().any(|(_, f)| f.abs() < guard) {
        return None;
    }
    let mut matrix = [[0.; 10]; 9];
    for (i, row) in matrix.iter_mut().enumerate() {
        let t = span * (i as f64 + 0.5) / 9.;
        row[..9].copy_from_slice(&daily_basis(t - span * 0.5));
        row[9] = probe(start.add_seconds(t * DAY).ok()?)?;
    }
    fit_daily_curve(&mut matrix)?;
    let fit = |t: f64| -> f64 {
        daily_basis(t - span * 0.5)
            .into_iter()
            .zip(matrix.iter())
            .map(|(basis, row)| basis * row[9])
            .sum()
    };
    for (x, f) in endpoints {
        if fit(x).abs() < guard || (f - fit(x)).abs() > 2.0 * guard {
            return None;
        }
    }

    let mut predicted = None;
    let mut prev = fit(0.);
    let mut previous_slope = 0.;
    let dx = span / 144.;
    for i in 1..=144 {
        let t = f64::from(i) * dx;
        let y = fit(t);
        let slope = (y - prev) / dx;
        if i > 1 && slope * previous_slope <= 0. && prev.abs() < guard {
            return None;
        }
        if (y < 0.) != (prev < 0.) {
            if slope.abs() < 0.5 {
                return None;
            }
            let (mut a, mut b) = (t - dx, t);
            for _ in 0..18 {
                let m = (a + b) * 0.5;
                if (fit(m) < 0.) == (prev < 0.) {
                    a = m;
                } else {
                    b = m;
                }
            }
            if a * DAY < 120. || (span - b) * DAY < 120. {
                return None;
            }
            if (slope > 0.) == (direction == RiseSet::Rise) {
                predicted.get_or_insert((a + b) * (DAY * 0.5));
            }
        }
        prev = y;
        previous_slope = slope;
    }
    let predicted = predicted?;
    let mut lo = start;
    while lo < end {
        let hi = next_epoch(lo, end, SCAN_STEP_S).ok()?;
        if hi.seconds_since(start) >= predicted {
            return Some((lo, hi));
        }
        lo = hi;
    }
    None
}

fn edge_slopes(a: Sample, b: Sample, eval: &mut Evaluator<'_>) -> Result<(f64, f64), Error> {
    let h = (b.t.seconds_since(a.t) * 0.2).min(1.0);
    let a1 = sample(a.t.add_seconds(h)?, eval)?.f - a.f;
    let a2 = sample(a.t.add_seconds(2.0 * h)?, eval)?.f - a.f;
    let b1 = sample(b.t.add_seconds(-h)?, eval)?.f - b.f;
    let b2 = sample(b.t.add_seconds(-2.0 * h)?, eval)?.f - b.f;
    Ok(((4.0 * a1 - a2) / (2.0 * h), (b2 - 4.0 * b1) / (2.0 * h)))
}

fn extremum(
    a: Sample,
    b: Sample,
    maximize: bool,
    eval: &mut Evaluator<'_>,
) -> Result<Sample, Error> {
    const R: f64 = 0.618_033_988_749_894_9;
    let span = b.t.seconds_since(a.t);
    let (mut l, mut r) = (0.0, span);
    let (mut x, mut y) = ((1.0 - R) * span, R * span);
    let mut px = sample(a.t.add_seconds(x)?, eval)?;
    let mut py = sample(a.t.add_seconds(y)?, eval)?;
    while r - l > EXTREMUM_TOLERANCE_S {
        if (px.f < py.f) == maximize {
            (l, x, px) = (x, y, py);
            y = l + R * (r - l);
            py = sample(a.t.add_seconds(y)?, eval)?;
        } else {
            (r, y, py) = (y, x, px);
            x = l + (1.0 - R) * (r - l);
            px = sample(a.t.add_seconds(x)?, eval)?;
        }
    }
    Ok(if (px.f < py.f) == maximize { py } else { px })
}

#[derive(Debug, PartialEq)]
pub(crate) enum Crossing {
    Found(JulianDate),
    Above,
    Below,
    Graze(JulianDate),
    OtherDirection,
}

pub(crate) fn search_crossing(
    start: JulianDate,
    end: JulianDate,
    direction: RiseSet,
    eval: &mut Evaluator<'_>,
) -> Result<Crossing, Error> {
    require_interval(start, end)?;
    let mut a = sample(start, eval)?;
    let (mut min, mut max) = (a.f, a.f);
    let mut graze = None;
    let mut other_crossing = false;
    while a.t < end {
        let b = sample(next_epoch(a.t, end, SCAN_STEP_S)?, eval)?;
        (min, max) = (min.min(b.f), max.max(b.f));
        // Opposite signs require one crossing. Otherwise look for an extremum
        // within the cell (including the first/last cell, without extra coverage).
        let middle = if a.f * b.f >= 0.0 {
            let (left, right) = edge_slopes(a, b, eval)?;
            if (left > 0.0 && right < 0.0) || (left < 0.0 && right > 0.0) {
                Some(extremum(a, b, left > 0.0, eval)?)
            } else if b.f == 0.0 && right.abs() < 1e-12 {
                graze.get_or_insert(b.t);
                a = b;
                continue;
            } else {
                None
            }
        } else {
            None
        };
        if let Some(m) = middle {
            (min, max) = (min.min(m.f), max.max(m.f));
            if m.f.abs() <= GRAZE_TOLERANCE_RAD && a.f * b.f >= 0.0 {
                graze.get_or_insert(m.t);
            } else {
                for (lo, hi) in [(a, m), (m, b)] {
                    if let Some(actual) = crossing_direction(lo, hi) {
                        if actual == direction {
                            return Ok(Crossing::Found(refine_root(lo, hi, eval)?));
                        }
                        other_crossing = true;
                    }
                }
            }
        } else if let Some(actual) = crossing_direction(a, b) {
            if actual == direction {
                return Ok(Crossing::Found(refine_root(a, b, eval)?));
            }
            other_crossing = true;
        }
        a = b;
    }
    Ok(
        if other_crossing || (min < -GRAZE_TOLERANCE_RAD && max > GRAZE_TOLERANCE_RAD) {
            Crossing::OtherDirection
        } else if let Some(t) = graze {
            Crossing::Graze(t)
        } else if min >= 0.0 {
            Crossing::Above
        } else if max <= 0.0 {
            Crossing::Below
        } else {
            Crossing::OtherDirection
        },
    )
}

#[cfg(test)]
#[path = "rise_set/moon_opm2_tests.rs"]
mod moon_opm2_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::event_root::ROOT_TOLERANCE_S;

    #[test]
    fn narrow_double_crossing_and_tangency_inside_one_sample_cell() {
        let start = JulianDate::from_parts(2_451_545, 0.3).unwrap();
        let end = start.add_seconds(3600.0).unwrap();
        for peak in [31.5, 1741.0, 3568.5] {
            // A 3-second visibility window, no coarse sample near the peak.
            let mut altitude = |t: JulianDate| {
                assert!(t >= start && t <= end);
                Ok(1e-8 * (2.25 - (t.seconds_since(start) - peak).powi(2)))
            };
            for (direction, offset) in [(RiseSet::Rise, -1.5), (RiseSet::Set, 1.5)] {
                let Crossing::Found(t) =
                    search_crossing(start, end, direction, &mut altitude).unwrap()
                else {
                    panic!("missed narrow crossing");
                };
                assert!((t.seconds_since(start) - (peak + offset)).abs() < ROOT_TOLERANCE_S);
            }
            let mut tangent = |t: JulianDate| Ok(-1e-8 * (t.seconds_since(start) - peak).powi(2));
            let Crossing::Graze(t) =
                search_crossing(start, end, RiseSet::Rise, &mut tangent).unwrap()
            else {
                panic!("missed tangency");
            };
            assert!((t.seconds_since(start) - peak).abs() < EXTREMUM_TOLERANCE_S);
        }
    }

    #[test]
    fn windows_are_open_at_start_and_closed_at_end() {
        let start = JulianDate::from_jd(2_451_545.0).unwrap();
        let end = start.add_seconds(20.0).unwrap();
        let mut linear = |t: JulianDate| Ok(t.seconds_since(end));
        assert_eq!(
            search_crossing(start, end, RiseSet::Rise, &mut linear).unwrap(),
            Crossing::Found(end)
        );
        assert_eq!(
            search_crossing(start, end, RiseSet::Set, &mut linear).unwrap(),
            Crossing::OtherDirection
        );
        assert_eq!(
            search_crossing(
                end,
                end.add_seconds(20.0).unwrap(),
                RiseSet::Rise,
                &mut linear
            )
            .unwrap(),
            Crossing::Above
        );
    }

    #[test]
    fn refraction_inverse_uses_the_requested_weather_and_rejects_the_cutoff_gap() {
        let mut options = HorizonOptions {
            horizon_altitude_rad: 0.0,
            disc: Disc::Center,
            refraction: Refraction::Bennett {
                pressure_hpa: 1010.0,
                temperature_c: 10.0,
            },
        };
        let true_threshold = options.geometric_threshold().unwrap();
        assert!((-0.58..-0.57).contains(&true_threshold.to_degrees()));
        assert!(options.observed_altitude(true_threshold).abs() < 1e-15);
        options.horizon_altitude_rad = (-0.5_f64).to_radians();
        assert!(matches!(
            options.geometric_threshold(),
            Err(Error::RefractionOutsideModel)
        ));
        options.refraction = Refraction::None;
        assert_eq!(
            options.geometric_threshold().unwrap(),
            options.horizon_altitude_rad
        );
    }
}
