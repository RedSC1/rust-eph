//! Taiyin's next/previous lunar occultation search for stars and bodies.
//! Smooth 1737.4 km limb by default, with no visibility clipping.

mod ground_track;
mod limb;
mod visibility;
pub use ground_track::{
    LunarOccultationGroundTrack, LunarOccultationLimitPair, LunarOccultationPolygon,
    LunarOccultationPolygonBounds, LunarOccultationPolygonVertex, LunarOccultationTrackPoint,
    LunarOccultationWhere,
};
pub use visibility::{
    LunarOccultationVisibility, OccultationHorizonDirection, OccultationVisibilityInterval,
    OccultationVisibilitySample,
};

use std::f64::consts::{PI, TAU};

use crate::eclipse_search::EclipseModels;
use crate::frames::{cross, dot, Vector};
use crate::{
    ApparentCorrections, ApparentFrame, Ephemeris, Error, GeodeticObserver, JulianDate,
    LunarLimbModel, StarAstrometry, MOON_MEAN_RADIUS_KM,
};

const DEG: f64 = PI / 180.0;
const MAX_CANDIDATES: u32 = 2048;
const SEED_WINDOW: f64 = 0.65;
const MIN_SEED_ADVANCE: f64 = 0.75;
const MEAN_LUNAR_RATE: f64 = TAU / 27.321_661_547;
const MAX_LUNAR_LATITUDE: f64 = 5.35 * DEG;
const GEOCENTRIC_LATITUDE_GATE: f64 = 0.45 * DEG;
const LOCAL_LATITUDE_GATE: f64 = 1.55 * DEG;
const PROPER_MOTION_ALLOWANCE: f64 = 10.0 * DEG;
const CONTACT_STEP: f64 = 10.0 / 1440.0;
const CONTACT_TOLERANCE: f64 = 1.0e-9;
const INV_PHI: f64 = 0.618_033_988_749_894_9;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum OccultationDirection {
    #[default]
    Forward,
    Backward,
}

/// Corrections for the candidate and contact geometry. The star is never
/// evaluated at a separate emission epoch.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OccultationPlace {
    Geometric,
    Astrometric,
    Apparent {
        aberration: bool,
        solar_deflection: bool,
    },
}

impl Default for OccultationPlace {
    fn default() -> Self {
        Self::Apparent {
            aberration: true,
            solar_deflection: true,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct StarOccultationOptions {
    pub direction: OccultationDirection,
    /// Probe at most the first lunar passage candidate, even if it misses.
    pub one_candidate: bool,
    pub place: OccultationPlace,
}

/// The same candidate and apparent-place options apply to body targets.
pub type BodyOccultationOptions = StarOccultationOptions;

/// Accept any selected category, like Taiyin. With no categories enabled,
/// accept all events (the behavior of the original four search methods).
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct LunarOccultationFilter {
    pub partial: bool,
    pub total: bool,
    pub grazing: bool,
    pub central: bool,
    pub noncentral: bool,
}

impl LunarOccultationFilter {
    fn matches(
        self,
        kind: LunarBodyOccultationKind,
        grazing: bool,
        centrality: OccultationCentrality,
    ) -> bool {
        self == Self::default()
            || (self.partial && kind == LunarBodyOccultationKind::Partial)
            || (self.total && kind == LunarBodyOccultationKind::Total)
            || (self.grazing && grazing)
            || (self.central && centrality == OccultationCentrality::Central)
            || (self.noncentral && centrality == OccultationCentrality::Noncentral)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OccultationCentrality {
    /// The geocentric Moon–target axis intersects the reference ellipsoid.
    Central,
    Noncentral,
    /// This optional classification could not be evaluated.
    Unavailable,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarStarOccultation {
    /// Minimum separation, or maximum overlap margin when using TLL1.
    pub maximum_ut1: JulianDate,
    pub ingress_ut1: JulianDate,
    pub egress_ut1: JulianDate,
    pub separation_rad: f64,
    pub moon_radius_rad: f64,
    pub margin_rad: f64,
    pub grazing: bool,
    pub centrality: OccultationCentrality,
}

/// Four geometric contacts in UT1. Only the two exterior contacts exist
/// when neither disc is fully inside the other; point targets also have no
/// separate inner contacts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarBodyOccultationContacts {
    pub c1: JulianDate,
    pub c2: Option<JulianDate>,
    pub c3: Option<JulianDate>,
    pub c4: JulianDate,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LunarBodyOccultationKind {
    Partial,
    Total,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarBodyOccultation {
    pub body_id: i32,
    pub kind: LunarBodyOccultationKind,
    /// Minimum separation, or maximum overlap margin when using TLL1.
    pub maximum_ut1: JulianDate,
    pub contacts: LunarBodyOccultationContacts,
    pub separation_rad: f64,
    pub moon_radius_rad: f64,
    pub target_radius_rad: f64,
    pub margin_rad: f64,
    pub grazing: bool,
    pub centrality: OccultationCentrality,
}

/// Apparent disk geometry at the reported epoch, in Taiyin's conventions.
/// `obscuration` is not capped at one when one disk is wholly inside the
/// other. Use `occulted_fraction` for the fraction of target area covered.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarOccultationPhenomena {
    pub angular_distance_rad: f64,
    pub diameter_ratio: f64,
    pub magnitude: f64,
    pub obscuration: f64,
    pub occulted_fraction: f64,
}

impl LunarStarOccultation {
    pub fn phenomena(&self) -> LunarOccultationPhenomena {
        occultation_phenomena(self.separation_rad, self.moon_radius_rad, 0.0)
    }
}

impl LunarBodyOccultation {
    pub fn phenomena(&self) -> LunarOccultationPhenomena {
        occultation_phenomena(
            self.separation_rad,
            self.moon_radius_rad,
            self.target_radius_rad,
        )
    }
}

fn occultation_phenomena(d: f64, moon: f64, target: f64) -> LunarOccultationPhenomena {
    let margin = moon + target - d;
    let (diameter_ratio, magnitude, obscuration, occulted_fraction) = if target > 0.0 {
        let inside = d <= (moon - target).abs();
        let overlap = if d >= moon + target {
            0.0
        } else if inside {
            let r = moon.min(target);
            PI * r * r
        } else {
            let c1 = (d * d + moon * moon - target * target) / (2.0 * d * moon);
            let c2 = (d * d + target * target - moon * moon) / (2.0 * d * target);
            moon * moon * c1.clamp(-1.0, 1.0).acos() + target * target * c2.clamp(-1.0, 1.0).acos()
                - 0.5
                    * ((-d + moon + target)
                        * (d + moon - target)
                        * (d - moon + target)
                        * (d + moon + target))
                        .max(0.0)
                        .sqrt()
        };
        let fraction = overlap / (PI * target * target);
        let obscuration = if inside {
            (moon * moon) / (target * target)
        } else {
            fraction
        };
        (
            moon / target,
            margin / (2.0 * target),
            obscuration,
            fraction.clamp(0.0, 1.0),
        )
    } else {
        let covered = if margin >= 0.0 { 1.0 } else { 0.0 };
        (0.0, covered, covered, covered)
    };
    LunarOccultationPhenomena {
        angular_distance_rad: d,
        diameter_ratio,
        magnitude,
        obscuration,
        occulted_fraction,
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationCandidate {
    pub conjunction_ut1: JulianDate,
    /// The next probe epoch in Taiyin's candidate progression.
    pub next_probe_ut1: JulianDate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationSearchResult<E> {
    pub event: Option<E>,
    pub last_candidate: Option<OccultationCandidate>,
    pub candidate_count: u32,
    pub iteration_count: u32,
    /// Number of exact separation evaluations, excluding the seed and
    /// optional centrality classification, as in Taiyin.
    pub evaluation_count: u32,
}

/// The result of a lunar occultation search for a fixed star.
pub type OccultationSearch = OccultationSearchResult<LunarStarOccultation>;
/// The result of a lunar occultation search for a solar-system body.
pub type BodyOccultationSearch = OccultationSearchResult<LunarBodyOccultation>;

impl<E> Default for OccultationSearchResult<E> {
    fn default() -> Self {
        Self {
            event: None,
            last_candidate: None,
            candidate_count: 0,
            iteration_count: 0,
            evaluation_count: 0,
        }
    }
}

impl<E> OccultationSearchResult<E> {
    fn map_event<T>(self, f: impl FnOnce(E) -> T) -> OccultationSearchResult<T> {
        OccultationSearchResult {
            event: self.event.map(f),
            last_candidate: self.last_candidate,
            candidate_count: self.candidate_count,
            iteration_count: self.iteration_count,
            evaluation_count: self.evaluation_count,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Target {
    Star(StarAstrometry),
    Body { id: i32, radius_km: f64 },
}

impl Target {
    fn body(id: i32, radius_km: f64) -> Result<Self, Error> {
        if matches!(id, 0 | 3 | 10 | 301 | 399) {
            return Err(Error::InvalidOccultationTarget);
        }
        if !radius_km.is_finite() || radius_km < 0.0 {
            return Err(Error::InvalidOccultationRadius);
        }
        Ok(Self::Body { id, radius_km })
    }

    fn is_star(self) -> bool {
        matches!(self, Self::Star(_))
    }

    fn radius_km(self) -> f64 {
        match self {
            Self::Star(_) => 0.0,
            Self::Body { radius_km, .. } => radius_km,
        }
    }
}

#[derive(Clone, Copy)]
enum Boundary {
    Outer,
    Inner,
}

#[derive(Clone, Copy)]
struct Sample {
    t: JulianDate,
    separation: f64,
    radius: f64,
    target_radius: f64,
    separation_acceleration: f64,
    limb_view: Option<crate::LunarLimbView>,
    directions: [Vector; 2],
    ranges_km: [f64; 2],
}

impl Sample {
    fn margin(self) -> f64 {
        self.contact_margin(Boundary::Outer)
    }

    fn contact_margin(self, boundary: Boundary) -> f64 {
        let radius = match boundary {
            Boundary::Outer => self.radius + self.target_radius,
            Boundary::Inner => (self.radius - self.target_radius).abs(),
        };
        radius - self.separation
    }

    fn kind_and_grazing(self) -> Option<(LunarBodyOccultationKind, bool)> {
        let margin = self.margin();
        if !margin.is_finite() || margin < 0.0 {
            return None;
        }
        let inside = self.contact_margin(Boundary::Inner);
        let kind = if inside >= 0.0 && self.radius >= self.target_radius {
            LunarBodyOccultationKind::Total
        } else {
            LunarBodyOccultationKind::Partial
        };
        let grazing = margin.abs().min(inside.abs())
            <= 1.0e-12 * 1.0_f64.max(self.radius).max(self.target_radius);
        Some((kind, grazing))
    }
}

fn days_between(a: JulianDate, b: JulianDate) -> f64 {
    let (d0, f0) = a.parts();
    let (d1, f1) = b.parts();
    (d1 - d0) as f64 + (f1 - f0)
}

fn shift(t: JulianDate, days: f64) -> Result<JulianDate, Error> {
    if !days.is_finite() || days.abs() > 20_000_001.0 {
        return Err(Error::InvalidEpoch);
    }
    let (day, fraction) = t.parts();
    let fractional = fraction + days;
    let whole = fractional.floor();
    JulianDate::from_parts(day + whole as i64, fractional - whole)
}

fn signed(mut a: f64) -> f64 {
    a += PI;
    a %= TAU;
    if a < 0.0 {
        a += TAU;
    }
    a - PI
}

fn seed_rate(relative_rate: f64) -> f64 {
    if relative_rate.is_finite() && relative_rate.abs() >= 0.05 {
        relative_rate
    } else {
        MEAN_LUNAR_RATE
    }
}

fn longitude_seed(
    t: JulianDate,
    delta: f64,
    relative_rate: f64,
    direction: f64,
) -> Result<JulianDate, Error> {
    let rate = seed_rate(relative_rate);
    let mut delta = signed(delta);
    let wrap = if direction * rate > 0.0 { TAU } else { -TAU };
    let mut dt = delta / rate;
    for _ in 0..4 {
        if direction * dt > 1.0e-6 {
            break;
        }
        delta += wrap;
        dt = delta / rate;
    }
    if !dt.is_finite() || direction * dt <= 1.0e-6 {
        return Err(Error::LunarOccultationDidNotConverge);
    }
    shift(t, dt)
}

pub(crate) fn sphere(lon: f64, lat: f64, r: f64) -> [f64; 3] {
    let (slat, clat) = lat.sin_cos();
    let (slon, clon) = lon.sin_cos();
    [r * clat * clon, r * clat * slon, r * slat]
}

fn angular_separation(a: Vector, b: Vector) -> f64 {
    // Unlike acos(dot), this resolves small angles even when the dot product
    // rounds to 1. The atan2 quadrant also preserves angles near opposition.
    let normal = cross(a, b);
    dot(normal, normal).sqrt().atan2(dot(a, b))
}

fn minimize(
    mut l: JulianDate,
    mut r: JulianDate,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<Sample, Error> {
    let mut a = sample(shift(r, -INV_PHI * days_between(l, r))?)?;
    let mut b = sample(shift(l, INV_PHI * days_between(l, r))?)?;
    for _ in 0..48 {
        if days_between(l, r) <= 1.0e-8 {
            break;
        }
        if a.separation <= b.separation {
            r = b.t;
            b = a;
            a = sample(shift(r, -INV_PHI * days_between(l, r))?)?;
        } else {
            l = a.t;
            a = b;
            b = sample(shift(l, INV_PHI * days_between(l, r))?)?;
        }
        *iterations += 1;
    }
    Ok(if a.separation <= b.separation { a } else { b })
}

// C++ starts body minima with a safeguarded Newton solve. It only uses the
// golden-section branch if the initial derivative sample is unavailable
// or Newton cannot safely converge. Both branches use the same ephemeris.
fn minimize_body(
    a: JulianDate,
    b: JulianDate,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<Sample, Error> {
    const H: f64 = 1.0e-3;
    fn derivatives(
        t: JulianDate,
        sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    ) -> Result<(Sample, f64), Error> {
        let lo = sample(shift(t, -H)?)?;
        let mut center = sample(t)?;
        let hi = sample(shift(t, H)?)?;
        let rate = (hi.separation - lo.separation) / (2.0 * H);
        center.separation_acceleration =
            (hi.separation - 2.0 * center.separation + lo.separation) / (H * H);
        Ok((center, rate))
    }
    let span = days_between(a, b);
    let Ok((mut current, mut rate)) = derivatives(shift(a, 0.5 * span)?, sample) else {
        return minimize(a, b, sample, iterations);
    };
    let mut accepted = 0;
    for _ in 0..8 {
        let acc = current.separation_acceleration;
        if !rate.is_finite() || !acc.is_finite() || acc.abs() <= 1.0e-14 {
            break;
        }
        let correction = -rate / acc;
        let Ok(next) = shift(current.t, correction) else {
            break;
        };
        if next <= a || next >= b || correction.abs() > 0.75 * span {
            break;
        }
        let (trial, trial_rate) = derivatives(next, sample)?;
        if trial.separation > current.separation {
            break;
        }
        current = trial;
        rate = trial_rate;
        accepted += 1;
        if correction.abs() < 1.0e-9 || rate.abs() < 1.0e-12 {
            *iterations += accepted;
            return Ok(current);
        }
    }
    *iterations += accepted;
    minimize(a, b, sample, iterations)
}

fn contact(
    maximum: Sample,
    direction: f64,
    boundary: Boundary,
    with_limb: bool,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<JulianDate, Error> {
    // C++ only does the curvature shortcut for body targets (which supply a
    // finite separation acceleration). Point stars start with this scan.
    let mut inside_t = maximum.t;
    let mut offset = CONTACT_STEP;
    let margin = maximum.contact_margin(boundary);
    if !margin.is_finite() || margin < 0.0 {
        return Err(Error::LunarOccultationDidNotConverge);
    }
    let acc = maximum.separation_acceleration;
    if acc.is_finite() && acc > 1.0e-14 {
        let trial = (2.0 * margin / acc).sqrt();
        if trial.is_finite() && trial > 0.0 {
            let mut trial = (1.15 * trial).clamp(CONTACT_STEP, SEED_WINDOW);
            for _ in 0..6 {
                if trial > SEED_WINDOW + 1.0e-12 {
                    break;
                }
                let t = shift(maximum.t, direction * trial)?;
                if sample(t)?.contact_margin(boundary) <= 0.0 {
                    return solve_contact(inside_t, t, boundary, with_limb, sample, iterations);
                }
                inside_t = t;
                offset = trial + CONTACT_STEP;
                trial *= 1.45;
            }
        }
    }
    while offset <= SEED_WINDOW + 1.0e-12 {
        let t = shift(maximum.t, direction * offset)?;
        if sample(t)?.contact_margin(boundary) <= 0.0 {
            return solve_contact(inside_t, t, boundary, with_limb, sample, iterations);
        }
        inside_t = t;
        offset += CONTACT_STEP;
    }
    Err(Error::LunarOccultationDidNotConverge)
}

fn solve_contact(
    inside_t: JulianDate,
    outside_t: JulianDate,
    boundary: Boundary,
    with_limb: bool,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<JulianDate, Error> {
    let mut inside = sample(inside_t)?;
    let mut outside = sample(outside_t)?;
    let margin = |s: Sample| s.contact_margin(boundary);
    if margin(inside) < 0.0 || margin(outside) > 0.0 {
        return Err(Error::LunarOccultationDidNotConverge);
    }
    for i in 0..64 {
        let width = days_between(inside.t, outside.t);
        if width.abs() <= CONTACT_TOLERANCE {
            break;
        }
        let (lo, hi) = if inside.t < outside.t {
            (inside.t, outside.t)
        } else {
            (outside.t, inside.t)
        };
        let den = margin(inside) - margin(outside);
        let secant = if den.abs() > 1.0e-16 {
            shift(inside.t, margin(inside) * width / den)
                .ok()
                .filter(|&t| t > lo && t < hi)
        } else {
            None
        };
        let t = match secant {
            Some(t) => t,
            None => shift(lo, 0.5 * days_between(lo, hi))?,
        };
        let s = sample(t)?;
        let sample_margin = margin(s);
        if sample_margin >= 0.0 {
            inside = s;
        } else {
            outside = s;
        }
        if with_limb && i < 4 {
            if let Some(newton) =
                limb::contact_newton(s, lo, hi, inside.t, outside.t, boundary, sample)?
            {
                if margin(newton) >= 0.0 {
                    inside = newton;
                } else {
                    outside = newton;
                }
            }
        }
        *iterations += 1;
    }
    shift(inside.t, 0.5 * days_between(inside.t, outside.t))
}

impl Ephemeris {
    fn occultation_sample_configured<const EARTH_ORIGIN: bool>(
        &mut self,
        target: Target,
        t: JulianDate,
        observer: Option<GeodeticObserver>,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Sample, Error> {
        let [m, s] = self.occultation_places_configured::<false, EARTH_ORIGIN>(
            target,
            t,
            observer,
            ApparentFrame::TrueEquatorOfDate,
            place,
            corrections,
        )?;
        let radius_km = target.radius_km();
        if m.range_km <= MOON_MEAN_RADIUS_KM || s.range_km <= radius_km {
            return Err(Error::ObserverOnOrInsideDisc);
        }
        let separation = angular_separation(sphere(m.lon, m.lat, 1.0), sphere(s.lon, s.lat, 1.0));
        Ok(Sample {
            t,
            separation,
            radius: (MOON_MEAN_RADIUS_KM / m.range_km).asin(),
            target_radius: (radius_km / s.range_km).asin(),
            separation_acceleration: f64::NAN,
            limb_view: None,
            directions: [m.direction, s.direction],
            ranges_km: [m.range_km, s.range_km],
        })
    }

    /// Next or previous occultation as seen from Earth's center, not the
    /// next event anywhere on Earth's surface. The start is strict at maximum;
    /// contacts can straddle it. Coverage errors are not converted to no-event.
    pub fn search_geocentric_lunar_star_occultation_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        options: StarOccultationOptions,
    ) -> Result<OccultationSearch, Error> {
        self.search_lunar_star_occultation_ut1(
            star,
            start,
            None,
            options,
            LunarOccultationFilter::default(),
        )
    }

    /// Same search at the specified observer. The result is geometric even
    /// below the horizon; darkness and visibility filtering belong to a
    /// separate calculation. This entry point uses the circular lunar limb
    /// and does not accept explicit Earth orientation offsets.
    pub fn search_local_lunar_star_occultation_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: GeodeticObserver,
        options: StarOccultationOptions,
    ) -> Result<OccultationSearch, Error> {
        self.search_lunar_star_occultation_ut1(
            star,
            start,
            Some(observer),
            options,
            LunarOccultationFilter::default(),
        )
    }

    /// Next/previous lunar occultation of an explicitly selected NAIF body
    /// as viewed from Earth's center. Supply its spherical radius in km;
    /// zero treats it as a point. The start is strict at maximum. A physical
    /// planet center is never replaced by a system barycenter.
    pub fn search_geocentric_lunar_body_occultation_ut1(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        start: JulianDate,
        options: BodyOccultationOptions,
    ) -> Result<BodyOccultationSearch, Error> {
        self.search_lunar_body_occultation_ut1(
            body_id,
            target_radius_km,
            start,
            None,
            options,
            LunarOccultationFilter::default(),
        )
    }

    /// The same smooth-limb geometry for a specified WGS84 site. Returns
    /// geometric contacts above or below the horizon; no visibility clipping,
    /// lunar terrain, refraction or explicit Earth orientation offsets.
    pub fn search_local_lunar_body_occultation_ut1(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        start: JulianDate,
        observer: GeodeticObserver,
        options: BodyOccultationOptions,
    ) -> Result<BodyOccultationSearch, Error> {
        self.search_lunar_body_occultation_ut1(
            body_id,
            target_radius_km,
            start,
            Some(observer),
            options,
            LunarOccultationFilter::default(),
        )
    }

    /// Filtered occultation search. `None` selects the view from Earth's
    /// center; `Some(observer)` selects a site. A rejected candidate counts
    /// toward `one_candidate` and is not returned as an event.
    pub fn search_lunar_star_occultation_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
        filter: LunarOccultationFilter,
    ) -> Result<OccultationSearch, Error> {
        self.search_occultation(
            Target::Star(star),
            start,
            observer,
            options,
            filter,
            EclipseModels::default(),
        )
        .map(|s| s.map_event(star_event))
    }

    /// Filtered planetary counterpart of [`Self::search_lunar_star_occultation_ut1`].
    pub fn search_lunar_body_occultation_ut1(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: BodyOccultationOptions,
        filter: LunarOccultationFilter,
    ) -> Result<BodyOccultationSearch, Error> {
        self.search_occultation(
            Target::body(body_id, target_radius_km)?,
            start,
            observer,
            options,
            filter,
            EclipseModels::default(),
        )
    }

    /// Filtered star occultation with explicit deflectors. The star is
    /// propagated to reception as usual; Shapiro delay applies only to the
    /// Moon. `options.place` must be the default apparent place. A non-default
    /// place is an error, since the explicit corrections replace that choice.
    pub fn search_lunar_star_occultation_ut1_with_corrections(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
        filter: LunarOccultationFilter,
        corrections: ApparentCorrections<'_>,
    ) -> Result<OccultationSearch, Error> {
        self.search_occultation(
            Target::Star(star),
            start,
            observer,
            options,
            filter,
            EclipseModels::with_corrections(corrections)?,
        )
        .map(|s| s.map_event(star_event))
    }

    /// As [`Self::search_lunar_star_occultation_ut1_with_corrections`], for a
    /// solar-system body. Both bodies use the specified light propagation.
    #[allow(clippy::too_many_arguments)]
    pub fn search_lunar_body_occultation_ut1_with_corrections(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: BodyOccultationOptions,
        filter: LunarOccultationFilter,
        corrections: ApparentCorrections<'_>,
    ) -> Result<BodyOccultationSearch, Error> {
        self.search_occultation(
            Target::body(body_id, target_radius_km)?,
            start,
            observer,
            options,
            filter,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// Filtered star occultation with explicit TLL1 topography. With `None`
    /// for the observer, the view is geocentric. TLL1 is used only for the
    /// overlap maximum and the contacts, not for the conjunction seed or
    /// visibility. Model errors are returned without a circular-limb retry.
    pub fn search_lunar_star_occultation_ut1_with_limb(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
        filter: LunarOccultationFilter,
        limb: &LunarLimbModel,
    ) -> Result<OccultationSearch, Error> {
        self.search_occultation(
            Target::Star(star),
            start,
            observer,
            options,
            filter,
            EclipseModels::with_limb(limb),
        )
        .map(|s| s.map_event(star_event))
    }

    /// As [`Self::search_lunar_star_occultation_ut1_with_limb`] for a body
    /// with an explicitly supplied spherical target radius, in km.
    #[allow(clippy::too_many_arguments)]
    pub fn search_lunar_body_occultation_ut1_with_limb(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: BodyOccultationOptions,
        filter: LunarOccultationFilter,
        limb: &LunarLimbModel,
    ) -> Result<BodyOccultationSearch, Error> {
        self.search_occultation(
            Target::body(body_id, target_radius_km)?,
            start,
            observer,
            options,
            filter,
            EclipseModels::with_limb(limb),
        )
    }

    /// Search for a stellar occultation using the selected limb and optical
    /// models. Explicit optics require the default apparent place.
    pub fn search_lunar_star_occultation_ut1_with_models(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
        filter: LunarOccultationFilter,
        models: EclipseModels<'_>,
    ) -> Result<OccultationSearchResult<LunarStarOccultation>, Error> {
        self.search_occultation(Target::Star(star), start, observer, options, filter, models)
            .map(|out| out.map_event(star_event))
    }

    /// Planetary counterpart of the stellar search with independently
    /// selected limb and optical models.
    pub fn search_lunar_body_occultation_ut1_with_models(
        &mut self,
        body_id: i32,
        radius_km: f64,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: BodyOccultationOptions,
        filter: LunarOccultationFilter,
        models: EclipseModels<'_>,
    ) -> Result<OccultationSearchResult<LunarBodyOccultation>, Error> {
        self.search_occultation(
            Target::body(body_id, radius_km)?,
            start,
            observer,
            options,
            filter,
            models,
        )
    }

    fn search_occultation(
        &mut self,
        target: Target,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
        filter: LunarOccultationFilter,
        models: EclipseModels<'_>,
    ) -> Result<BodyOccultationSearch, Error> {
        if let Some(site) = observer {
            site.validate()?;
            if site.earth_rotation != crate::EarthRotationCorrections::default() {
                return Err(Error::InvalidObserver);
            }
        }
        let place = options.place;
        let lunar_limb = models.limb;
        if models.corrections.is_some() && place != OccultationPlace::default() {
            return Err(Error::InvalidApparentCorrections);
        }
        let eval_seed = |eph: &mut Self, t| {
            let [m, mut s] = eph.occultation_places_configured::<true, false>(
                target,
                t,
                None,
                ApparentFrame::TrueEclipticOfDate,
                place,
                models.corrections,
            )?;
            if !m.lon_rate_per_day.is_finite() {
                return Err(Error::LunarOccultationDidNotConverge);
            }
            if !s.lon_rate_per_day.is_finite() {
                if !target.is_star() {
                    return Err(Error::LunarOccultationDidNotConverge);
                }
                s.lon_rate_per_day = 0.0;
            }
            Ok([m, s])
        };
        let latitude_gate = if observer.is_some() {
            LOCAL_LATITUDE_GATE
        } else {
            GEOCENTRIC_LATITUDE_GATE
        };
        let mut out = BodyOccultationSearch::default();
        if target.is_star() {
            let [_, s] = eval_seed(self, start)?;
            if s.lat.abs() > MAX_LUNAR_LATITUDE + latitude_gate + PROPER_MOTION_ALLOWANCE {
                return Ok(out);
            }
        }
        let direction = if options.direction == OccultationDirection::Forward {
            1.0
        } else {
            -1.0
        };
        let mut probe = shift(start, -direction * SEED_WINDOW)?;
        for _ in 0..MAX_CANDIDATES {
            let [m, s] = eval_seed(self, probe)?;
            let mut seed = longitude_seed(
                probe,
                s.lon - m.lon,
                m.lon_rate_per_day - s.lon_rate_per_day,
                direction,
            )?;
            for _ in 0..4 {
                let [m, s] = eval_seed(self, seed)?;
                let correction = (-signed(m.lon - s.lon)
                    / seed_rate(m.lon_rate_per_day - s.lon_rate_per_day))
                .clamp(-SEED_WINDOW, SEED_WINDOW);
                seed = shift(seed, correction)?;
                if correction.abs() < 1.0e-5 {
                    break;
                }
            }
            out.candidate_count += 1;
            let next = match shift(seed, direction * MIN_SEED_ADVANCE) {
                Ok(t) if direction * days_between(probe, t) > 1.0e-6 => t,
                _ => shift(probe, direction * MIN_SEED_ADVANCE)?,
            };
            out.last_candidate = Some(OccultationCandidate {
                conjunction_ut1: seed,
                next_probe_ut1: next,
            });
            let [m, s] = eval_seed(self, seed)?;
            if (m.lat - s.lat).abs() <= latitude_gate {
                let mut evaluate = |eph: &mut Self, t| {
                    let sample = eph.occultation_sample_configured::<false>(
                        target,
                        t,
                        observer,
                        place,
                        models.corrections,
                    )?;
                    out.evaluation_count += 1;
                    Ok(sample)
                };
                let a = shift(seed, -SEED_WINDOW)?;
                let b = shift(seed, SEED_WINDOW)?;
                let max = if target.is_star() {
                    minimize(a, b, &mut |t| evaluate(self, t), &mut out.iteration_count)?
                } else {
                    minimize_body(a, b, &mut |t| evaluate(self, t), &mut out.iteration_count)?
                };
                let mut evaluate = |eph: &mut Self, t| {
                    let smooth = evaluate(eph, t)?;
                    match lunar_limb {
                        Some(model) => eph.occultation_limb_sample(smooth, model),
                        None => Ok(smooth),
                    }
                };
                let max = if let Some(model) = lunar_limb {
                    let corrected = self.occultation_limb_sample(max, model)?;
                    // Coverage lives in TDB, including the retarded sample
                    // for a planet; a catalog star has no emission epoch.
                    let center = crate::tt_to_tdb(self.ut1_to_tt(max.t)?, self.tdb_model)?;
                    let guard = 2.0 * CONTACT_STEP * 86_400.0;
                    let retarded = if target.is_star() {
                        0.0
                    } else {
                        max.ranges_km[1] * crate::apparent::LIGHT_SECONDS_PER_KM
                    };
                    let can_scout = self.eclipse_scout_supports_corrections(models.corrections)
                        && self.opm_stencil_safe(
                            center.add_seconds(-guard - retarded)?,
                            center.add_seconds(guard)?,
                        );
                    limb::maximize_margin(corrected, max, a, b, model, can_scout, &mut |t| {
                        evaluate(self, t)
                    })?
                } else {
                    max
                };
                if direction * days_between(start, max.t) > 0.0 && max.margin() >= 0.0 {
                    let (kind, grazing) =
                        max.kind_and_grazing().ok_or(Error::UndefinedDirection)?;
                    // Taiyin filters before solving the contacts.
                    let centrality = match models.corrections {
                        Some(corrections) => {
                            if self
                                .corrected_occultation_axis_point(target, max.t, corrections)?
                                .is_some()
                            {
                                OccultationCentrality::Central
                            } else {
                                OccultationCentrality::Noncentral
                            }
                        }
                        None => self.occultation_centrality(target, max.t, place),
                    };
                    if !filter.matches(kind, grazing, centrality) {
                        if options.one_candidate {
                            break;
                        }
                        probe = next;
                        continue;
                    }
                    let mut evaluate = |t| evaluate(self, t);
                    let c1 = contact(
                        max,
                        -1.0,
                        Boundary::Outer,
                        lunar_limb.is_some(),
                        &mut evaluate,
                        &mut out.iteration_count,
                    )?;
                    let c4 = contact(
                        max,
                        1.0,
                        Boundary::Outer,
                        lunar_limb.is_some(),
                        &mut evaluate,
                        &mut out.iteration_count,
                    )?;
                    let inside = max.contact_margin(Boundary::Inner);
                    let (c2, c3) = if max.target_radius > 0.0 && inside >= 0.0 {
                        (
                            Some(contact(
                                max,
                                -1.0,
                                Boundary::Inner,
                                lunar_limb.is_some(),
                                &mut evaluate,
                                &mut out.iteration_count,
                            )?),
                            Some(contact(
                                max,
                                1.0,
                                Boundary::Inner,
                                lunar_limb.is_some(),
                                &mut evaluate,
                                &mut out.iteration_count,
                            )?),
                        )
                    } else {
                        (None, None)
                    };
                    out.event = Some(LunarBodyOccultation {
                        body_id: match target {
                            Target::Body { id, .. } => id,
                            Target::Star(_) => 0,
                        },
                        kind,
                        maximum_ut1: max.t,
                        contacts: LunarBodyOccultationContacts { c1, c2, c3, c4 },
                        separation_rad: max.separation,
                        moon_radius_rad: max.radius,
                        target_radius_rad: max.target_radius,
                        margin_rad: max.margin(),
                        grazing,
                        centrality,
                    });
                    return Ok(out);
                }
            }
            if options.one_candidate {
                break;
            }
            probe = next;
        }
        Ok(out)
    }

    fn occultation_centrality(
        &mut self,
        target: Target,
        t: JulianDate,
        place: OccultationPlace,
    ) -> OccultationCentrality {
        match self.occultation_axis_point(target, t, place) {
            Ok(Some(_)) => OccultationCentrality::Central,
            Ok(None) => OccultationCentrality::Noncentral,
            Err(_) => OccultationCentrality::Unavailable,
        }
    }
}

fn star_event(body: LunarBodyOccultation) -> LunarStarOccultation {
    LunarStarOccultation {
        maximum_ut1: body.maximum_ut1,
        ingress_ut1: body.contacts.c1,
        egress_ut1: body.contacts.c4,
        separation_rad: body.separation_rad,
        moon_radius_rad: body.moon_radius_rad,
        margin_rad: body.margin_rad,
        grazing: body.grazing,
        centrality: body.centrality,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn separation_resolves_nearly_coincident_and_opposite_rays() {
        let a = [1.0, 0.0, 0.0];
        assert!((angular_separation(a, [1.0, 1e-10, 0.0]) - 1e-10).abs() < 1e-16);
        assert!((PI - angular_separation(a, [-1.0, 1e-10, 0.0]) - 1e-10).abs() < 1e-15);
    }

    #[test]
    fn longitude_wrap_advances_in_both_directions() {
        let t = JulianDate::from_jd(2_451_545.0).unwrap();
        for direction in [-1.0, 1.0] {
            let seed = longitude_seed(t, 0.0, MEAN_LUNAR_RATE, direction).unwrap();
            assert!((days_between(t, seed) - direction * 27.321_661_547).abs() < 1.0e-12);
        }
        assert!(
            (days_between(t, longitude_seed(t, -358.0 * DEG, 12.0 * DEG, 1.0).unwrap())
                - 1.0 / 6.0)
                .abs()
                < 1.0e-12
        );
    }

    #[test]
    fn smooth_solver_finds_both_contacts_without_inner_contacts() {
        let t = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut sample = |date| {
            let d = days_between(t, date);
            Ok(Sample {
                t: date,
                separation: 0.001 + d * d,
                radius: 0.0026,
                target_radius: 0.0,
                separation_acceleration: f64::NAN,
                limb_view: None,
                directions: [[0.0; 3]; 2],
                ranges_km: [0.0; 2],
            })
        };
        let mut iterations = 0;
        let max = minimize(
            shift(t, -SEED_WINDOW).unwrap(),
            shift(t, SEED_WINDOW).unwrap(),
            &mut sample,
            &mut iterations,
        )
        .unwrap();
        assert!(days_between(t, max.t).abs() < 1.0e-8);
        for direction in [-1.0, 1.0] {
            let crossing = contact(
                max,
                direction,
                Boundary::Outer,
                false,
                &mut sample,
                &mut iterations,
            )
            .unwrap();
            assert!((days_between(t, crossing) - direction * 0.04).abs() < 1.0e-9);
        }
    }

    #[test]
    fn body_newton_and_curvature_search_keep_inner_and_outer_roots_distinct() {
        let t = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut sample = |date| {
            let d = days_between(t, date);
            Ok(Sample {
                t: date,
                separation: 0.001 + d * d,
                radius: 0.003,
                target_radius: 0.0004,
                separation_acceleration: f64::NAN,
                limb_view: None,
                directions: [[0.0; 3]; 2],
                ranges_km: [0.0; 2],
            })
        };
        let mut iterations = 0;
        let max = minimize_body(
            shift(t, -SEED_WINDOW).unwrap(),
            shift(t, SEED_WINDOW).unwrap(),
            &mut sample,
            &mut iterations,
        )
        .unwrap();
        assert!(days_between(t, max.t).abs() < 1.0e-10);
        assert!((max.separation_acceleration - 2.0).abs() < 1.0e-10);
        for (boundary, root) in [
            (Boundary::Outer, 0.0024_f64.sqrt()),
            (Boundary::Inner, 0.04),
        ] {
            for direction in [-1.0, 1.0] {
                let crossing = contact(
                    max,
                    direction,
                    boundary,
                    false,
                    &mut sample,
                    &mut iterations,
                )
                .unwrap();
                assert!((days_between(t, crossing) - direction * root).abs() < 1.0e-9);
            }
        }
    }
}
