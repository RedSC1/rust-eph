//! Taiyin's next/previous lunar occultation search for point stars.
//! This is the smooth 1737.4 km limb branch, with no visibility clipping.

use std::f64::consts::{PI, TAU};

use crate::frames::dot;
use crate::{
    ApparentFrame, Ephemeris, Error, GeodeticObserver, JulianDate, StarAstrometry,
    MOON_MEAN_RADIUS_KM,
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

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OccultationCentrality {
    /// The geocentric Moon–star axis intersects the reference ellipsoid.
    Central,
    Noncentral,
    /// This optional classification could not be evaluated.
    Unavailable,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarStarOccultation {
    /// Minimum center separation, not midway between the contacts.
    pub maximum_ut1: JulianDate,
    pub ingress_ut1: JulianDate,
    pub egress_ut1: JulianDate,
    pub separation_rad: f64,
    pub moon_radius_rad: f64,
    pub margin_rad: f64,
    pub grazing: bool,
    pub centrality: OccultationCentrality,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationCandidate {
    pub conjunction_ut1: JulianDate,
    /// The next probe epoch in Taiyin's candidate progression.
    pub next_probe_ut1: JulianDate,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct OccultationSearch {
    pub event: Option<LunarStarOccultation>,
    pub last_candidate: Option<OccultationCandidate>,
    pub candidate_count: u32,
    pub iteration_count: u32,
    /// Number of exact separation evaluations, excluding the seed and
    /// optional centrality classification, as in Taiyin.
    pub evaluation_count: u32,
}

#[derive(Clone, Copy)]
struct Sample {
    t: JulianDate,
    separation: f64,
    radius: f64,
}

impl Sample {
    fn margin(self) -> f64 {
        self.radius - self.separation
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

fn sphere(lon: f64, lat: f64, r: f64) -> [f64; 3] {
    let (slat, clat) = lat.sin_cos();
    let (slon, clon) = lon.sin_cos();
    [r * clat * clon, r * clat * slon, r * slat]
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

fn contact(
    maximum: Sample,
    direction: f64,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<JulianDate, Error> {
    // C++ only does the curvature shortcut for body targets (which supply a
    // finite separation acceleration). Point stars start with this scan.
    let mut inside_t = maximum.t;
    let mut offset = CONTACT_STEP;
    while offset <= SEED_WINDOW + 1.0e-12 {
        let t = shift(maximum.t, direction * offset)?;
        if sample(t)?.margin() <= 0.0 {
            return solve_contact(inside_t, t, sample, iterations);
        }
        inside_t = t;
        offset += CONTACT_STEP;
    }
    Err(Error::LunarOccultationDidNotConverge)
}

fn solve_contact(
    inside_t: JulianDate,
    outside_t: JulianDate,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
    iterations: &mut u32,
) -> Result<JulianDate, Error> {
    let mut inside = sample(inside_t)?;
    let mut outside = sample(outside_t)?;
    if inside.margin() < 0.0 || outside.margin() > 0.0 {
        return Err(Error::LunarOccultationDidNotConverge);
    }
    for _ in 0..64 {
        let width = days_between(inside.t, outside.t);
        if width.abs() <= CONTACT_TOLERANCE {
            break;
        }
        let (lo, hi) = if inside.t < outside.t {
            (inside.t, outside.t)
        } else {
            (outside.t, inside.t)
        };
        let den = inside.margin() - outside.margin();
        let secant = if den.abs() > 1.0e-16 {
            shift(inside.t, inside.margin() * width / den)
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
        if s.margin() >= 0.0 {
            inside = s;
        } else {
            outside = s;
        }
        *iterations += 1;
    }
    shift(inside.t, 0.5 * days_between(inside.t, outside.t))
}

// Same axis/ellipsoid intersection used by C++ for its centrality flag.
fn central(moon: [f64; 3], star: [f64; 3], gast: f64) -> bool {
    let d: [f64; 3] = std::array::from_fn(|i| star[i] - moon[i]);
    let inv_ratio2 = 1.0 / (0.996_647_19 * 0.996_647_19);
    let a = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] * inv_ratio2;
    let b = 2.0 * (moon[0] * d[0] + moon[1] * d[1] + moon[2] * d[2] * inv_ratio2);
    let c = moon[0] * moon[0] + moon[1] * moon[1] + moon[2] * moon[2] * inv_ratio2
        - 6_378.1366 * 6_378.1366;
    let disc = b * b - 4.0 * a * c;
    if !a.is_finite() || a <= 0.0 || !disc.is_finite() || disc < 0.0 || !gast.is_finite() {
        return false;
    }
    let root = disc.sqrt();
    let t0 = (-b - root) / (2.0 * a);
    let t1 = (-b + root) / (2.0 * a);
    let t = if t0.abs() <= t1.abs() { t0 } else { t1 };
    let x = moon[0] + d[0] * t;
    let y = moon[1] + d[1] * t;
    let (s, c) = gast.sin_cos();
    let p = (x * c + y * s).hypot(-x * s + y * c);
    p.is_finite() && p > 0.0
}

impl Ephemeris {
    /// Next or previous occultation as seen from Earth's center, not the
    /// next event anywhere on Earth's surface. The start is strict at maximum;
    /// contacts can straddle it. Coverage errors are not converted to no-event.
    pub fn search_geocentric_lunar_star_occultation_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        options: StarOccultationOptions,
    ) -> Result<OccultationSearch, Error> {
        self.search_star_occultation(star, start, None, options)
    }

    /// Same search at the specified observer. The result is geometric even
    /// below the horizon; darkness and visibility filtering belong to a
    /// separate calculation. Like Taiyin's UT1 site path, it does not use a
    /// lunar topography model or accept explicit Earth orientation offsets.
    pub fn search_local_lunar_star_occultation_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: GeodeticObserver,
        options: StarOccultationOptions,
    ) -> Result<OccultationSearch, Error> {
        observer.validate()?;
        if observer.earth_rotation != crate::EarthRotationCorrections::default() {
            return Err(Error::InvalidObserver);
        }
        self.search_star_occultation(star, start, Some(observer), options)
    }

    fn search_star_occultation(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        observer: Option<GeodeticObserver>,
        options: StarOccultationOptions,
    ) -> Result<OccultationSearch, Error> {
        let place = options.place;
        let eval_seed = |eph: &mut Self, t| {
            let [m, mut s] = eph.occultation_places::<true, false>(
                star,
                t,
                None,
                ApparentFrame::TrueEclipticOfDate,
                place,
            )?;
            if !m.lon_rate_per_day.is_finite() {
                return Err(Error::LunarOccultationDidNotConverge);
            }
            if !s.lon_rate_per_day.is_finite() {
                s.lon_rate_per_day = 0.0;
            }
            Ok([m, s])
        };
        let [_, s] = eval_seed(self, start)?;
        let latitude_gate = if observer.is_some() {
            LOCAL_LATITUDE_GATE
        } else {
            GEOCENTRIC_LATITUDE_GATE
        };
        let mut out = OccultationSearch::default();
        if s.lat.abs() > MAX_LUNAR_LATITUDE + latitude_gate + PROPER_MOTION_ALLOWANCE {
            return Ok(out);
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
                let mut evaluate = |t| {
                    let [m, s] = self.occultation_places::<false, false>(
                        star,
                        t,
                        observer,
                        ApparentFrame::TrueEquatorOfDate,
                        place,
                    )?;
                    if m.range_km <= MOON_MEAN_RADIUS_KM {
                        return Err(Error::ObserverOnOrInsideDisc);
                    }
                    let separation = dot(sphere(m.lon, m.lat, 1.0), sphere(s.lon, s.lat, 1.0))
                        .clamp(-1.0, 1.0)
                        .acos();
                    out.evaluation_count += 1;
                    Ok(Sample {
                        t,
                        separation,
                        radius: (MOON_MEAN_RADIUS_KM / m.range_km).asin(),
                    })
                };
                let max = minimize(
                    shift(seed, -SEED_WINDOW)?,
                    shift(seed, SEED_WINDOW)?,
                    &mut evaluate,
                    &mut out.iteration_count,
                )?;
                if direction * days_between(start, max.t) > 0.0 && max.margin() >= 0.0 {
                    let ingress_ut1 = contact(max, -1.0, &mut evaluate, &mut out.iteration_count)?;
                    let egress_ut1 = contact(max, 1.0, &mut evaluate, &mut out.iteration_count)?;
                    let centrality = self.star_occultation_centrality(star, max.t, place);
                    out.event = Some(LunarStarOccultation {
                        maximum_ut1: max.t,
                        ingress_ut1,
                        egress_ut1,
                        separation_rad: max.separation,
                        moon_radius_rad: max.radius,
                        margin_rad: max.margin(),
                        grazing: max.margin().abs() <= 1.0e-12,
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

    fn star_occultation_centrality(
        &mut self,
        star: StarAstrometry,
        t: JulianDate,
        place: OccultationPlace,
    ) -> OccultationCentrality {
        let Ok([m, s]) = self.occultation_places::<false, true>(
            star,
            t,
            None,
            ApparentFrame::TrueEquatorOfDate,
            place,
        ) else {
            return OccultationCentrality::Unavailable;
        };
        let Ok(tt) = self.ut1_to_tt(t) else {
            return OccultationCentrality::Unavailable;
        };
        let gast = self.greenwich_apparent_sidereal_time(t, tt);
        if central(
            sphere(m.lon, m.lat, m.range_km),
            sphere(s.lon, s.lat, s.range_km),
            gast,
        ) {
            OccultationCentrality::Central
        } else {
            OccultationCentrality::Noncentral
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
            let crossing = contact(max, direction, &mut sample, &mut iterations).unwrap();
            assert!((days_between(t, crossing) - direction * 0.04).abs() < 1.0e-9);
        }
    }
}
