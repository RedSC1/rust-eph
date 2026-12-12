//! Port of Taiyin's bounded global extrema of apparent angular separation.
use std::f64::consts::{PI, TAU};

use crate::apparent::{direction, Motion, SUN};
use crate::event_root::BoundedGrid;
use crate::frames::dot;
use crate::{BodyPhenomena, Ephemeris, Error, JulianDate, StarAstrometry};

const RATE_TOLERANCE: f64 = 1e-12;
const TIME_TOLERANCE_DAYS: f64 = 1e-7;
const MIN_NEWTON_CURVATURE: f64 = 1e-16;
const MAX_ITERATIONS: usize = 64;

/// Mercury and Venus are evaluated using their system barycenters, as in
/// Taiyin's greatest-elongation search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InnerPlanet {
    Mercury,
    Venus,
}

impl InnerPlanet {
    pub(crate) fn target_step_radius(self) -> (i32, f64, f64) {
        match self {
            Self::Mercury => (1, 2.0, 2439.4),
            Self::Venus => (2, 5.0, 6051.8),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ElongationDirection {
    Eastern,
    Western,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GreatestElongation {
    pub time: JulianDate,
    pub elongation_rad: f64,
    /// Signed apparent longitude of the planet minus the Sun, in [-π, π).
    pub relative_longitude_rad: f64,
    pub direction: ElongationDirection,
    pub phenomena: BodyPhenomena,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AngularSeparationMinimum {
    pub time: JulianDate,
    pub separation_rad: f64,
    pub separation_rate_rad_per_day: f64,
}

#[derive(Clone, Copy)]
struct Sample {
    angle: f64,
    rate: f64,
    acceleration: f64,
    relative_longitude: f64,
}

type Evaluate<'a> = dyn FnMut(f64) -> Result<Sample, Error> + 'a;

fn unit_kinematics(m: Motion) -> Result<Motion, Error> {
    let (p, d) = direction(m.position)?;
    let dr = dot(p, m.velocity);
    let dp = std::array::from_fn(|i| (m.velocity[i] - p[i] * dr) * d.recip());
    let ddr = dot(dp, m.velocity) + dot(p, m.acceleration);
    let ddp = std::array::from_fn(|i| {
        ((m.acceleration[i] - p[i] * ddr) - dp[i] * (2.0 * dr)) * d.recip()
    });
    if !dp.iter().chain(&ddp).all(|x| x.is_finite()) {
        return Err(Error::UndefinedDirection);
    }
    Ok(Motion {
        position: p,
        velocity: dp,
        acceleration: ddp,
    })
}

fn sample_pair([a, b]: [Motion; 2]) -> Result<Sample, Error> {
    let a = unit_kinematics(a)?;
    let b = unit_kinematics(b)?;
    let cos = dot(a.position, b.position).clamp(-1.0, 1.0);
    let angle = cos.acos();
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    let (rate, acceleration) = if sin > 1e-14 {
        let dcos = dot(a.velocity, b.position) + dot(a.position, b.velocity);
        let ddcos = dot(a.acceleration, b.position)
            + 2.0 * dot(a.velocity, b.velocity)
            + dot(a.position, b.acceleration);
        (
            -dcos / sin,
            -ddcos / sin - cos * dcos * dcos / (sin * sin * sin),
        )
    } else {
        // C++ leaves the rate zero at exact alignment/antialignment.
        (0.0, 0.0)
    };
    if !angle.is_finite() || !rate.is_finite() || !acceleration.is_finite() {
        return Err(Error::UndefinedDirection);
    }
    let longitude_delta = a.position[1].atan2(a.position[0]) - b.position[1].atan2(b.position[0]);
    let relative_longitude = (longitude_delta + PI).rem_euclid(TAU) - PI;
    Ok(Sample {
        angle,
        rate,
        acceleration,
        relative_longitude,
    })
}

// sign=+1 seeks a minimum (negative -> positive derivative),
// sign=-1 a maximum. Every iteration restarts at the bracket midpoint.
fn refine_extremum(
    mut lo: f64,
    mut hi: f64,
    lower: Sample,
    upper: Sample,
    sign: f64,
    eval: &mut Evaluate<'_>,
) -> Result<f64, Error> {
    if lower.rate.abs() <= RATE_TOLERANCE {
        return Ok(lo);
    }
    if upper.rate.abs() <= RATE_TOLERANCE {
        return Ok(hi);
    }
    for _ in 0..MAX_ITERATIONS {
        let mut candidate = lo + 0.5 * (hi - lo);
        let mut sample = eval(candidate)?;
        if sample.acceleration.abs() > MIN_NEWTON_CURVATURE {
            let newton = candidate - sample.rate / sample.acceleration;
            if lo < newton && newton < hi {
                candidate = newton;
                sample = eval(candidate)?;
            }
        }
        if sample.rate.abs() <= RATE_TOLERANCE || hi - lo <= TIME_TOLERANCE_DAYS {
            return Ok(candidate);
        }
        if sign * sample.rate < 0.0 {
            lo = candidate;
        } else {
            hi = candidate;
        }
    }
    Ok(lo + 0.5 * (hi - lo))
}

fn minimize_angle(lo: f64, hi: f64, eval: &mut Evaluate<'_>) -> Result<f64, Error> {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (0.0, hi - lo);
    let mut c = b - INV_PHI * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let mut fc = eval(lo + c)?.angle;
    let mut fd = eval(lo + d)?.angle;
    for _ in 0..MAX_ITERATIONS {
        if b - a <= TIME_TOLERANCE_DAYS {
            break;
        }
        if fc > fd {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = eval(lo + d)?.angle;
        } else {
            b = d;
            d = c;
            fd = fc;
            c = b - INV_PHI * (b - a);
            fc = eval(lo + c)?.angle;
        }
    }
    Ok(lo + 0.5 * (a + b))
}

fn scan_extremum(
    grid: BoundedGrid,
    sign: f64,
    eval: &mut Evaluate<'_>,
) -> Result<Option<(f64, Sample)>, Error> {
    let mut previous_x = 0.0;
    let mut previous = eval(0.0)?;
    let mut best_root: Option<(f64, f64)> = None;
    let mut best_sampled = (0.0, previous.angle);
    for i in 1..=grid.count {
        let x = grid.offset(i);
        let sample = eval(x)?;
        if sample.angle < best_sampled.1 {
            best_sampled = (x, sample.angle);
        }
        if sign * previous.rate < 0.0 && sign * sample.rate > 0.0 {
            let root = refine_extremum(previous_x, x, previous, sample, sign, eval)?;
            let angle = eval(root)?.angle;
            if best_root.is_none_or(|(_, best)| sign * angle < sign * best) {
                best_root = Some((root, angle));
            }
        }
        previous_x = x;
        previous = sample;
    }
    let x = if let Some((root, _)) = best_root {
        root
    } else if sign < 0.0 {
        return Ok(None);
    } else if best_sampled.0 <= 0.0 || best_sampled.0 >= grid.span {
        best_sampled.0
    } else {
        // With no sign-changing bracket, follow C++'s bounded golden
        // section around the least separated sample, not another ephemeris.
        minimize_angle(
            (best_sampled.0 - grid.step).max(0.0),
            (best_sampled.0 + grid.step).min(grid.span),
            eval,
        )?
    };
    Ok(Some((x, eval(x)?)))
}

impl Ephemeris {
    pub(crate) fn angular_separation_at_ut1(
        &mut self,
        a: i32,
        b: i32,
        ut1: JulianDate,
    ) -> Result<f64, Error> {
        let tt = self.ut1_to_tt(ut1)?;
        Ok(sample_pair(self.apparent_ecliptic_pair_with_acceleration(a, b, tt)?)?.angle)
    }

    /// Largest internal apparent elongation peak in a UT1 window. A window
    /// without a bracketed peak returns `None`; coverage errors are not hidden.
    pub fn search_greatest_elongation_ut1(
        &mut self,
        planet: InnerPlanet,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<GreatestElongation>, Error> {
        let (body, step, radius) = planet.target_step_radius();
        let grid = BoundedGrid::new(start, end, step)?;
        let found = scan_extremum(grid, -1.0, &mut |x| {
            let tt = self.ut1_to_tt(grid.time(x)?)?;
            sample_pair(self.apparent_ecliptic_pair_with_acceleration(body, SUN, tt)?)
        })?;
        let Some((x, s)) = found else {
            return Ok(None);
        };
        let time = grid.time(x)?;
        let direction = if s.relative_longitude >= 0.0 {
            ElongationDirection::Eastern
        } else {
            ElongationDirection::Western
        };
        let mut phenomena = self.phenomena_ut1(body, time, radius)?;
        phenomena.solar_elongation_rad = s.angle;
        Ok(Some(GreatestElongation {
            time,
            elongation_rad: s.angle,
            relative_longitude_rad: s.relative_longitude,
            direction,
            phenomena,
        }))
    }

    fn minimum_separation(
        &mut self,
        a: i32,
        b: i32,
        grid: BoundedGrid,
        ut1: bool,
    ) -> Result<AngularSeparationMinimum, Error> {
        if a == 0 || b == 0 || a == b {
            return Err(Error::InvalidEventBodies);
        }
        let (x, s) = scan_extremum(grid, 1.0, &mut |x| {
            let t = grid.time(x)?;
            let tt = if ut1 { self.ut1_to_tt(t)? } else { t };
            sample_pair(self.apparent_ecliptic_pair_with_acceleration(a, b, tt)?)
        })?
        .ok_or(Error::EventSearchDidNotConverge)?;
        Ok(AngularSeparationMinimum {
            time: grid.time(x)?,
            separation_rad: s.angle,
            separation_rate_rad_per_day: s.rate,
        })
    }

    /// Minimum geocentric apparent great-circle separation of two bodies in
    /// a TT window. If there is no internal minimum, a window endpoint may win.
    pub fn search_minimum_angular_separation_tt(
        &mut self,
        a: i32,
        b: i32,
        start: JulianDate,
        end: JulianDate,
        max_step_days: f64,
    ) -> Result<AngularSeparationMinimum, Error> {
        self.minimum_separation(a, b, BoundedGrid::new(start, end, max_step_days)?, false)
    }

    /// Same as [Self::search_minimum_angular_separation_tt], in UT1.
    pub fn search_minimum_angular_separation_ut1(
        &mut self,
        a: i32,
        b: i32,
        start: JulianDate,
        end: JulianDate,
        max_step_days: f64,
    ) -> Result<AngularSeparationMinimum, Error> {
        self.minimum_separation(a, b, BoundedGrid::new(start, end, max_step_days)?, true)
    }

    fn minimum_body_star_separation(
        &mut self,
        body: i32,
        star: StarAstrometry,
        grid: BoundedGrid,
        ut1: bool,
    ) -> Result<AngularSeparationMinimum, Error> {
        if body == 0 {
            return Err(Error::InvalidEventBodies);
        }
        let (x, s) = scan_extremum(grid, 1.0, &mut |x| {
            let t = grid.time(x)?;
            let tt = if ut1 { self.ut1_to_tt(t)? } else { t };
            sample_pair(self.apparent_body_star_ecliptic_pair(body, star, tt)?)
        })?
        .ok_or(Error::EventSearchDidNotConverge)?;
        Ok(AngularSeparationMinimum {
            time: grid.time(x)?,
            separation_rad: s.angle,
            separation_rate_rad_per_day: s.rate,
        })
    }

    /// Minimum geocentric apparent separation of a body and a fixed star
    /// in a TT window. Supply explicit astrometry or a catalog entry's
    /// astrometry. With no interior minimum, an endpoint may be returned.
    pub fn search_minimum_body_star_angular_separation_tt(
        &mut self,
        body: i32,
        star: StarAstrometry,
        start: JulianDate,
        end: JulianDate,
        max_step_days: f64,
    ) -> Result<AngularSeparationMinimum, Error> {
        self.minimum_body_star_separation(
            body,
            star,
            BoundedGrid::new(start, end, max_step_days)?,
            false,
        )
    }

    /// Same as [Self::search_minimum_body_star_angular_separation_tt], in UT1.
    pub fn search_minimum_body_star_angular_separation_ut1(
        &mut self,
        body: i32,
        star: StarAstrometry,
        start: JulianDate,
        end: JulianDate,
        max_step_days: f64,
    ) -> Result<AngularSeparationMinimum, Error> {
        self.minimum_body_star_separation(
            body,
            star,
            BoundedGrid::new(start, end, max_step_days)?,
            true,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(step: f64) -> BoundedGrid {
        let t = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        BoundedGrid::new(t, t.add_seconds(2.0 * 86_400.0).unwrap(), step).unwrap()
    }

    #[test]
    fn refine_interior_extremum_and_keep_the_endpoint_on_a_monotonic_window() {
        let grid = grid(0.3);
        let sample = |x: f64| {
            Ok(Sample {
                angle: 1.0 + (x - 0.81).powi(2),
                rate: 2.0 * (x - 0.81),
                acceleration: 2.0,
                relative_longitude: 0.0,
            })
        };
        let (x, _) = scan_extremum(grid, 1.0, &mut { sample }).unwrap().unwrap();
        assert!((x - 0.81).abs() < 1e-10);
        assert!(scan_extremum(grid, -1.0, &mut { sample })
            .unwrap()
            .is_none());
        let mut monotonic = |x: f64| {
            Ok(Sample {
                angle: 3.0 - x,
                rate: -1.0,
                acceleration: 0.0,
                relative_longitude: 0.0,
            })
        };
        assert_eq!(
            scan_extremum(grid, 1.0, &mut monotonic).unwrap().unwrap().0,
            2.0
        );
    }

    #[test]
    fn grazing_grid_point_uses_the_bounded_golden_section() {
        let grid = grid(1.0);
        let mut sample = |x: f64| {
            Ok(Sample {
                angle: (x - 1.0).abs(),
                rate: (x - 1.0).clamp(-1.0, 1.0),
                acceleration: 0.0,
                relative_longitude: 0.0,
            })
        };
        assert!(
            (scan_extremum(grid, 1.0, &mut sample).unwrap().unwrap().0 - 1.0).abs()
                <= TIME_TOLERANCE_DAYS
        );
    }
}
