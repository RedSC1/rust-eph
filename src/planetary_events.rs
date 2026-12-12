//! Bounded event searches ported from Taiyin's runtime/events/event_search.cpp
//! and its safeguarded Newton/bisection solver (Apache-2.0).

use std::f64::consts::{PI, TAU};

use crate::event_root::BoundedGrid as Grid;
use crate::{Ephemeris, Error, JulianDate};

#[cfg(test)]
const DAY_SECONDS: f64 = 86_400.0;
const ANGLE_TOL: f64 = 1e-10;
const ANGLE_NUMERIC_FLOOR: f64 = 1e-9;
const MIN_RATE: f64 = 1e-8;
const STATION_TOL: f64 = 1e-12;
const MIN_ACCEL: f64 = 1e-12;
const ACCEL_STEP_DAYS: f64 = 1e-3;
const STATION_ASPECT_TOL: f64 = 1e-8;
const MAX_NEWTON_STEP_DAYS: f64 = 45.0;
const MAX_ITERATIONS: usize = 48;
const DUPLICATE_DAYS: f64 = 1e-7;

/// An instant of zero apparent geocentric longitude rate in the true ecliptic
/// of date. The input time scale (TT or UT1) also applies to `time`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LongitudeStation {
    pub time: JulianDate,
    pub longitude_rad: f64,
}

/// An exact aspect in apparent geocentric true-of-date longitudes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExactAspect {
    pub time: JulianDate,
    /// The directed longitude of body A minus body B, in [0, 2π).
    pub target_aspect_rad: f64,
}

#[derive(Clone, Copy)]
enum Scale {
    Tt,
    Ut1,
}

#[derive(Clone, Copy)]
struct AngleSample {
    angle: f64,
    rate: f64,
}

type SampleFn<'a> = dyn FnMut(f64) -> Result<AngleSample, Error> + 'a;

fn norm(angle: f64) -> f64 {
    let wrapped = angle % TAU;
    if wrapped < 0.0 {
        wrapped + TAU
    } else {
        wrapped
    }
}

fn diff(angle: f64, target: f64) -> f64 {
    norm((angle - target) + PI) - PI
}

fn target_angle(angle: f64) -> Result<f64, Error> {
    if !angle.is_finite() {
        return Err(Error::InvalidEventLongitude);
    }
    let x = norm(angle);
    Ok(if x == TAU { 0.0 } else { x })
}

fn same_target(a: f64, b: f64) -> bool {
    diff(a, b).abs() <= ANGLE_TOL
}

fn unique_aspect_targets(separations: &[f64]) -> Result<Vec<f64>, Error> {
    if separations.is_empty() {
        return Err(Error::EmptyAspectList);
    }
    let mut targets = Vec::new();
    for &angle in separations {
        let x = target_angle(angle)?;
        let separation = if x > PI { TAU - x } else { x };
        let mut push = |target| {
            if !targets
                .iter()
                .any(|&existing| same_target(existing, target))
            {
                targets.push(target);
            }
        };
        if separation.abs() <= ANGLE_TOL {
            push(0.0);
        } else if (separation - PI).abs() <= ANGLE_TOL {
            push(PI);
        } else {
            push(separation);
            push(TAU - separation);
        }
    }
    Ok(targets)
}

/// C++'s recommended mesh widths; used only when the caller omits a step.
fn recommended_step(body: i32) -> f64 {
    match body {
        301 => 0.25,
        1 | 199 => 0.5,
        2 | 299 | 4 | 499 => 1.0,
        10 | 5 | 6 => 2.0,
        7..=9 => 3.0,
        _ => 0.5,
    }
}

// The bracket has been oriented so that its lower value is nonpositive and
// its upper value is nonnegative, just as in Taiyin's solver.
fn solve(
    mut lo: f64,
    mut hi: f64,
    tol: f64,
    min_derivative: f64,
    accept_angle_floor: bool,
    mut eval: impl FnMut(f64) -> Result<Option<(f64, f64)>, Error>,
) -> Result<Option<f64>, Error> {
    let mut x = 0.5 * (lo + hi);
    for _ in 0..MAX_ITERATIONS {
        let Some((value, derivative)) = eval(x)? else {
            return Ok(None);
        };
        if value.abs() <= tol {
            return Ok(Some(x));
        }
        if value < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let mut next = 0.5 * (lo + hi);
        if derivative.abs() >= min_derivative {
            let newton =
                x - (value / derivative).clamp(-MAX_NEWTON_STEP_DAYS, MAX_NEWTON_STEP_DAYS);
            if lo < newton && newton < hi {
                next = newton;
            }
        }
        if !next.is_finite() || next == x {
            return Ok(
                (accept_angle_floor && next == x && value.abs() <= ANGLE_NUMERIC_FLOOR)
                    .then_some(x),
            );
        }
        x = next;
    }
    Ok(None)
}

fn refine_crossing(
    lo: f64,
    lower: f64,
    hi: f64,
    upper: f64,
    target: f64,
    eval: &mut SampleFn<'_>,
) -> Result<f64, Error> {
    if lower.abs() <= ANGLE_TOL {
        return Ok(lo);
    }
    if upper.abs() <= ANGLE_TOL {
        return Ok(hi);
    }
    let sign = if lower > upper { -1.0 } else { 1.0 };
    solve(lo, hi, ANGLE_TOL, MIN_RATE, true, |x| {
        let s = eval(x)?;
        Ok(Some((sign * diff(s.angle, target), sign * s.rate)))
    })?
    .ok_or(Error::EventSearchDidNotConverge)
}

fn refine_station(
    lo: f64,
    lower: f64,
    hi: f64,
    upper: f64,
    eval: &mut SampleFn<'_>,
) -> Result<Option<f64>, Error> {
    if lower.abs() <= STATION_TOL {
        return Ok(Some(lo));
    }
    if upper.abs() <= STATION_TOL {
        return Ok(Some(hi));
    }
    if lower * upper > 0.0 {
        return Ok(None);
    }
    let sign = if lower > upper { -1.0 } else { 1.0 };
    solve(lo, hi, STATION_TOL, MIN_ACCEL, false, |x| {
        let current = eval(x)?.rate;
        let before = if x - ACCEL_STEP_DAYS < lo {
            x
        } else {
            x - ACCEL_STEP_DAYS
        };
        let after = if x + ACCEL_STEP_DAYS > hi {
            x
        } else {
            x + ACCEL_STEP_DAYS
        };
        if after <= before {
            return Ok(None);
        }
        let before_rate = eval(before)?.rate;
        let after_rate = eval(after)?.rate;
        let derivative = (after_rate - before_rate) / (after - before);
        Ok(derivative
            .is_finite()
            .then_some((sign * current, sign * derivative)))
    })
}

fn append_offset(out: &mut Vec<f64>, x: f64) {
    if !out
        .last()
        .is_some_and(|last| (x - last).abs() <= DUPLICATE_DAYS)
    {
        out.push(x);
    }
}

fn scan_crossings(grid: Grid, target: f64, eval: &mut SampleFn<'_>) -> Result<Vec<f64>, Error> {
    let mut out = Vec::new();
    let mut lx = 0.0;
    let mut lower = diff(eval(lx)?.angle, target);
    if lower.abs() <= ANGLE_TOL {
        append_offset(&mut out, lx);
    }
    for i in 1..=grid.count {
        let x = grid.offset(i);
        let residual = diff(eval(x)?.angle, target);
        if residual.abs() <= ANGLE_TOL {
            append_offset(&mut out, x);
        } else if lower * residual < 0.0 && (lower - residual).abs() <= PI {
            let root = refine_crossing(lx, lower, x, residual, target, eval)?;
            append_offset(&mut out, root);
        }
        lx = x;
        lower = residual;
    }
    Ok(out)
}

fn scan_stations(
    grid: Grid,
    eval: &mut SampleFn<'_>,
    mut visit: impl FnMut(f64, f64),
) -> Result<(), Error> {
    let mut lx = 0.0;
    let mut lower = eval(lx)?.rate;
    for i in 1..=grid.count {
        let x = grid.offset(i);
        let rate = eval(x)?.rate;
        if lower.abs() <= MIN_RATE || rate.abs() <= MIN_RATE || lower * rate < 0.0 {
            if let Some(root) = refine_station(lx, lower, x, rate, eval)? {
                visit(root, eval(root)?.angle);
            }
        }
        lx = x;
        lower = rate;
    }
    Ok(())
}

fn scan_aspects(
    grid: Grid,
    targets: &[f64],
    eval: &mut SampleFn<'_>,
) -> Result<Vec<(f64, f64)>, Error> {
    let mut out: Vec<(f64, f64)> = Vec::new();
    for &target in targets {
        let mut push = |x: f64| {
            if !out
                .iter()
                .any(|&(ix, it)| (ix - x).abs() <= DUPLICATE_DAYS && same_target(it, target))
            {
                out.push((x, target));
            }
        };
        for x in scan_crossings(grid, target, eval)? {
            push(x);
        }
        // Also find a grazing hit when an aspect touches but does not cross
        // the target at a relative longitude station.
        scan_stations(grid, eval, |x, angle| {
            if diff(angle, target).abs() <= STATION_ASPECT_TOL {
                push(x);
            }
        })?;
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

#[derive(Clone, Copy)]
struct Bodies(i32, Option<i32>);

impl Bodies {
    fn grid(self, start: JulianDate, end: JulianDate, step: Option<f64>) -> Result<Grid, Error> {
        let Self(a, b) = self;
        if a == 0 || matches!(b, Some(0)) || b == Some(a) {
            return Err(Error::InvalidEventBodies);
        }
        let step = step.unwrap_or_else(|| {
            let a_step = recommended_step(a);
            b.map_or(a_step, |b| a_step.min(recommended_step(b)))
        });
        Grid::new(start, end, step)
    }

    fn sample(
        self,
        eph: &mut Ephemeris,
        scale: Scale,
        t: JulianDate,
    ) -> Result<AngleSample, Error> {
        let tt = match scale {
            Scale::Tt => t,
            Scale::Ut1 => eph.ut1_to_tt(t)?,
        };
        let (position, rate) = eph.apparent_ecliptic_tt_with_longitude_rate(self.0, tt)?;
        let angle = position.longitude_rad;
        let (angle, rate) = if let Some(b) = self.1 {
            let (other, other_rate) = eph.apparent_ecliptic_tt_with_longitude_rate(b, tt)?;
            (norm(angle - other.longitude_rad), rate - other_rate)
        } else {
            (angle, rate)
        };
        if !angle.is_finite() || !rate.is_finite() {
            return Err(Error::UndefinedDirection);
        }
        Ok(AngleSample { angle, rate })
    }
}

impl Ephemeris {
    fn body_crossings(
        &mut self,
        bodies: Bodies,
        scale: Scale,
        grid: Grid,
        target_rad: f64,
    ) -> Result<Vec<JulianDate>, Error> {
        scan_crossings(grid, target_angle(target_rad)?, &mut |x| {
            bodies.sample(self, scale, grid.time(x)?)
        })?
        .into_iter()
        .map(|x| grid.time(x))
        .collect()
    }

    /// All apparent geocentric longitude crossings in `[start, end]` (TT),
    /// ascending or descending, in the true ecliptic of date. Angles are
    /// radians. `None` chooses Taiyin's body-specific maximum sampling step
    /// in days. Use a smaller step to resolve closely spaced crossings.
    pub fn search_body_longitude_crossings_tt(
        &mut self,
        body: i32,
        target_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        let bodies = Bodies(body, None);
        self.body_crossings(
            bodies,
            Scale::Tt,
            bodies.grid(start, end, max_step_days)?,
            target_rad,
        )
    }

    /// Same as [Self::search_body_longitude_crossings_tt], in UT1.
    pub fn search_body_longitude_crossings_ut1(
        &mut self,
        body: i32,
        target_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        let bodies = Bodies(body, None);
        self.body_crossings(
            bodies,
            Scale::Ut1,
            bodies.grid(start, end, max_step_days)?,
            target_rad,
        )
    }

    /// Directional crossings of apparent longitude A minus B in
    /// `[start, end]` (TT). Use [Self::search_body_exact_aspects_tt] for both
    /// branches of unsigned separations and tangent hits.
    pub fn search_body_aspect_crossings_tt(
        &mut self,
        a: i32,
        b: i32,
        target_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        let bodies = Bodies(a, Some(b));
        self.body_crossings(
            bodies,
            Scale::Tt,
            bodies.grid(start, end, max_step_days)?,
            target_rad,
        )
    }

    /// Same as [Self::search_body_aspect_crossings_tt], in UT1.
    pub fn search_body_aspect_crossings_ut1(
        &mut self,
        a: i32,
        b: i32,
        target_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        let bodies = Bodies(a, Some(b));
        self.body_crossings(
            bodies,
            Scale::Ut1,
            bodies.grid(start, end, max_step_days)?,
            target_rad,
        )
    }

    fn body_stations(
        &mut self,
        body: i32,
        scale: Scale,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<LongitudeStation>, Error> {
        let bodies = Bodies(body, None);
        let grid = bodies.grid(start, end, max_step_days)?;
        let mut found: Vec<(f64, f64)> = Vec::new();
        scan_stations(
            grid,
            &mut |x| bodies.sample(self, scale, grid.time(x)?),
            |x, angle| {
                if !found
                    .last()
                    .is_some_and(|&(last, _)| (x - last).abs() <= DUPLICATE_DAYS)
                {
                    found.push((x, angle));
                }
            },
        )?;
        found
            .into_iter()
            .map(|(x, longitude_rad)| {
                Ok(LongitudeStation {
                    time: grid.time(x)?,
                    longitude_rad,
                })
            })
            .collect()
    }

    /// Retrograde and direct longitude stations in `[start, end]` (TT).
    pub fn search_body_longitude_stations_tt(
        &mut self,
        body: i32,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<LongitudeStation>, Error> {
        self.body_stations(body, Scale::Tt, start, end, max_step_days)
    }

    /// Same as [Self::search_body_longitude_stations_tt], in UT1.
    pub fn search_body_longitude_stations_ut1(
        &mut self,
        body: i32,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<LongitudeStation>, Error> {
        self.body_stations(body, Scale::Ut1, start, end, max_step_days)
    }

    fn exact_aspects(
        &mut self,
        bodies: Bodies,
        scale: Scale,
        grid: Grid,
        separations_rad: &[f64],
    ) -> Result<Vec<ExactAspect>, Error> {
        scan_aspects(grid, &unique_aspect_targets(separations_rad)?, &mut |x| {
            bodies.sample(self, scale, grid.time(x)?)
        })?
        .into_iter()
        .map(|(x, target_aspect_rad)| {
            Ok(ExactAspect {
                time: grid.time(x)?,
                target_aspect_rad,
            })
        })
        .collect()
    }

    /// Exact unsigned apparent longitude separations in `[start, end]`
    /// (TT), reported once per directed branch and chronologically sorted.
    /// This is an ecliptic longitude difference, not great-circle distance.
    pub fn search_body_exact_aspects_tt(
        &mut self,
        a: i32,
        b: i32,
        separations_rad: &[f64],
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<ExactAspect>, Error> {
        let bodies = Bodies(a, Some(b));
        self.exact_aspects(
            bodies,
            Scale::Tt,
            bodies.grid(start, end, max_step_days)?,
            separations_rad,
        )
    }

    /// Same as [Self::search_body_exact_aspects_tt], in UT1.
    pub fn search_body_exact_aspects_ut1(
        &mut self,
        a: i32,
        b: i32,
        separations_rad: &[f64],
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<ExactAspect>, Error> {
        let bodies = Bodies(a, Some(b));
        self.exact_aspects(
            bodies,
            Scale::Ut1,
            bodies.grid(start, end, max_step_days)?,
            separations_rad,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(step: f64) -> Grid {
        let start = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        Grid::new(start, start.add_seconds(2.0 * DAY_SECONDS).unwrap(), step).unwrap()
    }

    #[test]
    fn two_directions_wrap_and_antipode_are_distinct() {
        let grid = grid(0.5);
        // The apparent body crosses 0° going direct, then again in retrograde.
        let mut evaluate = |x: f64| {
            Ok(AngleSample {
                angle: norm((x - 0.25) * (1.75 - x) * 0.1),
                rate: (2.0 - 2.0 * x) * 0.1,
            })
        };
        let crossings = scan_crossings(grid, 0.0, &mut evaluate).unwrap();
        assert_eq!(crossings.len(), 2);
        assert!((crossings[0] - 0.25).abs() < 1e-9);
        assert!((crossings[1] - 1.75).abs() < 1e-9);
        assert!(scan_crossings(grid, PI, &mut evaluate).unwrap().is_empty());
    }

    #[test]
    fn exact_aspect_can_touch_at_a_station_without_crossing() {
        let grid = grid(0.7);
        let targets = unique_aspect_targets(&[PI / 3.0, -PI / 3.0, PI, TAU, 0.0]).unwrap();
        assert_eq!(targets.len(), 4);
        let mut evaluate = |x: f64| {
            Ok(AngleSample {
                angle: PI / 3.0 + 0.2 * (x - 0.83).powi(2),
                rate: 0.4 * (x - 0.83),
            })
        };
        assert!(scan_crossings(grid, PI / 3.0, &mut evaluate)
            .unwrap()
            .is_empty());
        let events = scan_aspects(grid, &targets, &mut evaluate).unwrap();
        assert_eq!(events.len(), 1);
        assert!((events[0].0 - 0.83).abs() < 1e-10);
        assert_eq!(events[0].1, PI / 3.0);
    }

    #[test]
    fn endpoints_are_included_and_data_failure_is_not_no_event() {
        let grid = grid(0.7);
        let events = scan_crossings(grid, 0.0, &mut |x| {
            Ok(AngleSample {
                angle: norm(x * (2.0 - x) * 0.1),
                rate: (2.0 - 2.0 * x) * 0.1,
            })
        })
        .unwrap();
        assert_eq!(events, [0.0, 2.0]);
        let failed = scan_crossings(grid, 0.0, &mut |x| {
            if x == 0.0 {
                Ok(AngleSample {
                    angle: 1.0,
                    rate: 0.2,
                })
            } else {
                Err(Error::OutOfCoverage(1))
            }
        });
        assert!(matches!(failed, Err(Error::OutOfCoverage(1))));
        assert!(matches!(
            Grid::new(grid.start, grid.end, 1e-8),
            Err(Error::InvalidEventSearchStep)
        ));
    }
}
