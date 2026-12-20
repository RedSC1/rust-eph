//! The terminal arcs of the umbral or antumbral polygon. Ports Taiyin's
//! `append_core_horizon_curve_tt`, including the root ordering and subdivision.

use super::horizon::horizon_point;
use super::map::signed_degrees;
use super::{
    days_from, path_point, shift_days, EllipseRoot, Polynomial, RouteSample, SolarEclipsePathPoint,
    PI,
};
use crate::{Ephemeris, Error, JulianDate};

const STEP: f64 = 2.0 / 86400.0;
type Point = SolarEclipsePathPoint;

fn distance_sq(a: Point, b: Point) -> f64 {
    let mean_latitude = 0.5 * (a.latitude_deg + b.latitude_deg) * PI / 180.0;
    let dx = signed_degrees(b.longitude_deg - a.longitude_deg) * mean_latitude.cos();
    let dy = b.latitude_deg - a.latitude_deg;
    dx * dx + dy * dy
}

fn midpoint(a: JulianDate, b: JulianDate) -> Result<JulianDate, Error> {
    shift_days(a, 0.5 * days_from(b, a))
}

fn samples_at(
    eph: &mut Ephemeris,
    polynomial: &Polynomial,
    peak: JulianDate,
    tt: JulianDate,
) -> Result<[Option<Point>; 2], Error> {
    let sample = RouteSample::at(eph, polynomial, peak, tt)?;
    let ratio = sample.frame.projected_axis_ratio();
    let mut points = [None, None];
    for (point, root) in points
        .iter_mut()
        .zip([EllipseRoot::Minus, EllipseRoot::Plus])
    {
        if let Some(geo) = horizon_point(&sample, ratio, root, sample.e.l2.abs()) {
            *point = Some(path_point(eph, tt, geo)?);
        }
    }
    Ok(points)
}

fn choose_branch(branches: [Vec<Point>; 2], start: Point, end: Point) -> Vec<Point> {
    let mut best_cost = f64::INFINITY;
    let mut best = Vec::new();
    // The order matters for equal-cost candidates: use Taiyin's first winner.
    for (first, reverse_first, second) in [
        (0, false, None),
        (0, true, None),
        (1, false, None),
        (1, true, None),
        (0, false, Some((1, true))),
        (1, false, Some((0, true))),
        (0, true, Some((1, false))),
        (1, true, Some((0, false))),
    ] {
        if branches[first].is_empty() {
            continue;
        }
        let mut candidate = Vec::new();
        for (i, reverse) in [(first, reverse_first)].into_iter().chain(second) {
            let branch = &branches[i];
            if reverse {
                candidate.extend(branch.iter().rev().copied());
            } else {
                candidate.extend(branch.iter().copied());
            }
        }
        let mut length = 0.0;
        let mut largest_segment: f64 = 0.0;
        for p in candidate.windows(2) {
            let d = distance_sq(p[0], p[1]).sqrt();
            length += d;
            largest_segment = largest_segment.max(d);
        }
        let endpoint_cost = distance_sq(candidate[0], start).sqrt()
            + distance_sq(candidate[candidate.len() - 1], end).sqrt();
        let cost = 100.0 * endpoint_cost + length + 10.0 * largest_segment;
        if cost < best_cost {
            best_cost = cost;
            best = candidate;
        }
    }
    best
}

pub(super) fn cap(
    eph: &mut Ephemeris,
    polynomial: &Polynomial,
    peak: JulianDate,
    first_contact: JulianDate,
    last_contact: JulianDate,
    samples: usize,
    desired_start: Point,
    desired_end: Point,
) -> Result<Vec<Point>, Error> {
    let r = RouteSample::at(
        eph,
        polynomial,
        peak,
        midpoint(first_contact, last_contact)?,
    )?;
    let speed = r.velocity[0].hypot(r.velocity[1]);
    if !(speed > 1.0e-14) {
        return Err(Error::SolarEclipseDidNotConverge);
    }
    let half_span = (4.0 * r.e.l2.abs() / speed).clamp(10.0 / 1440.0, 60.0 / 1440.0);
    let start = shift_days(first_contact, -half_span)?;
    let end = shift_days(last_contact, half_span)?;
    let mut at = |tt| samples_at(eph, polynomial, peak, tt);
    let has_root = |roots: &[Option<Point>; 2]| roots.iter().any(Option::is_some);

    let mut t = start;
    let mut first = None;
    let mut last = None;
    loop {
        if has_root(&at(t)?) {
            first.get_or_insert(t);
            last = Some(t);
        }
        if t == end {
            break;
        }
        let next = shift_days(t, STEP)?;
        t = if next < end { next } else { end };
    }
    let (Some(mut begin), Some(mut finish)) = (first, last) else {
        return Ok(Vec::new());
    };

    let mut bad = shift_days(begin, -STEP)?;
    if bad < start {
        bad = start;
    }
    for _ in 0..32 {
        let mid = midpoint(bad, begin)?;
        if has_root(&at(mid)?) {
            begin = mid;
        } else {
            bad = mid;
        }
    }
    bad = shift_days(finish, STEP)?;
    if bad > end {
        bad = end;
    }
    for _ in 0..32 {
        let mid = midpoint(finish, bad)?;
        if has_root(&at(mid)?) {
            finish = mid;
        } else {
            bad = mid;
        }
    }

    let mut branches = [Vec::new(), Vec::new()];
    t = begin;
    loop {
        for (branch, point) in branches.iter_mut().zip(at(t)?) {
            branch.extend(point);
        }
        if t == finish {
            break;
        }
        let next = shift_days(t, STEP)?;
        t = if next < finish { next } else { finish };
    }

    let mut points = choose_branch(branches, desired_start, desired_end);
    let max_chord = 0.01_f64.max(20.0 / samples as f64);
    let max_error = 0.00025_f64.max(0.5 / samples as f64);
    let max_points = samples.clamp(32, 1024);
    for _ in 0..16 {
        let mut inserted = false;
        let mut i = 0;
        while i + 1 < points.len() && points.len() < max_points {
            let (a, b) = (points[i], points[i + 1]);
            let tt = midpoint(a.jd_tt, b.jd_tt)?;
            if tt != a.jd_tt && tt != b.jd_tt {
                let mut mid = None;
                let mut best_cost = f64::INFINITY;
                for p in at(tt)?.into_iter().flatten() {
                    let cost = distance_sq(a, p) + distance_sq(p, b);
                    if cost < best_cost {
                        best_cost = cost;
                        mid = Some(p);
                    }
                }
                if let Some(mid) = mid {
                    let chord_mid = Point {
                        latitude_deg: 0.5 * (a.latitude_deg + b.latitude_deg),
                        longitude_deg: signed_degrees(
                            a.longitude_deg
                                + 0.5 * signed_degrees(b.longitude_deg - a.longitude_deg),
                        ),
                        ..a
                    };
                    let chord = distance_sq(a, b).sqrt();
                    let error = distance_sq(mid, chord_mid).sqrt();
                    if chord > max_chord || error > max_error {
                        points.insert(i + 1, mid);
                        inserted = true;
                        i += 1;
                    }
                }
            }
            i += 1;
        }
        if !inserted {
            break;
        }
    }

    // Keep the solved epochs; snap only the geographic junctions to their
    // matching limit endpoints, as Taiyin does before closing the ring.
    if let Some(first) = points.first_mut() {
        first.latitude_deg = desired_start.latitude_deg;
        first.longitude_deg = desired_start.longitude_deg;
    }
    if let Some(last) = points.last_mut() {
        last.latitude_deg = desired_end.latitude_deg;
        last.longitude_deg = desired_end.longitude_deg;
    }
    Ok(points)
}
