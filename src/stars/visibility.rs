//! Taiyin's fixed-star horizon and continuous hour-angle searches.

use std::f64::consts::{PI, TAU};

use crate::event_root::{next_epoch, require_interval, sample, Evaluator, Sample};
use crate::{
    ApparentFrame, Disc, Ephemeris, Error, GeodeticObserver, HorizonEvent, HorizonOptions,
    JulianDate, MeridianTransit, RiseSet, RiseSetOutcome, StarAstrometry, TransitKind,
};

const DAY: f64 = 86_400.0;
const STEP_S: f64 = 3600.0;
const ROOT_S: f64 = 1e-9 * DAY;
const RESIDUAL_RAD: f64 = 1e-10;
const EXTREMUM_S: f64 = 0.0005;

impl Ephemeris {
    /// First rise or set of a fixed star in a bounded UT1 window. Use an
    /// explicit `HorizonOptions` with `Disc::Center`; stars have no limb here.
    /// The altitude is topocentric, with the requested refraction (if any).
    /// A near-zero endpoint may be returned, as in Taiyin's star search.
    pub fn search_star_rise_set_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        direction: RiseSet,
        options: HorizonOptions,
    ) -> Result<RiseSetOutcome, Error> {
        require_interval(start, end)?;
        if options.disc != Disc::Center {
            return Err(Error::InvalidHorizonOptions);
        }
        options.geometric_threshold()?;
        let mut evaluate = |ut1| {
            let center = self.star_horizontal_ut1(star, ut1, observer)?;
            Ok(options.observed_altitude(center.altitude_rad) - options.horizon_altitude_rad)
        };
        let outcome = altitude_crossing(start, end, direction, &mut evaluate)?;
        let mut event = |ut1| -> Result<HorizonEvent, Error> {
            let center = self.star_horizontal_ut1(star, ut1, observer)?;
            Ok(HorizonEvent {
                ut1,
                center,
                event_altitude_rad: options.observed_altitude(center.altitude_rad),
            })
        };
        Ok(match outcome {
            AltitudeCrossing::Crosses(ut1) => RiseSetOutcome::Found(event(ut1)?),
            AltitudeCrossing::Tangent(ut1) => RiseSetOutcome::Grazes(event(ut1)?),
            AltitudeCrossing::Above => RiseSetOutcome::AboveHorizon,
            AltitudeCrossing::Below => RiseSetOutcome::BelowHorizon,
            AltitudeCrossing::NotFound => RiseSetOutcome::NoRequestedCrossing,
        })
    }

    /// First upper or lower transit in a bounded UT1 window, whether or not
    /// the star is visible. Matches Taiyin's fixed-star convention: find a
    /// root of GAST + geodetic longitude − geocentric apparent right ascension
    /// at 0 or π. The returned horizon coordinates are topocentric.
    pub fn search_star_meridian_transit_ut1(
        &mut self,
        star: StarAstrometry,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        kind: TransitKind,
    ) -> Result<Option<MeridianTransit>, Error> {
        require_interval(start, end)?;
        observer.validate()?;
        let base_target = match kind {
            TransitKind::Upper => 0.0,
            TransitKind::Lower => PI,
        };
        let mut evaluate = |ut1| {
            let tt = self.ut1_to_tt(ut1)?;
            let star = self.star_apparent_tt(star, tt, ApparentFrame::TrueEquatorOfDate)?;
            let (gast, _) = self.of_date_rotations(tt).house_angles(ut1);
            Ok(signed_angle(
                gast + observer.longitude_rad - star.longitude_rad,
            ))
        };
        let transit = angle_crossing(start, end, base_target, &mut evaluate)?;
        transit
            .map(|ut1| {
                let center = self.star_horizontal_ut1(star, ut1, observer)?;
                Ok(MeridianTransit { ut1, center })
            })
            .transpose()
    }
}

fn signed_angle(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

// Taiyin visibility_angle_search.cpp: follow a continuous branch, then
// bisect the first interval containing 0 + n*2π or π + n*2π.
fn angle_crossing(
    start: JulianDate,
    end: JulianDate,
    base_target: f64,
    evaluate: &mut Evaluator<'_>,
) -> Result<Option<JulianDate>, Error> {
    let mut a = sample(start, evaluate)?;
    while a.t < end {
        let t = next_epoch(a.t, end, STEP_S)?;
        if t <= a.t {
            break;
        }
        let b = unwrap_sample(t, a.f, evaluate)?;
        let (lo, hi) = (a.f.min(b.f), a.f.max(b.f));
        let target = base_target + ((lo - base_target) / TAU).ceil() * TAU;
        if (lo..=hi).contains(&target) {
            let (mut a, mut b) = (a, b);
            for _ in 0..80 {
                let span = b.t.seconds_since(a.t);
                let mid = a.t.add_seconds(0.5 * span)?;
                let m = unwrap_sample(mid, 0.5 * (a.f + b.f), evaluate)?;
                let fm = m.f - target;
                if fm.abs() <= RESIDUAL_RAD || span <= ROOT_S {
                    return Ok(Some(mid));
                }
                if sign(a.f - target, 0.0) != sign(fm, 0.0) {
                    b = m;
                } else {
                    a = m;
                }
            }
            return Ok(Some(a.t.add_seconds(0.5 * b.t.seconds_since(a.t))?));
        }
        a = b;
    }
    Ok(None)
}

fn unwrap_sample(
    t: JulianDate,
    reference: f64,
    evaluate: &mut Evaluator<'_>,
) -> Result<Sample, Error> {
    let f = reference + signed_angle(sample(t, evaluate)?.f - reference);
    Ok(Sample { t, f })
}

#[derive(Debug, PartialEq)]
enum AltitudeCrossing {
    Crosses(JulianDate),
    Tangent(JulianDate),
    Above,
    Below,
    NotFound,
}

fn sign(y: f64, tolerance: f64) -> f64 {
    if y > tolerance {
        1.0
    } else if y < -tolerance {
        -1.0
    } else {
        0.0
    }
}

// Taiyin visibility_search.cpp without the planet/Moon-only predictors.
fn altitude_crossing(
    start: JulianDate,
    end: JulianDate,
    direction: RiseSet,
    evaluate: &mut Evaluator<'_>,
) -> Result<AltitudeCrossing, Error> {
    let first = sample(start, evaluate)?;
    let (mut min, mut max) = (first, first);
    let mut sample_alt = |t| {
        let p = sample(t, evaluate)?;
        if p.f < min.f {
            min = p;
        }
        if p.f > max.f {
            max = p;
        }
        Ok(p.f)
    };
    let mut a = first;
    let (mut previous, mut graze) = (None, None);
    let mut last_nonzero = 0.0;
    while a.t < end {
        let t = next_epoch(a.t, end, STEP_S)?;
        if t <= a.t {
            break;
        }
        let b = sample(t, &mut sample_alt)?;
        let middle = if a.f * b.f >= 0.0 {
            cell_turn(previous, a, b, &mut sample_alt)?
        } else {
            None
        };
        if let Some(mut m) = middle.filter(|m| m.f.abs() <= RESIDUAL_RAD) {
            if graze.is_none() {
                let span = b.t.seconds_since(a.t);
                let x = vertex(a, m, b, a.t);
                if (0.0..span).contains(&x) && x > 0.0 {
                    let q = sample(a.t.add_seconds(x)?, &mut sample_alt)?;
                    if q.f.abs() < m.f.abs() {
                        m = q;
                    }
                }
                graze = Some(m);
            }
        } else {
            let nodes = [a, middle.unwrap_or(b), b];
            let segment_count = if middle.is_some() { 2 } else { 1 };
            for (i, s) in nodes.windows(2).take(segment_count).enumerate() {
                let (l, r) = (s[0], s[1]);
                let rs = sign(r.f, RESIDUAL_RAD);
                if i == 0
                    && a.t != start
                    && a.f.abs() <= RESIDUAL_RAD
                    && rs != 0.0
                    && rs == sign(last_nonzero, RESIDUAL_RAD)
                {
                    graze.get_or_insert(a);
                    continue;
                }
                let defer = r.t == b.t && r.t < end && rs == 0.0;
                let ls = sign(l.f, RESIDUAL_RAD);
                let rising = r.f > l.f;
                if !defer
                    && (ls != rs || ls == 0.0)
                    && (l.f == r.f || rising == (direction == RiseSet::Rise))
                {
                    return Ok(AltitudeCrossing::Crosses(altitude_root(
                        l,
                        r,
                        &mut sample_alt,
                    )?));
                }
            }
        }
        if a.f.abs() > RESIDUAL_RAD {
            last_nonzero = a.f;
        }
        previous = Some(a);
        a = b;
    }
    Ok(if min.f > RESIDUAL_RAD {
        AltitudeCrossing::Above
    } else if max.f < -RESIDUAL_RAD {
        AltitudeCrossing::Below
    } else if min.f.abs() <= RESIDUAL_RAD || max.f.abs() <= RESIDUAL_RAD {
        AltitudeCrossing::Tangent(
            graze
                .unwrap_or(if min.f.abs() <= max.f.abs() { min } else { max })
                .t,
        )
    } else {
        AltitudeCrossing::NotFound
    })
}

fn altitude_root(
    mut a: Sample,
    mut b: Sample,
    evaluate: &mut Evaluator<'_>,
) -> Result<JulianDate, Error> {
    if a.f.abs() <= RESIDUAL_RAD {
        return Ok(a.t);
    }
    if b.f.abs() <= RESIDUAL_RAD {
        return Ok(b.t);
    }
    for _ in 0..80 {
        let span = b.t.seconds_since(a.t);
        let m = sample(a.t.add_seconds(0.5 * span)?, evaluate)?;
        if m.f.abs() <= RESIDUAL_RAD || span <= ROOT_S {
            return Ok(m.t);
        }
        if sign(a.f, 0.0) != sign(m.f, 0.0) {
            b = m;
        } else {
            a = m;
        }
    }
    a.t.add_seconds(0.5 * b.t.seconds_since(a.t))
}

fn vertex(left: Sample, mid: Sample, right: Sample, from: JulianDate) -> f64 {
    let h = mid.t.seconds_since(left.t);
    let k = right.t.seconds_since(mid.t);
    let dy_left = left.f - mid.f;
    let dy_right = right.f - mid.f;
    mid.t.seconds_since(from)
        - (h * h * dy_right - k * k * dy_left) / (2.0 * (k * dy_left + h * dy_right))
}

// Only investigate turns toward zero. A quadratic estimate and one-sided
// slopes can give an exact bracket without running the golden-section scan.
fn cell_turn(
    previous: Option<Sample>,
    a: Sample,
    b: Sample,
    evaluate: &mut Evaluator<'_>,
) -> Result<Option<Sample>, Error> {
    let span = b.t.seconds_since(a.t);
    let sa = sign(a.f, RESIDUAL_RAD);
    let toward = if sa == sign(b.f, RESIDUAL_RAD) {
        -sa
    } else {
        0.0
    };
    let crosses = |p: Sample| toward * p.f > RESIDUAL_RAD;
    if let Some(p) = previous.filter(|_| toward != 0.0) {
        let left = (a.f - p.f) / a.t.seconds_since(p.t);
        let right = (b.f - a.f) / span;
        if toward * (left - right) > 0.0 {
            let x = vertex(p, a, b, a.t);
            if x > 0.0 && x < span {
                let q = sample(a.t.add_seconds(x)?, evaluate)?;
                if crosses(q) {
                    return Ok(Some(q));
                }
            }
        }
    }
    let h = (0.2 * span).min(1.0);
    let left_first = toward * (b.f - a.f) <= 0.0;
    let (mut left, mut right) = (0.0, 0.0);
    for probe_left in [left_first, !left_first] {
        let (edge, dt) = if probe_left { (a, h) } else { (b, -h) };
        let near = edge.t.add_seconds(dt)?;
        let far = edge.t.add_seconds(2.0 * dt)?;
        if !(a.t < near && near < b.t && a.t < far && far < b.t && near != far) {
            return Ok(None);
        }
        let n = sample(near, evaluate)?;
        if crosses(n) {
            return Ok(Some(n));
        }
        let f = sample(far, evaluate)?;
        if crosses(f) {
            return Ok(Some(f));
        }
        let inward = (4.0 * (n.f - edge.f) - (f.f - edge.f)) / (2.0 * h);
        if toward != 0.0 && inward * toward <= 0.0 {
            return Ok(None);
        }
        if probe_left {
            left = inward;
        } else {
            right = -inward;
        }
    }
    if !((left > 0.0 && right < 0.0) || (left < 0.0 && right > 0.0)) {
        return Ok(None);
    }
    if toward != 0.0 {
        let x = span * (left / (left - right));
        if x > 0.0 && x < span {
            let q = sample(a.t.add_seconds(x)?, evaluate)?;
            if crosses(q) {
                return Ok(Some(q));
            }
        }
    }
    const RATIO: f64 = 0.618_033_988_749_894_9;
    let maximize = left > 0.0;
    let (mut lo, mut hi) = (0.0, span);
    let (mut x, mut y) = ((1.0 - RATIO) * span, RATIO * span);
    let mut px = sample(a.t.add_seconds(x)?, evaluate)?;
    if crosses(px) {
        return Ok(Some(px));
    }
    let mut py = sample(a.t.add_seconds(y)?, evaluate)?;
    if crosses(py) {
        return Ok(Some(py));
    }
    for _ in 0..80 {
        if hi - lo <= EXTREMUM_S {
            break;
        }
        if (px.f < py.f) == maximize {
            (lo, x, px) = (x, y, py);
            y = lo + RATIO * (hi - lo);
            py = sample(a.t.add_seconds(y)?, evaluate)?;
            if crosses(py) {
                return Ok(Some(py));
            }
        } else {
            (hi, y, py) = (y, x, px);
            x = lo + (1.0 - RATIO) * (hi - lo);
            px = sample(a.t.add_seconds(x)?, evaluate)?;
            if crosses(px) {
                return Ok(Some(px));
            }
        }
    }
    Ok(Some(if (px.f < py.f) == maximize { py } else { px }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn near_horizon_turn_finds_both_crossings_or_a_tangent() {
        let start = JulianDate::from_parts(2_451_545, 0.23).unwrap();
        let end = start.add_seconds(3600.0).unwrap();
        for peak in [31.5, 1741.0, 3568.5] {
            for (direction, offset) in [(RiseSet::Rise, -1.5), (RiseSet::Set, 1.5)] {
                let mut curve =
                    |t: JulianDate| Ok(1e-6 * (2.25 - (t.seconds_since(start) - peak).powi(2)));
                let result = altitude_crossing(start, end, direction, &mut curve).unwrap();
                let AltitudeCrossing::Crosses(t) = result else {
                    panic!("{peak}: {result:?}");
                };
                assert!((t.seconds_since(start) - (peak + offset)).abs() < ROOT_S);
            }
            let mut curve = |t: JulianDate| Ok(-1e-6 * (t.seconds_since(start) - peak).powi(2));
            let result = altitude_crossing(start, end, RiseSet::Rise, &mut curve).unwrap();
            let AltitudeCrossing::Tangent(t) = result else {
                panic!("{peak}: {result:?}");
            };
            assert!((t.seconds_since(start) - peak).abs() < EXTREMUM_S);
        }
    }

    #[test]
    fn lower_transit_crosses_the_wrapped_angle_without_triggering_an_upper_transit() {
        let start = JulianDate::from_parts(2_451_545, 0.23).unwrap();
        let end = start.add_seconds(3600.0).unwrap();
        let mut hour_angle = |t: JulianDate| {
            Ok(signed_angle(
                PI + TAU * (t.seconds_since(start) - 1170.0) / DAY,
            ))
        };
        assert!(angle_crossing(start, end, 0.0, &mut hour_angle)
            .unwrap()
            .is_none());
        let lower = angle_crossing(start, end, PI, &mut hour_angle)
            .unwrap()
            .unwrap();
        assert!((lower.seconds_since(start) - 1170.0).abs() < ROOT_S);
    }
}
