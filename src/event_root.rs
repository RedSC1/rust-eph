//! Bounded time-domain root refinement shared by event searches.

use crate::{Error, JulianDate};

pub(crate) const ROOT_TOLERANCE_S: f64 = 0.00005;

#[derive(Clone, Copy)]
pub(crate) struct Sample {
    pub(crate) t: JulianDate,
    pub(crate) f: f64,
}

pub(crate) type Evaluator<'a> = dyn FnMut(JulianDate) -> Result<f64, Error> + 'a;

pub(crate) fn sample(t: JulianDate, eval: &mut Evaluator<'_>) -> Result<Sample, Error> {
    let f = eval(t)?;
    if !f.is_finite() {
        return Err(Error::UndefinedDirection);
    }
    Ok(Sample { t, f })
}

pub(crate) fn require_interval(start: JulianDate, end: JulianDate) -> Result<(), Error> {
    if start >= end {
        Err(Error::InvalidSearchInterval)
    } else {
        Ok(())
    }
}

pub(crate) fn next_epoch(
    start: JulianDate,
    end: JulianDate,
    step_s: f64,
) -> Result<JulianDate, Error> {
    if end.seconds_since(start) <= step_s {
        Ok(end)
    } else {
        start.add_seconds(step_s)
    }
}

/// Refine a certified continuous bracket. The first endpoint is strictly
/// before the crossing; the second is on or after it in time.
pub(crate) fn refine_root(
    mut a: Sample,
    mut b: Sample,
    eval: &mut Evaluator<'_>,
) -> Result<JulianDate, Error> {
    debug_assert!(a.f != 0.0 && (b.f == 0.0 || a.f.is_sign_positive() != b.f.is_sign_positive()));
    while b.f != 0.0 && b.t.seconds_since(a.t) > ROOT_TOLERANCE_S {
        let midpoint = a.t.add_seconds(0.5 * b.t.seconds_since(a.t))?;
        if midpoint <= a.t || midpoint >= b.t {
            break;
        }
        let m = sample(midpoint, eval)?;
        if m.f == 0.0 || a.f.is_sign_positive() != m.f.is_sign_positive() {
            b = m;
        } else {
            a = m;
        }
    }
    // Return the post-crossing side so a second (start, end] search from
    // this time does not repeat the root because of bisection roundoff.
    Ok(b.t)
}
