//! Bounded time-domain root refinement shared by event searches.

use crate::{Error, JulianDate};

pub(crate) const ROOT_TOLERANCE_S: f64 = 0.00005;

#[derive(Clone, Copy)]
pub(crate) struct BoundedGrid {
    pub(crate) start: JulianDate,
    pub(crate) end: JulianDate,
    pub(crate) span: f64,
    pub(crate) step: f64,
    pub(crate) count: usize,
}

impl BoundedGrid {
    pub(crate) fn new(start: JulianDate, end: JulianDate, max_step: f64) -> Result<Self, Error> {
        require_interval(start, end)?;
        let span = end.seconds_since(start) / 86_400.0;
        let count = (span / max_step).ceil();
        if !max_step.is_finite() || max_step <= 0.0 || !(1.0..=100_000.0).contains(&count) {
            return Err(Error::InvalidEventSearchStep);
        }
        Ok(Self {
            start,
            end,
            span,
            step: span / count,
            count: count as usize,
        })
    }

    pub(crate) fn offset(self, i: usize) -> f64 {
        if i == self.count {
            self.span
        } else {
            self.step * i as f64
        }
    }

    pub(crate) fn time(self, offset: f64) -> Result<JulianDate, Error> {
        if offset == self.span {
            Ok(self.end)
        } else {
            self.start.add_seconds(offset * 86_400.0)
        }
    }
}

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
