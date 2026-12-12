//! Topographic occultation margin and contact refinement from Taiyin.

use super::{days_between, shift, Boundary, Sample, CONTACT_STEP, CONTACT_TOLERANCE, INV_PHI};
use crate::apparent::AU_KM;
use crate::frames::dot;
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::{ApparentFrame, Ephemeris, Error, JulianDate, LunarLimbModel};

fn ray_au(sample: Sample, body: usize) -> [f64; 3] {
    let range = sample.ranges_km[body] / AU_KM;
    sample.directions[body].map(|x| x * range)
}

fn distance_m(ray_au: [f64; 3]) -> f64 {
    (dot(ray_au, ray_au).sqrt() * AU_KM) * 1_000.0
}

impl Ephemeris {
    pub(super) fn occultation_limb_sample(
        &mut self,
        mut sample: Sample,
        limb: &LunarLimbModel,
    ) -> Result<Sample, Error> {
        // Taiyin retains the smooth radius only at exact center alignment,
        // where no target-facing position angle exists.
        if sample.separation <= 1.0e-10 {
            return Ok(sample);
        }
        let moon = ray_au(sample, 0);
        let target = ray_au(sample, 1);
        let direction = limb_direction_toward(moon, target, false)?;
        let tt = self.ut1_to_tt(sample.t)?;
        let to_body = self.lunar_limb_to_body_at(tt, ApparentFrame::TrueEquatorOfDate)?;
        let view = view_in_rotated_frame(to_body, moon.map(|x| -x), direction)?;
        let r = limb.radius_m(view)?;
        let d = distance_m(moon);
        if !(r.is_finite() && r > 0.0 && d.is_finite() && d > r) {
            return Err(Error::InvalidLunarLimbView);
        }
        sample.radius = (r / d).asin();
        Ok(sample)
    }
}

pub(super) fn maximize_margin(
    corrected: Sample,
    smooth: Sample,
    a: JulianDate,
    b: JulianDate,
    limb: &LunarLimbModel,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<Sample, Error> {
    const INTERVALS: usize = 32;
    // The 0.1% allowance covers lunar range variation in the 20-min window.
    let ceiling = limb.maximum_representable_radius_m();
    let d = distance_m(ray_au(smooth, 0));
    if ceiling.is_finite() && ceiling > 0.0 && d.is_finite() && d > ceiling {
        let upper_margin =
            (ceiling * 1.001 / d).min(1.0).asin() + smooth.target_radius - smooth.separation;
        if upper_margin.is_finite() && upper_margin < 0.0 {
            return Ok(corrected);
        }
    }
    let (start, end) = (
        shift(smooth.t, -CONTACT_STEP)?,
        shift(smooth.t, CONTACT_STEP)?,
    );
    let scan_start = if a > start { a } else { start };
    let scan_end = if b < end { b } else { end };
    if scan_end <= scan_start {
        return Ok(corrected);
    }

    let mut samples = [corrected; INTERVALS + 1];
    let mut best = corrected;
    let mut best_index = 0;
    let span = days_between(scan_start, scan_end);
    for (i, s) in samples.iter_mut().enumerate() {
        let t = shift(scan_start, span * (i as f64 / INTERVALS as f64))?;
        if days_between(smooth.t, t).abs() > 1e-12 {
            *s = sample(t)?;
        }
        if i == 0 || s.margin() > best.margin() {
            best = *s;
            best_index = i;
        }
    }
    if best_index == 0 || best_index == INTERVALS {
        return Ok(best);
    }

    let mut a = samples[best_index - 1].t;
    let mut b = samples[best_index + 1].t;
    let mut f1 = sample(shift(b, -INV_PHI * days_between(a, b))?)?;
    let mut f2 = sample(shift(a, INV_PHI * days_between(a, b))?)?;
    for _ in 0..20 {
        if days_between(a, b) <= CONTACT_TOLERANCE {
            break;
        }
        if f1.margin() >= f2.margin() {
            b = f2.t;
            f2 = f1;
            f1 = sample(shift(b, -INV_PHI * days_between(a, b))?)?;
        } else {
            a = f1.t;
            f1 = f2;
            f2 = sample(shift(a, INV_PHI * days_between(a, b))?)?;
        }
    }
    if f1.margin() > best.margin() {
        best = f1;
    }
    if f2.margin() > best.margin() {
        best = f2;
    }
    Ok(best)
}

pub(super) fn contact_newton(
    point: Sample,
    lo: JulianDate,
    hi: JulianDate,
    inside: JulianDate,
    outside: JulianDate,
    boundary: Boundary,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<Option<Sample>, Error> {
    let step =
        (0.5 / 86_400.0_f64).min(0.2 * days_between(lo, point.t).min(days_between(point.t, hi)));
    if !step.is_finite() || step <= 0.0 {
        return Ok(None);
    }
    let minus = shift(point.t, -step)?;
    let plus = shift(point.t, step)?;
    if minus <= lo || plus >= hi {
        return Ok(None);
    }
    let minus = sample(minus)?.contact_margin(boundary);
    let plus = sample(plus)?.contact_margin(boundary);
    let slope = (plus - minus) / (2.0 * step);
    if !slope.is_finite() || slope.abs() <= 1e-12 {
        return Ok(None);
    }

    let margin = point.contact_margin(boundary);
    let Ok(t) = shift(point.t, -margin / slope) else {
        return Ok(None);
    };
    let (lo, hi) = if inside < outside {
        (inside, outside)
    } else {
        (outside, inside)
    };
    let guard = 0.05 * days_between(lo, hi);
    if t <= shift(lo, guard)? || t >= shift(hi, -guard)? {
        return Ok(None);
    }
    let trial = sample(t)?;
    let trial_margin = trial.contact_margin(boundary);
    Ok((trial_margin.is_finite() && trial_margin.abs() < margin.abs()).then_some(trial))
}
