//! Topographic occultation margin and contact refinement from Taiyin.

use super::{days_between, shift, Boundary, Sample, CONTACT_STEP, CONTACT_TOLERANCE, INV_PHI};
use crate::apparent::AU_KM;
use crate::frames::dot;
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::{ApparentFrame, Ephemeris, Error, JulianDate, LunarLimbModel};

mod scout;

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
        sample.limb_view = Some(view);
        Ok(sample)
    }
}

fn keep_peak(best: &mut Sample, point: Sample) {
    if point.margin() > best.margin() {
        *best = point;
    }
}

fn refine_peak(
    mut a: JulianDate,
    mut b: JulianDate,
    best: &mut Sample,
    sample: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<(), Error> {
    let mut x = sample(shift(b, -INV_PHI * days_between(a, b))?)?;
    let mut y = sample(shift(a, INV_PHI * days_between(a, b))?)?;
    keep_peak(best, x);
    keep_peak(best, y);
    for _ in 0..32 {
        if days_between(a, b) <= CONTACT_TOLERANCE {
            break;
        }
        if x.margin() >= y.margin() {
            b = y.t;
            y = x;
            x = sample(shift(b, -INV_PHI * days_between(a, b))?)?;
            keep_peak(best, x);
        } else {
            a = x.t;
            x = y;
            y = sample(shift(a, INV_PHI * days_between(a, b))?)?;
            keep_peak(best, y);
        }
    }
    Ok(())
}

fn pa_gap(a: Option<f64>, b: Option<f64>) -> f64 {
    match (a, b) {
        (Some(a), Some(b)) => ((b - a + 180.0).rem_euclid(360.0) - 180.0).abs(),
        (None, None) => 0.0,
        _ => f64::INFINITY,
    }
}

fn visit_angle_cells<F>(
    a: Sample,
    b: Sample,
    half_step_deg: f64,
    sample: &mut F,
    visit: &mut impl FnMut(Sample, &mut F) -> Result<(), Error>,
) -> Result<(), Error>
where
    F: FnMut(JulianDate) -> Result<Sample, Error>,
{
    let width = days_between(a.t, b.t);
    // At exact alignment PA is undefined. Bound subdivision in time, rather
    // than considering the discontinuous angle a different physical peak.
    if width <= 1e-6 / 86_400.0 {
        return visit(b, sample);
    }
    let mid = sample(shift(a.t, 0.5 * width)?)?;
    // Inspect the midpoint as well: endpoint angles alone can hide a
    // reversal or a fast turn across the 0°/360° seam.
    let pa = |s: Sample| s.limb_view.map(|v| v.position_angle_deg);
    if pa_gap(pa(a), pa(mid)) > half_step_deg {
        visit_angle_cells(a, mid, half_step_deg, sample, visit)?;
    } else {
        visit(mid, sample)?;
    }
    if pa_gap(pa(mid), pa(b)) > half_step_deg {
        visit_angle_cells(mid, b, half_step_deg, sample, visit)
    } else {
        visit(b, sample)
    }
}

pub(super) fn maximize_margin(
    corrected: Sample,
    smooth: Sample,
    a: JulianDate,
    b: JulianDate,
    limb: &LunarLimbModel,
    can_scout: bool,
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

    if can_scout {
        if let Some(best) = scout::propose(scan_start, scan_end, corrected, limb, sample)? {
            return Ok(best);
        }
    }

    let half_step_deg = 0.5 * limb.position_angle_step_deg();
    let mut prior = sample(scan_start)?;
    let mut best = corrected;
    keep_peak(&mut best, prior);
    let mut left = None;
    let mut mid = prior;
    let span = days_between(scan_start, scan_end);
    for i in 1..=INTERVALS {
        let t = shift(scan_start, span * (i as f64 / INTERVALS as f64))?;
        let next = if days_between(smooth.t, t).abs() <= 1e-12 {
            corrected
        } else {
            sample(t)?
        };
        visit_angle_cells(prior, next, half_step_deg, sample, &mut |right, sample| {
            keep_peak(&mut best, right);
            if let Some(left) = left {
                let (l, m, r) = (Sample::margin(left), mid.margin(), right.margin());
                if m >= l && m >= r && (m > l || m > r) {
                    refine_peak(left.t, right.t, &mut best, sample)?;
                }
            }
            left = Some(mid);
            mid = right;
            Ok(())
        })?;
        prior = next;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn angle_sweep_resolves_two_narrow_peaks_across_zero() {
        let origin = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut sample = |t: JulianDate| {
            let seconds = t.seconds_since(origin);
            let peak = |center, height| -> f64 {
                let offset: f64 = seconds - center;
                height * (1.0 - offset.abs() / 0.01).max(0.0)
            };
            Ok(Sample {
                t,
                separation: 0.0,
                radius: 0.004 + peak(0.08, 1e-5).max(peak(0.12, 2e-5)),
                target_radius: 0.0,
                separation_acceleration: f64::NAN,
                limb_view: Some(crate::LunarLimbView {
                    libration_longitude_deg: 0.0,
                    libration_latitude_deg: 0.0,
                    position_angle_deg: (358.0 + 20.0 * seconds).rem_euclid(360.0),
                }),
                directions: [[0.0; 3]; 2],
                ranges_km: [0.0; 2],
            })
        };
        let a = sample(origin).unwrap();
        let b = sample(origin.add_seconds(0.2).unwrap()).unwrap();
        let mut left = None;
        let mut mid = a;
        let mut best = a;
        let mut peaks = 0;
        visit_angle_cells(a, b, 0.1, &mut sample, &mut |right, sample| {
            keep_peak(&mut best, right);
            if let Some(left) = left {
                let (l, m, r) = (Sample::margin(left), mid.margin(), right.margin());
                if m >= l && m >= r && (m > l || m > r) {
                    peaks += 1;
                    refine_peak(left.t, right.t, &mut best, sample)?;
                }
            }
            left = Some(mid);
            mid = right;
            Ok(())
        })
        .unwrap();
        assert_eq!(peaks, 2);
        assert!((best.t.seconds_since(origin) - 0.12).abs() < 0.0001);
    }
}
