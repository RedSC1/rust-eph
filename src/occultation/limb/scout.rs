//! Interpolate only smooth geometry to shortlist maxima. Never interpolate
//! the terrain height or the output contact/maximum.

use super::{days_between, keep_peak, refine_peak, shift, visit_angle_cells, Sample};
use crate::{Error, JulianDate, LunarLimbModel, LunarLimbView};

const CELLS: usize = 32;
// Disjoint stencil checks, in radians, degrees and meters respectively.
const CHECK: [f64; 6] = [8e-12, 8e-12, 2e-8, 2e-8, 0.02, 2e-12];
const GUARD: f64 = 4.0;
const MAX_FINALISTS: usize = 64;

#[derive(Clone, Copy, Default)]
struct Geometry([f64; 6]);

impl Geometry {
    fn of(s: Sample) -> Option<Self> {
        let view = s.limb_view?;
        let (sin, cos) = view.position_angle_deg.to_radians().sin_cos();
        // These offsets are continuous at 360° and when the centers nearly
        // touch. Position angle itself is not a valid interpolation variable.
        Some(Self([
            s.separation * cos,
            s.separation * sin,
            view.libration_longitude_deg,
            view.libration_latitude_deg,
            s.ranges_km[0] * 1000.0,
            s.target_radius,
        ]))
    }

    fn agrees(self, sample: Sample, scale: f64) -> bool {
        Self::of(sample).is_some_and(|actual| {
            (0..6).all(|j| (actual.0[j] - self.0[j]).abs() <= scale * CHECK[j])
        })
    }

    fn profile(self, t: JulianDate, limb: &LunarLimbModel) -> Result<Sample, Error> {
        let [x, y, lon, lat, distance_m, target_radius] = self.0;
        let separation = x.hypot(y);
        if !(separation > 1e-10 && distance_m > 0.0) {
            return Err(Error::InvalidLunarLimbView);
        }
        let view = LunarLimbView {
            libration_longitude_deg: lon,
            libration_latitude_deg: lat,
            position_angle_deg: y.atan2(x).to_degrees(),
        };
        let r = limb.radius_m(view)?;
        if !(r > 0.0 && r < distance_m) {
            return Err(Error::InvalidLunarLimbView);
        }
        Ok(Sample {
            t,
            radius: (r / distance_m).asin(),
            separation,
            target_radius: target_radius.max(0.0),
            separation_acceleration: f64::NAN,
            limb_view: Some(view),
            directions: [[0.0; 3]; 2],
            ranges_km: [distance_m / 1000.0, 0.0],
        })
    }
}

struct Grid {
    start: JulianDate,
    span: f64,
    nodes: [Geometry; CELLS + 1],
}

impl Grid {
    fn time(&self, cell: f64) -> Result<JulianDate, Error> {
        shift(self.start, self.span * (cell / CELLS as f64))
    }

    fn at(&self, t: JulianDate) -> Geometry {
        let x = days_between(self.start, t) / self.span * CELLS as f64;
        let first = (x as usize).saturating_sub(1).min(CELLS - 3);
        let f = x - first as f64;
        let weights = [
            -(f - 1.0) * (f - 2.0) * (f - 3.0) / 6.0,
            f * (f - 2.0) * (f - 3.0) / 2.0,
            -f * (f - 1.0) * (f - 3.0) / 2.0,
            f * (f - 1.0) * (f - 2.0) / 6.0,
        ];
        Geometry(std::array::from_fn(|j| {
            (0..4)
                .map(|i| weights[i] * self.nodes[first + i].0[j])
                .sum()
        }))
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    lo: JulianDate,
    hi: JulianDate,
    peak: Sample,
    guard: f64,
}

fn guard(peak: Sample, limb: &LunarLimbModel) -> f64 {
    let [lon, lat, pa] = limb.grid_steps_deg();
    let [r_min, r_max] = limb.radius_bounds_km().map(|r| r * 1000.0);
    let sep_error = GUARD * CHECK[0].hypot(CHECK[1]);
    let pa_error = (sep_error / peak.separation).min(1.0).asin().to_degrees();
    // The grid is linear in each coordinate; the full payload range bounds
    // the radius slope of each cell, including those straddling the PA seam.
    let radius_error = (r_max - r_min)
        * (GUARD * CHECK[2] / lon + GUARD * CHECK[3] / lat + pa_error / pa).min(1.0);
    let distance_m = peak.ranges_km[0] * 1000.0;
    let range_error = GUARD * CHECK[4];
    let lower = distance_m - range_error;
    if lower <= r_max {
        return f64::INFINITY;
    }
    let asin_slope = 1.0 / (1.0 - (r_max / lower).powi(2)).sqrt();
    sep_error
        + GUARD * CHECK[5]
        + asin_slope * (radius_error + r_max * range_error / distance_m) / lower
}

pub(super) fn propose(
    start: JulianDate,
    end: JulianDate,
    mut best: Sample,
    limb: &LunarLimbModel,
    exact: &mut impl FnMut(JulianDate) -> Result<Sample, Error>,
) -> Result<Option<Sample>, Error> {
    let mut grid = Grid {
        start,
        span: days_between(start, end),
        nodes: [Geometry::default(); CELLS + 1],
    };
    for i in 0..=CELLS {
        let point = exact(grid.time(i as f64)?)?;
        let Some(node) = Geometry::of(point) else {
            return Ok(None);
        };
        grid.nodes[i] = node;
        keep_peak(&mut best, point);
    }
    for i in 0..CELLS {
        for f in [0.25, 0.75] {
            let t = grid.time(i as f64 + f)?;
            let point = exact(t)?;
            if !grid.at(t).agrees(point, 1.0) {
                return Ok(None);
            }
            keep_peak(&mut best, point);
        }
    }

    let collect = || -> Result<Vec<Candidate>, Error> {
        let mut scout = |t| grid.at(t).profile(t, limb);
        let mut candidates = Vec::new();
        let mut prior = scout(start)?;
        let mut left = None;
        let mut mid = prior;
        for i in 1..=CELLS {
            let next = scout(grid.time(i as f64)?)?;
            visit_angle_cells(
                prior,
                next,
                0.5 * limb.position_angle_step_deg(),
                &mut scout,
                &mut |right, scout| {
                    if let Some(l) = left {
                        let (a, b, c) = (Sample::margin(l), mid.margin(), right.margin());
                        if b >= a && b >= c && (b > a || b > c) {
                            let mut peak = mid;
                            refine_peak(l.t, right.t, &mut peak, scout)?;
                            candidates.push(Candidate {
                                lo: l.t,
                                hi: right.t,
                                peak,
                                guard: guard(peak, limb),
                            });
                        }
                    }
                    left = Some(mid);
                    mid = right;
                    Ok(())
                },
            )?;
            prior = next;
        }
        Ok(candidates)
    };
    let Ok(mut candidates) = collect() else {
        return Ok(None);
    };
    if candidates.is_empty() {
        return Ok(None);
    }
    let upper = |c: &Candidate| c.peak.margin() + c.guard;
    candidates.sort_unstable_by(|a, b| upper(b).total_cmp(&upper(a)));
    // Ambiguous grazes and ill-conditioned angles take the fully exact scan.
    if best.margin().abs() < 2e-7 {
        return Ok(None);
    }
    for (i, c) in candidates.into_iter().enumerate() {
        if upper(&c) < best.margin() {
            break;
        }
        if i >= MAX_FINALISTS || !c.guard.is_finite() {
            return Ok(None);
        }
        let probe = exact(c.peak.t)?;
        if !grid.at(c.peak.t).agrees(probe, GUARD)
            || (probe.margin() - c.peak.margin()).abs() > c.guard
        {
            return Ok(None);
        }
        let mut verified = probe;
        // Include a little more than the interpolation stencil's peak
        // bracket so a PA knot can slide across a sample boundary.
        let pad = 0.25 * days_between(c.lo, c.hi);
        let lo = shift(c.lo, -pad)?;
        let hi = shift(c.hi, pad)?;
        let lo = if lo < start { start } else { lo };
        let hi = if hi > end { end } else { hi };
        refine_peak(lo, hi, &mut verified, exact)?;
        if (verified.margin() - c.peak.margin()).abs() > c.guard {
            return Ok(None);
        }
        keep_peak(&mut best, verified);
    }
    Ok((best.margin().abs() >= 2e-7).then_some(best))
}
