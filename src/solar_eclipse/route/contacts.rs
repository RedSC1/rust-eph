//! Taiyin's projected Earth-limb intersections at partial begin and end.

use super::*;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct SolarEclipsePartialContactCurves {
    pub begin_a: Vec<SolarEclipsePathPoint>,
    pub begin_b: Vec<SolarEclipsePathPoint>,
    pub end_a: Vec<SolarEclipsePathPoint>,
    pub end_b: Vec<SolarEclipsePathPoint>,
}

#[derive(Default)]
pub(super) struct PartialContactSweep {
    phase: usize,
    pub(super) curves: SolarEclipsePartialContactCurves,
}

impl PartialContactSweep {
    pub(super) fn sample(
        &mut self,
        eph: &Ephemeris,
        tt: JulianDate,
        sample: &RouteSample,
    ) -> Result<(), Error> {
        let frame = sample.frame;
        let intersections = ellipse_circle(frame.projected_axis_ratio(), sample.e.l1, sample.axis);
        if (self.phase % 2 == 1) != intersections[0].is_some() {
            self.phase += 1;
        }
        let (a, b) = match self.phase {
            1 => (&mut self.curves.begin_a, &mut self.curves.begin_b),
            3 => (&mut self.curves.end_a, &mut self.curves.end_b),
            _ => return Ok(()),
        };
        let ut1 = eph.tt_to_ut1(tt)?;
        for (p, curve) in intersections.into_iter().zip([a, b]) {
            if let Some([x, y]) = p {
                let position = rotate_x([x, y, 0.0], frame.pole.cos(), frame.pole.sin());
                if let Some(geo) = frame.geodetic(position, true) {
                    curve.push(path_point_at(tt, ut1, geo));
                }
            }
        }
        Ok(())
    }
}

fn bisect(mut lo: f64, mut hi: f64, mut flo: f64, f: impl Fn(f64) -> f64) -> (f64, f64) {
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        let fm = f(mid);
        if flo * fm <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    (lo, hi)
}

fn ellipse_circle(ratio: f64, radius: f64, [cx, cy]: PlanePoint) -> [Option<PlanePoint>; 2] {
    if !(ratio > 0.0 && radius >= 0.0 && cx.is_finite() && cy.is_finite()) {
        return [None; 2];
    }
    let scale2 = 1.0_f64
        .max(ratio * ratio)
        .max(radius * radius)
        .max(cx * cx + cy * cy);
    let value = |t: f64| {
        let dx = t.cos() - cx;
        let dy = ratio * t.sin() - cy;
        dx * dx + dy * dy - radius * radius
    };
    let derivative = |t: f64| {
        let (s, c) = t.sin_cos();
        2.0 * ((c - cx) * -s + (ratio * s - cy) * (ratio * c))
    };
    let mut roots = [0.0_f64; 4];
    let mut count = 0;
    let mut add = |angle: f64| {
        let angle = angle.rem_euclid(TAU);
        if count < roots.len()
            && roots[..count].iter().all(|&r| {
                let d = (angle - r).abs();
                d.min(TAU - d) >= 1e-8
            })
        {
            roots[count] = angle;
            count += 1;
        }
    };
    let bracket = |lo, hi, f0, f1, add: &mut dyn FnMut(f64)| {
        if !(lo < hi) || !f64::is_finite(f0) || !f64::is_finite(f1) || f0 * f1 > 0.0 {
            return;
        }
        if f0 == 0.0 {
            add(lo);
            return;
        }
        if f1 == 0.0 {
            add(hi);
            return;
        }
        let (lo, hi) = bisect(lo, hi, f0, value);
        let mut root = 0.5 * (lo + hi);
        for _ in 0..4 {
            let d = derivative(root);
            if d.abs() < 1e-15 * scale2 {
                break;
            }
            let refined = root - value(root) / d;
            if !refined.is_finite() || refined <= lo || refined >= hi {
                break;
            }
            root = refined;
        }
        add(root);
    };
    let mut a = 0.0;
    let mut fa = value(a);
    for i in 1..=720 {
        let b = TAU * f64::from(i) / 720.0;
        let fb = value(b);
        if fa == 0.0 || fb == 0.0 || fa * fb < 0.0 {
            bracket(a, b, fa, fb, &mut add);
        }
        a = b;
        fa = fb;
    }
    a = 0.0;
    let mut da = derivative(a);
    for i in 1..=720 {
        let b = TAU * f64::from(i) / 720.0;
        let db = derivative(b);
        if da == 0.0 || db == 0.0 || da * db < 0.0 {
            let (lo, hi) = bisect(a, b, da, derivative);
            let t = 0.5 * (lo + hi);
            let ft = value(t);
            if ft.abs() <= 1e-12 * scale2 {
                add(t);
            } else {
                let (fa, fb) = (value(a), value(b));
                if fa * ft < 0.0 {
                    bracket(a, t, fa, ft, &mut add);
                }
                if ft * fb < 0.0 {
                    bracket(t, b, ft, fb, &mut add);
                }
            }
        }
        a = b;
        da = db;
    }
    let reference = (cy / ratio).atan2(cx);
    let order = |t: f64| (t - reference).sin().atan2((t - reference).cos());
    roots[..count].sort_by(|a, b| order(*a).total_cmp(&order(*b)));
    std::array::from_fn(|i| (i < count).then(|| [roots[i].cos(), ratio * roots[i].sin()]))
}

impl Ephemeris {
    /// Four contact curves from the projected penumbral circle intersecting
    /// the Earth limb. This is separate from the sunrise/sunset maximum
    /// curves and is opt-in so ordinary path and map queries do not scan it.
    ///
    /// As in Taiyin the curves use a circular penumbra, even when the selected
    /// eclipse event uses TLL1. The supplied models still select the event,
    /// the optics and the circular radius.
    /// When the intersection stays connected (e.g. a partial-only eclipse),
    /// Taiyin puts that entire interval in `begin_a` and `begin_b`.
    pub fn solar_eclipse_partial_contacts_tt(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipsePartialContactCurves>, Error> {
        let Some(eclipse) = self.solar_route_event(near_tt, samples, models)? else {
            return Ok(None);
        };
        let peak = eclipse.maximum;
        let (_, [start, end]) = route_sample_ranges(eclipse)?;
        let max_offset = days_from(start, peak).abs().max(days_from(end, peak).abs());
        let span_hours = 6.0_f64.max(2.0 * (max_offset * 24.0) + 2.0);
        let polynomial =
            Polynomial::fit_for_path(peak, span_hours, models.moon_radius.km(), |tt| {
                let pair = seed_pair(self, tt, models.corrections)?;
                let ut1 = self.tt_to_ut1(tt)?;
                Ok((pair, self.greenwich_apparent_sidereal_time(ut1, tt)))
            })?;
        let mut sweep = PartialContactSweep::default();
        for tt in padded_epochs(start, end, samples, GridSpacing::Uniform)? {
            let tt = tt?;
            let sample = RouteSample::at(self, &polynomial, peak, tt)?;
            sweep.sample(self, tt, &sample)?;
        }
        Ok(Some(sweep.curves))
    }

    pub fn solar_eclipse_partial_contacts_ut1(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipsePartialContactCurves>, Error> {
        self.solar_eclipse_partial_contacts_tt(self.ut1_to_tt(near_ut1)?, samples, models)
    }
}
