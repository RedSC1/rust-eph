//! Use the smallest and largest TLL1 radii to narrow the contact search.
//! The caller checks the resulting brackets against the exact ephemeris.

use super::super::angular_separation_deg;
use super::{
    contact_pair, contact_root, degrees, grid_time, is_peak, keep, norm, offset, peak_in,
    refine_candidates, scout, visit_angle_cells, width, window, Error, Hit, JulianDate,
    LocalSolarEclipseContacts, LunarLimbModel, Sample, Site, SolarEclipseKind, COARSE_SECONDS,
    FAILURE, FINE_SECONDS, PHASE_GUARD,
};
use crate::rise_set::SUN_MEAN_RADIUS_KM;
use crate::Ephemeris;

type Span = (JulianDate, JulianDate);

struct Margins {
    lower: [f64; 3],
    upper: [f64; 3],
}

pub(super) fn propose(
    eph: &mut Ephemeris,
    site: &Site,
    limb: &LunarLimbModel,
    time: JulianDate,
    fine: &mut scout::Grid<'_>,
) -> Result<Option<(Hit, usize)>, Error> {
    let radii = limb.radius_bounds_km();
    if radii[0] <= 0.0 || !radii[1].is_finite() {
        return Ok(None);
    }
    let coarse = scout::Grid::for_shells(time, fine.corrections);
    Scout {
        eph,
        site,
        limb,
        fine,
        coarse,
        radii,
        pa_step: limb.position_angle_step_deg(),
    }
    .propose(time)
}

struct Scout<'a, 'g, 'c> {
    eph: &'a mut Ephemeris,
    site: &'a Site,
    limb: &'a LunarLimbModel,
    fine: &'g mut scout::Grid<'c>,
    coarse: scout::ShellGrid<'c>,
    radii: [f64; 2],
    pa_step: f64,
}

impl Scout<'_, '_, '_> {
    fn sample(&mut self, t: JulianDate) -> Result<Sample, Error> {
        self.fine.sample(self.eph, self.site, t, self.limb)
    }

    fn margins(&mut self, t: JulianDate, half_seconds: f64) -> Result<Margins, Error> {
        let ([moon, sun], [vm, vs]) =
            self.coarse
                .equatorial_and_speed_bound(self.eph, self.site, t, half_seconds != 0.0)?;
        let (dm, ds) = (norm(moon), norm(sun));
        let (em, es) = (vm * half_seconds, vs * half_seconds);
        if !(dm > em && ds > es) {
            return Err(FAILURE);
        }
        let sep = angular_separation_deg(sun, moon);
        // The speed bound applies to the cubic, not the true ephemeris.
        // Pad the angle after checking the cubic against its source midpoint.
        let pad = degrees(em / (dm - em) + es / (ds - es)) + 2e-5;
        let (sep_lo, sep_hi) = ((sep - pad).max(0.0), sep + pad);
        let sun_lo = degrees(SUN_MEAN_RADIUS_KM.atan2(ds + es));
        let sun_hi = degrees(SUN_MEAN_RADIUS_KM.atan2(ds - es));
        let moon_lo = degrees(self.radii[0].atan2(dm + em));
        let moon_hi = degrees(self.radii[1].atan2(dm - em));
        Ok(Margins {
            lower: [
                sun_lo + moon_lo - sep_hi,
                moon_lo - sun_hi - sep_hi,
                sun_lo - moon_hi - sep_hi,
            ],
            upper: [
                sun_hi + moon_hi - sep_lo,
                moon_hi - sun_lo - sep_lo,
                sun_hi - moon_lo - sep_lo,
            ],
        })
    }

    fn bound_phase(
        &mut self,
        a: JulianDate,
        b: JulianDate,
        mut lanes: [bool; 2],
        spans: &mut [Option<Span>; 2],
    ) -> Result<(), Error> {
        if b <= a || !lanes.iter().any(|&possible| possible) {
            return Ok(());
        }
        let seconds = width(a, b);
        let mid = grid_time(a, b, 1, 2)?;
        let upper = self.margins(mid, 0.5 * seconds)?.upper;
        for (i, possible) in lanes.iter_mut().enumerate() {
            *possible &= upper[i + 1] >= 0.0;
        }
        if !lanes.iter().any(|&possible| possible) {
            return Ok(());
        }
        if seconds <= COARSE_SECONDS {
            for (span, possible) in spans.iter_mut().zip(lanes) {
                if possible {
                    *span = Some(span.map_or((a, b), |(lo, hi)| {
                        (if a < lo { a } else { lo }, if b > hi { b } else { hi })
                    }));
                }
            }
            return Ok(());
        }
        self.bound_phase(a, mid, lanes, spans)?;
        self.bound_phase(mid, b, lanes, spans)
    }

    fn phase_peak(&mut self, (start, end): Span, lane: usize) -> Result<Sample, Error> {
        let (a, b) = (self.sample(start)?, self.sample(end)?);
        let (mut left, mut mid, mut prior, mut best) = (a, a, a, a);
        let n = (width(start, end) / COARSE_SECONDS).ceil().max(2.0) as usize;
        let pa_step = self.pa_step;
        let mut at = |t| self.sample(t);
        for i in 1..=n {
            let next = if i == n {
                b
            } else {
                at(grid_time(start, end, i, n)?)?
            };
            visit_angle_cells(prior, next, pa_step, &mut at, &mut |right, at| {
                keep(&mut best, right, lane);
                if is_peak(left, mid, right, lane) {
                    if width(left.time, right.time) > 2.0 * FINE_SECONDS {
                        refine_candidates(left, right, FINE_SECONDS, &mut best, lane, at, None)?;
                    } else {
                        peak_in(left.time, right.time, &mut best, lane, at, None)?;
                    }
                }
                (left, mid) = (mid, right);
                Ok(())
            })?;
            prior = next;
        }
        Ok(best)
    }

    fn contact(
        &mut self,
        limit: JulianDate,
        center: JulianDate,
        lane: usize,
        before: bool,
    ) -> Result<JulianDate, Error> {
        if self.margins(limit, 0.0)?.upper[lane] > 0.0 {
            return Err(FAILURE);
        }
        let (mut outside, mut inside) = (limit, center);
        // Cross the outer shell, then the inner shell, without TLL1 lookups.
        while width(outside, inside).abs() > 0.125 {
            let t = grid_time(outside, inside, 1, 2)?;
            if self.margins(t, 0.0)?.upper[lane] <= 0.0 {
                outside = t;
            } else {
                inside = t;
            }
        }
        let (mut open, mut closed) = (outside, center);
        while width(open, closed).abs() > 0.125 {
            let t = grid_time(open, closed, 1, 2)?;
            if self.margins(t, 0.0)?.lower[lane] > 0.0 {
                closed = t;
            } else {
                open = t;
            }
        }
        let span = width(outside, closed).abs();
        if !(span > 0.0 && span <= 180.0) {
            return Err(FAILURE);
        }
        let (outside, inside) = (self.sample(outside)?, self.sample(closed)?);
        if outside.value[lane] > 0.0 || inside.value[lane] <= 0.0 {
            return Err(FAILURE);
        }
        let (a, b) = if before {
            (outside, inside)
        } else {
            (inside, outside)
        };
        let pick_last = if lane == 0 { !before } else { before };
        let step = if lane == 0 { COARSE_SECONDS } else { 0.125 };
        let n = (span / step).ceil() as usize;
        let (mut previous, mut prior, mut bracket) = (a, a, None);
        let pa_step = self.pa_step;
        let mut at = |t| self.sample(t);
        for i in 1..=n {
            let next = if i == n {
                b
            } else {
                at(grid_time(a.time, b.time, i, n)?)?
            };
            visit_angle_cells(prior, next, pa_step, &mut at, &mut |s, _| {
                if bracket.is_none() || pick_last {
                    let (inside, outside) = if before { (s, previous) } else { (previous, s) };
                    if inside.value[lane] > 0.0 && outside.value[lane] <= 0.0 {
                        bracket = Some((inside, outside));
                    }
                }
                previous = s;
                Ok(())
            })?;
            if bracket.is_some() && !pick_last {
                break;
            }
            prior = next;
        }
        let (inside, outside) = bracket.ok_or(FAILURE)?;
        contact_root(inside, outside, lane, &mut at, false)
    }

    fn propose(&mut self, time: JulianDate) -> Result<Option<(Hit, usize)>, Error> {
        let center = self.sample(time)?;
        let lower = self.margins(time, 0.0)?.lower;
        if lower[0] <= 0.0 {
            return Ok(None); // A grazing event may not contain the spherical maximum.
        }
        let bounds @ (a, b) = window(center, |t| self.sample(t))?;
        let guaranteed = if lower[1] > 0.0 {
            1
        } else if lower[2] > 0.0 {
            2
        } else {
            0
        };
        let mut lane = guaranteed;
        let mut best = None;
        let mut spans = [None, None];
        // Keep every bound inside one interpolation cell.
        let first = (width(time, a.time) / scout::SHELL_STEP).floor() as i32;
        let last = (width(time, b.time) / scout::SHELL_STEP).floor() as i32;
        for i in first..=last {
            let lo = offset(time, f64::from(i) * scout::SHELL_STEP)?;
            let hi = offset(time, f64::from(i + 1) * scout::SHELL_STEP)?;
            self.bound_phase(
                if lo < a.time { a.time } else { lo },
                if hi > b.time { b.time } else { hi },
                [guaranteed != 1, guaranteed != 2],
                &mut spans,
            )?;
        }
        for (i, span) in spans.into_iter().enumerate() {
            if let Some(span) = span {
                let k = i + 1;
                let peak = self.phase_peak(span, k)?;
                if peak.value[k].abs() <= PHASE_GUARD {
                    return Ok(None);
                }
                if peak.value[k] > 0.0 {
                    if lane != 0 {
                        return Ok(None); // Keep the full solver's hybrid phase choice.
                    }
                    lane = k;
                    best = Some(peak);
                }
            }
        }
        let c1 = self.contact(a.time, time, 0, true)?;
        let c4 = self.contact(b.time, time, 0, false)?;
        let central = if guaranteed != 0 {
            Some((
                self.contact(a.time, time, lane, true)?,
                self.contact(b.time, time, lane, false)?,
            ))
        } else if let Some(peak) = best {
            Some(contact_pair(
                peak,
                bounds,
                lane,
                &mut |t| self.sample(t),
                false,
            )?)
        } else {
            None
        };
        let kind = match lane {
            1 => SolarEclipseKind::Total,
            2 => SolarEclipseKind::Annular,
            _ => SolarEclipseKind::Partial,
        };
        let (c2, c3) = central.map_or((None, None), |(c2, c3)| (Some(c2), Some(c3)));
        Ok(Some((
            (time, kind, LocalSolarEclipseContacts { c1, c2, c3, c4 }),
            lane,
        )))
    }
}
