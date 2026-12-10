//! Global circular-limb solar eclipses using the Taiyin direct solver.
mod geometry;

use std::collections::VecDeque;

use crate::apparent::ApparentDeltas;
use crate::event_root::require_interval;
use crate::frames::{dot, equator_at, j2000_days, Matrix, Vector};
use crate::{Ephemeris, Error, JulianDate, LunarPhase};

use geometry::{axis_distance2, Shadow};

const DAY: f64 = 86_400.0;
const CORRECTION_STEP_S: f64 = 3.0 * 3_600.0;
const CANDIDATE_PADDING_S: f64 = 0.5 * DAY;
const FAILURE: Error = Error::SolarEclipseDidNotConverge;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SolarEclipseKind {
    Partial,
    Total,
    Annular,
    Hybrid,
}

/// Global contacts, on the same time scale as the search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseContacts {
    /// First intersection of the penumbra with Earth.
    pub p1: JulianDate,
    /// First intersection of the shadow axis with Earth, when central.
    pub c1: Option<JulianDate>,
    /// Last intersection of the shadow axis with Earth, when central.
    pub c4: Option<JulianDate>,
    /// Last intersection of the penumbra with Earth.
    pub p4: JulianDate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipse {
    pub kind: SolarEclipseKind,
    /// Closest approach of the shadow axis to the geocenter.
    pub maximum: JulianDate,
    pub contacts: SolarEclipseContacts,
}

struct CorrectionSample {
    tt: JulianDate,
    frame: Matrix,
    bodies: [ApparentDeltas; 2],
}

impl CorrectionSample {
    fn at(eph: &mut Ephemeris, tt: JulianDate) -> Result<Self, Error> {
        Ok(Self {
            tt,
            frame: equator_at(j2000_days(tt), eph.precession_model(), eph.nutation_model()).equator,
            bodies: eph.solar_eclipse_deltas(tt)?,
        })
    }
}

/// The position-only linear FastApparentCorrectionSeries from Taiyin:
/// start with ±12 h at 3 h spacing, extend by a whole sample when needed;
/// interpolate correction deltas and the output matrix, not body positions.
struct CorrectionSeries<'a> {
    eph: &'a mut Ephemeris,
    samples: VecDeque<CorrectionSample>,
}

impl<'a> CorrectionSeries<'a> {
    fn new(eph: &'a mut Ephemeris, seed: JulianDate) -> Result<Self, Error> {
        let mut samples = VecDeque::with_capacity(9);
        for i in -4..=4 {
            samples.push_back(CorrectionSample::at(
                eph,
                seed.add_seconds(f64::from(i) * CORRECTION_STEP_S)?,
            )?);
        }
        Ok(Self { eph, samples })
    }

    fn at(&mut self, tt: JulianDate) -> Result<[Vector; 2], Error> {
        let required_start = tt.add_seconds(-CORRECTION_STEP_S)?;
        let required_end = tt.add_seconds(CORRECTION_STEP_S)?;
        while required_start < self.samples[0].tt {
            let t = self.samples[0].tt.add_seconds(-CORRECTION_STEP_S)?;
            self.samples.push_front(CorrectionSample::at(self.eph, t)?);
        }
        while required_end > self.samples.back().expect("nine or more samples").tt {
            let t = self
                .samples
                .back()
                .expect("nine or more samples")
                .tt
                .add_seconds(CORRECTION_STEP_S)?;
            self.samples.push_back(CorrectionSample::at(self.eph, t)?);
        }
        let upper = self.samples.partition_point(|sample| sample.tt < tt);
        let (lo, hi) = (&self.samples[upper - 1], &self.samples[upper]);
        // C++'s two-point Lagrange interpolation, evaluated at x=0 after
        // translating both sample epochs to the query.
        let (a, b) = (lo.tt.seconds_since(tt) / DAY, hi.tt.seconds_since(tt) / DAY);
        let (w0, w1) = (-b / (a - b), -a / (b - a));
        let mix = |x: f64, y: f64| x * w0 + y * w1;
        let frame: Matrix =
            std::array::from_fn(|i| std::array::from_fn(|j| mix(lo.frame[i][j], hi.frame[i][j])));
        let mut pair = self.eph.solar_eclipse_geometric(tt)?;
        for (body, p) in pair.iter_mut().enumerate() {
            for correction in 0..3 {
                for (axis, component) in p.iter_mut().enumerate() {
                    *component += mix(
                        lo.bodies[body][correction][axis],
                        hi.bodies[body][correction][axis],
                    );
                }
            }
            *p = frame.map(|row| dot(row, *p));
        }
        Ok(pair)
    }

    fn shadow(&mut self, tt: JulianDate) -> Result<Shadow, Error> {
        Shadow::from_pair(self.at(tt)?)
    }

    fn discriminant(&mut self, tt: JulianDate, central: bool) -> Result<f64, Error> {
        let e = self.shadow(tt)?;
        if central {
            e.central()
        } else {
            e.cone(true)
        }
    }
}

fn greatest(
    mut t: JulianDate,
    mut distance2: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<JulianDate, Error> {
    // refine_direct_greatest: the original nine parabolic steps in TT days.
    const STEPS: [f64; 9] = [
        0.5,
        0.125,
        0.03125,
        1.0 / 1440.0,
        0.5 / 1440.0,
        0.25 / 1440.0,
        0.125 / 1440.0,
        0.0625 / 1440.0,
        0.03125 / 1440.0,
    ];
    for step in STEPS {
        let fm = distance2(t.add_seconds(-step * DAY)?)?;
        let f0 = distance2(t)?;
        let fp = distance2(t.add_seconds(step * DAY)?)?;
        let curvature = fm - 2.0 * f0 + fp;
        if curvature.is_finite() && curvature.abs() > 1.0e-12 {
            let offset = (0.5 * (fm - fp) / curvature * step).clamp(-step, step);
            if offset.is_finite() {
                t = t.add_seconds(offset * DAY)?;
            }
        }
    }
    Ok(t)
}

fn contact(
    peak: JulianDate,
    at_peak: f64,
    direction: f64,
    mut evaluate: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Option<JulianDate>, Error> {
    if !at_peak.is_finite() {
        return Err(FAILURE);
    }
    if at_peak < 0.0 {
        return Ok(None);
    }
    let (mut inner, mut fi) = (peak, at_peak);
    let mut bracket = None;
    for hours in [0.5, 1.0, 2.0, 4.0, 8.0, 12.0] {
        let t = peak.add_seconds(direction * hours / 24.0 * DAY)?;
        let f = evaluate(t)?;
        if !f.is_finite() {
            return Err(FAILURE);
        }
        if f <= 0.0 {
            bracket = Some((t, f));
            break;
        }
        (inner, fi) = (t, f);
    }
    let Some((outer, fo)) = bracket else {
        return Ok(None);
    };
    let (mut lo, mut hi, mut flo, mut fhi) = if direction < 0.0 {
        (outer, inner, fo, fi)
    } else {
        (inner, outer, fi, fo)
    };
    if flo * fhi > 0.0 {
        return Err(FAILURE);
    }
    // Taiyin's mixed secant/bisection with Illinois damping. Use the
    // midpoint of the final interval, not the first post-crossing epoch.
    let mut last_replaced = 0;
    for _ in 0..40 {
        let span = hi.seconds_since(lo) / DAY;
        if span <= 0.02 / DAY {
            break;
        }
        let mut fraction = 0.5;
        if fhi != flo {
            let f = -flo / (fhi - flo);
            if f.is_finite() && f > 0.05 && f < 0.95 {
                fraction = f;
            }
        }
        let candidate = lo.add_seconds(fraction * span * DAY)?;
        let f = evaluate(candidate)?;
        if !f.is_finite() {
            return Err(FAILURE);
        }
        if flo * f <= 0.0 {
            (hi, fhi) = (candidate, f);
            if last_replaced == 1 {
                flo *= 0.5;
            }
            last_replaced = 1;
        } else {
            (lo, flo) = (candidate, f);
            if last_replaced == -1 {
                fhi *= 0.5;
            }
            last_replaced = -1;
        }
    }
    Ok(Some(
        lo.add_seconds(0.5 * (hi.seconds_since(lo) / DAY) * DAY)?,
    ))
}

fn lunar_index(t: JulianDate) -> f64 {
    ((j2000_days(t) - 5.09765) / 29.530588853).round()
}

fn node_filter(k: f64) -> bool {
    // Same cheap C++ eclipse-season gate, applied to the already found
    // conjunction. It does not supply the event's seed or any positions.
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let f = (160.7108 + 390.67050274 * k - 0.0016341 * t2 - 0.00000227 * t3 + 0.000000011 * t4)
        .rem_euclid(180.0);
    f <= 23.0 || f >= 157.0
}

impl Ephemeris {
    fn canonical_solar_seed(&mut self, k: f64) -> Result<JulianDate, Error> {
        // Find the conjunction with the same public phase solver, but on
        // fixed bounds for this lunation. Starting again at the returned
        // greatest phase must not move the interpolation grid by roundoff.
        let t = k / 1236.85;
        let t2 = t * t;
        let middle = JulianDate::from_parts(2_451_550, 0.09765)?.add_seconds(
            (29.530588853 * k + 0.0001337 * t2 - 0.000000150 * t2 * t + 0.00000000073 * t2 * t2)
                * DAY,
        )?;
        self.search_lunar_phase_tt(
            middle.add_seconds(-2.0 * DAY)?,
            middle.add_seconds(2.0 * DAY)?,
            LunarPhase::NewMoon,
        )?
        .ok_or(FAILURE)
    }

    fn solve_solar_seed(&mut self, seed: JulianDate) -> Result<Option<SolarEclipse>, Error> {
        let mut series = CorrectionSeries::new(self, seed)?;
        let maximum = greatest(seed, |t| axis_distance2(series.at(t)?))?;
        let at_peak = series.shadow(maximum)?;
        let penumbra = at_peak.cone(true)?;
        if penumbra < 0.0 {
            return Ok(None);
        }
        let axis = at_peak.central()?;
        let reaches = at_peak.cone(false)? >= 0.0;
        let p1 =
            contact(maximum, penumbra, -1.0, |t| series.discriminant(t, false))?.ok_or(FAILURE)?;
        let p4 =
            contact(maximum, penumbra, 1.0, |t| series.discriminant(t, false))?.ok_or(FAILURE)?;
        let (c1, c4) = if axis >= 0.0 {
            let left =
                contact(maximum, axis, -1.0, |t| series.discriminant(t, true))?.ok_or(FAILURE)?;
            let right =
                contact(maximum, axis, 1.0, |t| series.discriminant(t, true))?.ok_or(FAILURE)?;
            (Some(left), Some(right))
        } else {
            (None, None)
        };

        let kind = if !reaches {
            SolarEclipseKind::Partial
        } else if let (Some(c1), Some(c4)) = (c1, c4) {
            let mut has_total = false;
            let mut has_annular = false;
            for tt in [maximum, c1.add_seconds(10.0)?, c4.add_seconds(-10.0)?] {
                let pair = series.at(tt)?;
                if Shadow::from_pair(pair)?.central_is_total(pair)? {
                    has_total = true;
                } else {
                    has_annular = true;
                }
            }
            match (has_total, has_annular) {
                (true, true) => SolarEclipseKind::Hybrid,
                (true, false) => SolarEclipseKind::Total,
                _ => SolarEclipseKind::Annular,
            }
        } else if at_peak.l2 >= 0.0 {
            SolarEclipseKind::Total
        } else {
            SolarEclipseKind::Annular
        };
        Ok(Some(SolarEclipse {
            kind,
            maximum,
            contacts: SolarEclipseContacts { p1, c1, c4, p4 },
        }))
    }

    fn search_global_solar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
    ) -> Result<Option<SolarEclipse>, Error> {
        require_interval(start, end)?;
        let start_tt = if ut1 { self.ut1_to_tt(start)? } else { start };
        let end_tt = if ut1 { self.ut1_to_tt(end)? } else { end };
        let mut phase_start = start_tt.add_seconds(-CANDIDATE_PADDING_S)?;
        let phase_end = end_tt.add_seconds(CANDIDATE_PADDING_S)?;
        while let Some(new_moon) =
            self.search_lunar_phase_tt(phase_start, phase_end, LunarPhase::NewMoon)?
        {
            phase_start = new_moon;
            let k = lunar_index(new_moon);
            if !node_filter(k) {
                continue;
            }
            let seed = self.canonical_solar_seed(k)?;
            let Some(mut e) = self.solve_solar_seed(seed)? else {
                continue;
            };
            let output = |t| if ut1 { self.tt_to_ut1(t) } else { Ok(t) };
            e.maximum = output(e.maximum)?;
            if e.maximum <= start || e.maximum > end {
                continue;
            }
            e.contacts = SolarEclipseContacts {
                p1: output(e.contacts.p1)?,
                c1: e.contacts.c1.map(output).transpose()?,
                c4: e.contacts.c4.map(output).transpose()?,
                p4: output(e.contacts.p4)?,
            };
            return Ok(Some(e));
        }
        Ok(None)
    }

    /// First global solar eclipse with greatest eclipse in `(start, end]` (TT).
    ///
    /// Looks for new moons up to 12 hours outside this window. Contacts may
    /// fall outside the window. Candidate refinement and correction sampling
    /// may require additional coverage. Missing data is an error, not `None`.
    pub fn search_solar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, false)
    }

    /// Same global search as [Self::search_solar_eclipse_tt], with UT1
    /// input and output using the configured DE solution's ΔT.
    pub fn search_solar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, true)
    }
}

#[cfg(test)]
mod tests;
