//! Global circular-limb solar eclipses using the Taiyin direct solver.
mod geometry;
mod local;
mod route;

pub use local::besselian::{
    SolarBesselianCoefficients, SolarBesselianElements, SolarBesselianFitOptions,
    SolarBesselianPolynomial, SolarBesselianResiduals,
};
pub use local::{
    LocalSolarEclipse, LocalSolarEclipseCircumstances, LocalSolarEclipseContacts,
    LocalSolarEclipseSearchMatch, LocalSolarEclipseSearchResult, LocalSolarVisibleMaximum,
    VisibleLocalSolarContacts,
};
pub use route::{
    LocalSolarEclipseBoundary, SolarEclipseHorizonCurves, SolarEclipseMap, SolarEclipseMapBounds,
    SolarEclipseMapEdge, SolarEclipseMapVertex, SolarEclipsePath, SolarEclipsePathPoint,
    SolarEclipsePolygon, SolarEclipseWhere,
};

use std::collections::VecDeque;
use std::f64::consts::PI;
use std::ops::ControlFlow;

use crate::apparent::{ApparentDeltas, ECLIPSE_TARGETS};
use crate::event_root::require_interval;
use crate::frames::{dot, equator_at, j2000_days, Matrix, Vector};
use crate::{Ephemeris, Error, JulianDate};

use geometry::{axis_distance2, Shadow};

const DAY: f64 = 86_400.0;
const CONTACT_BRACKET_DAYS: f64 = 0.001 / DAY;
const CORRECTION_STEP_S: f64 = 3.0 * 3_600.0;
const MEEUS_SEARCH_PADDING_DAYS: f64 = 5.0;
const COVERAGE_PROBE_PADDING_S: f64 = 0.5 * DAY;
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

#[derive(Clone, Copy)]
struct SearchWindow {
    start: JulianDate,
    end: JulianDate,
    ut1: bool,
    include_start: bool,
}

struct CorrectionSample<const N: usize> {
    tt: JulianDate,
    frame: Matrix,
    bodies: [ApparentDeltas; N],
}

impl<const N: usize> CorrectionSample<N> {
    fn at(eph: &mut Ephemeris, tt: JulianDate, targets: [i32; N]) -> Result<Self, Error> {
        Ok(Self {
            tt,
            frame: equator_at(j2000_days(tt), eph.precession_model(), eph.nutation_model()).equator,
            bodies: eph.eclipse_deltas(tt, targets)?,
        })
    }
}

/// The position-only linear FastApparentCorrectionSeries from Taiyin:
/// start with ±12 h at 3 h spacing, extend by a whole sample when needed;
/// interpolate correction deltas and the output matrix, not body positions.
struct CorrectionSeries<'a, const N: usize = 2> {
    eph: &'a mut Ephemeris,
    samples: VecDeque<CorrectionSample<N>>,
    targets: [i32; N],
}

impl<'a> CorrectionSeries<'a, 2> {
    fn new(eph: &'a mut Ephemeris, seed: JulianDate) -> Result<Self, Error> {
        Self::with_sample_radius(eph, seed, 4)
    }

    fn with_sample_radius(
        eph: &'a mut Ephemeris,
        seed: JulianDate,
        radius: i32,
    ) -> Result<Self, Error> {
        Self::for_targets(eph, seed, radius, ECLIPSE_TARGETS)
    }
}

impl<'a, const N: usize> CorrectionSeries<'a, N> {
    fn for_targets(
        eph: &'a mut Ephemeris,
        seed: JulianDate,
        radius: i32,
        targets: [i32; N],
    ) -> Result<Self, Error> {
        let mut samples = VecDeque::with_capacity((2 * radius + 1) as usize);
        for i in -radius..=radius {
            samples.push_back(CorrectionSample::at(
                eph,
                seed.add_seconds(f64::from(i) * CORRECTION_STEP_S)?,
                targets,
            )?);
        }
        Ok(Self {
            eph,
            samples,
            targets,
        })
    }

    fn at(&mut self, tt: JulianDate) -> Result<[Vector; N], Error> {
        let required_start = tt.add_seconds(-CORRECTION_STEP_S)?;
        let required_end = tt.add_seconds(CORRECTION_STEP_S)?;
        while required_start < self.samples[0].tt {
            let t = self.samples[0].tt.add_seconds(-CORRECTION_STEP_S)?;
            self.samples
                .push_front(CorrectionSample::at(self.eph, t, self.targets)?);
        }
        while required_end > self.samples.back().expect("initialized samples").tt {
            let t = self
                .samples
                .back()
                .expect("initialized samples")
                .tt
                .add_seconds(CORRECTION_STEP_S)?;
            self.samples
                .push_back(CorrectionSample::at(self.eph, t, self.targets)?);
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
        let mut pair = self.eph.eclipse_geometric(tt, self.targets)?;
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
}

impl CorrectionSeries<'_, 2> {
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
        if span <= CONTACT_BRACKET_DAYS {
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

fn meeus_index(t: JulianDate) -> i32 {
    // Taiyin's solar_meeus_k_for_jd. JulianDate's range fits comfortably in i32.
    (j2000_days(t) / 365.2425 * 12.3685).floor() as i32
}

fn degrees_normalized(x: f64) -> f64 {
    let r = x % 360.0;
    if r < 0.0 {
        r + 360.0
    } else {
        r
    }
}

fn meeus_filter(k: i32) -> bool {
    let k = f64::from(k);
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let f = degrees_normalized(
        160.7108 + 390.67050274 * k - 0.0016341 * t2 - 0.00000227 * t3 + 0.000000011 * t4,
    );
    let f = if f > 180.0 { f - 180.0 } else { f };
    f <= 23.0 || f >= 180.0 - 23.0
}

fn meeus_solar_seed(k: i32) -> Result<JulianDate, Error> {
    // Same approximation as Taiyin's solar_meeus_new_moon_jd. It only
    // chooses a starting epoch; the SPK/OPM2 solver determines the event.
    let k = f64::from(k);
    let t = k / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let m = degrees_normalized(2.5534 + 29.10535669 * k - 0.0000218 * t2 - 0.00000011 * t3);
    let m_prime = degrees_normalized(
        201.5643 + 385.81693528 * k + 0.1017438 * t2 + 0.00001239 * t3 + 0.000000058 * t4,
    );
    let e = 1.0 - 0.002516 * t - 0.0000074 * t2;
    let mean = 0.09765 + 29.530588853 * k + 0.0001337 * t2 - 0.000000150 * t3 + 0.00000000073 * t4;
    let correction = -0.4075 * (m_prime * PI / 180.0).sin() + 0.1721 * e * (m * PI / 180.0).sin();
    // Normalize the mean before adding the correction, as in SplitJulianDate.
    let whole = mean.floor();
    let fraction = (mean - whole) + correction;
    let day_shift = fraction.floor();
    JulianDate::from_parts(
        2_451_550 + whole as i64 + day_shift as i64,
        fraction - day_shift,
    )
}

impl Ephemeris {
    fn solve_solar_seed(
        &mut self,
        seed: JulianDate,
        window: Option<SearchWindow>,
        use_ut1: bool,
    ) -> Result<Option<SolarEclipse>, Error> {
        let mut series = CorrectionSeries::new(self, seed)?;
        let maximum = greatest(seed, |t| axis_distance2(series.at(t)?))?;
        let at_peak = series.shadow(maximum)?;
        let penumbra = at_peak.cone(true)?;
        if penumbra < 0.0 {
            return Ok(None);
        }
        // Check the refined maximum in the caller's time scale, not the
        // approximate seed. Contacts may lie outside the search window.
        let output = |eph: &Self, t| if use_ut1 { eph.tt_to_ut1(t) } else { Ok(t) };
        let output_maximum = output(series.eph, maximum)?;
        if window.is_some_and(|w| {
            output_maximum < w.start
                || (!w.include_start && output_maximum == w.start)
                || output_maximum > w.end
        }) {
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
            for (tt, at_contact) in [(maximum, false), (c1, true), (c4, true)] {
                if series.shadow(tt)?.central_is_total(at_contact)? {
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
            maximum: output_maximum,
            contacts: SolarEclipseContacts {
                p1: output(series.eph, p1)?,
                c1: c1.map(|t| output(series.eph, t)).transpose()?,
                c4: c4.map(|t| output(series.eph, t)).transpose()?,
                p4: output(series.eph, p4)?,
            },
        }))
    }

    fn visit_global_solar_eclipses<T>(
        &mut self,
        window: SearchWindow,
        mut visit: impl FnMut(SolarEclipse) -> ControlFlow<T>,
    ) -> Result<Option<T>, Error> {
        let SearchWindow {
            start, end, ut1, ..
        } = window;
        require_interval(start, end)?;
        let start_tt = if ut1 { self.ut1_to_tt(start)? } else { start };
        let end_tt = if ut1 { self.ut1_to_tt(end)? } else { end };
        // The cheap seasonal filter can reject every lunation without
        // touching the ephemeris. Keep the bounded Rust API's coverage
        // checks at the padded start, and at the end if nothing is found.
        let coverage_start = start_tt.add_seconds(-COVERAGE_PROBE_PADDING_S)?;
        let coverage_end = end_tt.add_seconds(COVERAGE_PROBE_PADDING_S)?;
        self.eclipse_geometric(coverage_start, ECLIPSE_TARGETS)?;

        // Taiyin's bounded search: filter the lunation first and only then
        // construct a Meeus seed. Neither step needs an ephemeris evaluation.
        for k in (meeus_index(start_tt) - 1)..=(meeus_index(end_tt) + 1) {
            if !meeus_filter(k) {
                continue;
            }
            let seed = meeus_solar_seed(k)?;
            if start_tt.seconds_since(seed) > MEEUS_SEARCH_PADDING_DAYS * DAY {
                continue;
            }
            if seed.seconds_since(end_tt) > MEEUS_SEARCH_PADDING_DAYS * DAY {
                break;
            }
            if let Some(event) = self.solve_solar_seed(seed, Some(window), ut1)? {
                if let ControlFlow::Break(value) = visit(event) {
                    return Ok(Some(value));
                }
            }
        }
        self.eclipse_geometric(coverage_end, ECLIPSE_TARGETS)?;
        Ok(None)
    }

    fn search_global_solar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.visit_global_solar_eclipses(
            SearchWindow {
                start,
                end,
                ut1,
                include_start: false,
            },
            ControlFlow::Break,
        )
    }

    fn collect_global_solar_eclipses(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
    ) -> Result<Vec<SolarEclipse>, Error> {
        let mut events = Vec::new();
        self.visit_global_solar_eclipses(
            SearchWindow {
                start,
                end,
                ut1,
                include_start: true,
            },
            |event| {
                events.push(event);
                ControlFlow::<()>::Continue(())
            },
        )?;
        Ok(events)
    }

    /// First global solar eclipse with greatest eclipse in `(start, end]` (TT).
    ///
    /// Screens lunations with the Meeus filter before evaluating candidates.
    /// Contacts may fall outside the window. The search checks the ephemeris
    /// half a day before the start and (if no event is found) half a day
    /// after the end. Missing data at either check or any required sample is
    /// an error, not `None`.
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

    /// All global solar eclipses with greatest eclipse in `[start, end]` (TT),
    /// earliest first. Contacts can lie outside the window. Unlike the
    /// first-event search, this includes the start and scans the entire window.
    pub fn search_solar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, false)
    }

    /// As [`Self::search_solar_eclipses_tt`], with input and output in UT1.
    pub fn search_solar_eclipses_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<SolarEclipse>, Error> {
        self.collect_global_solar_eclipses(start, end, true)
    }

    fn solve_solar_eclipse_near(
        &mut self,
        near: JulianDate,
        use_ut1: bool,
    ) -> Result<Option<SolarEclipse>, Error> {
        let k = meeus_index(near);
        if !meeus_filter(k) {
            return Ok(None);
        }
        self.solve_solar_seed(meeus_solar_seed(k)?, None, use_ut1)
    }

    /// Solve the global solar eclipse for the Meeus lunation selected by
    /// `near`, a TT instant close to the expected eclipse. This neither
    /// searches subsequent lunations nor clips contacts to a search window.
    pub fn solve_solar_eclipse_at_tt(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(near, false)
    }

    /// As [`Self::solve_solar_eclipse_at_tt`], with input and output in UT1.
    pub fn solve_solar_eclipse_at_ut1(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.solve_solar_eclipse_near(self.ut1_to_tt(near)?, true)
    }
}

#[cfg(test)]
mod tests;
