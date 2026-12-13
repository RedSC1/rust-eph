//! Geometric osculating orbits, reference points, and actual apsides and nodes.
//! Port of Taiyin's runtime/events/orbital_events.cpp (Apache-2.0).

use std::f64::consts::{PI, TAU};

use crate::apparent::AU_KM;
use crate::frames::{cross, dot, j2000_days, mean_equator, multiply, rx, Matrix, Vector};
use crate::time::tdb_from_tt;
use crate::{ApparentFrame, Ephemeris, Error, JulianDate};

const DAY: f64 = 86_400.0;
const SUN: i32 = 10;
const MOON: i32 = 301;
const EARTH: i32 = 399;
const EARTH_GM: f64 = 398_600.435_507_022_66;
const MOON_GM: f64 = 4_902.800_118_457_55;
const SUN_GM: f64 = 132_712_440_041.279_42;
const SMALL: f64 = 1e-14;
const ROOT_TOLERANCE_DAYS: f64 = 1e-9;
const MAX_REFINE_ITERATIONS: usize = 48;
const SEED_INTERVALS: usize = 8;
const LOCAL_SCAN_INTERVALS: usize = 32;
const FRAME_DERIVATIVE_STEP_DAYS: f64 = 1e-3;

/// Orientation for geometric orbit elements. Only the axes are rotated;
/// their motion is not added to the body's physical velocity.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum OrbitFrame {
    Icrf,
    J2000MeanEquator,
    #[default]
    J2000Ecliptic,
    MeanEquatorOfDate,
    TrueEquatorOfDate,
    MeanEclipticOfDate,
    TrueEclipticOfDate,
    Cirs,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ApsisKind {
    Pericenter,
    Apocenter,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ApsisSearchDirection {
    #[default]
    Next,
    Previous,
}

pub use ApsisSearchDirection as OrbitalSearchDirection;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OrbitNodeKind {
    Ascending,
    Descending,
}

/// Instantaneous Keplerian elements fitted to the evaluated geometric state.
/// These are not the timings or distances of the next actual apsidal passage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OsculatingOrbit {
    pub body_id: i32,
    pub center_id: i32,
    pub frame: OrbitFrame,
    pub gravitational_parameter_au3_per_day2: f64,
    pub semi_major_axis_au: f64,
    pub eccentricity: f64,
    pub inclination_rad: f64,
    pub longitude_of_ascending_node_rad: f64,
    pub argument_of_periapsis_rad: f64,
    pub true_anomaly_rad: f64,
    /// Elliptic mean anomaly. An unbound orbit has no elliptic anomaly.
    pub mean_anomaly_rad: Option<f64>,
    pub periapsis_distance_au: f64,
    pub apoapsis_distance_au: Option<f64>,
    pub osculating_period_days: Option<f64>,
    pub current_distance_au: f64,
    pub radial_velocity_au_per_day: f64,
}

/// A physical extremum of the center-to-body distance in the selected data.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ApsisEvent {
    pub body_id: i32,
    pub center_id: i32,
    pub kind: ApsisKind,
    /// Same time scale (TT or UT1) as the search input.
    pub time: JulianDate,
    pub distance_au: f64,
    pub radial_velocity_au_per_day: f64,
}

/// A point in the requested frame, relative to the orbit's center.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrbitReferencePoint {
    pub position_au: [f64; 3],
    /// Undefined at zero distance (the second focus of an exactly circular orbit).
    pub longitude_rad: Option<f64>,
    pub latitude_rad: Option<f64>,
    pub distance_au: f64,
}

/// Points on an instantaneous elliptic orbit, plus its unoccupied focus.
/// These are not locations evaluated at the times of actual passages.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrbitReferencePoints {
    pub body_id: i32,
    pub center_id: i32,
    pub frame: OrbitFrame,
    pub ascending_node: OrbitReferencePoint,
    pub descending_node: OrbitReferencePoint,
    pub periapsis: OrbitReferencePoint,
    pub apoapsis: OrbitReferencePoint,
    pub second_focus: OrbitReferencePoint,
}

/// An actual crossing of the requested frame's reference plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrbitNodeEvent {
    pub body_id: i32,
    pub center_id: i32,
    pub frame: OrbitFrame,
    pub kind: OrbitNodeKind,
    /// Same time scale (TT or UT1) as the search input.
    pub time: JulianDate,
    pub reference_plane_angle_rad: f64,
    pub distance_au: f64,
}

#[derive(Clone, Copy)]
struct OrbitModel {
    center: i32,
    mu: f64,
}

impl OrbitModel {
    fn for_body(body: i32) -> Result<Self, Error> {
        let gm = match body {
            1 | 199 => 22_031.868_551_400_003,
            2 | 299 => 324_858.592,
            3 => 403_503.235_625_480_2,
            399 => EARTH_GM,
            4 => 42_828.375_815_756_10,
            499 => 42_828.373_620_699_09,
            5 => 126_712_764.099_999_98,
            599 => 126_686_531.900_370_4,
            6 => 37_940_584.841_799_997,
            699 => 37_931_206.234_361_67,
            7 => 5_794_556.399_999_998_5,
            799 => 5_793_951.256_527_211,
            8 => 6_836_527.100_580_399,
            899 => 6_835_103.145_462_294,
            9 => 975.5,
            999 => 869.613_817_760_874_8,
            MOON => MOON_GM,
            _ => return Err(Error::UnsupportedOrbitalBody(body)),
        };
        let (center, total_gm) = if body == MOON {
            (EARTH, EARTH_GM + gm)
        } else {
            (SUN, SUN_GM + gm)
        };
        Ok(Self {
            center,
            mu: total_gm * DAY * DAY / (AU_KM * AU_KM * AU_KM),
        })
    }
}

#[derive(Clone, Copy)]
struct Sample {
    r: Vector,
    v: Vector,
    distance: f64,
    rv: f64,
    rv_rate: f64,
}

impl Sample {
    fn new(r: Vector, v: Vector, acceleration: Vector) -> Result<Self, Error> {
        let distance = dot(r, r).sqrt();
        let rv = dot(r, v);
        let rv_rate = dot(v, v) + dot(r, acceleration);
        if !distance.is_finite() || distance <= 0.0 || !rv.is_finite() || !rv_rate.is_finite() {
            return Err(Error::UndefinedOsculatingOrbit);
        }
        Ok(Self {
            r,
            v,
            distance,
            rv,
            rv_rate,
        })
    }
}

fn norm_angle(angle: f64) -> f64 {
    let r = angle.rem_euclid(TAU);
    if r == TAU {
        0.0
    } else {
        r
    }
}

fn mean_anomaly_from_true_anomaly(f: f64, e: f64) -> f64 {
    let eccentric = ((1.0 - e * e).max(0.0).sqrt() * f.sin()).atan2(e + f.cos());
    norm_angle(eccentric - e * eccentric.sin())
}

fn elements(
    body: i32,
    model: OrbitModel,
    frame: OrbitFrame,
    sample: Sample,
    r: Vector,
    v: Vector,
) -> Result<OsculatingOrbit, Error> {
    let radius = sample.distance;
    let mu = model.mu;
    let h = cross(r, v);
    let h_norm = dot(h, h).sqrt();
    let speed2 = dot(v, v);
    if h_norm <= SMALL || !h_norm.is_finite() || !speed2.is_finite() {
        return Err(Error::UndefinedOsculatingOrbit);
    }
    let vh = cross(v, h);
    let e_vec = std::array::from_fn(|i| vh[i] * mu.recip() - r[i] * radius.recip());
    let e = dot(e_vec, e_vec).sqrt();
    let energy = 0.5 * speed2 - mu / radius;
    if !e.is_finite() || !energy.is_finite() || energy.abs() <= SMALL {
        return Err(Error::UndefinedOsculatingOrbit);
    }
    let a = -mu / (2.0 * energy);
    let horizontal_h = (h[0] * h[0] + h[1] * h[1]).sqrt();
    let inclination = horizontal_h.atan2(h[2]);
    let node = [-h[1], h[0], 0.0];
    let node_long = if horizontal_h > SMALL {
        norm_angle(node[1].atan2(node[0]))
    } else {
        0.0
    };
    let elliptic = a > 0.0 && e < 1.0;
    let (argument, true_anomaly, mean_anomaly) = if e > SMALL {
        let argp = if horizontal_h > SMALL {
            let s = dot(cross(node, e_vec), h) / (horizontal_h * e * h_norm);
            let c = dot(node, e_vec) / (horizontal_h * e);
            s.atan2(c)
        } else {
            // At zero inclination Ω is conventionally zero. A retrograde
            // equatorial orbit reverses the in-plane orientation.
            let y = if h[2] < 0.0 { -e_vec[1] } else { e_vec[1] };
            y.atan2(e_vec[0])
        };
        let s = dot(cross(e_vec, r), h) / (e * radius * h_norm);
        let c = dot(e_vec, r) / (e * radius);
        let true_anomaly = norm_angle(s.atan2(c));
        let mean_anomaly = elliptic.then(|| mean_anomaly_from_true_anomaly(true_anomaly, e));
        (norm_angle(argp), true_anomaly, mean_anomaly)
    } else {
        // Circular convention: ω=0, argument of latitude supplies the phase.
        let latitude_argument = if horizontal_h > SMALL {
            let s = dot(cross(node, r), h) / (horizontal_h * radius * h_norm);
            let c = dot(node, r) / (horizontal_h * radius);
            s.atan2(c)
        } else {
            let y = if h[2] < 0.0 { -r[1] } else { r[1] };
            y.atan2(r[0])
        };
        let phase = norm_angle(latitude_argument);
        (0.0, phase, elliptic.then_some(phase))
    };
    Ok(OsculatingOrbit {
        body_id: body,
        center_id: model.center,
        frame,
        gravitational_parameter_au3_per_day2: mu,
        semi_major_axis_au: a,
        eccentricity: e,
        inclination_rad: inclination,
        longitude_of_ascending_node_rad: node_long,
        argument_of_periapsis_rad: argument,
        true_anomaly_rad: true_anomaly,
        mean_anomaly_rad: mean_anomaly,
        periapsis_distance_au: a * (1.0 - e),
        apoapsis_distance_au: elliptic.then_some(a * (1.0 + e)),
        osculating_period_days: elliptic.then(|| TAU * (a * a * a / mu).sqrt()),
        current_distance_au: radius,
        radial_velocity_au_per_day: sample.rv / radius,
    })
}

fn reference_point(position: Vector, allow_zero: bool) -> Result<OrbitReferencePoint, Error> {
    let distance = dot(position, position).sqrt();
    if !distance.is_finite() || (!allow_zero && distance == 0.0) {
        return Err(Error::UndefinedOsculatingOrbit);
    }
    let nonzero = distance > 0.0;
    Ok(OrbitReferencePoint {
        position_au: position,
        longitude_rad: nonzero.then(|| norm_angle(position[1].atan2(position[0]))),
        latitude_rad: nonzero.then(|| (position[2] / distance).clamp(-1.0, 1.0).asin()),
        distance_au: distance,
    })
}

fn reference_points(orbit: OsculatingOrbit) -> Result<OrbitReferencePoints, Error> {
    let a = orbit.semi_major_axis_au;
    let e = orbit.eccentricity;
    let w = orbit.argument_of_periapsis_rad;
    if a <= 0.0 || !(0.0..1.0).contains(&e) || !w.is_finite() {
        return Err(Error::UndefinedOsculatingOrbit);
    }
    let p = a * (1.0 - e * e);
    let (sin_w, cos_w) = (w.sin(), w.cos());
    let node = orbit.longitude_of_ascending_node_rad;
    let (sin_node, cos_node) = (node.sin(), node.cos());
    let i = orbit.inclination_rad;
    let peri = [
        cos_node * cos_w - sin_node * sin_w * i.cos(),
        sin_node * cos_w + cos_node * sin_w * i.cos(),
        sin_w * i.sin(),
    ];
    let ascend = p / (1.0 + e * cos_w);
    let descend = p / (1.0 - e * cos_w);
    let apo = orbit
        .apoapsis_distance_au
        .ok_or(Error::UndefinedOsculatingOrbit)?;
    Ok(OrbitReferencePoints {
        body_id: orbit.body_id,
        center_id: orbit.center_id,
        frame: orbit.frame,
        ascending_node: reference_point([cos_node * ascend, sin_node * ascend, 0.0], false)?,
        descending_node: reference_point([-cos_node * descend, -sin_node * descend, 0.0], false)?,
        periapsis: reference_point(peri.map(|x| x * orbit.periapsis_distance_au), false)?,
        apoapsis: reference_point(peri.map(|x| x * -apo), false)?,
        second_focus: reference_point(peri.map(|x| x * (-2.0 * a * e)), true)?,
    })
}

#[derive(Clone, Copy)]
enum Scale {
    Tt,
    Ut1,
}

impl Scale {
    fn tt(self, eph: &Ephemeris, t: JulianDate) -> Result<JulianDate, Error> {
        match self {
            Self::Tt => Ok(t),
            Self::Ut1 => eph.ut1_to_tt(t),
        }
    }
}

#[derive(Clone, Copy)]
struct RootSample {
    value: f64,
    derivative: f64,
    distance: f64,
    position: Vector,
}

#[derive(Clone, Copy)]
struct EpochSample(JulianDate, RootSample);

type Evaluate<'a> = dyn FnMut(JulianDate) -> Result<RootSample, Error> + 'a;

fn offset(t: JulianDate, days: f64) -> Result<JulianDate, Error> {
    t.add_seconds(days * DAY)
}

fn span(hi: JulianDate, lo: JulianDate) -> f64 {
    hi.seconds_since(lo) / DAY
}

#[derive(Clone, Copy)]
enum Crossing {
    Rising,
    Falling,
}

impl Crossing {
    fn matches(self, lo: f64, hi: f64) -> bool {
        match self {
            Self::Rising => lo < 0.0 && hi > 0.0,
            Self::Falling => lo > 0.0 && hi < 0.0,
        }
    }
}

fn refine_root(
    mut lo: EpochSample,
    mut hi: EpochSample,
    eval: &mut Evaluate<'_>,
) -> Result<EpochSample, Error> {
    let mut bisect_next = false;
    for iteration in 0..MAX_REFINE_ITERATIONS {
        let width = span(hi.0, lo.0);
        let midpoint = offset(lo.0, 0.5 * width)?;
        let mut candidate = midpoint;
        if !bisect_next {
            let reference = if lo.1.value.abs() < hi.1.value.abs() {
                lo
            } else {
                hi
            };
            if reference.1.derivative.is_finite() && reference.1.derivative.abs() > SMALL {
                let step = -reference.1.value / reference.1.derivative;
                if let Ok(t) = offset(reference.0, step) {
                    if lo.0 < t && t < hi.0 {
                        candidate = t;
                    }
                }
            }
            if candidate == midpoint && (hi.1.value - lo.1.value).abs() > SMALL {
                let step = -lo.1.value * width / (hi.1.value - lo.1.value);
                if let Ok(t) = offset(lo.0, step) {
                    if lo.0 < t && t < hi.0 {
                        candidate = t;
                    }
                }
            }
        }

        // As in C++: a tiny interpolated step can stall against one end of a
        // wide bracket. Probe for a narrow sign change; otherwise bisect next.
        let probe_step = 0.5 * ROOT_TOLERANCE_DAYS;
        let mut probed = false;
        if width > ROOT_TOLERANCE_DAYS && candidate != midpoint {
            if span(candidate, lo.0) < probe_step {
                candidate = offset(lo.0, probe_step)?;
                probed = true;
            } else if span(hi.0, candidate) < probe_step {
                candidate = offset(hi.0, -probe_step)?;
                probed = true;
            }
        }
        let s = EpochSample(candidate, eval(candidate)?);
        if !s.1.value.is_finite() {
            return Err(Error::EventSearchDidNotConverge);
        }
        if s.1.value == 0.0 || width <= ROOT_TOLERANCE_DAYS {
            return Ok(s);
        }
        if lo.1.value.is_sign_negative() != s.1.value.is_sign_negative() {
            hi = s;
        } else {
            lo = s;
        }
        if (probed || iteration + 1 == MAX_REFINE_ITERATIONS)
            && span(hi.0, lo.0) <= ROOT_TOLERANCE_DAYS
        {
            return Ok(if lo.1.value.abs() < hi.1.value.abs() {
                lo
            } else {
                hi
            });
        }
        bisect_next = probed;
    }
    Err(Error::EventSearchDidNotConverge)
}

fn scan(
    start: JulianDate,
    end: JulianDate,
    intervals: usize,
    crossing: Crossing,
    accept: &impl Fn(JulianDate) -> bool,
    eval: &mut Evaluate<'_>,
) -> Result<Option<EpochSample>, Error> {
    let width = span(end, start);
    let mut prev = EpochSample(start, eval(start)?);
    for i in 1..=intervals {
        let t = if i == intervals {
            end
        } else {
            offset(start, width * i as f64 / intervals as f64)?
        };
        let next = EpochSample(t, eval(t)?);
        let (lo, hi) = if width < 0.0 {
            (next, prev)
        } else {
            (prev, next)
        };
        if crossing.matches(lo.1.value, hi.1.value) {
            let event = refine_root(lo, hi, eval)?;
            if accept(event.0) {
                return Ok(Some(event));
            }
        }
        prev = next;
    }
    Ok(None)
}

fn search(
    t: JulianDate,
    crossing: Crossing,
    direction: OrbitalSearchDirection,
    phase: f64,
    period: f64,
    mean: f64,
    eval: &mut Evaluate<'_>,
) -> Result<Option<EpochSample>, Error> {
    if !period.is_finite() || period <= 0.0 || !mean.is_finite() {
        return Err(Error::UndefinedOsculatingOrbit);
    }
    let reverse = direction == OrbitalSearchDirection::Previous;
    let sign = if reverse { -1.0 } else { 1.0 };
    let origin = offset(t, sign * (4.0 * ROOT_TOLERANCE_DAYS).max(period * 1e-8))?;
    let limit = offset(t, sign * ROOT_TOLERANCE_DAYS)?;
    let accept = |t| if reverse { t < limit } else { t > limit };
    let delta = norm_angle(phase - mean);
    let delta = if reverse && delta != 0.0 {
        delta - TAU
    } else {
        delta
    };
    let seed = offset(origin, delta / (TAU / period))?;
    let half_window = period / 16.0;
    let lo = offset(seed, -half_window)?;
    let hi = offset(seed, half_window)?;
    if let Some(event) = scan(lo, hi, SEED_INTERVALS, crossing, &accept, eval)? {
        return Ok(Some(event));
    }
    // Perturbations can shift the physical event out of the osculating
    // window. Rescan the same data over 1.25 periods, in search direction.
    scan(
        origin,
        offset(origin, sign * 1.25 * period)?,
        LOCAL_SCAN_INTERVALS,
        crossing,
        &accept,
        eval,
    )
}

impl Ephemeris {
    fn orbital_sample(
        &mut self,
        body: i32,
        model: OrbitModel,
        tt: JulianDate,
    ) -> Result<Sample, Error> {
        let (state, acc) =
            self.state_at_epoch_with_derivatives::<true>(body, model.center, tdb_from_tt(tt, self.tdb_model))?;
        Sample::new(
            state.position_km.map(|x| x / AU_KM),
            state.velocity_km_s.map(|x| x * (DAY / AU_KM)),
            acc.map(|x| x * (DAY * DAY / AU_KM)),
        )
    }

    fn orbit_frame_matrix(&mut self, tt: JulianDate, frame: OrbitFrame) -> Matrix {
        match frame {
            OrbitFrame::Icrf => [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            OrbitFrame::Cirs => self.of_date_rotations(tt).cirs_matrix(),
            OrbitFrame::TrueEquatorOfDate | OrbitFrame::TrueEclipticOfDate => {
                let orientation = self.of_date_rotations(tt);
                let f = if frame == OrbitFrame::TrueEquatorOfDate {
                    ApparentFrame::TrueEquatorOfDate
                } else {
                    ApparentFrame::TrueEclipticOfDate
                };
                orientation.rotation_matrix(f)
            }
            _ => {
                let days = if matches!(
                    frame,
                    OrbitFrame::J2000MeanEquator | OrbitFrame::J2000Ecliptic
                ) {
                    0.0
                } else {
                    j2000_days(tt)
                };
                let (equator, eps) = mean_equator(days, self.precession_model());
                if matches!(
                    frame,
                    OrbitFrame::J2000Ecliptic | OrbitFrame::MeanEclipticOfDate
                ) {
                    multiply(rx(eps), equator)
                } else {
                    equator
                }
            }
        }
    }

    fn orbital_plane_sample(
        &mut self,
        sample: Sample,
        tt: JulianDate,
        frame: OrbitFrame,
    ) -> Result<RootSample, Error> {
        let frame_rate = if matches!(
            frame,
            OrbitFrame::Icrf | OrbitFrame::J2000MeanEquator | OrbitFrame::J2000Ecliptic
        ) {
            0.0
        } else {
            // As in C++ calc_apparent_matrices: the derivative is per TT day.
            // Only the third row is needed for the plane crossing.
            let plus = self.orbit_frame_matrix(offset(tt, FRAME_DERIVATIVE_STEP_DAYS)?, frame)[2];
            let minus = self.orbit_frame_matrix(offset(tt, -FRAME_DERIVATIVE_STEP_DAYS)?, frame)[2];
            let dz =
                std::array::from_fn(|i| (plus[i] - minus[i]) / (2.0 * FRAME_DERIVATIVE_STEP_DAYS));
            dot(dz, sample.r)
        };
        let matrix = self.orbit_frame_matrix(tt, frame);
        let position = matrix.map(|row| dot(row, sample.r));
        let derivative = dot(matrix[2], sample.v) + frame_rate;
        if !position.iter().all(|x| x.is_finite()) || !derivative.is_finite() {
            return Err(Error::UndefinedOsculatingOrbit);
        }
        Ok(RootSample {
            value: position[2],
            derivative,
            distance: sample.distance,
            position,
        })
    }

    /// Instantaneous orbit from the geometric state at TT. The Moon is
    /// relative to Earth; the major planets, Earth and EMB are relative to
    /// the Sun. A missing physical body is not replaced by its barycenter.
    pub fn osculating_orbit_tt(
        &mut self,
        body: i32,
        tt: JulianDate,
        frame: OrbitFrame,
    ) -> Result<OsculatingOrbit, Error> {
        let model = OrbitModel::for_body(body)?;
        let sample = self.orbital_sample(body, model, tt)?;
        let matrix = self.orbit_frame_matrix(tt, frame);
        let rotate = |v| matrix.map(|row| dot(row, v));
        elements(
            body,
            model,
            frame,
            sample,
            rotate(sample.r),
            rotate(sample.v),
        )
    }

    /// Same geometric elements as [Self::osculating_orbit_tt], supplied in UT1.
    pub fn osculating_orbit_ut1(
        &mut self,
        body: i32,
        ut1: JulianDate,
        frame: OrbitFrame,
    ) -> Result<OsculatingOrbit, Error> {
        self.osculating_orbit_tt(body, self.ut1_to_tt(ut1)?, frame)
    }

    /// Nodes, apsides and the second focus of the osculating ellipse at TT.
    /// For actual crossings, use [Self::search_body_plane_node_tt].
    pub fn orbit_reference_points_tt(
        &mut self,
        body: i32,
        tt: JulianDate,
        frame: OrbitFrame,
    ) -> Result<OrbitReferencePoints, Error> {
        reference_points(self.osculating_orbit_tt(body, tt, frame)?)
    }

    /// Same instantaneous reference points as [Self::orbit_reference_points_tt], in UT1.
    pub fn orbit_reference_points_ut1(
        &mut self,
        body: i32,
        ut1: JulianDate,
        frame: OrbitFrame,
    ) -> Result<OrbitReferencePoints, Error> {
        self.orbit_reference_points_tt(body, self.ut1_to_tt(ut1)?, frame)
    }

    fn search_apsis(
        &mut self,
        body: i32,
        kind: ApsisKind,
        start: JulianDate,
        direction: ApsisSearchDirection,
        scale: Scale,
    ) -> Result<Option<ApsisEvent>, Error> {
        let model = OrbitModel::for_body(body)?;
        let orbit =
            self.osculating_orbit_tt(body, scale.tt(self, start)?, OrbitFrame::J2000Ecliptic)?;
        let period = orbit
            .osculating_period_days
            .ok_or(Error::UndefinedOsculatingOrbit)?;
        let mean = orbit
            .mean_anomaly_rad
            .ok_or(Error::UndefinedOsculatingOrbit)?;
        let (crossing, phase) = match kind {
            ApsisKind::Pericenter => (Crossing::Rising, 0.0),
            ApsisKind::Apocenter => (Crossing::Falling, PI),
        };
        let event = search(start, crossing, direction, phase, period, mean, &mut |t| {
            let s = self.orbital_sample(body, model, scale.tt(self, t)?)?;
            Ok(RootSample {
                value: s.rv,
                derivative: s.rv_rate,
                distance: s.distance,
                position: s.r,
            })
        })?;
        Ok(event.map(|EpochSample(time, s)| ApsisEvent {
            body_id: body,
            center_id: model.center,
            kind,
            time,
            distance_au: s.distance,
            radial_velocity_au_per_day: s.value / s.distance,
        }))
    }

    /// Find the next or previous actual apsis at TT, without returning the
    /// same event when starting at it. No root in the local search returns
    /// `None`; a failed ephemeris evaluation remains an error.
    pub fn search_body_apsis_tt(
        &mut self,
        body: i32,
        kind: ApsisKind,
        start: JulianDate,
        direction: ApsisSearchDirection,
    ) -> Result<Option<ApsisEvent>, Error> {
        self.search_apsis(body, kind, start, direction, Scale::Tt)
    }

    /// Same search as [Self::search_body_apsis_tt], in UT1.
    pub fn search_body_apsis_ut1(
        &mut self,
        body: i32,
        kind: ApsisKind,
        start: JulianDate,
        direction: ApsisSearchDirection,
    ) -> Result<Option<ApsisEvent>, Error> {
        self.search_apsis(body, kind, start, direction, Scale::Ut1)
    }

    fn search_plane_node(
        &mut self,
        body: i32,
        kind: OrbitNodeKind,
        start: JulianDate,
        frame: OrbitFrame,
        direction: OrbitalSearchDirection,
        scale: Scale,
    ) -> Result<Option<OrbitNodeEvent>, Error> {
        let model = OrbitModel::for_body(body)?;
        let orbit = self.osculating_orbit_tt(body, scale.tt(self, start)?, frame)?;
        if orbit.inclination_rad <= 1e-10 {
            return Err(Error::UndefinedOsculatingOrbit);
        }
        let period = orbit
            .osculating_period_days
            .ok_or(Error::UndefinedOsculatingOrbit)?;
        let mean = orbit
            .mean_anomaly_rad
            .ok_or(Error::UndefinedOsculatingOrbit)?;
        let (crossing, true_target) = match kind {
            OrbitNodeKind::Ascending => (Crossing::Rising, -orbit.argument_of_periapsis_rad),
            OrbitNodeKind::Descending => (Crossing::Falling, PI - orbit.argument_of_periapsis_rad),
        };
        let phase = mean_anomaly_from_true_anomaly(norm_angle(true_target), orbit.eccentricity);
        let event = search(start, crossing, direction, phase, period, mean, &mut |t| {
            let tt = scale.tt(self, t)?;
            let sample = self.orbital_sample(body, model, tt)?;
            self.orbital_plane_sample(sample, tt, frame)
        })?;
        Ok(event.map(|EpochSample(time, s)| OrbitNodeEvent {
            body_id: body,
            center_id: model.center,
            frame,
            kind,
            time,
            reference_plane_angle_rad: norm_angle(s.position[1].atan2(s.position[0])),
            distance_au: s.distance,
        }))
    }

    /// Find the next or previous geometric passage through the requested
    /// reference plane at TT. The osculating orbit only seeds the search.
    /// A missing bracket is `None`; failed evaluation or refinement is an error.
    pub fn search_body_plane_node_tt(
        &mut self,
        body: i32,
        kind: OrbitNodeKind,
        start: JulianDate,
        frame: OrbitFrame,
        direction: OrbitalSearchDirection,
    ) -> Result<Option<OrbitNodeEvent>, Error> {
        self.search_plane_node(body, kind, start, frame, direction, Scale::Tt)
    }

    /// Same crossing search as [Self::search_body_plane_node_tt], in UT1.
    pub fn search_body_plane_node_ut1(
        &mut self,
        body: i32,
        kind: OrbitNodeKind,
        start: JulianDate,
        frame: OrbitFrame,
        direction: OrbitalSearchDirection,
    ) -> Result<Option<OrbitNodeEvent>, Error> {
        self.search_plane_node(body, kind, start, frame, direction, Scale::Ut1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_equatorial_and_unbound_conventions() {
        let model = OrbitModel {
            center: SUN,
            mu: 1.0,
        };
        for (v, angle) in [([-1.0, 0.0, 0.0], PI / 2.0), ([1.0, 0.0, 0.0], 1.5 * PI)] {
            let sample = Sample::new([0.0, 1.0, 0.0], v, [0.0; 3]).unwrap();
            let x = elements(4, model, OrbitFrame::Icrf, sample, sample.r, sample.v).unwrap();
            assert_eq!(x.eccentricity, 0.0);
            assert_eq!(x.longitude_of_ascending_node_rad, 0.0);
            assert_eq!(x.argument_of_periapsis_rad, 0.0);
            assert_eq!(x.true_anomaly_rad, angle);
            assert_eq!(x.mean_anomaly_rad, Some(angle));
            assert_eq!(x.osculating_period_days, Some(TAU));
            let points = reference_points(x).unwrap();
            assert_eq!(points.second_focus.distance_au, 0.0);
            assert_eq!(points.second_focus.longitude_rad, None);
            assert_eq!(points.second_focus.latitude_rad, None);
        }
        let sample = Sample::new([1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0; 3]).unwrap();
        let x = elements(4, model, OrbitFrame::Icrf, sample, sample.r, sample.v).unwrap();
        assert_eq!(x.semi_major_axis_au, -0.5);
        assert_eq!(x.eccentricity, 3.0);
        assert_eq!(x.periapsis_distance_au, 1.0);
        assert_eq!(x.apoapsis_distance_au, None);
        assert_eq!(x.osculating_period_days, None);
        assert_eq!(x.mean_anomaly_rad, None);
        assert!(matches!(
            reference_points(x),
            Err(Error::UndefinedOsculatingOrbit)
        ));
    }

    #[test]
    fn starting_at_an_apsis_moves_forward_or_backward_to_the_next_cycle() {
        let start = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let mut evaluate = |t: JulianDate| {
            let x = TAU * span(t, start) / 10.0;
            Ok(RootSample {
                position: [0.0; 3],
                distance: 1.0,
                value: x.sin(),
                derivative: x.cos() * (TAU / 10.0),
            })
        };
        for (dir, expected) in [
            (ApsisSearchDirection::Next, 10.0),
            (ApsisSearchDirection::Previous, -10.0),
        ] {
            let e = search(start, Crossing::Rising, dir, 0.0, 10.0, 0.0, &mut evaluate)
                .unwrap()
                .unwrap();
            assert!((span(e.0, start) - expected).abs() <= ROOT_TOLERANCE_DAYS);
        }
    }

    #[test]
    fn a_tiny_step_that_stays_on_one_side_is_followed_by_bisection() {
        let lo = JulianDate::from_parts(2_451_545, 0.25).unwrap();
        let hi = offset(lo, 0.001).unwrap();
        let root = offset(lo, 0.000_267_318_16).unwrap();
        let sample = |t| {
            let value = span(t, root);
            RootSample {
                value,
                derivative: value.abs() / 1e-11,
                distance: 1.0,
                position: [0.0; 3],
            }
        };
        let mut trials = Vec::new();
        let event = refine_root(
            EpochSample(lo, sample(lo)),
            EpochSample(hi, sample(hi)),
            &mut |t| {
                trials.push(t);
                Ok(sample(t))
            },
        )
        .unwrap();
        assert_eq!(trials[0], offset(lo, 0.5 * ROOT_TOLERANCE_DAYS).unwrap());
        assert_eq!(
            trials[1],
            offset(trials[0], 0.5 * span(hi, trials[0])).unwrap()
        );
        assert!(span(event.0, root).abs() <= ROOT_TOLERANCE_DAYS);
    }

    #[test]
    fn exhausted_wide_bracket_does_not_return_an_event() {
        let lo = JulianDate::from_parts(2_451_545, 0.25).unwrap();
        let hi = offset(lo, 10_000.0).unwrap();
        let root = offset(lo, 2_718.281_828_459).unwrap();
        let sample = |t| {
            let value = span(t, root);
            RootSample {
                value,
                derivative: value.abs() / 1e-11,
                distance: 1.0,
                position: [0.0; 3],
            }
        };
        let mut trials = 0;
        let result = refine_root(
            EpochSample(lo, sample(lo)),
            EpochSample(hi, sample(hi)),
            &mut |t| {
                trials += 1;
                Ok(sample(t))
            },
        );
        assert!(matches!(result, Err(Error::EventSearchDidNotConverge)));
        assert_eq!(trials, MAX_REFINE_ITERATIONS);
    }
}
