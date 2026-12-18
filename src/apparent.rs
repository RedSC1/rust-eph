use crate::body_id::{EARTH, MOON, SSB};
use crate::time::{tdb_from_tt, Epoch};
use crate::{ApparentFrame, Ephemeris, Error, JulianDate, State};

mod barycenter;
mod batch;
mod eclipse_state;
mod kinematics;
mod longitude_rate;
mod occultation;
mod relativity;
mod small_body;

pub(crate) use crate::body_id::SUN;
pub use barycenter::PlanetResolution;
pub(crate) use kinematics::Motion;
pub use relativity::{
    ApparentCorrections, ApparentKinematics, DeflectionModel, Deflector, PositionMode,
    PositionOptions,
};

pub(crate) const AU_KM: f64 = 149_597_870.7;
pub(crate) const LIGHT_SECONDS_PER_KM: f64 = (0.00577551833109 * 86_400.0) / AU_KM;
const SOLAR_SCHWARZSCHILD_KM: f64 = 1.97412574336e-8 * AU_KM;
const SOLAR_DEFLECTION_LIMIT: f64 = 1e-6;
const LIGHT_TIME_TOLERANCE: f64 = 1e-13 * 86_400.0;
const LONGITUDE_RATE_STEP_SECONDS: f64 = 30.0;

type Vector = [f64; 3];

/// ICRF deltas from geometric -> light time -> deflection -> aberration.
/// Only the solar eclipse interpolation samples these; other callers still
/// solve their corrections at the requested instant.
pub(crate) type ApparentDeltas = [Vector; 3];

pub(crate) const ECLIPSE_TARGETS: [i32; 2] = [MOON, SUN];

/// Geocentric apparent position in ICRF axes, not the true equator of date.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ApparentPosition {
    pub position_km: [f64; 3],
    pub distance_km: f64,
    pub right_ascension_rad: f64,
    pub declination_rad: f64,
    pub light_time_seconds: f64,
}

/// Apparent place in the axes named by `frame`, relative to the requested observer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FramedApparentPosition {
    pub frame: ApparentFrame,
    pub position_km: [f64; 3],
    pub distance_km: f64,
    /// Right ascension in equatorial axes, or longitude in ecliptic axes.
    pub longitude_rad: f64,
    /// Declination in equatorial axes, or latitude in ecliptic axes.
    pub latitude_rad: f64,
    pub light_time_seconds: f64,
}

/// Spherical projection of a Cartesian position and velocity in the same axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SphericalState {
    pub longitude_rad: f64,
    pub latitude_rad: f64,
    pub distance_km: f64,
    pub longitude_rad_per_day: f64,
    pub latitude_rad_per_day: f64,
    pub distance_km_per_s: f64,
}

impl State {
    /// Convert km and km/s to angles, distance and rates. Longitude and its
    /// derivative are undefined on the coordinate pole, which returns an error.
    pub fn spherical(self) -> Result<SphericalState, Error> {
        let (u, du, distance_km, distance_km_per_s) =
            eclipse_state::unit_rate(self.position_km, self.velocity_km_s)?;
        let [x, y, z] = u;
        let [dx, dy, dz] = du;
        let h = x.hypot(y);
        if h <= 0.0 || !du.into_iter().all(f64::is_finite) {
            return Err(Error::UndefinedDirection);
        }
        Ok(SphericalState {
            longitude_rad: crate::houses::unsigned(y.atan2(x)),
            latitude_rad: z.atan2(h),
            distance_km,
            longitude_rad_per_day: ((x / h) * dy - (y / h) * dx) / h * 86_400.0,
            latitude_rad_per_day: (h * dz - z * ((x / h) * dx + (y / h) * dy)) * 86_400.0,
            distance_km_per_s,
        })
    }
}

pub(crate) struct ApparentCartesian {
    direction: Vector,
    pub(crate) distance_km: f64,
    pub(crate) light_time_seconds: f64,
}

impl ApparentCartesian {
    pub(crate) fn position_km(&self) -> Vector {
        self.direction.map(|component| component * self.distance_km)
    }

    fn framed(&self, frame: ApparentFrame) -> FramedApparentPosition {
        let [x, y, z] = self.direction;
        let mut longitude = y.atan2(x).rem_euclid(std::f64::consts::TAU);
        if longitude == std::f64::consts::TAU {
            longitude = 0.0;
        }
        FramedApparentPosition {
            frame,
            position_km: self.position_km(),
            distance_km: self.distance_km,
            longitude_rad: longitude,
            latitude_rad: z.atan2(x.hypot(y)),
            light_time_seconds: self.light_time_seconds,
        }
    }
}

fn add(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}

fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn scale(v: Vector, factor: f64) -> Vector {
    v.map(|x| x * factor)
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn direction(v: Vector) -> Result<(Vector, f64), Error> {
    let d = dot(v, v).sqrt();
    if !d.is_finite() || d <= 0.0 {
        return Err(Error::UndefinedDirection);
    }
    Ok((scale(v, d.recip()), d))
}

fn solar_deflection(p: Vector, source: Vector, observer_from_sun: Vector) -> Result<Vector, Error> {
    let (e, distance) = direction(observer_from_sun)?;
    let (q, _) = direction(add(observer_from_sun, source))?;
    let factor =
        SOLAR_SCHWARZSCHILD_KM / (distance * (1.0 + dot(q, e)).max(SOLAR_DEFLECTION_LIMIT));
    let correction = scale(sub(scale(e, dot(p, q)), scale(q, dot(p, e))), factor);
    direction(add(p, correction)).map(|(v, _)| v)
}

pub(crate) fn annual_aberration(
    u: Vector,
    observer_velocity: Vector,
    sun_distance: f64,
) -> Result<Vector, Error> {
    let beta = scale(observer_velocity, LIGHT_SECONDS_PER_KM);
    let inv_gamma = (1.0 - dot(beta, beta)).sqrt();
    let ub = dot(u, beta);
    let boost = scale(beta, 1.0 + ub / (1.0 + inv_gamma));
    let potential = scale(
        sub(beta, scale(u, ub)),
        SOLAR_SCHWARZSCHILD_KM / sun_distance,
    );
    direction(add(add(scale(u, inv_gamma), boost), potential)).map(|(v, _)| v)
}

pub(crate) fn correct_apparent_direction(
    p: Vector,
    source: Vector,
    observer_from_sun: Vector,
    observer_velocity: Vector,
    deflect: bool,
) -> Result<Vector, Error> {
    let deflected = if deflect {
        solar_deflection(p, source, observer_from_sun)?
    } else {
        p
    };
    let (_, sun_distance) = direction(observer_from_sun)?;
    annual_aberration(deflected, observer_velocity, sun_distance)
}

pub(crate) fn longitude_direction([x, y, _]: Vector) -> Result<[f64; 2], Error> {
    let length = x.hypot(y);
    if !length.is_finite() || length <= 0.0 {
        return Err(Error::UndefinedDirection);
    }
    Ok([x / length, y / length])
}

fn short_arc([x0, y0]: [f64; 2], [x1, y1]: [f64; 2]) -> f64 {
    (x0 * y1 - y0 * x1).atan2(x0 * x1 + y0 * y1)
}

fn validate_apparent_body_observer(target: i32, observer: i32) -> Result<(), Error> {
    if target == observer {
        return Err(Error::UndefinedDirection);
    }
    if observer == SUN {
        // The correction terms use separation from the solar deflector.
        // Do not silently turn them off at the singular center.
        return Err(Error::UnsupportedApparentObserver(observer));
    }
    Ok(())
}

fn validate_body_position_observer(
    target: i32,
    observer: i32,
    mode: PositionMode,
    corrections: ApparentCorrections<'_>,
) -> Result<(), Error> {
    if target == observer {
        return Err(Error::UndefinedDirection);
    }
    if matches!(mode, PositionMode::Apparent { .. }) {
        corrections.validate()?;
        if observer == SUN
            && (mode.aberration()
                || ((mode.deflection() || mode.shapiro(corrections))
                    && corrections
                        .deflectors
                        .iter()
                        .any(|d| d.body_id == SUN && d.schwarzschild_radius_km > 0.0)))
        {
            return Err(Error::UnsupportedApparentObserver(observer));
        }
    }
    Ok(())
}

/// The moving-frame term is R-dot * position; derivatives of R are per day.
pub(crate) fn rotate_state(
    state: State,
    m: crate::frames::Matrix,
    rate: crate::frames::Matrix,
) -> State {
    State {
        position_km: m.map(|row| dot(row, state.position_km)),
        velocity_km_s: add(
            m.map(|row| dot(row, state.velocity_km_s)),
            scale(rate.map(|row| dot(row, state.position_km)), 1.0 / 86_400.0),
        ),
    }
}

fn solve_light_time(
    reception: Epoch,
    observer: Vector,
    geometric: Vector,
    mut position_ssb: impl FnMut(Epoch) -> Result<Vector, Error>,
) -> Result<(Vector, Vector, f64, f64), Error> {
    let (_, initial_distance) = direction(geometric)?;
    let mut delay = initial_distance * LIGHT_SECONDS_PER_KM;
    for _ in 0..8 {
        let emitted = position_ssb(reception.shifted(-delay))?;
        let source = sub(emitted, observer);
        let (p, distance) = direction(source)?;
        let next_delay = distance * LIGHT_SECONDS_PER_KM;
        if (next_delay - delay).abs() <= LIGHT_TIME_TOLERANCE {
            return Ok((source, p, distance, next_delay));
        }
        delay = next_delay;
    }
    Err(Error::LightTimeDidNotConverge)
}

impl Ephemeris {
    fn astrometric_direction(
        &mut self,
        target: i32,
        reception: Epoch,
        observer: Vector,
        geometric: Vector,
    ) -> Result<(Vector, Vector, f64, f64), Error> {
        solve_light_time(reception, observer, geometric, |et| {
            self.position_at_epoch(target, SSB, et)
        })
    }

    // Position-only pair used by Taiyin's lunar-shadow sampler. Both bodies
    // share the observer, solar deflector and reception-TT output matrix;
    // each still gets its own exact light-time evaluation.
    pub(crate) fn lunar_shadow_apparent_pair_au(
        &mut self,
        tt: JulianDate,
    ) -> Result<[Vector; 2], Error> {
        let reception = tdb_from_tt(tt, self.tdb_model);
        let earth = self.state_at_epoch(EARTH, SSB, reception)?;
        let sun = self.position_at_epoch(SUN, SSB, reception)?;
        let from_sun = sub(earth.position_km, sun);
        let mut positions_au = [[0.0; 3]; 2];
        for (position_au, target) in positions_au.iter_mut().zip(ECLIPSE_TARGETS) {
            let body = if target == SUN {
                sun
            } else {
                self.position_at_epoch(target, SSB, reception)?
            };
            let (source, p, distance, _) = self.astrometric_direction(
                target,
                reception,
                earth.position_km,
                sub(body, earth.position_km),
            )?;
            let direction = correct_apparent_direction(
                p,
                source,
                from_sun,
                earth.velocity_km_s,
                target != SUN,
            )?;
            *position_au = scale(direction, distance / AU_KM);
        }
        let rotation = self.of_date_rotations(tt);
        Ok(positions_au.map(|p| rotation.rotate(ApparentFrame::TrueEclipticOfDate, p)))
    }

    /// Direct physical samples for the opt-in event solvers. Keep the
    /// reception frame and observer identical for all bodies in a sample.
    pub(crate) fn eclipse_corrected<const N: usize>(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
        targets: [i32; N],
        observer_offset: Option<State>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<[Vector; N], Error> {
        let mut positions = [[0.0; 3]; N];
        for (position, target) in positions.iter_mut().zip(targets) {
            *position = self
                .apparent_cartesian_for_body_configured(
                    target,
                    EARTH,
                    tt,
                    frame,
                    observer_offset,
                    Some(corrections),
                )?
                .position_km();
        }
        Ok(positions)
    }

    pub(crate) fn eclipse_geometric<const N: usize>(
        &mut self,
        tt: JulianDate,
        targets: [i32; N],
    ) -> Result<[Vector; N], Error> {
        let reception = tdb_from_tt(tt, self.tdb_model);
        let earth = self.position_at_epoch(EARTH, SSB, reception)?;
        let mut pair = [[0.0; 3]; N];
        for (p, target) in pair.iter_mut().zip(targets) {
            *p = sub(self.position_at_epoch(target, SSB, reception)?, earth);
        }
        Ok(pair)
    }

    pub(crate) fn eclipse_deltas<const N: usize>(
        &mut self,
        tt: JulianDate,
        targets: [i32; N],
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<[ApparentDeltas; N], Error> {
        let reception = tdb_from_tt(tt, self.tdb_model);
        let earth = self.state_at_epoch(EARTH, SSB, reception)?;
        let mut bodies = [[0.0; 3]; N];
        for (p, target) in bodies.iter_mut().zip(targets) {
            *p = self.position_at_epoch(target, SSB, reception)?;
        }
        let sun = match targets.iter().position(|&t| t == SUN) {
            Some(i) => bodies[i],
            None => self.position_at_epoch(SUN, SSB, reception)?,
        };
        let from_sun = sub(earth.position_km, sun);
        let (_, sun_distance) = direction(from_sun)?;
        let mut out = [[[0.0; 3]; 3]; N];
        for (i, (target, body)) in targets.into_iter().zip(bodies).enumerate() {
            let geometric = sub(body, earth.position_km);
            let (source, p, distance) = if let Some(options) =
                corrections.filter(|c| c.shapiro_delay)
            {
                let ray = self.solve_multi_shapiro(
                    target,
                    options.deflectors,
                    reception,
                    earth.position_km,
                    body,
                    |eph, epoch| eph.position_at_epoch(target, SSB, epoch),
                )?;
                (ray.source, ray.unit, ray.distance)
            } else {
                let (source, p, distance, _) =
                    self.astrometric_direction(target, reception, earth.position_km, geometric)?;
                (source, p, distance)
            };
            let direction = if let Some(options) = corrections {
                self.deflect_by_bodies(
                    Some(target),
                    options.deflectors,
                    reception,
                    earth.position_km,
                    source,
                    p,
                    options.deflection_model,
                )?
            } else if target == SUN {
                p
            } else {
                solar_deflection(p, source, from_sun)?
            };
            let deflected = if corrections.is_none() && target == SUN {
                source
            } else {
                scale(direction, distance)
            };
            let aberrated = scale(
                annual_aberration(direction, earth.velocity_km_s, sun_distance)?,
                distance,
            );
            out[i] = [
                sub(source, geometric),
                sub(deflected, source),
                sub(aberrated, deflected),
            ];
        }
        Ok(out)
    }

    /// Geocentric apparent place from a TT Julian date: iterative light time,
    /// solar deflection and relativistic annual aberration. Does not include
    /// frame-of-date rotation, Shapiro delay, topocentric parallax or refraction.
    pub fn apparent_tt(&mut self, target: i32, tt: JulianDate) -> Result<ApparentPosition, Error> {
        let place = self.apparent_tt_in_frame(target, tt, ApparentFrame::Icrf)?;
        Ok(ApparentPosition {
            position_km: place.position_km,
            distance_km: place.distance_km,
            right_ascension_rad: place.longitude_rad,
            declination_rad: place.latitude_rad,
            light_time_seconds: place.light_time_seconds,
        })
    }

    /// Geocentric apparent place in an explicit frame at the reception TT.
    /// True-of-date frames use this instance's Earth orientation model.
    pub fn apparent_tt_in_frame(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_at_offset(target, tt, frame, None)
    }

    /// Apparent place as seen from a body or system barycenter, by exact
    /// NAIF ID. The observer's state is taken at reception; the target is
    /// evaluated iteratively at emission. No observer-center substitution,
    /// local horizon, atmospheric refraction or Shapiro delay is applied.
    /// Frames of date still use the configured Earth-based axes, not the
    /// observer body's equator. The Sun's center is not a supported observer
    /// for the solar-deflection and relativistic-aberration model.
    pub fn apparent_from_body_tt(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .apparent_cartesian_for_body(target, observer, tt, frame, None)?
            .framed(frame))
    }

    /// Same apparent place, with reception UT1 converted to TT by the
    /// instance's time model. UT1 remains the Earth's time scale.
    pub fn apparent_from_body_ut1(
        &mut self,
        target: i32,
        observer: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_from_body_tt(target, observer, self.ut1_to_tt(ut1)?, frame)
    }

    pub(crate) fn apparent_at_offset(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .apparent_cartesian_at_offset(target, tt, frame, offset)?
            .framed(frame))
    }

    /// The Cartesian part of the apparent solve. A reception ICRF offset is
    /// relative to Earth and applied before light time, deflection and aberration.
    pub(crate) fn apparent_cartesian_at_offset(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<ApparentCartesian, Error> {
        self.apparent_cartesian_for_body(target, EARTH, tt, frame, offset)
    }

    fn apparent_cartesian_for_body(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<ApparentCartesian, Error> {
        self.apparent_cartesian_for_body_configured(target, observer, tt, frame, offset, None)
    }

    pub(crate) fn apparent_cartesian_for_body_configured(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<ApparentCartesian, Error> {
        validate_apparent_body_observer(target, observer)?;
        self.apparent_cartesian_from(
            observer,
            (tt, tdb_from_tt(tt, self.tdb_model)),
            frame,
            offset,
            target == SUN,
            PositionMode::default(),
            corrections.map(|options| (target, options)),
            None,
            |eph, et| eph.position_at_epoch(target, SSB, et),
        )
    }

    fn body_position_cartesian(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
        options: PositionOptions<'_>,
    ) -> Result<ApparentCartesian, Error> {
        self.body_position_cartesian_at(
            target,
            observer,
            (tt, tdb_from_tt(tt, self.tdb_model)),
            frame,
            offset,
            options,
            None,
        )
    }

    fn body_position_cartesian_at(
        &mut self,
        target: i32,
        observer: i32,
        epoch: (JulianDate, Epoch),
        frame: ApparentFrame,
        offset: Option<State>,
        options: PositionOptions<'_>,
        shared: Option<&mut batch::BatchReception>,
    ) -> Result<ApparentCartesian, Error> {
        validate_body_position_observer(target, observer, options.mode, options.corrections)?;
        self.apparent_cartesian_from(
            observer,
            epoch,
            frame,
            offset,
            target == SUN,
            options.mode,
            Some((target, options.corrections)),
            shared,
            |eph, et| eph.position_at_epoch(target, SSB, et),
        )
    }

    fn apparent_cartesian_from(
        &mut self,
        observer_id: i32,
        (tt, reception): (JulianDate, Epoch),
        frame: ApparentFrame,
        offset: Option<State>,
        is_sun: bool,
        mode: PositionMode,
        corrections: Option<(i32, ApparentCorrections<'_>)>,
        mut shared: Option<&mut batch::BatchReception>,
        mut position_ssb: impl FnMut(&mut Self, Epoch) -> Result<Vector, Error>,
    ) -> Result<ApparentCartesian, Error> {
        if let Some((_, options)) = corrections {
            if matches!(mode, PositionMode::Apparent { .. }) {
                options.validate()?;
            }
        }
        let (body, _) = self.reception_state::<false>(observer_id, reception, &mut shared)?;
        let observer = match offset {
            None => body,
            Some(o) => State {
                position_km: add(body.position_km, o.position_km),
                velocity_km_s: add(body.velocity_km_s, o.velocity_km_s),
            },
        };
        let target_pos = position_ssb(self, reception)?;
        let observer_from_sun = if mode.aberration() || corrections.is_none() {
            let sun_pos = if is_sun {
                target_pos
            } else {
                self.reception_state::<false>(SUN, reception, &mut shared)?
                    .0
                    .position_km
            };
            Some(sub(observer.position_km, sun_pos))
        } else {
            None
        };
        let geometric = sub(target_pos, observer.position_km);
        let (source, p, distance, delay) = match corrections {
            _ if mode == PositionMode::Geometric => {
                let (p, distance) = direction(geometric)?;
                (geometric, p, distance, 0.0)
            }
            Some((target, options)) if mode.shapiro(options) => {
                let light_time = self.solve_multi_shapiro(
                    target,
                    options.deflectors,
                    reception,
                    observer.position_km,
                    target_pos,
                    &mut position_ssb,
                )?;
                (
                    light_time.source,
                    light_time.unit,
                    light_time.distance,
                    light_time.seconds,
                )
            }
            _ => solve_light_time(reception, observer.position_km, geometric, |et| {
                position_ssb(self, et)
            })?,
        };
        let icrf = if let Some((target, options)) = corrections {
            let deflected = if mode.deflection() {
                self.deflect_by_bodies_with_reception(
                    Some(target),
                    options.deflectors,
                    reception,
                    observer.position_km,
                    source,
                    p,
                    options.deflection_model,
                    shared.as_deref_mut(),
                )?
            } else {
                p
            };
            if let Some(from_sun) = observer_from_sun {
                let (_, sun_distance) = direction(from_sun)?;
                annual_aberration(deflected, observer.velocity_km_s, sun_distance)?
            } else {
                deflected
            }
        } else {
            correct_apparent_direction(
                p,
                source,
                observer_from_sun.expect("the default pipeline uses the Sun"),
                observer.velocity_km_s,
                !is_sun,
            )?
        };
        // The output frame is at reception TT, not emission TDB.
        let direction = self.rotate_apparent_direction(tt, frame, icrf);
        Ok(ApparentCartesian {
            direction,
            distance_km: distance,
            light_time_seconds: delay,
        })
    }

    /// Same apparent place as `apparent_tt`, with the instant supplied in UT1.
    pub fn apparent_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
    ) -> Result<ApparentPosition, Error> {
        self.apparent_tt(target, self.ut1_to_tt(ut1)?)
    }

    /// Same explicit frame as `apparent_tt_in_frame`, with a UT1 input date.
    pub fn apparent_ut1_in_frame(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_tt_in_frame(target, self.ut1_to_tt(ut1)?, frame)
    }

    /// Independent finite-difference reference for the native geocentric
    /// apparent longitude rate, in radians per TT day.
    ///
    /// Uses a fixed fourth-order centered difference of the complete apparent
    /// positions at TT ±30 s and ±60 s. An undefined longitude or a failed
    /// position evaluation at the center or any sample is returned as an
    /// error; there is no one-sided or geometric fallback.
    pub fn apparent_longitude_rate_differential_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
    ) -> Result<f64, Error> {
        self.sample_longitude_rate(tt, |eph, epoch| {
            let pos = eph.apparent_tt_in_frame(target, epoch, ApparentFrame::TrueEclipticOfDate)?;
            longitude_direction(pos.position_km)
        })
    }

    fn sample_longitude_rate(
        &mut self,
        tt: JulianDate,
        mut direction_at: impl FnMut(&mut Self, JulianDate) -> Result<[f64; 2], Error>,
    ) -> Result<f64, Error> {
        self.sample_position_and_longitude_rate(tt, |eph, epoch| {
            direction_at(eph, epoch).map(|direction| (direction, ()))
        })
        .map(|(_, rate)| rate)
    }

    pub(crate) fn sample_position_and_longitude_rate<T>(
        &mut self,
        tt: JulianDate,
        mut position_at: impl FnMut(&mut Self, JulianDate) -> Result<([f64; 2], T), Error>,
    ) -> Result<(T, f64), Error> {
        let (_, center) = position_at(self, tt)?;
        // Preserve the reception-epoch frame cache for the next body or
        // position query, even if one of the off-epoch samples fails.
        let center_cache = self.of_date_cache.take();
        let result = (|| {
            let mut points = [[0.0; 2]; 4];
            for (point, offset) in points.iter_mut().zip([-2.0, -1.0, 1.0, 2.0]) {
                let sample = tt.add_seconds(offset * LONGITUDE_RATE_STEP_SECONDS)?;
                *point = position_at(self, sample)?.0;
            }
            // The arcs between the samples are small, regardless of which
            // side of 0/2π each individually wrapped longitude lies on.
            let [far_before, before, after, far_after] = points;
            Ok((
                center,
                (8.0 * short_arc(before, after) - short_arc(far_before, far_after))
                    * (86_400.0 / (12.0 * LONGITUDE_RATE_STEP_SECONDS)),
            ))
        })();
        self.of_date_cache = center_cache;
        result
    }

    /// Same rate as `apparent_longitude_rate_tt`, at the instant specified
    /// in UT1. The result is still in radians per TT day.
    pub fn apparent_longitude_rate_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
    ) -> Result<f64, Error> {
        self.apparent_longitude_rate_tt(target, self.ut1_to_tt(ut1)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_longitude_arcs_cross_zero_in_both_directions() {
        let a = 359.999_f64.to_radians();
        let b = 0.001_f64.to_radians();
        let (sa, ca) = a.sin_cos();
        let (sb, cb) = b.sin_cos();
        let angle = short_arc([ca, sa], [cb, sb]);
        assert!((angle.to_degrees() - 0.002).abs() < 1e-12);
        assert_eq!(short_arc([cb, sb], [ca, sa]), -angle);
        assert!(matches!(
            longitude_direction([0.0, 0.0, 1.0]),
            Err(Error::UndefinedDirection)
        ));
    }
}
