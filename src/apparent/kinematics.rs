//! Position, velocity and acceleration for the apparent pipeline.
//! Acceleration follows the light-time and local correction derivatives in
//! Taiyin's corrections.cpp. The propagation uses km and seconds.

use super::eclipse_state::{deflect, deflect_from_body, unit_rate};
use super::longitude_rate::aberrate_state;
use super::*;
use crate::frames::Matrix;
use crate::stars::StarMotionOptions;
use crate::StarAstrometry;

const DAY_SECONDS: f64 = 86_400.0;
const CORRECTION_STEP_SECONDS: f64 = 1e-4 * DAY_SECONDS;

#[derive(Clone, Copy, Default)]
pub(crate) struct Motion {
    pub(crate) position: Vector,
    pub(crate) velocity: Vector,
    pub(crate) acceleration: Vector,
}

impl Motion {
    pub(super) fn from_state(s: State, acceleration: Vector) -> Self {
        Self {
            position: s.position_km,
            velocity: s.velocity_km_s,
            acceleration,
        }
    }

    pub(super) fn as_state(self) -> State {
        State {
            position_km: self.position,
            velocity_km_s: self.velocity,
        }
    }

    pub(super) fn difference(self, other: Self) -> Self {
        Self {
            position: sub(self.position, other.position),
            velocity: sub(self.velocity, other.velocity),
            acceleration: sub(self.acceleration, other.acceleration),
        }
    }

    pub(super) fn shifted(self, h: f64) -> Self {
        Self {
            position: add(
                add(self.position, scale(self.velocity, h)),
                scale(self.acceleration, 0.5 * h * h),
            ),
            velocity: add(self.velocity, scale(self.acceleration, h)),
            acceleration: self.acceleration,
        }
    }
}

#[derive(Clone, Copy)]
struct ApparentObserver {
    id: i32,
    reception: Epoch,
    motion: Motion,
    sun: Motion,
}

pub(super) struct ApparentMotion {
    pub(super) unit: Vector,
    pub(super) unit_rate: Vector,
    pub(super) distance: f64,
    pub(super) delay: f64,
    state: Motion,
}

pub(super) fn velocity_at_range(unit: Vector, rate: Vector, distance: f64, radial: f64) -> Vector {
    add(scale(unit, radial), scale(rate, distance))
}

// Centered difference of the local correction's velocity on the quadratic
// input state, as in C++. It never samples an off-epoch ephemeris.
pub(super) fn correction_acceleration(
    mut eval: impl FnMut(f64) -> Result<Vector, Error>,
) -> Result<Vector, Error> {
    let h = CORRECTION_STEP_SECONDS;
    Ok(scale(sub(eval(h)?, eval(-h)?), (2.0 * h).recip()))
}

fn deflected_velocity(source: Motion, from_sun: Motion) -> Result<Vector, Error> {
    let (p, dp, distance, radial) = unit_rate(source.position, source.velocity)?;
    let (u, du) = deflect(p, dp, source.as_state(), from_sun.as_state())?;
    Ok(velocity_at_range(u, du, distance, radial))
}

pub(super) fn aberrated_velocity(
    source: Motion,
    observer: Motion,
    from_sun: Motion,
) -> Result<Vector, Error> {
    let (p, dp, distance, radial) = unit_rate(source.position, source.velocity)?;
    let (_, _, sun_distance, sun_rate) = unit_rate(from_sun.position, from_sun.velocity)?;
    let (u, du) = aberrate_state(
        p,
        dp,
        observer.velocity,
        observer.acceleration,
        sun_distance,
        sun_rate,
    )?;
    Ok(velocity_at_range(u, du, distance, radial))
}

fn rotate_ecliptic_motion<const ACCEL: bool>(
    state: Motion,
    (r, dr, ddr): (Matrix, Matrix, Matrix),
) -> Motion {
    let apply = |m: Matrix, v| m.map(|row| dot(row, v));
    let v = scale(state.velocity, DAY_SECONDS);
    let acceleration = if ACCEL {
        let a = scale(state.acceleration, DAY_SECONDS * DAY_SECONDS);
        add(
            add(apply(r, a), scale(apply(dr, v), 2.0)),
            apply(ddr, state.position),
        )
    } else {
        [0.0; 3]
    };
    Motion {
        position: apply(r, state.position),
        velocity: add(apply(r, v), apply(dr, state.position)),
        acceleration,
    }
}

fn apparent_star_motion(star: StarAstrometry, obs: ApparentObserver) -> Result<Motion, Error> {
    star_motion_with_optics(star, obs, StarMotionOptions::default())
}

fn star_motion_with_optics(
    star: StarAstrometry,
    obs: ApparentObserver,
    options: StarMotionOptions,
) -> Result<Motion, Error> {
    let barycentric = Motion::from_state(star.state_at_epoch(obs.reception)?, [0.0; 3]);
    let mut source = barycentric.difference(obs.motion);
    let from_sun = obs.motion.difference(obs.sun);
    if options.mode.deflection() {
        let (p, dp, distance, radial) = unit_rate(source.position, source.velocity)?;
        let (p, dp) = deflect_from_body(
            p,
            dp,
            source.as_state(),
            from_sun.as_state(),
            Deflector::SUN,
            options.deflection_model,
        )?;
        source.position = scale(p, distance);
        source.velocity = velocity_at_range(p, dp, distance, radial);
    }
    if !options.mode.aberration() {
        return Ok(source);
    }
    let (p, dp, distance, radial) = unit_rate(source.position, source.velocity)?;
    let (_, _, sun_distance, sun_rate) = unit_rate(from_sun.position, from_sun.velocity)?;
    let (u, du) = aberrate_state(
        p,
        dp,
        obs.motion.velocity,
        obs.motion.acceleration,
        sun_distance,
        sun_rate,
    )?;
    Ok(Motion {
        position: scale(u, distance),
        velocity: velocity_at_range(u, du, distance, radial),
        acceleration: [0.0; 3],
    })
}

impl Ephemeris {
    pub(crate) fn star_icrf_motion(
        &mut self,
        star: StarAstrometry,
        tt: JulianDate,
        offset: Option<crate::StationMotion>,
        options: StarMotionOptions,
    ) -> Result<State, Error> {
        self.star_icrf_motion_at(star, tdb_from_tt(tt, self.tdb_model), offset, options)
    }

    pub(crate) fn star_icrf_motion_at(
        &mut self,
        star: StarAstrometry,
        reception: Epoch,
        offset: Option<crate::StationMotion>,
        options: StarMotionOptions,
    ) -> Result<State, Error> {
        let (earth, a) = if options.mode.aberration() {
            self.state_at_epoch_with_derivatives::<true>(EARTH, SSB, reception)?
        } else {
            self.state_at_epoch_with_derivatives::<false>(EARTH, SSB, reception)?
        };
        let mut motion = Motion::from_state(earth, a);
        if let Some(offset) = offset {
            motion.position = add(motion.position, offset.icrf.position_km);
            motion.velocity = add(motion.velocity, offset.icrf.velocity_km_s);
            motion.acceleration = add(motion.acceleration, offset.acceleration_km_s2);
        }
        let sun = if options.mode.aberration() || options.mode.deflection() {
            Motion::from_state(self.state_at_epoch(SUN, SSB, reception)?, [0.0; 3])
        } else {
            Motion::default()
        };
        Ok(star_motion_with_optics(
            star,
            ApparentObserver {
                id: EARTH,
                reception,
                motion,
                sun,
            },
            options,
        )?
        .as_state())
    }

    fn apparent_motion_observer<const ACCEL: bool>(
        &mut self,
        id: i32,
        reception: Epoch,
    ) -> Result<ApparentObserver, Error> {
        // The derivative of aberration needs the observer's acceleration
        // even for a first-derivative request.
        let (state, acceleration) =
            self.state_at_epoch_with_derivatives::<true>(id, SSB, reception)?;
        let (sun, sun_acc) = self.state_at_epoch_with_derivatives::<ACCEL>(SUN, SSB, reception)?;
        Ok(ApparentObserver {
            id,
            reception,
            motion: Motion::from_state(state, acceleration),
            sun: Motion::from_state(sun, sun_acc),
        })
    }

    fn apparent_motion_from_observer<const ACCEL: bool>(
        &mut self,
        target: i32,
        obs: ApparentObserver,
    ) -> Result<ApparentMotion, Error> {
        validate_apparent_body_observer(target, obs.id)?;
        let target_now = if target == SUN {
            obs.sun.position
        } else {
            self.state_at_epoch(target, SSB, obs.reception)?.position_km
        };
        let from_sun = obs.motion.difference(obs.sun);
        let (position, p, distance, delay) = self.astrometric_direction(
            target,
            obs.reception,
            obs.motion.position,
            sub(target_now, obs.motion.position),
        )?;
        let (emitted, emitted_acc) = self.state_at_epoch_with_derivatives::<ACCEL>(
            target,
            SSB,
            obs.reception.shifted(-delay),
        )?;
        let v = emitted.velocity_km_s;
        let target_radial = dot(p, v);
        let observer_radial = dot(p, obs.motion.velocity);
        let denom = 1.0 + LIGHT_SECONDS_PER_KM * target_radial;
        if !denom.is_finite() || denom.abs() <= 1e-15 {
            return Err(Error::UndefinedDirection);
        }
        let delay_rate = LIGHT_SECONDS_PER_KM * (target_radial - observer_radial) / denom;
        let alpha = 1.0 - delay_rate;
        let velocity = sub(scale(v, alpha), obs.motion.velocity);
        let radial = dot(p, velocity);
        let dp = scale(sub(velocity, scale(p, radial)), distance.recip());
        let acceleration = if ACCEL {
            let transverse = (dot(velocity, velocity) - radial * radial) / distance;
            let scaled = scale(emitted_acc, alpha * alpha);
            let delay_acceleration = LIGHT_SECONDS_PER_KM
                * (dot(p, sub(scaled, obs.motion.acceleration)) + transverse)
                / denom;
            sub(
                sub(scaled, scale(v, delay_acceleration)),
                obs.motion.acceleration,
            )
        } else {
            [0.0; 3]
        };
        let (p, dp) = if target == SUN {
            (p, dp)
        } else {
            deflect(
                p,
                dp,
                State {
                    position_km: position,
                    velocity_km_s: velocity,
                },
                from_sun.as_state(),
            )?
        };
        let deflected = if ACCEL && target != SUN {
            let source = Motion {
                position,
                velocity,
                acceleration,
            };
            Motion {
                position: scale(p, distance),
                velocity: velocity_at_range(p, dp, distance, radial),
                acceleration: correction_acceleration(|h| {
                    deflected_velocity(source.shifted(h), from_sun.shifted(h))
                })?,
            }
        } else {
            Motion {
                position,
                velocity,
                acceleration,
            }
        };
        let (_, _, sun_distance, sun_rate) = unit_rate(from_sun.position, from_sun.velocity)?;
        let (u, du) = aberrate_state(
            p,
            dp,
            obs.motion.velocity,
            obs.motion.acceleration,
            sun_distance,
            sun_rate,
        )?;
        let state = if ACCEL {
            Motion {
                position: scale(u, distance),
                velocity: velocity_at_range(u, du, distance, radial),
                acceleration: correction_acceleration(|h| {
                    aberrated_velocity(
                        deflected.shifted(h),
                        obs.motion.shifted(h),
                        from_sun.shifted(h),
                    )
                })?,
            }
        } else {
            Motion::default()
        };
        Ok(ApparentMotion {
            unit: u,
            unit_rate: du,
            distance,
            delay,
            state,
        })
    }

    pub(super) fn apparent_first_derivative(
        &mut self,
        target: i32,
        tt: JulianDate,
    ) -> Result<ApparentMotion, Error> {
        self.apparent_first_derivative_from_body(target, EARTH, tt)
    }

    pub(super) fn apparent_first_derivative_from_body(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
    ) -> Result<ApparentMotion, Error> {
        validate_apparent_body_observer(target, observer)?;
        let observer =
            self.apparent_motion_observer::<false>(observer, tdb_from_tt(tt, self.tdb_model))?;
        self.apparent_motion_from_observer::<false>(target, observer)
    }

    /// True ecliptic of date: km, km/day, km/day².
    pub(crate) fn apparent_ecliptic_pair_with_acceleration(
        &mut self,
        a: i32,
        b: i32,
        tt: JulianDate,
    ) -> Result<[Motion; 2], Error> {
        let observer =
            self.apparent_motion_observer::<true>(EARTH, tdb_from_tt(tt, self.tdb_model))?;
        let a = self
            .apparent_motion_from_observer::<true>(a, observer)?
            .state;
        let b = self
            .apparent_motion_from_observer::<true>(b, observer)?
            .state;
        let rotation = self.true_ecliptic_rotation_with_derivatives(tt)?;
        // The caller and Taiyin's geometry work in per-day derivatives.
        Ok([a, b].map(|s| rotate_ecliptic_motion::<true>(s, rotation)))
    }

    pub(crate) fn apparent_body_star_ecliptic_pair(
        &mut self,
        body: i32,
        star: StarAstrometry,
        tt: JulianDate,
    ) -> Result<[Motion; 2], Error> {
        let observer =
            self.apparent_motion_observer::<true>(EARTH, tdb_from_tt(tt, self.tdb_model))?;
        let body = self
            .apparent_motion_from_observer::<true>(body, observer)?
            .state;
        let star = apparent_star_motion(star, observer)?;
        let rotation = self.true_ecliptic_rotation_with_derivatives(tt)?;
        // C++ uses apparent stellar speed, including the moving axes, and
        // zero Cartesian acceleration for the guarded curvature estimate.
        Ok([
            rotate_ecliptic_motion::<true>(body, rotation),
            rotate_ecliptic_motion::<false>(star, rotation),
        ])
    }
}
