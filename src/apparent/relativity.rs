//! Explicit deflection and Shapiro options. The default event and motion
//! paths keep their original solar-only model.

use super::eclipse_state::{deflect_from_body, unit_rate};
use super::kinematics::{aberrated_velocity, correction_acceleration, velocity_at_range};
use super::longitude_rate::{aberrate_state, rotate_longitude};
use super::*;
use crate::{observer::ObserverAtEpoch, GeodeticObserver};

mod acceleration;
pub use acceleration::ApparentKinematics;

#[cfg(test)]
mod tests;

/// Physical radius for relativistic terms, not the body's disc radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Deflector {
    pub body_id: i32,
    pub schwarzschild_radius_km: f64,
    /// The floor for the ERFA angular denominator (dimensionless).
    pub deflection_limit: f64,
}

impl Deflector {
    pub const SUN: Self = Self {
        body_id: SUN,
        schwarzschild_radius_km: SOLAR_SCHWARZSCHILD_KM,
        deflection_limit: SOLAR_DEFLECTION_LIMIT,
    };
}

/// Deflection law used by explicitly configured apparent-place calls.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum DeflectionModel {
    /// ERFA point-mass deflection, with the deflector's denominator floor.
    #[default]
    Erfa,
    /// Taiyin's finite solar disc: a physical limb floor and enclosed-mass
    /// correction, applied to a deflector with the solar Schwarzschild radius.
    /// Other deflectors retain the ERFA point-mass law.
    SolarDisk,
}

/// Caller-selected deflectors in application order. Missing states and
/// singularities are errors. No terms are substituted by another model.
/// This list does not change the Sun term in annual aberration.
#[derive(Clone, Copy, Debug)]
pub struct ApparentCorrections<'a> {
    pub deflectors: &'a [Deflector],
    pub shapiro_delay: bool,
    pub deflection_model: DeflectionModel,
}

impl Default for ApparentCorrections<'_> {
    fn default() -> Self {
        Self {
            deflectors: &[Deflector::SUN],
            shapiro_delay: false,
            deflection_model: DeflectionModel::Erfa,
        }
    }
}

impl ApparentCorrections<'_> {
    pub const fn with_deflection_model(mut self, model: DeflectionModel) -> Self {
        self.deflection_model = model;
        self
    }

    pub(crate) fn validate(self) -> Result<(), Error> {
        if (self.shapiro_delay && self.deflectors.is_empty())
            || self.deflectors.iter().enumerate().any(|(i, d)| {
                !d.schwarzschild_radius_km.is_finite()
                    || d.schwarzschild_radius_km < 0.0
                    || !d.deflection_limit.is_finite()
                    || d.deflection_limit < 0.0
                    || self.deflectors[..i]
                        .iter()
                        .any(|other| other.body_id == d.body_id)
            })
        {
            return Err(Error::InvalidApparentCorrections);
        }
        Ok(())
    }
}

/// Reception geometry and optical terms, independent of the output frame.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PositionMode {
    /// Retarded position, with independent annual aberration and deflection.
    /// The supplied correction settings still control Shapiro delay.
    Apparent { aberration: bool, deflection: bool },
    /// Light time only, without Shapiro delay, aberration or deflection.
    Astrometric,
    /// Simultaneous geometric state, without any optical terms.
    Geometric,
}

impl Default for PositionMode {
    fn default() -> Self {
        Self::Apparent {
            aberration: true,
            deflection: true,
        }
    }
}

impl PositionMode {
    pub(crate) fn aberration(self) -> bool {
        matches!(
            self,
            Self::Apparent {
                aberration: true,
                ..
            }
        )
    }

    pub(crate) fn deflection(self) -> bool {
        matches!(
            self,
            Self::Apparent {
                deflection: true,
                ..
            }
        )
    }

    pub(super) fn shapiro(self, options: ApparentCorrections<'_>) -> bool {
        matches!(self, Self::Apparent { .. }) && options.shapiro_delay
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct PositionOptions<'a> {
    pub mode: PositionMode,
    pub corrections: ApparentCorrections<'a>,
}

pub(super) struct ShapiroLightTime {
    pub(super) source: Vector,
    pub(super) unit: Vector,
    pub(super) distance: f64,
    pub(super) seconds: f64,
    retarded_target: Vector,
}

// AU-scaled radii as in Taiyin's solar_shapiro_delay_terms. Rates are
// evaluated in km/s, so the derivative terms below are converted to s/km.
fn shapiro_geometry(
    observer_from_deflector: Vector,
    target_from_deflector: Vector,
    distance: f64,
) -> Result<(Vector, Vector, f64, f64), Error> {
    let (uo, ro) = direction(scale(observer_from_deflector, 1.0 / AU_KM))?;
    let (ut, rt) = direction(scale(target_from_deflector, 1.0 / AU_KM))?;
    let range = distance / AU_KM;
    let sum = ro + rt;
    if sum - range <= 0.0 || sum * sum - range * range == 0.0 {
        return Err(Error::UndefinedDirection);
    }
    Ok((uo, ut, sum, range))
}

impl Ephemeris {
    /// Geocentric position with explicitly selected optical terms, at reception TT.
    pub fn position_tt_with_options(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.position_from_body_tt_with_options(target, EARTH, tt, frame, options)
    }

    pub fn position_ut1_with_options(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.position_tt_with_options(target, self.ut1_to_tt(ut1)?, frame, options)
    }

    pub fn position_from_body_tt_with_options(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .body_position_cartesian(target, observer, tt, frame, None, options)?
            .framed(frame))
    }

    /// Taiyin's simple WGS84 site for non-geometric modes, without observed
    /// polar motion or LOD corrections. As with the native planetary `TRUEPOS`
    /// flag, geometric mode uses the geocenter without a station offset.
    pub fn topocentric_position_at_with_options(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        let offset = if options.mode == PositionMode::Geometric {
            None
        } else {
            Some(self.simple_observer_station(ut1, tt, site)?.icrf)
        };
        Ok(self
            .body_position_cartesian(target, EARTH, tt, frame, offset, options)?
            .framed(frame))
    }

    /// Same station and optical choices as `topocentric_position_at_with_options`,
    /// with native velocity and the derivative of the output frame included.
    pub fn topocentric_state_at_with_position_options(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<State, Error> {
        let offset = if options.mode == PositionMode::Geometric {
            None
        } else {
            let station = self.simple_observer_station(ut1, tt, site)?;
            Some((station.icrf, station.acceleration_km_s2))
        };
        let (motion, _) = self.motion_with_options::<false>(target, EARTH, tt, offset, options)?;
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(rotate_state(motion.as_state(), matrix, rate))
    }

    /// Geocentric native position and velocity in the requested axes, in km and km/s.
    pub fn state_tt_with_position_options(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<State, Error> {
        let (state, _) = self.body_motion_with_options(target, EARTH, tt, options)?;
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(rotate_state(state, matrix, rate))
    }

    pub fn state_ut1_with_position_options(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<State, Error> {
        self.state_tt_with_position_options(target, self.ut1_to_tt(ut1)?, frame, options)
    }

    pub(crate) fn body_motion_with_options(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        options: PositionOptions<'_>,
    ) -> Result<(State, f64), Error> {
        self.motion_with_options::<false>(target, observer, tt, None, options)
            .map(|(motion, delay)| (motion.as_state(), delay))
    }

    /// Geocentric apparent position with explicitly selected deflection
    /// and optional Shapiro delay. Light time and annual aberration remain on.
    pub fn apparent_tt_with_corrections(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_from_body_tt_with_corrections(target, EARTH, tt, frame, corrections)
    }

    /// As above, using this instance's ΔT to convert UT1 to TT.
    pub fn apparent_ut1_with_corrections(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_tt_with_corrections(target, self.ut1_to_tt(ut1)?, frame, corrections)
    }

    /// Apparent position for a specified body observer, using the same
    /// inertial geometry and frame conventions as the default API.
    pub fn apparent_from_body_tt_with_corrections(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .apparent_cartesian_for_body_configured(
                target,
                observer,
                tt,
                frame,
                None,
                Some(corrections),
            )?
            .framed(frame))
    }

    /// Topocentric apparent position from a site, without atmospheric refraction.
    pub fn topocentric_at_with_corrections(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        Ok(self
            .apparent_cartesian_for_body_configured(
                target,
                EARTH,
                tt,
                frame,
                Some(site.icrf),
                Some(corrections),
            )?
            .framed(frame))
    }

    /// Apparent ICRF position and analytic velocity in km and km/s,
    /// relative to the geocenter at reception TT.
    pub fn apparent_state_tt_with_corrections(
        &mut self,
        target: i32,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<State, Error> {
        self.apparent_state_from_body_tt_with_corrections(target, EARTH, tt, corrections)
    }

    /// As above, relative to the specified NAIF body. The observer ephemeris
    /// must supply acceleration for the aberration derivative.
    pub fn apparent_state_from_body_tt_with_corrections(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<State, Error> {
        self.corrected_first_derivative(target, observer, tt, corrections)
            .map(|(state, _)| state)
    }

    /// Apparent position and analytic velocity relative to Earth's center
    /// in the selected axes, at reception TT. Units are km and km/s.
    pub fn apparent_state_in_frame_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<State, Error> {
        self.apparent_state_from_body_tt_in_frame_with_corrections(
            target,
            EARTH,
            tt,
            frame,
            ApparentCorrections::default(),
        )
    }

    /// Apparent state in the selected axes with an explicit body observer
    /// and corrections. In moving frames the velocity includes the frame's
    /// rotation rate; the ephemeris itself is not finite-differenced.
    pub fn apparent_state_from_body_tt_in_frame_with_corrections(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<State, Error> {
        let icrf =
            self.apparent_state_from_body_tt_with_corrections(target, observer, tt, corrections)?;
        if frame == ApparentFrame::Icrf {
            return Ok(icrf);
        }
        let (m, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(State {
            position_km: m.map(|row| dot(row, icrf.position_km)),
            velocity_km_s: add(
                m.map(|row| dot(row, icrf.velocity_km_s)),
                scale(rate.map(|row| dot(row, icrf.position_km)), 1.0 / 86_400.0),
            ),
        })
    }

    /// Geocentric apparent place in the true ecliptic of date and its
    /// analytic longitude rate (radians per day), using the selected corrections.
    pub fn apparent_ecliptic_tt_with_longitude_rate_and_corrections(
        &mut self,
        target: i32,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<(FramedApparentPosition, f64), Error> {
        self.apparent_ecliptic_from_body_tt_with_longitude_rate_and_corrections(
            target,
            EARTH,
            tt,
            corrections,
        )
    }

    /// As above, relative to the specified NAIF body. As in the unchanged
    /// default API, only the moving frame matrix uses a numerical derivative.
    pub fn apparent_ecliptic_from_body_tt_with_longitude_rate_and_corrections(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<(FramedApparentPosition, f64), Error> {
        let (state, delay) = self.corrected_first_derivative(target, observer, tt, corrections)?;
        let (u, du, distance, _) = unit_rate(state.position_km, state.velocity_km_s)?;
        let (rotation, rotation_rate, _) = self.true_ecliptic_rotation_with_derivatives(tt)?;
        let (direction, rate) = rotate_longitude(u, du, rotation, rotation_rate)?;
        let position = ApparentCartesian {
            direction,
            distance_km: distance,
            light_time_seconds: delay,
        };
        Ok((position.framed(ApparentFrame::TrueEclipticOfDate), rate))
    }

    fn corrected_first_derivative(
        &mut self,
        target: i32,
        observer_id: i32,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<(State, f64), Error> {
        self.corrected_observer_motion(target, observer_id, tt, None, corrections)
    }

    pub(crate) fn corrected_observer_motion(
        &mut self,
        target: i32,
        observer_id: i32,
        tt: JulianDate,
        offset: Option<(State, Vector)>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<(State, f64), Error> {
        self.corrected_motion::<false>(target, observer_id, tt, offset, corrections)
            .map(|(motion, delay)| (motion.as_state(), delay))
    }

    fn corrected_motion<const ACCEL: bool>(
        &mut self,
        target: i32,
        observer_id: i32,
        tt: JulianDate,
        offset: Option<(State, Vector)>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<(Motion, f64), Error> {
        self.motion_with_options::<ACCEL>(
            target,
            observer_id,
            tt,
            offset,
            PositionOptions {
                corrections,
                ..PositionOptions::default()
            },
        )
    }

    fn motion_with_options<const ACCEL: bool>(
        &mut self,
        target: i32,
        observer_id: i32,
        tt: JulianDate,
        offset: Option<(State, Vector)>,
        options: PositionOptions<'_>,
    ) -> Result<(Motion, f64), Error> {
        self.motion_with_position_options_at::<ACCEL>(
            target,
            observer_id,
            tdb_from_tt(tt, self.tdb_model),
            offset,
            options,
            None,
        )
    }

    pub(super) fn motion_with_position_options_at<const ACCEL: bool>(
        &mut self,
        target: i32,
        observer_id: i32,
        reception: Epoch,
        offset: Option<(State, Vector)>,
        options: PositionOptions<'_>,
        mut shared: Option<&mut super::batch::BatchReception>,
    ) -> Result<(Motion, f64), Error> {
        let PositionOptions { mode, corrections } = options;
        validate_body_position_observer(target, observer_id, mode, corrections)?;
        let (mut observer, mut observer_acceleration) = if ACCEL || mode.aberration() {
            self.reception_state::<true>(observer_id, reception, &mut shared)?
        } else {
            self.reception_state::<false>(observer_id, reception, &mut shared)?
        };
        if let Some((offset, acceleration)) = offset {
            observer.accumulate(offset, 1.0);
            observer_acceleration = add(observer_acceleration, acceleration);
        }
        let observer = Motion::from_state(observer, observer_acceleration);
        if mode == PositionMode::Geometric {
            let (body, a) =
                self.state_at_epoch_with_derivatives::<ACCEL>(target, SSB, reception)?;
            return Ok((Motion::from_state(body, a).difference(observer), 0.0));
        }
        let sun = if mode.aberration()
            || (mode.deflection()
                && corrections
                    .deflectors
                    .iter()
                    .any(|d| d.body_id == SUN && d.schwarzschild_radius_km > 0.0))
        {
            let (sun, a) = self.reception_state::<ACCEL>(SUN, reception, &mut shared)?;
            Some(Motion::from_state(sun, a))
        } else {
            None
        };
        let target_now = match sun.filter(|_| target == SUN) {
            Some(sun) => sun.position,
            None => self.position_at_epoch(target, SSB, reception)?,
        };
        let (source, delay) = if mode.shapiro(corrections) {
            let light = self.solve_multi_shapiro(
                target,
                corrections.deflectors,
                reception,
                observer.position,
                target_now,
                |eph, epoch| eph.position_at_epoch(target, SSB, epoch),
            )?;
            (
                self.multi_shapiro_source_motion::<ACCEL>(
                    target,
                    corrections.deflectors,
                    reception,
                    observer,
                    &light,
                )?,
                light.seconds,
            )
        } else {
            let (position, p, distance, delay) = self.astrometric_direction(
                target,
                reception,
                observer.position,
                sub(target_now, observer.position),
            )?;
            let (emitted, a) = self.state_at_epoch_with_derivatives::<ACCEL>(
                target,
                SSB,
                reception.shifted(-delay),
            )?;
            let (velocity, alpha) =
                retarded_velocity(p, emitted.velocity_km_s, observer.velocity, 0.0, 0.0, 0.0)?;
            let acceleration = if ACCEL {
                acceleration::retarded_acceleration(
                    p,
                    distance,
                    velocity,
                    Motion::from_state(emitted, a),
                    observer,
                    alpha,
                    Default::default(),
                )?
            } else {
                [0.0; 3]
            };
            (
                Motion {
                    position,
                    velocity,
                    acceleration,
                },
                delay,
            )
        };

        let mut deflected = source;
        for &deflector in corrections.deflectors.iter().filter(|_| mode.deflection()) {
            if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                continue;
            }
            let center = if let Some(sun) = sun.filter(|_| deflector.body_id == SUN) {
                sun
            } else {
                let (state, acceleration) =
                    self.reception_state::<ACCEL>(deflector.body_id, reception, &mut shared)?;
                Motion::from_state(state, acceleration)
            };
            let relative = observer.difference(center);
            let apply = |incoming: Motion, source: Motion, relative: Motion| {
                let (p, dp, distance, radial) = unit_rate(incoming.position, incoming.velocity)?;
                let (p, dp) = deflect_from_body(
                    p,
                    dp,
                    source.as_state(),
                    relative.as_state(),
                    deflector,
                    corrections.deflection_model,
                )?;
                Ok::<_, Error>((
                    scale(p, distance),
                    velocity_at_range(p, dp, distance, radial),
                ))
            };
            let (position, velocity) = apply(deflected, source, relative)?;
            let acceleration = if ACCEL {
                correction_acceleration(|h| {
                    Ok(apply(deflected.shifted(h), source.shifted(h), relative.shifted(h))?.1)
                })?
            } else {
                [0.0; 3]
            };
            deflected = Motion {
                position,
                velocity,
                acceleration,
            };
        }
        let Some(sun) = sun.filter(|_| mode.aberration()) else {
            return Ok((deflected, delay));
        };
        let from_sun = observer.difference(sun);
        let (p, dp, distance, radial) = unit_rate(deflected.position, deflected.velocity)?;
        let (_, _, sun_distance, sun_rate) = unit_rate(from_sun.position, from_sun.velocity)?;
        let (u, du) = aberrate_state(
            p,
            dp,
            observer.velocity,
            observer.acceleration,
            sun_distance,
            sun_rate,
        )?;
        let acceleration = if ACCEL {
            correction_acceleration(|h| {
                aberrated_velocity(
                    deflected.shifted(h),
                    observer.shifted(h),
                    from_sun.shifted(h),
                )
            })?
        } else {
            [0.0; 3]
        };
        Ok((
            Motion {
                position: scale(u, distance),
                velocity: velocity_at_range(u, du, distance, radial),
                acceleration,
            },
            delay,
        ))
    }

    pub(super) fn multi_shapiro_source_motion<const ACCEL: bool>(
        &mut self,
        target: i32,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Motion,
        light: &ShapiroLightTime,
    ) -> Result<Motion, Error> {
        // As in C++, the converged position comes from the final iteration;
        // target velocity and the deflector states use the returned delay.
        let emission = reception.shifted(-light.seconds);
        let (target_state, target_acceleration) =
            self.state_at_epoch_with_derivatives::<ACCEL>(target, SSB, emission)?;
        let emitted = Motion {
            position: light.retarded_target,
            velocity: target_state.velocity_km_s,
            acceleration: target_acceleration,
        };
        let mut radius_rate = 0.0;
        let mut emission_rate = 0.0;
        let mut distance_derivative = 0.0;
        for deflector in deflectors {
            if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                continue;
            }
            let center = self.state_at_epoch(deflector.body_id, SSB, emission)?;
            let (uo, ut, sum, range) = shapiro_geometry(
                sub(observer.position, center.position_km),
                sub(light.retarded_target, center.position_km),
                light.distance,
            )?;
            let radius_difference = sum * sum - range * range;
            let coefficient = deflector.schwarzschild_radius_km * LIGHT_SECONDS_PER_KM / AU_KM;
            let by_radius = -2.0 * coefficient * range / radius_difference;
            let by_distance = 2.0 * coefficient * sum / radius_difference;
            let observer_radius_speed = dot(uo, sub(observer.velocity, center.velocity_km_s));
            let target_radius_speed = dot(ut, sub(emitted.velocity, center.velocity_km_s));
            radius_rate += by_radius * (observer_radius_speed + target_radius_speed);
            // The deflector is evaluated at emission for BOTH endpoint radii.
            emission_rate += by_radius * (target_radius_speed - dot(uo, center.velocity_km_s));
            distance_derivative += by_distance;
        }
        let (velocity, alpha) = retarded_velocity(
            light.unit,
            emitted.velocity,
            observer.velocity,
            radius_rate,
            emission_rate,
            distance_derivative,
        )?;
        let acceleration = if ACCEL {
            let terms = self.multi_shapiro_acceleration_terms(
                target,
                deflectors,
                emission,
                observer,
                emitted,
                light,
                dot(light.unit, velocity),
                alpha,
            )?;
            acceleration::retarded_acceleration(
                light.unit,
                light.distance,
                velocity,
                emitted,
                observer,
                alpha,
                terms,
            )?
        } else {
            [0.0; 3]
        };
        Ok(Motion {
            position: light.source,
            velocity,
            acceleration,
        })
    }

    pub(super) fn solve_multi_shapiro(
        &mut self,
        target: i32,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Vector,
        target_at_reception: Vector,
        mut position_ssb: impl FnMut(&mut Self, Epoch) -> Result<Vector, Error>,
    ) -> Result<ShapiroLightTime, Error> {
        let evaluate = |eph: &mut Self, epoch, emitted| {
            let source = sub(emitted, observer);
            let (p, distance) = direction(source)?;
            let mut correction = 0.0;
            for deflector in deflectors {
                if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                    continue;
                }
                let center = eph.position_at_epoch(deflector.body_id, SSB, epoch)?;
                let (_, _, sum, range) =
                    shapiro_geometry(sub(observer, center), sub(emitted, center), distance)?;
                correction += deflector.schwarzschild_radius_km
                    * LIGHT_SECONDS_PER_KM
                    * ((sum + range) / (sum - range)).ln();
            }
            let delay = distance * LIGHT_SECONDS_PER_KM + correction;
            if !delay.is_finite() {
                return Err(Error::UndefinedDirection);
            }
            Ok(ShapiroLightTime {
                source,
                unit: p,
                distance,
                seconds: delay,
                retarded_target: emitted,
            })
        };
        let mut delay = evaluate(self, reception, target_at_reception)?.seconds;
        for _ in 0..8 {
            let epoch = reception.shifted(-delay);
            let target = position_ssb(self, epoch)?;
            let next = evaluate(self, epoch, target)?;
            if (next.seconds - delay).abs() <= LIGHT_TIME_TOLERANCE {
                return Ok(next);
            }
            delay = next.seconds;
        }
        Err(Error::LightTimeDidNotConverge)
    }

    pub(crate) fn deflect_by_bodies(
        &mut self,
        target: Option<i32>,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Vector,
        source: Vector,
        p: Vector,
        model: DeflectionModel,
    ) -> Result<Vector, Error> {
        self.deflect_by_bodies_with_reception(
            target, deflectors, reception, observer, source, p, model, None,
        )
    }

    pub(super) fn deflect_by_bodies_with_reception(
        &mut self,
        target: Option<i32>,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Vector,
        source: Vector,
        mut p: Vector,
        model: DeflectionModel,
        mut shared: Option<&mut super::batch::BatchReception>,
    ) -> Result<Vector, Error> {
        for deflector in deflectors {
            if Some(deflector.body_id) == target || deflector.schwarzschild_radius_km == 0.0 {
                continue;
            }
            let center = self
                .reception_state::<false>(deflector.body_id, reception, &mut shared)?
                .0
                .position_km;
            let from_deflector = sub(observer, center);
            let (e, distance) = direction(from_deflector)?;
            let (q, _) = direction(add(from_deflector, source))?;
            let raw = 1.0 + dot(q, e);
            let (denominator, fraction) = if model == DeflectionModel::SolarDisk {
                let profile = deflection_profile(
                    *deflector,
                    model,
                    (raw, 0.0),
                    (distance, 0.0),
                    (dot(p, e), 0.0),
                );
                (profile.denominator, profile.mass_fraction)
            } else {
                (raw.max(deflector.deflection_limit), 1.0)
            };
            if denominator == 0.0 {
                return Err(Error::UndefinedDirection);
            }
            let factor = (deflector.schwarzschild_radius_km / (distance * denominator)) * fraction;
            let delta = scale(sub(scale(e, dot(p, q)), scale(q, dot(p, e))), factor);
            p = direction(add(p, delta))?.0;
        }
        Ok(p)
    }
}

pub(super) struct DeflectionProfile {
    pub(super) denominator: f64,
    pub(super) denominator_rate: f64,
    pub(super) mass_fraction: f64,
    pub(super) mass_fraction_rate: f64,
}

// Taiyin corrections.cpp uses 696000 km for this optical model, separate
// from the mean solar radius used by disc/visibility geometry.
const DEFLECTION_SOLAR_RADIUS_KM: f64 = 696_000.0;
const SOLAR_RADIUS_MATCH_AU: f64 = 1e-20;

#[inline]
pub(super) fn deflection_profile(
    deflector: Deflector,
    model: DeflectionModel,
    (raw, raw_rate): (f64, f64),
    (distance, distance_rate): (f64, f64),
    (alignment, alignment_rate): (f64, f64),
) -> DeflectionProfile {
    let mut limit = deflector.deflection_limit;
    let mut limit_rate = 0.0;
    let mut mass_fraction = 1.0;
    let mut mass_fraction_rate = 0.0;
    if model == DeflectionModel::SolarDisk
        && (deflector.schwarzschild_radius_km / AU_KM - SOLAR_SCHWARZSCHILD_KM / AU_KM).abs()
            <= SOLAR_RADIUS_MATCH_AU
        && distance > 0.0
    {
        let sin_radius = DEFLECTION_SOLAR_RADIUS_KM / distance;
        let sin_radius_rate = -sin_radius * distance_rate / distance;
        let physical_limit = 0.5 * sin_radius * sin_radius;
        if physical_limit.is_finite() && physical_limit > limit {
            limit = physical_limit;
            limit_rate = sin_radius * sin_radius_rate;
        }
        if sin_radius.is_finite() && sin_radius > 0.0 && raw < 2.0 * physical_limit {
            let impact = (1.0 - alignment * alignment).max(0.0).sqrt();
            let impact_rate = if impact > 0.0 {
                -alignment * alignment_rate / impact
            } else {
                0.0
            };
            if impact < sin_radius {
                let x = impact / sin_radius;
                let x_rate = (impact_rate * sin_radius - impact * sin_radius_rate)
                    / (sin_radius * sin_radius);
                mass_fraction = (1.05 * x) / (x + 0.05);
                mass_fraction_rate = (1.05 * 0.05 * x_rate) / ((x + 0.05) * (x + 0.05));
            }
        }
    }
    let (denominator, denominator_rate) = if raw < limit {
        (limit, limit_rate)
    } else {
        (raw, raw_rate)
    };
    DeflectionProfile {
        denominator,
        denominator_rate,
        mass_fraction,
        mass_fraction_rate,
    }
}

fn retarded_velocity(
    p: Vector,
    target_velocity: Vector,
    observer_velocity: Vector,
    radius_rate: f64,
    emission_rate: f64,
    distance_derivative: f64,
) -> Result<(Vector, f64), Error> {
    let target_along = dot(p, target_velocity);
    let speed = target_along - dot(p, observer_velocity);
    let numerator = LIGHT_SECONDS_PER_KM * speed + distance_derivative * speed + radius_rate;
    let denominator = 1.0
        + LIGHT_SECONDS_PER_KM * target_along
        + distance_derivative * target_along
        + emission_rate;
    if !denominator.is_finite() || denominator.abs() <= 1e-14 {
        return Err(Error::UndefinedDirection);
    }
    let tau_rate = numerator / denominator;
    let alpha = 1.0 - tau_rate;
    let velocity = sub(scale(target_velocity, alpha), observer_velocity);
    if !tau_rate.is_finite() || !velocity.into_iter().all(f64::is_finite) {
        return Err(Error::UndefinedDirection);
    }
    Ok((velocity, alpha))
}
