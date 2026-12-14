//! Taiyin's apparent acceleration pipeline: analytic retarded time and
//! Shapiro terms, followed by the original local correction stencils.

use super::*;

const DAY_SECONDS: f64 = 86_400.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ApparentKinematics {
    pub frame: ApparentFrame,
    pub position_km: [f64; 3],
    pub velocity_km_s: [f64; 3],
    pub acceleration_km_s2: [f64; 3],
    pub light_time_seconds: f64,
}

#[derive(Default)]
pub(super) struct DelayCurvature {
    distance_derivative: f64,
    emission_radius_rate: f64,
    radius_acceleration: f64,
    curvature: f64,
}

pub(super) fn retarded_acceleration(
    unit: Vector,
    distance: f64,
    velocity: Vector,
    target: Motion,
    observer: Motion,
    alpha: f64,
    terms: DelayCurvature,
) -> Result<Vector, Error> {
    let scaled_target = scale(target.acceleration, alpha * alpha);
    let radial = dot(unit, velocity);
    let distance_acceleration = (dot(velocity, velocity) - radial * radial) / distance
        + dot(unit, sub(scaled_target, observer.acceleration));
    let c = LIGHT_SECONDS_PER_KM + terms.distance_derivative;
    let denominator = 1.0 + c * dot(unit, target.velocity) + terms.emission_radius_rate;
    if !denominator.is_finite() || denominator.abs() <= 1e-14 {
        return Err(Error::UndefinedDirection);
    }
    let tau_acceleration =
        (c * distance_acceleration + terms.radius_acceleration + terms.curvature) / denominator;
    let result = sub(
        sub(scaled_target, scale(target.velocity, tau_acceleration)),
        observer.acceleration,
    );
    if !tau_acceleration.is_finite() || !result.into_iter().all(f64::is_finite) {
        return Err(Error::UndefinedDirection);
    }
    Ok(result)
}

impl Ephemeris {
    /// Geocentric apparent position, velocity, and acceleration in the
    /// selected axes at reception TT, in km, km/s, and km/s².
    pub fn apparent_kinematics_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<ApparentKinematics, Error> {
        self.apparent_kinematics_from_body_tt(target, EARTH, tt, frame, corrections)
    }

    /// Apparent kinematics relative to a specified body. Required states
    /// must supply acceleration; it is not recovered via ephemeris sampling.
    pub fn apparent_kinematics_from_body_tt(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<ApparentKinematics, Error> {
        self.apparent_kinematics_at_offset(target, observer, tt, frame, None, corrections)
    }

    /// Station-relative apparent kinematics from explicit UT1/TT, before
    /// atmospheric refraction. The station contributes velocity and acceleration.
    pub fn topocentric_kinematics_at(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<ApparentKinematics, Error> {
        let station = self.station_motion_at(ut1, tt, site)?;
        self.apparent_kinematics_at_offset(
            target,
            EARTH,
            tt,
            frame,
            Some((station.icrf, station.acceleration_km_s2)),
            corrections,
        )
    }

    fn apparent_kinematics_at_offset(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<(State, Vector)>,
        corrections: ApparentCorrections<'_>,
    ) -> Result<ApparentKinematics, Error> {
        let (mut motion, delay) =
            self.corrected_motion::<true>(target, observer, tt, offset, corrections)?;
        if frame != ApparentFrame::Icrf {
            let (m, dm, ddm) = self.apparent_frame_rotation_with_derivatives::<true>(tt, frame)?;
            let apply = |m: crate::frames::Matrix, v| m.map(|row| dot(row, v));
            motion = Motion {
                position: apply(m, motion.position),
                velocity: add(
                    apply(m, motion.velocity),
                    scale(apply(dm, motion.position), DAY_SECONDS.recip()),
                ),
                acceleration: add(
                    apply(m, motion.acceleration),
                    add(
                        scale(apply(dm, motion.velocity), 2.0 / DAY_SECONDS),
                        scale(
                            apply(ddm, motion.position),
                            1.0 / (DAY_SECONDS * DAY_SECONDS),
                        ),
                    ),
                ),
            };
        }
        if !motion.acceleration.into_iter().all(f64::is_finite) {
            return Err(Error::UndefinedDirection);
        }
        Ok(ApparentKinematics {
            frame,
            position_km: motion.position,
            velocity_km_s: motion.velocity,
            acceleration_km_s2: motion.acceleration,
            light_time_seconds: delay,
        })
    }

    pub(super) fn multi_shapiro_acceleration_terms(
        &mut self,
        target: i32,
        deflectors: &[Deflector],
        emission: Epoch,
        observer: Motion,
        emitted: Motion,
        light: &ShapiroLightTime,
        distance_rate: f64,
        alpha: f64,
    ) -> Result<DelayCurvature, Error> {
        let mut terms = DelayCurvature::default();
        let alpha2 = alpha * alpha;
        let range = light.distance / AU_KM;
        for deflector in deflectors {
            if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                continue;
            }
            let (center, a) =
                self.state_at_epoch_with_derivatives::<true>(deflector.body_id, SSB, emission)?;
            let op = sub(observer.position, center.position_km);
            let ov = sub(observer.velocity, scale(center.velocity_km_s, alpha));
            let oa = sub(observer.acceleration, scale(a, alpha2));
            let tp = sub(emitted.position, center.position_km);
            let tv = sub(emitted.velocity, center.velocity_km_s);
            let ta = sub(emitted.acceleration, a);
            let (uo, ro) = direction(scale(op, AU_KM.recip()))?;
            let (ut, rt) = direction(scale(tp, AU_KM.recip()))?;
            let sum = ro + rt;
            let difference = sum * sum - range * range;
            if sum - range <= 0.0 || difference == 0.0 {
                return Err(Error::UndefinedDirection);
            }
            // Reproduce the C++ scaled-AU geometry; first and second
            // partials are expressed in seconds/km and seconds/km².
            let s = deflector.schwarzschild_radius_km * LIGHT_SECONDS_PER_KM;
            let first = s / AU_KM;
            let second = first / AU_KM;
            let by_radius = -2.0 * first * range / difference;
            let by_distance = 2.0 * first * sum / difference;
            let difference2 = difference * difference;
            let diagonal = 4.0 * second * sum * range / difference2;
            let mixed = -2.0 * second * (sum * sum + range * range) / difference2;

            let ro_rate = dot(uo, ov);
            let rt_rate = dot(ut, tv);
            let ro_acc = (dot(ov, ov) - ro_rate * ro_rate) / (ro * AU_KM) + dot(uo, oa);
            let rt_acc = (dot(tv, tv) - rt_rate * rt_rate) / (rt * AU_KM) + dot(ut, ta);
            let sum_rate = ro_rate + rt_rate * alpha;
            let sum_acc = ro_acc + rt_acc * alpha2;
            terms.distance_derivative += by_distance;
            terms.emission_radius_rate += by_radius * (rt_rate - dot(uo, center.velocity_km_s));
            terms.radius_acceleration += by_radius * sum_acc;
            terms.curvature += diagonal * sum_rate * sum_rate
                + 2.0 * mixed * sum_rate * distance_rate
                + diagonal * distance_rate * distance_rate;
        }
        if ![
            terms.distance_derivative,
            terms.emission_radius_rate,
            terms.radius_acceleration,
            terms.curvature,
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err(Error::UndefinedDirection);
        }
        Ok(terms)
    }
}
