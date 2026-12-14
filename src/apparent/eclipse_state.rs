//! Position and analytic velocity in the frozen true equator of date.
//! Port of the fast C++ eclipse snapshot in runtime/apparent/fast_apparent.cpp.

use super::relativity::deflection_profile;
use super::*;

pub(super) fn unit_rate(
    position: Vector,
    velocity: Vector,
) -> Result<(Vector, Vector, f64, f64), Error> {
    let (unit, distance) = direction(position)?;
    let radial = dot(unit, velocity);
    let rate = scale(sub(velocity, scale(unit, radial)), distance.recip());
    Ok((unit, rate, distance, radial))
}

pub(super) fn deflect(
    p: Vector,
    dp: Vector,
    source: State,
    from_sun: State,
) -> Result<(Vector, Vector), Error> {
    deflect_from_body(
        p,
        dp,
        source,
        from_sun,
        Deflector::SUN,
        DeflectionModel::Erfa,
    )
}

#[inline]
pub(super) fn deflect_from_body(
    p: Vector,
    dp: Vector,
    source: State,
    from_deflector: State,
    deflector: Deflector,
    model: DeflectionModel,
) -> Result<(Vector, Vector), Error> {
    let (e, de, em, dem) = unit_rate(from_deflector.position_km, from_deflector.velocity_km_s)?;
    let (q, dq, _, _) = unit_rate(
        add(from_deflector.position_km, source.position_km),
        add(from_deflector.velocity_km_s, source.velocity_km_s),
    )?;
    let pe = dot(p, e);
    let dpe = dot(dp, e) + dot(p, de);
    let pq = dot(p, q);
    let dpq = dot(dp, q) + dot(p, dq);
    let raw_den = 1.0 + dot(q, e);
    let profile = deflection_profile(
        deflector,
        model,
        (raw_den, dot(dq, e) + dot(q, de)),
        (em, dem),
        (pe, dpe),
    );
    let den = profile.denominator;
    let numerator = sub(scale(e, pq), scale(q, pe));
    let dnumerator = sub(
        add(scale(de, pq), scale(e, dpq)),
        add(scale(dq, pe), scale(q, dpe)),
    );
    if den == 0.0 {
        return Err(Error::UndefinedDirection);
    }
    let base_factor = deflector.schwarzschild_radius_km / (em * den);
    let base_rate = -base_factor * (dem / em + profile.denominator_rate / den);
    let factor = base_factor * profile.mass_fraction;
    let dfactor = base_rate * profile.mass_fraction + base_factor * profile.mass_fraction_rate;
    let (unit, rate, _, _) = unit_rate(
        add(p, scale(numerator, factor)),
        add(
            dp,
            add(scale(dnumerator, factor), scale(numerator, dfactor)),
        ),
    )?;
    Ok((unit, rate))
}

fn aberrate(
    u: Vector,
    du: Vector,
    earth_velocity: Vector,
    earth_acceleration: Vector,
    sun_distance: f64,
    sun_distance_rate: f64,
) -> Result<(Vector, Vector), Error> {
    let beta = scale(earth_velocity, LIGHT_SECONDS_PER_KM);
    let dbeta = scale(earth_acceleration, LIGHT_SECONDS_PER_KM);
    let inv_gamma = (1.0 - dot(beta, beta)).sqrt();
    let dinv_gamma = -dot(beta, dbeta) / inv_gamma;
    let ub = dot(u, beta);
    let dub = dot(du, beta) + dot(u, dbeta);
    let g = 1.0 + inv_gamma;
    let boost = scale(beta, 1.0 + ub / g);
    let dboost = add(
        scale(dbeta, 1.0 + ub / g),
        scale(beta, dub / g - ub * dinv_gamma / (g * g)),
    );
    let potential = sub(beta, scale(u, ub));
    let dpotential = sub(dbeta, add(scale(du, ub), scale(u, dub)));
    let factor = SOLAR_SCHWARZSCHILD_KM / sun_distance;
    let dfactor = -factor * sun_distance_rate / sun_distance;
    let (unit, rate, _, _) = unit_rate(
        add(add(scale(u, inv_gamma), boost), scale(potential, factor)),
        add(
            add(add(scale(du, inv_gamma), scale(u, dinv_gamma)), dboost),
            add(scale(dpotential, factor), scale(potential, dfactor)),
        ),
    )?;
    Ok((unit, rate))
}

impl Ephemeris {
    pub(crate) fn solar_eclipse_station_pair(
        &mut self,
        tt: JulianDate,
        offset: State,
    ) -> Result<[Vector; 2], Error> {
        let reception = tdb_from_tt(tt, self.tdb_model);
        let mut observer = self.state_at_epoch(EARTH, SSB, reception)?;
        observer.accumulate(offset, 1.0);
        let sun = self.state_at_epoch(SUN, SSB, reception)?.position_km;
        let from_sun = sub(observer.position_km, sun);
        let mut pair = [[0.0; 3]; 2];
        for (v, target) in pair.iter_mut().zip(ECLIPSE_TARGETS) {
            let target_pos = if target == SUN {
                sun
            } else {
                self.state_at_epoch(target, SSB, reception)?.position_km
            };
            let (source, p, distance, _) = self.astrometric_direction(
                target,
                reception,
                observer.position_km,
                sub(target_pos, observer.position_km),
            )?;
            *v = scale(
                correct_apparent_direction(
                    p,
                    source,
                    from_sun,
                    observer.velocity_km_s,
                    target != SUN,
                )?,
                distance,
            );
        }
        let rotation = self.of_date_rotations(tt);
        Ok(pair.map(|v| rotation.rotate(ApparentFrame::TrueEquatorOfDate, v)))
    }

    pub(crate) fn solar_eclipse_equatorial_states(
        &mut self,
        tt: JulianDate,
    ) -> Result<[State; 2], Error> {
        let reception = tdb_from_tt(tt, self.tdb_model);
        let (earth, earth_acceleration) =
            self.state_at_epoch_with_derivatives::<true>(EARTH, SSB, reception)?;
        let sun = self.state_at_epoch(SUN, SSB, reception)?;
        let from_sun = State {
            position_km: sub(earth.position_km, sun.position_km),
            velocity_km_s: sub(earth.velocity_km_s, sun.velocity_km_s),
        };
        let (_, _, sun_distance, sun_rate) =
            unit_rate(from_sun.position_km, from_sun.velocity_km_s)?;
        let mut out = [sun; 2];
        for (state, target) in out.iter_mut().zip(ECLIPSE_TARGETS) {
            let body = if target == SUN {
                sun
            } else {
                self.state_at_epoch(target, SSB, reception)?
            };
            let (position, p, distance, delay) = self.astrometric_direction(
                target,
                reception,
                earth.position_km,
                sub(body.position_km, earth.position_km),
            )?;
            let emitted_velocity = self
                .state_at_epoch(target, SSB, reception.shifted(-delay))?
                .velocity_km_s;
            let target_radial = dot(p, emitted_velocity);
            let observer_radial = dot(p, earth.velocity_km_s);
            let delay_rate = LIGHT_SECONDS_PER_KM * (target_radial - observer_radial)
                / (1.0 + LIGHT_SECONDS_PER_KM * target_radial);
            let velocity = sub(
                scale(emitted_velocity, 1.0 - delay_rate),
                earth.velocity_km_s,
            );
            let radial = dot(p, velocity);
            let dp = scale(sub(velocity, scale(p, radial)), distance.recip());
            let (u, du) = if target == SUN {
                (p, dp)
            } else {
                deflect(
                    p,
                    dp,
                    State {
                        position_km: position,
                        velocity_km_s: velocity,
                    },
                    from_sun,
                )?
            };
            let (a, da) = aberrate(
                u,
                du,
                earth.velocity_km_s,
                earth_acceleration,
                sun_distance,
                sun_rate,
            )?;
            *state = State {
                position_km: scale(a, distance),
                velocity_km_s: add(scale(a, radial), scale(da, distance)),
            };
        }
        let rotation = self.of_date_rotations(tt);
        let rotate = |v| rotation.rotate(ApparentFrame::TrueEquatorOfDate, v);
        Ok(out.map(|s| State {
            position_km: rotate(s.position_km),
            velocity_km_s: rotate(s.velocity_km_s),
        }))
    }
}
