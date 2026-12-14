//! Apparent position and first derivative, following Taiyin's
//! apparent_position.cpp, corrections.cpp and output-matrix derivative.

use super::eclipse_state::unit_rate;
use super::kinematics::ApparentMotion;
use super::*;

// Also used by the occultation longitude seed.
pub(super) fn aberrate_state(
    p: Vector,
    p_rate: Vector,
    observer_velocity: Vector,
    observer_acceleration: Vector,
    sun_distance: f64,
    sun_rate: f64,
) -> Result<(Vector, Vector), Error> {
    let beta = scale(observer_velocity, LIGHT_SECONDS_PER_KM);
    let beta_rate = scale(observer_acceleration, LIGHT_SECONDS_PER_KM);
    let g = (1.0 - dot(beta, beta)).sqrt();
    let g_rate = -dot(beta, beta_rate) / g;
    let ub = dot(p, beta);
    let ub_rate = dot(p_rate, beta) + dot(p, beta_rate);
    let q = 1.0 + g;
    let w1 = 1.0 + ub / q;
    let w1_rate = (ub_rate * q - ub * g_rate) / (q * q);
    let w2 = SOLAR_SCHWARZSCHILD_KM / sun_distance;
    let w2_rate = -w2 * sun_rate / sun_distance;
    let potential = sub(beta, scale(p, ub));
    let potential_rate = sub(beta_rate, add(scale(p_rate, ub), scale(p, ub_rate)));
    let raw = add(add(scale(p, g), scale(beta, w1)), scale(potential, w2));
    let raw_rate = add(
        add(
            add(scale(p_rate, g), scale(p, g_rate)),
            add(scale(beta_rate, w1), scale(beta, w1_rate)),
        ),
        add(scale(potential_rate, w2), scale(potential, w2_rate)),
    );
    let (p, p_rate, _, _) = unit_rate(raw, raw_rate)?;
    Ok((p, p_rate))
}

impl Ephemeris {
    /// Apparent geocentric place in the true ecliptic of date and its native
    /// longitude rate (radians per day), in one calculation at reception TT.
    ///
    /// The velocity propagates through light time, solar deflection and
    /// annual aberration. As in Taiyin, only the frame matrix derivative
    /// uses a centered difference (TT ±0.001 day). The rate never falls back
    /// to finite differences of apparent positions.
    pub fn apparent_ecliptic_tt_with_longitude_rate(
        &mut self,
        target: i32,
        tt: JulianDate,
    ) -> Result<(FramedApparentPosition, f64), Error> {
        self.apparent_ecliptic_from_body_tt_with_longitude_rate(target, EARTH, tt)
    }

    /// Apparent place in the true ecliptic of date and its native longitude
    /// rate (radians per TT day), as seen from the specified NAIF observer.
    /// The observer ephemeris must supply acceleration for the aberration
    /// derivative. Like the geocentric version, this does not approximate the
    /// rate by resampling apparent positions. Of-date axes remain Earth-based.
    pub fn apparent_ecliptic_from_body_tt_with_longitude_rate(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
    ) -> Result<(FramedApparentPosition, f64), Error> {
        let ApparentMotion {
            unit: u,
            unit_rate: du,
            distance,
            delay,
            ..
        } = self.apparent_first_derivative_from_body(target, observer, tt)?;
        let (rotation, rotation_rate, _) = self.true_ecliptic_rotation_with_derivatives(tt)?;
        let (direction, rate) = rotate_longitude(u, du, rotation, rotation_rate)?;
        let place = ApparentCartesian {
            direction,
            distance_km: distance,
            light_time_seconds: delay,
        };
        Ok((place.framed(ApparentFrame::TrueEclipticOfDate), rate))
    }

    pub(crate) fn apparent_longitude_rate_in_frame_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        matrix: crate::frames::Matrix,
        matrix_rate_per_day: crate::frames::Matrix,
    ) -> Result<f64, Error> {
        let state = self.apparent_first_derivative(target, tt)?;
        rotate_longitude(state.unit, state.unit_rate, matrix, matrix_rate_per_day)
            .map(|(_, rate)| rate)
    }

    /// Native geocentric apparent longitude rate in the true ecliptic of
    /// date at TT, in radians per day. Negative means retrograde.
    pub fn apparent_longitude_rate_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
    ) -> Result<f64, Error> {
        self.apparent_ecliptic_tt_with_longitude_rate(target, tt)
            .map(|(_, rate)| rate)
    }

    /// Native apparent longitude rate as seen from the specified NAIF body,
    /// at reception TT, in radians per TT day. Negative means retrograde.
    pub fn apparent_longitude_rate_from_body_tt(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
    ) -> Result<f64, Error> {
        self.apparent_ecliptic_from_body_tt_with_longitude_rate(target, observer, tt)
            .map(|(_, rate)| rate)
    }

    /// Same rate with reception UT1 converted by the instance's time model.
    pub fn apparent_longitude_rate_from_body_ut1(
        &mut self,
        target: i32,
        observer: i32,
        ut1: JulianDate,
    ) -> Result<f64, Error> {
        self.apparent_longitude_rate_from_body_tt(target, observer, self.ut1_to_tt(ut1)?)
    }
}

pub(super) fn rotate_longitude(
    u: Vector,
    du: Vector,
    rotation: crate::frames::Matrix,
    rotation_rate: crate::frames::Matrix,
) -> Result<(Vector, f64), Error> {
    let direction = rotation.map(|row| dot(row, u));
    // du is per second, while the frame rate is per day. The radial
    // part of velocity cancels from the longitude derivative.
    let du_per_day = scale(du, 86_400.0);
    let rate_per_day = add(
        rotation.map(|row| dot(row, du_per_day)),
        rotation_rate.map(|row| dot(row, u)),
    );
    let [x, y, _] = direction;
    let [dx, dy, _] = rate_per_day;
    let rate = (x * dy - y * dx) / (x * x + y * y);
    if !rate.is_finite() {
        return Err(Error::UndefinedDirection);
    }
    Ok((direction, rate))
}
