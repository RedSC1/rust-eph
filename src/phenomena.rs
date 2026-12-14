//! Geocentric phase and angular disc geometry.

use std::f64::consts::PI;

use crate::apparent::direction;
use crate::body_id::{EARTH, MOON};
use crate::frames::{cross, dot};
use crate::observer::WGS84_A_M;
use crate::time::tdb_from_tt;
use crate::{Ephemeris, Error, JulianDate};

const SUN: i32 = 10;
const SSB: i32 = 0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BodyPhenomena {
    /// Sun–body–observer angle, using the apparent triangle, in radians.
    pub phase_angle_rad: f64,
    /// Fraction of the visible spherical disc illuminated, in [0, 1].
    pub illuminated_fraction: f64,
    /// Angular separation from the Sun as seen by the observer, in radians.
    pub solar_elongation_rad: f64,
    /// Angular diameter for the caller's spherical radius, in radians.
    pub apparent_diameter_rad: f64,
    /// Equatorial horizontal parallax from the instantaneous geocentric
    /// distance, not the retarded apparent range. Only provided for the Moon.
    pub horizontal_parallax_rad: Option<f64>,
}

pub(crate) fn angle_between(a: [f64; 3], b: [f64; 3]) -> Result<f64, Error> {
    let (a, _) = direction(a)?;
    let (b, _) = direction(b)?;
    let normal = cross(a, b);
    // Unlike acos(dot), the cross product keeps resolution near 0 and π.
    Ok(dot(normal, normal).sqrt().atan2(dot(a, b)))
}

fn angles_from_observer_vectors(body: [f64; 3], sun: [f64; 3]) -> Result<(f64, f64, f64), Error> {
    // Reverse both vectors at the body: observer→body and Sun→body
    // enclose the same angle as body→observer and body→Sun.
    let sun_to_body = std::array::from_fn(|axis| body[axis] - sun[axis]);
    let phase = angle_between(body, sun_to_body)?;
    let fraction = if phase == PI {
        0.0
    } else {
        (0.5 * phase).cos().powi(2)
    };
    Ok((phase, fraction, angle_between(body, sun)?))
}

fn diameter(radius_km: f64, range_km: f64) -> Result<f64, Error> {
    if radius_km >= range_km {
        return Err(Error::ObserverOnOrInsideDisc);
    }
    Ok(2.0 * (radius_km / range_km).asin())
}

impl Ephemeris {
    /// Equatorial horizontal parallax of the Moon, in radians.
    /// Uses only the simultaneous Earth–Moon vector and WGS84 equatorial radius.
    pub fn lunar_horizontal_parallax_tt(&mut self, tt: JulianDate) -> Result<f64, Error> {
        let moon = self.state_at_epoch(MOON, EARTH, tdb_from_tt(tt, self.tdb_model))?;
        let (_, range_km) = direction(moon.position_km)?;
        let sin_parallax = (WGS84_A_M / 1000.0) / range_km;
        if sin_parallax > 1.0 {
            return Err(Error::ObserverOnOrInsideDisc);
        }
        Ok(sin_parallax.asin())
    }

    /// Same parallax at UT1, using this instance's ΔT policy.
    pub fn lunar_horizontal_parallax_ut1(&mut self, ut1: JulianDate) -> Result<f64, Error> {
        self.lunar_horizontal_parallax_tt(self.ut1_to_tt(ut1)?)
    }

    /// Geocentric phase, illuminated fraction, solar elongation and diameter
    /// at the supplied TT. The radius is explicitly supplied in kilometers;
    /// it changes only the diameter. The target is a NAIF ID, not a planet
    /// name to be substituted by a system barycenter.
    ///
    /// Matches Taiyin's apparent-triangle convention: obtain the apparent
    /// directions and ranges of the body and Sun at reception, each with its
    /// own light-time solution, then form the triangle from those vectors.
    /// This is not a separate solution for the passage of sunlight to the
    /// body. The Sun itself returns phase 0, fraction 1, and elongation 0.
    pub fn phenomena_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        radius_km: f64,
    ) -> Result<BodyPhenomena, Error> {
        if !radius_km.is_finite() || radius_km <= 0.0 {
            return Err(Error::InvalidBodyRadius);
        }
        if target == SSB {
            return Err(Error::UndefinedDirection);
        }
        let body = self.apparent_tt(target, tt)?;
        let apparent_diameter_rad = diameter(radius_km, body.distance_km)?;
        let (phase_angle_rad, illuminated_fraction, solar_elongation_rad) = if target == SUN {
            (0.0, 1.0, 0.0)
        } else {
            let sun = self.apparent_tt(SUN, tt)?;
            angles_from_observer_vectors(body.position_km, sun.position_km)?
        };
        Ok(BodyPhenomena {
            phase_angle_rad,
            illuminated_fraction,
            solar_elongation_rad,
            apparent_diameter_rad,
            horizontal_parallax_rad: if target == MOON {
                Some(self.lunar_horizontal_parallax_tt(tt)?)
            } else {
                None
            },
        })
    }

    /// Same phenomena with TT calculated using the selected DE release's ΔT preset.
    pub fn phenomena_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        radius_km: f64,
    ) -> Result<BodyPhenomena, Error> {
        self.phenomena_tt(target, self.ut1_to_tt(ut1)?, radius_km)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn phase_and_elongation_are_at_different_vertices() {
        // Observer at origin, Sun at (10,0), disc at (10,10).
        let (phase, lit, elongation) =
            angles_from_observer_vectors([10.0, 10.0, 0.0], [10.0, 0.0, 0.0]).unwrap();
        assert!((phase - PI / 4.0).abs() < 1e-15);
        assert!((elongation - PI / 4.0).abs() < 1e-15);
        assert!((lit - 0.853_553_390_593_273_7).abs() < 1e-15);
        let (phase, lit, elongation) =
            angles_from_observer_vectors([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
        assert!((phase - PI / 4.0).abs() < 1e-15);
        assert!((elongation - FRAC_PI_2).abs() < 1e-15);
        assert!((lit - 0.853_553_390_593_273_7).abs() < 1e-15);
    }

    #[test]
    fn keeps_small_separations_and_the_new_and_full_disc_limits() {
        let sun = [10.0, 0.0, 0.0];
        assert_eq!(
            angles_from_observer_vectors([1.0, 0.0, 0.0], sun).unwrap(),
            (PI, 0.0, 0.0)
        );
        assert_eq!(
            angles_from_observer_vectors([-1.0, 0.0, 0.0], sun).unwrap(),
            (0.0, 1.0, PI)
        );
        let (phase, lit, elongation) =
            angles_from_observer_vectors([1.0, 1e-10, 0.0], sun).unwrap();
        assert!((elongation - 1e-10).abs() < 1e-20);
        assert!((0.0..1e-20).contains(&lit) && lit > 0.0 && phase < PI);
        assert!(matches!(
            angles_from_observer_vectors(sun, sun),
            Err(Error::UndefinedDirection)
        ));
    }

    #[test]
    fn sphere_diameter_uses_tangent_geometry_and_invalid_surface_is_an_error() {
        assert!((diameter(1.0, 2.0).unwrap() - PI / 3.0).abs() < 1e-15);
        assert!(matches!(
            diameter(2.0, 2.0),
            Err(Error::ObserverOnOrInsideDisc)
        ));
    }
}
