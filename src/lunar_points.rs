//! Lunar nodes and the conventional Delaunay mean apogee.

mod apogee;
pub use apogee::{LunarApogeeModel, LunarApogeePosition};

use std::f64::consts::{PI, TAU};

use crate::frames::{cross, dot, mean_ecliptic};
use crate::houses::unsigned;
use crate::time::tdb_from_tt;
use crate::{Ayanamsha, Ephemeris, Error, JulianDate};

const ARCSEC: f64 = PI / (180.0 * 3600.0);
const MOON: i32 = 301;
const EARTH: i32 = 399;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LunarPoint {
    /// IERS 2003 Delaunay mean node.
    MeanAscendingNode,
    MeanDescendingNode,
    /// Osculating node of the geometric, geocentric Moon state from the
    /// loaded SPK. No light time, aberration or deflection.
    TrueAscendingNode,
    TrueDescendingNode,
    /// Taiyin's Delaunay mean apogee (mean Black Moon / Lilith). This is
    /// a conventional direction, not an osculating lunar apoapsis.
    MeanApogee,
}

/// Output ecliptic and longitude zero point.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum LunarPointFrame {
    MeanEclipticOfDate,
    #[default]
    TrueEclipticOfDate,
    Sidereal(Ayanamsha),
}

/// A direction without a physical distance. Angles are in radians, and the
/// longitude rate is in radians per TT day.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarPointPosition {
    pub frame: LunarPointFrame,
    pub longitude_rad: f64,
    pub latitude_rad: f64,
    pub longitude_rate_rad_per_day: f64,
}

fn argument(t: f64, c: [f64; 5]) -> f64 {
    let arcseconds = c.into_iter().rev().fold(0.0, |acc, coeff| coeff + t * acc);
    unsigned((arcseconds % 1_296_000.0) * ARCSEC)
}

fn mean_point(tt: JulianDate, point: LunarPoint) -> (f64, f64) {
    let (day, fraction) = tt.parts();
    let t = ((day - 2_451_545) as f64 + fraction) / 36_525.0;
    let node = argument(
        t,
        [450160.398036, -6962890.5431, 7.4722, 0.007702, -0.00005939],
    );
    match point {
        LunarPoint::MeanAscendingNode => (node, 0.0),
        LunarPoint::MeanDescendingNode => (unsigned(node + PI), 0.0),
        LunarPoint::MeanApogee => {
            let anomaly = argument(
                t,
                [
                    485868.249036,
                    1717915923.2178,
                    31.8792,
                    0.051635,
                    -0.00024470,
                ],
            );
            let latitude_argument = argument(
                t,
                [
                    335779.526232,
                    1739527262.8478,
                    -12.7512,
                    -0.001037,
                    0.00000417,
                ],
            );
            let (s, c) = (latitude_argument - anomaly + PI).rem_euclid(TAU).sin_cos();
            let (si, ci) = 5.145396_f64.to_radians().sin_cos();
            let along_ecliptic = s * ci;
            (
                unsigned(node + along_ecliptic.atan2(c)),
                (s * si).atan2(c.hypot(along_ecliptic)),
            )
        }
        _ => unreachable!("true nodes require the loaded lunar state"),
    }
}

impl Ephemeris {
    /// Lunar point direction and signed longitude rate at TT.
    ///
    /// True nodes keep the loaded SPK and use geometric lunar states.
    /// Mean points are analytic and use no SPK unless a stellar ayanamsha
    /// is selected. The centered rate has the same ±30 s, ±60 s sampling
    /// and no-fallback behavior as the apparent longitude-rate API.
    pub fn lunar_point_tt(
        &mut self,
        point: LunarPoint,
        tt: JulianDate,
        frame: LunarPointFrame,
    ) -> Result<LunarPointPosition, Error> {
        let ((longitude_rad, latitude_rad), longitude_rate_rad_per_day) = self
            .sample_position_and_longitude_rate(tt, |eph, epoch| {
                let (longitude, latitude) = eph.lunar_point_angles(point, epoch, frame)?;
                let (s, c) = longitude.sin_cos();
                Ok(([c, s], (longitude, latitude)))
            })?;
        Ok(LunarPointPosition {
            frame,
            longitude_rad,
            latitude_rad,
            longitude_rate_rad_per_day,
        })
    }

    /// Same direction and rate at the instant supplied in UT1. The rate
    /// remains in radians per TT day.
    pub fn lunar_point_ut1(
        &mut self,
        point: LunarPoint,
        ut1: JulianDate,
        frame: LunarPointFrame,
    ) -> Result<LunarPointPosition, Error> {
        self.lunar_point_tt(point, self.ut1_to_tt(ut1)?, frame)
    }

    fn lunar_point_angles(
        &mut self,
        point: LunarPoint,
        tt: JulianDate,
        frame: LunarPointFrame,
    ) -> Result<(f64, f64), Error> {
        let (longitude, latitude) = match point {
            LunarPoint::TrueAscendingNode | LunarPoint::TrueDescendingNode => {
                let state = self.state_at_epoch(MOON, EARTH, tdb_from_tt(tt, self.tdb_model))?;
                // Rotate the physical orbital normal, not the derivative of
                // coordinates in the moving ecliptic frame.
                let normal = cross(state.position_km, state.velocity_km_s);
                let ecliptic = mean_ecliptic(tt, self.precession_model());
                let [hx, hy, hz] = ecliptic.map(|row| dot(row, normal));
                let horizontal = hx.hypot(hy);
                let length = horizontal.hypot(hz);
                if !length.is_finite() || horizontal <= 1e-14 * length {
                    return Err(Error::UndefinedDirection);
                }
                let node = hx.atan2(-hy);
                let longitude = if point == LunarPoint::TrueDescendingNode {
                    node + PI
                } else {
                    node
                };
                (longitude, 0.0)
            }
            _ => mean_point(tt, point),
        };
        if let LunarPointFrame::Sidereal(model) = frame {
            if let Some(fixed) = model.fixed_frame(self.precession_model())? {
                let (sin_lon, cos_lon) = longitude.sin_cos();
                let (sin_lat, cos_lat) = latitude.sin_cos();
                let direction = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];
                let mean = mean_ecliptic(tt, self.precession_model());
                let icrf =
                    std::array::from_fn(|i| dot(direction, [mean[0][i], mean[1][i], mean[2][i]]));
                return crate::sidereal::ecliptic_angles(fixed.map(|row| dot(row, icrf)));
            }
        }
        let shift = match frame {
            LunarPointFrame::MeanEclipticOfDate => 0.0,
            LunarPointFrame::TrueEclipticOfDate => {
                self.of_date_rotations(tt).longitude_nutation_rad
            }
            // Subtracting mean ayanamsha from mean longitude is equivalent
            // to subtracting true ayanamsha from true longitude.
            LunarPointFrame::Sidereal(model) => -self.ayanamsha_tt(tt, model)?.mean_rad,
        };
        Ok((unsigned(longitude + shift), latitude))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn delaunay_mean_directions_at_j2000() {
        let tt = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let (node, latitude) = mean_point(tt, LunarPoint::MeanAscendingNode);
        let (opposite, _) = mean_point(tt, LunarPoint::MeanDescendingNode);
        assert!((node.to_degrees() - 125.04455501).abs() < 1e-8);
        assert!((opposite - node - PI).abs() < 1e-15);
        assert_eq!(latitude, 0.0);
        let (apogee, latitude) = mean_point(tt, LunarPoint::MeanApogee);
        assert!((250.0..=265.0).contains(&apogee.to_degrees()));
        assert!(latitude.to_degrees().abs() <= 5.145396);
    }
}
