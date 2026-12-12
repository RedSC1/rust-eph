//! Taiyin's empirical geocentric visual magnitude models. The geometry is
//! the apparent Sun–target triangle at reception, without extinction.

use crate::apparent::{AU_KM, SUN};
use crate::frames::{dot, j2000_days, mean_equator, Matrix, Vector, CENTURY_DAYS};
use crate::observer::WGS84_A_M;
use crate::{ApparentFrame, Ephemeris, Error, JulianDate};

const MOON: i32 = 301;
const MARS_ROTATION: [f64; 36] = [
    0.024, 0.034, 0.036, 0.045, 0.038, 0.023, 0.015, 0.011, 0.000, -0.012, -0.018, -0.036, -0.044,
    -0.059, -0.060, -0.055, -0.043, -0.041, -0.041, -0.036, -0.036, -0.018, -0.038, -0.011, 0.002,
    0.004, 0.018, 0.019, 0.035, 0.050, 0.035, 0.027, 0.037, 0.048, 0.025, 0.022,
];
const MARS_ORBIT: [f64; 36] = [
    -0.030, -0.017, -0.029, -0.017, -0.014, -0.006, -0.018, -0.020, -0.014, -0.030, -0.008, -0.040,
    -0.024, -0.037, -0.036, -0.032, 0.010, 0.010, -0.001, 0.044, 0.025, -0.004, -0.016, -0.008,
    0.029, -0.054, -0.033, 0.055, 0.017, 0.052, 0.006, 0.087, 0.006, 0.064, 0.030, 0.019,
];

#[derive(Clone, Copy)]
enum MagnitudeEpoch {
    Tt(JulianDate),
    Ut1(JulianDate),
}

impl MagnitudeEpoch {
    fn date(self) -> JulianDate {
        match self {
            Self::Tt(date) | Self::Ut1(date) => date,
        }
    }

    fn tt(self, eph: &Ephemeris) -> Result<JulianDate, Error> {
        match self {
            Self::Tt(date) => Ok(date),
            Self::Ut1(date) => eph.ut1_to_tt(date),
        }
    }

    fn add_seconds(self, seconds: f64) -> Result<Self, Error> {
        let date = self.date().add_seconds(seconds)?;
        Ok(match self {
            Self::Tt(_) => Self::Tt(date),
            Self::Ut1(_) => Self::Ut1(date),
        })
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Model {
    Sun,
    Moon,
    Mercury,
    Venus,
    Mars,
    Jupiter,
    Saturn,
    Uranus,
    Neptune,
    Pluto,
}

impl Model {
    fn for_target(id: i32) -> Result<Self, Error> {
        // A supplied barycenter is an explicit positional proxy for that
        // planet's photometry, never a replacement for a missing center.
        Ok(match id {
            SUN => Self::Sun,
            MOON => Self::Moon,
            1 | 199 => Self::Mercury,
            2 | 299 => Self::Venus,
            4 | 499 => Self::Mars,
            5 | 599 => Self::Jupiter,
            6 | 699 => Self::Saturn,
            7 | 799 => Self::Uranus,
            8 | 899 => Self::Neptune,
            9 | 999 => Self::Pluto,
            _ => return Err(Error::UnsupportedMagnitudeTarget(id)),
        })
    }
}

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

fn subtract(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn rotate(m: Matrix, v: Vector) -> Vector {
    m.map(|row| dot(row, v))
}

#[derive(Clone, Copy)]
struct Triangle {
    observer_to_body: Vector,
    sun_to_body: Vector,
}

impl Triangle {
    fn new(body: Vector, sun: Vector) -> Self {
        Self {
            observer_to_body: body,
            sun_to_body: subtract(body, sun),
        }
    }

    fn rotated(self, m: Matrix) -> Self {
        Self {
            observer_to_body: rotate(m, self.observer_to_body),
            sun_to_body: rotate(m, self.sun_to_body),
        }
    }

    fn phase_deg(self) -> Result<f64, Error> {
        let product = norm(self.observer_to_body) * norm(self.sun_to_body);
        if !product.is_finite() || product <= 0.0 {
            return Err(Error::UndefinedDirection);
        }
        Ok((dot(self.observer_to_body, self.sun_to_body) / product)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees())
    }

    fn distance_product_au(self) -> f64 {
        (norm(self.observer_to_body) / AU_KM) * (norm(self.sun_to_body) / AU_KM)
    }
}

fn longitude_latitude(v: Vector) -> (f64, f64) {
    (v[1].atan2(v[0]), (v[2] / norm(v)).clamp(-1.0, 1.0).asin())
}

fn body_fixed_axes(ra: f64, dec: f64, meridian: f64) -> Matrix {
    let (sa, ca) = ra.to_radians().sin_cos();
    let (sd, cd) = dec.to_radians().sin_cos();
    let (sw, cw) = meridian.to_radians().sin_cos();
    [
        [-sw * sa - cw * sd * ca, sw * ca - cw * sd * sa, cw * cd],
        [cw * sa - sw * sd * ca, -cw * ca - sw * sd * sa, sw * cd],
        [cd * ca, cd * sa, sd],
    ]
}

fn stirling_10deg(table: &[f64; 36], angle: f64) -> f64 {
    let wrapped = angle.rem_euclid(360.0);
    let i = (wrapped / 10.0) as usize;
    let p = wrapped / 10.0 - i as f64;
    let (p2, p3) = (p * p, p * p * p);
    let [ym2, ym1, y0, yp1, yp2] = std::array::from_fn(|j| table[(i + 34 + j) % 36]);
    let (d0, d1, d2, d3) = (ym1 - ym2, y0 - ym1, yp1 - y0, yp2 - yp1);
    let (e0, e1, e2) = (d1 - d0, d2 - d1, d3 - d2);
    let (f0, f1) = (e1 - e0, e2 - e1);
    let a4 = (f1 - f0) / 24.0;
    let a3 = (f0 + f1) / 12.0;
    let a2 = e1 / 2.0 - a4;
    let a1 = (d1 + d2) / 2.0 - a3;
    y0 + a1 * p + a2 * p2 + a3 * p3 + a4 * (p3 * p)
}

fn mars_unit_magnitude(phase: f64, days: f64, j2000: Triangle, ecliptic: Triangle) -> f64 {
    let t = days / CENTURY_DAYS;
    let axes = body_fixed_axes(
        317.68143 - 0.1061 * t,
        52.88650 - 0.0609 * t,
        (176.630 + 350.89198226 * days).rem_euclid(360.0),
    );
    let lon = |v: Vector| {
        longitude_latitude(rotate(axes, v.map(|x| -x)))
            .0
            .to_degrees()
            .rem_euclid(360.0)
    };
    let observer_lon = lon(j2000.observer_to_body);
    let sun_lon = lon(j2000.sun_to_body);
    let mut cm = 0.5 * (observer_lon + sun_lon);
    if (observer_lon - sun_lon).abs() > 180.0 {
        cm += 180.0;
    }
    let ls = longitude_latitude(ecliptic.sun_to_body).0.to_degrees() - 85.0;
    let phase_term = if phase <= 50.0 {
        -1.601 + phase * (0.02267 - 0.0001302 * phase)
    } else {
        -0.367 + phase * (-0.02573 + 0.0003445 * phase)
    };
    phase_term + stirling_10deg(&MARS_ROTATION, cm) + stirling_10deg(&MARS_ORBIT, ls)
}

fn saturn_unit_magnitude(phase: f64, t: f64, ecliptic: Triangle) -> f64 {
    if phase > 6.5 {
        return f64::NAN;
    }
    let inclination = (28.075216 - 0.012998 * t + 0.000004 * t * t).to_radians();
    let node = (169.508470 + 1.394681 * t + 0.000412 * t * t).to_radians();
    let ring_lat = |v| {
        let (lon, lat) = longitude_latitude(v);
        (inclination.sin() * lat.cos() * (lon - node).sin() - inclination.cos() * lat.sin())
            .clamp(-1.0, 1.0)
            .asin()
    };
    let product = ring_lat(ecliptic.observer_to_body) * ring_lat(ecliptic.sun_to_body);
    let tilt = if product > 0.0 {
        product.sqrt().sin().abs()
    } else {
        0.0
    };
    -8.914 - 1.825 * tilt + 0.026 * phase - 0.378 * tilt * (-2.25 * phase).exp()
}

fn uranus_unit_magnitude(phase: f64, j2000: Triangle) -> f64 {
    let axes = body_fixed_axes(257.311, -15.175, 0.0);
    let one_minus_e2 = (24_973.0_f64 * 24_973.0) / (25_559.0 * 25_559.0);
    let pg_lat = |v: Vector| {
        let lat = longitude_latitude(rotate(axes, v.map(|x| -x))).1;
        (lat.tan() / one_minus_e2).atan().to_degrees()
    };
    let lat = 0.5 * (pg_lat(j2000.observer_to_body).abs() + pg_lat(j2000.sun_to_body).abs());
    let phase_term = if phase <= 3.1 {
        0.0
    } else {
        phase * (6.587e-3 + 1.045e-4 * phase)
    };
    -7.110 - 0.00084 * lat + phase_term
}

fn neptune_unit_magnitude(phase: f64, year: f64) -> f64 {
    let base = if year > 2000.0 {
        -7.00
    } else if year < 1980.0 {
        -6.89
    } else {
        -6.89 - 0.0054 * (year - 1980.0)
    };
    if phase <= 1.9 {
        base
    } else if year > 2000.0 {
        base + phase * (7.944e-3 + 9.617e-5 * phase)
    } else {
        f64::NAN
    }
}

fn pluto_unit_magnitude(phase: f64) -> f64 {
    if !(0.0..120.0).contains(&phase) {
        return f64::NAN;
    }
    let tangent = (0.5 * phase.to_radians()).tan();
    let phi1 = (-3.332 * tangent.powf(0.631)).exp();
    let phi2 = (-1.862 * tangent.powf(1.218)).exp();
    -0.55 - 2.5 * (0.85 * phi1 + 0.15 * phi2).log10()
}

fn moon_magnitude(phase: f64, distance_product: f64, before_full: bool) -> f64 {
    if phase > 150.0 {
        let crescent = 180.0 - phase;
        if crescent <= 0.0 {
            return f64::NAN;
        }
        let factor = distance_product * AU_KM / (WGS84_A_M / 1000.0);
        return -4.5444 - 7.5 * crescent.log10() + 5.0 * factor.log10();
    }
    let a = phase;
    let a2 = a * a;
    let a3 = a2 * a;
    let a4 = a2 * a2;
    let a5 = a4 * a;
    let term = if before_full {
        a * (2.9994e-2 + a * (-1.6057e-4 + a * (3.1543e-6 + a * (-2.0667e-8 + 6.2553e-11 * a))))
    } else {
        3.3234e-2 * a - 3.0725e-4 * a2 + 6.1575e-6 * a3 - 4.7723e-8 * a4 + 1.4681e-10 * a5
    };
    0.21 + 5.0 * distance_product.log10() + term
}

impl Ephemeris {
    /// Empirical geocentric visual magnitude of the Sun, Moon, major planets
    /// or Pluto at TT, before atmospheric extinction. A planet system
    /// barycenter can be supplied explicitly as its positional proxy; the
    /// ephemeris must still cover the exact requested NAIF ID.
    pub fn apparent_magnitude_tt(&mut self, target: i32, tt: JulianDate) -> Result<f64, Error> {
        self.apparent_magnitude_at(target, MagnitudeEpoch::Tt(tt))
    }

    /// Same model using UT1 and the loaded solution's ΔT preset.
    pub fn apparent_magnitude_ut1(&mut self, target: i32, ut1: JulianDate) -> Result<f64, Error> {
        self.apparent_magnitude_at(target, MagnitudeEpoch::Ut1(ut1))
    }

    fn apparent_triangle(&mut self, id: i32, tt: JulianDate) -> Result<Triangle, Error> {
        let body = self.apparent_tt(id, tt)?.position_km;
        let sun = self.apparent_tt(SUN, tt)?.position_km;
        Ok(Triangle::new(body, sun))
    }

    fn apparent_magnitude_at(&mut self, id: i32, epoch: MagnitudeEpoch) -> Result<f64, Error> {
        let model = Model::for_target(id)?;
        let tt = epoch.tt(self)?;
        if model == Model::Sun {
            return Ok(-26.74 + 5.0 * (self.apparent_tt(SUN, tt)?.distance_km / AU_KM).log10());
        }
        let triangle = self.apparent_triangle(id, tt)?;
        let a = triangle.phase_deg()?;
        let distances = triangle.distance_product_au();
        if model == Model::Moon {
            // Taiyin infers waxing/waning from phase one hour on each side,
            // in the caller's time scale. Do not silently use a one-sided
            // rate or substitute a missing ephemeris sample at a boundary.
            let before_tt = epoch.add_seconds(-3600.0)?.tt(self)?;
            let after_tt = epoch.add_seconds(3600.0)?.tt(self)?;
            let before = self.apparent_triangle(id, before_tt)?.phase_deg()?;
            let after = self.apparent_triangle(id, after_tt)?.phase_deg()?;
            return checked_magnitude(moon_magnitude(a, distances, after < before));
        }
        let days = j2000_days(epoch.date());
        let t = days / CENTURY_DAYS;
        let unit = match model {
            Model::Mercury => {
                -0.613
                    + a * (6.3280e-2
                        + a * (-1.6336e-3
                            + a * (3.3644e-5
                                + a * (-3.4265e-7 + a * (1.6893e-9 - 3.0334e-12 * a)))))
            }
            Model::Venus if a <= 163.7 => {
                -4.384 + a * (-1.044e-3 + a * (3.687e-4 + a * (-2.814e-6 + 8.938e-9 * a)))
            }
            Model::Venus => 236.05828 + a * (-2.81914 + 8.39034e-3 * a),
            Model::Mars => {
                let j2000 = triangle.rotated(mean_equator(0.0, self.precession_model()).0);
                let ecliptic = triangle.rotated(
                    self.of_date_rotations(tt)
                        .rotation_matrix(ApparentFrame::TrueEclipticOfDate),
                );
                mars_unit_magnitude(a, days, j2000, ecliptic)
            }
            Model::Jupiter if a <= 12.0 => -9.395 + a * (-3.7e-4 + 6.16e-4 * a),
            Model::Jupiter => {
                let x = a / 180.0;
                let albedo =
                    1.0 + x * (-1.507 + x * (-0.363 + x * (-0.062 + x * (2.809 - 1.876 * x))));
                -9.428 - 2.5 * albedo.log10()
            }
            Model::Saturn => saturn_unit_magnitude(
                a,
                t,
                triangle.rotated(
                    self.of_date_rotations(tt)
                        .rotation_matrix(ApparentFrame::TrueEclipticOfDate),
                ),
            ),
            Model::Uranus => uranus_unit_magnitude(
                a,
                triangle.rotated(mean_equator(0.0, self.precession_model()).0),
            ),
            Model::Neptune => neptune_unit_magnitude(a, 2000.0 + t * 100.0),
            Model::Pluto => pluto_unit_magnitude(a),
            Model::Sun | Model::Moon => unreachable!(),
        };
        checked_magnitude(unit + 5.0 * distances.log10())
    }
}

fn checked_magnitude(magnitude: f64) -> Result<f64, Error> {
    if magnitude.is_finite() {
        Ok(magnitude)
    } else {
        Err(Error::MagnitudeOutsideModel)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mars_tables_wrap_and_interpolate_exact_grid_points() {
        for (i, &value) in MARS_ROTATION.iter().enumerate() {
            assert_eq!(
                stirling_10deg(&MARS_ROTATION, i as f64 * 10.0 - 360.0),
                value
            );
        }
        assert!(
            (stirling_10deg(&MARS_ORBIT, 360.001) - stirling_10deg(&MARS_ORBIT, 0.001)).abs()
                < 1e-14
        );
    }

    #[test]
    fn lunar_branches_and_outer_planet_domains_are_preserved() {
        assert!(moon_magnitude(90.0, 1.0, true) != moon_magnitude(90.0, 1.0, false));
        assert_eq!(
            moon_magnitude(160.0, 1.0, true),
            moon_magnitude(160.0, 1.0, false)
        );
        assert!(moon_magnitude(180.0, 1.0, false).is_nan());
        assert_eq!(neptune_unit_magnitude(0.0, 1970.0), -6.89);
        assert_eq!(neptune_unit_magnitude(0.0, 2020.0), -7.00);
        assert!(neptune_unit_magnitude(2.0, 1990.0).is_nan());
        assert_eq!(pluto_unit_magnitude(0.0), -0.55);
        assert!(pluto_unit_magnitude(120.0).is_nan());
    }
}
