//! Taiyin's built-in refraction formulae (`src/observer.cpp`).

use std::f64::consts::{FRAC_PI_2, PI};

use crate::Error;

#[cfg(test)]
mod tests;

const RAD_TO_DEG: f64 = 180.0 / PI;
const DEG_TO_RAD: f64 = PI / 180.0;
const ARCMIN_TO_RAD: f64 = DEG_TO_RAD / 60.0;
pub(super) const MIN_TRUE_ALTITUDE_RAD: f64 = -DEG_TO_RAD;
pub(super) const SKYFIELD_MAX_TRUE_RAD: f64 = 89.9 * DEG_TO_RAD;
const ITERATIONS: usize = 10;
const VISIBILITY_TOLERANCE: f64 = 3e-5;

/// Atmospheric correction from true to apparent altitude. All models require
/// local weather supplied by the caller; no model or weather fallback is used.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Refraction {
    None,
    /// Bennett/Saemundsson's true-to-apparent formula.
    Bennett {
        pressure_hpa: f64,
        temperature_c: f64,
    },
    /// Skyfield's iterative correction.
    Skyfield {
        pressure_hpa: f64,
        temperature_c: f64,
    },
    /// Bennett near the horizon, blended into Smart from 14° to 16°.
    Hybrid {
        pressure_hpa: f64,
        temperature_c: f64,
    },
    /// Auer–Standish atmospheric integration.
    AuerStandish {
        pressure_hpa: f64,
        temperature_c: f64,
    },
    /// SOFA optical or radio correction, selected by the wavelength.
    Sofa {
        pressure_hpa: f64,
        temperature_c: f64,
        /// Relative humidity in percent, from 0 to 100.
        relative_humidity_percent: f64,
        /// Wavelength in micrometers; values above 100 use the radio formula.
        wavelength_micrometer: f64,
    },
}

#[derive(Clone, Copy)]
pub(super) enum RefractionPath {
    /// Unrestricted rise/set of the disc center uses observed coordinates.
    ObservedCenter,
    /// Taiyin's apparent-limb search and solar Fast2 use the visibility dispatch.
    Visibility,
}

impl Refraction {
    pub(crate) fn validate(self) -> Result<(), Error> {
        let (pressure, temperature) = match self {
            Self::None => return Ok(()),
            Self::Bennett {
                pressure_hpa,
                temperature_c,
            }
            | Self::Skyfield {
                pressure_hpa,
                temperature_c,
            }
            | Self::Hybrid {
                pressure_hpa,
                temperature_c,
            }
            | Self::AuerStandish {
                pressure_hpa,
                temperature_c,
            } => (pressure_hpa, temperature_c),
            Self::Sofa {
                pressure_hpa,
                temperature_c,
                relative_humidity_percent,
                wavelength_micrometer,
            } => {
                if !(0.0..=100.0).contains(&relative_humidity_percent)
                    || !wavelength_micrometer.is_finite()
                    || wavelength_micrometer <= 0.0
                {
                    return Err(Error::InvalidHorizonOptions);
                }
                (pressure_hpa, temperature_c)
            }
        };
        if 0.0 < pressure && pressure <= 1500.0 && (-100.0..=100.0).contains(&temperature) {
            Ok(())
        } else {
            Err(Error::InvalidHorizonOptions)
        }
    }

    pub(crate) fn observed_altitude(self, altitude: f64) -> f64 {
        self.apparent(altitude, RefractionPath::ObservedCenter)
    }

    // Taiyin's analytic Bennett derivative, or its centered 1 µrad slope
    // for other models. Do not resample the ephemeris.
    pub(crate) fn observed_altitude_slope(self, altitude: f64) -> f64 {
        if matches!(self, Self::None) || altitude < MIN_TRUE_ALTITUDE_RAD {
            return 1.0;
        }
        if let Self::Bennett {
            pressure_hpa,
            temperature_c,
        } = self
        {
            let deg = altitude.to_degrees();
            let arg = (deg + 10.3 / (deg + 5.11)).to_radians();
            if arg.tan() <= 0.0 {
                return 1.0;
            }
            let scale = (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c));
            let darg = 1.0 - 10.3 / ((deg + 5.11) * (deg + 5.11));
            let sin = arg.sin();
            return 1.0 - 1.02 * scale * ARCMIN_TO_RAD * darg / (sin * sin);
        }
        let upper = altitude + 1e-6;
        let lower = if altitude - 1e-6 < MIN_TRUE_ALTITUDE_RAD {
            altitude
        } else {
            altitude - 1e-6
        };
        let correction = |x| self.observed_altitude(x) - x;
        1.0 + (correction(upper) - correction(lower)) / (upper - lower)
    }

    pub(super) fn apparent(self, altitude: f64, path: RefractionPath) -> f64 {
        if altitude < MIN_TRUE_ALTITUDE_RAD {
            return altitude;
        }
        let correction = match self {
            Self::None => return altitude,
            Self::Bennett {
                pressure_hpa,
                temperature_c,
            } => {
                // Preserve the existing Rust Bennett arithmetic and defaults.
                let deg = altitude.to_degrees();
                let tan = (deg + 10.3 / (deg + 5.11)).to_radians().tan();
                if tan <= 0.0 {
                    return altitude;
                }
                (1.02 / tan * (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c)) / 60.0)
                    .to_radians()
            }
            Self::Skyfield {
                pressure_hpa,
                temperature_c,
            } => skyfield(altitude, pressure_hpa, temperature_c),
            Self::Hybrid {
                pressure_hpa,
                temperature_c,
            } => hybrid(altitude, pressure_hpa, temperature_c),
            Self::AuerStandish {
                pressure_hpa,
                temperature_c,
            } => {
                let tolerance_rad = match path {
                    RefractionPath::ObservedCenter => 1e-8,
                    RefractionPath::Visibility => VISIBILITY_TOLERANCE,
                };
                auer_standish(altitude, pressure_hpa, temperature_c, tolerance_rad)
            }
            Self::Sofa {
                pressure_hpa,
                temperature_c,
                relative_humidity_percent,
                wavelength_micrometer,
            } => sofa(
                altitude,
                pressure_hpa,
                temperature_c,
                relative_humidity_percent / 100.0,
                wavelength_micrometer,
            ),
        };
        altitude + correction
    }
}

fn skyfield(altitude: f64, pressure: f64, temperature: f64) -> f64 {
    let kelvin = 273.0 + temperature;
    let altitude_deg = altitude * RAD_TO_DEG;
    if !(-1.0..=89.9).contains(&altitude_deg) {
        return 0.0;
    }
    let mut apparent = altitude_deg;
    let mut refraction_deg = 0.0;
    for _ in 0..ITERATIONS {
        let previous = apparent;
        let argument = apparent + 7.31 / (apparent + 4.4);
        refraction_deg = 0.016667 / (argument * DEG_TO_RAD).tan() * (0.28 * pressure / kelvin);
        apparent = altitude_deg + refraction_deg;
        if (apparent - previous).abs() <= VISIBILITY_TOLERANCE {
            break;
        }
    }
    refraction_deg * DEG_TO_RAD
}

fn hybrid(altitude: f64, pressure: f64, temperature: f64) -> f64 {
    let kelvin = 273.0 + temperature;
    let deg = altitude * RAD_TO_DEG;
    let tan_z = ((90.0 - deg) * DEG_TO_RAD).tan();
    let smart = (58.276 * tan_z - 0.0824 * tan_z * tan_z * tan_z) / 60.0;
    let bennett = 1.02 / ((deg + 10.3 / (deg + 5.11)) * DEG_TO_RAD).tan();
    let r_arcmin = if deg >= 16.0 {
        smart
    } else if deg <= 14.0 {
        bennett
    } else {
        let weight = (deg - 14.0) / 2.0;
        bennett * (1.0 - weight) + smart * weight
    };
    if r_arcmin <= 0.0 {
        return 0.0;
    }
    let scale = (pressure / 1010.0) * (283.0 / kelvin);
    r_arcmin * scale * ARCMIN_TO_RAD
}

const AS_GLADSTONE: f64 = 0.00029241;
const AS_EARTH_RADIUS: f64 = 6378390.0;
const AS_GRAVITY: f64 = 9.80655;
const AS_GAS_CONSTANT: f64 = 287.053;
const AS_POLYTROPIC_INDEX: f64 = 5.0;
const AS_TROPOPAUSE: f64 = 11019.0;

struct AuerStandishAtmosphere {
    rho_surface: f64,
    beta_surface: f64,
    radius_boundary: f64,
    rho_boundary: f64,
    gamma_boundary: f64,
}

impl AuerStandishAtmosphere {
    fn k_and_derivative(&self, r: f64) -> (f64, f64) {
        let (rho, drho_dr) = if r <= self.radius_boundary {
            let arg = 1.0 + self.beta_surface * (AS_EARTH_RADIUS / r - 1.0);
            if arg <= 0.0 {
                return (1.0, 0.0);
            }
            (
                self.rho_surface * arg.powf(AS_POLYTROPIC_INDEX),
                self.rho_surface
                    * AS_POLYTROPIC_INDEX
                    * arg.powf(AS_POLYTROPIC_INDEX - 1.0)
                    * (-self.beta_surface * AS_EARTH_RADIUS / (r * r)),
            )
        } else {
            let exp_arg = self.gamma_boundary
                * (AS_EARTH_RADIUS / r - AS_EARTH_RADIUS / self.radius_boundary);
            if exp_arg < -50.0 {
                return (1.0, 0.0);
            }
            let rho = self.rho_boundary * exp_arg.exp();
            (
                rho,
                rho * (-self.gamma_boundary * AS_EARTH_RADIUS / (r * r)),
            )
        };
        (1.0 + AS_GLADSTONE * rho, AS_GLADSTONE * drho_dr)
    }

    fn integrand(&self, t: f64, s_constant: f64) -> f64 {
        let sin_t = t.sin();
        if sin_t < 1e-15 {
            return 0.0;
        }
        let mut r = s_constant / sin_t;
        for _ in 0..10 {
            let (k, dkdr) = self.k_and_derivative(r);
            let f = k * r * sin_t - s_constant;
            let fp = (dkdr * r + k) * sin_t;
            if fp.abs() < 1e-30 {
                break;
            }
            let dr = -f / fp;
            r += dr;
            if dr.abs() < 1e-12 * r {
                break;
            }
        }
        let (k, dkdr) = self.k_and_derivative(r);
        let dlnk_dlnr = (dkdr * r) / k;
        let denom = 1.0 + dlnk_dlnr;
        if denom.abs() < 1e-15 {
            return 0.0;
        }
        -(dlnk_dlnr / denom)
    }
}

fn auer_standish_integral(z_app: f64, pressure: f64, temperature: f64) -> f64 {
    let t_surface = temperature + 273.15;
    let p_mm_hg = pressure * 760.0 / 1013.25;
    let rho_surface = (p_mm_hg / 760.0) * (273.15 / t_surface);
    let k_surface = 1.0 + AS_GLADSTONE * rho_surface;
    let radius_boundary = AS_EARTH_RADIUS + AS_TROPOPAUSE;
    let beta_surface = (AS_GRAVITY * AS_EARTH_RADIUS)
        / (AS_GAS_CONSTANT * t_surface * (1.0 + AS_POLYTROPIC_INDEX));
    let arg_b = 1.0 + beta_surface * (AS_EARTH_RADIUS / radius_boundary - 1.0);
    let t_boundary = t_surface * arg_b;
    let atmosphere = AuerStandishAtmosphere {
        rho_surface,
        beta_surface,
        radius_boundary,
        rho_boundary: rho_surface * arg_b.max(0.0).powf(AS_POLYTROPIC_INDEX),
        gamma_boundary: (AS_GRAVITY * AS_EARTH_RADIUS) / (AS_GAS_CONSTANT * t_boundary),
    };
    let s_constant = k_surface * AS_EARTH_RADIUS * z_app.sin();
    // Preserve the substitution and fixed 400-panel Simpson integration.
    const N: usize = 400;
    let ds = z_app.sqrt() / N as f64;
    if ds <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 0..=N {
        let s = i as f64 * ds;
        let t = z_app - s * s;
        let integrand = atmosphere.integrand(t, s_constant) * 2.0 * s;
        let weight = if i == 0 || i == N {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * integrand;
    }
    sum * ds / 3.0
}

fn auer_standish(altitude: f64, pressure: f64, temperature: f64, tolerance_rad: f64) -> f64 {
    let mut apparent = altitude + if altitude < 0.1 { 0.01 } else { 0.0 };
    for _ in 0..ITERATIONS {
        let z_app = FRAC_PI_2 - apparent;
        let z_app = if z_app > FRAC_PI_2 { FRAC_PI_2 } else { z_app };
        let correction = auer_standish_integral(z_app, pressure, temperature);
        let next = altitude + correction;
        if (next - apparent).abs() < tolerance_rad {
            return correction;
        }
        apparent = next;
    }
    apparent - altitude
}

fn sofa(altitude: f64, pressure: f64, temperature: f64, humidity: f64, wavelength: f64) -> f64 {
    let optic = wavelength <= 100.0;
    let t = temperature.clamp(-150.0, 200.0);
    let p = pressure.clamp(0.0, 10000.0);
    let r = humidity.clamp(0.0, 1.0);
    let w = wavelength.clamp(0.1, 1e6);
    let pw = if p > 0.0 {
        let ps = 10.0_f64.powf((0.7859 + 0.03477 * t) / (1.0 + 0.00412 * t))
            * (1.0 + p * (4.5e-6 + 6e-10 * t * t));
        r * ps / (1.0 - (1.0 - r) * ps / p)
    } else {
        0.0
    };
    let tk = t + 273.15;
    let gamma = if optic {
        let wlsq = w * w;
        ((77.53484e-6 + (4.39108e-7 + 3.666e-9 / wlsq) / wlsq) * p - 11.2684e-6 * pw) / tk
    } else {
        (77.6890e-6 * p - (6.3938e-6 - 0.375463 / tk) * pw) / tk
    };
    let mut beta = 4.4474e-6 * tk;
    if !optic {
        beta -= 0.0074 * pw * beta;
    }
    let a = gamma * (1.0 - beta);
    let b = -gamma * (beta - gamma / 2.0);
    let horizontal = altitude.cos();
    let up = altitude.sin();
    let rr = horizontal.max(1e-6);
    let z = up.max(0.05);
    let tz = rr / z;
    let ww = b * tz * tz;
    let delta = (a + ww) * tz / (1.0 + (a + 3.0 * ww) / (z * z));
    let cos_delta = 1.0 - delta * delta / 2.0;
    let horizontal_factor = cos_delta - delta * z / rr;
    let observed_horizontal = horizontal * horizontal_factor;
    let observed_up = cos_delta * up + delta * rr;
    observed_up.atan2(observed_horizontal) - altitude
}
