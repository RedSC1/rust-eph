//! Taiyin's instantaneous twilight visibility models. Altitudes are
//! unrefracted; visibility is a model estimate, not a sighting guarantee.

use std::f64::consts::FRAC_PI_2;

use crate::phenomena::angle_between;
use crate::{
    CatalogStar, Ephemeris, Error, GeodeticObserver, HorizontalPosition, JulianDate, StarAstrometry,
};

const SUN: i32 = 10;
const MOON: i32 = 301;
const BEL_REFERENCE_EXTINCTION: f64 = 0.25;
const BEL_MAX_SUN_ALTITUDE_DEG: f64 = -0.85;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum HeliacalModel {
    #[default]
    Belokrylov2011,
    Schaefer1993,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeliacalWeather {
    pub pressure_mbar: f64,
    pub temperature_celsius: f64,
    /// Percent, not a fraction.
    pub relative_humidity_percent: f64,
    /// Optional aerosol constraint, at least 1 km.
    pub meteorological_range_km: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum HeliacalExtinction {
    /// Belokrylov's calibrated 0.25 mag/airmass. Not applicable to Schaefer.
    #[default]
    Reference,
    /// A supplied positive zenith extinction in magnitudes per airmass.
    Measured(f64),
    /// Use Schaefer 2000 with supplied weather. No implicit standard atmosphere.
    Weather(HeliacalWeather),
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HeliacalOptions {
    pub model: HeliacalModel,
    pub extinction: HeliacalExtinction,
    /// Measured target-direction background in nanoLamberts. For Schaefer it
    /// replaces the computed total sky brightness, including moonlight.
    pub sky_brightness_nanolambert: Option<f64>,
    /// Dark zenith background for Schaefer (180 nL when not supplied).
    pub night_sky_brightness_nanolambert: Option<f64>,
    /// Add Krisciunas–Schaefer moonlight with the Schaefer profile.
    pub include_moonlight: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HeliacalTarget {
    /// Explicit NAIF ID. If magnitude is omitted, the built-in photometry
    /// covers the major planets and Pluto. The ephemeris is still queried
    /// for the exact ID; no center/barycenter replacement is made.
    Body { id: i32, magnitude: Option<f64> },
    /// ICRF astrometry and extra-atmospheric visual magnitude.
    Star {
        astrometry: StarAstrometry,
        magnitude: f64,
    },
}

impl HeliacalTarget {
    pub fn catalog_star(star: CatalogStar<'_>) -> Result<Self, Error> {
        let magnitude = star
            .magnitude
            .map(f64::from)
            .filter(|m| m.is_finite())
            .ok_or(Error::MissingVisualMagnitude)?;
        Ok(Self::Star {
            astrometry: star.astrometry,
            magnitude,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeliacalVisibility {
    pub model: HeliacalModel,
    pub visible: bool,
    pub target_magnitude: f64,
    pub limiting_magnitude: f64,
    /// Limiting minus target magnitude; the profile can also impose a horizon
    /// or twilight gate, so a positive margin alone is not a visibility flag.
    pub visibility_margin_magnitude: f64,
    pub target_altitude_rad: f64,
    pub sun_altitude_rad: f64,
    pub target_sun_separation_rad: f64,
    pub airmass: f64,
    pub extinction_mag_per_airmass: f64,
    pub extinction_mag: f64,
    /// Belokrylov only.
    pub required_sun_altitude_rad: Option<f64>,
    /// Belokrylov only: required minus actual solar altitude.
    pub solar_depression_margin_rad: Option<f64>,
    /// Schaefer only; includes the Moon when enabled and no direct measurement
    /// was supplied.
    pub sky_brightness_nanolambert: Option<f64>,
    /// Schaefer only; zero when disabled, below the horizon or already measured.
    pub moonlight_brightness_nanolambert: Option<f64>,
    /// Schaefer only: visual detection threshold in foot-candles.
    pub threshold_illuminance_footcandles: Option<f64>,
    /// Schaefer only: attenuated target illuminance in foot-candles.
    pub target_illuminance_footcandles: Option<f64>,
}

#[derive(Clone, Copy)]
struct Sight {
    alt: f64,
    az: f64,
}

impl From<HorizontalPosition> for Sight {
    fn from(p: HorizontalPosition) -> Self {
        Self {
            alt: p.altitude_rad,
            az: p.azimuth_rad.unwrap_or(0.0),
        }
    }
}

fn separation(a: Sight, b: Sight) -> f64 {
    (a.alt.sin() * b.alt.sin() + a.alt.cos() * b.alt.cos() * (a.az - b.az).cos())
        .clamp(-1.0, 1.0)
        .acos()
}

fn airmass(alt: f64) -> f64 {
    let z = (FRAC_PI_2 - alt).clamp(0.0, FRAC_PI_2).cos();
    1.0 / (z + 0.025 * (-11.0 * z).exp())
}

fn extinction_from_weather(
    w: HeliacalWeather,
    observer: GeodeticObserver,
    sun: Sight,
    sun_ra: f64,
) -> Result<f64, Error> {
    let humidity = w.relative_humidity_percent / 100.0;
    if !w.pressure_mbar.is_finite()
        || w.pressure_mbar <= 0.0
        || !w.temperature_celsius.is_finite()
        || !(0.0..=1.0).contains(&humidity)
        || w.meteorological_range_km
            .is_some_and(|r| !r.is_finite() || r < 1.0)
        || (w.meteorological_range_km.is_none() && humidity == 0.0)
    {
        return Err(Error::InvalidHeliacalOptions);
    }
    let h = observer.height_m;
    let latitude = observer.latitude_rad;
    let twilight = (-sun.alt.to_degrees() - 12.0).clamp(0.0, 6.0);
    let wavelength = 0.55 - 0.04 * twilight / 6.0;
    let rayleigh = 0.1066 * (w.pressure_mbar / 1013.25) * (wavelength / 0.55).powf(-4.0);
    let water =
        0.031 * 0.94 * humidity * (w.temperature_celsius / 15.0).exp() * (-h / 3000.0).exp();
    let ozone = 0.031 * (3.0 + 0.4 * (latitude * sun_ra.cos() - (3.0 * latitude).cos())) / 3.0
        * (100.0 - 11.6 * twilight)
        / 100.0;
    let aerosol = if let Some(range) = w.meteorological_range_km {
        const OPTICAL_DEPTH: f64 = 0.921034037197618;
        let beta = (3.912 / range - (water / 3000.0 + rayleigh / 8515.0) * 1000.0 * OPTICAL_DEPTH)
            .max(0.0);
        beta * 3745.0 / 1000.0 / OPTICAL_DEPTH
    } else {
        let sign = if latitude < 0.0 { -1.0 } else { 1.0 };
        0.1 * (-h / 3745.0).exp()
            * (1.0 - 0.32 / humidity.ln()).powf(1.33)
            * (1.0 + 0.33 * sign * sun_ra.sin())
            * (wavelength / 0.55).powf(-1.3)
    };
    Ok(rayleigh + water + ozone + aerosol)
}

fn positive(value: f64) -> Result<f64, Error> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(Error::InvalidHeliacalOptions)
    }
}

fn transmission(extinction: f64, mass: f64) -> f64 {
    10.0_f64.powf(-0.4 * extinction * mass)
}

fn scattering(sep_deg: f64) -> (f64, f64) {
    let c = sep_deg.to_radians().cos();
    let rayleigh = 10.0_f64.powf(5.36) * (1.06 + c * c);
    let mie = 10.0_f64.powf(6.15 - sep_deg / 40.0);
    (rayleigh, mie)
}

fn scattering_airmass(alt: f64) -> f64 {
    let s = (FRAC_PI_2 - alt).clamp(0.0, FRAC_PI_2).sin();
    1.0 / (1.0 - 0.96 * s * s).sqrt()
}

fn model_moonlight(target: Sight, moon: Sight, phase: f64, k: f64) -> f64 {
    if moon.alt <= 0.0 {
        return 0.0;
    }
    let se = separation(target, moon).to_degrees().max(0.1);
    let (rayleigh, mie) = scattering(se);
    let mie = if se < 10.0 { 6.2e7 / (se * se) } else { mie };
    let a = phase.to_degrees().abs().clamp(0.0, 180.0);
    let illuminance = 10.0_f64.powf(-0.4 * (3.84 + 0.026 * a + 4.0e-9 * a.powi(4)));
    (rayleigh + mie)
        * illuminance
        * transmission(k, scattering_airmass(moon.alt))
        * (1.0 - transmission(k, scattering_airmass(target.alt)))
}

fn model_sky(target: Sight, sun: Sight, elongation: f64, k: f64, night: f64) -> f64 {
    const SOLAR_MAG: f64 = -26.74;
    const ZERO_MAG_REF: f64 = -11.05;
    let target_tr = transmission(k, airmass(target.alt));
    let sun_tr = transmission(k, airmass(sun.alt));
    let z = (90.0 - target.alt.to_degrees()).clamp(0.0, 90.0);
    let sun_alt = sun.alt.to_degrees();
    let zs = (90.0 - sun_alt).clamp(0.0, 180.0);
    let se = elongation.to_degrees().max(0.1);
    let (rayleigh, mie) = scattering(se);
    let daylight = 10.0_f64.powf(-0.4 * (SOLAR_MAG - ZERO_MAG_REF + 43.27))
        * (1.0 - target_tr)
        * ((6.2e7 / (se * se) + mie + rayleigh) * sun_tr + 440000.0 * (1.0 - sun_tr));
    let twilight = 10.0_f64.powf(-0.4 * (SOLAR_MAG - ZERO_MAG_REF - 57.5 + zs - z / (360.0 * k)))
        * (1.0 - target_tr)
        * 100.0
        / se;
    let sky = if sun_alt < -3.0 {
        twilight
    } else if sun_alt > 4.0 {
        daylight
    } else {
        daylight.min(twilight)
    };
    let s = z.to_radians().sin();
    sky / 1.02e-15 + night * (0.4 + 0.6 / (1.0 - 0.96 * s * s).sqrt()) * target_tr
}

fn visibility(
    options: HeliacalOptions,
    magnitude: f64,
    target: Sight,
    sun: Sight,
    moon: Option<(Sight, f64)>,
    k: f64,
) -> Result<HeliacalVisibility, Error> {
    let elongation = separation(target, sun);
    let mass = airmass(target.alt);
    let (visible, limiting, extinction, required, solar_margin, sky, moonlight, light) =
        match options.model {
            HeliacalModel::Belokrylov2011 => {
                let extinction = k * (mass - 1.0) + (k - BEL_REFERENCE_EXTINCTION);
                let attenuated = magnitude + extinction;
                let base = if attenuated <= 4.2 {
                    -2.47 - 1.23 * attenuated
                } else {
                    15.62 - 6.61 * attenuated
                };
                let se = elongation.to_degrees();
                let proximity = if se < 58.0 {
                    -0.0338 * (58.0 - se)
                } else {
                    0.0
                };
                let required = (base + proximity).min(BEL_MAX_SUN_ALTITUDE_DEG);
                let sun_alt = sun.alt.to_degrees();
                let actual = sun_alt - proximity;
                let limiting = if actual >= -7.70 {
                    (-2.47 - actual) / 1.23
                } else {
                    (15.62 - actual) / 6.61
                };
                let margin = (required - sun_alt).to_radians();
                (
                    target.alt > 0.0 && sun_alt <= BEL_MAX_SUN_ALTITUDE_DEG && margin >= 0.0,
                    limiting - extinction,
                    extinction,
                    Some(required.to_radians()),
                    Some(margin),
                    None,
                    None,
                    None,
                )
            }
            HeliacalModel::Schaefer1993 => {
                let moonlight = moon.map_or(0.0, |(m, phase)| model_moonlight(target, m, phase, k));
                if !moonlight.is_finite() || moonlight < 0.0 {
                    return Err(Error::InvalidHeliacalOptions);
                }
                let sky = options.sky_brightness_nanolambert.unwrap_or_else(|| {
                    model_sky(
                        target,
                        sun,
                        elongation,
                        k,
                        options.night_sky_brightness_nanolambert.unwrap_or(180.0),
                    )
                }) + moonlight;
                let (c, scale) = if sky < 1479.1 {
                    (1.5848931924611e-10, 0.012589254117942)
                } else {
                    (4.4668359215096e-9, 1.2589254117942e-6)
                };
                let threshold = positive(c * (1.0 + (scale * positive(sky)?).sqrt()).powi(2))?;
                let extinction = k * mass;
                let target_light =
                    positive(10.0_f64.powf(-0.4 * (magnitude + 16.57 + extinction)))?;
                let limiting = -16.57 - 2.5 * threshold.log10() - extinction;
                (
                    target.alt > 0.0 && limiting - magnitude >= 0.0,
                    limiting,
                    extinction,
                    None,
                    None,
                    Some(sky),
                    Some(moonlight),
                    Some((threshold, target_light)),
                )
            }
        };
    let margin = limiting - magnitude;
    if ![limiting, extinction, margin]
        .into_iter()
        .all(f64::is_finite)
    {
        return Err(Error::InvalidHeliacalOptions);
    }
    Ok(HeliacalVisibility {
        model: options.model,
        visible,
        target_magnitude: magnitude,
        limiting_magnitude: limiting,
        visibility_margin_magnitude: margin,
        target_altitude_rad: target.alt,
        sun_altitude_rad: sun.alt,
        target_sun_separation_rad: elongation,
        airmass: mass,
        extinction_mag_per_airmass: k,
        extinction_mag: extinction,
        required_sun_altitude_rad: required,
        solar_depression_margin_rad: solar_margin,
        sky_brightness_nanolambert: sky,
        moonlight_brightness_nanolambert: moonlight,
        threshold_illuminance_footcandles: light.map(|(threshold, _)| threshold),
        target_illuminance_footcandles: light.map(|(_, target)| target),
    })
}

fn phase_angle(body: [f64; 3], sun: [f64; 3]) -> Result<f64, Error> {
    angle_between(body, std::array::from_fn(|i| body[i] - sun[i]))
}

impl Ephemeris {
    /// Estimate naked-eye visibility for one UT1 epoch and WGS84 observing
    /// site. No event search, refraction, horizon terrain or source fallback.
    pub fn heliacal_visibility_ut1(
        &mut self,
        target: HeliacalTarget,
        ut1: JulianDate,
        observer: GeodeticObserver,
        options: HeliacalOptions,
    ) -> Result<HeliacalVisibility, Error> {
        observer.validate()?;
        for sky in [
            options.sky_brightness_nanolambert,
            options.night_sky_brightness_nanolambert,
        ]
        .into_iter()
        .flatten()
        {
            positive(sky)?;
        }
        let use_moon = options.include_moonlight && options.sky_brightness_nanolambert.is_none();
        if use_moon && options.model == HeliacalModel::Belokrylov2011 {
            return Err(Error::UnsupportedHeliacalMoonlight);
        }
        let tt = self.ut1_to_tt(ut1)?;
        let sun = self.horizon_geometry_at(SUN, ut1, tt, observer)?;
        let [sx, sy, _] = sun.target_equator;
        let sun_ra = sy.atan2(sx);
        let sun = Sight::from(sun.position);
        let k = match (options.model, options.extinction) {
            (_, HeliacalExtinction::Measured(k)) => positive(k)?,
            (HeliacalModel::Belokrylov2011, HeliacalExtinction::Reference) => {
                BEL_REFERENCE_EXTINCTION
            }
            (HeliacalModel::Schaefer1993, HeliacalExtinction::Weather(w)) => {
                positive(extinction_from_weather(w, observer, sun, sun_ra)?)?
            }
            _ => return Err(Error::InvalidHeliacalOptions),
        };
        let (horizontal, magnitude) = match target {
            HeliacalTarget::Body { id, magnitude } => {
                if matches!(id, 0 | SUN | MOON | 399) {
                    return Err(Error::InvalidEventBodies);
                }
                let magnitude = if let Some(m) = magnitude {
                    m
                } else {
                    self.apparent_magnitude_ut1(id, ut1).map_err(|err| {
                        if matches!(err, Error::UnsupportedMagnitudeTarget(_)) {
                            Error::MissingVisualMagnitude
                        } else {
                            err
                        }
                    })?
                };
                (self.horizontal_at(id, ut1, tt, observer)?, magnitude)
            }
            HeliacalTarget::Star {
                astrometry,
                magnitude,
            } => (
                self.star_horizontal_at(astrometry, ut1, tt, observer)?,
                magnitude,
            ),
        };
        if !magnitude.is_finite() {
            return Err(Error::MissingVisualMagnitude);
        }
        let moon = if use_moon {
            let horizon = self.horizontal_at(MOON, ut1, tt, observer)?;
            let position = self.apparent_tt(MOON, tt)?.position_km;
            let sun_position = self.apparent_tt(SUN, tt)?.position_km;
            Some((Sight::from(horizon), phase_angle(position, sun_position)?))
        } else {
            None
        };
        visibility(options, magnitude, horizontal.into(), sun, moon, k)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sight(deg: f64) -> Sight {
        Sight {
            alt: deg.to_radians(),
            az: 1.5,
        }
    }

    #[test]
    fn belokrylov_respects_horizon_and_solar_altitude_gates() {
        let evaluate = |target, sun| {
            visibility(
                HeliacalOptions::default(),
                -4.5,
                sight(target),
                sight(sun),
                None,
                0.25,
            )
            .unwrap()
        };
        assert!(evaluate(10.0, -9.0).visible);
        assert!(!evaluate(0.0, -9.0).visible);
        assert!(!evaluate(40.0, -0.8).visible);
        assert_eq!(
            evaluate(40.0, -0.85).required_sun_altitude_rad,
            Some((-0.85_f64).to_radians())
        );
    }

    #[test]
    fn schaefer_moonlight_increases_background_and_lowers_visibility() {
        let options = HeliacalOptions {
            model: HeliacalModel::Schaefer1993,
            ..Default::default()
        };
        let target = sight(35.0);
        let sun = sight(-16.0);
        let dark = visibility(options, 0.0, target, sun, None, 0.22).unwrap();
        let bright = visibility(options, 0.0, target, sun, Some((sight(40.0), 0.0)), 0.22).unwrap();
        assert!(
            bright.sky_brightness_nanolambert.unwrap() > dark.sky_brightness_nanolambert.unwrap()
        );
        assert!(bright.limiting_magnitude < dark.limiting_magnitude);
        assert_eq!(bright.required_sun_altitude_rad, None);
    }
}
