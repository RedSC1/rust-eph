//! Tropical house geometry adapted from Taiyin's validated house systems.

mod cusps;
mod custom;
mod position;

pub use custom::{register_house_system, CustomHouseChart, CustomHouseInput, CustomHouseSystem};

use std::f64::consts::{FRAC_PI_2, FRAC_PI_6, PI, TAU};

use crate::{Ephemeris, Error, JulianDate};

const SMALL: f64 = 1e-14;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HouseSystem {
    WholeSign,
    Equal,
    Porphyry,
    Placidus,
    Koch,
    Regiomontanus,
    Campanus,
    Alcabitius,
    PolichPage,
    Morinus,
    EqualMc,
    Vehlow,
    Sripati,
    Meridian,
}

impl HouseSystem {
    /// Whether `HouseGeometry::geometric_position` implements this system.
    pub fn supports_geometric_position(self) -> bool {
        use HouseSystem::*;
        matches!(
            self,
            Placidus
                | Koch
                | Regiomontanus
                | Campanus
                | Alcabitius
                | PolichPage
                | Morinus
                | Meridian
        )
    }
}

/// One-based house number and the fraction from that house toward the next.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HousePosition {
    pub house: u8,
    pub fraction: f64,
}

impl HousePosition {
    pub fn continuous(self) -> f64 {
        f64::from(self.house) + self.fraction
    }
}

/// Twelve tropical cusp longitudes and selected chart angles, all in radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HouseChart {
    pub system: HouseSystem,
    /// Index 0 is cusp 1, index 9 is cusp 10 (not necessarily the MC).
    pub cusps_rad: [f64; 12],
    pub ascendant_rad: f64,
    pub midheaven_rad: f64,
    pub vertex_rad: f64,
    pub east_point_rad: f64,
    pub geometry: HouseGeometry,
}

/// Angular derivatives in radians per day of the input time scale.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HouseRates {
    pub cusps_rad_per_day: [f64; 12],
    pub armc_rad_per_day: f64,
    pub ascendant_rad_per_day: f64,
    pub midheaven_rad_per_day: f64,
    pub vertex_rad_per_day: f64,
    pub east_point_rad_per_day: f64,
}

pub(crate) fn house_rates(
    time: JulianDate,
    system: HouseSystem,
    moving_zero: bool,
    mut sample: impl FnMut(JulianDate) -> Result<([f64; 12], [f64; 5]), Error>,
) -> Option<HouseRates> {
    let (before, axes_before) = sample(time.add_seconds(-1.0).ok()?).ok()?;
    let (after, axes_after) = sample(time.add_seconds(1.0).ok()?).ok()?;
    let delta: [f64; 12] = std::array::from_fn(|i| signed(after[i] - before[i]));
    let limit = if moving_zero { 15_f64.to_radians() } else { 1e-12 };
    if system == HouseSystem::WholeSign && delta.iter().any(|x| x.abs() > limit) {
        return None;
    }
    let [armc, asc, mc, vertex, east]: [f64; 5] =
        std::array::from_fn(|i| signed(axes_after[i] - axes_before[i]) * 43200.0);
    Some(HouseRates {
        cusps_rad_per_day: delta.map(|x| x * 43200.0),
        armc_rad_per_day: armc,
        ascendant_rad_per_day: asc,
        midheaven_rad_per_day: mc,
        vertex_rad_per_day: vertex,
        east_point_rad_per_day: east,
    })
}

impl HouseChart {
    fn rate_sample(self) -> ([f64; 12], [f64; 5]) {
        (
            self.cusps_rad,
            [
                self.geometry.armc_rad(), self.ascendant_rad, self.midheaven_rad,
                self.vertex_rad, self.east_point_rad,
            ],
        )
    }
}

/// Local apparent sidereal angle (ARMC), geographic latitude, and true
/// obliquity. Independent of any chosen house system; all angles are radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HouseGeometry {
    armc: f64,
    phi: f64,
    eps: f64,
}

impl HouseGeometry {
    pub fn from_armc(
        armc_rad: f64,
        latitude_rad: f64,
        true_obliquity_rad: f64,
    ) -> Result<Self, Error> {
        if !armc_rad.is_finite()
            || !latitude_rad.is_finite()
            || latitude_rad.abs() >= FRAC_PI_2
            || !true_obliquity_rad.is_finite()
            || true_obliquity_rad <= 0.0
            || true_obliquity_rad >= FRAC_PI_2
        {
            return Err(Error::InvalidHouseInput);
        }
        Ok(Self {
            armc: unsigned(armc_rad),
            phi: latitude_rad,
            eps: true_obliquity_rad,
        })
    }

    pub fn armc_rad(self) -> f64 {
        self.armc
    }
    pub fn latitude_rad(self) -> f64 {
        self.phi
    }
    pub fn true_obliquity_rad(self) -> f64 {
        self.eps
    }

    /// Calculates just the requested house system, or returns an error.
    pub fn houses(self, system: HouseSystem) -> Result<HouseChart, Error> {
        let (asc, mc) = self.axes().ok_or(Error::UndefinedHouse(system))?;
        let cusps_rad =
            cusps::calculate(self, system, asc, mc).ok_or(Error::UndefinedHouse(system))?;
        let (vertex, east_point) = self.auxiliary_axes(mc).ok_or(Error::UndefinedHouse(system))?;
        Ok(HouseChart {
            system,
            cusps_rad,
            ascendant_rad: asc,
            midheaven_rad: mc,
            vertex_rad: vertex,
            east_point_rad: east_point,
            geometry: self,
        })
    }

    /// Latitude-aware placement in the requested system's own geometry.
    /// Supply tropical longitude and latitude on the true ecliptic of date.
    /// Morinus instead uses longitude on its equatorial grid, ignoring latitude.
    pub fn geometric_position(
        self,
        system: HouseSystem,
        longitude_rad: f64,
        latitude_rad: f64,
    ) -> Result<HousePosition, Error> {
        self.geometric_position_with_options(
            system,
            longitude_rad,
            latitude_rad,
            HousePositionOptions::default(),
        )
        .map(|result| result.position)
    }

    /// Allows the Koch horizon-tangency limit only when explicitly requested.
    /// Undefined geometry still returns an error; no house system is substituted.
    pub fn geometric_position_with_options(
        self,
        system: HouseSystem,
        longitude_rad: f64,
        latitude_rad: f64,
        options: HousePositionOptions,
    ) -> Result<GeometricHousePosition, Error> {
        if !longitude_rad.is_finite() || !(-FRAC_PI_2..=FRAC_PI_2).contains(&latitude_rad) {
            return Err(Error::InvalidHouseInput);
        }
        if !system.supports_geometric_position() {
            return Err(Error::UnsupportedGeometricHouse(system));
        }
        position::geometric(self, system, longitude_rad, latitude_rad, options)
            .ok_or(Error::UndefinedHouse(system))
    }

    fn above_polar_circle(self) -> bool {
        self.phi.abs() >= FRAC_PI_2 - self.eps
    }

    fn axes(self) -> Option<(f64, f64)> {
        let mut asc = ascendant(self.armc, self.eps, self.phi)?;
        let mc = midheaven(self.armc, self.eps);
        if signed(asc - mc) < 0.0 {
            asc = unsigned(asc + PI);
        }
        Some((asc, mc))
    }

    fn auxiliary_axes(self, mc: f64) -> Option<(f64, f64)> {
        let pole = (if self.phi >= 0.0 { FRAC_PI_2 } else { -FRAC_PI_2 }) - self.phi;
        let mut vertex = intersection(self.armc - FRAC_PI_2, pole, self.eps);
        if !vertex.is_finite() {
            return None;
        }
        if self.phi.abs() <= self.eps && signed(vertex - mc) > 0.0 {
            vertex = unsigned(vertex + PI);
        }
        Some((vertex, ascendant(self.armc, self.eps, 0.0)?))
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HousePositionOptions {
    pub allow_koch_approximation: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GeometricHousePosition {
    pub position: HousePosition,
    pub used_koch_approximation: bool,
}

impl Ephemeris {
    /// Derives the local geometry using UT1 for Earth rotation and the
    /// instance's Delta-T preset for TT. Longitude is east-positive, in radians.
    /// Does not read planetary positions from the SPK.
    pub fn house_geometry_ut1(
        &mut self,
        ut1: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
    ) -> Result<HouseGeometry, Error> {
        let tt = self.ut1_to_tt(ut1)?;
        self.house_geometry_at(ut1, tt, longitude_rad, latitude_rad)
    }

    /// Same geometry with a TT input. Derives UT1 from the instance preset.
    pub fn house_geometry_tt(
        &mut self,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
    ) -> Result<HouseGeometry, Error> {
        let ut1 = self.tt_to_ut1(tt)?;
        self.house_geometry_at(ut1, tt, longitude_rad, latitude_rad)
    }

    pub fn houses_ut1(
        &mut self,
        ut1: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
    ) -> Result<HouseChart, Error> {
        self.house_geometry_ut1(ut1, longitude_rad, latitude_rad)?
            .houses(system)
    }

    pub fn houses_tt(
        &mut self,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
    ) -> Result<HouseChart, Error> {
        self.house_geometry_tt(tt, longitude_rad, latitude_rad)?
            .houses(system)
    }

    /// Chart and optional centered ±1 s rates, in radians per TT day.
    /// Whole-sign discontinuities or unavailable side samples keep the
    /// chart valid but return no rates.
    pub fn houses_tt_with_rates(
        &mut self,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
    ) -> Result<(HouseChart, Option<HouseRates>), Error> {
        let mut sample = |t| self.houses_tt(t, longitude_rad, latitude_rad, system);
        let chart = sample(tt)?;
        let rates = house_rates(tt, system, false, |t| sample(t).map(HouseChart::rate_sample));
        Ok((chart, rates))
    }

    /// Same as [Self::houses_tt_with_rates], with rates per UT1 day.
    pub fn houses_ut1_with_rates(
        &mut self,
        ut1: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
    ) -> Result<(HouseChart, Option<HouseRates>), Error> {
        let mut sample = |t| self.houses_ut1(t, longitude_rad, latitude_rad, system);
        let chart = sample(ut1)?;
        let rates = house_rates(ut1, system, false, |t| sample(t).map(HouseChart::rate_sample));
        Ok((chart, rates))
    }

    pub(crate) fn house_geometry_at(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        lon: f64,
        lat: f64,
    ) -> Result<HouseGeometry, Error> {
        if !lon.is_finite() {
            return Err(Error::InvalidHouseInput);
        }
        let (gast, eps) = self.of_date_rotations(tt).house_angles(ut1);
        HouseGeometry::from_armc(gast + signed(lon), lat, eps)
    }
}

pub(crate) fn unsigned(x: f64) -> f64 {
    wrap(x, TAU)
}
fn signed(x: f64) -> f64 {
    unsigned(x + PI) - PI
}

fn wrap(x: f64, modulus: f64) -> f64 {
    let r = x.rem_euclid(modulus);
    if r == modulus {
        0.0
    } else {
        r
    }
}

fn intersection(ra: f64, pole: f64, eps: f64) -> f64 {
    let (sin_ra, cos_ra) = ra.sin_cos();
    let x = eps.cos() * cos_ra - eps.sin() * pole.tan();
    // Coincident planes don't single out a longitude. Leave the failure for
    // the requested chart instead of treating atan2(0, 0) as a valid cusp.
    if sin_ra.hypot(x) <= SMALL {
        f64::NAN
    } else {
        unsigned(sin_ra.atan2(x))
    }
}

fn ascendant(armc: f64, eps: f64, phi: f64) -> Option<f64> {
    let x = -(eps.sin() * phi.tan() + eps.cos() * armc.sin());
    let y = armc.cos();
    // At the coincident horizon/ecliptic, there is no unique ascendant.
    (x.hypot(y) > SMALL).then(|| unsigned(y.atan2(x)))
}

fn midheaven(armc: f64, eps: f64) -> f64 {
    unsigned(armc.sin().atan2(armc.cos() * eps.cos()))
}

fn semidiurnal(cosine: f64) -> Option<f64> {
    // A tangent or circumpolar arc does not have two distinct crossings.
    (cosine.abs() < 1.0 - SMALL).then(|| cosine.acos())
}

fn ascendant_arc(asc: f64, eps: f64, phi: f64) -> Option<f64> {
    semidiurnal(-phi.tan() * (asc.sin() * eps.sin()).clamp(-1.0, 1.0).asin().tan())
}
