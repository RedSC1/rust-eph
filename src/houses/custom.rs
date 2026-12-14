//! Named cusp callbacks, separate from the built-in house systems.

use std::collections::{hash_map::Entry, HashMap};
use std::sync::{Arc, OnceLock, RwLock};

use super::{position, HouseGeometry, HousePosition};
use crate::{Ephemeris, Error, JulianDate};

/// Inputs available to a custom tropical house system. All angles are radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CustomHouseInput {
    pub geometry: HouseGeometry,
    pub ascendant_rad: f64,
    pub midheaven_rad: f64,
}

type CuspFn = dyn Fn(CustomHouseInput) -> Option<[f64; 12]> + Send + Sync;

/// A registered custom house system. Keep the handle to evaluate a chart
/// without consulting the registry on each call.
#[derive(Clone)]
pub struct CustomHouseSystem {
    name: Arc<str>,
    cusps: Arc<CuspFn>,
}

impl std::fmt::Debug for CustomHouseSystem {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CustomHouseSystem")
            .field("name", &self.name)
            .finish_non_exhaustive()
    }
}

type Registry = RwLock<HashMap<Arc<str>, CustomHouseSystem>>;

fn registry() -> &'static Registry {
    static REGISTRY: OnceLock<Registry> = OnceLock::new();
    REGISTRY.get_or_init(Registry::default)
}

/// Register a case-sensitive name for a cusp function. Names are unique
/// among custom systems; built-in enum values cannot be replaced.
///
/// Return twelve finite tropical cusp longitudes in radians (house 1 first)
/// or `None` where the system is undefined. There is no fallback. Callbacks
/// are retained for the life of the process and may run concurrently.
pub fn register_house_system(
    name: &str,
    cusps: impl Fn(CustomHouseInput) -> Option<[f64; 12]> + Send + Sync + 'static,
) -> Result<CustomHouseSystem, Error> {
    if name.is_empty() || name.trim() != name {
        return Err(Error::InvalidHouseSystemName);
    }
    let model = CustomHouseSystem {
        name: Arc::from(name),
        cusps: Arc::new(cusps),
    };
    let mut table = registry()
        .write()
        .map_err(|_| Error::HouseRegistryUnavailable)?;
    match table.entry(Arc::clone(&model.name)) {
        Entry::Occupied(_) => Err(Error::HouseSystemAlreadyRegistered(name.to_owned())),
        Entry::Vacant(entry) => {
            entry.insert(model.clone());
            Ok(model)
        }
    }
}

impl CustomHouseSystem {
    /// Resolve a registered name. No lock is held when the callback runs.
    pub fn from_name(name: &str) -> Result<Self, Error> {
        registry()
            .read()
            .map_err(|_| Error::HouseRegistryUnavailable)?
            .get(name)
            .cloned()
            .ok_or_else(|| Error::UnknownHouseSystem(name.to_owned()))
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// Evaluate a tropical chart, without automatic fallback or registry lookup.
    pub fn houses(&self, geometry: HouseGeometry) -> Result<CustomHouseChart, Error> {
        let undefined = || Error::UndefinedCustomHouse(Arc::clone(&self.name));
        let (ascendant_rad, midheaven_rad) = geometry.axes().ok_or_else(undefined)?;
        let (vertex_rad, east_point_rad) = geometry
            .auxiliary_axes(midheaven_rad)
            .ok_or_else(undefined)?;
        let cusps_rad = (self.cusps)(CustomHouseInput {
            geometry,
            ascendant_rad,
            midheaven_rad,
        })
        .ok_or_else(undefined)?;
        if cusps_rad.iter().any(|value| !value.is_finite()) {
            return Err(Error::InvalidCustomHouseCusps(Arc::clone(&self.name)));
        }
        Ok(CustomHouseChart {
            system_name: Arc::clone(&self.name),
            cusps_rad,
            ascendant_rad,
            midheaven_rad,
            vertex_rad,
            east_point_rad,
            geometry,
        })
    }
}

/// Tropical cusps returned by a named callback and the standard chart angles.
#[derive(Clone, Debug, PartialEq)]
pub struct CustomHouseChart {
    pub system_name: Arc<str>,
    pub cusps_rad: [f64; 12],
    pub ascendant_rad: f64,
    pub midheaven_rad: f64,
    pub vertex_rad: f64,
    pub east_point_rad: f64,
    pub geometry: HouseGeometry,
}

impl CustomHouseChart {
    /// Interpolate along the ecliptic between adjacent cusps. The callback
    /// does not define a latitude-aware geometric placement. Cusps must
    /// make exactly one ordered revolution for this operation.
    pub fn position_from_longitude(&self, longitude_rad: f64) -> Result<HousePosition, Error> {
        if !longitude_rad.is_finite() {
            return Err(Error::InvalidHouseInput);
        }
        position::position_from_cusps(&self.cusps_rad, longitude_rad)
            .ok_or_else(|| Error::InvalidCustomHouseCusps(Arc::clone(&self.system_name)))
    }
}

impl HouseGeometry {
    /// Evaluate the named custom system, never a built-in as a substitute.
    pub fn custom_houses(self, name: &str) -> Result<CustomHouseChart, Error> {
        CustomHouseSystem::from_name(name)?.houses(self)
    }
}

impl Ephemeris {
    /// Calculate the named tropical house system at TT. Geographic
    /// longitude is east-positive; longitude and latitude are in radians.
    pub fn custom_houses_tt(
        &mut self,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        name: &str,
    ) -> Result<CustomHouseChart, Error> {
        self.house_geometry_tt(tt, longitude_rad, latitude_rad)?
            .custom_houses(name)
    }

    /// Same as [Self::custom_houses_tt], starting from UT1.
    pub fn custom_houses_ut1(
        &mut self,
        ut1: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        name: &str,
    ) -> Result<CustomHouseChart, Error> {
        self.house_geometry_ut1(ut1, longitude_rad, latitude_rad)?
            .custom_houses(name)
    }
}
