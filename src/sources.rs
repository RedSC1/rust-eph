//! Named ephemeris groups. Registration builds immutable snapshots; numerical
//! queries resolve only inside the selected group.

mod package;
#[cfg(test)]
mod tests;
pub(crate) use package::SelectionCache;
use package::{Package, SpkDirectory};

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::{Arc, OnceLock, RwLock};

use crate::file_store::Access;
use crate::time::TidalOverride;
use crate::{
    opm2, semi_analytic, spk, EopTable, Ephemeris, Epoch, Error, JplRelease, JulianDate,
    KeplerFile, LeapSeconds, NutationModel, PrecessionModel, SmallBodyCatalog, Source,
    StarAstrometry, StarCatalog, State,
};

const EARTH_MOON_MASS_RATIO: f64 = 81.300_568_221_497_22;

/// Reader to use for an explicitly mounted file or directory.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FileType {
    Opm2,
    Spk,
    Tsc1,
    Tsf1,
    Tke1,
    Tkc1,
}

impl FileType {
    pub fn default_id(self) -> &'static str {
        match self {
            Self::Opm2 => "opm2",
            Self::Spk => "spk",
            Self::Tsc1 => "tsc1",
            Self::Tsf1 => "tsf1",
            Self::Tke1 => "tke1",
            Self::Tkc1 => "tkc1",
        }
    }
}

/// Files with the same ID participate in one source group.
#[derive(Clone, Copy, Debug, Default)]
pub struct LoadOptions<'a> {
    pub id: Option<&'a str>,
}

/// Per-instance settings. None of these change when selecting a source.
#[derive(Clone, Default)]
pub struct EphemerisOptions {
    pub precession_model: PrecessionModel,
    pub nutation_model: NutationModel,
    pub leap_seconds: Option<Arc<LeapSeconds>>,
    pub eop: Option<Arc<EopTable>>,
    /// UTC estimation remains opt-in. It is separate from source selection.
    pub allow_utc_out_of_range_estimate: bool,
}

type ComponentFn = dyn Fn(JulianDate) -> Result<[f64; 3], Error> + Send + Sync;

struct Orbit {
    target: i32,
    center: i32,
    start: JulianDate,
    end: JulianDate,
    position: Box<ComponentFn>,
    velocity: Box<ComponentFn>,
}

#[derive(Clone)]
enum Mount {
    Package(Arc<Package>),
    Opm(Arc<opm2::File>),
    SpkDirectory(Arc<SpkDirectory>),
    Spk(Arc<spk::Kernel>),
    Orbit(Arc<Orbit>),
    Kepler(Arc<KeplerFile>),
    KeplerCatalog(Arc<SmallBodyCatalog>),
    SemiAnalytic,
}

#[derive(Clone, Default)]
pub(crate) struct Group {
    id: String,
    mounts: Vec<Mount>,
    stars: Option<Arc<StarCatalog>>,
    tidal_acceleration: Option<f64>,
}

impl Group {
    pub(super) fn has_custom_orbits(&self) -> bool {
        self.mounts
            .iter()
            .any(|mount| matches!(mount, Mount::Orbit(_)))
    }

    pub(super) fn tidal_acceleration(&self) -> Option<f64> {
        self.tidal_acceleration
    }
}

impl Ephemeris {
    pub(crate) fn can_fit_eclipse_track(&self) -> bool {
        let Source::Named(group) = &self.source else {
            return true;
        };
        // An override of any of the apparent Sun/Moon legs may be arbitrary,
        // so do not substitute a fitted orbit for the caller's evaluator.
        !group.mounts.iter().any(|mount| {
            matches!(mount, Mount::Orbit(orbit) if matches!(orbit.target, 3 | 10 | 301 | 399))
                || matches!(mount, Mount::KeplerCatalog(catalog)
                    if [3, 10, 301, 399].iter().any(|&id| catalog.get(id).is_ok()))
        })
    }
}

struct Registry {
    groups: BTreeMap<String, Arc<Group>>,
    // None is the built-in unadjusted baseline, not a lunar acceleration.
    tides: BTreeMap<String, Option<f64>>,
}

impl Registry {
    fn entry(&mut self, id: &str) -> &mut Arc<Group> {
        self.groups.entry(id.to_owned()).or_insert_with(|| {
            Arc::new(Group {
                id: id.to_owned(),
                ..Group::default()
            })
        })
    }

    fn tidal_profile(&self, id: &str) -> Result<Option<f64>, Error> {
        self.tides
            .get(id)
            .copied()
            .ok_or_else(|| Error::UnknownTidalAcceleration(id.to_owned()))
    }
}

fn registry() -> &'static RwLock<Registry> {
    static REGISTRY: OnceLock<RwLock<Registry>> = OnceLock::new();
    REGISTRY.get_or_init(|| {
        RwLock::new(Registry {
            groups: BTreeMap::new(),
            // Same historical time-conversion conventions as Taiyin's
            // lunar tidal presets. A name here is not a file-format claim.
            tides: BTreeMap::from([
                ("de200".to_owned(), Some(-23.8946)),
                ("de245".to_owned(), Some(-25.625)),
                ("de403".to_owned(), Some(-25.580)),
                ("de404".to_owned(), Some(-25.580)),
                ("de405".to_owned(), Some(-25.826)),
                ("de406".to_owned(), Some(-25.826)),
                ("de421".to_owned(), Some(-25.85)),
                ("de422".to_owned(), Some(-25.85)),
                ("de430".to_owned(), Some(-25.82)),
                ("de431".to_owned(), Some(-25.80)),
                ("de441".to_owned(), JplRelease::De441.tidal_profile()),
                ("de442".to_owned(), JplRelease::De442.tidal_profile()),
                ("unadjusted".to_owned(), None),
            ]),
        })
    })
}

fn poisoned() -> Error {
    Error::InvalidSource("source registry lock poisoned")
}

fn check_id(id: &str) -> Result<(), Error> {
    if id.trim().is_empty() {
        return Err(Error::InvalidSource("expected a non-empty ID"));
    }
    Ok(())
}

fn register(id: &str, mount: Mount) -> Result<(), Error> {
    let mut registry = registry().write().map_err(|_| poisoned())?;
    Arc::make_mut(registry.entry(id)).mounts.push(mount);
    Ok(())
}

/// Mount Taiyin's built-in heliocentric Mercury, Venus, Mars, Jupiter,
/// Saturn, Uranus, Neptune, Earth–Moon and Pluto system-barycenter series,
/// physical Earth/Sun, Moon/Earth, and Sun/SSB in a named source.
///
/// No files are opened. Coverage is JD TDB -470455 through 5373545,
/// inclusive for the base models. With the default `analytic-satellites`
/// feature, Mars, Jupiter, Neptune and Pluto also have physical-center and
/// satellite routes, each over its own shorter model interval.
/// This is not a fallback: overlapping orbits follow the normal ambiguity rules.
/// A newly created group uses the DE441 historical tidal profile; adding
/// this mount to an existing group leaves its profile unchanged.
pub fn register_semi_analytic(id: &str) -> Result<(), Error> {
    check_id(id)?;
    let mut registry = registry().write().map_err(|_| poisoned())?;
    let fresh = !registry.groups.contains_key(id);
    let group = Arc::make_mut(registry.entry(id));
    if group
        .mounts
        .iter()
        .any(|m| matches!(m, Mount::SemiAnalytic))
    {
        return Err(Error::InvalidSource(
            "semi-analytical ephemeris is already mounted in this source",
        ));
    }
    if fresh {
        group.tidal_acceleration = JplRelease::De441.tidal_profile();
    }
    group.mounts.push(Mount::SemiAnalytic);
    Ok(())
}

/// Register a reusable historical lunar tidal acceleration, in arcseconds
/// per Julian century squared. Built-in and previously registered names
/// cannot be replaced.
pub fn register_tidal_acceleration(id: &str, value: f64) -> Result<(), Error> {
    check_id(id)?;
    if !value.is_finite() {
        return Err(Error::InvalidSource("expected a finite tidal acceleration"));
    }
    let mut registry = registry().write().map_err(|_| poisoned())?;
    if registry.tides.contains_key(id) {
        return Err(Error::InvalidSource(
            "tidal acceleration ID is already registered",
        ));
    }
    registry.tides.insert(id.to_owned(), Some(value));
    Ok(())
}

/// Assign a tidal profile to an already registered source. Re-select the
/// source to use the new profile in an existing instance.
pub fn set_source_tidal_acceleration(source: &str, profile: &str) -> Result<(), Error> {
    let mut registry = registry().write().map_err(|_| poisoned())?;
    let value = registry.tidal_profile(profile)?;
    let group = registry
        .groups
        .get_mut(source)
        .ok_or_else(|| Error::UnknownSource(source.to_owned()))?;
    Arc::make_mut(group).tidal_acceleration = value;
    Ok(())
}

/// Mount a file or package in the shared registry using safe file I/O.
/// Existing ephemeris instances keep their original snapshots.
pub fn load(path: impl AsRef<Path>, format: FileType) -> Result<(), Error> {
    load_with_options(path, format, LoadOptions::default())
}

pub fn load_with_options(
    path: impl AsRef<Path>,
    format: FileType,
    options: LoadOptions<'_>,
) -> Result<(), Error> {
    mount_path(path.as_ref(), format, options, Access::Read)
}

/// Mount a file or package using shared, read-only file-backed mappings.
/// TSF1 text catalogs are parsed into an owned buffer instead.
///
/// # Safety
///
/// Every file selected by this mount must remain immutable (no writes,
/// truncation, or reuse of its inode) while any ephemeris can use the mount,
/// including after a newer snapshot has been registered. This also applies
/// to changes made from another process. Use regular `load` if you cannot
/// guarantee that the inputs are read-only.
pub unsafe fn load_mapped(
    path: impl AsRef<Path>,
    format: FileType,
    options: LoadOptions<'_>,
) -> Result<(), Error> {
    mount_path(path.as_ref(), format, options, Access::Mapped)
}

fn mount_path(
    path: &Path,
    format: FileType,
    options: LoadOptions<'_>,
    access: Access,
) -> Result<(), Error> {
    let id = options.id.unwrap_or_else(|| format.default_id());
    check_id(id)?;
    let path = path.canonicalize()?;
    let mount = match format {
        FileType::Spk if path.is_dir() => {
            Mount::SpkDirectory(Arc::new(SpkDirectory::new(path, access)))
        }
        FileType::Spk => Mount::Spk(Arc::new(spk::Kernel::open_with_access(&path, access)?)),
        FileType::Opm2 if path.is_dir() => Mount::Package(Arc::new(Package::new(path, access)?)),
        FileType::Opm2 => Mount::Opm(Arc::new(opm2::File::open(&path, None, access)?)),
        FileType::Tke1 => Mount::Kepler(Arc::new(KeplerFile::load_tke1(path)?)),
        FileType::Tkc1 => Mount::KeplerCatalog(Arc::new(match access {
            Access::Read => SmallBodyCatalog::load_tkc1(path)?,
            // mount_path's mapped callers must keep the files immutable.
            Access::Mapped => unsafe { SmallBodyCatalog::load_tkc1_mapped(path)? },
        })),
        FileType::Tsc1 | FileType::Tsf1 => {
            let catalog = Arc::new(if format == FileType::Tsf1 {
                StarCatalog::load_tsf1(&path)?
            } else {
                StarCatalog::open(&path, access)?
            });
            let mut registry = registry().write().map_err(|_| poisoned())?;
            let group = registry.entry(id);
            if group.stars.is_some() {
                return Err(Error::InvalidSource(
                    "a star catalog is already mounted in this source",
                ));
            }
            Arc::make_mut(group).stars = Some(catalog);
            return Ok(());
        }
    };
    register(id, mount)
}

/// Register a J2000-equatorial orbit, relative to `center`, with inclusive
/// split-TDB coverage. Both functions are required: positions are in km and
/// velocities are in km/s. No derivative or alternative orbit is substituted.
pub fn register_orbit<P, V>(
    id: &str,
    target: i32,
    center: i32,
    coverage: (JulianDate, JulianDate),
    position: P,
    velocity: V,
) -> Result<(), Error>
where
    P: Fn(JulianDate) -> Result<[f64; 3], Error> + Send + Sync + 'static,
    V: Fn(JulianDate) -> Result<[f64; 3], Error> + Send + Sync + 'static,
{
    check_id(id)?;
    if target == center || target == 0 || coverage.0 > coverage.1 {
        return Err(Error::InvalidSource(
            "invalid custom orbit target, center or coverage",
        ));
    }
    register(
        id,
        Mount::Orbit(Arc::new(Orbit {
            target,
            center,
            start: coverage.0,
            end: coverage.1,
            position: Box::new(position),
            velocity: Box::new(velocity),
        })),
    )
}

/// Explicit symmetric difference of a vector-valued function over split TDB.
/// The caller supplies seconds and handles coverage failures. This helper is
/// not called automatically by the custom-orbit evaluator.
pub fn central_difference(
    tdb: JulianDate,
    step_seconds: f64,
    mut position: impl FnMut(JulianDate) -> Result<[f64; 3], Error>,
) -> Result<[f64; 3], Error> {
    if !step_seconds.is_finite() || step_seconds <= 0.0 {
        return Err(Error::InvalidSource(
            "difference step must be a positive finite number of seconds",
        ));
    }
    let a = tdb.add_seconds(-step_seconds)?;
    let b = tdb.add_seconds(step_seconds)?;
    let span = b.seconds_since(a);
    if !(a < tdb && tdb < b && span.is_finite()) {
        return Err(Error::InvalidEpoch);
    }
    let left = position(a)?;
    let right = position(b)?;
    let result = std::array::from_fn(|i| (right[i] - left[i]) / span);
    if result.iter().any(|x| !x.is_finite()) {
        return Err(Error::InvalidSource("non-finite difference result"));
    }
    Ok(result)
}

impl Ephemeris {
    /// Create an instance for a registered source, with explicit per-instance
    /// orientation and UTC settings. Construction does not open new files.
    pub fn new(id: &str, options: EphemerisOptions) -> Result<Self, Error> {
        let group = group(id)?;
        let mut eph = Self::from_backend(Source::Named(group), JplRelease::De442);
        eph.set_precession_model(options.precession_model);
        eph.set_nutation_model(options.nutation_model);
        eph.set_utc_tables(options.leap_seconds, options.eop);
        eph.set_allow_utc_out_of_range_estimate(options.allow_utc_out_of_range_estimate);
        Ok(eph)
    }

    /// Use the current immutable snapshot of a named group. If no tidal
    /// acceleration was declared, retain the unadjusted historical baseline.
    pub fn from_source(id: &str) -> Result<Self, Error> {
        Self::new(id, EphemerisOptions::default())
    }

    /// The current source ID, or `None` for a legacy file constructor.
    pub fn default_source(&self) -> Option<&str> {
        match &self.source {
            Source::Named(group) => Some(&group.id),
            _ => None,
        }
    }

    /// Switch this instance to the group's latest snapshot without changing
    /// orientation, UTC options or an explicit tidal override. File/segment
    /// caches remain keyed by their actual files.
    pub fn set_default(&mut self, id: &str) -> Result<(), Error> {
        let group = group(id)?;
        self.release = JplRelease::De442;
        self.source = Source::Named(group);
        Ok(())
    }

    /// Alias for [`Self::set_default`].
    pub fn select_source(&mut self, id: &str) -> Result<(), Error> {
        self.set_default(id)
    }

    /// Select a built-in or registered tidal profile for this instance only.
    /// This is independent of the source and persists across source switches.
    /// Use `"unadjusted"` to turn off the historical correction. The value
    /// is resolved here; evaluating ΔT does not access the registry.
    pub fn set_tidal_acceleration(&mut self, profile: &str) -> Result<(), Error> {
        let value = registry()
            .read()
            .map_err(|_| poisoned())?
            .tidal_profile(profile)?;
        self.tidal_override = match value {
            Some(value) => TidalOverride::Explicit(value),
            None => TidalOverride::Unadjusted,
        };
        Ok(())
    }

    /// Restore the current source snapshot's tide (or the declared release
    /// preset for an instance opened by a legacy file constructor).
    pub fn reset_tidal_acceleration(&mut self) {
        self.tidal_override = TidalOverride::FollowSource;
    }

    /// Geometric state in a different registered source at an explicit TDB
    /// epoch. This does not change the instance's default or time model.
    pub fn state_from(
        &mut self,
        id: &str,
        target: i32,
        center: i32,
        tdb: JulianDate,
    ) -> Result<State, Error> {
        let group = group(id)?;
        state::<false>(
            &group,
            &mut self.mounted_files,
            EvaluationCaches {
                opm: &mut self.opm_segments,
                spk: &mut self.spk_records,
                sun: &mut self.sun_cache,
            },
            target,
            center,
            Epoch::from_split_jd(tdb),
            tdb,
            true,
        )
        .map(|result| result.0)
    }

    /// Look up a fixed star in the default source's TSC1 or TSF1 catalog. Returns
    /// owned astrometry so it can be passed straight back to this instance.
    /// Does not evaluate an orbit or use another catalog on a miss.
    pub fn star(&self, name: &str) -> Result<StarAstrometry, Error> {
        let Source::Named(group) = &self.source else {
            return Err(Error::MissingStarCatalog);
        };
        Ok(group
            .stars
            .as_ref()
            .ok_or(Error::MissingStarCatalog)?
            .find(name)?
            .astrometry)
    }

    /// Geometric position only. A custom orbit's velocity callback is not
    /// invoked by this position-only request.
    pub fn position_tdb_jd(
        &mut self,
        target: i32,
        center: i32,
        tdb: JulianDate,
    ) -> Result<[f64; 3], Error> {
        if target == center {
            return Ok([0.0; 3]);
        }
        // Keep the exact caller-provided split date for OPM2, just as in
        // state_tdb_jd; converting through ET can lose a final fraction bit.
        if let Source::Opm2(opm) = &self.source {
            return opm
                .state_cached_components::<false, false>(
                    target,
                    center,
                    tdb,
                    &mut self.opm_segments,
                )
                .map(|s| s.0.position_km);
        }
        if let Source::Named(group) = &self.source {
            return state::<false>(
                group,
                &mut self.mounted_files,
                EvaluationCaches {
                    opm: &mut self.opm_segments,
                    spk: &mut self.spk_records,
                    sun: &mut self.sun_cache,
                },
                target,
                center,
                Epoch::from_split_jd(tdb),
                tdb,
                false,
            )
            .map(|s| s.0.position_km);
        }
        self.position_at_epoch(target, center, Epoch::from_split_jd(tdb))
    }
}

fn group(id: &str) -> Result<Arc<Group>, Error> {
    registry()
        .read()
        .map_err(|_| poisoned())?
        .groups
        .get(id)
        .cloned()
        .ok_or_else(|| Error::UnknownSource(id.to_owned()))
}

#[derive(Clone)]
enum Leg {
    Opm(Arc<opm2::File>),
    Spk(Arc<spk::Kernel>, spk::Segment),
    Orbit(Arc<Orbit>),
    Kepler(Arc<KeplerFile>),
    KeplerCatalog(Arc<SmallBodyCatalog>, i32, i32),
    SemiAnalytic(semi_analytic::Route),
}

pub(crate) struct EvaluationCaches<'a> {
    pub opm: &'a mut opm2::SegmentCache,
    pub spk: &'a mut spk::RecordCache,
    pub sun: &'a mut semi_analytic::SunCache,
}

impl Leg {
    fn center(&self) -> i32 {
        match self {
            Self::Opm(f) => f.center,
            Self::Spk(_, s) => s.center,
            Self::Orbit(o) => o.center,
            Self::Kepler(f) => f.center,
            Self::KeplerCatalog(_, _, center) => *center,
            Self::SemiAnalytic(route) => route.center(),
        }
    }

    fn evaluate<const ACCEL: bool>(
        &self,
        caches: &mut EvaluationCaches<'_>,
        et: Epoch,
        tdb: JulianDate,
        velocity: bool,
    ) -> Result<(State, [f64; 3]), Error> {
        match self {
            Self::Opm(f) => {
                if velocity || ACCEL {
                    f.evaluate::<ACCEL>(tdb, caches.opm)
                } else {
                    f.evaluate_components::<false, false>(tdb, caches.opm)
                }
            }
            Self::Spk(f, s) => {
                if velocity || ACCEL {
                    f.evaluate::<ACCEL>(*s, et, caches.spk)
                } else {
                    f.evaluate_components::<false, false>(*s, et, caches.spk)
                }
            }
            Self::Kepler(f) => {
                if velocity || ACCEL {
                    f.evaluate::<ACCEL>(tdb)
                } else {
                    f.evaluate_components::<false, false>(tdb)
                }
            }
            Self::KeplerCatalog(catalog, target, _) => {
                let body = catalog.get(*target)?;
                if velocity || ACCEL {
                    body.evaluate::<ACCEL>(tdb)
                } else {
                    body.evaluate_components::<false, false>(tdb)
                }
            }
            // Selection, ambiguity and coverage checks still run first.
            Self::SemiAnalytic(semi_analytic::Route::Sun) => {
                Ok(caches.sun.evaluate::<ACCEL>(tdb, velocity))
            }
            Self::SemiAnalytic(model) => Ok(model.evaluate::<ACCEL>(tdb, velocity)),
            Self::Orbit(o) => {
                if ACCEL {
                    return Err(Error::CustomOrbitNeedsAcceleration(o.target));
                }
                let position_km = (o.position)(tdb)?;
                let velocity_km_s = if velocity {
                    (o.velocity)(tdb)?
                } else {
                    [0.; 3]
                };
                if position_km
                    .iter()
                    .chain(&velocity_km_s)
                    .any(|v| !v.is_finite())
                {
                    return Err(Error::InvalidCustomOrbit(o.target));
                }
                Ok((
                    State {
                        position_km,
                        velocity_km_s,
                    },
                    [0.; 3],
                ))
            }
        }
    }
}

impl Group {
    pub fn opm_continuous(
        &self,
        cache: &mut SelectionCache,
        lo: JulianDate,
        hi: JulianDate,
    ) -> bool {
        const LEGS: [i32; 4] = [3, 10, 301, 399];
        let mut data = None;
        for mount in &self.mounts {
            match mount {
                Mount::Package(package) if data.is_none() => data = Some(package),
                Mount::Opm(f) if !LEGS.contains(&f.target) => {}
                Mount::Spk(k) if LEGS.iter().all(|&id| !k.contains(id)) => {}
                Mount::SpkDirectory(d)
                    if LEGS
                        .iter()
                        .all(|&id| matches!(d.kernel(cache, id), Ok(None))) => {}
                Mount::Orbit(o) if !LEGS.contains(&o.target) => {}
                Mount::Kepler(f) if !LEGS.contains(&f.target) => {}
                Mount::KeplerCatalog(catalog)
                    if LEGS.iter().all(|&id| catalog.get(id).is_err()) => {}
                // Stay on the ordinary geometry path if a mount could
                // change any of the light-time legs under this stencil.
                _ => return false,
            }
        }
        data.is_some_and(|package| package.continuous(cache, lo, hi))
    }

    fn select(
        &self,
        cache: &mut SelectionCache,
        target: i32,
        center: Option<i32>,
        et: Epoch,
        tdb: JulianDate,
        known: &mut bool,
    ) -> Result<Option<Leg>, Error> {
        let mut selected = None;
        for mount in &self.mounts {
            let found = match mount {
                Mount::Package(package) => package
                    .select(cache, target, center, tdb, known)?
                    .map(Leg::Opm),
                Mount::Opm(f) => {
                    *known |= f.target == target;
                    (f.target == target && center.is_none_or(|c| c == f.center) && f.covers(tdb))
                        .then(|| Leg::Opm(f.clone()))
                }
                Mount::Spk(kernel) => {
                    *known |= kernel.contains(target);
                    kernel
                        .segment_for(target, center, et)
                        .map(|s| Leg::Spk(kernel.clone(), s))
                }
                Mount::SpkDirectory(dir) => {
                    if let Some(kernel) = dir.kernel(cache, target)? {
                        *known = true;
                        kernel
                            .segment_for(target, center, et)
                            .map(|s| Leg::Spk(kernel, s))
                    } else {
                        None
                    }
                }
                Mount::Orbit(o) => {
                    *known |= o.target == target;
                    (o.target == target
                        && center.is_none_or(|c| c == o.center)
                        && o.start <= tdb
                        && tdb <= o.end)
                        .then(|| Leg::Orbit(o.clone()))
                }
                Mount::Kepler(f) => {
                    *known |= f.target == target;
                    (f.target == target && center.is_none_or(|c| c == f.center) && f.covers(tdb))
                        .then(|| Leg::Kepler(f.clone()))
                }
                Mount::KeplerCatalog(catalog) => match catalog.get(target) {
                    Ok(body) => {
                        *known = true;
                        (center.is_none_or(|c| c == body.center_id()) && body.covers(tdb))
                            .then(|| Leg::KeplerCatalog(catalog.clone(), target, body.center_id()))
                    }
                    Err(Error::MissingTarget(_)) => None,
                    Err(error) => return Err(error),
                },
                Mount::SemiAnalytic => semi_analytic::route(target).and_then(|route| {
                    *known = true;
                    (center.is_none_or(|c| c == route.center()) && route.covers(tdb))
                        .then_some(Leg::SemiAnalytic(route))
                }),
            };
            if let Some(leg) = found {
                if selected.replace(leg).is_some() {
                    return Err(Error::AmbiguousTarget(target));
                }
            }
        }
        Ok(selected)
    }

    fn chain_step(
        &self,
        cache: &mut SelectionCache,
        body: i32,
        et: Epoch,
        tdb: JulianDate,
        known: &mut bool,
    ) -> Result<Option<(i32, Leg, f64)>, Error> {
        if body == 0 {
            return Ok(None);
        }
        if let Some(leg) = self.select(cache, body, None, et, tdb, known)? {
            return Ok(Some((leg.center(), leg, 1.0)));
        }
        // Without a covering Earth segment, derive Earth relative to the
        // EMB from a geocentric Moon leg.
        if body == 399 {
            return Ok(self
                .select(cache, 301, Some(399), et, tdb, known)?
                .map(|moon| (3, moon, -1.0 / (1.0 + EARTH_MOON_MASS_RATIO))));
        }
        Ok(None)
    }

    fn check_shared_tail(
        &self,
        cache: &mut SelectionCache,
        mut body: i32,
        et: Epoch,
        tdb: JulianDate,
    ) -> Result<(), Error> {
        // Both ordinary chains validate this tail before evaluating either
        // leg. Walk it once, retaining ambiguity and cycle errors (Brent).
        let (mut anchor, mut span, mut distance) = (body, 1_usize, 0);
        while let Some((parent, _, _)) = self.chain_step(cache, body, et, tdb, &mut false)? {
            body = parent;
            distance += 1;
            if body == anchor {
                return Err(Error::InvalidSource("center-of-motion cycle"));
            }
            if distance == span {
                anchor = body;
                span = span.saturating_mul(2);
                distance = 0;
            }
        }
        Ok(())
    }

    fn chain(
        &self,
        cache: &mut SelectionCache,
        mut body: i32,
        et: Epoch,
        tdb: JulianDate,
    ) -> Result<Vec<(i32, Option<(Leg, f64)>, bool)>, Error> {
        let mut chain = Vec::new();
        loop {
            if chain.iter().any(|(id, _, _)| *id == body) {
                return Err(Error::InvalidSource("center-of-motion cycle"));
            }
            let mut known = false;
            match self.chain_step(cache, body, et, tdb, &mut known)? {
                Some((parent, leg, factor)) => {
                    chain.push((body, Some((leg, factor)), known));
                    body = parent;
                }
                None => {
                    chain.push((body, None, known));
                    return Ok(chain);
                }
            }
        }
    }
}

fn accumulate_leg<const ACCEL: bool>(
    out: &mut (State, [f64; 3]),
    (state, acceleration): (State, [f64; 3]),
    scale: f64,
) {
    out.0.accumulate(state, scale);
    if ACCEL {
        for (v, a) in out.1.iter_mut().zip(acceleration) {
            *v += scale * a;
        }
    }
}

pub(crate) fn state<const ACCEL: bool>(
    group: &Group,
    cache: &mut SelectionCache,
    mut evaluation: EvaluationCaches<'_>,
    target: i32,
    center: i32,
    et: Epoch,
    tdb: JulianDate,
    velocity: bool,
) -> Result<(State, [f64; 3]), Error> {
    let mut out = (State::default(), [0.; 3]);
    if target == center {
        return Ok(out);
    }
    // Stop at the requested center for a direct leg; its parent may not be
    // mounted (and is not needed to evaluate the relative state).
    let target_leg = if target != 0 {
        group.select(cache, target, None, et, tdb, &mut false)?
    } else {
        None
    };
    if let Some(leg) = target_leg.as_ref().filter(|leg| leg.center() == center) {
        return leg.evaluate::<ACCEL>(&mut evaluation, et, tdb, velocity);
    }
    let center_leg = if center != 0 {
        group.select(cache, center, None, et, tdb, &mut false)?
    } else {
        None
    };
    if let Some(leg) = center_leg.as_ref().filter(|leg| leg.center() == target) {
        let (s, a) = leg.evaluate::<ACCEL>(&mut evaluation, et, tdb, velocity)?;
        out.0.accumulate(s, -1.0);
        return Ok((out.0, a.map(|v| -v)));
    }
    // DE kernels store both Moon and Earth relative to the EMB. Their
    // winning legs already meet there, so no chain vectors are needed.
    if let (Some(a @ Leg::Spk(_, sa)), Some(b @ Leg::Spk(_, sb))) = (&target_leg, &center_leg) {
        if sa.center == sb.center {
            group.check_shared_tail(cache, sa.center, et, tdb)?;
            for (leg, sign) in [(a, 1.0), (b, -1.0)] {
                accumulate_leg::<ACCEL>(
                    &mut out,
                    leg.evaluate::<ACCEL>(&mut evaluation, et, tdb, velocity)?,
                    sign,
                );
            }
            return Ok(out);
        }
    }
    // Resolve each body's orbit unambiguously before following its center.
    let a = group.chain(cache, target, et, tdb)?;
    let b = group.chain(cache, center, et, tdb)?;
    for (i, (id, _, _)) in a.iter().enumerate() {
        if let Some(j) = b.iter().position(|(other, _, _)| id == other) {
            for (chain, count, sign) in [(&a, i, 1.0), (&b, j, -1.0)] {
                for (leg, factor) in chain[..count].iter().filter_map(|(_, leg, _)| leg.as_ref()) {
                    accumulate_leg::<ACCEL>(
                        &mut out,
                        leg.evaluate::<ACCEL>(&mut evaluation, et, tdb, velocity)?,
                        sign * factor,
                    );
                }
            }
            return Ok(out);
        }
    }
    let a_root = a.last().unwrap();
    let missing = if a_root.0 == 0 {
        b.last().unwrap()
    } else {
        a_root
    };
    Err(if missing.2 {
        Error::OutOfCoverage(missing.0)
    } else {
        Error::MissingTarget(missing.0)
    })
}
