//! Geometric and apparent ephemerides from explicitly selected sources.

mod angular_events;
mod apparent;
pub mod body_id;
mod delta_t_data;
mod earth_orientation;
mod eclipse_search;
mod event_root;
mod file_store;
mod frame_data;
mod frames;
mod heliacal;
mod heliacal_search;
mod houses;
mod iers;
mod iers_data;
mod lunar_eclipse;
mod lunar_events;
mod lunar_limb;
mod lunar_points;
mod magnitude;
mod model_ids;
mod observer;
mod occultation;
mod opm2;
mod orbital;
mod phenomena;
mod planetary_events;
mod rise_set;
mod semi_analytic;
mod sidereal;
mod sidereal_terms;
mod solar_eclipse;
mod solar_horizon_seed;
mod solar_time;
mod solar_transit;
mod sources;
mod spk;
mod stars;
mod time;
mod tkc1;

pub use angular_events::{
    AngularSeparationMinimum, ElongationDirection, GreatestElongation, InnerPlanet,
};
pub use apparent::{
    ApparentCorrections, ApparentKinematics, ApparentPosition, DeflectionModel, Deflector,
    FramedApparentPosition, PlanetResolution, PositionMode, PositionOptions, SphericalState,
};
pub use eclipse_search::{
    EclipseModels, EclipseMoonRadius, EclipseSearchDirection, LunarEclipseShadowModel,
};
pub use frames::{ApparentFrame, NutationModel, PrecessionModel};
pub use heliacal::{
    HeliacalExtinction, HeliacalModel, HeliacalOptions, HeliacalTarget, HeliacalVisibility,
    HeliacalWeather,
};
pub use heliacal_search::{HeliacalEvent, HeliacalEventKind, HeliacalSearchResult};
pub use houses::{
    register_house_system, CustomHouseChart, CustomHouseInput, CustomHouseSystem,
    GeometricHousePosition, HouseChart, HouseGeometry, HousePosition, HousePositionOptions,
    HouseRates, HouseSystem,
};
pub use lunar_eclipse::{
    LocalLunarEclipse, LocalLunarEclipseContact, LocalLunarEclipseContacts, LunarEclipse,
    LunarEclipseContacts, LunarEclipseGeometry, LunarEclipseKind,
};
pub use lunar_events::{LunarNode, LunarPhase};
pub use lunar_limb::{
    iau2009_moon_j2000_to_mean_earth_matrix, lunar_limb_view_body_fixed, lunar_limb_view_j2000,
    LunarLimbModel, LunarLimbView,
};
pub use lunar_points::{LunarApogeeModel, LunarApogeePosition, LunarPoint, LunarPointFrame, LunarPointPosition};
pub use observer::{
    EarthRotationCorrections, GeodeticObserver, HorizontalPosition, HorizontalRates,
    ObservedMotion, ObservedOptions, StationMotion,
};
pub use occultation::{
    BodyOccultationOptions, BodyOccultationSearch, LunarBodyOccultation,
    LunarBodyOccultationContacts, LunarBodyOccultationKind, LunarOccultationFilter,
    LunarOccultationGroundTrack, LunarOccultationLimitPair, LunarOccultationPhenomena,
    LunarOccultationPolygon, LunarOccultationPolygonBounds, LunarOccultationPolygonVertex,
    LunarOccultationTrackPoint, LunarOccultationVisibility, LunarOccultationWhere,
    LunarStarOccultation, OccultationCandidate, OccultationCentrality, OccultationDirection,
    OccultationHorizonDirection, OccultationPlace, OccultationSearch, OccultationSearchResult,
    OccultationVisibilityInterval, OccultationVisibilitySample, StarOccultationOptions,
};
pub use orbital::{
    ApsisEvent, ApsisKind, ApsisSearchDirection, OrbitFrame, OrbitNodeEvent, OrbitNodeKind,
    OrbitReferencePoint, OrbitReferencePoints, OrbitalSearchDirection, OsculatingOrbit,
};
pub use phenomena::BodyPhenomena;
pub use planetary_events::{ExactAspect, LongitudeStation};
pub use rise_set::{
    Disc, HorizonEvent, HorizonOptions, MeridianTransit, Refraction, RiseSet, RiseSetOutcome,
    SolarRiseSet, TransitKind, MOON_MEAN_RADIUS_KM, SUN_MEAN_RADIUS_KM,
};
pub use sidereal::{
    Ayanamsha, AyanamshaOffset, SiderealAxes, SiderealCoordinates, SiderealDefinition, SiderealEpoch,
    SiderealFrame, SiderealHouseChart, SiderealPlane, SiderealPosition, SiderealPrecessionPolicy,
    SiderealProjection,
};
pub use solar_eclipse::{
    LocalSolarEclipse, LocalSolarEclipseBoundary, LocalSolarEclipseCircumstances,
    LocalSolarEclipseContacts, LocalSolarEclipseSearchMatch, LocalSolarEclipseSearchResult,
    LocalSolarVisibleMaximum, SolarBesselianCoefficients, SolarBesselianElements,
    SolarBesselianFitOptions, SolarBesselianPolynomial, SolarBesselianResiduals, SolarEclipse,
    SolarEclipseCentrality, SolarEclipseContactAngles, SolarEclipseContacts, SolarEclipseFilter,
    SolarEclipseGeometry, SolarEclipseHorizonCurves, SolarEclipseKind, SolarEclipseMap,
    SolarEclipseMapBounds, SolarEclipseMapEdge, SolarEclipseMapProduct, SolarEclipseMapVertex,
    SolarEclipseMagnitudeCurves, SolarEclipsePartialContactCurves,
    SolarEclipsePath, SolarEclipsePathPoint, SolarEclipsePolygon, SolarEclipseRoutePoint,
    SolarEclipseRouteRow, SolarEclipseWhere, SolarMeridianTransitFast, VisibleLocalSolarContacts,
};
pub use solar_time::EquationOfTime;
pub use solar_transit::{
    LocalSolarTransit, SolarTransit, SolarTransitContactVisibility, SolarTransitContacts,
    SolarTransitDirection, SolarTransitKind, SolarTransitOptions, SolarTransitRadiusTarget,
};
pub use sources::{
    central_difference, load, load_mapped, load_with_options, register_orbit,
    register_semi_analytic, register_tidal_acceleration, set_source_tidal_acceleration,
    EphemerisOptions, FileType, LoadOptions,
};
pub use stars::{CatalogStar, StarAstrometry, StarCatalog, StarMotionOptions, StarTarget};
pub use time::{
    tai_to_tt, tdb_to_tt, tt_to_tai, tt_to_tdb, CalendarDateTime, Dut1Sample, EarthOrientationSample,
    EopTable, JulianDate, LeapSeconds, TdbModel, UtcConversion, UtcDateTime, UtcEstimateReason,
    UtcTimeScales, UtcTimeSource,
};
pub use tkc1::{CatalogSmallBody, KeplerFile, SmallBodyCatalog};

/// Horizon filter shared by the explicit local solar and lunar searches.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum LocalEclipseVisibility {
    /// The observer can see at least part of the eclipse.
    #[default]
    VisibleOnly,
    /// Keep events entirely below the horizon as well.
    IncludeInvisible,
}

/// Selects the horizon search only; geometric contacts are not recomputed
/// with a different ephemeris or apparent-position model.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum VisibilitySearchMode {
    /// Use the default solar fast path or reuse exact lunar altitude samples.
    #[default]
    Fast,
    /// Search each direction with the unrestricted horizon solver.
    Precise,
}

/// Observer visibility controls shared by local solar and lunar searches.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct LocalEclipseVisibilityOptions {
    pub visibility: LocalEclipseVisibility,
    pub search_mode: VisibilitySearchMode,
}

impl From<LocalEclipseVisibility> for LocalEclipseVisibilityOptions {
    fn from(visibility: LocalEclipseVisibility) -> Self {
        Self {
            visibility,
            search_mode: VisibilitySearchMode::Fast,
        }
    }
}

use std::fmt;
use std::io;
use std::path::Path;

use frames::OfDateRotations;
use spk::{Kernel, RecordCache, Segment};
use time::Epoch;

/// JPL solution selected by the caller. A generic SPK header does not certify
/// which JPL solution produced the file.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum JplRelease {
    De441,
    De442,
}

/// Relative Cartesian state in the SPK J2000 frame (NAIF frame ID 1).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    pub position_km: [f64; 3],
    pub velocity_km_s: [f64; 3],
}

impl State {
    fn accumulate(&mut self, rhs: Self, sign: f64) {
        for i in 0..3 {
            self.position_km[i] += sign * rhs.position_km[i];
            self.velocity_km_s[i] += sign * rhs.velocity_km_s[i];
        }
    }
}

#[derive(Debug)]
pub enum Error {
    Io(io::Error),
    NoFiles,
    InvalidSource(&'static str),
    UnknownSource(String),
    UnknownTidalAcceleration(String),
    MissingStarCatalog,
    AmbiguousTarget(i32),
    CustomOrbitNeedsAcceleration(i32),
    InvalidCustomOrbit(i32),
    InvalidSpk(&'static str),
    InvalidOpm2(&'static str),
    InvalidTsc1(&'static str),
    InvalidTsf1,
    InvalidTkc1(&'static str),
    InvalidTke1(&'static str),
    InvalidTll1(&'static str),
    InvalidLunarLimbView,
    LunarLimbOutOfCoverage,
    LunarLimbContactDidNotConverge,
    InvalidStarAstrometry,
    StarNotFound,
    SmallBodyNotFound,
    KeplerEvaluationFailed,
    UnsupportedOpm2(&'static str, u32),
    UnsupportedSegment { target: i32, kind: i32, frame: i32 },
    InvalidEpoch,
    InvalidUtcDateTime,
    UtcLeapSecondCannotEstimate,
    MissingLeapSecondTable,
    InvalidLeapSecondTable(&'static str),
    LeapSecondsOutOfCoverage,
    MissingEopTable,
    InvalidEopFile { line: usize, reason: &'static str },
    EopOutOfCoverage,
    IncompleteEarthOrientation,
    TimeConversionDidNotConverge,
    InvalidSolarTimeLongitude,
    SolarTimeDidNotConverge,
    LightTimeDidNotConverge,
    InvalidApparentCorrections,
    UndefinedDirection,
    UnsupportedApparentObserver(i32),
    InvalidAyanamsha,
    InvalidHouseInput,
    InvalidHouseSystemName,
    HouseSystemAlreadyRegistered(String),
    UnknownHouseSystem(String),
    HouseRegistryUnavailable,
    UndefinedCustomHouse(std::sync::Arc<str>),
    InvalidCustomHouseCusps(std::sync::Arc<str>),
    InvalidObserver,
    InvalidHeliacalOptions,
    UnsupportedHeliacalMoonlight,
    MissingVisualMagnitude,
    UnsupportedMagnitudeTarget(i32),
    MagnitudeOutsideModel,
    InvalidBodyRadius,
    InvalidOccultationTarget,
    InvalidOccultationRadius,
    ObserverOnOrInsideDisc,
    InvalidSearchInterval,
    InvalidEventLongitude,
    InvalidEventSearchStep,
    InvalidEventBodies,
    UnsupportedOrbitalBody(i32),
    UndefinedOsculatingOrbit,
    EmptyAspectList,
    EventSearchDidNotConverge,
    LunarEclipseDidNotConverge,
    LunarOccultationDidNotConverge,
    SolarEclipseDidNotConverge,
    InvalidSolarRouteSampleCount,
    InvalidSolarBesselianFit,
    InvalidHorizonOptions,
    RefractionOutsideModel,
    UndefinedMeridian,
    UndefinedHouse(HouseSystem),
    UnsupportedGeometricHouse(HouseSystem),
    MissingTarget(i32),
    OutOfCoverage(i32),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "ephemeris I/O: {err}"),
            Self::NoFiles => f.write_str("no ephemeris files were specified"),
            Self::InvalidSource(reason) => write!(f, "invalid ephemeris source: {reason}"),
            Self::UnknownSource(id) => write!(f, "unknown ephemeris source: {id}"),
            Self::UnknownTidalAcceleration(id) => write!(f, "unknown tidal acceleration profile: {id}"),
            Self::MissingStarCatalog => f.write_str("no fixed-star catalog is mounted in this source"),
            Self::AmbiguousTarget(id) => write!(f, "multiple mounts cover target {id}; select an unambiguous source ID"),
            Self::CustomOrbitNeedsAcceleration(id) => write!(f, "custom target {id} does not provide acceleration"),
            Self::InvalidCustomOrbit(id) => write!(f, "custom target {id} returned a non-finite state"),
            Self::InvalidSpk(reason) => write!(f, "invalid SPK: {reason}"),
            Self::InvalidOpm2(reason) => write!(f, "invalid OPM2: {reason}"),
            Self::InvalidTsc1(reason) => write!(f, "invalid TSC1: {reason}"),
            Self::InvalidTsf1 => write!(f, "invalid TSF1 star catalog"),
            Self::InvalidTkc1(reason) => write!(f, "invalid TKC1: {reason}"),
            Self::InvalidTke1(reason) => write!(f, "invalid TKE1: {reason}"),
            Self::InvalidTll1(reason) => write!(f, "invalid TLL1: {reason}"),
            Self::InvalidLunarLimbView => f.write_str("invalid lunar libration or limb direction"),
            Self::LunarLimbOutOfCoverage => f.write_str("libration is outside the TLL1 grid"),
            Self::LunarLimbContactDidNotConverge => f.write_str("TLL1 contact correction is undefined or exceeds 30 seconds"),
            Self::InvalidStarAstrometry => f.write_str("invalid fixed-star astrometry"),
            Self::StarNotFound => f.write_str("fixed star not found in the selected catalog"),
            Self::SmallBodyNotFound => f.write_str("small-body alias not found in the selected catalog"),
            Self::KeplerEvaluationFailed => f.write_str("could not evaluate TKC1 Kepler elements"),
            Self::UnsupportedOpm2(field, id) => write!(f, "unsupported OPM2 {field}: {id}"),
            Self::UnsupportedSegment {
                target,
                kind,
                frame,
            } => {
                write!(
                    f,
                    "unsupported SPK segment: target {target}, type {kind}, frame {frame}"
                )
            }
            Self::InvalidEpoch => f.write_str("invalid or out-of-range epoch"),
            Self::InvalidUtcDateTime => f.write_str("invalid UTC date or clock label"),
            Self::UtcLeapSecondCannotEstimate => f.write_str("the nominal UT1 estimate cannot represent an inserted UTC leap second"),
            Self::MissingLeapSecondTable => f.write_str("no leap-second table was configured"),
            Self::InvalidLeapSecondTable(reason) => write!(f, "invalid leap-seconds.list: {reason}"),
            Self::LeapSecondsOutOfCoverage => f.write_str("epoch is outside the loaded leap-second table's coverage"),
            Self::MissingEopTable => f.write_str("no EOP table was configured"),
            Self::InvalidEopFile { line, reason } => write!(f, "invalid finals2000A data at line {line}: {reason}"),
            Self::EopOutOfCoverage => f.write_str("epoch is outside the loaded DUT1 coverage or falls in a data gap"),
            Self::IncompleteEarthOrientation => f.write_str("the EOP rows lack polar motion, LOD or celestial pole offsets"),
            Self::TimeConversionDidNotConverge => f.write_str("TT to UT1 did not converge"),
            Self::InvalidSolarTimeLongitude => f.write_str("solar-time longitude must be finite and in [-π, π] radians"),
            Self::SolarTimeDidNotConverge => f.write_str("apparent to mean solar time did not converge"),
            Self::LightTimeDidNotConverge => f.write_str("light time did not converge"),
            Self::InvalidApparentCorrections => f.write_str("invalid apparent-position deflector settings"),
            Self::UndefinedDirection => f.write_str("apparent direction is undefined"),
            Self::UnsupportedApparentObserver(id) => write!(f, "NAIF body {id} is not supported as an apparent-position observer"),
            Self::InvalidAyanamsha => f.write_str("ayanamsha offset is not finite"),
            Self::InvalidHouseInput => f.write_str("invalid house geometry input"),
            Self::InvalidHouseSystemName => f.write_str("expected a non-empty custom house name without surrounding whitespace"),
            Self::HouseSystemAlreadyRegistered(name) => write!(f, "custom house system {name:?} is already registered"),
            Self::UnknownHouseSystem(name) => write!(f, "unknown custom house system {name:?}"),
            Self::HouseRegistryUnavailable => f.write_str("custom house registry lock poisoned"),
            Self::UndefinedCustomHouse(name) => write!(f, "custom house geometry {name:?} has no solution for this input"),
            Self::InvalidCustomHouseCusps(name) => write!(f, "custom house system {name:?} returned invalid cusps for this operation"),
            Self::InvalidObserver => {
                f.write_str("invalid WGS84 observer or Earth rotation corrections")
            }
            Self::InvalidHeliacalOptions => {
                f.write_str("invalid heliacal visibility conditions or extinction model")
            }
            Self::UnsupportedHeliacalMoonlight => {
                f.write_str("the selected heliacal model does not calculate moonlight")
            }
            Self::MissingVisualMagnitude => {
                f.write_str("provide a finite visual magnitude for this heliacal target")
            }
            Self::UnsupportedMagnitudeTarget(id) => {
                write!(f, "no built-in apparent magnitude model for target {id}")
            }
            Self::MagnitudeOutsideModel => {
                f.write_str("the phase geometry is outside the apparent magnitude model")
            }
            Self::InvalidBodyRadius => f.write_str("body radius must be finite and positive"),
            Self::InvalidOccultationTarget => {
                f.write_str("the Sun, Moon, Earth, EMB and SSB are not lunar body occultation targets")
            }
            Self::InvalidOccultationRadius => {
                f.write_str("occultation radius must be finite and nonnegative")
            }
            Self::ObserverOnOrInsideDisc => {
                f.write_str("the observer is on or inside the specified body radius")
            }
            Self::InvalidSearchInterval => f.write_str("search end must be after its start"),
            Self::InvalidEventLongitude => f.write_str("event longitude must be finite"),
            Self::InvalidEventSearchStep => {
                f.write_str("event search step must be positive and finite and use at most 100000 cells")
            }
            Self::InvalidEventBodies => f.write_str("event search requires distinct nonzero body IDs"),
            Self::UnsupportedOrbitalBody(body) => write!(f, "no osculating-orbit model for body {body}"),
            Self::UndefinedOsculatingOrbit => f.write_str("undefined or unbound osculating orbit for the requested calculation"),
            Self::EmptyAspectList => f.write_str("provide at least one aspect separation"),
            Self::EventSearchDidNotConverge => f.write_str("could not refine the bracketed event"),
            Self::LunarEclipseDidNotConverge => {
                f.write_str("could not bracket or evaluate the lunar shadow geometry")
            }
            Self::LunarOccultationDidNotConverge => {
                f.write_str("could not seed or bracket the lunar occultation")
            }
            Self::SolarEclipseDidNotConverge => {
                f.write_str("could not bracket or evaluate the solar shadow geometry")
            }
            Self::InvalidSolarRouteSampleCount => {
                f.write_str("solar eclipse route sample count must be in 32..=4096")
            }
            Self::InvalidSolarBesselianFit => f.write_str("invalid solar Besselian fit span, step, degree or sample count"),
            Self::InvalidHorizonOptions => {
                f.write_str("invalid horizon, refraction inputs or disc radius")
            }
            Self::RefractionOutsideModel => f.write_str(
                "the chosen apparent horizon is outside the selected refraction model's supported search range",
            ),
            Self::UndefinedMeridian => {
                f.write_str("the local meridian or the target's hour angle is undefined")
            }
            Self::UndefinedHouse(system) => write!(
                f,
                "{system:?} house geometry has no solution for this input"
            ),
            Self::UnsupportedGeometricHouse(system) => write!(
                f,
                "{system:?} has no geometric placement; use cusp-arc placement"
            ),
            Self::MissingTarget(id) => write!(f, "NAIF target {id} is not in the loaded ephemeris"),
            Self::OutOfCoverage(id) => {
                write!(f, "epoch is outside the ephemeris coverage for target {id}")
            }
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(err) => Some(err),
            _ => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}

/// An explicitly configured ephemeris. It does not discover files or retry a
/// failed ephemeris evaluation with another source. UTC estimation is opt-in.
/// Calculations take exclusive access to this instance and its local caches.
/// For parallel calculations, use separate instances.
pub struct Ephemeris {
    release: JplRelease,
    source: Source,
    precession_model: PrecessionModel,
    nutation_model: NutationModel,
    of_date_cache: Option<OfDateRotations>,
    mean_frame_cache: Option<(JulianDate, frames::Matrix, f64)>,
    origin_cache: earth_orientation::OriginCache,
    utc_policy: time::UtcPolicy,
    tdb_model: TdbModel,
    tidal_override: time::TidalOverride,
    opm_segments: opm2::SegmentCache,
    spk_records: spk::RecordCache,
    mounted_files: sources::SelectionCache,
    sun_cache: semi_analytic::SunCache,
}

enum Source {
    Spk(Vec<Kernel>),
    Opm2(opm2::Set),
    Named(std::sync::Arc<sources::Group>),
}

#[derive(Clone, Copy)]
struct Leg {
    kernel: usize,
    segment: Segment,
}

impl Ephemeris {
    /// Opens one SPK. Leave the file unchanged while this instance uses it.
    pub fn load_spk(path: impl AsRef<Path>, release: JplRelease) -> Result<Self, Error> {
        Self::load_spk_parts([path], release)
    }

    /// Opens the parts of one declared solution, in caller-supplied order.
    /// At an overlap, the last supplied file wins, and within a file the last
    /// matching segment wins. An evaluation error is not retried elsewhere.
    /// Metadata and recently used records are cached; do not change a file in
    /// place while it is open.
    pub fn load_spk_parts<P: AsRef<Path>>(
        paths: impl IntoIterator<Item = P>,
        release: JplRelease,
    ) -> Result<Self, Error> {
        let kernels = paths
            .into_iter()
            .map(|path| Kernel::open(path.as_ref()))
            .collect::<Result<Vec<_>, _>>()?;
        if kernels.is_empty() {
            return Err(Error::NoFiles);
        }
        Ok(Self::from_backend(Source::Spk(kernels), release))
    }

    /// Open one uncompressed OPM2 file. It provides only the bodies encoded
    /// in the file; use [Self::load_opm2_parts] for a multi-body product.
    pub fn load_opm2(path: impl AsRef<Path>, release: JplRelease) -> Result<Self, Error> {
        Self::load_opm2_parts([path], release)
    }

    /// Open explicitly listed OPM2 files matching the selected JPL solution.
    /// The last supplied covering file wins for an overlapping route.
    /// No directories are scanned and no evaluation retries with SPK.
    pub fn load_opm2_parts<P: AsRef<Path>>(
        paths: impl IntoIterator<Item = P>,
        release: JplRelease,
    ) -> Result<Self, Error> {
        let source = Source::Opm2(opm2::Set::open(paths, release)?);
        Ok(Self::from_backend(source, release))
    }

    fn from_backend(source: Source, release: JplRelease) -> Self {
        Self {
            release,
            source,
            precession_model: PrecessionModel::default(),
            nutation_model: NutationModel::default(),
            of_date_cache: None,
            mean_frame_cache: None,
            origin_cache: earth_orientation::OriginCache::default(),
            utc_policy: time::UtcPolicy::default(),
            tdb_model: TdbModel::FastPeriodic,
            tidal_override: time::TidalOverride::FollowSource,
            opm_segments: Default::default(),
            spk_records: Default::default(),
            mounted_files: Default::default(),
            sun_cache: Default::default(),
        }
    }

    /// The DE release preset used by legacy constructors. For named mounts
    /// this reports the baseline preset (DE442), not file provenance;
    /// the group's tidal setting and any instance override are independent.
    pub fn release(&self) -> JplRelease {
        self.release
    }

    pub(crate) fn opm_stencil_safe(&mut self, lo: JulianDate, hi: JulianDate) -> bool {
        match &self.source {
            Source::Opm2(set) => !set.has_file_boundary(lo, hi),
            Source::Named(group) => group.opm_continuous(&mut self.mounted_files, lo, hi),
            Source::Spk(_) => false,
        }
    }

    pub(crate) fn eclipse_scout_supports_corrections(
        &self,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> bool {
        // Named-source continuity checks currently certify only the Sun,
        // Earth and Moon legs, not registered third-body deflectors.
        !matches!(self.source, Source::Named(_))
            || corrections
                .is_none_or(|options| options.deflectors.iter().all(|d| d.body_id == body_id::SUN))
    }

    /// Returns `target` relative to `center`, both NAIF IDs (`0` = SSB), at TDB
    /// seconds past J2000. No light time, aberration, or time-scale conversion
    /// is applied. Body centers are not silently replaced with barycenters.
    pub fn state(&mut self, target: i32, center: i32, tdb_seconds: f64) -> Result<State, Error> {
        if !tdb_seconds.is_finite() {
            return Err(Error::InvalidEpoch);
        }
        self.state_at_epoch(target, center, Epoch::from_seconds(tdb_seconds))
    }

    /// Geometric state at an explicitly split TDB Julian date.
    /// Like [Self::state], this applies no time-scale or apparent corrections.
    pub fn state_tdb_jd(
        &mut self,
        target: i32,
        center: i32,
        tdb: JulianDate,
    ) -> Result<State, Error> {
        if target == center {
            return Ok(State::default());
        }
        match &self.source {
            Source::Opm2(opm) => opm
                .state_cached::<false>(target, center, tdb, &mut self.opm_segments)
                .map(|s| s.0),
            Source::Named(group) => sources::state::<false>(
                group,
                &mut self.mounted_files,
                sources::EvaluationCaches {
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
            .map(|s| s.0),
            Source::Spk(_) => self.state_at_epoch(target, center, Epoch::from_split_jd(tdb)),
        }
    }

    fn state_at_epoch(&mut self, target: i32, center: i32, et: Epoch) -> Result<State, Error> {
        self.state_at_epoch_with_derivatives::<false>(target, center, et)
            .map(|s| s.0)
    }

    fn state_at_epoch_with_derivatives<const ACCEL: bool>(
        &mut self,
        target: i32,
        center: i32,
        et: Epoch,
    ) -> Result<(State, [f64; 3]), Error> {
        self.state_at_epoch_components::<true, ACCEL>(target, center, et)
    }

    fn position_at_epoch(
        &mut self,
        target: i32,
        center: i32,
        et: Epoch,
    ) -> Result<[f64; 3], Error> {
        self.state_at_epoch_components::<false, false>(target, center, et)
            .map(|s| s.0.position_km)
    }

    fn state_at_epoch_components<const VELOCITY: bool, const ACCEL: bool>(
        &mut self,
        target: i32,
        center: i32,
        et: Epoch,
    ) -> Result<(State, [f64; 3]), Error> {
        if target == center {
            return Ok((State::default(), [0.0; 3]));
        }
        let kernels = match &mut self.source {
            Source::Opm2(opm) => {
                return opm.state_cached_components::<VELOCITY, ACCEL>(
                    target,
                    center,
                    et.split_jd()?,
                    &mut self.opm_segments,
                )
            }
            Source::Named(group) => {
                return sources::state::<ACCEL>(
                    group,
                    &mut self.mounted_files,
                    sources::EvaluationCaches {
                        opm: &mut self.opm_segments,
                        spk: &mut self.spk_records,
                        sun: &mut self.sun_cache,
                    },
                    target,
                    center,
                    et,
                    et.split_jd()?,
                    VELOCITY,
                )
            }
            Source::Spk(kernels) => kernels,
        };
        // Select each body's winning segment before testing its center.
        // Filtering by the requested center first would revive older segments.
        let target_leg = Self::spk_leg(kernels, target, et);
        let forward = target_leg
            .as_ref()
            .filter(|leg| leg.segment.center == center)
            .map(|leg| (leg, center, 1.0));
        let center_leg = if forward.is_none() {
            Self::spk_leg(kernels, center, et)
        } else {
            None
        };
        let direct = forward.or_else(|| {
            center_leg
                .as_ref()
                .filter(|leg| leg.segment.center == target)
                .map(|leg| (leg, target, -1.0))
        });
        if let Some((leg, tail, sign)) = direct {
            Self::check_spk_tail(kernels, tail, et)?;
            let mut out = (State::default(), [0.0; 3]);
            Self::accumulate_spk_leg::<VELOCITY, ACCEL>(
                kernels,
                leg,
                et,
                &mut self.spk_records,
                sign,
                &mut out,
            )?;
            return Ok(out);
        }
        // A shared immediate center is already the first intersection.
        // Validate its tail just as the full chains would, then evaluate
        // target first and observer second in the original cache/sign order.
        if let (Some(a), Some(b)) = (&target_leg, &center_leg) {
            if a.segment.center == b.segment.center {
                Self::check_spk_tail(kernels, a.segment.center, et)?;
                let mut out = (State::default(), [0.0; 3]);
                for (leg, sign) in [(a, 1.0), (b, -1.0)] {
                    Self::accumulate_spk_leg::<VELOCITY, ACCEL>(
                        kernels,
                        leg,
                        et,
                        &mut self.spk_records,
                        sign,
                        &mut out,
                    )?;
                }
                return Ok(out);
            }
        }
        let target_chain = Self::chain(kernels, target, et, target_leg)?;
        let center_chain = Self::chain(kernels, center, et, center_leg)?;
        let mut out = (State::default(), [0.0; 3]);
        for (i, (id, _)) in target_chain.iter().enumerate() {
            if let Some(j) = center_chain.iter().position(|(other, _)| id == other) {
                for (chain, count, sign) in [(&target_chain, i, 1.0), (&center_chain, j, -1.0)] {
                    for leg in chain[..count].iter().filter_map(|(_, leg)| leg.as_ref()) {
                        Self::accumulate_spk_leg::<VELOCITY, ACCEL>(
                            kernels,
                            leg,
                            et,
                            &mut self.spk_records,
                            sign,
                            &mut out,
                        )?;
                    }
                }
                return Ok(out);
            }
        }
        let target_root = target_chain.last().expect("chain includes its start").0;
        let center_root = center_chain.last().expect("chain includes its start").0;
        let missing = if target_root != 0 {
            target_root
        } else {
            center_root
        };
        if kernels.iter().any(|kernel| kernel.contains(missing)) {
            Err(Error::OutOfCoverage(missing))
        } else {
            Err(Error::MissingTarget(missing))
        }
    }

    fn accumulate_spk_leg<const VELOCITY: bool, const ACCEL: bool>(
        kernels: &[Kernel],
        leg: &Leg,
        et: Epoch,
        records: &mut RecordCache,
        sign: f64,
        out: &mut (State, [f64; 3]),
    ) -> Result<(), Error> {
        let (state, acc) =
            kernels[leg.kernel].evaluate_components::<VELOCITY, ACCEL>(leg.segment, et, records)?;
        out.0.accumulate(state, sign);
        if ACCEL {
            for (out, a) in out.1.iter_mut().zip(acc) {
                *out += a * sign;
            }
        }
        Ok(())
    }

    fn spk_leg(kernels: &[Kernel], body: i32, et: Epoch) -> Option<Leg> {
        if body == 0 {
            return None;
        }
        kernels
            .iter()
            .enumerate()
            .rev()
            .find_map(|(kernel, spk)| spk.segment(body, et).map(|segment| Leg { kernel, segment }))
    }

    fn check_spk_tail(kernels: &[Kernel], mut body: i32, et: Epoch) -> Result<(), Error> {
        // The old chain builder rejected cycles even beyond the requested
        // center. Keep that check without building either chain (Brent).
        let (mut anchor, mut span, mut distance) = (body, 1_usize, 0);
        while let Some(leg) = Self::spk_leg(kernels, body, et) {
            body = leg.segment.center;
            distance += 1;
            if body == anchor {
                return Err(Error::InvalidSpk("center-of-motion cycle"));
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
        kernels: &[Kernel],
        mut body: i32,
        et: Epoch,
        mut leg: Option<Leg>,
    ) -> Result<Vec<(i32, Option<Leg>)>, Error> {
        let mut chain = Vec::new();
        loop {
            if chain.iter().any(|(id, _)| *id == body) {
                return Err(Error::InvalidSpk("center-of-motion cycle"));
            }
            chain.push((body, leg));
            match leg {
                Some(current) => {
                    body = current.segment.center;
                    leg = Self::spk_leg(kernels, body, et);
                }
                None => return Ok(chain),
            }
        }
    }
}
