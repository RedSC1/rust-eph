//! Common target IDs shared with Taiyin C++. All position APIs still accept
//! arbitrary `i32` IDs, including IDs from a catalog or a custom orbit.

pub const SOLAR_SYSTEM_BARYCENTER: i32 = 0;
pub const SSB: i32 = SOLAR_SYSTEM_BARYCENTER;

pub const MERCURY_BARYCENTER: i32 = 1;
pub const VENUS_BARYCENTER: i32 = 2;
pub const EARTH_MOON_BARYCENTER: i32 = 3;
pub const EMB: i32 = EARTH_MOON_BARYCENTER;
pub const MARS_BARYCENTER: i32 = 4;
pub const JUPITER_BARYCENTER: i32 = 5;
pub const SATURN_BARYCENTER: i32 = 6;
pub const URANUS_BARYCENTER: i32 = 7;
pub const NEPTUNE_BARYCENTER: i32 = 8;
pub const PLUTO_BARYCENTER: i32 = 9;

// These IDs refer to the physical centers, not the system barycenters.
pub const SUN: i32 = 10;
pub const MERCURY: i32 = 199;
pub const VENUS: i32 = 299;
pub const MOON: i32 = 301;
pub const EARTH: i32 = 399;
pub const MARS: i32 = 499;
pub const JUPITER: i32 = 599;
pub const SATURN: i32 = 699;
pub const URANUS: i32 = 799;
pub const NEPTUNE: i32 = 899;
pub const PLUTO: i32 = 999;

pub const PHOBOS: i32 = 401;
pub const DEIMOS: i32 = 402;
pub const IO: i32 = 501;
pub const EUROPA: i32 = 502;
pub const GANYMEDE: i32 = 503;
pub const CALLISTO: i32 = 504;
pub const MIMAS: i32 = 601;
pub const ENCELADUS: i32 = 602;
pub const TETHYS: i32 = 603;
pub const DIONE: i32 = 604;
pub const RHEA: i32 = 605;
pub const TITAN: i32 = 606;
pub const HYPERION: i32 = 607;
pub const IAPETUS: i32 = 608;
pub const ARIEL: i32 = 701;
pub const UMBRIEL: i32 = 702;
pub const TITANIA: i32 = 703;
pub const OBERON: i32 = 704;
pub const MIRANDA: i32 = 705;
pub const TRITON: i32 = 801;
pub const CHARON: i32 = 901;
pub const NIX: i32 = 902;
pub const HYDRA: i32 = 903;
pub const KERBEROS: i32 = 904;
pub const STYX: i32 = 905;

// These match the selected Taiyin data products, not a formula for deriving
// arbitrary minor-body IDs. For TKC1 records use CatalogSmallBody::target_id.
pub const CERES: i32 = 2_000_001;
pub const PALLAS: i32 = 2_000_002;
pub const JUNO: i32 = 2_000_003;
pub const VESTA: i32 = 2_000_004;
pub const EROS: i32 = 2_000_433;
pub const CHIRON: i32 = 20_002_060;
pub const PHOLUS: i32 = 20_005_145;
pub const NESSUS: i32 = 20_007_066;
pub const LILITH: i32 = 20_001_181;
