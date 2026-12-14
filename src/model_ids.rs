//! Numeric interoperability with Taiyin; native Rust APIs use typed enums.

use crate::{
    ApparentFrame, Ayanamsha, DeflectionModel, HeliacalExtinction, HeliacalModel, HouseSystem,
    JplRelease, NutationModel, PrecessionModel, Refraction,
};

macro_rules! taiyin_ids {
    ($model:ident { $($variant:ident = $id:literal),+ $(,)? }) => {
        impl $model {
            /// The corresponding numeric ID in Taiyin C++.
            pub const fn taiyin_id(self) -> i32 {
                match self { $(Self::$variant => $id,)+ }
            }

            /// Decode a supported Taiyin C++ ID. Unknown, custom, and default
            /// sentinel IDs do not silently select a model.
            pub const fn from_taiyin_id(id: i32) -> Option<Self> {
                match id { $($id => Some(Self::$variant),)+ _ => None }
            }
        }
    };
}

taiyin_ids!(PrecessionModel {
    Vondrak2011 = 0,
    Iau2006 = 1,
    Iau1976 = 2,
    Newcomb1895 = 3,
    Iau2000 = 4,
});

taiyin_ids!(NutationModel {
    Iau2000B = 0,
    Iau2000A = 1,
    Iau1980 = 2,
});

taiyin_ids!(ApparentFrame {
    Icrf = 0,
    TrueEquatorOfDate = 1,
    TrueEclipticOfDate = 2,
    J2000MeanEquator = 3,
    J2000Ecliptic = 4,
    MeanEquatorOfDate = 5,
    MeanEclipticOfDate = 6,
    Cirs = 7,
});

taiyin_ids!(DeflectionModel {
    Erfa = 0,
    SolarDisk = 1,
});

taiyin_ids!(HouseSystem {
    WholeSign = 0,
    Equal = 1,
    Porphyry = 2,
    Placidus = 3,
    Koch = 4,
    Regiomontanus = 5,
    Campanus = 6,
    Alcabitius = 7,
    PolichPage = 8,
    Morinus = 9,
    EqualMc = 10,
    Vehlow = 11,
    Sripati = 12,
    Meridian = 13,
});

taiyin_ids!(HeliacalModel {
    Belokrylov2011 = 0,
    Schaefer1993 = 1,
});

impl Ayanamsha {
    /// The Taiyin C++ ID of a built-in preset. A caller-supplied reference
    /// epoch and offset have no shared numeric ID.
    pub const fn taiyin_id(self) -> Option<i32> {
        Some(match self {
            Self::FaganBradley => 0,
            Self::Lahiri => 1,
            Self::Raman => 3,
            Self::Krishnamurti => 5,
            Self::GalacticCenter0Sagittarius => 17,
            Self::TrueChitra => 27,
            Self::TrueRevati => 28,
            Self::TruePushya => 29,
            Self::TrueMula => 35,
            Self::ReferenceEpoch { .. } | Self::ProjectedReferenceEpoch { .. } => return None,
        })
    }

    /// Decode a built-in Taiyin C++ ayanamsha ID; do not pick a preset on a miss.
    pub const fn from_taiyin_id(id: i32) -> Option<Self> {
        Some(match id {
            0 => Self::FaganBradley,
            1 => Self::Lahiri,
            3 => Self::Raman,
            5 => Self::Krishnamurti,
            17 => Self::GalacticCenter0Sagittarius,
            27 => Self::TrueChitra,
            28 => Self::TrueRevati,
            29 => Self::TruePushya,
            35 => Self::TrueMula,
            _ => return None,
        })
    }
}

impl Refraction {
    /// Taiyin C++ model ID, without the accompanying weather parameters.
    /// `None` requests unrefracted altitude; it is not a model ID.
    pub const fn taiyin_id(self) -> Option<i32> {
        Some(match self {
            Self::None => return None,
            Self::Bennett { .. } => 0,
            Self::Skyfield { .. } => 1,
            Self::Hybrid { .. } => 2,
            Self::AuerStandish { .. } => 3,
            Self::Sofa { .. } => 4,
        })
    }
}

impl HeliacalExtinction {
    /// Taiyin C++ model ID for reference or weather-based extinction. A
    /// caller-supplied measurement is a value, not a model ID.
    pub const fn taiyin_id(self) -> Option<i32> {
        match self {
            Self::Reference => Some(0),
            Self::Weather(_) => Some(1),
            Self::Measured(_) => None,
        }
    }
}

impl JplRelease {
    /// JPL's DE release number, not an OPM2 product ID or a registry name.
    pub const fn de_number(self) -> i32 {
        match self {
            Self::De441 => 441,
            Self::De442 => 442,
        }
    }

    /// Recognize a supported JPL release preset without selecting any files.
    pub const fn from_de_number(number: i32) -> Option<Self> {
        match number {
            441 => Some(Self::De441),
            442 => Some(Self::De442),
            _ => None,
        }
    }
}
