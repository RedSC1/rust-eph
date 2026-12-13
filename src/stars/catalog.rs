//! Explicit, read-only Taiyin TSC1 v1 catalogs (including TSC1 lite).

use std::ops::{Deref, Range};
use std::path::Path;
use std::sync::Arc;

use super::{StarAstrometry, JULIAN_YEAR_DAYS};
use crate::file_store::{Access, Backing};
use crate::{Error, JulianDate};

const HEADER_BYTES: usize = 132;
const STAR_BYTES: usize = 92;
const ALIAS_BYTES: usize = 16;
const HAS_RADIAL_VELOCITY: u16 = 1 << 4;
const HAS_PARALLAX: u16 = 1 << 5;
const BAD: Error = Error::InvalidTsc1("invalid or truncated table");

enum CatalogBytes {
    Owned(Vec<u8>),
    Mapped(Arc<Backing>),
}

impl Deref for CatalogBytes {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        match self {
            Self::Owned(data) => data,
            Self::Mapped(backing) => backing.mapping().expect("mapped catalog backing"),
        }
    }
}

impl std::fmt::Debug for CatalogBytes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CatalogBytes")
            .field("len", &self.len())
            .finish()
    }
}

/// One explicitly selected catalog. No default catalog or search path is used.
#[derive(Debug)]
pub struct StarCatalog {
    data: CatalogBytes,
    stars: Range<usize>,
    aliases: Range<usize>,
    strings: Range<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CatalogStar<'a> {
    pub canonical_id: &'a str,
    pub display_name: &'a str,
    /// Catalog magnitude, if provided; not a computed apparent magnitude.
    pub magnitude: Option<f32>,
    pub astrometry: StarAstrometry,
}

impl StarCatalog {
    pub fn load_tsc1(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::open(path.as_ref(), Access::Read)
    }

    pub(crate) fn open(path: &Path, access: Access) -> Result<Self, Error> {
        match access {
            Access::Read => Self::from_tsc1_bytes(std::fs::read(path)?),
            Access::Mapped => Self::parse(CatalogBytes::Mapped(Backing::open(path, access)?)),
        }
    }

    /// Parse an owned TSC1 v1 byte buffer. TSC1 lite uses the same format.
    pub fn from_tsc1_bytes(data: Vec<u8>) -> Result<Self, Error> {
        Self::parse(CatalogBytes::Owned(data))
    }

    fn parse(data: CatalogBytes) -> Result<Self, Error> {
        let header = data.get(..HEADER_BYTES).ok_or(BAD)?;
        if &header[..4] != b"TSC1" {
            return Err(Error::InvalidTsc1("wrong magic"));
        }
        if u32_at(header, 4) != 1 {
            return Err(Error::InvalidTsc1("unsupported version"));
        }
        let table = |at, count: u64, width| {
            let start = usize::try_from(u64_at(header, at)).map_err(|_| BAD)?;
            let count = usize::try_from(count).map_err(|_| BAD)?;
            let bytes = count.checked_mul(width).ok_or(BAD)?;
            let end = start.checked_add(bytes).ok_or(BAD)?;
            if start < HEADER_BYTES || end > data.len() {
                return Err(BAD);
            }
            Ok(start..end)
        };
        let stars = table(20, u64::from(u32_at(header, 12)), STAR_BYTES)?;
        let aliases = table(28, u64::from(u32_at(header, 16)), ALIAS_BYTES)?;
        let strings = table(36, u64_at(header, 44), 1)?;
        let overlaps = |a: &Range<usize>, b: &Range<usize>| {
            !a.is_empty() && !b.is_empty() && a.start < b.end && b.start < a.end
        };
        if overlaps(&stars, &aliases)
            || overlaps(&stars, &strings)
            || overlaps(&aliases, &strings)
            || data[strings.clone()].first() != Some(&0)
        {
            return Err(BAD);
        }
        let catalog = Self {
            data,
            stars,
            aliases,
            strings,
        };
        for row in catalog.star_rows().chunks_exact(STAR_BYTES) {
            catalog.string(u32_at(row, 0))?;
            catalog.string(u32_at(row, 4))?;
        }
        let mut previous = None;
        for row in catalog.alias_rows().chunks_exact(ALIAS_BYTES) {
            let alias = catalog.string(u32_at(row, 0))?;
            let index = u32_at(row, 4);
            let hash = u64_at(row, 8);
            if index as usize >= catalog.len() || previous.is_some_and(|p| p > (hash, alias)) {
                return Err(Error::InvalidTsc1("invalid or unsorted alias"));
            }
            previous = Some((hash, alias));
        }
        Ok(catalog)
    }

    pub fn len(&self) -> usize {
        self.stars.len() / STAR_BYTES
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Find a canonical ID or an alias using the same folding and first-match
    /// rule as Taiyin. UTF-8 aliases such as traditional Chinese names survive.
    pub fn find(&self, name: &str) -> Result<CatalogStar<'_>, Error> {
        let name = normalize_alias(name);
        if name.is_empty() {
            return Err(Error::StarNotFound);
        }
        let hash = fnv1a(&name);
        let aliases = self.alias_rows();
        let (mut lo, mut hi) = (0, aliases.len() / ALIAS_BYTES);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if u64_at(aliases, mid * ALIAS_BYTES + 8) < hash {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        for row in aliases[lo * ALIAS_BYTES..].chunks_exact(ALIAS_BYTES) {
            if u64_at(row, 8) != hash {
                break;
            }
            if self.string(u32_at(row, 0))?.as_bytes() == name {
                return self.star(u32_at(row, 4) as usize);
            }
        }
        Err(Error::StarNotFound)
    }

    fn star(&self, index: usize) -> Result<CatalogStar<'_>, Error> {
        let start = index * STAR_BYTES; // index validated against len at load
        let row = &self.star_rows()[start..start + STAR_BYTES];
        let flags = u16::from_le_bytes(row[90..92].try_into().unwrap());
        let finite_or_zero = |v: f64| if v.is_finite() { v } else { 0.0 };
        let ra = f64_at(row, 28);
        let dec = f64_at(row, 36);
        if !ra.is_finite() || !dec.is_finite() {
            return Err(Error::InvalidStarAstrometry);
        }
        // TSC1 uses presence bits in addition to the numeric fields. These
        // replacements are catalog field conventions, not source fallback.
        let parallax = f64_at(row, 60);
        let parallax_mas = if flags & HAS_PARALLAX != 0 && parallax.is_finite() && parallax > 0.0 {
            parallax
        } else {
            0.0
        };
        let rv = if flags & HAS_RADIAL_VELOCITY != 0 {
            finite_or_zero(f64_at(row, 68))
        } else {
            0.0
        };
        let reference = f64_at(row, 76);
        let jd = if reference.is_finite() {
            2_451_545.0 + (reference - 2000.0) * JULIAN_YEAR_DAYS
        } else {
            2_451_545.0
        };
        let magnitude = f32::from_le_bytes(row[84..88].try_into().unwrap());
        let canonical_id = self.string(u32_at(row, 0))?;
        if canonical_id.is_empty() {
            return Err(Error::InvalidTsc1("empty canonical star ID"));
        }
        Ok(CatalogStar {
            canonical_id,
            display_name: self.string(u32_at(row, 4))?,
            magnitude: magnitude.is_finite().then_some(magnitude),
            astrometry: StarAstrometry {
                right_ascension_rad: ra.to_radians(),
                declination_rad: dec.to_radians(),
                pm_ra_cos_dec_mas_per_year: finite_or_zero(f64_at(row, 44)),
                pm_dec_mas_per_year: finite_or_zero(f64_at(row, 52)),
                parallax_mas,
                radial_velocity_km_s: rv,
                reference_tdb: JulianDate::from_jd(jd)?,
            },
        })
    }

    fn string(&self, offset: u32) -> Result<&str, Error> {
        let bytes = self.data[self.strings.clone()]
            .get(offset as usize..)
            .ok_or(BAD)?;
        let end = bytes.iter().position(|&v| v == 0).ok_or(BAD)?;
        std::str::from_utf8(&bytes[..end]).map_err(|_| Error::InvalidTsc1("non-UTF-8 string"))
    }

    fn star_rows(&self) -> &[u8] {
        &self.data[self.stars.clone()]
    }

    fn alias_rows(&self) -> &[u8] {
        &self.data[self.aliases.clone()]
    }
}

fn normalize_alias(value: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(value.len());
    for b in value.bytes() {
        match b {
            0x80..=0xff => out.push(b),
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' => out.push(b.to_ascii_lowercase()),
            b'_' | b'-' | b' ' | 9..=13 if !out.is_empty() && out.last() != Some(&b'_') => {
                out.push(b'_');
            }
            _ => {}
        }
    }
    if out.last() == Some(&b'_') {
        out.pop();
    }
    out
}

fn fnv1a(value: &[u8]) -> u64 {
    value.iter().fold(14_695_981_039_346_656_037, |hash, b| {
        (hash ^ u64::from(*b)).wrapping_mul(1_099_511_628_211)
    })
}

fn u32_at(data: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(data[at..at + 4].try_into().unwrap())
}

fn u64_at(data: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(data[at..at + 8].try_into().unwrap())
}

fn f64_at(data: &[u8], at: usize) -> f64 {
    f64::from_bits(u64_at(data, at))
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    pub(crate) fn sample() -> Vec<u8> {
        let mut data = vec![0; HEADER_BYTES + STAR_BYTES + 2 * ALIAS_BYTES];
        let star = HEADER_BYTES;
        let alias = star + STAR_BYTES;
        let strings = data.len();
        let mut set = |at, value: &[u8]| data[at..at + value.len()].copy_from_slice(value);
        set(0, b"TSC1");
        set(4, &1_u32.to_le_bytes());
        set(12, &1_u32.to_le_bytes());
        set(16, &2_u32.to_le_bytes());
        set(20, &(star as u64).to_le_bytes());
        set(28, &(alias as u64).to_le_bytes());
        set(36, &(strings as u64).to_le_bytes());
        let table = "\0spica\0Spica\0角宿一\0".as_bytes();
        set(44, &(table.len() as u64).to_le_bytes());
        set(star, &1_u32.to_le_bytes());
        set(star + 4, &7_u32.to_le_bytes());
        set(star + 28, &201_f64.to_le_bytes());
        set(star + 36, &(-11_f64).to_le_bytes());
        set(star + 44, &f64::NAN.to_le_bytes());
        set(star + 60, &13_f64.to_le_bytes());
        set(star + 68, &(-10_f64).to_le_bytes());
        set(star + 76, &2016_f64.to_le_bytes());
        set(star + 84, &0.97_f32.to_le_bytes());
        set(star + 90, &HAS_PARALLAX.to_le_bytes());
        let mut aliases = [(fnv1a(b"spica"), 1_u32), (fnv1a("角宿一".as_bytes()), 13)];
        aliases.sort_unstable();
        for (i, (hash, offset)) in aliases.into_iter().enumerate() {
            let at = alias + i * ALIAS_BYTES;
            set(at, &offset.to_le_bytes());
            set(at + 8, &hash.to_le_bytes());
        }
        data.extend_from_slice(table);
        data
    }

    #[test]
    fn opens_little_endian_catalog_and_uses_presence_bits() {
        let cat = StarCatalog::from_tsc1_bytes(sample()).unwrap();
        let star = cat.find("  SPICA ").unwrap();
        assert_eq!(cat.len(), 1);
        assert_eq!(star, cat.find("角宿一").unwrap());
        assert_eq!(star.canonical_id, "spica");
        assert_eq!(star.display_name, "Spica");
        assert_eq!(star.magnitude, Some(0.97));
        assert_eq!(star.astrometry.parallax_mas, 13.0);
        assert_eq!(star.astrometry.radial_velocity_km_s, 0.0);
        assert_eq!(star.astrometry.pm_ra_cos_dec_mas_per_year, 0.0);
        assert_eq!(star.astrometry.reference_tdb.parts(), (2_457_389, 0.0));
        assert!(matches!(cat.find("Barnard"), Err(Error::StarNotFound)));
        assert_eq!(
            normalize_alias("  A--B\u{000b}角宿一. "),
            "a_b_角宿一".as_bytes()
        );
    }

    #[test]
    fn rejects_truncation_overflow_bad_strings_and_bad_alias_indices() {
        let valid = sample();
        for len in 0..valid.len() {
            assert!(
                StarCatalog::from_tsc1_bytes(valid[..len].to_vec()).is_err(),
                "{len}"
            );
        }
        for (at, bytes) in [
            (20, u64::MAX.to_le_bytes().to_vec()),
            (HEADER_BYTES, u32::MAX.to_le_bytes().to_vec()),
            (HEADER_BYTES + STAR_BYTES + 4, 1_u32.to_le_bytes().to_vec()),
        ] {
            let mut bad = valid.clone();
            bad[at..at + bytes.len()].copy_from_slice(&bytes);
            assert!(StarCatalog::from_tsc1_bytes(bad).is_err());
        }
    }
}
