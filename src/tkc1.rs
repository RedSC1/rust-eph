//! Explicit Taiyin TKC1 v1 catalogs and their elliptic two-body propagation.

mod orbit;
mod tke1;
pub use tke1::KeplerFile;

use std::cmp::Ordering;
use std::ops::Range;
use std::path::Path;

use crate::file_store::{Access, CatalogBytes};
use crate::{Error, JulianDate, State};
use orbit::Elements;

const HEADER: usize = 196;
const OBJECT: usize = 64;
const ELEMENT: usize = 80;
const ALIAS: usize = 16;
const BAD_TABLE: Error = Error::InvalidTkc1("invalid or truncated table");

/// A read-only small-body catalog selected by the caller, independent of
/// `Ephemeris` and its SPK/OPM2 sources.
#[derive(Debug)]
pub struct SmallBodyCatalog {
    data: CatalogBytes,
    objects: Range<usize>,
    elements: Range<usize>,
    aliases: Range<usize>,
    strings: Range<usize>,
}

/// An explicitly selected TKC1 object. State vectors are relative to the
/// record's `center_id`, in the ICRF/J2000 equatorial frame.
#[derive(Clone, Copy, Debug)]
pub struct CatalogSmallBody<'a> {
    target_id: i32,
    center_id: i32,
    canonical_name: &'a str,
    display_name: &'a str,
    sbdb_spkid: u64,
    number: u32,
    coverage: Coverage,
    elements: &'a [u8],
}

impl SmallBodyCatalog {
    /// Read the catalog into an owned buffer.
    pub fn load_tkc1(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::parse(CatalogBytes::open(path.as_ref(), Access::Read)?)
    }

    /// Open a TKC1 catalog using a shared, read-only file mapping. Catalog
    /// objects borrow records directly from it; no per-object cache is kept.
    ///
    /// # Safety
    ///
    /// The mapped file must not be modified or truncated, including by
    /// another process, while any catalog uses that mapping. If the file
    /// may be edited in place, use [`Self::load_tkc1`] instead.
    pub unsafe fn load_tkc1_mapped(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::parse(CatalogBytes::open(path.as_ref(), Access::Mapped)?)
    }

    /// Parse a little-endian TKC1 v1 buffer with ICRF/J2000 elliptic elements.
    pub fn from_tkc1_bytes(data: Vec<u8>) -> Result<Self, Error> {
        Self::parse(CatalogBytes::Owned(data))
    }

    fn parse(data: CatalogBytes) -> Result<Self, Error> {
        let header = data.get(..HEADER).ok_or(BAD_TABLE)?;
        if &header[..4] != b"TKC1" || u32_at(header, 4) != 1 {
            return Err(Error::InvalidTkc1("expected TKC1 version 1"));
        }
        span(f64_at(header, 68), f64_at(header, 76))?;
        if u32_at(header, 12) == 0 || u32_at(header, 16) == 0 {
            return Err(Error::InvalidTkc1("no object or element records"));
        }
        let table = |at, count, width| {
            let start = usize::try_from(u64_at(header, at)).map_err(|_| BAD_TABLE)?;
            let count = usize::try_from(count).map_err(|_| BAD_TABLE)?;
            let bytes = count.checked_mul(width).ok_or(BAD_TABLE)?;
            let end = start.checked_add(bytes).ok_or(BAD_TABLE)?;
            if (bytes != 0 && start < HEADER) || end > data.len() {
                return Err(BAD_TABLE);
            }
            Ok(start..end)
        };
        let objects = table(28, u64::from(u32_at(header, 12)), OBJECT)?;
        let elements = table(36, u64::from(u32_at(header, 16)), ELEMENT)?;
        let aliases = table(44, u64::from(u32_at(header, 20)), ALIAS)?;
        let strings = table(52, u64_at(header, 60), 1)?;
        let mut tables = [&objects, &elements, &aliases, &strings];
        tables.sort_unstable_by_key(|range| range.start);
        let mut previous_end = HEADER;
        for range in tables.into_iter().filter(|range| !range.is_empty()) {
            if range.start < previous_end {
                return Err(Error::InvalidTkc1("overlapping tables"));
            }
            previous_end = range.end;
        }
        if data[strings.clone()].first() != Some(&0) {
            return Err(Error::InvalidTkc1("invalid string table"));
        }
        let catalog = Self {
            data,
            objects,
            elements,
            aliases,
            strings,
        };

        let mut previous = i32::MIN;
        for row in catalog.data[catalog.objects.clone()].chunks_exact(OBJECT) {
            let body = catalog.body(row)?;
            if body.target_id < previous {
                return Err(Error::InvalidTkc1("unsorted object IDs"));
            }
            previous = body.target_id;
        }
        for row in catalog.data[catalog.elements.clone()].chunks_exact(ELEMENT) {
            Elements::parse(row)?;
        }
        let mut previous = None;
        for row in catalog.data[catalog.aliases.clone()].chunks_exact(ALIAS) {
            let alias = catalog.string(u32_at(row, 0))?.as_bytes();
            let hash = u64_at(row, 8);
            if u32_at(row, 4) as usize >= catalog.len()
                || alias.is_empty()
                || fnv1a(alias) != hash
                || previous.is_some_and(|p| p > (hash, alias))
            {
                return Err(Error::InvalidTkc1("invalid or unsorted alias"));
            }
            previous = Some((hash, alias));
        }
        Ok(catalog)
    }

    pub fn len(&self) -> usize {
        self.objects.len() / OBJECT
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Find the first record with this Taiyin target ID. The SBDB SPK ID is
    /// exposed separately and is not a substitute for a TKC1 target ID.
    pub fn get(&self, target_id: i32) -> Result<CatalogSmallBody<'_>, Error> {
        let i = lower_bound(self.len(), |i| i32_at(self.object(i), 0) < target_id);
        if i == self.len() || i32_at(self.object(i), 0) != target_id {
            return Err(Error::MissingTarget(target_id));
        }
        self.body(self.object(i))
    }

    /// Resolve a stored alias using Taiyin's ASCII normalization. No other
    /// catalog is searched if the alias is absent.
    pub fn find(&self, name: &str) -> Result<CatalogSmallBody<'_>, Error> {
        let alias = normalize(name);
        if alias.is_empty() {
            return Err(Error::SmallBodyNotFound);
        }
        let hash = fnv1a(&alias);
        let rows = &self.data[self.aliases.clone()];
        let start = lower_bound(rows.len() / ALIAS, |i| u64_at(rows, i * ALIAS + 8) < hash);
        for row in rows[start * ALIAS..].chunks_exact(ALIAS) {
            if u64_at(row, 8) != hash {
                break;
            }
            if self.string(u32_at(row, 0))?.as_bytes() == alias {
                return self.body(self.object(u32_at(row, 4) as usize));
            }
        }
        Err(Error::SmallBodyNotFound)
    }

    fn object(&self, i: usize) -> &[u8] {
        let start = self.objects.start + i * OBJECT;
        &self.data[start..start + OBJECT]
    }

    fn body(&self, row: &[u8]) -> Result<CatalogSmallBody<'_>, Error> {
        let (target_id, center_id) = (i32_at(row, 0), i32_at(row, 4));
        if target_id == center_id || i32_at(row, 8) != 3003 || i32_at(row, 12) != 1 {
            return Err(Error::InvalidTkc1(
                "expected an elliptic Kepler object in frame 1",
            ));
        }
        let first = u32_at(row, 32) as usize;
        let count = u32_at(row, 36) as usize;
        let len = self.elements.len() / ELEMENT;
        if count == 0 || first > len || count > len - first {
            return Err(Error::InvalidTkc1("invalid object element range"));
        }
        let start = self.elements.start + first * ELEMENT;
        Ok(CatalogSmallBody {
            target_id,
            center_id,
            canonical_name: self.string(u32_at(row, 40))?,
            display_name: self.string(u32_at(row, 44))?,
            sbdb_spkid: u64_at(row, 48),
            number: u32_at(row, 56),
            coverage: span(f64_at(row, 16), f64_at(row, 24))?,
            elements: &self.data[start..start + count * ELEMENT],
        })
    }

    fn string(&self, offset: u32) -> Result<&str, Error> {
        let mut parts = self.data[self.strings.clone()]
            .get(offset as usize..)
            .ok_or(Error::InvalidTkc1("invalid string offset"))?
            .splitn(2, |&byte| byte == 0);
        let value = parts.next().ok_or(Error::InvalidTkc1("missing string"))?;
        if parts.next().is_none() {
            return Err(Error::InvalidTkc1("unterminated string"));
        }
        std::str::from_utf8(value).map_err(|_| Error::InvalidTkc1("string is not UTF-8"))
    }
}

impl CatalogSmallBody<'_> {
    pub fn target_id(&self) -> i32 {
        self.target_id
    }
    pub fn center_id(&self) -> i32 {
        self.center_id
    }
    pub fn canonical_name(&self) -> &str {
        self.canonical_name
    }
    pub fn display_name(&self) -> &str {
        self.display_name
    }
    pub fn sbdb_spkid(&self) -> u64 {
        self.sbdb_spkid
    }
    pub fn number(&self) -> Option<u32> {
        (self.number != 0).then_some(self.number)
    }

    /// Declared TDB bounds; `None` means that end is open. Gaps between
    /// element intervals still return `Error::OutOfCoverage`.
    pub fn coverage_tdb(&self) -> (Option<JulianDate>, Option<JulianDate>) {
        (self.coverage.start, self.coverage.end)
    }

    /// Geometric position (km) and velocity (km/s) at a split TDB Julian date.
    pub fn state_tdb_jd(&self, tdb: JulianDate) -> Result<State, Error> {
        self.evaluate::<false>(tdb).map(|(state, _)| state)
    }

    /// As [`Self::state_tdb_jd`], also returning two-body acceleration in km/s².
    pub fn state_with_acceleration_tdb_jd(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        self.evaluate::<true>(tdb)
    }

    pub(crate) fn evaluate<const ACCEL: bool>(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        self.evaluate_components::<true, ACCEL>(tdb)
    }

    pub(crate) fn evaluate_components<const VELOCITY: bool, const ACCEL: bool>(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        Elements::parse(self.element_at(tdb)?)?.evaluate_components::<VELOCITY, ACCEL>(tdb)
    }

    pub(crate) fn covers(&self, tdb: JulianDate) -> bool {
        self.element_at(tdb).is_ok()
    }

    fn element_at(&self, tdb: JulianDate) -> Result<&[u8], Error> {
        if !self.coverage.contains(tdb) {
            return Err(Error::OutOfCoverage(self.target_id));
        }
        let mut selected = None;
        for row in self.elements.chunks_exact(ELEMENT) {
            let window = span(f64_at(row, 0), f64_at(row, 8))?;
            // C++ sorts by start then end and takes the first covering row.
            // On an identical window keep the first record from the file.
            if window.contains(tdb) && selected.is_none_or(|(best, _)| window.before(best)) {
                selected = Some((window, row));
            }
        }
        selected
            .map(|(_, row)| row)
            .ok_or(Error::OutOfCoverage(self.target_id))
    }
}

#[derive(Clone, Copy, Debug)]
struct Coverage {
    start: Option<JulianDate>,
    end: Option<JulianDate>,
}

impl Coverage {
    fn contains(self, jd: JulianDate) -> bool {
        self.start.is_none_or(|start| start <= jd) && self.end.is_none_or(|end| jd <= end)
    }

    fn before(self, rhs: Self) -> bool {
        // Open right endpoints sort after finite endpoints.
        (self.start, self.end.is_none(), self.end) < (rhs.start, rhs.end.is_none(), rhs.end)
    }
}

fn span(start: f64, end: f64) -> Result<Coverage, Error> {
    let invalid = || Error::InvalidTkc1("invalid coverage interval");
    if !matches!(start.partial_cmp(&end), Some(Ordering::Less)) {
        return Err(invalid());
    }
    let bound = |jd, open| -> Result<_, Error> {
        if jd == open {
            Ok(None)
        } else {
            Ok(Some(JulianDate::from_jd(jd).map_err(|_| invalid())?))
        }
    };
    Ok(Coverage {
        start: bound(start, f64::NEG_INFINITY)?,
        end: bound(end, f64::INFINITY)?,
    })
}

fn lower_bound(mut hi: usize, before: impl Fn(usize) -> bool) -> usize {
    let mut lo = 0;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if before(mid) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

fn normalize(value: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(value.len());
    for byte in value.bytes() {
        match byte {
            b if b.is_ascii_alphanumeric() => out.push(b.to_ascii_lowercase()),
            b'_' | b'-' | b'(' | b')' | b' ' | b'\t'..=b'\r'
                if !out.is_empty() && out.last() != Some(&b'_') =>
            {
                out.push(b'_')
            }
            _ => {}
        }
    }
    if out.last() == Some(&b'_') {
        out.pop();
    }
    out
}

fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(14695981039346656037, |hash, &b| {
        (hash ^ u64::from(b)).wrapping_mul(1099511628211)
    })
}

fn i32_at(bytes: &[u8], at: usize) -> i32 {
    u32_at(bytes, at) as i32
}
fn u32_at(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}
fn u64_at(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap())
}
fn f64_at(bytes: &[u8], at: usize) -> f64 {
    f64::from_bits(u64_at(bytes, at))
}
