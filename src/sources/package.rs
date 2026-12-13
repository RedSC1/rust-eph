//! OPM2 directory resolution, independent of file evaluation or time scales.

use std::collections::{BTreeMap, VecDeque};
use std::io;
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Mutex, Weak};

use crate::file_store::{next_file_id, Access};
use crate::{opm2, spk, Error, JulianDate};

// A naming bucket is not an ephemeris coverage promise. When headers disagree
// near a cut, bounds in the actual file win.
const BUCKET_DAYS: i64 = 219_150;
const BAD_INDEX: Error = Error::InvalidSource("invalid OPM2 index.opc");

struct Entry {
    center: i32,
    path: PathBuf,
    start: JulianDate,
    end: JulianDate,
}

pub(super) struct Package {
    id: u64,
    root: PathBuf,
    access: Access,
    index: Option<BTreeMap<i32, Vec<Entry>>>,
    opened: Mutex<BTreeMap<PathBuf, Weak<opm2::File>>>,
}

pub(super) struct SpkDirectory {
    id: u64,
    root: PathBuf,
    access: Access,
    opened: Mutex<BTreeMap<i32, Weak<spk::Kernel>>>,
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum Slot {
    Full,
    Flat,
    Bucket(i64),
}

type PathKey = (u64, i32, Slot);

#[derive(Default)]
pub(crate) struct SelectionCache {
    slots: VecDeque<(PathKey, Option<Arc<opm2::File>>)>,
    files: VecDeque<(u64, PathBuf, Arc<opm2::File>)>,
    spk_files: VecDeque<((u64, i32), Option<Arc<spk::Kernel>>)>,
}

fn optional<T>(result: Result<T, Error>) -> Result<Option<T>, Error> {
    match result {
        Ok(file) => Ok(Some(file)),
        Err(Error::Io(e)) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

impl SpkDirectory {
    pub fn new(root: PathBuf, access: Access) -> Self {
        Self {
            id: next_file_id(),
            root,
            access,
            opened: Default::default(),
        }
    }

    pub fn kernel(
        &self,
        cache: &mut SelectionCache,
        target: i32,
    ) -> Result<Option<Arc<spk::Kernel>>, Error> {
        let key = (self.id, target);
        if let Some(i) = cache.spk_files.iter().position(|(k, _)| *k == key) {
            let hit = cache.spk_files.remove(i).unwrap();
            let kernel = hit.1.clone();
            cache.spk_files.push_back(hit);
            return Ok(kernel);
        }
        let mut opened = self
            .opened
            .lock()
            .map_err(|_| Error::InvalidSource("package cache poisoned"))?;
        let kernel = if let Some(kernel) = opened.get(&target).and_then(Weak::upgrade) {
            Some(kernel)
        } else {
            let path = self.root.join(format!("{target}.bsp"));
            let kernel = optional(spk::Kernel::open_with_access(&path, self.access))?.map(Arc::new);
            if let Some(kernel) = &kernel {
                if !kernel.contains(target) {
                    return Err(Error::InvalidSource(
                        "SPK file name does not match its target id",
                    ));
                }
                if opened.len() >= 64 {
                    opened.retain(|_, value| value.strong_count() != 0);
                }
                opened.insert(target, Arc::downgrade(kernel));
            }
            kernel
        };
        if cache.spk_files.len() == 32 {
            cache.spk_files.pop_front();
        }
        cache.spk_files.push_back((key, kernel.clone()));
        Ok(kernel)
    }
}

impl Package {
    pub fn new(root: PathBuf, access: Access) -> Result<Self, Error> {
        let path = root.join("index.opc");
        let index = match std::fs::metadata(&path) {
            Ok(meta) if (128..=64 * 1024 * 1024).contains(&meta.len()) => {
                Some(read_index(&std::fs::read(path)?, &root)?)
            }
            Ok(_) => return Err(BAD_INDEX),
            Err(error) if error.kind() == io::ErrorKind::NotFound => None,
            Err(error) => return Err(error.into()),
        };
        Ok(Self {
            id: next_file_id(),
            root,
            access,
            index,
            opened: Default::default(),
        })
    }

    fn open(&self, path: &Path) -> Result<Arc<opm2::File>, Error> {
        let mut opened = self
            .opened
            .lock()
            .map_err(|_| Error::InvalidSource("package cache poisoned"))?;
        if let Some(file) = opened.get(path).and_then(Weak::upgrade) {
            return Ok(file);
        }
        let file = Arc::new(opm2::File::open(path, None, self.access)?);
        opened.insert(path.to_owned(), Arc::downgrade(&file));
        Ok(file)
    }

    pub fn select(
        &self,
        cache: &mut SelectionCache,
        target: i32,
        center: Option<i32>,
        tdb: JulianDate,
        known: &mut bool,
    ) -> Result<Option<Arc<opm2::File>>, Error> {
        if let Some(index) = &self.index {
            let Some(entries) = index.get(&target) else {
                return Ok(None);
            };
            *known = true;
            // Preserve split dates and give the newer fragment an overlapping
            // boundary exactly as in an explicitly ordered set of files.
            let Some(entry) = entries.iter().rev().find(|entry| {
                center.is_none_or(|c| c == entry.center) && entry.start <= tdb && tdb <= entry.end
            }) else {
                return Ok(None);
            };
            let file = if let Some(i) = cache
                .files
                .iter()
                .position(|(id, p, _)| *id == self.id && *p == entry.path)
            {
                let hit = cache.files.remove(i).unwrap();
                let file = hit.2.clone();
                cache.files.push_back(hit);
                file
            } else {
                let file = self.open(&entry.path)?;
                if cache.files.len() == 64 {
                    cache.files.pop_front();
                }
                cache
                    .files
                    .push_back((self.id, entry.path.clone(), file.clone()));
                file
            };
            if file.target != target || file.center != entry.center || !file.covers(tdb) {
                return Err(Error::InvalidSource(
                    "OPM2 index does not match the selected file",
                ));
            }
            return Ok(Some(file));
        }

        let bucket = tdb.parts().0.div_euclid(BUCKET_DAYS);
        for slot in [
            Slot::Full,
            Slot::Flat,
            Slot::Bucket(bucket),
            Slot::Bucket(bucket + 1),
            Slot::Bucket(bucket - 1),
        ] {
            if let Some(file) = self.slot(cache, target, slot)? {
                *known = true;
                if file.covers(tdb) && center.is_none_or(|c| c == file.center) {
                    return Ok(Some(file));
                }
                if matches!(slot, Slot::Full | Slot::Flat) {
                    return Ok(None); // An unsharded body has one declared data file.
                }
            }
        }
        Ok(None)
    }

    fn slot(
        &self,
        cache: &mut SelectionCache,
        target: i32,
        slot: Slot,
    ) -> Result<Option<Arc<opm2::File>>, Error> {
        let key = (self.id, target, slot);
        if let Some(i) = cache.slots.iter().position(|(k, _)| *k == key) {
            let hit = cache.slots.remove(i).unwrap();
            let file = hit.1.clone();
            cache.slots.push_back(hit);
            return Ok(file);
        }
        let name = stem(target);
        let path = match slot {
            Slot::Full => self.root.join(name).join("full.opm2"),
            Slot::Flat => self.root.join(format!("{name}.opm2")),
            Slot::Bucket(i) => self.root.join(name).join(format!("{i}.opm2")),
        };
        let file = optional(self.open(&path))?;
        if file.as_ref().is_some_and(|f| f.target != target) {
            return Err(Error::InvalidSource(
                "OPM2 file name does not match its target id",
            ));
        }
        if cache.slots.len() == 64 {
            cache.slots.pop_front();
        }
        cache.slots.push_back((key, file.clone()));
        Ok(file)
    }

    pub fn continuous(&self, cache: &mut SelectionCache, lo: JulianDate, hi: JulianDate) -> bool {
        let bracket = |start, end| start < lo && hi < end;
        let legs = [(3, 0), (10, 0), (301, 399)];
        if let Some(index) = &self.index {
            // A direct Earth entry changes the leg used to build a site.
            // Use the generic geometry path for such packages.
            return !index.contains_key(&399)
                && legs.into_iter().all(|(target, center)| {
                    index.get(&target).is_some_and(|entries| {
                        let mut entries = entries.iter().filter(|e| e.start <= hi && e.end >= lo);
                        entries
                            .next()
                            .is_some_and(|e| e.center == center && bracket(e.start, e.end))
                            && entries.next().is_none()
                    })
                });
        }
        // The naming bucket may select a different file at the seam. Never
        // interpolate across one, even if both nominal files overlap it.
        let bucket = lo.parts().0.div_euclid(BUCKET_DAYS);
        if hi.parts().0.div_euclid(BUCKET_DAYS) != bucket {
            return false;
        }
        if [
            Slot::Full,
            Slot::Flat,
            Slot::Bucket(bucket),
            Slot::Bucket(bucket + 1),
            Slot::Bucket(bucket - 1),
        ]
        .into_iter()
        .any(|slot| !matches!(self.slot(cache, 399, slot), Ok(None)))
        {
            return false;
        }
        legs.into_iter().all(|(target, center)| {
            for slot in [Slot::Full, Slot::Flat, Slot::Bucket(bucket)] {
                match self.slot(cache, target, slot) {
                    Ok(Some(f)) => {
                        return f.center == center && bracket(f.coverage.0, f.coverage.1)
                    }
                    Err(_) => return false,
                    Ok(None) => {}
                }
            }
            false
        })
    }
}

fn stem(target: i32) -> String {
    match target {
        1 => "mercury",
        2 => "venus",
        3 => "emb",
        4 => "mars",
        5 => "jupiter",
        6 => "saturn",
        7 => "uranus",
        8 => "neptune",
        9 => "pluto",
        10 => "sun",
        301 => "moon",
        399 => "earth",
        _ => return target.to_string(),
    }
    .to_owned()
}

fn field<const N: usize>(data: &[u8], offset: usize) -> Result<[u8; N], Error> {
    data.get(offset..offset.checked_add(N).ok_or(BAD_INDEX)?)
        .and_then(|v| v.try_into().ok())
        .ok_or(BAD_INDEX)
}

fn read_index(data: &[u8], root: &Path) -> Result<BTreeMap<i32, Vec<Entry>>, Error> {
    const RECORD: usize = 136; // Taiyin OPC1 v3 packed descriptor.
    if data.len() < 128
        || field::<4>(data, 0)? != *b"OPC1"
        || u32::from_le_bytes(field(data, 4)?) != 3
    {
        return Err(BAD_INDEX);
    }
    let count = u32::from_le_bytes(field(data, 12)?) as usize;
    let address =
        |offset| usize::try_from(u64::from_le_bytes(field(data, offset)?)).map_err(|_| BAD_INDEX);
    let records = address(16)?;
    let strings = address(24)?;
    let strings_end = strings.checked_add(address(32)?).ok_or(BAD_INDEX)?;
    let table = data.get(strings..strings_end).ok_or(BAD_INDEX)?;
    let end = records
        .checked_add(count.checked_mul(RECORD).ok_or(BAD_INDEX)?)
        .ok_or(BAD_INDEX)?;
    let records = data.get(records..end).ok_or(BAD_INDEX)?;
    let mut index = BTreeMap::<i32, Vec<Entry>>::new();
    for record in records.chunks_exact(RECORD) {
        if u32::from_le_bytes(field(record, 60)?) != 1
            || u32::from_le_bytes(field(record, 12)?) != 1
        {
            continue; // Only OPM2/J2000 records belong to an OPM2 mount.
        }
        let target = i32::from_le_bytes(field(record, 0)?);
        let center = i32::from_le_bytes(field(record, 4)?);
        let start = JulianDate::from_jd(f64::from_le_bytes(field(record, 16)?))?;
        let end = JulianDate::from_jd(f64::from_le_bytes(field(record, 24)?))?;
        let suffix = table
            .get(u32::from_le_bytes(field(record, 64)?) as usize..)
            .ok_or(BAD_INDEX)?;
        let end_of_text = suffix.iter().position(|&b| b == 0).ok_or(BAD_INDEX)?;
        let relative = std::str::from_utf8(&suffix[..end_of_text]).map_err(|_| BAD_INDEX)?;
        let path = Path::new(relative);
        if target == center
            || start >= end
            || relative.is_empty()
            || relative.contains('\\')
            || !path
                .components()
                .all(|part| matches!(part, Component::Normal(_)))
        {
            return Err(BAD_INDEX);
        }
        index.entry(target).or_default().push(Entry {
            center,
            path: root.join(path),
            start,
            end,
        });
    }
    if index.is_empty() {
        return Err(BAD_INDEX);
    }
    for entries in index.values_mut() {
        entries.sort_by(|a, b| {
            a.start
                .partial_cmp(&b.start)
                .expect("validated index dates")
        });
    }
    Ok(index)
}
