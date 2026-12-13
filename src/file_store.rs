//! Shared immutable backing files. Decoded records never live here.

use std::collections::HashMap;
use std::fs::{File, Metadata};
use std::io::{self, Read, Seek, SeekFrom};
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock, Weak};
use std::time::SystemTime;

use memmap2::{Mmap, MmapOptions};

#[derive(Clone, Copy, Debug, Default, Eq, Hash, PartialEq)]
pub(crate) enum Access {
    #[default]
    Read,
    // Only construct this access mode behind the public unsafe API.
    Mapped,
}

enum Storage {
    Reader(Mutex<File>),
    Map(Mmap),
}

pub(crate) struct Backing {
    pub id: u64,
    len: u64,
    storage: Storage,
}

/// Complete read-only catalog bytes, shared when file-backed.
pub(crate) enum CatalogBytes {
    Owned(Vec<u8>),
    Mapped(Arc<Backing>),
}

impl CatalogBytes {
    pub fn open(path: &Path, access: Access) -> io::Result<Self> {
        Ok(match access {
            Access::Read => Self::Owned(std::fs::read(path)?),
            Access::Mapped => Self::Mapped(Backing::open(path, access)?),
        })
    }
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

#[derive(Eq, Hash, PartialEq)]
struct FileVersion {
    len: u64,
    modified: Option<SystemTime>,
    #[cfg(unix)]
    inode: (u64, u64),
}

impl FileVersion {
    fn new(metadata: &Metadata) -> Self {
        #[cfg(unix)]
        use std::os::unix::fs::MetadataExt;
        Self {
            len: metadata.len(),
            modified: metadata.modified().ok(),
            #[cfg(unix)]
            inode: (metadata.dev(), metadata.ino()),
        }
    }
}

type Entries = HashMap<(PathBuf, Access, FileVersion), Weak<Backing>>;
static FILES: OnceLock<Mutex<Entries>> = OnceLock::new();
static NEXT_ID: AtomicU64 = AtomicU64::new(1);

pub(crate) fn next_file_id() -> u64 {
    NEXT_ID.fetch_add(1, Ordering::Relaxed)
}

fn unavailable() -> io::Error {
    io::Error::other("ephemeris file cache lock poisoned")
}

impl Backing {
    pub fn open(path: &Path, access: Access) -> io::Result<Arc<Self>> {
        let path = path.canonicalize()?;
        let version = FileVersion::new(&path.metadata()?);
        let mut cache = FILES
            .get_or_init(Default::default)
            .lock()
            .map_err(|_| unavailable())?;
        let mut key = (path, access, version);
        if let Some(existing) = cache.get(&key).and_then(Weak::upgrade) {
            return Ok(existing);
        }
        if cache.len() >= 256 {
            cache.retain(|_, backing| backing.strong_count() != 0);
        }
        let file = File::open(&key.0)?;
        // The path can have been atomically replaced between stat and open.
        key.2 = FileVersion::new(&file.metadata()?);
        if let Some(existing) = cache.get(&key).and_then(Weak::upgrade) {
            return Ok(existing);
        }
        let len = key.2.len;
        let storage = match access {
            Access::Read => Storage::Reader(Mutex::new(file)),
            Access::Mapped => {
                // SAFETY: the caller of the public mmap entry point
                // guarantees the backing file is immutable while in use.
                Storage::Map(unsafe { MmapOptions::new().map(&file)? })
            }
        };
        let backing = Arc::new(Self {
            id: next_file_id(),
            len,
            storage,
        });
        cache.insert(key, Arc::downgrade(&backing));
        Ok(backing)
    }

    pub fn len(&self) -> u64 {
        self.len
    }

    pub fn mapping(&self) -> Option<&[u8]> {
        match &self.storage {
            Storage::Map(map) => Some(map),
            Storage::Reader(_) => None,
        }
    }

    pub fn read_exact_at(&self, n: u64, dst: &mut [u8]) -> io::Result<()> {
        if n.checked_add(dst.len() as u64)
            .is_none_or(|end| end > self.len)
        {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        match &self.storage {
            Storage::Map(map) => dst.copy_from_slice(&map[n as usize..n as usize + dst.len()]),
            Storage::Reader(file) => {
                let mut file = file.lock().map_err(|_| unavailable())?;
                file.seek(SeekFrom::Start(n))?;
                file.read_exact(dst)?;
            }
        }
        Ok(())
    }

    pub fn bytes(&self, n: u64, len: usize) -> io::Result<std::borrow::Cow<'_, [u8]>> {
        if n.checked_add(len as u64).is_none_or(|end| end > self.len) {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        if let Some(map) = self.mapping() {
            return Ok(std::borrow::Cow::Borrowed(
                &map[n as usize..n as usize + len],
            ));
        }
        let mut buffer = Vec::new();
        buffer.try_reserve_exact(len).map_err(io::Error::other)?;
        buffer.resize(len, 0);
        self.read_exact_at(n, &mut buffer)?;
        Ok(std::borrow::Cow::Owned(buffer))
    }
}
