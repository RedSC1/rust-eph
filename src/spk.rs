use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use crate::{Epoch, Error, State};

const DAF_RECORD_BYTES: usize = 1024;
const SUMMARY_BYTES: usize = 40; // ND=2, NI=6 (two i32s per DAF word)
const MAX_TYPE2_RECORD_WORDS: u64 = 4096;
const TYPE2_CACHE_RECORDS: usize = 16;

#[derive(Clone, Copy)]
enum Endian {
    Little,
    Big,
}

impl Endian {
    fn i32(self, bytes: &[u8], offset: usize) -> i32 {
        let value = bytes[offset..offset + 4].try_into().unwrap();
        match self {
            Self::Little => i32::from_le_bytes(value),
            Self::Big => i32::from_be_bytes(value),
        }
    }

    fn f64(self, bytes: &[u8], offset: usize) -> f64 {
        let value = bytes[offset..offset + 8].try_into().unwrap();
        match self {
            Self::Little => f64::from_le_bytes(value),
            Self::Big => f64::from_be_bytes(value),
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Segment {
    pub center: i32,
    start: f64,
    end: f64,
    data_byte: u64,
    init: f64,
    interval: f64,
    words: u64,
    count: u64,
}

pub(crate) struct Kernel {
    file: File,
    endian: Endian,
    targets: BTreeMap<i32, Vec<Segment>>,
    records: RecordCache,
}

#[derive(Default)]
struct CachedRecord {
    offset: Option<u64>,
    bytes: Vec<u8>,
}

// One small cache per open file. Key by the exact byte range after selecting
// the SPK segment and record normally; only the file read is skipped on a hit.
#[derive(Default)]
struct RecordCache {
    entries: [CachedRecord; TYPE2_CACHE_RECORDS],
    next: usize,
}

impl RecordCache {
    fn read(
        &mut self,
        file: &mut (impl Read + Seek),
        offset: u64,
        size: usize,
    ) -> Result<&[u8], Error> {
        if let Some(i) = self
            .entries
            .iter()
            .position(|entry| entry.offset == Some(offset) && entry.bytes.len() == size)
        {
            return Ok(&self.entries[i].bytes);
        }

        let entry = &mut self.entries[self.next];
        entry.offset = None; // Do not serve a partially overwritten record after an I/O error.
        entry.bytes.resize(size, 0);
        read_at(file, offset, &mut entry.bytes)?;
        entry.offset = Some(offset);
        self.next = (self.next + 1) % TYPE2_CACHE_RECORDS;
        Ok(&entry.bytes)
    }
}

fn read_at(file: &mut (impl Read + Seek), offset: u64, buffer: &mut [u8]) -> Result<(), Error> {
    file.seek(SeekFrom::Start(offset))?;
    file.read_exact(buffer)?;
    Ok(())
}

fn whole(value: f64, min: u64, max: u64) -> Option<u64> {
    (value >= min as f64 && value <= max as f64 && value.fract() == 0.0).then_some(value as u64)
}

impl Kernel {
    pub fn open(path: &Path) -> Result<Self, Error> {
        let mut file = File::open(path)?;
        let len = file.metadata()?.len();
        let max_record = len / DAF_RECORD_BYTES as u64;
        if max_record < 2 {
            return Err(Error::InvalidSpk("incomplete DAF file"));
        }
        let mut record = [0; DAF_RECORD_BYTES];
        read_at(&mut file, 0, &mut record)?;
        if &record[..8] != b"DAF/SPK " {
            return Err(Error::InvalidSpk("expected a DAF/SPK file"));
        }
        let endian = match &record[88..96] {
            b"LTL-IEEE" => Endian::Little,
            b"BIG-IEEE" => Endian::Big,
            _ => return Err(Error::InvalidSpk("expected an IEEE DAF encoding")),
        };
        if endian.i32(&record, 8) != 2 || endian.i32(&record, 12) != 6 {
            return Err(Error::InvalidSpk("expected SPK summary dimensions 2/6"));
        }
        let first = i64::from(endian.i32(&record, 76));
        let last = i64::from(endian.i32(&record, 80));
        let free = i64::from(endian.i32(&record, 84));
        if first < 2 || last < 2 || free < 1 || (free - 1) as u64 > len / 8 {
            return Err(Error::InvalidSpk("invalid DAF file addresses"));
        }
        let mut visited = BTreeSet::new();
        let mut current = first as u64;
        let mut previous = 0;
        let mut targets: BTreeMap<i32, Vec<Segment>> = BTreeMap::new();
        let mut directory = [0; 32];
        loop {
            // Each summary record is followed by its corresponding name record.
            if current >= max_record || !visited.insert(current) {
                return Err(Error::InvalidSpk("invalid or cyclic DAF summary chain"));
            }
            read_at(
                &mut file,
                (current - 1) * DAF_RECORD_BYTES as u64,
                &mut record,
            )?;
            let next = whole(endian.f64(&record, 0), 0, max_record)
                .filter(|&n| n != 1)
                .ok_or(Error::InvalidSpk("invalid next DAF summary record"))?;
            if endian.f64(&record, 8) != previous as f64 {
                return Err(Error::InvalidSpk("inconsistent DAF summary links"));
            }
            let count = whole(
                endian.f64(&record, 16),
                0,
                ((DAF_RECORD_BYTES - 24) / SUMMARY_BYTES) as u64,
            )
            .ok_or(Error::InvalidSpk("invalid DAF summary count"))?;
            for i in 0..count as usize {
                let at = 24 + i * SUMMARY_BYTES;
                let start = endian.f64(&record, at);
                let end = endian.f64(&record, at + 8);
                let target = endian.i32(&record, at + 16);
                let center = endian.i32(&record, at + 20);
                let frame = endian.i32(&record, at + 24);
                let kind = endian.i32(&record, at + 28);
                let first_word = i64::from(endian.i32(&record, at + 32));
                let last_word = i64::from(endian.i32(&record, at + 36));
                if !start.is_finite()
                    || !end.is_finite()
                    || start > end
                    || first_word < 1
                    || last_word - first_word + 1 < 9
                    || last_word >= free
                {
                    return Err(Error::InvalidSpk("invalid segment coverage or data bounds"));
                }
                if kind != 2 || frame != 1 {
                    return Err(Error::UnsupportedSegment {
                        target,
                        kind,
                        frame,
                    });
                }
                // Addresses in the descriptor are inclusive and one-based.
                read_at(&mut file, (last_word - 4) as u64 * 8, &mut directory)?;
                let init = endian.f64(&directory, 0);
                let interval = endian.f64(&directory, 8);
                let words = whole(endian.f64(&directory, 16), 5, MAX_TYPE2_RECORD_WORDS)
                    .filter(|&words| (words - 2) % 3 == 0)
                    .ok_or(Error::InvalidSpk("invalid Type 2 record size"))?;
                let count = whole(endian.f64(&directory, 24), 1, i32::MAX as u64)
                    .ok_or(Error::InvalidSpk("invalid Type 2 record count"))?;
                if !init.is_finite()
                    || !interval.is_finite()
                    || interval <= 0.0
                    || words * count != (last_word - first_word + 1 - 4) as u64
                {
                    return Err(Error::InvalidSpk("invalid Type 2 directory"));
                }
                targets.entry(target).or_default().push(Segment {
                    center,
                    start,
                    end,
                    data_byte: (first_word - 1) as u64 * 8,
                    init,
                    interval,
                    words,
                    count,
                });
            }
            if next == 0 {
                if current != last as u64 || targets.is_empty() {
                    return Err(Error::InvalidSpk("missing DAF summary records"));
                }
                break;
            }
            previous = current;
            current = next;
        }
        Ok(Self {
            file,
            endian,
            targets,
            records: RecordCache::default(),
        })
    }

    pub fn contains(&self, target: i32) -> bool {
        self.targets.contains_key(&target)
    }

    pub fn segment(&self, target: i32, et: Epoch) -> Option<Segment> {
        self.targets
            .get(&target)?
            .iter()
            .rev()
            .copied()
            .find(|s| et.seconds_from(s.start) >= 0.0 && et.seconds_from(s.end) <= 0.0)
    }

    pub fn evaluate<const ACCEL: bool>(
        &mut self,
        s: Segment,
        et: Epoch,
    ) -> Result<(State, [f64; 3]), Error> {
        let rec = record_index(s.init, s.interval, s.count, et);
        let bytes = (s.words * 8) as usize;
        let record = self
            .records
            .read(&mut self.file, s.data_byte + rec * bytes as u64, bytes)?;
        let mid = self.endian.f64(record, 0);
        let radius = self.endian.f64(record, 8);
        let x = et.seconds_from(mid) / radius;
        if !radius.is_finite() || radius <= 0.0 || !x.is_finite() || x.abs() > 1.0 + 1e-12 {
            return Err(Error::InvalidSpk(
                "epoch does not lie in the selected Type 2 record",
            ));
        }
        let n = (s.words as usize - 2) / 3;
        let mut out = State::default();
        let mut acceleration = [0.0; 3];
        for (axis, acc) in acceleration.iter_mut().enumerate() {
            let offset = 16 + axis * n * 8;
            let coeff = |i| self.endian.f64(record, offset + i * 8);
            let (position, derivative, second) = chebyshev_derivatives::<ACCEL>(n, coeff, x);
            let velocity = derivative / radius;
            if ACCEL {
                *acc = second / (radius * radius);
            }
            if !position.is_finite() || !velocity.is_finite() || !acc.is_finite() {
                return Err(Error::InvalidSpk("non-finite Chebyshev state"));
            }
            out.position_km[axis] = position;
            out.velocity_km_s[axis] = velocity;
        }
        Ok((out, acceleration))
    }
}

fn record_index(init: f64, interval: f64, count: u64, et: Epoch) -> u64 {
    let mut idx = ((et.seconds_from(init) / interval) as u64).min(count - 1);
    // Subtracting a remote INIT can round an epoch across a seam. Check the
    // estimated record against its absolute boundary before evaluating it.
    if idx > 0 && et.seconds_from((idx as f64).mul_add(interval, init)) < 0.0 {
        idx -= 1;
    } else if idx + 1 < count && et.seconds_from(((idx + 1) as f64).mul_add(interval, init)) >= 0.0
    {
        idx += 1;
    }
    idx
}

fn chebyshev_derivatives<const ACCEL: bool>(
    n: usize,
    coeff: impl Fn(usize) -> f64,
    x: f64,
) -> (f64, f64, f64) {
    let (mut b1, mut b2, mut d1, mut d2) = (0.0, 0.0, 0.0, 0.0);
    let (mut a1, mut a2) = (0.0, 0.0);
    for i in (1..n).rev() {
        let b = coeff(i) + (2.0 * x) * b1 - b2;
        let d = 2.0 * b1 + (2.0 * x) * d1 - d2;
        if ACCEL {
            (a1, a2) = (4.0 * d1 + (2.0 * x) * a1 - a2, a1);
        }
        (b1, b2, d1, d2) = (b, b1, d, d1);
    }
    (
        coeff(0) + x * b1 - b2,
        b1 + x * d1 - d2,
        2.0 * d1 + x * a1 - a2,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Cursor, Result as IoResult};

    struct CountedReader {
        data: Cursor<Vec<u8>>,
        seeks: usize,
    }

    impl Read for CountedReader {
        fn read(&mut self, output: &mut [u8]) -> IoResult<usize> {
            self.data.read(output)
        }
    }

    impl Seek for CountedReader {
        fn seek(&mut self, pos: SeekFrom) -> IoResult<u64> {
            self.seeks += 1;
            self.data.seek(pos)
        }
    }

    #[test]
    fn neighboring_records_stay_cached_when_epochs_cross_the_seam() {
        let mut file = CountedReader {
            data: Cursor::new((0..16).collect()),
            seeks: 0,
        };
        let mut cache = RecordCache::default();
        for _ in 0..32 {
            assert_eq!(
                cache.read(&mut file, 0, 8).unwrap(),
                [0, 1, 2, 3, 4, 5, 6, 7]
            );
            assert_eq!(
                cache.read(&mut file, 8, 8).unwrap(),
                [8, 9, 10, 11, 12, 13, 14, 15]
            );
        }
        assert_eq!(file.seeks, 2);
    }

    #[test]
    fn record_cache_keys_on_exact_range_and_has_bounded_capacity() {
        let mut file = CountedReader {
            data: Cursor::new((0..64).collect()),
            seeks: 0,
        };
        let mut cache = RecordCache::default();
        assert_eq!(cache.read(&mut file, 0, 2).unwrap(), [0, 1]);
        assert_eq!(cache.read(&mut file, 0, 3).unwrap(), [0, 1, 2]);
        assert_eq!(cache.read(&mut file, 1, 2).unwrap(), [1, 2]);
        assert_eq!(cache.read(&mut file, 0, 2).unwrap(), [0, 1]);
        assert_eq!(file.seeks, 3);
        for offset in 2..TYPE2_CACHE_RECORDS as u64 - 1 {
            assert_eq!(cache.read(&mut file, offset, 1).unwrap(), [offset as u8]);
        }
        assert_eq!(file.seeks, TYPE2_CACHE_RECORDS);
        cache.read(&mut file, 32, 3).unwrap();
        // The oldest range was evicted, but another range at that offset remains.
        assert_eq!(cache.read(&mut file, 0, 3).unwrap(), [0, 1, 2]);
        assert_eq!(cache.read(&mut file, 0, 2).unwrap(), [0, 1]);
        assert_eq!(file.seeks, TYPE2_CACHE_RECORDS + 2);
    }

    #[test]
    fn record_cache_does_not_keep_partial_reads() {
        let len = TYPE2_CACHE_RECORDS as u64 + 1;
        let mut file = CountedReader {
            data: Cursor::new((0..len as u8).collect()),
            seeks: 0,
        };
        let mut cache = RecordCache::default();
        for offset in 0..len - 1 {
            cache.read(&mut file, offset, 2).unwrap();
        }
        for _ in 0..2 {
            assert!(matches!(
                cache.read(&mut file, len - 1, 2),
                Err(Error::Io(_))
            ));
        }
        assert_eq!(cache.read(&mut file, 0, 2).unwrap(), [0, 1]);
        assert_eq!(file.seeks, TYPE2_CACHE_RECORDS + 3);
    }

    #[test]
    fn clenshaw_derivative_and_constant() {
        let x = 0.25;
        let c = [2.0, 3.0, 5.0];
        assert_eq!(
            chebyshev_derivatives::<true>(c.len(), |i| c[i], x),
            (-1.625, 8.0, 20.0)
        );
        assert_eq!(
            chebyshev_derivatives::<true>(1, |_| 5.0, x),
            (5.0, 0.0, 0.0)
        );
    }

    #[test]
    fn seam_below_zero_survives_subtracting_a_remote_init() {
        let init = -479_654_827_200.0;
        let interval = 86400.0;
        let seam_index = 5_551_561;
        let seam = init + seam_index as f64 * interval;
        assert_eq!((seam - 1e-6) - init, seam - init);
        assert_eq!(
            record_index(
                init,
                interval,
                seam_index + 2,
                Epoch::from_seconds(seam - 1e-6)
            ),
            seam_index - 1
        );
        assert_eq!(
            record_index(init, interval, seam_index + 2, Epoch::from_seconds(seam)),
            seam_index
        );
        assert_eq!(
            record_index(
                init,
                interval,
                seam_index + 2,
                Epoch::from_seconds(seam + 1e-6)
            ),
            seam_index
        );
        let remote = init + 3.0 * interval;
        assert_eq!(remote - 1e-6, remote);
        let precise = Epoch::from_seconds(remote).shifted(-1e-6);
        assert_eq!(record_index(init, interval, 4, precise), 2);
    }
}
