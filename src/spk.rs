use std::collections::{BTreeMap, BTreeSet};
#[cfg(test)]
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::Arc;

use crate::file_store::{Access, Backing};
use crate::{Epoch, Error, State};

mod extra;
use extra::{eval_type20, eval_type21, eval_type3, Type20Grid, TYPE21_TERMS};

const DAF_RECORD_BYTES: usize = 1024;
const SUMMARY_BYTES: usize = 40; // ND=2, NI=6 (two i32s per DAF word)
const MAX_TYPE2_RECORD_WORDS: u64 = 4096;
const CACHE_RECORDS: usize = 16;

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
enum Format {
    Type2 { init: f64, interval: f64 },
    Type3 { init: f64, interval: f64 },
    Type20(Type20Grid),
    Type21 { maxdim: usize, epochs: usize },
}

#[derive(Clone, Copy)]
pub(crate) struct Segment {
    pub center: i32,
    start: f64,
    end: f64,
    data_byte: u64,
    format: Format,
    words: u64,
    count: u64,
}

pub(crate) struct Kernel {
    file: Arc<Backing>,
    endian: Endian,
    targets: BTreeMap<i32, Vec<Segment>>,
    epoch_tables: Vec<Box<[f64]>>,
}

#[derive(Default)]
struct CachedRecord {
    key: Option<(u64, u64)>,
    bytes: Vec<u8>,
    words: Vec<f64>,
}

// Small per-ephemeris cache across all shared kernel files.
#[derive(Default)]
pub(crate) struct RecordCache {
    entries: [CachedRecord; CACHE_RECORDS],
    next: usize,
}

impl RecordCache {
    #[cfg(test)]
    fn read(
        &mut self,
        file: &mut (impl Read + Seek),
        offset: u64,
        size: usize,
    ) -> Result<&[u8], Error> {
        Ok(&self
            .read_with(0, offset, size, Endian::Little, |buffer| {
                read_at(file, offset, buffer)
            })?
            .bytes)
    }

    fn read_from(
        &mut self,
        file: &Backing,
        offset: u64,
        size: usize,
        endian: Endian,
    ) -> Result<&[f64], Error> {
        Ok(&self
            .read_with(file.id, offset, size, endian, |buffer| {
                file.read_exact_at(offset, buffer)?;
                Ok(())
            })?
            .words)
    }

    fn read_with(
        &mut self,
        file: u64,
        offset: u64,
        size: usize,
        endian: Endian,
        read: impl FnOnce(&mut [u8]) -> Result<(), Error>,
    ) -> Result<&CachedRecord, Error> {
        let key = Some((file, offset));
        if let Some(i) = self
            .entries
            .iter()
            .position(|entry| entry.key == key && entry.bytes.len() == size)
        {
            return Ok(&self.entries[i]);
        }

        let entry = &mut self.entries[self.next];
        entry.key = None; // Do not serve a partially overwritten record after an I/O error.
        entry.bytes.resize(size, 0);
        read(&mut entry.bytes)?;
        entry.words.clear();
        entry
            .words
            .extend((0..size / 8).map(|i| endian.f64(&entry.bytes, i * 8)));
        entry.key = key;
        self.next = (self.next + 1) % CACHE_RECORDS;
        Ok(entry)
    }
}

#[cfg(test)]
fn read_at(file: &mut (impl Read + Seek), offset: u64, buffer: &mut [u8]) -> Result<(), Error> {
    file.seek(SeekFrom::Start(offset))?;
    file.read_exact(buffer)?;
    Ok(())
}

fn whole(value: f64, min: u64, max: u64) -> Option<u64> {
    (value >= min as f64 && value <= max as f64 && value.fract() == 0.0).then_some(value as u64)
}

fn record_count(value: f64) -> Result<u64, Error> {
    whole(value, 1, i32::MAX as u64).ok_or(Error::InvalidSpk("invalid SPK record count"))
}

fn read_type21_epochs(
    file: &Backing,
    endian: Endian,
    mut offset: u64,
    count: u64,
) -> Result<Box<[f64]>, Error> {
    // The monotone epoch table is small relative to the coefficient records.
    // Read it once for binary search; coefficient records remain on-demand.
    let mut epochs = Vec::new();
    epochs
        .try_reserve_exact(count as usize)
        .map_err(|_| Error::InvalidSpk("cannot allocate Type 21 epoch table"))?;
    let mut last = f64::NEG_INFINITY;
    let mut raw = [0u8; 1024];
    let mut remaining = count as usize;
    while remaining != 0 {
        let n = remaining.min(raw.len() / 8);
        file.read_exact_at(offset, &mut raw[..n * 8])?;
        offset += n as u64 * 8;
        for j in 0..n {
            let epoch = endian.f64(&raw, j * 8);
            if !epoch.is_finite() || epoch <= last {
                return Err(Error::InvalidSpk("unordered or non-finite Type 21 epochs"));
            }
            epochs.push(epoch);
            last = epoch;
        }
        remaining -= n;
    }
    Ok(epochs.into_boxed_slice())
}

impl Kernel {
    pub fn open(path: &Path) -> Result<Self, Error> {
        Self::open_with_access(path, Access::Read)
    }

    pub fn open_with_access(path: &Path, access: Access) -> Result<Self, Error> {
        let file = Backing::open(path, access)?;
        let len = file.len();
        let max_record = len / DAF_RECORD_BYTES as u64;
        if max_record < 2 {
            return Err(Error::InvalidSpk("incomplete DAF file"));
        }
        let mut record = [0; DAF_RECORD_BYTES];
        file.read_exact_at(0, &mut record)?;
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
        let mut directory = [0; 56];
        let mut epoch_tables = Vec::new();
        loop {
            // Each summary record is followed by its corresponding name record.
            if current >= max_record || !visited.insert(current) {
                return Err(Error::InvalidSpk("invalid or cyclic DAF summary chain"));
            }
            file.read_exact_at((current - 1) * DAF_RECORD_BYTES as u64, &mut record)?;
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
                    || last_word < first_word
                    || last_word >= free
                {
                    return Err(Error::InvalidSpk("invalid segment coverage or data bounds"));
                }
                if !matches!(kind, 2 | 3 | 20 | 21) || frame != 1 {
                    return Err(Error::UnsupportedSegment {
                        target,
                        kind,
                        frame,
                    });
                }
                let data_byte = (first_word - 1) as u64 * 8;
                let size = (last_word - first_word + 1) as u64;
                let footer = match kind {
                    20 => 7,
                    21 => 2,
                    _ => 4,
                };
                if size <= footer {
                    return Err(Error::InvalidSpk("incomplete segment directory"));
                }
                let payload = size - footer;
                file.read_exact_at(
                    data_byte + payload * 8,
                    &mut directory[..footer as usize * 8],
                )?;
                let value = |i| endian.f64(&directory, i * 8);
                let count = record_count(value(footer as usize - 1))?;
                let (format, words) = match kind {
                    2 | 3 => {
                        let init = value(0);
                        let interval = value(1);
                        let components = if kind == 2 { 3 } else { 6 };
                        let limit = if kind == 2 {
                            MAX_TYPE2_RECORD_WORDS
                        } else {
                            2 + 6 * 128
                        };
                        let words = whole(value(2), 2 + components, limit)
                            .filter(|words| (words - 2) % components == 0)
                            .ok_or(Error::InvalidSpk("invalid SPK Chebyshev record size"))?;
                        if !init.is_finite()
                            || !interval.is_finite()
                            || interval <= 0.0
                            || words * count != payload
                        {
                            return Err(Error::InvalidSpk("invalid SPK Chebyshev directory"));
                        }
                        let format = if kind == 2 {
                            Format::Type2 { init, interval }
                        } else {
                            Format::Type3 { init, interval }
                        };
                        (format, words)
                    }
                    20 => {
                        let grid =
                            Type20Grid::new(value(0), value(1), value(2), value(3), value(4))?;
                        let words = whole(value(5), 6, 3 * (128 + 1))
                            .filter(|words| words % 3 == 0 && words * count == payload)
                            .ok_or(Error::InvalidSpk("invalid Type 20 record size"))?;
                        (Format::Type20(grid), words)
                    }
                    21 => {
                        let maxdim = whole(value(0), 1, TYPE21_TERMS as u64)
                            .ok_or(Error::InvalidSpk("invalid Type 21 difference-line size"))?
                            as usize;
                        let words = (4 * maxdim + 11) as u64;
                        if (words + 1) * count + count / 100 != payload {
                            return Err(Error::InvalidSpk("invalid Type 21 directory"));
                        }
                        let epochs = epoch_tables.len();
                        let table = read_type21_epochs(
                            &file,
                            endian,
                            data_byte + words * count * 8,
                            count,
                        )?;
                        if end > *table.last().unwrap() {
                            return Err(Error::InvalidSpk(
                                "Type 21 epochs do not cover segment end",
                            ));
                        }
                        epoch_tables.push(table);
                        (Format::Type21 { maxdim, epochs }, words)
                    }
                    _ => unreachable!(),
                };
                targets.entry(target).or_default().push(Segment {
                    center,
                    start,
                    end,
                    data_byte,
                    format,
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
            epoch_tables,
        })
    }

    pub fn contains(&self, target: i32) -> bool {
        self.targets.contains_key(&target)
    }

    pub fn segment(&self, target: i32, et: Epoch) -> Option<Segment> {
        self.segment_for(target, None, et)
    }

    pub fn segment_for(&self, target: i32, center: Option<i32>, et: Epoch) -> Option<Segment> {
        self.targets.get(&target)?.iter().rev().copied().find(|s| {
            center.is_none_or(|c| c == s.center)
                && et.seconds_from(s.start) >= 0.0
                && et.seconds_from(s.end) <= 0.0
        })
    }

    pub fn evaluate<const ACCEL: bool>(
        &self,
        s: Segment,
        et: Epoch,
        records: &mut RecordCache,
    ) -> Result<(State, [f64; 3]), Error> {
        self.evaluate_components::<true, ACCEL>(s, et, records)
    }

    pub(crate) fn evaluate_components<const VELOCITY: bool, const ACCEL: bool>(
        &self,
        s: Segment,
        et: Epoch,
        records: &mut RecordCache,
    ) -> Result<(State, [f64; 3]), Error> {
        debug_assert!(!ACCEL || VELOCITY);
        let rec = match s.format {
            Format::Type2 { init, interval } | Format::Type3 { init, interval } => {
                record_index(init, interval, s.count, et)
            }
            Format::Type20(grid) => grid.record_index(s.count, et)?,
            Format::Type21 { maxdim, epochs } => {
                let state = self.evaluate_type21::<VELOCITY>(s, maxdim, epochs, et, records)?;
                let acceleration = if ACCEL {
                    // Same 0.001-day velocity stencil as the C++ SPK reader.
                    self.type21_acceleration(s, maxdim, epochs, et, state, records)?
                } else {
                    [0.0; 3]
                };
                return checked_state(state, acceleration);
            }
        };
        let bytes = (s.words * 8) as usize;
        let record = records.read_from(
            &self.file,
            s.data_byte + rec * bytes as u64,
            bytes,
            self.endian,
        )?;
        let word = |i| record[i];
        if let Format::Type20(grid) = s.format {
            let (state, acceleration) =
                eval_type20::<VELOCITY, ACCEL>(word, s.words as usize, grid, rec, et)?;
            return checked_state(state, acceleration);
        }
        let mid = record[0];
        let radius = record[1];
        let x = et.seconds_from(mid) / radius;
        if !radius.is_finite() || radius <= 0.0 || !x.is_finite() || x.abs() > 1.0 + 1e-12 {
            return Err(Error::InvalidSpk(
                "epoch does not lie in the selected Chebyshev record",
            ));
        }
        if matches!(s.format, Format::Type3 { .. }) {
            let (state, acceleration) =
                eval_type3::<VELOCITY, ACCEL>(word, (s.words as usize - 2) / 6, x, radius);
            return checked_state(state, acceleration);
        }
        let n = (s.words as usize - 2) / 3;
        let mut out = State::default();
        let mut acceleration = [0.0; 3];
        for (axis, acc) in acceleration.iter_mut().enumerate() {
            let offset = 2 + axis * n;
            let coeff = |i| record[offset + i];
            let (position, derivative, second) =
                chebyshev_components::<VELOCITY, ACCEL>(n, coeff, x);
            let velocity = if VELOCITY { derivative / radius } else { 0.0 };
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

    fn evaluate_type21<const VELOCITY: bool>(
        &self,
        s: Segment,
        maxdim: usize,
        epochs: usize,
        et: Epoch,
        records: &mut RecordCache,
    ) -> Result<State, Error> {
        // A tag is the final epoch of its record: use the first tag >= ET.
        let index = self.epoch_tables[epochs].partition_point(|&end| et.seconds_from(end) > 0.0);
        let bytes = (s.words * 8) as usize;
        if index as u64 >= s.count {
            return Err(Error::InvalidSpk("epoch after last Type 21 record"));
        }
        let record = records.read_from(
            &self.file,
            s.data_byte + index as u64 * bytes as u64,
            bytes,
            self.endian,
        )?;
        eval_type21::<VELOCITY>(|i| record[i], maxdim, et)
    }

    fn type21_acceleration(
        &self,
        s: Segment,
        maxdim: usize,
        epochs: usize,
        et: Epoch,
        current: State,
        records: &mut RecordCache,
    ) -> Result<[f64; 3], Error> {
        const STEP: f64 = 86.4;
        let before = et.seconds_from(s.start);
        let after = -et.seconds_from(s.end);
        let (left, right, span) = if before >= STEP && after >= STEP {
            (
                self.evaluate_type21::<true>(s, maxdim, epochs, et.shifted(-STEP), records)?,
                self.evaluate_type21::<true>(s, maxdim, epochs, et.shifted(STEP), records)?,
                2.0 * STEP,
            )
        } else if after > 0.0 && before <= after {
            let h = STEP.min(after);
            let next = if h == after {
                Epoch::from_seconds(s.end)
            } else {
                et.shifted(h)
            };
            (
                current,
                self.evaluate_type21::<true>(s, maxdim, epochs, next, records)?,
                h,
            )
        } else if before > 0.0 {
            let h = STEP.min(before);
            let prev = if h == before {
                Epoch::from_seconds(s.start)
            } else {
                et.shifted(-h)
            };
            (
                self.evaluate_type21::<true>(s, maxdim, epochs, prev, records)?,
                current,
                h,
            )
        } else {
            return Err(Error::InvalidSpk(
                "Type 21 acceleration requires a nonzero segment interval",
            ));
        };
        Ok(std::array::from_fn(|i| {
            (right.velocity_km_s[i] - left.velocity_km_s[i]) / span
        }))
    }
}

fn checked_state(state: State, acceleration: [f64; 3]) -> Result<(State, [f64; 3]), Error> {
    if state
        .position_km
        .into_iter()
        .chain(state.velocity_km_s)
        .chain(acceleration)
        .all(f64::is_finite)
    {
        Ok((state, acceleration))
    } else {
        Err(Error::InvalidSpk("non-finite SPK state"))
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

#[cfg(test)]
fn chebyshev_derivatives<const ACCEL: bool>(
    n: usize,
    coeff: impl Fn(usize) -> f64,
    x: f64,
) -> (f64, f64, f64) {
    chebyshev_components::<true, ACCEL>(n, coeff, x)
}

fn chebyshev_components<const VELOCITY: bool, const ACCEL: bool>(
    n: usize,
    coeff: impl Fn(usize) -> f64,
    x: f64,
) -> (f64, f64, f64) {
    let (mut b1, mut b2, mut d1, mut d2) = (0.0, 0.0, 0.0, 0.0);
    let (mut a1, mut a2) = (0.0, 0.0);
    for i in (1..n).rev() {
        let b = coeff(i) + (2.0 * x) * b1 - b2;
        if VELOCITY {
            let d = 2.0 * b1 + (2.0 * x) * d1 - d2;
            if ACCEL {
                (a1, a2) = (4.0 * d1 + (2.0 * x) * a1 - a2, a1);
            }
            (d1, d2) = (d, d1);
        }
        (b1, b2) = (b, b1);
    }
    (
        coeff(0) + x * b1 - b2,
        if VELOCITY { b1 + x * d1 - d2 } else { 0.0 },
        if VELOCITY {
            2.0 * d1 + x * a1 - a2
        } else {
            0.0
        },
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
        for offset in 2..CACHE_RECORDS as u64 - 1 {
            assert_eq!(cache.read(&mut file, offset, 1).unwrap(), [offset as u8]);
        }
        assert_eq!(file.seeks, CACHE_RECORDS);
        cache.read(&mut file, 32, 3).unwrap();
        // The oldest range was evicted, but another range at that offset remains.
        assert_eq!(cache.read(&mut file, 0, 3).unwrap(), [0, 1, 2]);
        assert_eq!(cache.read(&mut file, 0, 2).unwrap(), [0, 1]);
        assert_eq!(file.seeks, CACHE_RECORDS + 2);
    }

    #[test]
    fn record_cache_does_not_keep_partial_reads() {
        let len = CACHE_RECORDS as u64 + 1;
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
        assert_eq!(file.seeks, CACHE_RECORDS + 3);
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
