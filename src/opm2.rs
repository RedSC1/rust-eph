//! OPM2 v1 reader and position/velocity evaluator.
//! Formulae and subdivision follow Taiyin's src/opm2.cpp (Apache-2.0).

use std::collections::BTreeMap;
use std::path::Path;

use crate::{Error, JplRelease, JulianDate, State};

const DAY: f64 = 86_400.0;
const BOUNDARY_TOLERANCE_DAYS: f64 = 1e-9;
const GRID_MISMATCH: &str = "declared coverage does not match segment grid";
const EARTH_MOON_MASS_RATIO: f64 = 81.300_568_221_497_22;
const BAD: Error = Error::InvalidOpm2("invalid or truncated section");
type Vec3 = [f64; 3];
type Sections<'a> = BTreeMap<[u8; 4], &'a [u8]>;

fn bytes<const N: usize>(data: &[u8], i: usize) -> Result<[u8; N], Error> {
    data.get(i..i.checked_add(N).ok_or(BAD)?)
        .and_then(|v| v.try_into().ok())
        .ok_or(BAD)
}

fn u16_at(b: &[u8], i: usize) -> Result<u16, Error> {
    Ok(u16::from_le_bytes(bytes(b, i)?))
}
fn u32_at(b: &[u8], i: usize) -> Result<u32, Error> {
    Ok(u32::from_le_bytes(bytes(b, i)?))
}
fn u64_at(b: &[u8], i: usize) -> Result<u64, Error> {
    Ok(u64::from_le_bytes(bytes(b, i)?))
}
fn usize_at(b: &[u8], i: usize) -> Result<usize, Error> {
    usize::try_from(u64_at(b, i)?).map_err(|_| BAD)
}
fn finite_at(b: &[u8], i: usize) -> Result<f64, Error> {
    let value = f64::from_le_bytes(bytes(b, i)?);
    if value.is_finite() {
        Ok(value)
    } else {
        Err(BAD)
    }
}
fn floats(b: &[u8]) -> Result<Vec<f64>, Error> {
    if !b.len().is_multiple_of(8) {
        return Err(BAD);
    }
    (0..b.len()).step_by(8).map(|i| finite_at(b, i)).collect()
}

fn read_sections(raw: &[u8]) -> Result<(u32, Sections<'_>), Error> {
    if raw.get(..4) != Some(b"OPM2") {
        return Err(Error::InvalidOpm2("expected an uncompressed OPM2 file"));
    }
    let header = u16_at(raw, 4)? as usize;
    let version = u16_at(raw, 6)?;
    if version != 1 {
        return Err(Error::UnsupportedOpm2(
            "container version",
            u32::from(version),
        ));
    }
    let table = usize_at(raw, 12)?;
    let count = u32_at(raw, 20)? as usize;
    if header < 28 || table < header || !(1..=1024).contains(&count) {
        return Err(BAD);
    }
    raw.get(table..table.checked_add(count * 32).ok_or(BAD)?)
        .ok_or(BAD)?;
    let mut sections = BTreeMap::new();
    for k in 0..count {
        let entry = table + k * 32;
        let name = bytes(raw, entry)?;
        let start = usize_at(raw, entry + 8)?;
        let len = usize_at(raw, entry + 16)?;
        let payload = raw
            .get(start..start.checked_add(len).ok_or(BAD)?)
            .ok_or(BAD)?;
        if sections.insert(name, payload).is_some() {
            return Err(Error::InvalidOpm2("duplicate section"));
        }
    }
    Ok((u32_at(raw, 24)?, sections))
}

struct Bits<'a> {
    bytes: &'a [u8],
    next: usize,
    value: u128,
    count: u32,
}

impl<'a> Bits<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            next: 0,
            value: 0,
            count: 0,
        }
    }

    fn signed(&mut self, width: u32) -> Result<i64, Error> {
        // Coefficients are LSB-first; 63 bits may start inside a byte.
        while self.count < width {
            self.value |= u128::from(*self.bytes.get(self.next).ok_or(BAD)?) << self.count;
            self.next += 1;
            self.count += 8;
        }
        let unsigned = (self.value & ((1_u128 << width) - 1)) as u64;
        self.value >>= width;
        self.count -= width;
        Ok((unsigned >> 1) as i64 ^ -((unsigned & 1) as i64))
    }
}

fn coefficients(
    payload: &[u8],
    steps: &[f64],
    reference: Option<&[f64]>,
    segments: usize,
) -> Result<Vec<f64>, Error> {
    let count = steps.len();
    if u16_at(payload, 0)? != 3
        || u16_at(payload, 2)? as usize != count
        || u32_at(payload, 4)? as usize != 3 * count
    {
        return Err(BAD);
    }
    let width_start = usize_at(payload, 8)?;
    let width_end = width_start.checked_add(3 * count).ok_or(BAD)?;
    let packed_start = usize_at(payload, 16)?;
    if width_start < 24 || width_end > packed_start {
        return Err(BAD);
    }
    let widths = payload.get(width_start..width_end).ok_or(BAD)?;
    let packed = payload.get(packed_start..).ok_or(BAD)?;
    let mut lengths = [0; 3];
    for axis in 0..3 {
        let w = &widths[axis * count..(axis + 1) * count];
        if !w.iter().all(|b| (1..=63).contains(b)) {
            return Err(BAD);
        }
        lengths[axis] = w
            .iter()
            .map(|&b| usize::from(b))
            .sum::<usize>()
            .checked_mul(segments)
            .ok_or(BAD)?
            .div_ceil(8);
    }
    if lengths
        .iter()
        .try_fold(0_usize, |sum, &x| sum.checked_add(x))
        != Some(packed.len())
    {
        return Err(BAD);
    }
    let len = (3 * count).checked_mul(segments).ok_or(BAD)?;
    let mut output = Vec::new();
    output
        .try_reserve_exact(len)
        .map_err(|_| Error::InvalidOpm2("coefficient allocation failed"))?;
    output.resize(len, 0.0);
    let mut start = 0;
    for axis in 0..3 {
        let end = start + lengths[axis];
        let mut reader = Bits::new(&packed[start..end]);
        // Disk order is axis / coefficient / segment. Keep the same
        // per-segment layout as the C++ evaluator after decoding. Store the
        // doubles directly instead of reconstructing the same coefficients
        // at every epoch. The multiply and reference addition stay separate.
        for (term, &step) in steps.iter().enumerate() {
            let width = widths[axis * count + term].into();
            for segment in 0..segments {
                let delta = reader.signed(width)? as f64 * step;
                output[(segment * 3 + axis) * count + term] = match reference {
                    Some(base) => base[axis * count + term] + delta,
                    None => delta,
                };
            }
        }
        start = end;
    }
    Ok(output)
}

enum Model {
    Raw,
    Shared {
        shapes: [Vec<f64>; 2],
        frame: Vec<[f64; 2]>,
    },
    Lunar {
        coefficients: [[f64; 4]; 3],
        origin: f64,
        unit_days: f64,
        period_years: f64,
    },
}

impl Model {
    fn parse(id: u32, payload: &[u8], count: usize) -> Result<(Self, Option<Vec<f64>>), Error> {
        match id {
            1 if payload.is_empty() => Ok((Self::Raw, None)),
            1 => Err(BAD),
            2..=4 => {
                let values = floats(payload)?;
                // Same layout inference as C++: try four frame rows first.
                for rows in [4, 3] {
                    if let Some(n) = values.len().checked_sub(rows * 2) {
                        if n >= 2 && n % 2 == 0 {
                            let frame = values[n..].chunks_exact(2).map(|c| [c[0], c[1]]).collect();
                            return Ok((
                                Self::Shared {
                                    shapes: [values[..n / 2].to_vec(), values[n / 2..n].to_vec()],
                                    frame,
                                },
                                None,
                            ));
                        }
                    }
                }
                Err(BAD)
            }
            5 => {
                if usize::from(u16_at(payload, 0)?) + 1 != count
                    || u16_at(payload, 2)? != 3
                    || u16_at(payload, 4)? != 1
                    || payload.len() != 32 + 8 * (12 + 3 * count)
                {
                    return Err(BAD);
                }
                let origin = finite_at(payload, 8)?;
                let unit_days = finite_at(payload, 16)?;
                let period_years = finite_at(payload, 24)?;
                if unit_days == 0.0 || period_years == 0.0 {
                    return Err(BAD);
                }
                let values = floats(&payload[32..])?;
                Ok((
                    Self::Lunar {
                        coefficients: std::array::from_fn(|i| {
                            std::array::from_fn(|j| values[4 * i + j])
                        }),
                        origin,
                        unit_days,
                        period_years,
                    },
                    Some(values[12..].to_vec()),
                ))
            }
            _ => Err(Error::UnsupportedOpm2("model", id)),
        }
    }
}

fn jd(v: f64) -> Result<JulianDate, Error> {
    JulianDate::from_jd(v).map_err(|_| Error::InvalidOpm2("invalid Julian date"))
}

fn days_from(t: JulianDate, start: JulianDate) -> f64 {
    let (day, frac) = t.parts();
    let (a, b) = start.parts();
    ((day - a) as f64 + frac) - b
}

struct File {
    target: i32,
    center: i32,
    starts: Vec<JulianDate>,
    coverage: (JulianDate, JulianDate),
    first_index: i64,
    origin: JulianDate,
    origin_jd: f64,
    period: f64,
    left_pad: f64,
    domain_days: f64,
    frame_mid: (f64, f64),
    terms_per_axis: usize,
    coefficients: Vec<f64>,
    model: Model,
}

impl File {
    fn parse(raw: &[u8], release: JplRelease) -> Result<Self, Error> {
        let (source, sections) = read_sections(raw)?;
        match (source, release) {
            // The original DE441-derived product used an unassigned id (0).
            (0 | 1, JplRelease::De441) | (2, JplRelease::De442) => {}
            (0 | 1, JplRelease::De442) => {
                return Err(Error::UnsupportedOpm2(
                    "DE441 source with DE442 preset",
                    source,
                ));
            }
            (2, JplRelease::De441) => {
                return Err(Error::UnsupportedOpm2(
                    "DE442 source with DE441 preset",
                    source,
                ));
            }
            _ => return Err(Error::UnsupportedOpm2("source id", source)),
        }
        let get = |tag| sections.get(tag).copied().ok_or(BAD);
        let (ephe, grid, domn, qntb) = (get(b"EPHE")?, get(b"GRID")?, get(b"DOMN")?, get(b"QNTB")?);
        if ephe.len() != 48 || grid.len() != 56 || domn.len() != 24 {
            return Err(BAD);
        }
        let target = i32::from_le_bytes(bytes(ephe, 0)?);
        let center = i32::from_le_bytes(bytes(ephe, 4)?);
        if target == center
            || u32_at(ephe, 8)? != 1
            || u32_at(ephe, 12)? != 1
            || u32_at(ephe, 24)? != 3
        {
            return Err(BAD);
        }
        let coverage_start = finite_at(ephe, 32)?;
        let coverage_end = finite_at(ephe, 40)?;
        let coverage = (jd(coverage_start)?, jd(coverage_end)?);
        if coverage.0 >= coverage.1 {
            return Err(BAD);
        }
        let correction = u32_at(grid, 4)?;
        if correction != 0 {
            return Err(Error::UnsupportedOpm2("grid correction", correction));
        }
        let first_index = i64::from_le_bytes(bytes(grid, 8)?);
        let segments = usize_at(grid, 16)?;
        let origin_jd = finite_at(grid, 24)?;
        let origin = jd(origin_jd)?;
        let period = finite_at(grid, 32)?;
        if segments == 0 || segments > i32::MAX as usize || period <= 0.0 {
            return Err(BAD);
        }
        let end_index = first_index.checked_add(segments as i64).ok_or(BAD)?;
        let mut left_pad = finite_at(domn, 8)?;
        let mut right_pad = finite_at(domn, 16)?;
        if left_pad < 0.0 || right_pad < 0.0 {
            return Err(BAD);
        }
        match u32_at(domn, 0)? {
            1 => {}
            2 if left_pad == right_pad => {
                left_pad *= period;
                right_pad = left_pad;
            }
            _ => return Err(BAD),
        }
        let domain_days = period + left_pad + right_pad;
        if !domain_days.is_finite() {
            return Err(BAD);
        }
        let count = usize::from(u16_at(qntb, 2)?);
        if count == 0
            || u16_at(qntb, 0)? != 3
            || u32_at(qntb, 4)? & 1 == 0
            || qntb.len() != 8 * (1 + count)
        {
            return Err(BAD);
        }
        let steps = floats(&qntb[8..])?;
        if steps.iter().any(|&x| x <= 0.0) {
            return Err(BAD);
        }
        let (model, reference) = Model::parse(u32_at(ephe, 16)?, get(b"MODL")?, count)?;
        let coefficients = coefficients(get(b"RCOF")?, &steps, reference.as_deref(), segments)?;
        // Match the contracted GRID arithmetic of the C++ reference.
        // A separately rounded multiplication shifts the Mercury grid
        // by tens of microseconds at remote dates.
        let starts = (0..segments)
            .map(|i| {
                let a = ((first_index + i as i64) as f64).mul_add(period, origin_jd);
                if a + period <= a {
                    return Err(BAD);
                }
                jd(a)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let grid_start = (first_index as f64).mul_add(period, origin_jd);
        let last_start = ((end_index - 1) as f64).mul_add(period, origin_jd);
        let grid_end = (end_index as f64).mul_add(period, origin_jd);
        if starts.windows(2).any(|pair| pair[0] >= pair[1])
            || !grid_end.is_finite()
            || grid_end <= last_start
            || grid_start - coverage_start > BOUNDARY_TOLERANCE_DAYS
            || coverage_end - grid_end > BOUNDARY_TOLERANCE_DAYS
        {
            return Err(Error::InvalidOpm2(GRID_MISMATCH));
        }
        let frame_mid = (
            (first_index as f64 + 0.5).mul_add(period, origin_jd),
            (first_index as f64 + segments as f64 - 0.5).mul_add(period, origin_jd),
        );
        if !frame_mid.0.is_finite() || !frame_mid.1.is_finite() || frame_mid.1 < frame_mid.0 {
            return Err(BAD);
        }
        Ok(Self {
            target,
            center,
            starts,
            coverage,
            first_index,
            origin,
            origin_jd,
            period,
            left_pad,
            domain_days,
            frame_mid,
            terms_per_axis: count,
            coefficients,
            model,
        })
    }

    fn covers(&self, t: JulianDate) -> bool {
        self.coverage.0 <= t && t <= self.coverage.1
    }

    fn select_segment(&self, t: JulianDate) -> Result<usize, Error> {
        if !self.covers(t) {
            return Err(Error::OutOfCoverage(self.target));
        }
        let last = self.starts.len() - 1;
        if last == 0 {
            return Ok(0);
        }
        // Match Taiyin: the quotient can round to either side of a seam.
        // Verify it against the precomputed starts using the full split JD.
        let guess = (days_from(t, self.origin) / self.period).floor();
        let candidate = if guess <= self.first_index as f64 {
            0
        } else if guess >= (self.first_index + last as i64) as f64 {
            last
        } else {
            (guess as i64 - self.first_index) as usize
        };
        if (candidate == 0 || self.starts[candidate] <= t)
            && (candidate == last || t < self.starts[candidate + 1])
        {
            Ok(candidate)
        } else {
            Ok(self.starts.partition_point(|&start| start <= t).saturating_sub(1))
        }
    }

    fn state_with_derivatives<const ACCEL: bool>(
        &self,
        t: JulianDate,
    ) -> Result<(State, Vec3), Error> {
        let segment = self.select_segment(t)?;
        let tau =
            2.0 * (days_from(t, self.starts[segment]) + self.left_pad) / self.domain_days - 1.0;
        let scale = 2.0 / self.domain_days;
        let n = self.terms_per_axis;
        let mut p = [0.0; 3];
        let mut v = [0.0; 3];
        let mut a = [0.0; 3];
        for axis in 0..3 {
            let start = (3 * segment + axis) * n;
            let (pos, rate, second) =
                cheb_derivatives::<ACCEL>(&self.coefficients[start..start + n], tau);
            let (pos, rate, second) = if let Model::Shared { shapes, .. } = &self.model {
                if axis < 2 {
                    let (base, base_rate, base_second) =
                        cheb_derivatives::<ACCEL>(&shapes[axis], tau);
                    (base + pos, base_rate + rate, base_second + second)
                } else {
                    (pos, rate, second)
                }
            } else {
                (pos, rate, second)
            };
            (p[axis], v[axis]) = (pos, rate * scale);
            if ACCEL {
                a[axis] = second * scale * scale;
            }
        }

        let transform = match &self.model {
            Model::Raw => Transform::Identity,
            Model::Shared { frame, .. } => {
                let (a, b) = self.frame_mid;
                let mid = (self.first_index as f64 + segment as f64 + 0.5)
                    .mul_add(self.period, self.origin_jd);
                let x = if a == b {
                    0.0
                } else {
                    (2.0 * mid - a - b) / (b - a)
                };
                let mut param = [0.0; 4];
                for (to, row) in param.iter_mut().zip(frame) {
                    *to = cheb(row, x).0;
                }
                if frame.len() == 4 {
                    // Keep the two normalizations in the C++ state path.
                    let normal = unit(unit([param[0], param[1], param[2]])?)?;
                    Transform::normal(normal, param[3])
                } else {
                    Transform::regular(param[0], param[1], param[2])
                }
            }
            Model::Lunar {
                origin,
                unit_days,
                period_years,
                coefficients,
                ..
            } => {
                let (day, fraction) = self.starts[segment].parts();
                let a = day as f64 + fraction;
                let mid = 0.5 * (a + (a + self.period));
                let t = (mid - origin) / unit_days;
                let w = std::f64::consts::TAU / period_years;
                let param = coefficients
                    .map(|c| c[0] + c[1] * t + c[2] * (w * t).cos() + c[3] * (w * t).sin());
                Transform::regular(param[0], param[1], param[2])
            }
        };
        let position_km = transform.apply(p);
        let velocity_km_s = transform.apply(v).map(|x| x / DAY);
        let acceleration = if ACCEL {
            transform.apply(a).map(|x| x / (DAY * DAY))
        } else {
            [0.0; 3]
        };
        if !position_km
            .iter()
            .chain(&velocity_km_s)
            .chain(&acceleration)
            .all(|x| x.is_finite())
        {
            return Err(Error::InvalidOpm2("non-finite reconstructed state"));
        }
        Ok((
            State {
                position_km,
                velocity_km_s,
            },
            acceleration,
        ))
    }
}

// Mirrors chebyshev_eval_with_first_derivative in src/chebyshev.cpp.
fn cheb(c: &[f64], x: f64) -> (f64, f64) {
    let (v, d, _) = cheb_derivatives::<false>(c, x);
    (v, d)
}

fn cheb_derivatives<const ACCEL: bool>(c: &[f64], x: f64) -> (f64, f64, f64) {
    let (mut b1, mut b2, mut d1, mut d2) = (0.0, 0.0, 0.0, 0.0);
    let (mut a1, mut a2) = (0.0, 0.0);
    for &c in c[1..].iter().rev() {
        let b = (2.0 * x).mul_add(b1, -b2) + c;
        let d = (2.0 * x).mul_add(d1, -d2) + 2.0 * b1;
        if ACCEL {
            (a1, a2) = ((2.0 * x).mul_add(a1, -a2) + 4.0 * d1, a1);
        }
        (b1, b2, d1, d2) = (b, b1, d, d1);
    }
    (
        x.mul_add(b1, -b2) + c[0],
        x.mul_add(d1, -d2) + b1,
        x.mul_add(a1, -a2) + 2.0 * d1,
    )
}

fn unit(v: Vec3) -> Result<Vec3, Error> {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !(n.is_finite() && n > 0.0) {
        return Err(Error::InvalidOpm2("invalid frame normal"));
    }
    Ok(v.map(|x| x * n.recip()))
}

enum Transform {
    Identity,
    Columns([Vec3; 3], f64, f64),
}

impl Transform {
    fn regular(u: f64, v: f64, angle: f64) -> Self {
        let q = (1.0 + u * u + v * v).recip();
        Self::Columns(
            [
                [(1.0 + v * v - u * u) * q, 2.0 * v * u * q, -2.0 * u * q],
                [2.0 * v * u * q, (1.0 - v * v + u * u) * q, 2.0 * v * q],
                [2.0 * u * q, -2.0 * v * q, (1.0 - u * u - v * v) * q],
            ],
            angle.cos(),
            angle.sin(),
        )
    }

    fn normal(n: Vec3, angle: f64) -> Self {
        let [x, y, z] = n;
        let (cx, cy) = if z > -1.0 + 1e-12 {
            let q = (1.0 + z).recip();
            (
                [1.0 - x * x * q, -x * y * q, -x],
                [-x * y * q, 1.0 - y * y * q, -y],
            )
        } else {
            ([1.0, 0.0, 0.0], [0.0, -1.0, 0.0])
        };
        Self::Columns([cx, cy, n], angle.cos(), angle.sin())
    }

    fn apply(&self, [x, y, z]: Vec3) -> Vec3 {
        match self {
            Self::Identity => [x, y, z],
            Self::Columns(a, c, s) => {
                let (u, v) = (c * x - s * y, s * x + c * y);
                std::array::from_fn(|i| u * a[0][i] + v * a[1][i] + z * a[2][i])
            }
        }
    }
}

pub(crate) struct Set {
    files: BTreeMap<i32, Vec<File>>,
}

#[derive(Clone, Copy)]
struct Leg<'a>(&'a File, f64);

impl Set {
    // The daily horizon predictor assumes a continuous ephemeris. A file
    // edge can change the winning source (internal Chebyshev seams cannot).
    pub(crate) fn has_file_boundary(&self, lo: JulianDate, hi: JulianDate) -> bool {
        self.files.values().flatten().any(|file| {
            let (start, end) = file.coverage;
            (lo <= start && start <= hi) || (lo <= end && end <= hi)
        })
    }

    pub(crate) fn open<P: AsRef<Path>>(
        paths: impl IntoIterator<Item = P>,
        release: JplRelease,
    ) -> Result<Self, Error> {
        let mut files = BTreeMap::<i32, Vec<File>>::new();
        for path in paths {
            let file = File::parse(&std::fs::read(path)?, release)?;
            files.entry(file.target).or_default().push(file);
        }
        if files.is_empty() {
            return Err(Error::NoFiles);
        }
        Ok(Self { files })
    }

    fn for_target(&self, target: i32) -> impl Iterator<Item = &File> {
        self.files.get(&target).into_iter().flatten().rev()
    }

    fn direct(&self, target: i32, center: i32, t: JulianDate) -> Option<&File> {
        self.for_target(target)
            .find(|f| f.center == center && f.covers(t))
    }

    fn chain(&self, mut body: i32, t: JulianDate) -> Result<Vec<(i32, Option<Leg<'_>>)>, Error> {
        let mut chain = Vec::new();
        loop {
            if chain.iter().any(|(id, _)| *id == body) {
                return Err(Error::InvalidOpm2("center-of-motion cycle"));
            }
            let parent = match body {
                0 => None,
                id => self
                    .for_target(id)
                    .find(|f| f.covers(t))
                    .map(|f| (f.center, Leg(f, 1.0))),
            };
            // Taiyin reconstructs Earth from EMB - Moon/Earth/(1+EMRAT).
            let parent = parent.or_else(|| {
                (body == 399)
                    .then(|| {
                        self.direct(301, 399, t)
                            .map(|f| (3, Leg(f, -1.0 / (1.0 + EARTH_MOON_MASS_RATIO))))
                    })
                    .flatten()
            });
            chain.push((body, parent.map(|(_, leg)| leg)));
            match parent {
                Some((id, _)) => body = id,
                None => return Ok(chain),
            }
        }
    }

    pub(crate) fn state(&self, target: i32, center: i32, t: JulianDate) -> Result<State, Error> {
        self.state_with_derivatives::<false>(target, center, t)
            .map(|s| s.0)
    }

    pub(crate) fn state_with_derivatives<const ACCEL: bool>(
        &self,
        target: i32,
        center: i32,
        t: JulianDate,
    ) -> Result<(State, Vec3), Error> {
        if let Some(f) = self.direct(target, center, t) {
            return f.state_with_derivatives::<ACCEL>(t);
        }
        if let Some(f) = self.direct(center, target, t) {
            let (state, acc) = f.state_with_derivatives::<ACCEL>(t)?;
            let mut out = State::default();
            out.accumulate(state, -1.0);
            return Ok((out, acc.map(|a| -a)));
        }
        let target_chain = self.chain(target, t)?;
        let center_chain = self.chain(center, t)?;
        let mut out = (State::default(), [0.0; 3]);
        for (i, (id, _)) in target_chain.iter().enumerate() {
            if let Some(j) = center_chain.iter().position(|(other, _)| id == other) {
                for (chain, count, sign) in [(&target_chain, i, 1.0), (&center_chain, j, -1.0)] {
                    for Leg(file, factor) in chain[..count].iter().filter_map(|(_, leg)| *leg) {
                        let (state, acc) = file.state_with_derivatives::<ACCEL>(t)?;
                        let scale = sign * factor;
                        out.0.accumulate(state, scale);
                        if ACCEL {
                            for (out, a) in out.1.iter_mut().zip(acc) {
                                *out += a * scale;
                            }
                        }
                    }
                }
                return Ok(out);
            }
        }
        let target_root = target_chain.last().expect("chain includes start").0;
        let center_root = center_chain.last().expect("chain includes start").0;
        let missing = if target_root != 0 {
            target_root
        } else {
            center_root
        };
        if self.files.contains_key(&missing)
            || (missing == 399 && self.for_target(301).any(|f| f.center == 399))
        {
            Err(Error::OutOfCoverage(missing))
        } else {
            Err(Error::MissingTarget(missing))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse_de441(raw: &[u8]) -> Result<File, Error> {
        File::parse(raw, JplRelease::De441)
    }

    #[test]
    fn analytic_second_derivative_does_not_change_the_existing_state() {
        let c = [2.0, 3.0, 5.0];
        let x = 0.25;
        assert_eq!(cheb_derivatives::<true>(&c, x), (-1.625, 8.0, 20.0));
        assert_eq!(cheb(&c, x), (-1.625, 8.0));
    }

    fn raw_file(source: u32, start_index: i64, body_x: [u8; 2]) -> Vec<u8> {
        raw_file_with_grid(source, 2_451_545.0, 1.0, start_index, body_x)
    }

    fn raw_file_with_grid(
        source: u32,
        origin: f64,
        period: f64,
        start_index: i64,
        body_x: [u8; 2],
    ) -> Vec<u8> {
        let mut ephe = [0_u8; 48];
        for (i, n) in [(0, 8_u32), (8, 1), (12, 1), (16, 1), (24, 3)] {
            ephe[i..i + 4].copy_from_slice(&n.to_le_bytes());
        }
        ephe[32..40].copy_from_slice(&(start_index as f64).mul_add(period, origin).to_le_bytes());
        ephe[40..48]
            .copy_from_slice(&((start_index + 2) as f64).mul_add(period, origin).to_le_bytes());
        let mut grid = [0_u8; 56];
        grid[0..4].copy_from_slice(&1_u32.to_le_bytes());
        grid[8..16].copy_from_slice(&start_index.to_le_bytes());
        grid[16..24].copy_from_slice(&2_u64.to_le_bytes());
        grid[24..32].copy_from_slice(&origin.to_le_bytes());
        grid[32..40].copy_from_slice(&period.to_le_bytes());
        let mut domn = [0_u8; 24];
        domn[0] = 1;
        let mut qntb = [0_u8; 16];
        qntb[..8].copy_from_slice(&[3, 0, 1, 0, 1, 0, 0, 0]);
        qntb[8..].copy_from_slice(&1.0_f64.to_le_bytes());
        let mut rcof = [0_u8; 33];
        rcof[..8].copy_from_slice(&[3, 0, 1, 0, 3, 0, 0, 0]);
        rcof[8] = 24;
        rcof[16] = 27;
        rcof[24..29].copy_from_slice(&[8, 8, 8, body_x[0], body_x[1]]);
        let sections: [(&[u8; 4], &[u8]); 6] = [
            (b"EPHE", &ephe),
            (b"GRID", &grid),
            (b"DOMN", &domn),
            (b"QNTB", &qntb),
            (b"MODL", &[]),
            (b"RCOF", &rcof),
        ];
        let mut raw = vec![0; 28 + sections.len() * 32];
        raw[..8].copy_from_slice(b"OPM2\x1c\x00\x01\x00");
        raw[12..20].copy_from_slice(&28_u64.to_le_bytes());
        raw[20..24].copy_from_slice(&(sections.len() as u32).to_le_bytes());
        raw[24..28].copy_from_slice(&source.to_le_bytes());
        for (index, (tag, payload)) in sections.into_iter().enumerate() {
            let i = 28 + index * 32;
            let pos = raw.len() as u64;
            raw[i..i + 4].copy_from_slice(tag);
            raw[i + 8..i + 16].copy_from_slice(&pos.to_le_bytes());
            raw[i + 16..i + 24].copy_from_slice(&(payload.len() as u64).to_le_bytes());
            raw.extend_from_slice(payload);
        }
        raw
    }

    #[test]
    fn split_jd_seam_endpoint_and_strict_coverage() {
        let file = parse_de441(&raw_file(1, 0, [20, 40])).unwrap();
        let seam = jd(2_451_546.0).unwrap();
        for (time, x) in [
            (seam.add_seconds(-0.001).unwrap(), 10.0),
            (seam, 20.0),
            (seam.add_seconds(0.001).unwrap(), 20.0),
            (jd(2_451_547.0).unwrap(), 20.0),
        ] {
            let (state, _) = file.state_with_derivatives::<false>(time).unwrap();
            assert_eq!(state.position_km, [x, 0.0, 0.0]);
            assert_eq!(state.velocity_km_s, [0.0; 3]);
        }
        assert!(matches!(
            file.state_with_derivatives::<false>(jd(2_451_547.001).unwrap()),
            Err(Error::OutOfCoverage(8))
        ));
    }

    #[test]
    fn rounded_grid_quotient_at_de441_file_and_segment_seams() {
        // The EMB grid at the first DE441 v2 file transition, with simple
        // coefficients so choosing the wrong segment is immediately visible.
        let origin = -3_100_025.187_000_866_5;
        let step = 365.259_656_672_531;
        let left = parse_de441(&raw_file_with_grid(1, origin, step, 608, [20, 40])).unwrap();
        let right = parse_de441(&raw_file_with_grid(1, origin, step, 610, [60, 80])).unwrap();
        let cut = right.coverage.0;
        let seam = right.starts[1];
        let set = Set {
            files: BTreeMap::from([(8, vec![left, right])]),
        };
        for (boundary, probe, x) in [
            (cut, -0.002, 20.0),
            (cut, 0.0, 30.0),
            (cut, 0.002, 30.0),
            (seam, -0.000_001, 30.0),
            (seam, 0.0, 40.0),
            (seam, 0.000_001, 40.0),
        ] {
            let t = boundary.add_seconds(probe).unwrap();
            let state = set.state(8, 0, t).unwrap();
            assert_eq!(state.position_km[0], x, "{boundary:?} + {probe} s");
        }
    }

    #[test]
    fn last_covering_input_and_reversed_route() {
        let early = parse_de441(&raw_file(1, 0, [20, 40])).unwrap();
        let late = parse_de441(&raw_file(1, 1, [60, 80])).unwrap();
        let set = Set {
            files: BTreeMap::from([(8, vec![early, late])]),
        };
        let overlap = jd(2_451_546.5).unwrap();
        assert_eq!(set.state(8, 0, overlap).unwrap().position_km[0], 30.0);
        assert_eq!(set.state(0, 8, overlap).unwrap().position_km[0], -30.0);
        assert_eq!(
            set.state(8, 0, jd(2_451_545.5).unwrap())
                .unwrap()
                .position_km[0],
            10.0
        );
        assert!(matches!(
            set.state(899, 0, overlap),
            Err(Error::MissingTarget(899))
        ));
    }

    #[test]
    fn a_failed_selected_file_is_not_retried() {
        let early = parse_de441(&raw_file(1, 0, [20, 40])).unwrap();
        let mut late = parse_de441(&raw_file(1, 0, [60, 80])).unwrap();
        // Simulate an evaluation failure in the selected file.
        late.coefficients[0] = f64::INFINITY;
        let set = Set {
            files: BTreeMap::from([(8, vec![early, late])]),
        };
        assert!(matches!(
            set.state(8, 0, jd(2_451_545.5).unwrap()),
            Err(Error::InvalidOpm2(_))
        ));
    }

    #[test]
    fn reject_coverage_that_extends_beyond_the_grid() {
        for (field, value) in [(32, 2_451_544.0_f64), (40, 2_451_548.0)] {
            let mut raw = raw_file(1, 0, [20, 40]);
            let ephe = usize_at(&raw, 28 + 8).unwrap();
            raw[ephe + field..ephe + field + 8].copy_from_slice(&value.to_le_bytes());
            assert!(matches!(
                parse_de441(&raw),
                Err(Error::InvalidOpm2(GRID_MISMATCH))
            ));
        }
    }

    #[test]
    fn reject_bad_containers() {
        let raw = raw_file(1, 0, [20, 40]);
        assert!(matches!(
            parse_de441(&raw[..raw.len() - 1]),
            Err(Error::InvalidOpm2(_))
        ));
        let mut duplicate = raw.clone();
        duplicate[60..64].copy_from_slice(b"EPHE");
        assert!(matches!(
            parse_de441(&duplicate),
            Err(Error::InvalidOpm2(_))
        ));
        let mut bad_width = raw;
        let n = bad_width.len();
        bad_width[n - 9] = 64;
        assert!(matches!(
            parse_de441(&bad_width),
            Err(Error::InvalidOpm2(_))
        ));
    }

    #[test]
    fn source_id_must_match_the_explicit_release() {
        for (source, accepted_by_de441, accepted_by_de442) in [
            (0, true, false),
            (1, true, false),
            (2, false, true),
            (3, false, false),
        ] {
            let raw = raw_file(source, 0, [20, 40]);
            for (release, accepted) in [
                (JplRelease::De441, accepted_by_de441),
                (JplRelease::De442, accepted_by_de442),
            ] {
                match File::parse(&raw, release) {
                    Ok(_) => assert!(accepted, "{release:?} unexpectedly accepts source {source}"),
                    Err(Error::UnsupportedOpm2(_, id)) => {
                        assert!(!accepted, "{release:?} denied source {source}");
                        assert_eq!(id, source);
                    }
                    Err(e) => panic!("unexpected source validation error: {e}"),
                }
            }
        }
    }

    #[test]
    fn decode_wide_zigzag_words_at_unaligned_offsets() {
        let values = [(7_u32, 11_u128), (63, (1_u128 << 63) - 1), (9, 257)];
        let mut word = 0_u128;
        let mut shift = 0;
        for (width, value) in values {
            word |= value << shift;
            shift += width;
        }
        let encoded = word.to_le_bytes();
        let mut reader = Bits::new(&encoded[..10]);
        assert_eq!(reader.signed(7).unwrap(), -6);
        assert_eq!(reader.signed(63).unwrap(), -(1_i64 << 62));
        assert_eq!(reader.signed(9).unwrap(), -129);
    }
}
