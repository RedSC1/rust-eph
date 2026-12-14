//! TLL1 v1 and IAU 2009 lunar orientation, ported from Taiyin.

use std::f64::consts::PI;
use std::path::Path;

use crate::frames::{cross, dot, multiply, rx, rz, Matrix, Vector};
use crate::time::tdb_from_tt;
use crate::{ApparentFrame, Ephemeris, Error, JulianDate};

const HEADER_SIZE: usize = 192;
const REQUIRED_FLAGS: u32 = (1 << 0) | (1 << 1); // Little endian, signed int16 offsets.
const DEG: f64 = PI / 180.0;
const RAD: f64 = 180.0 / PI;

/// Apparent libration and position angle in the lunar Mean Earth frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarLimbView {
    pub libration_longitude_deg: f64,
    pub libration_latitude_deg: f64,
    /// From projected lunar north toward lunar east, in degrees.
    pub position_angle_deg: f64,
}

#[derive(Clone, Copy, Debug)]
struct Axis {
    count: usize,
    start: f64,
    step: f64,
}

impl Axis {
    fn end(self) -> f64 {
        self.start + (self.count - 1) as f64 * self.step
    }

    fn coordinate(self, value: f64) -> Result<([usize; 2], f64), Error> {
        let end = self.end();
        let tolerance = self.step * 1e-10;
        if value < self.start - tolerance || value > end + tolerance {
            return Err(Error::LunarLimbOutOfCoverage);
        }
        if value <= self.start {
            return Ok(([0, usize::from(self.count > 1)], 0.0));
        }
        if value >= end {
            return Ok(([self.count - 1; 2], 0.0));
        }
        let coordinate = (value - self.start) / self.step;
        let lower = coordinate.floor() as usize;
        // Protect the final grid cell if rounding yields the endpoint index.
        if lower >= self.count - 1 {
            return Ok(([self.count - 1; 2], 0.0));
        }
        Ok(([lower, lower + 1], coordinate - lower as f64))
    }
}

/// An explicitly loaded TLL1 v1 lunar-limb grid. Loading does not change the
/// behavior of any ephemeris calculation unless the model is passed to it.
#[derive(Debug)]
pub struct LunarLimbModel {
    bytes: Vec<u8>,
    payload_offset: usize,
    lon: Axis,
    lat: Axis,
    angle: Axis,
    reference_radius_m: f64,
    offset_scale_m: f64,
    offset_limits: [i16; 2],
}

impl LunarLimbModel {
    pub fn load_tll1(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::from_tll1_bytes(std::fs::read(path).map_err(Error::Io)?)
    }

    /// Load owned TLL1 bytes; the packed signed offsets stay in their original representation.
    pub fn from_tll1_bytes(bytes: Vec<u8>) -> Result<Self, Error> {
        if bytes.len() < HEADER_SIZE || &bytes[..4] != b"TLL1" {
            return Err(Error::InvalidTll1("missing TLL1 header"));
        }
        let u16 = |i| u16::from_le_bytes(bytes[i..i + 2].try_into().unwrap());
        let u32 = |i| u32::from_le_bytes(bytes[i..i + 4].try_into().unwrap());
        let u64 = |i| u64::from_le_bytes(bytes[i..i + 8].try_into().unwrap());
        let f64 = |i| f64::from_bits(u64(i));
        if u16(4) != 1
            || usize::from(u16(6)) != HEADER_SIZE
            || u32(8) & REQUIRED_FLAGS != REQUIRED_FLAGS
        {
            return Err(Error::InvalidTll1(
                "unsupported version, header size or encoding",
            ));
        }
        let axis = |i, j| Axis {
            count: u32(i) as usize,
            start: f64(j),
            step: f64(j + 8),
        };
        let (lon, lat, angle) = (axis(12, 48), axis(16, 64), axis(20, 80));
        let (reference_radius_m, mean_distance_m, offset_scale_m) = (f64(96), f64(104), f64(112));
        let positive = |x: f64| x.is_finite() && x > 0.0;
        let valid_axis =
            |a: Axis| a.count > 0 && a.start.is_finite() && positive(a.step) && a.end().is_finite();
        if !valid_axis(lon)
            || !valid_axis(lat)
            || !valid_axis(angle)
            || angle.count < 2
            || (angle.count as f64 * angle.step - 360.0).abs() > 1e-9
            || ![reference_radius_m, mean_distance_m, offset_scale_m]
                .into_iter()
                .all(positive)
        {
            return Err(Error::InvalidTll1("invalid grid or scale"));
        }
        let payload_offset = usize::try_from(u64(32))
            .ok()
            .filter(|&offset| (HEADER_SIZE..=bytes.len()).contains(&offset) && offset % 2 == 0)
            .ok_or(Error::InvalidTll1("invalid payload offset"))?;
        let payload_size = lon
            .count
            .checked_mul(lat.count)
            .and_then(|n| n.checked_mul(angle.count))
            .and_then(|n| n.checked_mul(2))
            .ok_or(Error::InvalidTll1("grid size overflows"))?;
        if u64(40) != payload_size as u64 || payload_size > bytes.len() - payload_offset {
            return Err(Error::InvalidTll1("incorrect or truncated grid size"));
        }
        // Trilinear interpolation stays inside the extrema of its vertices.
        // Compute these once, not for every local eclipse search.
        let mut offset_limits = [i16::MAX, i16::MIN];
        for bytes in bytes[payload_offset..payload_offset + payload_size].chunks_exact(2) {
            let value = i16::from_le_bytes([bytes[0], bytes[1]]);
            offset_limits = [offset_limits[0].min(value), offset_limits[1].max(value)];
        }
        Ok(Self {
            bytes,
            payload_offset,
            lon,
            lat,
            angle,
            reference_radius_m,
            offset_scale_m,
            offset_limits,
        })
    }

    /// Trilinear interpolation in angle, longitude and latitude, in that
    /// order. Position angle wraps; out-of-grid libration returns an error.
    pub fn offset_m(&self, view: LunarLimbView) -> Result<f64, Error> {
        let LunarLimbView {
            libration_longitude_deg: lon,
            libration_latitude_deg: lat,
            position_angle_deg: angle,
        } = view;
        if ![lon, lat, angle].into_iter().all(f64::is_finite) {
            return Err(Error::InvalidLunarLimbView);
        }
        let ([x0, x1], fx) = self.lon.coordinate(lon)?;
        let ([y0, y1], fy) = self.lat.coordinate(lat)?;
        let az = wrap_deg(wrap_deg(angle) - wrap_deg(self.angle.start)) / self.angle.step;
        let floor = az.floor();
        let z0 = floor as usize % self.angle.count;
        let z1 = (z0 + 1) % self.angle.count;
        let fz = az - floor;
        let lerp = |a, b, f| a + (b - a) * f;
        let sample = |x, y, z| {
            let i = self.payload_offset + ((y * self.lon.count + x) * self.angle.count + z) * 2;
            f64::from(i16::from_le_bytes(self.bytes[i..i + 2].try_into().unwrap()))
        };
        let line = |x, y| lerp(sample(x, y, z0), sample(x, y, z1), fz);
        let a = lerp(line(x0, y0), line(x1, y0), fx);
        let b = lerp(line(x0, y1), line(x1, y1), fx);
        Ok(lerp(a, b, fy) * self.offset_scale_m)
    }

    pub fn radius_m(&self, view: LunarLimbView) -> Result<f64, Error> {
        Ok(self.reference_radius_m + self.offset_m(view)?)
    }

    pub(crate) fn maximum_representable_radius_m(&self) -> f64 {
        self.reference_radius_m + f64::from(i16::MAX) * self.offset_scale_m
    }

    pub(crate) fn radius_bounds_km(&self) -> [f64; 2] {
        self.offset_limits.map(|offset| {
            (self.reference_radius_m + f64::from(offset) * self.offset_scale_m) / 1000.0
        })
    }

    pub(crate) fn position_angle_step_deg(&self) -> f64 {
        self.angle.step
    }

    pub(crate) fn grid_steps_deg(&self) -> [f64; 3] {
        [self.lon.step, self.lat.step, self.angle.step]
    }
}

fn wrap_deg(x: f64) -> f64 {
    let x = x % 360.0;
    if x < 0.0 {
        x + 360.0
    } else {
        x
    }
}

/// IAU 2009 coordinate rotation from J2000 to lunar Mean Earth at a TDB epoch.
pub fn iau2009_moon_j2000_to_mean_earth_matrix(tdb: JulianDate) -> [[f64; 3]; 3] {
    const BASE: [f64; 13] = [
        125.045, 250.089, 260.008, 176.625, 357.529, 311.589, 134.963, 276.617, 34.226, 15.134,
        119.743, 239.961, 25.053,
    ];
    const RATE: [f64; 13] = [
        -1935.5364525,
        -3871.0729050,
        475263.3328725,
        487269.6299850,
        35999.0509575,
        964468.4993100,
        477198.8693250,
        12006.3007650,
        63863.5132425,
        -5806.6093575,
        131.8406400,
        6003.1503825,
        473327.7964200,
    ];
    const RA: [f64; 13] = [
        -3.8787, -0.1204, 0.0700, -0.0172, 0.0, 0.0072, 0.0, 0.0, 0.0, -0.0052, 0.0, 0.0, 0.0043,
    ];
    const DEC: [f64; 13] = [
        1.5419, 0.0239, -0.0278, 0.0068, 0.0, -0.0029, 0.0009, 0.0, 0.0, 0.0008, 0.0, 0.0, -0.0009,
    ];
    const PRIME: [f64; 13] = [
        3.5610, 0.1208, -0.0642, 0.0158, 0.0252, -0.0066, -0.0047, -0.0046, 0.0028, 0.0052, 0.0040,
        0.0019, -0.0044,
    ];
    let (day, fraction) = tdb.parts();
    let days = (day - 2_451_545) as f64 + fraction;
    let t = days / 36_525.0;
    let mut ra = 269.9949 + 0.0031 * t;
    let mut dec = 66.5392 + 0.0130 * t;
    let mut prime = 38.3213 + 13.17635815 * days - 1.4e-12 * days * days;
    for i in 0..13 {
        let phase = (BASE[i] + RATE[i] * t) * DEG;
        let (sin, cos) = phase.sin_cos();
        ra += RA[i] * sin;
        dec += DEC[i] * cos;
        prime += PRIME[i] * sin;
    }
    multiply(
        rz(prime * DEG),
        multiply(rx((90.0 - dec) * DEG), rz((ra + 90.0) * DEG)),
    )
}

fn unit(v: Vector) -> Result<Vector, Error> {
    let norm = dot(v, v).sqrt();
    if !norm.is_finite() || norm <= 0.0 {
        return Err(Error::InvalidLunarLimbView);
    }
    Ok(v.map(|x| x * (1.0 / norm)))
}

pub(crate) fn remove_parallel(v: Vector, normal: Vector) -> Vector {
    let along = dot(v, normal);
    std::array::from_fn(|i| v[i] - normal[i] * along)
}

pub(crate) fn limb_direction_toward(
    observer_to_moon: Vector,
    observer_to_target: Vector,
    away: bool,
) -> Result<Vector, Error> {
    let moon = unit(observer_to_moon)?;
    let target = unit(observer_to_target)?;
    let direction = remove_parallel(target, moon);
    let norm = dot(direction, direction).sqrt();
    if !norm.is_finite() || norm <= 0.0 {
        return Err(Error::InvalidLunarLimbView);
    }
    let sign = if away { -1.0 } else { 1.0 };
    Ok(direction.map(|x| x * (sign / norm)))
}

impl Ephemeris {
    pub(crate) fn lunar_limb_to_body_at(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<Matrix, Error> {
        let rotation = self.of_date_rotations(tt).rotation_matrix(frame);
        let to_j2000 = std::array::from_fn(|i| std::array::from_fn(|j| rotation[j][i]));
        let tdb = tdb_from_tt(tt, self.tdb_model).split_jd()?;
        Ok(multiply(
            iau2009_moon_j2000_to_mean_earth_matrix(tdb),
            to_j2000,
        ))
    }
}

/// Both vectors are lunar body-fixed; the limb direction is projected onto
/// the sky plane perpendicular to the Moon-to-observer direction.
pub fn lunar_limb_view_body_fixed(
    moon_to_observer: [f64; 3],
    limb_direction: [f64; 3],
) -> Result<LunarLimbView, Error> {
    let observer = unit(moon_to_observer)?;
    let limb = unit(remove_parallel(unit(limb_direction)?, observer))?;
    let north = unit(remove_parallel([0.0, 0.0, 1.0], observer))?;
    let east = unit(cross(north, observer))?;
    Ok(LunarLimbView {
        libration_longitude_deg: observer[1].atan2(observer[0]) * RAD,
        libration_latitude_deg: observer[2].clamp(-1.0, 1.0).asin() * RAD,
        position_angle_deg: wrap_deg(dot(limb, east).atan2(dot(limb, north)) * RAD),
    })
}

/// As [`lunar_limb_view_body_fixed`], with vectors in J2000 and a TDB epoch.
pub fn lunar_limb_view_j2000(
    tdb: JulianDate,
    moon_to_observer: [f64; 3],
    limb_direction: [f64; 3],
) -> Result<LunarLimbView, Error> {
    view_in_rotated_frame(
        iau2009_moon_j2000_to_mean_earth_matrix(tdb),
        moon_to_observer,
        limb_direction,
    )
}

pub(crate) fn view_in_rotated_frame(
    to_body: Matrix,
    moon_to_observer: Vector,
    limb_direction: Vector,
) -> Result<LunarLimbView, Error> {
    lunar_limb_view_body_fixed(
        to_body.map(|row| dot(row, moon_to_observer)),
        to_body.map(|row| dot(row, limb_direction)),
    )
}
