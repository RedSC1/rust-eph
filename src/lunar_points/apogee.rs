//! Osculating and DE441-fitted natural lunar apogees from Taiyin.

#[path = "apogee_data.rs"]
mod data;

use super::{EARTH, MOON};
use crate::frames::{cross, dot, j2000_days, mean_ecliptic, Matrix, Vector, ARCSEC};
use crate::time::tdb_from_tt;
use crate::{ApparentCorrections, ApparentFrame, Ephemeris, Error, JulianDate, PrecessionModel};
use std::f64::consts::{PI, TAU};

const DAY: f64 = 86_400.0;
const CENTURY: f64 = 36_525.0;
const MU: f64 = 398_600.435_507_022_66 + 4_902.800_118_457_55;
const INVALID: Error = Error::UndefinedOsculatingOrbit;
const M: [f64; 5] = [
    485868.249036,
    1717915923.2178,
    31.8792,
    0.051635,
    -0.00024470,
];
const NODE: [f64; 5] = [450160.398036, -6962890.5431, 7.4722, 0.007702, -0.00005939];
const ARGUMENTS: [[f64; 5]; 4] = [
    [
        1072260.703692,
        1602961601.2090,
        -6.3706,
        0.006593,
        -0.00003169,
    ],
    [
        1287104.793048,
        129596581.0481,
        -0.5532,
        0.000136,
        -0.00001149,
    ],
    M,
    [
        335779.526232,
        1739527262.8478,
        -12.7512,
        -0.001037,
        0.00000417,
    ],
];

/// No model is substituted when the selected computation fails.
#[derive(Clone, Copy, Debug)]
pub enum LunarApogeeModel<'a> {
    OsculatingGeometric,
    OsculatingApparent(ApparentCorrections<'a>),
    /// Taiyin's fixed DE441 fit, independent of the loaded ephemeris.
    /// Outside the trained interval the result is marked extrapolated.
    FittedDe441,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarApogeePosition {
    pub frame: ApparentFrame,
    pub longitude_rad: f64,
    pub latitude_rad: f64,
    pub longitude_rate_rad_per_day: f64,
    pub latitude_rate_rad_per_day: f64,
    pub distance_km: f64,
    pub distance_rate_km_per_day: f64,
    pub extrapolated: bool,
}

struct Term {
    multipliers: [i8; 4],
    coefficients: [f64; 4],
}
struct Series {
    polynomial: [f64; 4],
    terms: [Term; 16],
}
struct Segment {
    epoch: [f64; 4],
    series: [Series; 4],
}

#[derive(Clone, Copy)]
struct Event {
    tt: JulianDate,
    position: Vector,
}

fn scale(v: Vector, s: f64) -> Vector {
    v.map(|x| x * s)
}
fn add(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}
fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}
fn rotate(m: Matrix, p: Vector) -> Vector {
    m.map(|row| dot(row, p))
}
fn transpose(m: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}
fn days(a: JulianDate, b: JulianDate) -> f64 {
    let (d0, f0) = a.parts();
    let (d1, f1) = b.parts();
    (d0 - d1) as f64 + (f0 - f1)
}
fn shift(tt: JulianDate, d: f64) -> Result<JulianDate, Error> {
    // Match the fit's split-Julian-date arithmetic in days, including its
    // Newton seed millions of days from J2000. A conversion through seconds
    // changes rounding of the fitted phase at the remote coverage edges.
    let (day, fraction) = tt.parts();
    let sum = fraction + d;
    let whole = sum.floor();
    let day = day.checked_add(whole as i64).ok_or(INVALID)?;
    JulianDate::from_parts(day, sum - whole)
}
fn polynomial([a, b, c, d, e]: [f64; 5], t: f64) -> f64 {
    a + t * (b + t * (c + t * (d + t * e)))
}

fn segment_value(segment: &Segment, kind: usize, tt: JulianDate, args: Vector4) -> f64 {
    let [_, _, center, span] = segment.epoch;
    // Segment centers are exact half-days in the generated fit.
    let (day, fraction) = tt.parts();
    let center_day = center.floor();
    let x = ((day as f64 - center_day) + (fraction - (center - center_day))) / span;
    let series = &segment.series[kind];
    let [a, b, c, d] = series.polynomial;
    let mut value = a + x * (b + x * (c + x * d));
    for term in &series.terms {
        let mut phase = 0.0;
        for (multiple, angle) in term.multipliers.into_iter().zip(args) {
            phase += f64::from(multiple) * angle;
        }
        let (s, c) = phase.sin_cos();
        let [a, b, d, e] = term.coefficients;
        value += a * s + b * c + x * (d * s + e * c);
    }
    value
}
type Vector4 = [f64; 4];

struct FitAt {
    epoch: JulianDate,
    args: Vector4,
    segment: usize,
    blend: Option<(usize, f64)>,
}
impl FitAt {
    fn new(epoch: JulianDate) -> Result<Self, Error> {
        let seg = &data::SEGMENTS;
        let x = |jd| JulianDate::from_jd(jd).expect("valid generated fit epoch");
        let segment = seg
            .partition_point(|s| epoch >= x(s.epoch[1]))
            .min(seg.len() - 1);
        let boundary = if segment > 0 && epoch <= shift(x(seg[segment].epoch[0]), data::BLEND_DAYS)?
        {
            Some(segment)
        } else if segment + 1 < seg.len()
            && epoch >= shift(x(seg[segment].epoch[1]), -data::BLEND_DAYS)?
        {
            Some(segment + 1)
        } else {
            None
        };
        let blend = boundary.and_then(|i| {
            let d = days(epoch, x(seg[i].epoch[0]));
            if d.abs() > data::BLEND_DAYS {
                return None;
            }
            let u = (d + data::BLEND_DAYS) / (2.0 * data::BLEND_DAYS);
            Some((i, u * u * (3.0 - 2.0 * u)))
        });
        let args = ARGUMENTS
            .map(|a| (polynomial(a, j2000_days(epoch) / CENTURY) * ARCSEC).rem_euclid(TAU));
        Ok(Self {
            epoch,
            args,
            segment,
            blend,
        })
    }

    fn value(&self, kind: usize) -> f64 {
        let at = |i| segment_value(&data::SEGMENTS[i], kind, self.epoch, self.args);
        if let Some((i, u)) = self.blend {
            let left = at(i - 1);
            left + u * (at(i) - left)
        } else {
            at(self.segment)
        }
    }
}

fn fitted_event(index: i64) -> Result<Event, Error> {
    let target = PI + TAU * index as f64;
    let mut seed = shift(
        JulianDate::from_parts(2_451_545, 0.0)?,
        (target - M[0] * ARCSEC) / (M[1] * ARCSEC / CENTURY),
    )?;
    for _ in 0..8 {
        let t = j2000_days(seed) / CENTURY;
        let rate = (M[1] + t * (2.0 * M[2] + t * (3.0 * M[3] + t * 4.0 * M[4]))) * ARCSEC / CENTURY;
        if !rate.is_finite() || rate.abs() <= 1e-12 {
            return Err(INVALID);
        }
        seed = shift(seed, -(polynomial(M, t) * ARCSEC - target) / rate)?;
    }
    let tt = shift(seed, FitAt::new(seed)?.value(0))?;
    let fit = FitAt::new(tt)?;
    let node = (polynomial(NODE, j2000_days(tt) / CENTURY) * ARCSEC).rem_euclid(TAU);
    let (sn, cn) = node.sin_cos();
    let (s, c) = (fit.args[3] - fit.args[2] + PI).rem_euclid(TAU).sin_cos();
    let (si, ci) = 5.145396_f64.to_radians().sin_cos();
    let mean = [cn * c - sn * s * ci, sn * c + cn * s * ci, s * si];
    let xy = (mean[0] * mean[0] + mean[1] * mean[1]).sqrt();
    if !(xy > 1e-12 && xy.is_finite()) {
        return Err(INVALID);
    }
    let east = [-mean[1] / xy, mean[0] / xy, 0.0];
    let north = cross(mean, east);
    let to_icrf = transpose(mean_ecliptic(tt, PrecessionModel::Iau2006));
    let (e, n) = (fit.value(1), fit.value(2));
    let angle = (e * e + n * n).sqrt();
    let sinc = if angle > 1e-12 {
        angle.sin() / angle
    } else {
        1.0
    };
    let direction = add(
        scale(rotate(to_icrf, mean), angle.cos()),
        scale(
            add(
                scale(rotate(to_icrf, east), e),
                scale(rotate(to_icrf, north), n),
            ),
            sinc,
        ),
    );
    let length = norm(direction);
    let radius = fit.value(3);
    if !(length > 0.0 && radius > 0.0 && length.is_finite() && radius.is_finite()) {
        return Err(INVALID);
    }
    Ok(Event {
        tt,
        position: scale(direction, radius / length),
    })
}

fn fitted(tt: JulianDate) -> Result<(Vector, Vector), Error> {
    let base = ((polynomial(M, j2000_days(tt) / CENTURY) * ARCSEC - PI) / TAU).floor() as i64;
    let mut lo = base;
    let mut hi = base;
    let mut left = fitted_event(lo)?;
    let mut right = left;
    let mut step = 1_i64;
    while !(left.tt <= tt && tt < right.tt) {
        if tt < left.tt {
            hi = lo;
            right = left;
            lo = base.checked_sub(step).ok_or(INVALID)?;
            left = fitted_event(lo)?;
        } else {
            lo = hi;
            left = right;
            hi = base.checked_add(step).ok_or(INVALID)?;
            right = fitted_event(hi)?;
        }
        if left.tt >= right.tt {
            return Err(INVALID);
        }
        step = step.checked_mul(2).ok_or(INVALID)?;
    }
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        let event = fitted_event(mid)?;
        if !(left.tt < event.tt && event.tt < right.tt) {
            return Err(INVALID);
        }
        if event.tt <= tt {
            left = event;
            lo = mid;
        } else {
            right = event;
            hi = mid;
        }
    }
    let previous = fitted_event(lo - 1)?;
    let next = fitted_event(hi + 1)?;
    if !(previous.tt < left.tt && left.tt <= tt && tt < right.tt && right.tt < next.tt) {
        return Err(INVALID);
    }
    let span = days(right.tt, left.tt);
    let a = scale(
        sub(right.position, previous.position),
        1.0 / days(right.tt, previous.tt),
    );
    let b = scale(
        sub(next.position, left.position),
        1.0 / days(next.tt, left.tt),
    );
    let u = days(tt, left.tt) / span;
    let (u2, u3) = (u * u, u * u * u);
    let position = add(
        add(
            scale(left.position, 2.0 * u3 - 3.0 * u2 + 1.0),
            scale(a, (u3 - 2.0 * u2 + u) * span),
        ),
        add(
            scale(right.position, -2.0 * u3 + 3.0 * u2),
            scale(b, (u3 - u2) * span),
        ),
    );
    let velocity = add(
        add(
            scale(left.position, (6.0 * u2 - 6.0 * u) / span),
            scale(a, 3.0 * u2 - 4.0 * u + 1.0),
        ),
        add(
            scale(right.position, (-6.0 * u2 + 6.0 * u) / span),
            scale(b, 3.0 * u2 - 2.0 * u),
        ),
    );
    Ok((position, velocity))
}

fn osculating(r: Vector, v: Vector, a: Vector) -> Result<(Vector, Vector), Error> {
    let radius = norm(r);
    if !(radius > 0.0 && radius.is_finite()) {
        return Err(INVALID);
    }
    let inv_r = 1.0 / radius;
    let inv_r3 = inv_r * inv_r * inv_r;
    let rv = dot(r, v);
    let h = cross(r, v);
    let dh = cross(r, a);
    let ecc = sub(scale(cross(v, h), 1.0 / MU), scale(r, inv_r));
    let ecc_rate = sub(
        scale(add(cross(a, h), cross(v, dh)), 1.0 / MU),
        sub(scale(v, inv_r), scale(r, rv * inv_r3)),
    );
    let e = norm(ecc);
    if !(e > 1e-12 && e.is_finite()) {
        return Err(INVALID);
    }
    let de = dot(ecc, ecc_rate) / e;
    let direction = scale(ecc, -1.0 / e);
    let rate = sub(scale(ecc, de / (e * e)), scale(ecc_rate, 1.0 / e));
    let energy = 0.5 * dot(v, v) - MU * inv_r;
    let d_energy = dot(v, a) + MU * rv * inv_r3;
    if !(energy < 0.0 && energy.is_finite()) {
        return Err(INVALID);
    }
    let axis = -MU / (2.0 * energy);
    let d_axis = MU * d_energy / (2.0 * energy * energy);
    let distance = axis * (1.0 + e);
    let d_distance = d_axis * (1.0 + e) + axis * de;
    Ok((
        scale(direction, distance),
        scale(
            add(scale(rate, distance), scale(direction, d_distance)),
            DAY,
        ),
    ))
}

impl Ephemeris {
    /// Evaluate the selected lunar apogee and its analytic kinematics at TT.
    pub fn lunar_apogee_tt(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
        model: LunarApogeeModel<'_>,
    ) -> Result<LunarApogeePosition, Error> {
        let ((p, v), extrapolated) = match model {
            LunarApogeeModel::OsculatingGeometric => {
                let (state, acceleration) = self.state_at_epoch_with_derivatives::<true>(
                    MOON,
                    EARTH,
                    tdb_from_tt(tt, self.tdb_model),
                )?;
                (
                    osculating(state.position_km, state.velocity_km_s, acceleration)?,
                    false,
                )
            }
            LunarApogeeModel::OsculatingApparent(corrections) => {
                let motion =
                    self.apparent_kinematics_tt(MOON, tt, ApparentFrame::Icrf, corrections)?;
                (
                    osculating(
                        motion.position_km,
                        motion.velocity_km_s,
                        motion.acceleration_km_s2,
                    )?,
                    false,
                )
            }
            LunarApogeeModel::FittedDe441 => (
                fitted(tt)?,
                tt < JulianDate::from_jd(data::COVERAGE_START)?
                    || tt > JulianDate::from_jd(data::COVERAGE_END)?,
            ),
        };
        let (rotation, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        let [x, y, z] = rotate(rotation, p);
        let [dx, dy, dz] = add(rotate(rotation, v), rotate(rate, p));
        let xy = x.hypot(y);
        let r = xy.hypot(z);
        if !(xy > 1e-14 * r
            && r > 0.0
            && r.is_finite()
            && [dx, dy, dz].into_iter().all(f64::is_finite))
        {
            return Err(INVALID);
        }
        Ok(LunarApogeePosition {
            frame,
            longitude_rad: y.atan2(x).rem_euclid(TAU),
            latitude_rad: z.atan2(xy),
            longitude_rate_rad_per_day: (x * dy - y * dx) / (xy * xy),
            latitude_rate_rad_per_day: (xy * dz - z * (x * dx + y * dy) / xy) / (r * r),
            distance_km: r,
            distance_rate_km_per_day: (x * dx + y * dy + z * dz) / r,
            extrapolated,
        })
    }

    /// As [`Self::lunar_apogee_tt`], with an input UT1 epoch.
    pub fn lunar_apogee_ut1(
        &mut self,
        ut1: JulianDate,
        frame: ApparentFrame,
        model: LunarApogeeModel<'_>,
    ) -> Result<LunarApogeePosition, Error> {
        self.lunar_apogee_tt(self.ut1_to_tt(ut1)?, frame, model)
    }
}
