//! Circular-limb Besselian shadow geometry from Taiyin
//! solar_eclipse_besselian_solver.cpp and solar_shadow_geometry.cpp.

use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

use crate::apparent::direction;
use crate::frames::{cross, dot, Vector};
use crate::Error;
#[cfg(test)]
use crate::MOON_MEAN_RADIUS_KM as MOON_KM;

const EARTH_A: f64 = 6_378.137;
pub(super) const EARTH_RATIO: f64 = 1.0 - 1.0 / 298.257_223_563;
const INV_RATIO2: f64 = 1.0 / (EARTH_RATIO * EARTH_RATIO);
const SUN_KM: f64 = 695_700.0;
#[cfg(test)]
pub(super) const MOON_RATIO: f64 = MOON_KM / EARTH_A;
const FAILURE: Error = Error::SolarEclipseDidNotConverge;

fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

pub(super) fn axis_distance2([moon, sun]: [Vector; 2]) -> Result<f64, Error> {
    let (axis, _) = direction(sub(moon, sun))?;
    let projection = dot(moon, axis);
    let q = std::array::from_fn(|i| moon[i] - projection * axis[i]);
    Ok(dot(q, q))
}

fn tolerance(a: f64, b: f64, c: f64) -> f64 {
    64.0 * f64::EPSILON * ((b * b).abs() + (a * c).abs()).max(1.0)
}

fn oblate_dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] * INV_RATIO2
}

pub(super) fn rotate_x([x, y, z]: Vector, cos: f64, sin: f64) -> Vector {
    [x, y * cos - z * sin, y * sin + z * cos]
}

pub(super) struct Intersection {
    a: f64,
    b: f64,
    c: f64,
    discriminant: f64,
}

impl Intersection {
    pub(super) fn new(o: Vector, v: Vector, cos: f64, sin: f64) -> Result<Self, Error> {
        let o = rotate_x(o, cos, sin);
        let v = rotate_x(v, cos, sin);
        let a = oblate_dot(v, v);
        let b = oblate_dot(o, v);
        let c = oblate_dot(o, o) - 1.0;
        let raw = b * b - a * c;
        if !(a > 0.0 && a.is_finite() && b.is_finite() && c.is_finite() && raw.is_finite()) {
            return Err(FAILURE);
        }
        let discriminant = if raw >= -tolerance(a, b, c) {
            raw.max(0.0)
        } else {
            raw
        };
        Ok(Self {
            a,
            b,
            c,
            discriminant,
        })
    }

    pub(super) fn nearest_parameter(&self) -> Option<f64> {
        let Self {
            a,
            b,
            c,
            discriminant,
        } = *self;
        if discriminant < 0.0 {
            return None;
        }
        if discriminant == 0.0 {
            return Some(-b / a);
        }
        let root = discriminant.sqrt();
        let q = -b - root.copysign(b);
        let first = q / a;
        let second = if q != 0.0 { c / q } else { (-b + root) / a };
        let (lo, hi) = if first <= second {
            (first, second)
        } else {
            (second, first)
        };
        Some(if hi.abs() < lo.abs() { hi } else { lo })
    }
}

/// Cache the angle-independent terms of the cone discriminant. The exact
/// generator arithmetic is used near tangency, as in the C++ optimized path.
struct Cone {
    x: f64,
    y: f64,
    z: f64,
    radius: f64,
    delta: f64,
    moon_ratio: f64,
    cos: f64,
    sin: f64,
    oo: f64,
    vv: f64,
    ov: f64,
    os: f64,
    vs: f64,
    ns: f64,
}

impl Cone {
    fn new(x: f64, y: f64, z: f64, radius: f64, cos: f64, sin: f64, moon_ratio: f64) -> Self {
        let oy = y * cos - z * sin;
        let oz = y * sin + z * cos;
        let vy = z * sin;
        let vz = -z * cos;
        Self {
            x,
            y,
            z,
            radius,
            delta: radius - moon_ratio,
            moon_ratio,
            cos,
            sin,
            oo: x * x + oy * oy + oz * oz * INV_RATIO2,
            vv: vy * vy + vz * vz * INV_RATIO2,
            ov: oy * vy + oz * vz * INV_RATIO2,
            os: oy * cos + oz * sin * INV_RATIO2,
            vs: vy * cos + vz * sin * INV_RATIO2,
            ns: cos * cos + sin * sin * INV_RATIO2,
        }
    }

    fn sample(&self, cosine: f64, sine: f64) -> Result<f64, Error> {
        let r = self.moon_ratio;
        let d = self.delta;
        let nn = cosine * cosine + self.ns * sine * sine;
        let on = self.x * cosine + self.os * sine;
        let vn = self.vs * sine;
        let a = self.vv + 2.0 * d * vn + d * d * nn;
        let b = self.ov + d * on + r * vn + r * d * nn;
        let c = self.oo + 2.0 * r * on + r * r * nn - 1.0;
        let discriminant = b * b - a * c;
        let (value, vertex) = if !(a > 0.0
            && a.is_finite()
            && b.is_finite()
            && c.is_finite()
            && discriminant.is_finite())
            || discriminant.abs() <= 8.0 * tolerance(a, b, c)
        {
            let origin = [self.x + r * cosine, self.y + r * sine, self.z];
            let basis = [
                self.x + self.radius * cosine,
                self.y + self.radius * sine,
                0.0,
            ];
            let q = Intersection::new(origin, sub(basis, origin), self.cos, self.sin)?;
            (q.discriminant / q.a, -q.b / q.a)
        } else {
            (discriminant / a, -b / a)
        };
        Ok(if vertex > 0.0 {
            value
        } else {
            f64::NEG_INFINITY
        })
    }

    fn at(&self, theta: f64) -> Result<f64, Error> {
        self.sample(theta.cos(), theta.sin())
    }

    fn maximum(&self) -> Result<f64, Error> {
        const N: usize = 24;
        const STEP: f64 = TAU / N as f64;
        static ANGLES: OnceLock<[(f64, f64); N]> = OnceLock::new();
        let grid = ANGLES.get_or_init(|| {
            std::array::from_fn(|i| {
                let t = STEP * i as f64;
                (t.cos(), t.sin())
            })
        });
        let (mut theta, mut best) = (0.0, f64::NEG_INFINITY);
        for (i, &(cos, sin)) in grid.iter().enumerate() {
            let v = self.sample(cos, sin)?;
            if v.is_finite() && v > best {
                (theta, best) = (STEP * i as f64, v);
            }
        }
        if !best.is_finite() {
            return Err(FAILURE);
        }
        let golden = (5.0_f64.sqrt() - 1.0) * 0.5;
        let (mut lo, mut hi) = (theta - STEP, theta + STEP);
        let (mut c, mut d) = (hi - golden * (hi - lo), lo + golden * (hi - lo));
        let (mut fc, mut fd) = (self.at(c)?, self.at(d)?);
        for _ in 0..28 {
            if fc > fd {
                (hi, d, fd) = (d, c, fc);
                c = hi - golden * (hi - lo);
                fc = self.at(c)?;
            } else {
                (lo, c, fc) = (c, d, fd);
                d = lo + golden * (hi - lo);
                fd = self.at(d)?;
            }
        }
        let best = fc.max(fd);
        if best.is_finite() {
            Ok(best)
        } else {
            Err(FAILURE)
        }
    }
}

/// Core cone overlap at a Besselian polynomial epoch, without requiring a
/// central-axis intersection.
pub(super) fn core_cone_discriminant(
    x: f64,
    y: f64,
    zeta: f64,
    radius: f64,
    dec_deg: f64,
    moon_ratio: f64,
) -> Result<f64, Error> {
    let w = PI / 2.0 + dec_deg * PI / 180.0;
    Cone::new(-x, y, zeta, radius, w.cos(), w.sin(), moon_ratio).maximum()
}

pub(super) struct Shadow {
    x: f64,
    y: f64,
    zeta: f64,
    l1: f64,
    pub(super) l2: f64,
    tan_f2: f64,
    cos: f64,
    sin: f64,
    moon_ratio: f64,
    axis_ra: f64,
}

impl Shadow {
    #[cfg(test)]
    pub(super) fn from_pair(pair: [Vector; 2]) -> Result<Self, Error> {
        Self::with_moon_radius(pair, MOON_KM)
    }

    pub(super) fn with_moon_radius([moon, sun]: [Vector; 2], moon_km: f64) -> Result<Self, Error> {
        let (axis, distance) = direction(sub(moon, sun))?;
        let mut cross_axis = cross([0.0, 0.0, 1.0], axis);
        if dot(cross_axis, cross_axis).sqrt() < 1e-12 {
            cross_axis = cross([1.0, 0.0, 0.0], axis);
        }
        let (x_hat, _) = direction(cross_axis)?;
        let (y_hat, _) = direction(cross(axis, x_hat))?;
        let zeta = -dot(moon, axis);
        let tan_f1 = (SUN_KM + moon_km) / distance;
        let tan_f2 = (SUN_KM - moon_km) / distance;
        let dec_deg = axis[2].clamp(-1.0, 1.0).asin() * 180.0 / PI;
        let w = PI / 2.0 + dec_deg * PI / 180.0;
        Ok(Self {
            x: dot(moon, x_hat) / EARTH_A,
            y: dot(moon, y_hat) / EARTH_A,
            zeta: zeta / EARTH_A,
            l1: (moon_km + zeta * tan_f1) / EARTH_A,
            l2: (moon_km - zeta * tan_f2) / EARTH_A,
            tan_f2,
            cos: w.cos(),
            sin: w.sin(),
            moon_ratio: moon_km / EARTH_A,
            axis_ra: axis[1].atan2(axis[0]),
        })
    }

    pub(super) fn axis_location(&self, gast: f64) -> Option<(f64, f64)> {
        let t = self.axis().ok()?.nearest_parameter()?;
        let [x, y, z] = rotate_x([-self.x, self.y, 2.0 - 2.0 * t], self.cos, self.sin);
        let lat = (z * INV_RATIO2).atan2(x.hypot(y)).to_degrees();
        let rotation = self.axis_ra - PI / 2.0 - gast;
        let lon = (y.atan2(x) + rotation + PI).rem_euclid(TAU) - PI;
        Some((lat, lon.to_degrees()))
    }

    pub(super) fn event_geometry(
        &self,
        penumbra: f64,
        profiled: bool,
        axis_location: Option<super::SolarEclipsePathPoint>,
    ) -> super::SolarEclipseGeometry {
        super::SolarEclipseGeometry {
            axis_distance_km: self.x.hypot(self.y) * EARTH_A,
            penumbra_radius_km: self.l1 * EARTH_A,
            core_radius_km: self.l2 * EARTH_A,
            penumbral_margin_km: if profiled {
                -penumbra
            } else {
                ((1.0 - penumbra).max(0.0).sqrt() - 1.0) * EARTH_A
            },
            central_margin_km: (self.x.hypot(self.y / EARTH_RATIO) - 1.0) * EARTH_A,
            axis_location,
        }
    }
    fn axis(&self) -> Result<Intersection, Error> {
        Intersection::new([-self.x, self.y, 2.0], [0.0, 0.0, -2.0], self.cos, self.sin)
    }

    pub(super) fn central(&self) -> Result<f64, Error> {
        Ok(self.axis()?.discriminant)
    }

    pub(super) fn cone(&self, penumbra: bool) -> Result<f64, Error> {
        Cone::new(
            -self.x,
            self.y,
            self.zeta,
            if penumbra { self.l1 } else { self.l2 },
            self.cos,
            self.sin,
            self.moon_ratio,
        )
        .maximum()
    }

    pub(super) fn central_is_total(&self, at_contact: bool) -> Result<bool, Error> {
        let axis = self.axis()?;
        // At C1/C4 use the limiting surface point, even if the reported
        // contact (a bracket midpoint) is a fraction of a millisecond outside.
        let t = if at_contact {
            Some(-axis.b / axis.a)
        } else {
            axis.nearest_parameter()
        };
        let z = t.map_or(0.0, |p| 2.0 - 2.0 * p);
        Ok(self.l2 + z * self.tan_f2 >= 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tangent_keeps_the_core_sign_when_the_contact_is_rounded() {
        let mut shadow = Shadow {
            axis_ra: 0.0,
            x: 0.9999,
            y: 0.0,
            zeta: 60.0,
            l1: 0.55,
            l2: -1e-6,
            tan_f2: 0.0046,
            cos: 1.0,
            sin: 0.0,
            moon_ratio: MOON_RATIO,
        };
        // The near-side intersection is already total, but the limiting
        // tangent point is still annular.
        assert!(shadow.central_is_total(false).unwrap());
        assert!(!shadow.central_is_total(true).unwrap());
        shadow.x = 1.0001;
        assert!(shadow.central().unwrap() < 0.0);
        assert!(!shadow.central_is_total(true).unwrap());
    }

    #[test]
    fn oblate_axis_and_grazing_shadow_are_distinct() {
        let mut v = Shadow {
            axis_ra: 0.0,
            x: 0.0,
            y: EARTH_RATIO,
            zeta: 60.0,
            l1: 0.55,
            l2: 0.003,
            tan_f2: 0.0046,
            cos: 0.0,
            sin: 1.0,
            moon_ratio: MOON_RATIO,
        };
        assert!(v.central().unwrap().abs() < 2e-15);
        v.y += 0.001;
        assert!(v.central().unwrap() < 0.0);
        assert!(v.cone(false).unwrap() > 0.0);
        v.y += 0.1;
        assert!(v.cone(false).unwrap() < 0.0);
        assert!(v.cone(true).unwrap() > 0.0);
        v.y += 0.5;
        assert!(v.cone(true).unwrap() < 0.0);
    }
}
