//! Taiyin's per-epoch lunar-limb refinement of the sampled ground contours.

use super::{seed_pair, Geo, LimitSample, PlanePoint, RouteSample};
use crate::frames::{cross, dot, Matrix, Vector};
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::observer::{WGS84_A_M, WGS84_E2};
use crate::{ApparentFrame, EclipseModels, Ephemeris, Error, JulianDate, LunarLimbModel};
use std::f64::consts::{PI, TAU};

pub(super) const EARTH_KM: f64 = WGS84_A_M / 1000.0;
const FAILURE: Error = Error::SolarEclipseDidNotConverge;

#[derive(Clone, Copy)]
pub(super) enum Contour {
    Outer,
    Core,
    HalfMagnitude,
}

pub(super) struct ProfiledLimb<'a> {
    limb: &'a LunarLimbModel,
    to_body: Matrix,
    moon: Vector,
    sun: Vector,
    smooth_ratio: f64,
    radius_scale: f64,
}

fn subtract(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

pub(super) fn surface(geo: Geo, gast: f64) -> Vector {
    let (sin_lat, cos_lat) = geo.lat.sin_cos();
    let (sin_lon, cos_lon) = geo.lon.sin_cos();
    let n = WGS84_A_M / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();
    let x = n * cos_lat * cos_lon;
    let y = n * cos_lat * sin_lon;
    let (sin_gast, cos_gast) = gast.sin_cos();
    [
        (cos_gast * x - sin_gast * y) * 0.001,
        (sin_gast * x + cos_gast * y) * 0.001,
        n * (1.0 - WGS84_E2) * sin_lat * 0.001,
    ]
}

pub(super) fn offset(geo: Geo, east_km: f64, north_km: f64) -> Geo {
    let distance = east_km.hypot(north_km);
    if distance == 0.0 {
        return geo;
    }
    let (sin_bearing, cos_bearing) = east_km.atan2(north_km).sin_cos();
    let (sin_lat, cos_lat) = geo.lat.sin_cos();
    let (sin_d, cos_d) = (distance / EARTH_KM).sin_cos();
    let lat = (sin_lat * cos_d + cos_lat * sin_d * cos_bearing)
        .clamp(-1.0, 1.0)
        .asin();
    let lon = geo.lon + (sin_bearing * sin_d * cos_lat).atan2(cos_d - sin_lat * lat.sin());
    Geo {
        lon: (lon + PI).rem_euclid(TAU) - PI,
        lat,
    }
}

// The profiled C++ generator uses a separate three-pass projection, not
// the circular route's five-pass iteration that locates smooth endpoints.
fn profiled_generator(
    sample: &RouteSample,
    radius: f64,
    side: f64,
    moon_ratio: f64,
) -> Option<Geo> {
    let [sx, sy] = sample.axis;
    let [vx, vy] = sample.velocity;
    let sz = sample.e.zeta;
    if vx == 0.0 || !radius.is_finite() {
        return None;
    }
    let (mut x, mut y) = (sx - vy / vx * radius * side, sy + side * radius);
    let (mut sin_angle, mut cos_angle) = (0.0, 1.0);
    let mut clipped = false;
    for _ in 0..3 {
        let mut z = 1.0 - x * x - y * y;
        if z < 0.0 {
            if clipped {
                break;
            }
            z = 0.0;
            clipped = true;
        } else {
            z = z.sqrt();
        }
        if sz.abs() > 1e-14 {
            x -= (x - sx) * z / sz;
            y -= (y - sy) * z / sz;
        }
        let rx = vx - TAU * (sample.frame.pole.sin() * z - sample.frame.pole.cos() * y);
        let ry = vy - TAU * sample.frame.pole.cos() * x;
        let speed = rx.hypot(ry);
        if speed <= 0.0 {
            return None;
        }
        sin_angle = side * ry / speed;
        cos_angle = side * rx / speed;
        x = sx - radius * sin_angle;
        y = sy + radius * cos_angle;
    }
    let angle = cos_angle.atan2(-sin_angle);
    let (s, c) = angle.sin_cos();
    let origin = [sx + moon_ratio * c, sy + moon_ratio * s, sz];
    let plane: PlanePoint = [sx + radius * c, sy + radius * s];
    let direction = [plane[0] - origin[0], plane[1] - origin[1], -sz];
    sample
        .frame
        .generator(origin, direction)
        .map(|(geo, _)| geo)
}

impl<'a> ProfiledLimb<'a> {
    pub(super) fn at(
        eph: &mut Ephemeris,
        tt: JulianDate,
        sample: &RouteSample,
        models: EclipseModels<'a>,
    ) -> Result<Option<Self>, Error> {
        let Some(limb) = models.limb else {
            return Ok(None);
        };
        let to_body = eph.lunar_limb_to_body_at(tt, ApparentFrame::TrueEquatorOfDate)?;
        let [moon, sun] = seed_pair(eph, tt, models.corrections)?;
        let distance = norm(subtract(sun, moon));
        let radius_scale = 1.0 + sample.e.zeta * EARTH_KM / distance;
        if distance <= 0.0 || !radius_scale.is_finite() {
            return Err(FAILURE);
        }
        Ok(Some(Self {
            limb,
            to_body,
            moon,
            sun,
            radius_scale,
            smooth_ratio: models.moon_radius.km() / EARTH_KM,
        }))
    }

    fn radius_ratio(&self, moon: Vector, sun: Vector, away: bool) -> Result<f64, Error> {
        let toward = limb_direction_toward(moon, sun, away)?;
        let view = view_in_rotated_frame(self.to_body, moon.map(|x| -x), toward)?;
        let ratio = self.limb.radius_m(view)? / WGS84_A_M;
        if !ratio.is_finite() || ratio <= 0.0 {
            return Err(FAILURE);
        }
        Ok(ratio)
    }

    fn rays(&self, geo: Geo, gast: f64) -> (Vector, Vector) {
        let surface = surface(geo, gast);
        (subtract(self.moon, surface), subtract(self.sun, surface))
    }

    fn scalar(&self, geo: Geo, gast: f64, contour: Contour) -> Result<f64, Error> {
        let (moon, sun) = self.rays(geo, gast);
        let radius = self.radius_ratio(moon, sun, false)? * EARTH_KM;
        let (dm, ds) = (norm(moon), norm(sun));
        if !(dm > 0.0 && ds > 0.0) {
            return Err(FAILURE);
        }
        let cosine = dot(moon, sun);
        let separation = match contour {
            Contour::Core => norm(cross(moon, sun)).atan2(cosine),
            _ => (cosine / (dm * ds)).clamp(-1.0, 1.0).acos(),
        };
        let near_radius = radius.atan2(dm);
        let sun_radius = 695_700.0_f64.atan2(ds);
        let value = match contour {
            Contour::Outer => separation - (sun_radius + near_radius),
            Contour::Core => {
                // The Sun-facing limb bounds totality; the opposite limb
                // bounds annularity, independent of the circular seed.
                let far_radius = (self.radius_ratio(moon, sun, true)? * EARTH_KM).atan2(dm);
                separation + (sun_radius - near_radius).min(far_radius - sun_radius)
            }
            Contour::HalfMagnitude => separation - near_radius,
        };
        if !value.is_finite() {
            return Err(FAILURE);
        }
        Ok(value)
    }

    fn polish(
        &self,
        mut geo: Geo,
        gast: f64,
        contour: Contour,
        near_alignment_only: bool,
    ) -> Result<Option<Geo>, Error> {
        const STEP: f64 = 0.25;
        const TOL: f64 = 1e-8;
        const BRACKET_TOL: f64 = 1e-10;
        let scalar = |geo| self.scalar(geo, gast, contour);
        #[derive(Clone, Copy)]
        struct Step {
            start: Geo,
            value: f64,
            east: f64,
            north: f64,
        }
        let mut previous: Option<Step> = None;
        let mut bracket: Option<(f64, Step)> = None;
        let mut remember_bracket = |end: f64, previous: Option<Step>| {
            if let Some(p) = previous {
                if p.value.is_sign_negative() != end.is_sign_negative() {
                    let km = p.east.hypot(p.north);
                    if bracket.is_none_or(|(best_km, _)| km < best_km) {
                        bracket = Some((km, p));
                    }
                }
            }
        };
        let scout = |origin: Geo, value: f64| -> Result<Option<Step>, Error> {
            const D: f64 = 0.7071067811865475;
            let directions = [
                [1.0, 0.0],
                [-1.0, 0.0],
                [0.0, 1.0],
                [0.0, -1.0],
                [D, D],
                [D, -D],
                [-D, D],
                [-D, -D],
            ];
            let mut km = 0.002;
            for _ in 0..12 {
                for [x, y] in directions {
                    let (east, north) = (km * x, km * y);
                    let other = scalar(offset(origin, east, north))?;
                    if other.abs() <= BRACKET_TOL
                        || other.is_sign_negative() != value.is_sign_negative()
                    {
                        return Ok(Some(Step {
                            start: origin,
                            value,
                            east,
                            north,
                        }));
                    }
                }
                km *= 2.0;
            }
            Ok(None)
        };
        let bisect = |b: Step| -> Result<Option<Geo>, Error> {
            let (mut lo, mut hi) = (0.0, 1.0);
            for i in 0..=32 {
                // The scout can land on the contour without crossing it.
                let mid = if i == 0 { hi } else { 0.5 * (lo + hi) };
                let sample = offset(b.start, mid * b.east, mid * b.north);
                let other = scalar(sample)?;
                if other.abs() <= BRACKET_TOL {
                    return Ok(Some(sample));
                }
                let same_side = other.is_sign_negative() == b.value.is_sign_negative();
                if i == 0 {
                    if same_side {
                        return Ok(None);
                    }
                } else if same_side {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            Ok(None)
        };
        if near_alignment_only {
            let (moon, sun) = self.rays(geo, gast);
            let dist = norm(moon);
            let angle = norm(cross(moon, sun)).atan2(dot(moon, sun));
            let [min, max] = self.limb.radius_bounds_km();
            if angle <= max.atan2(dist) - min.atan2(dist) {
                // Near alignment Newton can jump to a different terrain
                // root. Start from a reproducible bracket around the seed.
                let value = scalar(geo)?;
                if value.abs() <= BRACKET_TOL {
                    return Ok(Some(geo));
                }
                if let Some(step) = scout(geo, value)? {
                    if let Some(point) = bisect(step)? {
                        return Ok(Some(point));
                    }
                }
            }
            return Ok(None);
        }
        for _ in 0..6 {
            let value = scalar(geo)?;
            if value.abs() <= TOL {
                return Ok(Some(geo));
            }
            remember_bracket(value, previous);
            let east =
                (scalar(offset(geo, STEP, 0.0))? - scalar(offset(geo, -STEP, 0.0))?) / (2.0 * STEP);
            let north =
                (scalar(offset(geo, 0.0, STEP))? - scalar(offset(geo, 0.0, -STEP))?) / (2.0 * STEP);
            let norm2 = east * east + north * north;
            if norm2 <= 1e-24 {
                break;
            }
            let (mut de, mut dn) = (-value * east / norm2, -value * north / norm2);
            let distance = de.hypot(dn);
            if !distance.is_finite() {
                return Err(FAILURE);
            }
            if distance > 5.0 {
                de *= 5.0 / distance;
                dn *= 5.0 / distance;
            }
            previous = Some(Step {
                start: geo,
                value,
                east: de,
                north: dn,
            });
            geo = offset(geo, de, dn);
            if distance < 0.002 {
                break;
            }
        }
        let value = scalar(geo)?;
        if value.abs() <= TOL {
            return Ok(Some(geo));
        }
        if !matches!(contour, Contour::Core) {
            return Err(FAILURE);
        }
        remember_bracket(value, previous);
        // An exact TLL1 contour can turn within the Newton stencil. Recover
        // a local sign change, rather than accepting the circular seed.
        let step = match bracket {
            Some((_, step)) => step,
            None => scout(geo, value)?.ok_or(FAILURE)?,
        };
        bisect(step)
    }

    pub(super) fn refine(
        &self,
        sample: &RouteSample,
        smooth_radius: f64,
        side: f64,
        contour: Contour,
        away: bool,
        limit: &mut LimitSample,
    ) -> Result<(), Error> {
        // Keep the circular solver's horizon transition state and tangent
        // endpoint. C++ only replaces the actual sampled boundary point.
        if limit.geo.is_none() {
            return Ok(());
        }
        limit.geo = self.boundary(sample, smooth_radius, side, contour, away)?;
        Ok(())
    }

    pub(super) fn boundary(
        &self,
        sample: &RouteSample,
        smooth_radius: f64,
        side: f64,
        contour: Contour,
        away: bool,
    ) -> Result<Option<Geo>, Error> {
        let (mut radius, mut moon_ratio) = (smooth_radius, self.smooth_ratio);
        for iteration in 0..5 {
            let Some(geo) = profiled_generator(sample, radius, side, moon_ratio) else {
                return Ok(None);
            };
            if iteration == 0 && matches!(contour, Contour::Core) {
                // Near the hybrid transition, bracket from the circular
                // generator before the fixed-point steps amplify seed noise.
                if let Some(point) = self.polish(geo, sample.frame.gast, contour, true)? {
                    return Ok(Some(point));
                }
            }
            let (moon, sun) = self.rays(geo, sample.frame.gast);
            let next_ratio = self.radius_ratio(moon, sun, away)?;
            let next_radius = smooth_radius + (next_ratio - self.smooth_ratio) * self.radius_scale;
            let converged =
                (next_radius - radius).abs() < 1e-10 && (next_ratio - moon_ratio).abs() < 1e-10;
            (radius, moon_ratio) = (next_radius, next_ratio);
            if converged {
                break;
            }
        }
        profiled_generator(sample, radius, side, moon_ratio)
            .map(|geo| {
                self.polish(geo, sample.frame.gast, contour, false)?
                    .ok_or(FAILURE)
            })
            .transpose()
    }
}
