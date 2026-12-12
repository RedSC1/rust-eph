//! Taiyin's directional penumbral contact scalar on the WGS84 ellipsoid.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::{CorrectionSeries, FAILURE};
use crate::frames::{dot, Matrix, Vector};
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::observer::{WGS84_A_M, WGS84_F};
use crate::{ApparentFrame, Error, JulianDate, LunarLimbModel, SUN_MEAN_RADIUS_KM};

const A: f64 = WGS84_A_M / 1000.0;
const B: f64 = A * (1.0 - WGS84_F);

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

struct Penumbra<'a> {
    moon: Vector,
    sun: Vector,
    axis: Vector,
    sun_moon_km: f64,
    to_moon_fixed: Matrix,
    limb: &'a LunarLimbModel,
}

impl Penumbra<'_> {
    fn surface_margin(&self, lon: f64, lat: f64) -> Result<f64, Error> {
        // `lat` is the ellipsoid parameter, not geodetic latitude.
        let c = lat.cos();
        let surface = [A * c * lon.cos(), A * c * lon.sin(), B * lat.sin()];
        let moon_to_surface = sub(surface, self.moon);
        let axial = dot(moon_to_surface, self.axis);
        if !(axial > 0.0) {
            return Err(FAILURE);
        }
        let axis_point = std::array::from_fn(|i| self.moon[i] + self.axis[i] * axial);
        let distance = norm(sub(surface, axis_point));
        let toward_sun =
            limb_direction_toward(sub(self.moon, surface), sub(self.sun, surface), false)?;
        let view = view_in_rotated_frame(self.to_moon_fixed, moon_to_surface, toward_sun)?;
        let radius = self.limb.radius_m(view)? / 1000.0;
        let penumbra_radius = radius + axial * (SUN_MEAN_RADIUS_KM + radius) / self.sun_moon_km;
        let margin = distance - penumbra_radius;
        if !margin.is_finite() {
            return Err(FAILURE);
        }
        Ok(margin)
    }

    fn minimize(&self, closest_to_center: Vector) -> Result<f64, Error> {
        let [x, y, z] = closest_to_center;
        if !(norm(closest_to_center) > 0.0) {
            return Err(FAILURE);
        }
        let mut lon = y.atan2(x);
        let mut lat = (z / B).atan2(x.hypot(y) / A);
        let mut margin = self.surface_margin(lon, lat)?;
        let mut step = 0.01;
        // Same eight-neighbor scan, shrinking step, and stopping condition
        // as the C++ surface solver. No new fit or frozen limb radius.
        for _ in 0..80 {
            if step * A <= 0.02 {
                break;
            }
            let (mut best_lon, mut best_lat, mut best_margin) = (lon, lat, margin);
            let lon_scale = lat.cos().abs().max(0.05);
            for dlat in [-1.0, 0.0, 1.0] {
                for dlon in [-1.0, 0.0, 1.0] {
                    if dlat == 0.0 && dlon == 0.0 {
                        continue;
                    }
                    let candidate_lat = (lat + dlat * step).clamp(-FRAC_PI_2, FRAC_PI_2);
                    let shifted = (lon + dlon * step / lon_scale + PI) % TAU;
                    let candidate_lon = (if shifted < 0.0 {
                        shifted + TAU
                    } else {
                        shifted
                    }) - PI;
                    let candidate = self.surface_margin(candidate_lon, candidate_lat)?;
                    if candidate < best_margin {
                        (best_lon, best_lat, best_margin) =
                            (candidate_lon, candidate_lat, candidate);
                    }
                }
            }
            if best_margin < margin - 1.0e-8 {
                (lon, lat, margin) = (best_lon, best_lat, best_margin);
            } else {
                step *= 0.5;
            }
        }
        Ok(margin)
    }
}

impl CorrectionSeries<'_, 2> {
    pub(super) fn profiled_penumbra(
        &mut self,
        tt: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<f64, Error> {
        let [moon, sun] = self.at(tt)?;
        let axis = sub(moon, sun);
        let sun_moon_km = norm(axis);
        if !(sun_moon_km.is_finite() && sun_moon_km > 0.0) {
            return Err(FAILURE);
        }
        // normalize3 in the Taiyin global solar solver divides components.
        let axis = axis.map(|x| x / sun_moon_km);
        let s = -dot(moon, axis);
        let closest = std::array::from_fn(|i| moon[i] + s * axis[i]);
        let to_moon_fixed = self
            .eph
            .lunar_limb_to_body_at(tt, ApparentFrame::TrueEquatorOfDate)?;
        let surface = Penumbra {
            moon,
            sun,
            axis,
            sun_moon_km,
            to_moon_fixed,
            limb,
        };
        Ok(-surface.minimize(closest)?)
    }
}
