//! Continuous circular-limb width of the swept visible core. Port of
//! Taiyin's circular core path calculation, independent of map sampling.
use super::profiled::{offset, surface, EARTH_KM};
use super::row::{as_geo, track_unit};
use super::*;
use crate::frames::cross;

const SUN_KM: f64 = 695700.0;

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

struct EarthFixedPair {
    moon: Vector,
    sun: Vector,
}

pub(super) struct CircularCorePath {
    polynomial: Polynomial,
    eclipse: SolarEclipse,
    moon_radius_km: f64,
}

impl CircularCorePath {
    pub(super) fn new(
        eph: &mut Ephemeris,
        near_tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Self, Error> {
        let eclipse = eph
            .solve_solar_eclipse_at_tt_with_models(near_tt, models)?
            .ok_or(Error::SolarEclipseDidNotConverge)?;
        let peak = eclipse.maximum;
        let hours = 24.0
            * days_from(eclipse.contacts.p1, peak)
                .abs()
                .max(days_from(eclipse.contacts.p4, peak).abs());
        let moon_radius_km = models.moon_radius.km();
        let polynomial =
            Polynomial::fit_for_path(peak, 6.0_f64.max(2.0 * hours + 2.0), moon_radius_km, |tt| {
                let pair = seed_pair(eph, tt, models.corrections)?;
                let ut1 = eph.tt_to_ut1(tt)?;
                Ok((pair, eph.greenwich_apparent_sidereal_time(ut1, tt)))
            })?;
        Ok(Self {
            polynomial,
            eclipse,
            moon_radius_km,
        })
    }

    fn pair(&self, t_days: f64) -> EarthFixedPair {
        let e = self.polynomial.route_at(t_days * 24.0);
        let ra = -e.mu_deg.to_radians();
        let (sr, cr) = ra.sin_cos();
        let (sd, cd) = e.d_deg.to_radians().sin_cos();
        let axis = [cr * cd, sr * cd, sd];
        let xhat = [-sr, cr, 0.0];
        let yhat = cross(axis, xhat);
        let moon: Vector =
            std::array::from_fn(|i| EARTH_KM * (xhat[i] * e.x + yhat[i] * e.y - axis[i] * e.zeta));
        // Recover the instantaneous cone slope from l2 and zeta rather
        // than using f2 at the polynomial's reference epoch.
        let slope = (self.moon_radius_km / EARTH_KM - e.l2) / e.zeta;
        let distance = (SUN_KM - self.moon_radius_km) / slope;
        EarthFixedPair {
            moon,
            sun: std::array::from_fn(|i| moon[i] - axis[i] * distance),
        }
    }

    fn center(&self, tt: JulianDate) -> Option<Geo> {
        let e = self
            .polynomial
            .route_at(days_from(tt, self.eclipse.maximum) * 24.0);
        Frame::at(&e, 0.0).shadow_axis([-e.x, e.y]).map(|p| p.0)
    }

    pub(super) fn width(&self, row: &SolarEclipseRouteRow) -> Result<Option<f64>, Error> {
        let Some(route_center) = row.center_line else {
            return Ok(None);
        };
        let tt = row.jd_tt;
        let h = 10.0 / 86400.0;
        let before_step = self
            .eclipse
            .contacts
            .c1
            .map_or(h, |begin| (days_from(tt, begin) / 2.0).clamp(0.0, h));
        let after_step = self
            .eclipse
            .contacts
            .c4
            .map_or(h, |end| (days_from(end, tt) / 2.0).clamp(0.0, h));
        let center = self.center(tt).unwrap_or_else(|| as_geo(route_center));
        let before = if before_step > 0.0 {
            self.center(shift_days(tt, -before_step)?)
        } else {
            None
        };
        let after = if after_step > 0.0 {
            self.center(shift_days(tt, after_step)?)
        } else {
            None
        };
        let Some([te, tn]) = track_unit(center, before, after) else {
            return Ok(None);
        };
        let peak = self.eclipse.maximum;
        let start = days_from(self.eclipse.contacts.p1, peak);
        let end = days_from(self.eclipse.contacts.p4, peak);
        let mut nodes: [f64; 18] = std::array::from_fn(|i| start + (end - start) * i as f64 / 16.0);
        nodes[17] = days_from(tt, peak);
        nodes.sort_by(f64::total_cmp);
        let pairs = nodes.map(|t| self.pair(t));
        let clearance = |km: f64| -> f64 {
            let geo = offset(center, -km * tn, km * te);
            let (sl, cl) = geo.lon.sin_cos();
            let (sp, cp) = geo.lat.sin_cos();
            let normal = [cl * cp, sl * cp, sp];
            let point = surface(geo, 0.0);
            let score = |pair: &EarthFixedPair| {
                let moon = sub(pair.moon, point);
                let sun = sub(pair.sun, point);
                let md = norm(moon);
                let sd = norm(sun);
                let radius = (self.moon_radius_km / md).asin() - (SUN_KM / sd).asin();
                let separation = norm(cross(moon, sun)).atan2(dot(moon, sun));
                let core = (radius - separation) * (radius + separation);
                // Both internal contact and the geometric solar horizon
                // must be inside. The scale only conditions the objective.
                core.min(0.001 * dot(sun, normal) / sd)
            };
            let values = std::array::from_fn::<_, 18, _>(|i| score(&pairs[i]));
            let mut best = values.into_iter().fold(f64::NEG_INFINITY, f64::max);
            for i in 1..nodes.len() - 1 {
                if values[i] >= values[i - 1] && values[i] >= values[i + 1] {
                    best = best.max(maximize(
                        |t| score(&self.pair(t)),
                        nodes[i - 1],
                        nodes[i + 1],
                    ));
                }
            }
            best
        };
        let center_value = clearance(0.0);
        if !(center_value > 0.0) {
            return Ok(None);
        }
        let mut width = 0.0;
        let max_km = EARTH_KM * PI / 2.0;
        for sign in [-1.0, 1.0] {
            let (mut lo, mut fl, mut hi) = (0.0, center_value, EARTH_KM * 0.001);
            let mut fh = clearance(sign * hi);
            while fh > 0.0 && hi < max_km {
                (lo, fl, hi) = (hi, fh, (2.0 * hi).min(max_km));
                fh = clearance(sign * hi);
            }
            if !(fh <= 0.0) {
                return Ok(None);
            }
            let mut side = 0;
            for i in 0..45 {
                if hi - lo <= EARTH_KM * 1.0e-7 {
                    break;
                }
                let mut mid = (lo * fh - hi * fl) / (fh - fl);
                if !(mid > lo && mid < hi) || i % 8 == 7 {
                    mid = (lo + hi) / 2.0;
                }
                let f = clearance(sign * mid);
                if f > 0.0 {
                    (lo, fl) = (mid, f);
                    if side == 1 {
                        fh *= 0.5;
                    }
                    side = 1;
                } else if f < 0.0 {
                    (hi, fh) = (mid, f);
                    if side == -1 {
                        fl *= 0.5;
                    }
                    side = -1;
                } else if f == 0.0 {
                    (lo, hi) = (mid, mid);
                    break;
                } else {
                    return Ok(None);
                }
            }
            width += (lo + hi) / 2.0;
        }
        Ok(Some(width))
    }
}

fn maximize(score: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut x, mut y) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
    let (mut a, mut b) = (score(x), score(y));
    for _ in 0..48 {
        if hi - lo <= 1.0e-8 {
            break;
        }
        if a > b {
            (hi, y, b) = (y, x, a);
            x = hi - ratio * (hi - lo);
            a = score(x);
        } else {
            (lo, x, a) = (x, y, b);
            y = lo + ratio * (hi - lo);
            b = score(y);
        }
    }
    a.max(b)
}
