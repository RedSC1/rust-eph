//! Station motion and the model-aware observed-position rate pipeline.

use super::*;
use crate::body_id::EARTH;
use crate::frames::{cross, Matrix};
use crate::time::EarthOrientationMotion;
use crate::{
    iers, ApparentCorrections, EarthOrientationSample, NutationModel, PrecessionModel, Refraction,
    StarAstrometry, StarMotionOptions, StarTarget, UtcDateTime,
};

const H: f64 = 0.001; // Taiyin's coordinate transform derivative step, in days.

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StationMotion {
    /// ICRF offset from Earth's center, in km and km/s.
    pub icrf: State,
    pub acceleration_km_s2: [f64; 3],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizontalRates {
    /// Undefined at zenith or nadir; angles are in radians per day.
    pub azimuth_rad_per_day: Option<f64>,
    pub altitude_rad_per_day: Option<f64>,
    pub distance_km_per_s: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ObservedMotion {
    pub apparent_icrf: State,
    pub horizontal: HorizontalPosition,
    pub rates: HorizontalRates,
    pub refracted_horizontal: HorizontalPosition,
    pub refracted_rates: HorizontalRates,
    /// The observed/predicted EOP used by the UTC entry point, if any.
    pub earth_orientation: Option<EarthOrientationSample>,
}

#[derive(Clone, Copy, Debug)]
pub struct ObservedOptions<'a> {
    pub apparent: ApparentCorrections<'a>,
    pub refraction: Refraction,
}

struct HorizonProjection {
    equator: Matrix,
    equator_rate: Matrix,
    gast: f64,
    sidereal_rate: f64,
}

impl Default for ObservedOptions<'_> {
    fn default() -> Self {
        Self {
            apparent: ApparentCorrections::default(),
            refraction: Refraction::None,
        }
    }
}

impl Ephemeris {
    /// Fixed-star horizontal directions and rates, with the same simple
    /// WGS84 station and sidereal-rate convention as `calc_observed_star_ut`.
    /// Explicit polar-motion/LOD corrections are not part of this mode.
    pub fn star_observed_motion_at(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        options: StarMotionOptions,
        refraction: Refraction,
    ) -> Result<ObservedMotion, Error> {
        refraction.validate()?;
        let offset = self.simple_observer_station(ut1, tt, site)?;
        let state = self.star_icrf_motion(star, tt, Some(offset), options)?;
        self.project_observed_motion((ut1, tt), site, state, 0.0, refraction, None)
    }

    pub fn star_observed_motion_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        site: GeodeticObserver,
        options: StarMotionOptions,
        refraction: Refraction,
    ) -> Result<ObservedMotion, Error> {
        self.star_observed_motion_at(star, ut1, self.ut1_to_tt(ut1)?, site, options, refraction)
    }

    /// Fixed stars with one observer, epoch, and output-frame transform.
    /// Unknown names are reported at their input indices.
    pub fn star_observed_motions_ut1(
        &mut self,
        stars: &[StarTarget<'_>],
        ut1: JulianDate,
        site: GeodeticObserver,
        options: StarMotionOptions,
        refraction: Refraction,
    ) -> Result<Vec<Result<ObservedMotion, Error>>, Error> {
        if stars.is_empty() {
            return Ok(Vec::new());
        }
        let tt = self.ut1_to_tt(ut1)?;
        refraction.validate()?;
        let offset = self.simple_observer_station(ut1, tt, site)?;
        let projection = self.horizon_projection(ut1, tt)?;
        Ok(stars
            .iter()
            .map(|&star| {
                let state =
                    self.star_icrf_motion(star.resolve(self)?, tt, Some(offset), options)?;
                projection.project(site, state, 0.0, refraction, None)
            })
            .collect())
    }

    pub(crate) fn simple_observer_station(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
    ) -> Result<StationMotion, Error> {
        site.validate()?;
        if site.earth_rotation != EarthRotationCorrections::default() {
            return Err(Error::InvalidObserver);
        }
        // C++ differentiates only the slow mean-frame transform. The ERA
        // rotation and both of its derivatives are analytic.
        let model = self.precession_model();
        let mut slow = |t: JulianDate| {
            let precession = self.apparent_frame_matrix_tt(t, ApparentFrame::MeanEquatorOfDate);
            let eo = crate::earth_orientation::mean_equation_of_origins(
                &mut self.origin_cache,
                model,
                t,
            );
            multiply(transpose(precession), rz(eo))
        };
        let before = slow(tt.add_seconds(-H * DAY_SECONDS)?);
        let after = slow(tt.add_seconds(H * DAY_SECONDS)?);
        let at = slow(tt);
        let (m1, m2) = matrix_derivatives(before, at, after);
        let p = apply(rz(-iers::era(ut1)), ecef_km(site));
        let w = ERA_RATE_RAD_S * DAY_SECONDS;
        let v = [-w * p[1], w * p[0], 0.0];
        let a = [-w * v[1], w * v[0], 0.0];
        Ok(per_second(
            apply(at, p),
            plus(apply(at, v), apply(m1, p)),
            plus(plus(apply(at, a), times(apply(m1, v), 2.0)), apply(m2, p)),
        ))
    }

    /// ICRF station motion at explicit UT1 and TT. Any manually supplied
    /// polar motion and LOD are held fixed across the local derivative.
    pub fn station_motion_at(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
    ) -> Result<StationMotion, Error> {
        self.observation_station(ut1, tt, site, None)
    }

    /// ICRF station motion using the instance's leap and full EOP tables.
    /// This precise path never uses the UTC estimate policy.
    pub fn station_motion_utc(
        &mut self,
        utc: UtcDateTime,
        site: GeodeticObserver,
    ) -> Result<StationMotion, Error> {
        let (ut1, tt, eop) = self.precise_observer_time(utc)?;
        self.observation_station(ut1, tt, site, Some(&eop))
    }

    /// Topocentric ICRF and horizon positions and rates at explicit UT1/TT.
    /// Uses the moving station transform, unlike the older position-only
    /// snapshot. No position, routing, or derivative fallback is used.
    pub fn observed_motion_at(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
    ) -> Result<ObservedMotion, Error> {
        self.observed_motion(target, ut1, tt, site, opts, None)
    }

    /// As above, estimating TT with the selected historical ΔT preset.
    pub fn observed_motion_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
    ) -> Result<ObservedMotion, Error> {
        self.observed_motion_at(target, ut1, self.ut1_to_tt(ut1)?, site, opts)
    }

    /// Topocentric positions and rates using explicitly loaded full EOP.
    /// The site must not also supply manual Earth rotation corrections.
    pub fn observed_motion_utc(
        &mut self,
        target: i32,
        utc: UtcDateTime,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
    ) -> Result<ObservedMotion, Error> {
        let (ut1, tt, eop) = self.precise_observer_time(utc)?;
        self.observed_motion(target, ut1, tt, site, opts, Some(&eop))
    }

    /// Same-site batch; resolve the common UT1 and prepare the station once.
    pub fn observed_motions_ut1(
        &mut self,
        targets: &[i32],
        ut1: JulianDate,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
    ) -> Result<Vec<Result<ObservedMotion, Error>>, Error> {
        if targets.is_empty() {
            return Ok(Vec::new());
        }
        self.observed_motions(targets, ut1, self.ut1_to_tt(ut1)?, site, opts, None)
    }

    /// Same-site UTC batch. Requires full EOP, just like the scalar call.
    pub fn observed_motions_utc(
        &mut self,
        targets: &[i32],
        utc: UtcDateTime,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
    ) -> Result<Vec<Result<ObservedMotion, Error>>, Error> {
        let (ut1, tt, eop) = self.precise_observer_time(utc)?;
        self.observed_motions(targets, ut1, tt, site, opts, Some(&eop))
    }

    fn observed_motions(
        &mut self,
        targets: &[i32],
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
        eop: Option<&EarthOrientationMotion>,
    ) -> Result<Vec<Result<ObservedMotion, Error>>, Error> {
        if targets.is_empty() {
            return Ok(Vec::new());
        }
        opts.refraction.validate()?;
        let station = self.observation_station(ut1, tt, site, eop)?;
        let projection = self.horizon_projection(ut1, tt)?;
        Ok(targets
            .iter()
            .map(|&target| {
                let (apparent, delay) = self.corrected_observer_motion(
                    target,
                    EARTH,
                    tt,
                    Some((station.icrf, station.acceleration_km_s2)),
                    opts.apparent,
                )?;
                projection.project(site, apparent, delay, opts.refraction, eop)
            })
            .collect())
    }

    fn observation_station(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        eop: Option<&EarthOrientationMotion>,
    ) -> Result<StationMotion, Error> {
        site.validate()?;
        let ecef = ecef_km(site);
        if let Some(eop) = eop {
            if site.earth_rotation != EarthRotationCorrections::default() {
                return Err(Error::InvalidObserver);
            }
            let sample = eop.sample;
            let polar_at = |delta_days: f64| {
                let [x, y, s] = eop.polar_rate_per_day.map(|v| v * delta_days);
                apply(
                    polar(
                        sample.xp_rad + x,
                        sample.yp_rad + y,
                        sample.tio_locator_rad + s,
                    ),
                    ecef,
                )
            };
            let rotation = rz(-iers::era(ut1));
            let a = polar_at(0.0);
            let b = polar_at(-H);
            let c = polar_at(H);
            let p = apply(rotation, a);
            let v = apply(rotation, d1(b, c));
            let acc = apply(rotation, d2(b, a, c));
            let omega = ERA_RATE_RAD_S
                * DAY_SECONDS
                * (1.0 + (eop.dut1_rate_per_day - sample.lod_seconds) / DAY_SECONDS);
            let alpha = -ERA_RATE_RAD_S * eop.lod_rate_per_day;
            let z = |x: Vector| [-x[1], x[0], 0.0];
            let cirs_v = plus(times(z(p), omega), v);
            let cirs_a = plus(
                plus(times(z(z(p)), omega * omega), times(z(p), alpha)),
                plus(times(z(v), 2.0 * omega), acc),
            );
            let mut transform = |dt: f64| {
                let epoch = tt.add_seconds(dt * DAY_SECONDS)?;
                self.cirs_to_icrf_with_pole(epoch, sample.dx_rad, sample.dy_rad)
            };
            let before = transform(-H)?;
            let after = transform(H)?;
            let at = transform(0.0)?;
            let (m1, m2) = matrix_derivatives(before, at, after);
            return Ok(per_second(
                apply(at, p),
                plus(apply(at, cirs_v), apply(m1, p)),
                plus(
                    plus(apply(at, cirs_a), times(apply(m1, cirs_v), 2.0)),
                    apply(m2, p),
                ),
            ));
        }
        let EarthRotationCorrections {
            xp_rad,
            yp_rad,
            tio_locator_rad,
            lod_seconds,
        } = site.earth_rotation;
        let p = polar(xp_rad, yp_rad, tio_locator_rad);
        let mut transform = |dt: f64| -> Result<Matrix, Error> {
            let t = tt.add_seconds(dt * DAY_SECONDS)?;
            let u = ut1.add_seconds(dt * (DAY_SECONDS - lod_seconds))?;
            let r = self.of_date_rotations(t);
            let gast = r.house_angles(u).0;
            Ok(multiply(
                transpose(r.rotation_matrix(ApparentFrame::TrueEquatorOfDate)),
                multiply(rz(-gast), p),
            ))
        };
        let before = transform(-H)?;
        let after = transform(H)?;
        let at = transform(0.0)?;
        let (m1, m2) = matrix_derivatives(before, at, after);
        Ok(per_second(
            apply(at, ecef),
            apply(m1, ecef),
            apply(m2, ecef),
        ))
    }

    fn cirs_to_icrf_with_pole(
        &mut self,
        tt: JulianDate,
        dx: f64,
        dy: f64,
    ) -> Result<Matrix, Error> {
        let mut cirs = self.of_date_rotations(tt).cirs_matrix();
        if dx == 0.0 && dy == 0.0 {
            return Ok(transpose(cirs));
        }
        let old = cirs[2];
        let (x, y) = (old[0] + dx, old[1] + dy);
        let r2 = x * x + y * y;
        if r2 >= 1.0 {
            return Err(Error::InvalidObserver);
        }
        if self.precession_model() == PrecessionModel::Iau2006
            && self.nutation_model() == NutationModel::Iau2000A
        {
            let centuries = tt.seconds_since(JulianDate::from_parts(2_451_545, 0.0)?)
                / (DAY_SECONDS * 36_525.0);
            let s = iers::cio_locator(centuries, x, y);
            let e = if r2 > 0.0 { y.atan2(x) } else { 0.0 };
            let d = (r2 / (1.0 - r2)).sqrt().atan();
            return Ok(transpose(multiply(rz(-(e + s)), multiply(ry(d), rz(e)))));
        }
        // For other selected pole models, transport the existing CIO along
        // the short arc. Do not substitute IAU 2006 for the user's model.
        let actual = [x, y, (1.0 - r2).sqrt().copysign(old[2])];
        let v = cross(old, actual);
        let den = 1.0 + dot(old, actual);
        if den <= 0.0 {
            return Err(Error::InvalidObserver);
        }
        for row in &mut cirs[..2] {
            let b = cross(v, *row);
            *row = plus(plus(*row, b), times(cross(v, b), den.recip()));
        }
        cirs[2] = actual;
        Ok(transpose(cirs))
    }

    fn observed_motion(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        opts: ObservedOptions<'_>,
        eop: Option<&EarthOrientationMotion>,
    ) -> Result<ObservedMotion, Error> {
        opts.refraction.validate()?;
        let StationMotion {
            icrf,
            acceleration_km_s2,
        } = self.observation_station(ut1, tt, site, eop)?;
        let (apparent, delay) = self.corrected_observer_motion(
            target,
            EARTH,
            tt,
            Some((icrf, acceleration_km_s2)),
            opts.apparent,
        )?;
        self.project_observed_motion((ut1, tt), site, apparent, delay, opts.refraction, eop)
    }

    fn project_observed_motion(
        &mut self,
        (ut1, tt): (JulianDate, JulianDate),
        site: GeodeticObserver,
        apparent: State,
        delay: f64,
        refraction: Refraction,
        eop: Option<&EarthOrientationMotion>,
    ) -> Result<ObservedMotion, Error> {
        self.horizon_projection(ut1, tt)?
            .project(site, apparent, delay, refraction, eop)
    }

    fn horizon_projection(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
    ) -> Result<HorizonProjection, Error> {
        let mut equator = |dt: f64| -> Result<(Matrix, f64), Error> {
            let r = self.of_date_rotations(tt.add_seconds(dt * DAY_SECONDS)?);
            Ok((
                r.rotation_matrix(ApparentFrame::TrueEquatorOfDate),
                r.house_angles(ut1).0,
            ))
        };
        let (before, g0) = equator(-H)?;
        let (after, g1) = equator(H)?;
        let (at, gast) = equator(0.0)?;
        // The observed-place projection follows Taiyin's true-equator,
        // geodetic longitude/latitude horizon convention even in UTC mode.
        let sidereal_rate = ERA_RATE_RAD_S * DAY_SECONDS
            + ((g1 - g0 + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI) / (2.0 * H);
        Ok(HorizonProjection {
            equator: at,
            equator_rate: std::array::from_fn(|i| d1(before[i], after[i])),
            gast,
            sidereal_rate,
        })
    }
}

impl HorizonProjection {
    fn project(
        &self,
        site: GeodeticObserver,
        apparent: State,
        delay: f64,
        refraction: Refraction,
        eop: Option<&EarthOrientationMotion>,
    ) -> Result<ObservedMotion, Error> {
        let p = apply(self.equator, apparent.position_km);
        let v = plus(
            times(apply(self.equator, apparent.velocity_km_s), DAY_SECONDS),
            apply(self.equator_rate, apparent.position_km),
        );
        let (horizontal, rates) = project(
            p,
            v,
            self.gast + site.longitude_rad,
            self.sidereal_rate,
            site.latitude_rad,
            delay,
        )?;
        let refracted_horizontal = horizontal.with_refraction(refraction)?;
        let refracted_rates = HorizontalRates {
            altitude_rad_per_day: rates
                .altitude_rad_per_day
                .map(|rate| rate * refraction.observed_altitude_slope(horizontal.altitude_rad)),
            ..rates
        };
        Ok(ObservedMotion {
            apparent_icrf: apparent,
            horizontal,
            rates,
            refracted_horizontal,
            refracted_rates,
            earth_orientation: eop.map(|e| e.sample),
        })
    }
}

fn project(
    p: Vector,
    v: Vector,
    lst: f64,
    lst_rate: f64,
    latitude: f64,
    delay: f64,
) -> Result<(HorizontalPosition, HorizontalRates), Error> {
    let (s, c) = lst.sin_cos();
    let (sl, cl) = latitude.sin_cos();
    let enu = [[-s, c, 0.0], [-sl * c, -sl * s, cl], [cl * c, cl * s, sl]];
    let derivative = [
        [-c, -s, 0.0],
        [sl * s, -sl * c, 0.0],
        [-cl * s, cl * c, 0.0],
    ];
    let pos = apply(enu, p);
    let vel = plus(apply(enu, v), times(apply(derivative, p), lst_rate));
    let (azimuth_rad, altitude_rad) = horizontal_angles(pos);
    let [east, north, up] = pos;
    let [de, dn, du] = vel;
    let h2 = east * east + north * north;
    let distance2 = dot(p, p);
    let distance_km = distance2.sqrt();
    if !distance_km.is_finite() || distance_km == 0.0 {
        return Err(Error::UndefinedDirection);
    }
    // An exactly vertical ray has no unique azimuth or two-sided altitude derivative.
    let altitude_rate = azimuth_rad.map(|_| {
        let h = h2.sqrt();
        let dh = (east * de + north * dn) / h;
        (h * du - up * dh) / distance2
    });
    Ok((
        HorizontalPosition {
            azimuth_rad,
            altitude_rad,
            distance_km,
            light_time_seconds: delay,
        },
        HorizontalRates {
            azimuth_rad_per_day: azimuth_rad.map(|_| (north * de - east * dn) / h2),
            altitude_rad_per_day: altitude_rate,
            distance_km_per_s: dot(p, v) / (distance_km * DAY_SECONDS),
        },
    ))
}

fn ecef_km(site: GeodeticObserver) -> Vector {
    let (sl, cl) = site.latitude_rad.sin_cos();
    let (s, c) = site.longitude_rad.sin_cos();
    let n = WGS84_A_M / (1.0 - WGS84_E2 * sl * sl).sqrt();
    [
        (n + site.height_m) * cl * c / 1000.0,
        (n + site.height_m) * cl * s / 1000.0,
        (n * (1.0 - WGS84_E2) + site.height_m) * sl / 1000.0,
    ]
}

fn polar(x: f64, y: f64, s: f64) -> Matrix {
    multiply(rz(-s), multiply(ry(x), rx(y)))
}
fn transpose(m: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}
fn apply(m: Matrix, x: Vector) -> Vector {
    m.map(|row| dot(row, x))
}
fn plus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}
fn times(a: Vector, b: f64) -> Vector {
    a.map(|v| v * b)
}
fn d1(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| (b[i] - a[i]) / (2.0 * H))
}
fn d2(a: Vector, b: Vector, c: Vector) -> Vector {
    std::array::from_fn(|i| ((c[i] - 2.0 * b[i]) + a[i]) / (H * H))
}
fn matrix_derivatives(a: Matrix, b: Matrix, c: Matrix) -> (Matrix, Matrix) {
    (
        std::array::from_fn(|i| d1(a[i], c[i])),
        std::array::from_fn(|i| d2(a[i], b[i], c[i])),
    )
}
fn per_second(p: Vector, v: Vector, a: Vector) -> StationMotion {
    StationMotion {
        icrf: State {
            position_km: p,
            velocity_km_s: times(v, DAY_SECONDS.recip()),
        },
        acceleration_km_s2: times(a, (DAY_SECONDS * DAY_SECONDS).recip()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vertical_has_no_angular_rates_but_retains_range_rate() {
        let (pos, rates) = project([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.0, 6.3, 0.0, 0.0).unwrap();
        assert_eq!(pos.azimuth_rad, None);
        assert_eq!(rates.azimuth_rad_per_day, None);
        assert_eq!(rates.altitude_rad_per_day, None);
        assert_eq!(rates.distance_km_per_s, DAY_SECONDS.recip());
    }
}
