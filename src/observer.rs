//! Earth-bound observers and unrefracted horizon directions.

use std::f64::consts::{FRAC_PI_2, TAU};

use crate::frames::{dot, multiply, rx, ry, rz, OfDateRotations};
use crate::{ApparentFrame, Ephemeris, Error, FramedApparentPosition, JulianDate, State};

mod motion;
pub use motion::{HorizontalRates, ObservedMotion, ObservedOptions, StationMotion};

pub(crate) const WGS84_A_M: f64 = 6_378_137.0;
pub(crate) const WGS84_F: f64 = 1.0 / 298.257_223_563;
pub(crate) const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);
const DAY_SECONDS: f64 = 86_400.0;
const ERA_RATE_RAD_S: f64 = TAU * 1.002_737_811_911_354_6 / DAY_SECONDS;

type Vector = [f64; 3];

/// Optional corrections at the observation epoch. `Default` deliberately
/// neglects both polar motion and variations in length of day.
/// These values do not convert UTC to UT1 or change the celestial pole model.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EarthRotationCorrections {
    pub xp_rad: f64,
    pub yp_rad: f64,
    pub tio_locator_rad: f64,
    /// Excess length of day, seconds, applied to the instantaneous spin rate.
    pub lod_seconds: f64,
}

/// An Earth site, supplied per call rather than stored on the ephemeris.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GeodeticObserver {
    /// East-positive longitude, radians.
    pub longitude_rad: f64,
    /// North-positive WGS84 geodetic latitude, radians.
    pub latitude_rad: f64,
    /// WGS84 ellipsoidal height in meters, not height above the geoid.
    pub height_m: f64,
    pub earth_rotation: EarthRotationCorrections,
}

impl GeodeticObserver {
    /// Use WGS84 with no observed polar-motion or LOD corrections.
    pub fn wgs84(longitude_rad: f64, latitude_rad: f64, height_m: f64) -> Self {
        Self {
            longitude_rad,
            latitude_rad,
            height_m,
            earth_rotation: EarthRotationCorrections::default(),
        }
    }

    pub(crate) fn validate(self) -> Result<(), Error> {
        let GeodeticObserver {
            longitude_rad,
            latitude_rad,
            height_m,
            earth_rotation,
        } = self;
        let EarthRotationCorrections {
            xp_rad,
            yp_rad,
            tio_locator_rad,
            lod_seconds,
        } = earth_rotation;
        if !(-FRAC_PI_2..=FRAC_PI_2).contains(&latitude_rad)
            || ![
                longitude_rad,
                height_m,
                xp_rad,
                yp_rad,
                tio_locator_rad,
                lod_seconds,
            ]
            .into_iter()
            .all(f64::is_finite)
            || height_m <= -WGS84_A_M * (1.0 - WGS84_F)
            || lod_seconds.abs() >= DAY_SECONDS
        {
            return Err(Error::InvalidObserver);
        }
        Ok(())
    }
}

/// Topocentric direction in the site's local horizon. Unrefracted unless
/// explicitly requested or converted with [Self::with_refraction].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizontalPosition {
    /// North = 0, east = π/2. Undefined at zenith and nadir.
    pub azimuth_rad: Option<f64>,
    /// Positive above the local geodetic tangent plane.
    pub altitude_rad: f64,
    pub distance_km: f64,
    pub light_time_seconds: f64,
}

impl HorizontalPosition {
    /// Apply the requested atmosphere model to a geometric altitude once.
    /// The azimuth, distance and light time are unchanged.
    pub fn with_refraction(mut self, model: crate::Refraction) -> Result<Self, Error> {
        model.validate()?;
        self.altitude_rad = model.observed_altitude(self.altitude_rad);
        Ok(self)
    }
}

pub(crate) struct HorizonGeometry {
    pub(crate) position: HorizontalPosition,
    pub(crate) target_equator: Vector,
    up_equator: Vector,
}

impl HorizonGeometry {
    /// Sine of local hour angle; opposite signs at the two meridian crossings.
    pub(crate) fn sin_hour_angle(&self) -> Result<f64, Error> {
        let [x, y, z] = self.target_equator;
        let [mx, my, _] = self.up_equator;
        let length = x.hypot(y);
        let projected_up = mx.hypot(my);
        if projected_up <= 1e-15 || length <= z.abs() * 1e-15 {
            return Err(Error::UndefinedMeridian);
        }
        Ok(((my / projected_up) * (x / length)) - ((mx / projected_up) * (y / length)))
    }
}

pub(crate) struct ObserverAtEpoch {
    pub(crate) icrf: State,
    pub(crate) position_equator_km: Vector,
    pub(crate) east_north_up: [Vector; 3], // local basis expressed in the true equator
}

impl ObserverAtEpoch {
    pub(crate) fn new(
        observer: GeodeticObserver,
        ut1: JulianDate,
        rotations: &OfDateRotations,
    ) -> Result<Self, Error> {
        observer.validate()?;
        let GeodeticObserver {
            longitude_rad,
            latitude_rad,
            height_m,
            earth_rotation,
        } = observer;
        let EarthRotationCorrections {
            xp_rad,
            yp_rad,
            tio_locator_rad,
            lod_seconds,
        } = earth_rotation;
        let (slon, clon) = longitude_rad.sin_cos();
        let (slat, clat) = latitude_rad.sin_cos();
        let n = WGS84_A_M / (1.0 - WGS84_E2 * slat * slat).sqrt();
        let earth_fixed_km = [
            (n + height_m) * clat * clon / 1000.0,
            (n + height_m) * clat * slon / 1000.0,
            (n * (1.0 - WGS84_E2) + height_m) * slat / 1000.0,
        ];
        let polar = multiply(rz(-tio_locator_rad), multiply(ry(xp_rad), rx(yp_rad)));
        let terrestrial_to_equator = multiply(rz(-rotations.house_angles(ut1).0), polar);
        let to_equator = |v| terrestrial_to_equator.map(|row| dot(row, v));
        let p = to_equator(earth_fixed_km);
        let w = ERA_RATE_RAD_S * (1.0 - lod_seconds / DAY_SECONDS);
        // Instantaneous terrestrial spin about the pole: the supplied angles
        // are a snapshot, not a model of polar-motion or celestial-pole rates.
        let v = [-p[1] * w, p[0] * w, 0.0];
        Ok(Self {
            icrf: State {
                position_km: rotations.true_equator_to_icrf(p),
                velocity_km_s: rotations.true_equator_to_icrf(v),
            },
            position_equator_km: p,
            east_north_up: [
                to_equator([-slon, clon, 0.0]),
                to_equator([-slat * clon, -slat * slon, clat]),
                to_equator([clat * clon, clat * slon, slat]),
            ],
        })
    }
}

pub(crate) fn horizontal_angles([east, north, up]: Vector) -> (Option<f64>, f64) {
    let planar = east.hypot(north);
    let azimuth = (planar > up.abs() * 1e-15).then(|| {
        let az = east.atan2(north).rem_euclid(TAU);
        if az == TAU {
            0.0
        } else {
            az
        }
    });
    (azimuth, up.atan2(planar))
}

impl Ephemeris {
    // TT/UT1 true-equator station, as used by Taiyin's final eclipse and
    // observed-position geometry. Difference the whole terrestrial matrix,
    // including precession and nutation, over the same 0.001-day step.
    pub(crate) fn true_equator_station_at(
        &mut self,
        ecef_km: Vector,
        ut1: JulianDate,
        tt: JulianDate,
    ) -> Result<(State, f64), Error> {
        let mut transform = |ut1, tt| {
            let rot = self.of_date_rotations(tt);
            let gast = rot.house_angles(ut1).0;
            let inverse = std::array::from_fn(|i| {
                let mut axis = [0.0; 3];
                axis[i] = 1.0;
                rot.rotate(ApparentFrame::TrueEquatorOfDate, axis)
            });
            (multiply(inverse, rz(-gast)), gast)
        };
        const H: f64 = 0.001 * DAY_SECONDS;
        let (at, gast) = transform(ut1, tt);
        let (before, _) = transform(ut1.add_seconds(-H)?, tt.add_seconds(-H)?);
        let (after, _) = transform(ut1.add_seconds(H)?, tt.add_seconds(H)?);
        let velocity_km_s = std::array::from_fn(|i| {
            let rate = std::array::from_fn(|j| (after[i][j] - before[i][j]) / (2.0 * H));
            dot(rate, ecef_km)
        });
        Ok((
            State {
                position_km: at.map(|row| dot(row, ecef_km)),
                velocity_km_s,
            },
            gast,
        ))
    }

    /// Taiyin's simple observer: rotate by ERA, then apply the slow
    /// GMST/ERA and mean-equator transform. Used by the transit solver.
    pub(crate) fn simple_station_at(
        &mut self,
        observer: GeodeticObserver,
        ut1: JulianDate,
        tt: JulianDate,
    ) -> Result<State, Error> {
        use crate::frames::{j2000_days, mean_equator};
        let (slon, clon) = observer.longitude_rad.sin_cos();
        let (slat, clat) = observer.latitude_rad.sin_cos();
        let n = WGS84_A_M / (1.0 - WGS84_E2 * slat * slat).sqrt();
        let ecef = [
            (n + observer.height_m) * clat * clon / 1000.0,
            (n + observer.height_m) * clat * slon / 1000.0,
            (n * (1.0 - WGS84_E2) + observer.height_m) * slat / 1000.0,
        ];
        let precession = self.precession_model();
        let slow = |eph: &mut Self, epoch| {
            let eo = crate::earth_orientation::mean_equation_of_origins(
                &mut eph.origin_cache,
                precession,
                epoch,
            );
            let mean = mean_equator(j2000_days(epoch), precession).0;
            let inverse = std::array::from_fn(|i| std::array::from_fn(|j| mean[j][i]));
            multiply(inverse, rz(eo))
        };
        let h = 0.001 * DAY_SECONDS;
        let at = slow(self, tt);
        let before = slow(self, tt.add_seconds(-h)?);
        let after = slow(self, tt.add_seconds(h)?);
        let xyz = rz(-crate::iers::era(ut1)).map(|r| dot(r, ecef));
        let velocity = [-xyz[1] * ERA_RATE_RAD_S, xyz[0] * ERA_RATE_RAD_S, 0.0];
        Ok(State {
            position_km: at.map(|r| dot(r, xyz)),
            velocity_km_s: std::array::from_fn(|i| {
                let rate = std::array::from_fn(|j| (after[i][j] - before[i][j]) * (0.5 / h));
                dot(at[i], velocity) + dot(rate, xyz)
            }),
        })
    }

    /// Fast solar horizon geometry follows Taiyin's Fast2 approximation:
    /// rotate the geocentric apparent Sun, apply parallax, then project the
    /// daily-motion derivative. The full observed API uses a site offset
    /// inside the apparent-position solve instead.
    pub(crate) fn fast_solar_horizon_sample(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<(f64, f64, f64), Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        let sun =
            self.apparent_tt_in_frame(crate::apparent::SUN, tt, ApparentFrame::TrueEquatorOfDate)?;
        let topocentric =
            std::array::from_fn::<_, 3, _>(|i| sun.position_km[i] - site.position_equator_km[i]);
        let range = topocentric[0].hypot(topocentric[1]).hypot(topocentric[2]);
        let up = site.east_north_up[2];
        let altitude = (dot(up, topocentric) / range).clamp(-1., 1.).asin();
        let slope = -TAU * (up[1] * topocentric[0] - up[0] * topocentric[1])
            / (range * altitude.cos().max(1e-12));
        if !(range > 0. && altitude.is_finite() && slope.is_finite()) {
            return Err(Error::UndefinedDirection);
        }
        Ok((altitude, range, slope))
    }

    /// Topocentric apparent place with explicit UT1 (rotation) and TT
    /// (ephemeris and orientation). The two dates must describe one instant.
    /// Uses the same light-time and Sun-deflection pipeline as geocentric
    /// positions, with site parallax and diurnal aberration. No refraction.
    pub fn topocentric_at(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        self.apparent_at_offset(target, tt, frame, Some(site.icrf))
    }

    /// Same topocentric place with TT estimated by the selected ΔT preset.
    pub fn topocentric_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.topocentric_at(target, ut1, self.ut1_to_tt(ut1)?, observer, frame)
    }

    /// Topocentric altitude and azimuth, without atmospheric refraction.
    pub fn horizontal_at(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizontalPosition, Error> {
        Ok(self
            .horizon_geometry_at(target, ut1, tt, observer)?
            .position)
    }

    pub(crate) fn horizon_geometry_at(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizonGeometry, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        let place = self.apparent_cartesian_at_offset(
            target,
            tt,
            ApparentFrame::TrueEquatorOfDate,
            Some(site.icrf),
        )?;
        let position_km = place.position_km();
        let local = site.east_north_up.map(|basis| dot(basis, position_km));
        let (azimuth_rad, altitude_rad) = horizontal_angles(local);
        Ok(HorizonGeometry {
            position: HorizontalPosition {
                azimuth_rad,
                altitude_rad,
                distance_km: place.distance_km,
                light_time_seconds: place.light_time_seconds,
            },
            target_equator: position_km,
            up_equator: site.east_north_up[2],
        })
    }

    /// Same horizontal direction with TT estimated by the selected ΔT preset.
    pub fn horizontal_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizontalPosition, Error> {
        self.horizontal_at(target, ut1, self.ut1_to_tt(ut1)?, observer)
    }

    pub(crate) fn horizontal_ut1_configured(
        &mut self,
        target: i32,
        ut1: JulianDate,
        observer: GeodeticObserver,
        corrections: Option<crate::ApparentCorrections<'_>>,
    ) -> Result<HorizontalPosition, Error> {
        let Some(corrections) = corrections else {
            return self.horizontal_ut1(target, ut1, observer);
        };
        let tt = self.ut1_to_tt(ut1)?;
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        let ray = self.apparent_cartesian_for_body_configured(
            target,
            crate::body_id::EARTH,
            tt,
            ApparentFrame::TrueEquatorOfDate,
            Some(site.icrf),
            Some(corrections),
        )?;
        let position_km = ray.position_km();
        let (azimuth_rad, altitude_rad) =
            horizontal_angles(site.east_north_up.map(|basis| dot(basis, position_km)));
        Ok(HorizontalPosition {
            azimuth_rad,
            altitude_rad,
            distance_km: ray.distance_km,
            light_time_seconds: ray.light_time_seconds,
        })
    }

    /// Apparent altitude with explicitly supplied weather and model.
    /// The original horizontal methods remain unrefracted.
    pub fn horizontal_at_with_refraction(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        model: crate::Refraction,
    ) -> Result<HorizontalPosition, Error> {
        self.horizontal_at(target, ut1, tt, observer)?
            .with_refraction(model)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{NutationModel, PrecessionModel};

    #[test]
    fn horizon_has_the_north_through_east_convention_and_no_zenith_azimuth() {
        assert_eq!(horizontal_angles([0.0, 1.0, 0.0]), (Some(0.0), 0.0));
        assert_eq!(horizontal_angles([1.0, 0.0, 0.0]), (Some(FRAC_PI_2), 0.0));
        assert_eq!(horizontal_angles([0.0, 0.0, 1.0]), (None, FRAC_PI_2));
        assert_eq!(horizontal_angles([0.0, 0.0, -1.0]), (None, -FRAC_PI_2));
    }

    #[test]
    fn refraction_changes_only_altitude_and_rejects_invalid_weather() {
        let horizontal = HorizontalPosition {
            azimuth_rad: Some(2.0),
            altitude_rad: 0.0,
            distance_km: 1000.0,
            light_time_seconds: 0.5,
        };
        let refracted = horizontal
            .with_refraction(crate::Refraction::Bennett {
                pressure_hpa: 1010.0,
                temperature_c: 10.0,
            })
            .unwrap();
        assert!(refracted.altitude_rad > 0.0);
        assert_eq!(refracted.azimuth_rad, horizontal.azimuth_rad);
        assert_eq!(refracted.distance_km, horizontal.distance_km);
        assert_eq!(refracted.light_time_seconds, horizontal.light_time_seconds);
        assert_eq!(
            horizontal.with_refraction(crate::Refraction::None).unwrap(),
            horizontal
        );
        assert!(matches!(
            horizontal.with_refraction(crate::Refraction::Bennett {
                pressure_hpa: f64::NAN,
                temperature_c: 10.0,
            }),
            Err(Error::InvalidHorizonOptions)
        ));
    }

    #[test]
    fn wgs84_axis_lengths_and_observer_input_validation() {
        let tt = JulianDate::from_jd(2_451_545.0).unwrap();
        let rotations = OfDateRotations::at(tt, PrecessionModel::Iau2006, NutationModel::Iau2000A);
        for (lat, radius, speed) in [
            (0.0, WGS84_A_M / 1000.0, WGS84_A_M / 1000.0 * ERA_RATE_RAD_S),
            (FRAC_PI_2, WGS84_A_M * (1.0 - WGS84_F) / 1000.0, 0.0),
        ] {
            let p = ObserverAtEpoch::new(GeodeticObserver::wgs84(0.5, lat, 0.0), tt, &rotations)
                .unwrap()
                .icrf;
            assert!((dot(p.position_km, p.position_km).sqrt() - radius).abs() < 1e-11);
            assert!((dot(p.velocity_km_s, p.velocity_km_s).sqrt() - speed).abs() < 1e-15);
        }
        for o in [
            GeodeticObserver::wgs84(0.0, 1.6, 0.0),
            GeodeticObserver::wgs84(f64::NAN, 0.0, 0.0),
            GeodeticObserver::wgs84(0.0, 0.0, -WGS84_A_M),
        ] {
            assert!(matches!(
                ObserverAtEpoch::new(o, tt, &rotations),
                Err(Error::InvalidObserver)
            ));
        }
        for earth_rotation in [
            EarthRotationCorrections {
                xp_rad: f64::INFINITY,
                ..Default::default()
            },
            EarthRotationCorrections {
                lod_seconds: f64::NAN,
                ..Default::default()
            },
            EarthRotationCorrections {
                lod_seconds: DAY_SECONDS,
                ..Default::default()
            },
        ] {
            let mut o = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
            o.earth_rotation = earth_rotation;
            assert!(matches!(
                ObserverAtEpoch::new(o, tt, &rotations),
                Err(Error::InvalidObserver)
            ));
        }
    }
}
