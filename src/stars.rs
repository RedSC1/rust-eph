//! Fixed stars: Taiyin's linear barycentric space motion and apparent place.

mod batch;
mod catalog;
mod visibility;
pub use batch::StarTarget;
#[cfg(test)]
pub(crate) use catalog::tests::sample as sample_catalog;
pub use catalog::{CatalogStar, StarCatalog};

use std::f64::consts::TAU;

use crate::apparent::{correct_apparent_direction, direction, rotate_state, AU_KM, SUN};
use crate::frames::{dot, Vector, ARCSEC};
use crate::observer::{horizontal_angles, ObserverAtEpoch};
use crate::time::{tdb_from_tt, Epoch};
use crate::{
    ApparentFrame, DeflectionModel, Ephemeris, Error, FramedApparentPosition, GeodeticObserver,
    HorizontalPosition, JulianDate, PositionMode, State,
};

const DAY_SECONDS: f64 = 86_400.0;
const JULIAN_YEAR_DAYS: f64 = 365.25;
const DIRECTION_DISTANCE_AU: f64 = 1e9;
const SSB: i32 = 0;
const EARTH: i32 = 399;

/// Fixed-star optics in the Taiyin convention. The catalogue place is
/// propagated to reception, so no mode applies a second stellar light time.
/// Only solar deflection is available in the original stellar pipeline.
#[derive(Clone, Copy, Debug, Default)]
pub struct StarMotionOptions {
    pub mode: PositionMode,
    pub deflection_model: DeflectionModel,
}

/// Catalog astrometry in ICRF axes at an explicitly supplied TDB epoch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StarAstrometry {
    pub right_ascension_rad: f64,
    pub declination_rad: f64,
    /// Catalog μα* = (dα/dt) cos δ, in milliarcseconds per Julian year.
    pub pm_ra_cos_dec_mas_per_year: f64,
    pub pm_dec_mas_per_year: f64,
    /// Zero means unknown; the direction uses Taiyin's nominal 10⁹ AU distance.
    pub parallax_mas: f64,
    /// Positive for recession. Supply zero if unknown.
    pub radial_velocity_km_s: f64,
    pub reference_tdb: JulianDate,
}

impl StarAstrometry {
    /// Barycentric inertial position and velocity at the given TDB epoch.
    /// This is uniform 3-D space motion, not linear extrapolation of RA/Dec.
    /// At zero parallax the returned distance is conventional, not measured.
    pub fn barycentric_state_tdb(self, tdb: JulianDate) -> Result<State, Error> {
        self.state_at_epoch(Epoch::from_split_jd(tdb))
    }

    pub(crate) fn state_at_epoch(self, tdb: Epoch) -> Result<State, Error> {
        let Self {
            right_ascension_rad: ra,
            declination_rad: dec,
            pm_ra_cos_dec_mas_per_year: pm_ra,
            pm_dec_mas_per_year: pm_dec,
            parallax_mas: parallax,
            radial_velocity_km_s: radial_velocity,
            reference_tdb,
        } = self;
        if ![ra, dec, pm_ra, pm_dec, parallax, radial_velocity]
            .into_iter()
            .all(f64::is_finite)
            || parallax < 0.0
        {
            return Err(Error::InvalidStarAstrometry);
        }

        // Same ICRF basis and AU/day arithmetic as the C++ TSC1 and
        // caller-supplied astrometry evaluators.
        let (sa, ca) = ra.sin_cos();
        let (sd, cd) = dec.sin_cos();
        let radial = [cd * ca, cd * sa, sd];
        let alpha = [-sa, ca, 0.0];
        let delta = [-sd * ca, -sd * sa, cd];
        let distance = if parallax > 0.0 {
            (1_000.0 / ARCSEC) / parallax
        } else {
            DIRECTION_DISTANCE_AU
        };
        let proper_motion = |pm: f64| {
            if parallax > 0.0 {
                pm / (parallax * JULIAN_YEAR_DAYS)
            } else {
                pm * ((ARCSEC / 1_000.0) / JULIAN_YEAR_DAYS) * distance
            }
        };
        let ra_speed = proper_motion(pm_ra);
        let dec_speed = proper_motion(pm_dec);
        let radial_speed = radial_velocity * (DAY_SECONDS / AU_KM);
        let velocity: Vector = std::array::from_fn(|i| {
            radial[i] * radial_speed + (alpha[i] * ra_speed + delta[i] * dec_speed)
        });
        let (day, fraction) = tdb.split_jd()?.parts();
        let (ref_day, ref_fraction) = reference_tdb.parts();
        let dt = (day - ref_day) as f64 + (fraction - ref_fraction);
        let position_km =
            std::array::from_fn(|i| (radial[i] * distance + velocity[i] * dt) * AU_KM);
        let velocity_km_s = velocity.map(|v| v * (AU_KM / DAY_SECONDS));
        if !position_km
            .into_iter()
            .chain(velocity_km_s)
            .all(f64::is_finite)
        {
            return Err(Error::InvalidStarAstrometry);
        }
        Ok(State {
            position_km,
            velocity_km_s,
        })
    }
}

impl Ephemeris {
    /// Geocentric stellar position and analytic velocity, in km and km/s.
    /// Includes motion of the requested axes, but no stellar retardation.
    pub fn star_apparent_state_tt(
        &mut self,
        star: StarAstrometry,
        tt: JulianDate,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<State, Error> {
        let state = self.star_icrf_motion(star, tt, None, options)?;
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(rotate_state(state, matrix, rate))
    }

    pub fn star_apparent_state_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<State, Error> {
        self.star_apparent_state_tt(star, self.ut1_to_tt(ut1)?, frame, options)
    }

    /// Same stellar motion relative to Taiyin's simple WGS84 station at UT1/TT.
    pub fn star_topocentric_state_at(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        tt: JulianDate,
        site: GeodeticObserver,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<State, Error> {
        let offset = self.simple_observer_station(ut1, tt, site)?;
        let state = self.star_icrf_motion(star, tt, Some(offset), options)?;
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(rotate_state(state, matrix, rate))
    }

    /// Geocentric fixed-star apparent place: parallax, solar deflection and
    /// annual aberration, with no additional stellar light-time iteration.
    /// The light-time field is zero because the catalog place is propagated
    /// to reception. Supply either explicit astrometry or a TSC1 record's
    /// astrometry. Missing ephemeris coverage is an error.
    pub fn star_apparent_tt(
        &mut self,
        star: StarAstrometry,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.star_apparent_at_offset(star, tt, frame, None)
    }

    /// Same place with TT estimated using the selected ephemeris's ΔT preset.
    pub fn star_apparent_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.star_apparent_tt(star, self.ut1_to_tt(ut1)?, frame)
    }

    /// Topocentric place at an explicitly supplied UT1/TT pair. Includes site
    /// parallax and the site's velocity in the same aberration calculation.
    pub fn star_topocentric_at(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        self.star_apparent_at_offset(star, tt, frame, Some(site.icrf))
    }

    pub fn star_topocentric_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.star_topocentric_at(star, ut1, self.ut1_to_tt(ut1)?, observer, frame)
    }

    /// Topocentric altitude and azimuth, without atmospheric refraction.
    pub fn star_horizontal_at(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizontalPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        let place = self.star_apparent_at_offset(
            star,
            tt,
            ApparentFrame::TrueEquatorOfDate,
            Some(site.icrf),
        )?;
        let local = site.east_north_up.map(|axis| dot(axis, place.position_km));
        let (azimuth_rad, altitude_rad) = horizontal_angles(local);
        Ok(HorizontalPosition {
            azimuth_rad,
            altitude_rad,
            distance_km: place.distance_km,
            light_time_seconds: 0.0,
        })
    }

    pub fn star_horizontal_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizontalPosition, Error> {
        self.star_horizontal_at(star, ut1, self.ut1_to_tt(ut1)?, observer)
    }

    pub(crate) fn star_apparent_at_offset(
        &mut self,
        star: StarAstrometry,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<FramedApparentPosition, Error> {
        self.star_apparent_at_reception(star, (tt, tdb_from_tt(tt, self.tdb_model)), frame, offset)
    }

    fn star_apparent_at_reception(
        &mut self,
        star: StarAstrometry,
        (tt, tdb): (JulianDate, Epoch),
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<FramedApparentPosition, Error> {
        let barycentric = star.state_at_epoch(tdb)?;
        let mut observer = self.state_at_epoch(EARTH, SSB, tdb)?;
        if let Some(offset) = offset {
            observer.accumulate(offset, 1.0);
        }
        let sun = self.state_at_epoch(SUN, SSB, tdb)?;
        let source = std::array::from_fn(|i| barycentric.position_km[i] - observer.position_km[i]);
        let observer_from_sun =
            std::array::from_fn(|i| observer.position_km[i] - sun.position_km[i]);
        let (p, distance_km) = direction(source)?;
        let p =
            correct_apparent_direction(p, source, observer_from_sun, observer.velocity_km_s, true)?;
        let [x, y, z] = self.rotate_apparent_direction(tt, frame, p);
        let lon = y.atan2(x).rem_euclid(TAU);
        Ok(FramedApparentPosition {
            frame,
            position_km: [x * distance_km, y * distance_km, z * distance_km],
            distance_km,
            longitude_rad: if lon == TAU { 0.0 } else { lon },
            latitude_rad: z.atan2(x.hypot(y)),
            light_time_seconds: 0.0,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_cartesian_motion_uses_cos_dec_and_signed_radial_velocity() {
        let epoch = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut star = StarAstrometry {
            right_ascension_rad: 0.0,
            declination_rad: 60_f64.to_radians(),
            pm_ra_cos_dec_mas_per_year: 50.0,
            pm_dec_mas_per_year: 0.0,
            parallax_mas: 100.0,
            radial_velocity_km_s: -100.0,
            reference_tdb: epoch,
        };
        let at = star.barycentric_state_tdb(epoch).unwrap();
        let days = 100.0 * JULIAN_YEAR_DAYS;
        let later = star
            .barycentric_state_tdb(epoch.add_seconds(days * DAY_SECONDS).unwrap())
            .unwrap();
        assert!(
            (at.velocity_km_s[1] - 0.5 * AU_KM / (JULIAN_YEAR_DAYS * DAY_SECONDS)).abs() < 1e-13
        );
        assert!((at.velocity_km_s[0] + 50.0).abs() < 1e-13);
        assert!((later.position_km[1] / AU_KM - 50.0).abs() < 1e-13);
        assert!(later.position_km[0] < at.position_km[0]);
        assert_eq!(later.velocity_km_s, at.velocity_km_s);

        star.parallax_mas = 0.0;
        let unknown = star.barycentric_state_tdb(epoch).unwrap();
        let (_, distance) = direction(unknown.position_km).unwrap();
        assert!((distance / AU_KM / DIRECTION_DISTANCE_AU - 1.0).abs() < 1e-15);
        star.parallax_mas = -1.0;
        assert!(matches!(
            star.barycentric_state_tdb(epoch),
            Err(Error::InvalidStarAstrometry)
        ));
    }
}
