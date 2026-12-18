//! Apparent places for an explicitly selected, non-dispatched TKC1 object.

use crate::body_id::{EARTH, SSB};
use crate::frames::dot;
use crate::observer::{horizontal_angles, ObserverAtEpoch};
use crate::{
    ApparentFrame, CatalogSmallBody, Ephemeris, Error, FramedApparentPosition, GeodeticObserver,
    HorizontalPosition, JulianDate, State,
};

use super::{add, ApparentCartesian, PositionMode};

impl Ephemeris {
    /// Geocentric apparent place of an explicitly selected TKC1 object.
    /// Uses the catalog's two-body orbit, iterative light time, solar
    /// deflection and annual aberration. Evaluates the object and its center
    /// at each emission epoch. The active ephemeris supplies only the
    /// center, Earth and Sun, not a replacement orbit for the object.
    pub fn small_body_apparent_tt(
        &mut self,
        body: CatalogSmallBody<'_>,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .small_body_cartesian(body, tt, frame, None)?
            .framed(frame))
    }

    /// Same geocentric apparent place, with TT derived from the supplied UT1.
    pub fn small_body_apparent_ut1(
        &mut self,
        body: CatalogSmallBody<'_>,
        ut1: JulianDate,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        self.small_body_apparent_tt(body, self.ut1_to_tt(ut1)?, frame)
    }

    /// Topocentric apparent place, with parallax and diurnal aberration.
    /// UT1 and TT must describe the same reception instant. No refraction.
    pub fn small_body_topocentric_at(
        &mut self,
        body: CatalogSmallBody<'_>,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
    ) -> Result<FramedApparentPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        Ok(self
            .small_body_cartesian(body, tt, frame, Some(site.icrf))?
            .framed(frame))
    }

    /// Unrefracted horizontal altitude and azimuth of a TKC1 object.
    pub fn small_body_horizontal_at(
        &mut self,
        body: CatalogSmallBody<'_>,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<HorizontalPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        let place =
            self.small_body_cartesian(body, tt, ApparentFrame::TrueEquatorOfDate, Some(site.icrf))?;
        let position = place.position_km();
        let local = site.east_north_up.map(|basis| dot(basis, position));
        let (azimuth_rad, altitude_rad) = horizontal_angles(local);
        Ok(HorizontalPosition {
            azimuth_rad,
            altitude_rad,
            distance_km: place.distance_km,
            light_time_seconds: place.light_time_seconds,
        })
    }

    fn small_body_cartesian(
        &mut self,
        body: CatalogSmallBody<'_>,
        tt: JulianDate,
        frame: ApparentFrame,
        offset: Option<State>,
    ) -> Result<ApparentCartesian, Error> {
        self.apparent_cartesian_from(
            EARTH,
            (tt, crate::time::tdb_from_tt(tt, self.tdb_model)),
            frame,
            offset,
            false,
            PositionMode::default(),
            None,
            None,
            |eph, et| {
                let relative = body
                    .evaluate_components::<false, false>(et.split_jd()?)?
                    .0
                    .position_km;
                let center = body.center_id();
                if center == SSB {
                    return Ok(relative);
                }
                // The center follows the body to the retarded epoch. Adding a
                // reception-time Sun before iterating would change the solution.
                Ok(add(relative, eph.position_at_epoch(center, SSB, et)?))
            },
        )
    }
}
