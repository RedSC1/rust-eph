//! Taiyin's standalone circular-cone boundary, distinct from the route snapshot.

use std::f64::consts::PI;

use super::{path_point_at, rotate_x, shift_days, Frame, SolarEclipsePathPoint};
use crate::apparent::ECLIPSE_TARGETS;
use crate::frames::Vector;
use crate::observer::WGS84_A_M;
use crate::{
    ApparentCorrections, ApparentFrame, Ephemeris, Error, GeodeticObserver, JulianDate,
    SolarEclipseKind,
};

const EARTH_KM: f64 = WGS84_A_M / 1000.0;
const PENUMBRAL_MOON_RATIO: f64 = 0.2725076;
const UMBRAL_MOON_RATIO: f64 = 0.2722810;
const SUN_RATIO: f64 = 109.1222;
const AXIS_STEP_DAYS: f64 = 0.04;

/// Taiyin-compatible instantaneous shadow boundaries. Missing intersections
/// are `None`. The core fields include the antumbra for an annular eclipse.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarEclipseBoundary {
    pub center_line: Option<SolarEclipsePathPoint>,
    /// If the axis intersects Earth, whether the Moon appears at least as
    /// large as the Sun (`Total`) or smaller (`Annular`) at the supplied site.
    /// This does not classify the global event or whether it is visible there.
    pub center_kind: Option<SolarEclipseKind>,
    pub umbral_north_limit: Option<SolarEclipsePathPoint>,
    pub umbral_south_limit: Option<SolarEclipsePathPoint>,
    pub penumbral_north_limit: Option<SolarEclipsePathPoint>,
    pub penumbral_south_limit: Option<SolarEclipsePathPoint>,
    /// Approximate distance between the two core limits, using the short
    /// longitude difference across the antimeridian. Requires both limits.
    pub umbral_width_km: Option<f64>,
}

fn to_spherical([x, y, z]: Vector) -> Vector {
    [
        y.atan2(x),
        z.atan2(x.hypot(y)),
        (x * x + y * y + z * z).sqrt(),
    ]
}

fn to_cartesian([lon, lat, radius]: Vector) -> Vector {
    [
        radius * lat.cos() * lon.cos(),
        radius * lat.cos() * lon.sin(),
        radius * lat.sin(),
    ]
}

struct ShadowAxis {
    ra_offset: f64,
    pole: f64,
    moon: Vector,
    sun_distance_minus_moon: f64,
}

fn shadow_axis(
    eph: &mut Ephemeris,
    tt: JulianDate,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<ShadowAxis, Error> {
    let [moon_id, sun_id] = ECLIPSE_TARGETS;
    let frame = ApparentFrame::TrueEquatorOfDate;
    let [m, s] = if let Some(corrections) = corrections {
        eph.eclipse_corrected(tt, frame, ECLIPSE_TARGETS, None, corrections)?
    } else {
        let sun = eph.apparent_tt_in_frame(sun_id, tt, frame)?.position_km;
        let moon = eph.apparent_tt_in_frame(moon_id, tt, frame)?.position_km;
        [moon, sun]
    };
    let (sun, moon) = (to_spherical(s), to_spherical(m));
    let s = to_cartesian(sun);
    let m = to_cartesian(moon);
    let axis = to_spherical([s[0] - m[0], s[1] - m[1], s[2] - m[2]]);
    let ra_offset = PI / 2.0 + axis[0];
    let pole = PI / 2.0 - axis[1];
    let r = to_cartesian([moon[0] - ra_offset, moon[1], moon[2]]);
    let r = rotate_x(r, (-pole).cos(), (-pole).sin());
    Ok(ShadowAxis {
        ra_offset,
        pole,
        moon: to_cartesian(to_spherical(r)).map(|r| r / EARTH_KM),
        sun_distance_minus_moon: (sun[2] - moon[2]) / EARTH_KM,
    })
}

fn core_width(north: SolarEclipsePathPoint, south: SolarEclipsePathPoint) -> f64 {
    let lon = north.longitude_deg - south.longitude_deg;
    let dlon = ((lon + 180.0).rem_euclid(360.0) - 180.0) * PI / 180.0;
    let dlat = (north.latitude_deg - south.latitude_deg) * PI / 180.0;
    let cos_lat = ((north.latitude_deg + south.latitude_deg) / 2.0 * PI / 180.0).cos();
    EARTH_KM * (dlon * dlon * cos_lat * cos_lat + dlat * dlat).sqrt()
}

impl Ephemeris {
    /// Compute the Taiyin-style local solar eclipse boundary at an exact TT
    /// instant. The sea-level site (east-positive longitude and north-positive
    /// latitude, in degrees) affects `center_kind` only.
    /// For the instantaneous route snapshot, use [`Self::solar_eclipse_where_tt`].
    pub fn local_solar_eclipse_boundary_tt(
        &mut self,
        tt: JulianDate,
        longitude_deg: f64,
        latitude_deg: f64,
    ) -> Result<LocalSolarEclipseBoundary, Error> {
        self.local_solar_eclipse_boundary(
            tt,
            self.tt_to_ut1(tt)?,
            longitude_deg,
            latitude_deg,
            None,
        )
    }

    /// As [`Self::local_solar_eclipse_boundary_tt`], with the instant supplied in UT1.
    pub fn local_solar_eclipse_boundary_ut1(
        &mut self,
        ut1: JulianDate,
        longitude_deg: f64,
        latitude_deg: f64,
    ) -> Result<LocalSolarEclipseBoundary, Error> {
        self.local_solar_eclipse_boundary(
            self.ut1_to_tt(ut1)?,
            ut1,
            longitude_deg,
            latitude_deg,
            None,
        )
    }

    /// Compute the standalone TT boundary with specified apparent optics.
    pub fn local_solar_eclipse_boundary_tt_with_corrections(
        &mut self,
        tt: JulianDate,
        longitude_deg: f64,
        latitude_deg: f64,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LocalSolarEclipseBoundary, Error> {
        corrections.validate()?;
        self.local_solar_eclipse_boundary(
            tt,
            self.tt_to_ut1(tt)?,
            longitude_deg,
            latitude_deg,
            Some(corrections),
        )
    }

    /// As the TT boundary query, with the instant supplied in UT1.
    pub fn local_solar_eclipse_boundary_ut1_with_corrections(
        &mut self,
        ut1: JulianDate,
        longitude_deg: f64,
        latitude_deg: f64,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LocalSolarEclipseBoundary, Error> {
        corrections.validate()?;
        self.local_solar_eclipse_boundary(
            self.ut1_to_tt(ut1)?,
            ut1,
            longitude_deg,
            latitude_deg,
            Some(corrections),
        )
    }

    fn local_solar_eclipse_boundary(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        longitude_deg: f64,
        latitude_deg: f64,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LocalSolarEclipseBoundary, Error> {
        let site =
            GeodeticObserver::wgs84(longitude_deg * PI / 180.0, latitude_deg * PI / 180.0, 0.0);
        site.validate()?;
        let ShadowAxis {
            ra_offset,
            pole,
            moon: [x, y, zeta],
            sun_distance_minus_moon: distance,
        } = shadow_axis(self, tt, corrections)?;
        let frame = Frame {
            ra_offset,
            pole,
            gast: self.greenwich_apparent_sidereal_time(ut1, tt),
        };
        let axis = [x, y];
        let center_line = frame
            .shadow_axis(axis)
            .map(|(geo, _)| path_point_at(tt, ut1, geo));
        let center_kind = if center_line.is_some() {
            let circumstances =
                self.local_solar_eclipse_circumstances_configured(tt, ut1, site, corrections)?;
            Some(
                if circumstances.moon_angular_radius_deg >= circumstances.sun_angular_radius_deg {
                    SolarEclipseKind::Total
                } else {
                    SolarEclipseKind::Annular
                },
            )
        } else {
            None
        };

        let before = shadow_axis(self, shift_days(tt, -AXIS_STEP_DAYS)?, corrections)?.moon;
        let after = shadow_axis(self, shift_days(tt, AXIS_STEP_DAYS)?, corrections)?.moon;
        let velocity = std::array::from_fn(|i| (after[i] - before[i]) / (2.0 * AXIS_STEP_DAYS));
        let penumbra = PENUMBRAL_MOON_RATIO + (SUN_RATIO + PENUMBRAL_MOON_RATIO) / distance * zeta;
        let core = UMBRAL_MOON_RATIO - (SUN_RATIO - UMBRAL_MOON_RATIO) / distance * zeta;
        let limit = |radius, side| {
            frame
                .shadow_limit_with_moon_radius(
                    axis,
                    velocity,
                    zeta,
                    radius,
                    side,
                    PENUMBRAL_MOON_RATIO,
                )
                .1
                .map(|geo| path_point_at(tt, ut1, geo))
        };
        let umbral_north_limit = limit(core, 1.0);
        let umbral_south_limit = limit(core, -1.0);
        Ok(LocalSolarEclipseBoundary {
            center_line,
            center_kind,
            umbral_north_limit,
            umbral_south_limit,
            penumbral_north_limit: limit(penumbra, 1.0),
            penumbral_south_limit: limit(penumbra, -1.0),
            umbral_width_km: umbral_north_limit
                .zip(umbral_south_limit)
                .map(|(n, s)| core_width(n, s)),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn width_uses_the_short_arc_at_the_date_line() {
        let epoch = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let point = |longitude_deg| SolarEclipsePathPoint {
            jd_tt: epoch,
            jd_ut1: epoch,
            latitude_deg: 0.0,
            longitude_deg,
        };
        let expected = EARTH_KM * (2.0 * PI / 180.0);
        assert!((core_width(point(179.0), point(-179.0)) - expected).abs() < 1e-9);
        assert!((core_width(point(-179.0), point(179.0)) - expected).abs() < 1e-9);
    }
}
