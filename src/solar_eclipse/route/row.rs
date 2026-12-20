//! Taiyin's exact-time route rows and center-line-normal path width.

use super::super::local::{route_inner_contact_duration, route_sun_angles};
use super::profiled::{offset, EARTH_KM};
use super::*;

const DAY: f64 = 86_400.0;

/// Sea-level route point with the unrefracted horizontal direction of the Sun.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseRoutePoint {
    pub jd_tt: JulianDate,
    pub jd_ut1: JulianDate,
    /// WGS84 latitude in degrees, positive north.
    pub latitude_deg: f64,
    /// East-positive longitude in degrees, in `[-180, 180)`.
    pub longitude_deg: f64,
    /// Solar center altitude in degrees, positive above the horizon.
    pub sun_altitude_deg: f64,
    /// Degrees eastward from north, in `[0, 360)`.
    pub sun_azimuth_deg: f64,
}

impl SolarEclipseRoutePoint {
    fn new(p: SolarEclipsePathPoint, (sun_altitude_deg, sun_azimuth_deg): (f64, f64)) -> Self {
        Self {
            jd_tt: p.jd_tt,
            jd_ut1: p.jd_ut1,
            latitude_deg: p.latitude_deg,
            longitude_deg: p.longitude_deg,
            sun_altitude_deg,
            sun_azimuth_deg,
        }
    }
}

impl From<SolarEclipseRoutePoint> for SolarEclipsePathPoint {
    fn from(p: SolarEclipseRoutePoint) -> Self {
        Self {
            jd_tt: p.jd_tt,
            jd_ut1: p.jd_ut1,
            latitude_deg: p.latitude_deg,
            longitude_deg: p.longitude_deg,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseRouteRow {
    pub jd_tt: JulianDate,
    pub jd_ut1: JulianDate,
    pub center_line: Option<SolarEclipseRoutePoint>,
    pub penumbral_north_limit: Option<SolarEclipseRoutePoint>,
    pub penumbral_south_limit: Option<SolarEclipseRoutePoint>,
    pub north_limit: Option<SolarEclipseRoutePoint>,
    pub south_limit: Option<SolarEclipseRoutePoint>,
    pub half_magnitude_north_limit: Option<SolarEclipseRoutePoint>,
    pub half_magnitude_south_limit: Option<SolarEclipseRoutePoint>,
    /// Width perpendicular to the swept visible core track, including horizon
    /// caps. Circular limbs use the continuous Besselian envelope.
    pub path_width_km: Option<f64>,
    /// Duration of the central phase at the site; refined with TLL1 when selected.
    pub duration_seconds: Option<f64>,
    pub sun_altitude_deg: Option<f64>,
    pub sun_azimuth_deg: Option<f64>,
}

fn tangent(center: Geo, point: Geo) -> PlanePoint {
    let dl = (point.lon - center.lon + PI).rem_euclid(TAU) - PI;
    let (s0, c0) = center.lat.sin_cos();
    let (s1, c1) = point.lat.sin_cos();
    let a = ((point.lat - center.lat) * 0.5).sin().powi(2) + c0 * c1 * (dl * 0.5).sin().powi(2);
    let distance = 2.0 * EARTH_KM * a.sqrt().min(1.0).asin();
    let (s, c) = (dl.sin() * c1)
        .atan2(c0 * s1 - s0 * c1 * dl.cos())
        .sin_cos();
    [distance * s, distance * c]
}

pub(super) fn track_unit(
    center: Geo,
    before: Option<Geo>,
    after: Option<Geo>,
) -> Option<PlanePoint> {
    if before.is_none() && after.is_none() {
        return None;
    }
    let a = before.map_or([0.0; 2], |p| tangent(center, p));
    let b = after.map_or([0.0; 2], |p| tangent(center, p));
    let [e, n] = [b[0] - a[0], b[1] - a[1]];
    let d = e.hypot(n);
    (d > 1e-9).then_some([e / d, n / d])
}

fn normal_projection([e, n]: PlanePoint, [te, tn]: PlanePoint) -> f64 {
    e * -tn + n * te
}

fn cross_track(center: Geo, a: Geo, b: Geo, track: PlanePoint) -> Option<f64> {
    let [e0, n0] = tangent(center, a);
    let [e1, n1] = tangent(center, b);
    let [te, tn] = track;
    let d0 = e0 * te + n0 * tn;
    let d1 = e1 * te + n1 * tn;
    if (d1 - d0).abs() < 1e-12 || d0 * d1 > 0.0 {
        return None;
    }
    let u = -d0 / (d1 - d0);
    if !(-1e-9..=1.0 + 1e-9).contains(&u) {
        return None;
    }
    Some(normal_projection(
        [e0 + u * (e1 - e0), n0 + u * (n1 - n0)],
        track,
    ))
}

fn polygon_width(poly: &SolarEclipsePolygon, center: Geo, track: PlanePoint) -> Option<f64> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for edge in poly.vertices.windows(2) {
        if let Some(x) = cross_track(center, as_geo(edge[0].point), as_geo(edge[1].point), track) {
            lo = lo.min(x);
            hi = hi.max(x);
        }
    }
    (lo < 0.0 && hi > 0.0).then_some(hi - lo)
}

pub(super) fn as_geo(point: impl Into<SolarEclipsePathPoint>) -> Geo {
    let point = point.into();
    Geo {
        lon: point.longitude_deg.to_radians(),
        lat: point.latitude_deg.to_radians(),
    }
}

fn observer(point: Geo) -> GeodeticObserver {
    GeodeticObserver::wgs84(point.lon, point.lat, 0.0)
}

fn route_elements(e: crate::SolarBesselianElements) -> RouteElements {
    RouteElements {
        x: e.x,
        y: e.y,
        d_deg: e.d_deg,
        mu_deg: e.mu_deg,
        l1: e.l1,
        l2: e.l2,
        zeta: e.zeta,
        tan_f2: e.tan_f2,
    }
}

impl Ephemeris {
    fn refined_route_center(
        tt: JulianDate,
        ut1: JulianDate,
        guess: Geo,
        gast: f64,
        pair: [crate::frames::Vector; 2],
        moon_radius_km: f64,
    ) -> Result<(Geo, LocalSolarEclipseCircumstances), Error> {
        // The route optimizer operates on the geocentric apparent rays
        // translated by the rotating site vector. The local eclipse solve
        // instead recomputes light time and aberration at the station.
        let at = |geo| circumstances_from_pair(pair, gast, tt, ut1, observer(geo), moon_radius_km);
        let mut center = [0.0; 2];
        let mut result = at(guess)?;
        let mut step = 2.0;
        for _ in 0..32 {
            if step <= 0.002 {
                break;
            }
            let mut best = center;
            let mut candidate = result;
            for east in [-step, 0.0, step] {
                for north in [-step, 0.0, step] {
                    if east == 0.0 && north == 0.0 {
                        continue;
                    }
                    let trial = [center[0] + east, center[1] + north];
                    let test = at(offset(guess, trial[0], trial[1]))?;
                    if test.center_separation_deg < candidate.center_separation_deg {
                        best = trial;
                        candidate = test;
                    }
                }
            }
            if candidate.center_separation_deg < result.center_separation_deg {
                result = candidate;
                center = best;
            } else {
                step *= 0.5;
            }
        }
        Ok((offset(guess, center[0], center[1]), result))
    }

    fn route_center_at(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Option<Geo>, Error> {
        let ut1 = self.tt_to_ut1(tt)?;
        let e = route_elements(self.solar_besselian_elements_at_with_models(ut1, tt, models)?);
        let frame = Frame::at(&e, self.greenwich_apparent_sidereal_time(ut1, tt));
        let Some((guess, _)) = frame.shadow_axis([-e.x, e.y]) else {
            return Ok(None);
        };
        let pair = super::super::local::seed_pair(self, tt, models.corrections)?;
        let (geo, _) =
            Self::refined_route_center(tt, ut1, guess, frame.gast, pair, models.moon_radius.km())?;
        Ok(Some(geo))
    }

    fn route_core_at(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<[Option<Geo>; 2], Error> {
        let ut1 = self.tt_to_ut1(tt)?;
        let e = route_elements(self.solar_besselian_elements_at_with_models(ut1, tt, models)?);
        let before =
            self.solar_besselian_elements_tt_with_models(shift_days(tt, -0.04)?, models)?;
        let after = self.solar_besselian_elements_tt_with_models(shift_days(tt, 0.04)?, models)?;
        let frame = Frame::at(&e, self.greenwich_apparent_sidereal_time(ut1, tt));
        let axis = [-e.x, e.y];
        let sample = RouteSample {
            e,
            axis,
            frame,
            velocity: [(before.x - after.x) / 0.08, (after.y - before.y) / 0.08],
        };
        let center = frame.shadow_axis(axis);
        let away = sample.core_radius(center) < 0.0;
        let limb = ProfiledLimb::at(self, tt, &sample, models)?;
        let limit = |side| {
            sample.instantaneous_limit(
                sample.e.l2,
                side,
                Contour::Core,
                away,
                models.moon_radius.km() / EARTH_KM,
                limb.as_ref(),
            )
        };
        let mut limits = [limit(1.0)?, limit(-1.0)?];
        if center.is_some() && away {
            limits.swap(0, 1);
        }
        Ok(limits)
    }

    fn intersected_route_width(
        &mut self,
        tt: JulianDate,
        center: Geo,
        track: PlanePoint,
        models: EclipseModels<'_>,
    ) -> Result<Option<f64>, Error> {
        for step in [10.0, 30.0, 60.0, 120.0, 300.0] {
            let earlier = self.route_core_at(tt.add_seconds(-step)?, models)?;
            let later = self.route_core_at(tt.add_seconds(step)?, models)?;
            let hit = |i: usize| cross_track(center, earlier[i]?, later[i]?, track);
            if let (Some(n), Some(s)) = (hit(0), hit(1)) {
                let width = (n - s).abs();
                if width.is_finite() && width > 0.0 {
                    return Ok(Some(width));
                }
            }
        }
        Ok(None)
    }

    fn route_row(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        models: EclipseModels<'_>,
        close_width: bool,
    ) -> Result<SolarEclipseRouteRow, Error> {
        let (sample, pair) = self.instantaneous_route_sample(tt, ut1, models)?;
        let limb = ProfiledLimb::at(self, tt, &sample, models)?;
        let radius = models.moon_radius.km() / EARTH_KM;
        let center = sample.frame.shadow_axis(sample.axis);
        let core_radius = sample.core_radius(center);
        let away = core_radius < 0.0;
        let limit = |r, side, kind, away| -> Result<_, Error> {
            let Some(p) = sample.instantaneous_limit(r, side, kind, away, radius, limb.as_ref())?
            else {
                return Ok(None);
            };
            let angles = route_sun_angles(pair[1], sample.frame.gast, observer(p))?;
            Ok(Some(SolarEclipseRoutePoint::new(
                path_point_at(tt, ut1, p),
                angles,
            )))
        };
        let nside = if away { -1.0 } else { 1.0 };
        let half = 0.5 * (sample.e.l1 + sample.e.l2);
        let mut row = SolarEclipseRouteRow {
            jd_tt: tt,
            jd_ut1: ut1,
            center_line: None,
            penumbral_north_limit: limit(sample.e.l1, 1.0, Contour::Outer, false)?,
            penumbral_south_limit: limit(sample.e.l1, -1.0, Contour::Outer, false)?,
            north_limit: limit(sample.e.l2, nside, Contour::Core, away)?,
            south_limit: limit(sample.e.l2, -nside, Contour::Core, away)?,
            half_magnitude_north_limit: limit(half, 1.0, Contour::HalfMagnitude, false)?,
            half_magnitude_south_limit: limit(half, -1.0, Contour::HalfMagnitude, false)?,
            path_width_km: None,
            duration_seconds: None,
            sun_altitude_deg: None,
            sun_azimuth_deg: None,
        };
        let Some((geometric, _)) = center else {
            return Ok(row);
        };
        let (center, circumstances) = Self::refined_route_center(
            tt,
            ut1,
            geometric,
            sample.frame.gast,
            pair,
            models.moon_radius.km(),
        )?;
        row.sun_altitude_deg = Some(circumstances.sun_altitude_deg);
        row.sun_azimuth_deg = Some(circumstances.sun_azimuth_deg);
        if circumstances.sun_altitude_deg < 0.0 {
            return Ok(row);
        }
        row.center_line = Some(SolarEclipseRoutePoint::new(
            path_point_at(tt, ut1, center),
            (
                circumstances.sun_altitude_deg,
                circumstances.sun_azimuth_deg,
            ),
        ));
        if models.limb.is_none() {
            if close_width {
                row.path_width_km =
                    super::width::CircularCorePath::new(self, tt, models)?.width(&row)?;
            }
        } else {
            let a = self.route_center_at(tt.add_seconds(-10.0)?, models)?;
            let b = self.route_center_at(tt.add_seconds(10.0)?, models)?;
            if let Some(track) = a
                .zip(b)
                .and_then(|(a, b)| track_unit(center, Some(a), Some(b)))
            {
                if let Some((north, south)) = row.north_limit.zip(row.south_limit) {
                    row.path_width_km = self
                        .intersected_route_width(tt, center, track, models)?
                        .or_else(|| {
                            let width = (normal_projection(tangent(center, as_geo(north)), track)
                                - normal_projection(tangent(center, as_geo(south)), track))
                            .abs();
                            (width > 0.0).then_some(width)
                        });
                }
                if close_width
                    && (circumstances.sun_altitude_deg < 12.0 || row.path_width_km.is_none())
                {
                    if let Some(poly) = self
                        .solar_eclipse_map_tt_with_models(tt, 256, models)?
                        .and_then(|m| m.core)
                    {
                        row.path_width_km =
                            polygon_width(&poly, center, track).or(row.path_width_km);
                    }
                }
            }
        }
        let [vx, vy] = sample.frame.relative_velocity(sample.axis, sample.velocity);
        let speed = vx.hypot(vy);
        if speed > 1e-14 && (row.north_limit.is_some() || row.south_limit.is_some()) {
            let duration = 2.0 * core_radius.abs() / speed * DAY;
            row.duration_seconds = Some(if models.limb.is_some() {
                route_inner_contact_duration(self, tt, observer(geometric), duration, models)?
            } else {
                duration
            });
        }
        Ok(row)
    }

    /// Geometric route table row at TT, with transverse width and central duration.
    pub fn solar_eclipse_route_row_tt(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipseRouteRow, Error> {
        self.route_row(tt, self.tt_to_ut1(tt)?, models, true)
    }

    /// Geometric route table row at UT1.
    pub fn solar_eclipse_route_row_ut1(
        &mut self,
        ut1: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipseRouteRow, Error> {
        self.route_row(self.ut1_to_tt(ut1)?, ut1, models, true)
    }

    fn route_rows(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        minutes: f64,
        ut1: bool,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipseRouteRow>, Error> {
        if end < start {
            return Err(Error::InvalidSearchInterval);
        }
        let step = minutes / 1440.0;
        if !step.is_finite() || step <= 0.0 {
            return Err(Error::InvalidEventSearchStep);
        }
        let count = (days_from(end, start) / step).ceil();
        if count > 100_000.0 {
            return Err(Error::InvalidSolarRouteSampleCount);
        }
        let mut rows = Vec::new();
        let mut epoch = start;
        loop {
            let (tt, ut) = if ut1 {
                (self.ut1_to_tt(epoch)?, epoch)
            } else {
                (epoch, self.tt_to_ut1(epoch)?)
            };
            let row = self.route_row(tt, ut, models, false)?;
            if [
                row.center_line,
                row.north_limit,
                row.south_limit,
                row.penumbral_north_limit,
                row.penumbral_south_limit,
            ]
            .iter()
            .any(Option::is_some)
            {
                rows.push(row);
            }
            if epoch == end {
                break;
            }
            let next = shift_days(epoch, step)?;
            let snap = (step * 1e-5).min(0.001 / DAY);
            epoch = if next <= epoch || next >= end || (ut1 && days_from(end, epoch) <= step + snap)
            {
                end
            } else {
                next
            };
        }
        let mut first = 0;
        while first < rows.len() {
            let mut last = first + 1;
            while last < rows.len() && days_from(rows[last].jd_tt, rows[last - 1].jd_tt) <= 2.0 {
                last += 1;
            }
            let group = &mut rows[first..last];
            if group.len() == 1 {
                group[0] = self.route_row(group[0].jd_tt, group[0].jd_ut1, models, true)?;
            } else if models.limb.is_none() {
                if let Some(center_row) = group.iter().find(|r| r.center_line.is_some()) {
                    let path = super::width::CircularCorePath::new(self, center_row.jd_tt, models)?;
                    for row in group.iter_mut() {
                        row.path_width_km = path.width(row)?;
                    }
                }
            } else if group.iter().any(|r| r.center_line.is_some()) {
                let near = group[group.len() / 2].jd_tt;
                if let Some(poly) = self
                    .solar_eclipse_map_tt_with_models(near, 256, models)?
                    .and_then(|m| m.core)
                {
                    let mut preceding = None;
                    let mut following = group
                        .iter()
                        .filter_map(|r| r.center_line.map(as_geo))
                        .peekable();
                    let mut tracks = Vec::with_capacity(group.len());
                    for row in group.iter() {
                        tracks.push(row.center_line.map(|p| {
                            let center = as_geo(p);
                            following.next();
                            let track = track_unit(center, preceding, following.peek().copied());
                            preceding = Some(center);
                            (center, track)
                        }));
                    }
                    for (row, track) in group.iter_mut().zip(tracks) {
                        if let Some((center, Some(track))) = track {
                            row.path_width_km =
                                polygon_width(&poly, center, track).or(row.path_width_km);
                        }
                    }
                }
            }
            first = last;
        }
        Ok(rows)
    }

    /// Route rows on a TT grid. Both bounds are sampled; empty rows are omitted.
    pub fn solar_eclipse_route_rows_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        step_minutes: f64,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipseRouteRow>, Error> {
        self.route_rows(start, end, step_minutes, false, models)
    }

    /// As [`Self::solar_eclipse_route_rows_tt`], with a UT1 grid.
    pub fn solar_eclipse_route_rows_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        step_minutes: f64,
        models: EclipseModels<'_>,
    ) -> Result<Vec<SolarEclipseRouteRow>, Error> {
        self.route_rows(start, end, step_minutes, true, models)
    }
}
