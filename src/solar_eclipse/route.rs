//! Geographic curves of Taiyin's solar eclipse routes.

mod boundary;
mod contacts;
mod core_horizon;
mod horizon;
mod map;
mod profiled;
mod row;
mod width;

pub use boundary::LocalSolarEclipseBoundary;
pub use contacts::SolarEclipsePartialContactCurves;
pub use horizon::SolarEclipseHorizonCurves;
use horizon::{HorizonProjections, HorizonSweep};
use map::MapLayers;
pub use map::{
    SolarEclipseMagnitudeCurves, SolarEclipseMap, SolarEclipseMapBounds, SolarEclipseMapEdge,
    SolarEclipseMapProduct, SolarEclipseMapVertex, SolarEclipsePolygon,
};
pub use row::{SolarEclipseRoutePoint, SolarEclipseRouteRow};

use std::f64::consts::{PI, TAU};

use super::geometry::{rotate_x, Intersection, EARTH_RATIO};
use super::local::besselian::{instantaneous_route, Polynomial, RouteElements};
#[cfg(test)]
use super::local::exact_pair;
use super::local::{
    circumstances_from_pair, days_from, seed_pair, shift_days, LocalSolarEclipseCircumstances,
};
use super::{degrees_normalized, SolarEclipse, SolarEclipseKind};
#[cfg(test)]
use super::{meeus_filter, meeus_index, meeus_solar_seed};
use crate::frames::{dot, Vector};
use crate::{
    ApparentCorrections, ApparentFrame, EclipseModels, Ephemeris, Error, GeodeticObserver,
    JulianDate, State,
};
use profiled::{Contour, ProfiledLimb};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipsePathPoint {
    pub jd_tt: JulianDate,
    pub jd_ut1: JulianDate,
    /// WGS84 geodetic latitude in degrees, positive north.
    pub latitude_deg: f64,
    /// East-positive longitude in degrees, in `[-180, 180)`.
    pub longitude_deg: f64,
}

/// Intersection of the eclipse shadow with Earth at an exact time.
/// A point is absent if its corresponding shadow axis or generator misses Earth.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseWhere {
    pub jd_tt: JulianDate,
    pub jd_ut1: JulianDate,
    pub center_line: Option<SolarEclipsePathPoint>,
    pub penumbral_north_limit: Option<SolarEclipsePathPoint>,
    pub penumbral_south_limit: Option<SolarEclipsePathPoint>,
    pub north_limit: Option<SolarEclipsePathPoint>,
    pub south_limit: Option<SolarEclipsePathPoint>,
    /// Sea-level circumstances at the axis intersection, when it exists.
    pub center_circumstances: Option<LocalSolarEclipseCircumstances>,
}

/// Open shadow tracks, not filled map polygons. Central curves are ordered
/// by time. Penumbral curves keep Taiyin's scan order, inserting a projected
/// horizon endpoint before the sample at a validity transition.
#[derive(Clone, Debug, PartialEq)]
pub struct SolarEclipsePath {
    pub kind: SolarEclipseKind,
    /// Empty if the shadow axis does not cross Earth.
    pub center_line: Vec<SolarEclipsePathPoint>,
    /// Northern umbral or antumbral limit; empty for a partial eclipse.
    pub north_limit: Vec<SolarEclipsePathPoint>,
    /// Southern umbral or antumbral limit; empty for a partial eclipse.
    pub south_limit: Vec<SolarEclipsePathPoint>,
    /// Northern limit of partial visibility, when it intersects Earth.
    pub penumbral_north_limit: Vec<SolarEclipsePathPoint>,
    /// Southern limit of partial visibility, when it intersects Earth.
    pub penumbral_south_limit: Vec<SolarEclipsePathPoint>,
    /// Penumbral greatest-eclipse curves at the geographic sunrise/sunset edge.
    pub penumbral_horizon: SolarEclipseHorizonCurves,
}

type PlanePoint = [f64; 2];

#[derive(Clone, Copy)]
enum EllipseRoot {
    Plus,
    Minus,
}

fn projected_ellipse_line(
    [x, y]: PlanePoint,
    [vx, vy]: PlanePoint,
    ratio: f64,
    root: EllipseRoot,
) -> Option<(PlanePoint, f64)> {
    let inv_b2 = 1.0 / (ratio * ratio);
    let a = vx * vx + vy * vy * inv_b2;
    let b = 2.0 * (x * vx + y * vy * inv_b2);
    let c = x * x + y * y * inv_b2 - 1.0;
    let discriminant = b * b - 4.0 * a * c;
    if !(a > 0.0 && a.is_finite() && discriminant >= 0.0 && discriminant.is_finite()) {
        return None;
    }
    let d = discriminant.sqrt();
    let t = match root {
        EllipseRoot::Plus => (-b + d) / (2.0 * a),
        EllipseRoot::Minus => (-b - d) / (2.0 * a),
    };
    Some(([x + vx * t, y + vy * t], vx.hypot(vy) * t.abs()))
}

#[derive(Clone, Copy)]
struct Frame {
    ra_offset: f64,
    pole: f64,
    gast: f64,
}

#[derive(Clone, Copy)]
struct Geo {
    lon: f64,
    lat: f64,
}

impl Frame {
    fn at(e: &RouteElements, gast: f64) -> Self {
        let ra = gast - e.mu_deg * PI / 180.0;
        Self {
            ra_offset: ra - PI / 2.0,
            pole: PI / 2.0 + e.d_deg * PI / 180.0,
            gast,
        }
    }

    fn geodetic(self, [x, y, z]: Vector, require_horizontal: bool) -> Option<Geo> {
        let horizontal = x.hypot(y);
        if !horizontal.is_finite() || !z.is_finite() || (require_horizontal && horizontal <= 0.0) {
            return None;
        }
        let angle = if require_horizontal {
            y.atan2(x) + self.ra_offset - self.gast
        } else {
            y.atan2(x) + (self.ra_offset - self.gast)
        };
        let wrapped = (angle + PI) % TAU;
        let lon = (if wrapped < 0.0 {
            wrapped + TAU
        } else {
            wrapped
        }) - PI;
        Some(Geo {
            lon,
            lat: (z / (EARTH_RATIO * EARTH_RATIO)).atan2(horizontal),
        })
    }

    fn projected_axis_ratio(self) -> f64 {
        let sin_d = (self.pole - PI / 2.0).sin();
        EARTH_RATIO * (1.0 + (1.0 - EARTH_RATIO * EARTH_RATIO) * sin_d * sin_d / 2.0)
    }

    fn generator(self, origin: Vector, direction: Vector) -> Option<(Geo, f64)> {
        let (sin, cos) = (self.pole.sin(), self.pole.cos());
        // Like C++'s route geometry, an invalid or nonintersecting generator
        // means an absent geographic point; the ephemeris was evaluated above.
        let t = Intersection::new(origin, direction, cos, sin)
            .ok()?
            .nearest_parameter()?;
        let point = std::array::from_fn(|i| origin[i] + direction[i] * t);
        let geo = self.geodetic(rotate_x(point, cos, sin), false)?;
        Some((geo, dot(direction, direction).sqrt() * (t - 1.0).abs()))
    }

    fn shadow_axis(self, [x, y]: PlanePoint) -> Option<(Geo, f64)> {
        self.generator([x, y, 2.0], [0.0, 0.0, -2.0])
    }

    fn relative_velocity(self, [x, y]: PlanePoint, [vx, vy]: PlanePoint) -> PlanePoint {
        let z = (1.0 - x * x - y * y).max(0.0).sqrt();
        let surface_x = TAU * (self.pole.sin() * z - self.pole.cos() * y);
        let surface_y = TAU * x * self.pole.cos();
        [vx - surface_x, vy - surface_y]
    }

    // Taiyin's exact-time route-row limit uses three perspective updates.
    // The sampled path below instead uses the five-step map-curve algorithm.
    fn instantaneous_shadow_limit(
        self,
        [x, y]: PlanePoint,
        [vx, vy]: PlanePoint,
        zeta: f64,
        radius: f64,
        side: f64,
        moon_ratio: f64,
    ) -> Option<Geo> {
        if !radius.is_finite() || !vx.is_finite() || vx == 0.0 {
            return None;
        }
        let mut px = x - vy / vx * radius * side;
        let mut py = y + side * radius;
        let (mut sin_angle, mut cos_angle) = (0.0, 1.0);
        let mut clipped = false;
        for _ in 0..3 {
            let mut z = 1.0 - px * px - py * py;
            if z < 0.0 {
                if clipped {
                    break;
                }
                z = 0.0;
                clipped = true;
            } else {
                z = z.sqrt();
            }
            if zeta.abs() > 1e-14 {
                px -= (px - x) * z / zeta;
                py -= (py - y) * z / zeta;
            }
            let rx = vx - TAU * (self.pole.sin() * z - self.pole.cos() * py);
            let ry = vy - TAU * self.pole.cos() * px;
            let speed = rx.hypot(ry);
            if !speed.is_finite() || speed <= 0.0 {
                return None;
            }
            sin_angle = side * ry / speed;
            cos_angle = side * rx / speed;
            px = x - radius * sin_angle;
            py = y + radius * cos_angle;
        }
        let angle = cos_angle.atan2(-sin_angle);
        let (nx, ny) = (angle.cos(), angle.sin());
        let origin = [x + moon_ratio * nx, y + moon_ratio * ny, zeta];
        let direction = [
            x + radius * nx - origin[0],
            y + radius * ny - origin[1],
            -zeta,
        ];
        self.generator(origin, direction).map(|(geo, _)| geo)
    }

    fn shadow_limit_with_moon_radius(
        self,
        [x, y]: PlanePoint,
        velocity: PlanePoint,
        zeta: f64,
        radius: f64,
        side: f64,
        moon_radius: f64,
    ) -> (PlanePoint, Option<Geo>) {
        let [vx, vy] = velocity;
        if !radius.is_finite() || vx.hypot(vy) <= 0.0 {
            return ([0.0; 2], None);
        }
        let mut theta = (side * vx).atan2(-side * vy);
        for _ in 0..5 {
            let p = [x + radius * theta.cos(), y + radius * theta.sin()];
            let [rx, ry] = self.relative_velocity(p, velocity);
            if rx.hypot(ry) <= 0.0 {
                return ([0.0; 2], None);
            }
            theta = (side * rx).atan2(-side * ry);
        }
        let (nx, ny) = (theta.cos(), theta.sin());
        let p = [x + radius * nx, y + radius * ny];
        let origin = [x + moon_radius * nx, y + moon_radius * ny, zeta];
        let direction = [p[0] - origin[0], p[1] - origin[1], -origin[2]];
        (p, self.generator(origin, direction).map(|(geo, _)| geo))
    }

    fn endpoint(
        self,
        origin: PlanePoint,
        velocity: PlanePoint,
        entering: bool,
    ) -> Option<(Geo, f64)> {
        let [vx, vy] = velocity;
        let speed = vx.hypot(vy);
        if speed <= 1e-14 || !speed.is_finite() {
            return None;
        }
        let root = if entering {
            EllipseRoot::Minus
        } else {
            EllipseRoot::Plus
        };
        let ([x, y], distance) =
            projected_ellipse_line(origin, velocity, self.projected_axis_ratio(), root)?;
        // This signed epoch offset matches the C++ projected horizon rule,
        // which uses the unsigned distance along the projected velocity.
        let mut frame = self;
        frame.gast -= distance / speed * TAU;
        Some((frame.geodetic_on_limb([x, y])?, -distance / speed))
    }

    fn geodetic_on_limb(self, [x, y]: PlanePoint) -> Option<Geo> {
        self.geodetic(
            rotate_x([x, y, 0.0], self.pole.cos(), self.pole.sin()),
            true,
        )
    }
}

#[derive(Default)]
struct LimitSample {
    geo: Option<Geo>,
    endpoint: Option<(Geo, f64)>,
}

fn push(
    eph: &Ephemeris,
    points: &mut Vec<SolarEclipsePathPoint>,
    tt: JulianDate,
    geo: Geo,
) -> Result<(), Error> {
    points.push(path_point(eph, tt, geo)?);
    Ok(())
}

fn path_point(eph: &Ephemeris, tt: JulianDate, geo: Geo) -> Result<SolarEclipsePathPoint, Error> {
    Ok(path_point_at(tt, eph.tt_to_ut1(tt)?, geo))
}

fn path_point_at(tt: JulianDate, ut1: JulianDate, geo: Geo) -> SolarEclipsePathPoint {
    SolarEclipsePathPoint {
        jd_tt: tt,
        jd_ut1: ut1,
        latitude_deg: geo.lat * 180.0 / PI,
        longitude_deg: degrees_normalized(geo.lon * 180.0 / PI + 180.0) - 180.0,
    }
}

fn append_limit(
    eph: &Ephemeris,
    points: &mut Vec<SolarEclipsePathPoint>,
    tt: JulianDate,
    limit: LimitSample,
) -> Result<(), Error> {
    if let Some((geo, offset)) = limit.endpoint {
        push(eph, points, shift_days(tt, offset)?, geo)?;
    }
    if let Some(geo) = limit.geo {
        push(eph, points, tt, geo)?;
    }
    Ok(())
}

#[derive(Clone, Copy)]
enum GridSpacing {
    Uniform,
    DenseAtEnds,
}

fn route_sample_ranges(eclipse: SolarEclipse) -> Result<([JulianDate; 2], [JulianDate; 2]), Error> {
    let peak = eclipse.maximum;
    let core = match (eclipse.contacts.c1, eclipse.contacts.c4) {
        (Some(start), Some(end)) if end > start => [start, end],
        _ => [
            shift_days(peak, -3.0 / 24.0)?,
            shift_days(peak, 3.0 / 24.0)?,
        ],
    };
    let wide = if eclipse.contacts.p4 > eclipse.contacts.p1 {
        [eclipse.contacts.p1, eclipse.contacts.p4]
    } else {
        core
    };
    Ok((core, wide))
}

fn core_overlap_span(
    polynomial: &Polynomial,
    peak: JulianDate,
    partial_begin: JulianDate,
    partial_end: JulianDate,
    moon_ratio: f64,
) -> Result<[JulianDate; 2], Error> {
    let discriminant = |tt| {
        let e = polynomial.route_at(days_from(tt, peak) * 24.0);
        super::geometry::core_cone_discriminant(e.x, e.y, e.zeta, e.l2, e.d_deg, moon_ratio)
    };
    let contact = |mut outside: JulianDate| -> Result<JulianDate, Error> {
        let mut inside = peak;
        let outer = discriminant(outside)?;
        let inner = discriminant(inside)?;
        if !(outer.is_finite() && inner.is_finite() && outer <= 0.0 && inner >= 0.0) {
            return Err(Error::SolarEclipseDidNotConverge);
        }
        for _ in 0..40 {
            let mid = shift_days(outside, days_from(inside, outside) / 2.0)?;
            if discriminant(mid)? >= 0.0 {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        Ok(inside)
    };
    Ok([contact(partial_begin)?, contact(partial_end)?])
}

fn padded_epochs(
    start: JulianDate,
    end: JulianDate,
    samples: usize,
    spacing: GridSpacing,
) -> Result<impl Iterator<Item = Result<JulianDate, Error>>, Error> {
    const PADDING_STEPS: usize = 10;
    let step_days = days_from(end, start) / samples as f64;
    let padding = PADDING_STEPS as f64 * step_days;
    let scan_start = shift_days(start, -padding)?;
    let scan_end = shift_days(end, padding)?;
    let span = days_from(scan_end, scan_start);
    // The rounded split dates set the interval, not the integer budget.
    let steps = samples + 2 * PADDING_STEPS;
    Ok((0..=steps).map(move |i| {
        if i == steps {
            return Ok(scan_end);
        }
        let offset = match spacing {
            GridSpacing::Uniform => i as f64 * step_days,
            GridSpacing::DenseAtEnds => {
                let phase = PI * i as f64 / steps as f64;
                span * (0.5 - 0.5 * phase.cos())
            }
        };
        shift_days(scan_start, offset)
    }))
}

struct RouteSample {
    e: RouteElements,
    axis: PlanePoint,
    velocity: PlanePoint,
    frame: Frame,
}

impl RouteSample {
    fn instantaneous_limit(
        &self,
        radius: f64,
        side: f64,
        contour: Contour,
        away: bool,
        moon_ratio: f64,
        limb: Option<&ProfiledLimb<'_>>,
    ) -> Result<Option<Geo>, Error> {
        if let Some(limb) = limb {
            return limb.boundary(self, radius, side, contour, away);
        }
        Ok(self.frame.instantaneous_shadow_limit(
            self.axis,
            self.velocity,
            self.e.zeta,
            radius,
            side,
            moon_ratio,
        ))
    }

    fn core_radius(&self, center: Option<(Geo, f64)>) -> f64 {
        center.map_or(self.e.l2, |(_, depth)| self.e.l2 + self.e.tan_f2 * depth)
    }

    fn at(
        eph: &mut Ephemeris,
        polynomial: &Polynomial,
        peak: JulianDate,
        tt: JulianDate,
    ) -> Result<Self, Error> {
        let hours = days_from(tt, peak) * 24.0;
        let e = polynomial.route_at(hours);
        // C++ differences the fitted elements, with no new ephemeris evaluations.
        let before = polynomial.route_at(hours - 0.04 * 24.0);
        let after = polynomial.route_at(hours + 0.04 * 24.0);
        let velocity = [
            (-after.x - (-before.x)) / (2.0 * 0.04),
            (after.y - before.y) / (2.0 * 0.04),
        ];
        let axis = [-e.x, e.y];
        let ut1 = eph.tt_to_ut1(tt)?;
        let frame = Frame::at(&e, eph.greenwich_apparent_sidereal_time(ut1, tt));
        Ok(Self {
            e,
            axis,
            velocity,
            frame,
        })
    }

    fn shadow_limit(&self, radius: f64, side: f64, moon_ratio: f64) -> (PlanePoint, Option<Geo>) {
        self.frame.shadow_limit_with_moon_radius(
            self.axis,
            self.velocity,
            self.e.zeta,
            radius,
            side,
            moon_ratio,
        )
    }

    fn limit(
        &self,
        radius: f64,
        side: f64,
        moon_ratio: f64,
        was_valid: &mut Option<bool>,
    ) -> LimitSample {
        let (projected, geo) = self.shadow_limit(radius, side, moon_ratio);
        let valid = geo.is_some();
        let endpoint = if was_valid.is_some_and(|v| v != valid) {
            self.frame.endpoint(projected, self.velocity, valid)
        } else {
            None
        };
        *was_valid = Some(valid);
        LimitSample { geo, endpoint }
    }
}

#[derive(Default)]
struct WideBoundary {
    north: Vec<SolarEclipsePathPoint>,
    south: Vec<SolarEclipsePathPoint>,
    horizon: SolarEclipseHorizonCurves,
}

#[derive(Default)]
struct WideSweep {
    north: Vec<SolarEclipsePathPoint>,
    south: Vec<SolarEclipsePathPoint>,
    north_state: Option<bool>,
    south_state: Option<bool>,
    horizon: HorizonSweep,
}

impl WideSweep {
    #[allow(clippy::too_many_arguments)]
    fn sample(
        &mut self,
        eph: &Ephemeris,
        sample: &RouteSample,
        projections: &HorizonProjections,
        tt: JulianDate,
        peak: JulianDate,
        radius: f64,
        moon_ratio: f64,
        limb: Option<&ProfiledLimb<'_>>,
        contour: Contour,
    ) -> Result<(), Error> {
        self.horizon.sample(eph, projections, tt, peak, radius)?;
        let mut north = sample.limit(radius, 1.0, moon_ratio, &mut self.north_state);
        let mut south = sample.limit(radius, -1.0, moon_ratio, &mut self.south_state);
        if let Some(limb) = limb {
            limb.refine(sample, radius, 1.0, contour, false, &mut north)?;
            limb.refine(sample, radius, -1.0, contour, false, &mut south)?;
        }
        append_limit(eph, &mut self.north, tt, north)?;
        append_limit(eph, &mut self.south, tt, south)
    }

    fn finish(self) -> WideBoundary {
        let horizon = self.horizon.finish(&self.north, &self.south);
        WideBoundary {
            north: self.north,
            south: self.south,
            horizon,
        }
    }
}

impl Ephemeris {
    /// Compute the instantaneous geographic shadow in TT without searching
    /// for an eclipse, solving contacts, or sampling a route.
    pub fn solar_eclipse_where_tt(&mut self, tt: JulianDate) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where_tt_with_models(tt, EclipseModels::default())
    }

    /// Compute the instantaneous geographic shadow in UT1.
    pub fn solar_eclipse_where_ut1(&mut self, ut1: JulianDate) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where_ut1_with_models(ut1, EclipseModels::default())
    }

    /// Instantaneous TT geographic shadow with specified apparent optics.
    pub fn solar_eclipse_where_tt_with_corrections(
        &mut self,
        tt: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where_tt_with_models(tt, EclipseModels::with_corrections(corrections)?)
    }

    /// As [`Self::solar_eclipse_where_tt_with_corrections`], at a UT1 epoch.
    pub fn solar_eclipse_where_ut1_with_corrections(
        &mut self,
        ut1: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where_ut1_with_models(ut1, EclipseModels::with_corrections(corrections)?)
    }

    /// Instantaneous TT shadow with explicit optics, circular radius and optional TLL1.
    pub fn solar_eclipse_where_tt_with_models(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where(tt, self.tt_to_ut1(tt)?, models)
    }

    /// As [`Self::solar_eclipse_where_tt_with_models`], at a UT1 epoch.
    pub fn solar_eclipse_where_ut1_with_models(
        &mut self,
        ut1: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipseWhere, Error> {
        self.solar_eclipse_where(self.ut1_to_tt(ut1)?, ut1, models)
    }

    fn instantaneous_route_sample(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<(RouteSample, [Vector; 2]), Error> {
        let states = match models.corrections {
            None => self.solar_eclipse_equatorial_states(tt)?,
            Some(corrections) => {
                let mut states = [State::default(); 2];
                for (state, id) in states.iter_mut().zip(crate::apparent::ECLIPSE_TARGETS) {
                    *state = self
                        .corrected_observer_motion(
                            id,
                            crate::body_id::EARTH,
                            tt,
                            None,
                            corrections,
                        )?
                        .0;
                }
                // The geometric route uses instantaneous inertial rates in
                // the reception basis, not a derivative of the moving axes.
                let rotation = self.of_date_rotations(tt);
                states.map(|s| State {
                    position_km: rotation.rotate(ApparentFrame::TrueEquatorOfDate, s.position_km),
                    velocity_km_s: rotation
                        .rotate(ApparentFrame::TrueEquatorOfDate, s.velocity_km_s),
                })
            }
        };
        let gast = self.greenwich_apparent_sidereal_time(ut1, tt);
        let (e, [dx, dy]) = instantaneous_route(states, gast, models.moon_radius.km())?;
        let frame = Frame::at(&e, gast);
        let axis = [-e.x, e.y];
        Ok((
            RouteSample {
                e,
                axis,
                velocity: [-dx, dy],
                frame,
            },
            states.map(|s| s.position_km),
        ))
    }

    fn solar_eclipse_where(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipseWhere, Error> {
        let (sample, pair) = self.instantaneous_route_sample(tt, ut1, models)?;
        let limb = ProfiledLimb::at(self, tt, &sample, models)?;
        let center = sample.frame.shadow_axis(sample.axis);
        let away = sample.core_radius(center) < 0.0;
        let limit = |radius, side, contour, away| -> Result<_, Error> {
            Ok(sample
                .instantaneous_limit(
                    radius,
                    side,
                    contour,
                    away,
                    models.moon_radius.km() / profiled::EARTH_KM,
                    limb.as_ref(),
                )?
                .map(|geo| path_point_at(tt, ut1, geo)))
        };
        let center_line = center.map(|(geo, _)| path_point_at(tt, ut1, geo));
        let mut north_limit = limit(sample.e.l2, 1.0, Contour::Core, away)?;
        let mut south_limit = limit(sample.e.l2, -1.0, Contour::Core, away)?;
        if away {
            std::mem::swap(&mut north_limit, &mut south_limit);
        }
        let center_circumstances = center_line
            .map(|p| {
                circumstances_from_pair(
                    pair,
                    sample.frame.gast,
                    tt,
                    ut1,
                    GeodeticObserver::wgs84(
                        p.longitude_deg * PI / 180.0,
                        p.latitude_deg * PI / 180.0,
                        0.0,
                    ),
                    models.moon_radius.km(),
                )
            })
            .transpose()?;
        Ok(SolarEclipseWhere {
            jd_tt: tt,
            jd_ut1: ut1,
            center_line,
            penumbral_north_limit: limit(sample.e.l1, 1.0, Contour::Outer, false)?,
            penumbral_south_limit: limit(sample.e.l1, -1.0, Contour::Outer, false)?,
            north_limit,
            south_limit,
            center_circumstances,
        })
    }

    /// Center line, shadow limits and penumbral sunrise/sunset curves for the
    /// lunation of `near_tt`. Use a time close to greatest eclipse, such as
    /// the maximum returned by the global TT search. `Ok(None)` means no
    /// eclipse. A partial eclipse returns only the available penumbral curves.
    /// `samples` (32–4096) controls resolution, not the output lengths.
    ///
    /// Matches Taiyin's circular-limb apparent path. No fallback, terrain,
    /// lunar limb profile or closed map polygons.
    pub fn solar_eclipse_path_tt(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_eclipse_path_tt_with_models(near_tt, samples, EclipseModels::default())
    }

    fn solar_route_event(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipse>, Error> {
        if !(32..=4096).contains(&samples) {
            return Err(Error::InvalidSolarRouteSampleCount);
        }
        self.solve_solar_eclipse_at_tt_with_models(near_tt, models)
    }

    fn solar_route_curves(
        &mut self,
        eclipse: SolarEclipse,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipsePath, Error> {
        self.solar_route_layers(eclipse, samples, None, models)
    }

    fn solar_route_layers(
        &mut self,
        eclipse: SolarEclipse,
        samples: usize,
        mut map: Option<&mut MapLayers>,
        models: EclipseModels<'_>,
    ) -> Result<SolarEclipsePath, Error> {
        let peak = eclipse.maximum;
        let ([start, end], [wide_start, wide_end]) = route_sample_ranges(eclipse)?;
        let max_offset = days_from(wide_start, peak)
            .abs()
            .max(days_from(wide_end, peak).abs());
        let span_hours = 6.0_f64.max(2.0 * (max_offset * 24.0) + 2.0);
        let moon_km = models.moon_radius.km();
        let moon_ratio = moon_km / profiled::EARTH_KM;
        let polynomial = Polynomial::fit_for_path(peak, span_hours, moon_km, |tt| {
            let pair = seed_pair(self, tt, models.corrections)?;
            let ut1 = self.tt_to_ut1(tt)?;
            Ok((pair, self.greenwich_apparent_sidereal_time(ut1, tt)))
        })?;

        // C++ uses the P1–P4 span and uniform sampling for the wide layers.
        // Each limit tracks its own intersections, without the core's swap.
        let wide_sweep = || WideSweep {
            north: Vec::with_capacity(samples + 2),
            south: Vec::with_capacity(samples + 2),
            ..WideSweep::default()
        };
        let mut penumbra = wide_sweep();
        let mut half = map.as_ref().map(|_| wide_sweep());
        for tt in padded_epochs(wide_start, wide_end, samples, GridSpacing::Uniform)? {
            let tt = tt?;
            let sample = RouteSample::at(self, &polynomial, peak, tt)?;
            if let Some(sweep) = map
                .as_deref_mut()
                .and_then(|layers| layers.partial.as_mut())
            {
                sweep.sample(self, tt, &sample)?;
            }
            let projections = HorizonProjections::at(&sample);
            let limb = ProfiledLimb::at(self, tt, &sample, models)?;
            penumbra.sample(
                self,
                &sample,
                &projections,
                tt,
                peak,
                sample.e.l1,
                moon_ratio,
                limb.as_ref(),
                Contour::Outer,
            )?;
            if let Some(half) = &mut half {
                half.sample(
                    self,
                    &sample,
                    &projections,
                    tt,
                    peak,
                    0.5 * (sample.e.l1 + sample.e.l2),
                    moon_ratio,
                    limb.as_ref(),
                    Contour::HalfMagnitude,
                )?;
            }
        }
        let WideBoundary {
            north,
            south,
            horizon,
        } = penumbra.finish();
        let mut path = SolarEclipsePath {
            kind: eclipse.kind,
            center_line: Vec::new(),
            north_limit: Vec::new(),
            south_limit: Vec::new(),
            penumbral_north_limit: north,
            penumbral_south_limit: south,
            penumbral_horizon: horizon,
        };
        if let (Some(layers), Some(half)) = (map.as_deref_mut(), half) {
            layers.half = half.finish();
        }
        if eclipse.kind == SolarEclipseKind::Partial {
            return Ok(path);
        }

        for points in [
            &mut path.center_line,
            &mut path.north_limit,
            &mut path.south_limit,
        ] {
            points.reserve(samples + 2);
        }
        let mut sample_core_span =
            |path: &mut SolarEclipsePath, start, end, include_center| -> Result<(), Error> {
                let mut center_was_valid = false;
                let (mut raw_north_state, mut raw_south_state) = (None, None);
                for tt in padded_epochs(start, end, samples, GridSpacing::DenseAtEnds)? {
                    let tt = tt?;
                    let sample = RouteSample::at(self, &polynomial, peak, tt)?;
                    let RouteSample {
                        ref e,
                        axis,
                        velocity,
                        frame,
                    } = sample;
                    let center = frame.shadow_axis(axis);
                    let center_valid = center.is_some();
                    if include_center && center_valid != center_was_valid {
                        if let Some((geo, _)) = frame.endpoint(axis, velocity, center_valid) {
                            push(
                                self,
                                &mut path.center_line,
                                if center_valid { start } else { end },
                                geo,
                            )?;
                        }
                        center_was_valid = center_valid;
                    }
                    if include_center && start <= tt && tt <= end {
                        if let Some((geo, _)) = center {
                            push(self, &mut path.center_line, tt, geo)?;
                        }
                    }

                    let mut north = sample.limit(e.l2, 1.0, moon_ratio, &mut raw_north_state);
                    let mut south = sample.limit(e.l2, -1.0, moon_ratio, &mut raw_south_state);
                    let core_radius = center.map_or(e.l2, |(_, z)| e.l2 + e.tan_f2 * z);
                    if let Some(limb) = ProfiledLimb::at(self, tt, &sample, models)? {
                        limb.refine(
                            &sample,
                            e.l2,
                            1.0,
                            Contour::Core,
                            core_radius < 0.0,
                            &mut north,
                        )?;
                        limb.refine(
                            &sample,
                            e.l2,
                            -1.0,
                            Contour::Core,
                            core_radius < 0.0,
                            &mut south,
                        )?;
                    }
                    if core_radius < 0.0 {
                        std::mem::swap(&mut north, &mut south);
                    }
                    for (limit, points) in [
                        (north, &mut path.north_limit),
                        (south, &mut path.south_limit),
                    ] {
                        append_limit(self, points, tt, limit)?;
                    }
                }
                Ok(())
            };
        sample_core_span(&mut path, start, end, true)?;
        if path.north_limit.is_empty() != path.south_limit.is_empty() {
            // The surviving core limit can extend far beyond the axis
            // C1/C4 interval. Sample the actual cone overlap before
            // closing it against the horizon.
            let [core_start, core_end] =
                core_overlap_span(&polynomial, peak, wide_start, wide_end, moon_ratio)?;
            path.north_limit.clear();
            path.south_limit.clear();
            sample_core_span(&mut path, core_start, core_end, false)?;
        }
        for points in [
            &mut path.center_line,
            &mut path.north_limit,
            &mut path.south_limit,
        ] {
            points.sort_by(|a, b| a.jd_tt.partial_cmp(&b.jd_tt).expect("finite Julian dates"));
        }
        if let Some(layers) = map {
            let north = &path.north_limit;
            let south = &path.south_limit;
            if north.len() >= 2 && south.len() >= 2 {
                layers.core_begin = core_horizon::cap(
                    self,
                    &polynomial,
                    peak,
                    start,
                    start,
                    samples,
                    south[0],
                    north[0],
                )?;
                layers.core_end = core_horizon::cap(
                    self,
                    &polynomial,
                    peak,
                    end,
                    end,
                    samples,
                    north[north.len() - 1],
                    south[south.len() - 1],
                )?;
            } else if north.len() >= 2 && south.is_empty() {
                let first = north[0];
                let last = north[north.len() - 1];
                layers.core_end = core_horizon::cap(
                    self,
                    &polynomial,
                    peak,
                    first.jd_tt,
                    last.jd_tt,
                    samples,
                    last,
                    first,
                )?;
            } else if south.len() >= 2 && north.is_empty() {
                let first = south[0];
                let last = south[south.len() - 1];
                layers.core_begin = core_horizon::cap(
                    self,
                    &polynomial,
                    peak,
                    first.jd_tt,
                    last.jd_tt,
                    samples,
                    first,
                    last,
                )?;
            }
        }
        Ok(path)
    }

    /// Same path as [`Self::solar_eclipse_path_tt`], with the anchor in UT1.
    /// Both APIs return TT and UT1 on each point.
    pub fn solar_eclipse_path_ut1(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_eclipse_path_tt(self.ut1_to_tt(near_ut1)?, samples)
    }

    /// Build the TT route from contacts and Besselian samples using the
    /// same explicit optics. Uses the ordinary circular-limb route solver.
    pub fn solar_eclipse_path_tt_with_corrections(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_eclipse_path_tt_with_models(
            near_tt,
            samples,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// Sample the TT path with explicitly selected optics, lunar radius and
    /// optional TLL1 profile. The horizon connectors remain circular as in C++.
    pub fn solar_eclipse_path_tt_with_models(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_route_event(near_tt, samples, models)?
            .map(|eclipse| self.solar_route_curves(eclipse, samples, models))
            .transpose()
    }

    /// As [`Self::solar_eclipse_path_tt_with_models`], with a UT1 anchor.
    pub fn solar_eclipse_path_ut1_with_models(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        models: EclipseModels<'_>,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_eclipse_path_tt_with_models(self.ut1_to_tt(near_ut1)?, samples, models)
    }

    /// As [`Self::solar_eclipse_path_tt_with_corrections`], with a UT1 anchor.
    pub fn solar_eclipse_path_ut1_with_corrections(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipsePath>, Error> {
        self.solar_eclipse_path_tt_with_corrections(self.ut1_to_tt(near_ut1)?, samples, corrections)
    }
}

#[cfg(test)]
mod map_tests;
#[cfg(test)]
mod tests;
