//! The center line and outer limits from Taiyin's smooth-limb occultation map.

use std::f64::consts::FRAC_PI_2;

use super::{
    days_between, occultation_phenomena, shift, sphere, LunarBodyOccultationKind,
    LunarOccultationPhenomena, OccultationCentrality, OccultationPlace,
    OccultationVisibilitySample, Target, DEG, SEED_WINDOW,
};
use crate::{
    ApparentCorrections, ApparentFrame, Ephemeris, Error, GeodeticObserver, JulianDate, Refraction,
    StarAstrometry,
};

// Taiyin's occultation map uses this historical reference ellipsoid, not the
// WGS84 observer radius. Keep the two constants separate as in the original.
const EARTH_RADIUS_KM: f64 = 6_378.1366;
const AXIS_RATIO: f64 = 0.996_647_19;
const PATH_POINTS: usize = 16;
const EDGE_SCAN_STEP_DAYS: f64 = 5.0 / 1440.0;
const EDGE_TOLERANCE_DAYS: f64 = 1e-12;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarOccultationTrackPoint {
    pub ut1: JulianDate,
    /// East positive, in [-180, 180]. Points lie on the reference surface.
    pub longitude_deg: f64,
    pub latitude_deg: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarOccultationLimitPair {
    /// The positive cross-track normal side, as in Taiyin. The two sides
    /// are not re-sorted by geographic latitude.
    pub north: LunarOccultationTrackPoint,
    pub south: LunarOccultationTrackPoint,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LunarOccultationGroundTrack {
    /// Intersection at the supplied reference epoch, usually the event maximum.
    pub reference: LunarOccultationTrackPoint,
    /// Earth-limb tangencies when searching outward from the reference epoch.
    pub center_line_begin_ut1: Option<JulianDate>,
    pub center_line_end_ut1: Option<JulianDate>,
    /// Up to 16 regularly spaced samples between the center-line edges.
    pub center_line: Vec<LunarOccultationTrackPoint>,
    pub center_line_distance_km: Option<f64>,
    /// Only epochs where the two outer limits were both bracketed.
    pub outer_limits: Vec<LunarOccultationLimitPair>,
    pub outer_mean_width_km: Option<f64>,
    pub outer_max_width_km: Option<f64>,
}

/// Surface circumstances at a single UT1 epoch. A noncentral event has a
/// nearest surface point but no center-line path or map ring.
#[derive(Clone, Debug, PartialEq)]
pub struct LunarOccultationWhere {
    pub point: LunarOccultationTrackPoint,
    pub centrality: OccultationCentrality,
    /// `None` when the disks do not overlap at the reported point and epoch.
    pub kind: Option<LunarBodyOccultationKind>,
    pub grazing: bool,
    pub moon_radius_rad: f64,
    pub target_radius_rad: f64,
    pub margin_rad: f64,
    pub phenomena: LunarOccultationPhenomena,
    pub visibility: OccultationVisibilitySample,
    pub ground_track: Option<LunarOccultationGroundTrack>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarOccultationPolygonVertex {
    pub ut1: JulianDate,
    /// Longitude continued from the preceding vertex; it can leave ±180°.
    pub unwrapped_longitude_deg: f64,
    pub latitude_deg: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarOccultationPolygonBounds {
    pub min_unwrapped_longitude_deg: f64,
    pub max_unwrapped_longitude_deg: f64,
    pub min_latitude_deg: f64,
    pub max_latitude_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LunarOccultationPolygon {
    /// The north limit in time order, then the south limit in reverse time
    /// order. The closing edge is implicit: the first vertex isn't repeated.
    pub vertices: Vec<LunarOccultationPolygonVertex>,
    pub bounds: LunarOccultationPolygonBounds,
}

impl LunarOccultationGroundTrack {
    /// Stitch the existing outer limits into Taiyin's smooth-limb map ring.
    /// Returns `None` with fewer than two limit pairs or a malformed track.
    /// No ephemeris evaluation, horizon clipping or split at the antimeridian.
    pub fn visible_region_polygon(&self) -> Option<LunarOccultationPolygon> {
        stitch_outer_limits(&self.outer_limits)
    }
}

fn stitch_outer_limits(limits: &[LunarOccultationLimitPair]) -> Option<LunarOccultationPolygon> {
    if !(2..=PATH_POINTS).contains(&limits.len()) {
        return None;
    }
    let mut vertices: Vec<LunarOccultationPolygonVertex> = Vec::with_capacity(2 * limits.len());
    let mut bounds = LunarOccultationPolygonBounds {
        min_unwrapped_longitude_deg: f64::INFINITY,
        max_unwrapped_longitude_deg: f64::NEG_INFINITY,
        min_latitude_deg: f64::INFINITY,
        max_latitude_deg: f64::NEG_INFINITY,
    };
    for point in limits
        .iter()
        .map(|p| p.north)
        .chain(limits.iter().rev().map(|p| p.south))
    {
        // Ground-track points are normalized. Reject malformed caller-edited
        // paths instead of attempting to unwrap a non-finite/huge longitude.
        if !(-180.0..=180.0).contains(&point.longitude_deg)
            || !(-90.0..=90.0).contains(&point.latitude_deg)
        {
            return None;
        }
        let mut lon = point.longitude_deg;
        if let Some(previous) = vertices.last() {
            let previous_lon = previous.unwrapped_longitude_deg;
            while lon - previous_lon > 180.0 {
                lon -= 360.0;
            }
            while lon - previous_lon < -180.0 {
                lon += 360.0;
            }
        }
        bounds.min_unwrapped_longitude_deg = bounds.min_unwrapped_longitude_deg.min(lon);
        bounds.max_unwrapped_longitude_deg = bounds.max_unwrapped_longitude_deg.max(lon);
        bounds.min_latitude_deg = bounds.min_latitude_deg.min(point.latitude_deg);
        bounds.max_latitude_deg = bounds.max_latitude_deg.max(point.latitude_deg);
        vertices.push(LunarOccultationPolygonVertex {
            ut1: point.ut1,
            unwrapped_longitude_deg: lon,
            latitude_deg: point.latitude_deg,
        });
    }
    Some(LunarOccultationPolygon { vertices, bounds })
}

#[derive(Clone, Copy)]
pub(super) struct Geo {
    lon: f64,
    lat: f64,
}

impl Geo {
    fn point(self, ut1: JulianDate) -> LunarOccultationTrackPoint {
        LunarOccultationTrackPoint {
            ut1,
            longitude_deg: self.lon.to_degrees(),
            latitude_deg: self.lat.to_degrees(),
        }
    }

    fn from_point(p: LunarOccultationTrackPoint) -> Self {
        Self {
            lon: p.longitude_deg * DEG,
            lat: p.latitude_deg * DEG,
        }
    }

    fn offset(self, east_km: f64, north_km: f64) -> Self {
        let limit = FRAC_PI_2 - 1e-8;
        let lat = (self.lat + north_km / EARTH_RADIUS_KM).clamp(-limit, limit);
        let lon = self.lon + east_km / (EARTH_RADIUS_KM * lat.cos().abs().max(1e-6));
        Self {
            lon: normalize_lon(lon),
            lat,
        }
    }

    fn distance(self, other: Self) -> f64 {
        let (s1, c1) = self.lat.sin_cos();
        let (s2, c2) = other.lat.sin_cos();
        let cos_d = s1 * s2 + c1 * c2 * (self.lon - other.lon).cos();
        EARTH_RADIUS_KM * cos_d.clamp(-1.0, 1.0).acos()
    }
}

fn normalize_lon(lon: f64) -> f64 {
    lon.sin().atan2(lon.cos())
}

struct AxisSphereApproach {
    foot: [f64; 3],
    unit_direction: [f64; 3],
    origin_projection: f64,
}

impl AxisSphereApproach {
    fn new(mut moon: [f64; 3], target: [f64; 3]) -> Option<Self> {
        let mut d: [f64; 3] = std::array::from_fn(|i| target[i] - moon[i]);
        // Scale the ellipsoid to a sphere. Measured from the perpendicular
        // foot, the quadratic is s² + |foot|² = R², avoiding b² - 4ac.
        moon[2] /= AXIS_RATIO;
        d[2] /= AXIS_RATIO;
        let length = axis_dot(d, d).sqrt();
        if !length.is_finite() || length <= 0.0 {
            return None;
        }
        let inverse_length = 1.0 / length;
        let unit_direction = d.map(|x| x * inverse_length);
        let origin_projection = axis_dot(moon, unit_direction);
        let foot =
            std::array::from_fn(|i| (-origin_projection).mul_add(unit_direction[i], moon[i]));
        foot.iter().all(|x| x.is_finite()).then_some(Self {
            foot,
            unit_direction,
            origin_projection,
        })
    }

    fn clearance_km2(&self) -> f64 {
        EARTH_RADIUS_KM * EARTH_RADIUS_KM - axis_dot(self.foot, self.foot)
    }

    fn tangent_point(&self, gast: f64) -> Option<Geo> {
        // Use at the solved limb epoch. The two roots coincide at the foot;
        // geodetic angles do not depend on its small residual radial error.
        geodetic_from_scaled_sphere(self.foot, gast)
    }
}

fn axis_dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn intersect_axis(moon: [f64; 3], target: [f64; 3], gast: f64) -> Option<Geo> {
    let approach = AxisSphereApproach::new(moon, target)?;
    let clearance = approach.clearance_km2();
    if clearance < 0.0 {
        return None;
    }
    // The root on the same side of the foot as the Moon is the nearer one.
    let sign = if approach.origin_projection > 0.0 {
        1.0
    } else {
        -1.0
    };
    let s = sign * clearance.sqrt();
    geodetic_from_scaled_sphere(
        std::array::from_fn(|i| approach.foot[i] + s * approach.unit_direction[i]),
        gast,
    )
}

fn geodetic_from_scaled_sphere(mut p: [f64; 3], gast: f64) -> Option<Geo> {
    p[2] *= AXIS_RATIO;
    geodetic_point(p, gast)
}

fn geodetic_point([x, y, z]: [f64; 3], gast: f64) -> Option<Geo> {
    let (s, c) = gast.sin_cos();
    let fixed_x = x * c + y * s;
    let fixed_y = -x * s + y * c;
    let p = fixed_x.hypot(fixed_y);
    if !p.is_finite() || !z.is_finite() || (p == 0.0 && z == 0.0) {
        return None;
    }
    Some(Geo {
        lon: if p == 0.0 {
            0.0
        } else {
            fixed_y.atan2(fixed_x)
        },
        lat: (z / (AXIS_RATIO * AXIS_RATIO)).atan2(p),
    })
}

fn nearest_observer(moon: [f64; 3], target: [f64; 3], gast: f64) -> Option<Geo> {
    let [dx, dy, dz] = std::array::from_fn(|i| target[i] - moon[i]);
    let len2 = dx * dx + dy * dy + dz * dz;
    if !len2.is_finite() || len2 <= 0.0 {
        return None;
    }
    let u = -(moon[0] * dx + moon[1] * dy + moon[2] * dz) / len2;
    let mut near = [moon[0] + u * dx, moon[1] + u * dy, moon[2] + u * dz];
    if !near.iter().all(|v| v.is_finite()) || near[0].hypot(near[1]) <= 0.0 {
        let scale = EARTH_RADIUS_KM / moon[0].hypot(moon[1]).hypot(moon[2]);
        near = moon.map(|v| v * scale);
    }
    let [mut lon, mut lat] = geodetic_point(near, gast).map(|p| [p.lon, p.lat])?;
    let (gs, gc) = gast.sin_cos();
    let e2 = 1.0 - AXIS_RATIO * AXIS_RATIO;
    let score = |lon: f64, lat: f64| {
        let (s, c) = lat.sin_cos();
        let n = EARTH_RADIUS_KM / (1.0 - e2 * s * s).sqrt();
        let x = n * c * lon.cos();
        let y = n * c * lon.sin();
        let p = [x * gc - y * gs, x * gs + y * gc, n * (1.0 - e2) * s];
        let along = ((p[0] - moon[0]) * dx + (p[1] - moon[1]) * dy + (p[2] - moon[2]) * dz) / len2;
        let ex = p[0] - (moon[0] + along * dx);
        let ey = p[1] - (moon[1] + along * dy);
        let ez = p[2] - (moon[2] + along * dz);
        ex * ex + ey * ey + ez * ez
    };
    let mut step = 8.0 * DEG;
    let mut best = score(lon, lat);
    if !best.is_finite() {
        return None;
    }
    for _ in 0..20 {
        let mut improved = false;
        // Each accepted neighbor immediately becomes the next reference.
        for [dlon, dlat] in [[-step, 0.0], [step, 0.0], [0.0, -step], [0.0, step]] {
            let next_lon = lon + dlon;
            let next_lat = (lat + dlat).sin().clamp(-1.0, 1.0).asin();
            let q = score(next_lon, next_lat);
            if q.is_finite() && q < best {
                (lon, lat, best) = (next_lon, next_lat, q);
                improved = true;
            }
        }
        if !improved {
            step *= 0.5;
        }
        if step < 1e-8 {
            break;
        }
    }
    Some(Geo {
        lon: normalize_lon(lon),
        lat,
    })
}

fn find_edge(
    maximum: JulianDate,
    direction: f64,
    clearance: &mut impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Option<JulianDate>, Error> {
    let mut inside = maximum;
    let mut inside_margin = clearance(inside)?;
    if inside_margin < 0.0 {
        return Ok(None);
    }
    let mut outside = None;
    let mut offset = EDGE_SCAN_STEP_DAYS;
    while offset <= SEED_WINDOW + 1e-12 {
        let candidate = shift(maximum, direction * offset)?;
        let margin = clearance(candidate)?;
        if margin < 0.0 {
            outside = Some((candidate, margin));
            break;
        }
        inside = candidate;
        inside_margin = margin;
        offset += EDGE_SCAN_STEP_DAYS;
    }
    let Some((mut outside, mut outside_margin)) = outside else {
        return Ok(None);
    };
    for _ in 0..48 {
        let span = days_between(inside, outside);
        if inside_margin == 0.0 || span.abs() <= EDGE_TOLERANCE_DAYS {
            break;
        }
        let mid = shift(inside, 0.5 * span)?;
        let margin = clearance(mid)?;
        if margin >= 0.0 {
            inside = mid;
            inside_margin = margin;
        } else {
            outside = mid;
            outside_margin = margin;
        }
    }
    let fraction = inside_margin / (inside_margin - outside_margin);
    shift(inside, fraction * days_between(inside, outside)).map(Some)
}

fn outer_limit(
    center: Geo,
    normal: [f64; 2],
    side: f64,
    mut margin: impl FnMut(Geo) -> Result<f64, Error>,
) -> Result<Option<Geo>, Error> {
    let offset = |distance| center.offset(normal[0] * side * distance, normal[1] * side * distance);
    let mut signed_margin = |distance| {
        let value = margin(offset(distance))?;
        if value.is_finite() {
            Ok(value)
        } else {
            Err(Error::UndefinedDirection)
        }
    };
    if signed_margin(0.0)? < 0.0 {
        return Ok(None);
    }
    let mut low = 0.0;
    let mut high = 250.0;
    let mut bracketed = false;
    for _ in 0..6 {
        if signed_margin(high)? <= 0.0 {
            bracketed = true;
            break;
        }
        low = high;
        high *= 2.0;
    }
    if !bracketed {
        return Ok(None);
    }
    for _ in 0..16 {
        let mid = 0.5 * (low + high);
        if signed_margin(mid)? >= 0.0 {
            low = mid;
        } else {
            high = mid;
        }
    }
    Ok(Some(offset(high)))
}

impl Ephemeris {
    /// Circumstances at the center-line intersection, or at the nearest
    /// geodetic observer when the axis misses Earth at `ut1`.
    pub fn lunar_star_occultation_where_ut1(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        place: OccultationPlace,
        refraction: Refraction,
    ) -> Result<LunarOccultationWhere, Error> {
        self.occultation_where(Target::Star(star), ut1, place, refraction, None)
    }

    /// Planetary counterpart. The explicit radius is in km. Refraction is
    /// applied only to the returned horizon sample, not the footprint.
    pub fn lunar_body_occultation_where_ut1(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        ut1: JulianDate,
        place: OccultationPlace,
        refraction: Refraction,
    ) -> Result<LunarOccultationWhere, Error> {
        self.occultation_where(
            Target::body(body_id, target_radius_km)?,
            ut1,
            place,
            refraction,
            None,
        )
    }

    /// Compute the fixed-star footprint and horizon sample with explicit
    /// optics. As in the ordinary query, map limits use a circular Moon.
    pub fn lunar_star_occultation_where_ut1_with_corrections(
        &mut self,
        star: StarAstrometry,
        ut1: JulianDate,
        refraction: Refraction,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LunarOccultationWhere, Error> {
        corrections.validate()?;
        self.occultation_where(
            Target::Star(star),
            ut1,
            OccultationPlace::default(),
            refraction,
            Some(corrections),
        )
    }

    /// Planetary counterpart of the fixed-star footprint query.
    pub fn lunar_body_occultation_where_ut1_with_corrections(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        ut1: JulianDate,
        refraction: Refraction,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LunarOccultationWhere, Error> {
        corrections.validate()?;
        self.occultation_where(
            Target::body(body_id, target_radius_km)?,
            ut1,
            OccultationPlace::default(),
            refraction,
            Some(corrections),
        )
    }

    fn occultation_where(
        &mut self,
        target: Target,
        ut1: JulianDate,
        place: OccultationPlace,
        refraction: Refraction,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LunarOccultationWhere, Error> {
        refraction.validate()?;
        let ([moon, body], gast) = self.occultation_axis_state(target, ut1, place, corrections)?;
        let intersection = intersect_axis(moon, body, gast);
        let geo = intersection
            .or_else(|| nearest_observer(moon, body, gast))
            .ok_or(Error::UndefinedDirection)?;
        let observer = GeodeticObserver::wgs84(geo.lon, geo.lat, 0.0);
        let sample = self.occultation_sample_configured::<true>(
            target,
            ut1,
            Some(observer),
            place,
            corrections,
        )?;
        let (kind, grazing) = sample
            .kind_and_grazing()
            .map_or((None, false), |(k, g)| (Some(k), g));
        let visibility = self.occultation_visibility_sample::<true>(
            target,
            ut1,
            observer,
            refraction,
            corrections,
        )?;
        let central = intersection.is_some();
        let ground_track = if central {
            self.occultation_ground_track(target, ut1, place, corrections)?
        } else {
            None
        };
        Ok(LunarOccultationWhere {
            point: geo.point(ut1),
            centrality: if central {
                OccultationCentrality::Central
            } else {
                OccultationCentrality::Noncentral
            },
            kind,
            grazing,
            moon_radius_rad: sample.radius,
            target_radius_rad: sample.target_radius,
            margin_rad: sample.margin(),
            phenomena: occultation_phenomena(
                sample.separation,
                sample.radius,
                sample.target_radius,
            ),
            visibility,
            ground_track,
        })
    }

    /// Ground track of a fixed-star occultation around `reference_ut1`,
    /// usually the maximum returned by an occultation search. `None` means
    /// the center line misses Earth at that epoch, not that the event is
    /// invisible everywhere. The paths do not use C1/C4 or lunar terrain.
    pub fn lunar_star_occultation_ground_track_ut1(
        &mut self,
        star: StarAstrometry,
        reference_ut1: JulianDate,
        place: OccultationPlace,
    ) -> Result<Option<LunarOccultationGroundTrack>, Error> {
        self.occultation_ground_track(Target::Star(star), reference_ut1, place, None)
    }

    /// Ground track of a planetary occultation. Use the same explicit NAIF
    /// body ID, radius in kilometres and apparent-place options as the
    /// search. Missing data are not retried on another ephemeris or body ID.
    pub fn lunar_body_occultation_ground_track_ut1(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        reference_ut1: JulianDate,
        place: OccultationPlace,
    ) -> Result<Option<LunarOccultationGroundTrack>, Error> {
        self.occultation_ground_track(
            Target::body(body_id, target_radius_km)?,
            reference_ut1,
            place,
            None,
        )
    }

    /// Smooth-limb stellar ground track with explicit optics. Use
    /// `visible_region_polygon()` on the result to stitch the same limits.
    pub fn lunar_star_occultation_ground_track_ut1_with_corrections(
        &mut self,
        star: StarAstrometry,
        reference_ut1: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarOccultationGroundTrack>, Error> {
        corrections.validate()?;
        self.occultation_ground_track(
            Target::Star(star),
            reference_ut1,
            OccultationPlace::default(),
            Some(corrections),
        )
    }

    /// Smooth-limb planetary ground track with explicit optics.
    pub fn lunar_body_occultation_ground_track_ut1_with_corrections(
        &mut self,
        body_id: i32,
        target_radius_km: f64,
        reference_ut1: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarOccultationGroundTrack>, Error> {
        corrections.validate()?;
        self.occultation_ground_track(
            Target::body(body_id, target_radius_km)?,
            reference_ut1,
            OccultationPlace::default(),
            Some(corrections),
        )
    }

    pub(super) fn occultation_axis_point(
        &mut self,
        target: Target,
        t: JulianDate,
        place: OccultationPlace,
    ) -> Result<Option<Geo>, Error> {
        self.occultation_axis_point_configured(target, t, place, None)
    }

    pub(super) fn corrected_occultation_axis_point(
        &mut self,
        target: Target,
        t: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<Geo>, Error> {
        self.occultation_axis_point_configured(
            target,
            t,
            OccultationPlace::default(),
            Some(corrections),
        )
    }

    fn occultation_axis_point_configured(
        &mut self,
        target: Target,
        t: JulianDate,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Option<Geo>, Error> {
        let ([moon, body], gast) = self.occultation_axis_state(target, t, place, corrections)?;
        Ok(intersect_axis(moon, body, gast))
    }

    fn occultation_axis_state(
        &mut self,
        target: Target,
        t: JulianDate,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<([[f64; 3]; 2], f64), Error> {
        let axis = self.occultation_axis_vectors(target, t, place, corrections)?;
        let tt = self.ut1_to_tt(t)?;
        let gast = self.greenwich_apparent_sidereal_time(t, tt);
        Ok((axis, gast))
    }

    fn occultation_axis_vectors(
        &mut self,
        target: Target,
        t: JulianDate,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<[[f64; 3]; 2], Error> {
        let [m, s] = self.occultation_places_configured::<false, true>(
            target,
            t,
            None,
            ApparentFrame::TrueEquatorOfDate,
            place,
            corrections,
        )?;
        Ok([
            sphere(m.lon, m.lat, m.range_km),
            sphere(s.lon, s.lat, s.range_km),
        ])
    }

    fn occultation_center_line_edge(
        &mut self,
        target: Target,
        reference: JulianDate,
        direction: f64,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Option<(JulianDate, Geo)>, Error> {
        // Clearance is invariant under rotation about Earth's axis, so no
        // GAST or geographic intersection is needed while finding the time.
        let mut clearance = |t| {
            let [moon, body] = self.occultation_axis_vectors(target, t, place, corrections)?;
            AxisSphereApproach::new(moon, body)
                .map(|a| a.clearance_km2())
                .filter(|m| m.is_finite())
                .ok_or(Error::UndefinedDirection)
        };
        let Some(t) = find_edge(reference, direction, &mut clearance)? else {
            return Ok(None);
        };
        let ([moon, body], gast) = self.occultation_axis_state(target, t, place, corrections)?;
        let point = AxisSphereApproach::new(moon, body)
            .and_then(|a| a.tangent_point(gast))
            .ok_or(Error::UndefinedDirection)?;
        Ok(Some((t, point)))
    }

    fn occultation_ground_track(
        &mut self,
        target: Target,
        reference: JulianDate,
        place: OccultationPlace,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Option<LunarOccultationGroundTrack>, Error> {
        let Some(point) =
            self.occultation_axis_point_configured(target, reference, place, corrections)?
        else {
            return Ok(None);
        };
        let begin =
            self.occultation_center_line_edge(target, reference, -1.0, place, corrections)?;
        let end = self.occultation_center_line_edge(target, reference, 1.0, place, corrections)?;
        let mut result = LunarOccultationGroundTrack {
            reference: point.point(reference),
            center_line_begin_ut1: begin.map(|(t, _)| t),
            center_line_end_ut1: end.map(|(t, _)| t),
            center_line: Vec::new(),
            center_line_distance_km: None,
            outer_limits: Vec::new(),
            outer_mean_width_km: None,
            outer_max_width_km: None,
        };
        if let (Some((begin, first_point)), Some((end, last_point))) = (begin, end) {
            if begin < end {
                let span = days_between(begin, end);
                let mut previous: Option<Geo> = None;
                let mut distance = 0.0;
                for i in 0..PATH_POINTS {
                    let (t, point) = if i == 0 {
                        (begin, Some(first_point))
                    } else if i == PATH_POINTS - 1 {
                        (end, Some(last_point))
                    } else {
                        let frac = i as f64 / (PATH_POINTS - 1) as f64;
                        let t = shift(begin, frac * span)?;
                        (
                            t,
                            self.occultation_axis_point_configured(target, t, place, corrections)?,
                        )
                    };
                    if let Some(p) = point {
                        if let Some(prev) = previous {
                            distance += prev.distance(p);
                        }
                        previous = Some(p);
                        result.center_line.push(p.point(t));
                    }
                }
                if result.center_line.len() > 1 {
                    result.center_line_distance_km = Some(distance);
                }
            }
        }
        let points = &result.center_line;
        if points.len() < 3 {
            return Ok(Some(result));
        }
        let mut width_sum = 0.0_f64;
        let mut width_max = 0.0_f64;
        for (i, point) in points.iter().copied().enumerate() {
            let center = Geo::from_point(point);
            let prev = Geo::from_point(points[i.saturating_sub(1)]);
            let next = Geo::from_point(points[(i + 1).min(points.len() - 1)]);
            let east = normalize_lon(next.lon - prev.lon) * center.lat.cos();
            let north = next.lat - prev.lat;
            let speed = east.hypot(north);
            if !speed.is_finite() || speed <= 0.0 {
                continue;
            }
            let normal = [-north / speed, east / speed];
            let mut margin = |p: Geo| {
                let site = GeodeticObserver::wgs84(p.lon, p.lat, 0.0);
                self.occultation_sample_configured::<true>(
                    target,
                    point.ut1,
                    Some(site),
                    place,
                    corrections,
                )
                .map(|s| s.margin())
            };
            let positive = outer_limit(center, normal, 1.0, &mut margin)?;
            let negative = outer_limit(center, normal, -1.0, &mut margin)?;
            if let (Some(n), Some(s)) = (positive, negative) {
                let pair = LunarOccultationLimitPair {
                    north: n.point(point.ut1),
                    south: s.point(point.ut1),
                };
                let width = Geo::from_point(pair.north).distance(Geo::from_point(pair.south));
                width_sum += width;
                width_max = width_max.max(width);
                result.outer_limits.push(pair);
            }
        }
        if !result.outer_limits.is_empty() {
            result.outer_mean_width_km = Some(width_sum / result.outer_limits.len() as f64);
            result.outer_max_width_km = Some(width_max);
        }
        Ok(Some(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example_limits(north: [f64; 2], south: [f64; 2]) -> [LunarOccultationLimitPair; 2] {
        let origin = JulianDate::from_jd(2_451_545.0).unwrap();
        let point = |i, longitude_deg, latitude_deg| LunarOccultationTrackPoint {
            ut1: origin.add_seconds(f64::from(i)).unwrap(),
            longitude_deg,
            latitude_deg,
        };
        [0, 1].map(|i| LunarOccultationLimitPair {
            north: point(i, north[i as usize], 44.0),
            south: point(i, south[i as usize], 40.0),
        })
    }

    #[test]
    fn polygon_wraps_in_both_directions_and_preserves_boundary_order() {
        for sign in [1.0_f64, -1.0] {
            let limits = example_limits(
                [179.0, -177.0].map(|v| v * sign),
                [178.0, -178.0].map(|v| v * sign),
            );
            let ring = stitch_outer_limits(&limits).unwrap();
            assert_eq!(ring.vertices.len(), 4); // Implicit closure, as in C++.
            let unwrapped = [179.0, 183.0, 182.0, 178.0].map(|v| v * sign);
            for (i, point) in [
                limits[0].north,
                limits[1].north,
                limits[1].south,
                limits[0].south,
            ]
            .into_iter()
            .enumerate()
            {
                assert_eq!(ring.vertices[i].ut1, point.ut1);
                assert_eq!(ring.vertices[i].latitude_deg, point.latitude_deg);
                assert_eq!(ring.vertices[i].unwrapped_longitude_deg, unwrapped[i]);
            }
            assert_eq!(
                ring.bounds.min_unwrapped_longitude_deg,
                (178.0 * sign).min(183.0 * sign)
            );
            assert_eq!(
                ring.bounds.max_unwrapped_longitude_deg,
                (178.0 * sign).max(183.0 * sign)
            );
            assert_eq!(
                (ring.bounds.min_latitude_deg, ring.bounds.max_latitude_deg),
                (40.0, 44.0)
            );
        }
    }

    #[test]
    fn polygon_leaves_exact_half_turns_and_needs_two_pairs() {
        let mut limits = example_limits([-90.0, 90.0], [-90.0, 90.0]);
        assert!(stitch_outer_limits(&[]).is_none());
        assert!(stitch_outer_limits(&limits[..1]).is_none());
        let ring = stitch_outer_limits(&limits).unwrap();
        assert_eq!(
            ring.vertices
                .iter()
                .map(|v| v.unwrapped_longitude_deg)
                .collect::<Vec<_>>(),
            [-90.0, 90.0, 90.0, -90.0]
        );
        limits[0].north.longitude_deg = f64::INFINITY;
        assert!(stitch_outer_limits(&limits).is_none());
    }

    #[test]
    fn earth_intersection_uses_moon_facing_root() {
        let p = intersect_axis([400_000.0, 0.0, 0.0], [1e8, 0.0, 0.0], 0.3).unwrap();
        assert!((p.lon + 0.3).abs() < 1e-12);
        assert_eq!(p.lat, 0.0);
        assert!(intersect_axis([400_000.0, 7_000.0, 0.0], [1e8, 7_000.0, 0.0], 0.0).is_none());
    }

    #[test]
    fn stable_quadratic_distinguishes_near_tangent_hits_and_misses() {
        for offset in [-1.0e-8, 1.0e-8] {
            let y = EARTH_RADIUS_KM + offset;
            let moon = [384_000.0, y, 0.0];
            let target = [1e15, y, 0.0];
            let axis = AxisSphereApproach::new(moon, target).unwrap();
            let margin = (EARTH_RADIUS_KM - y) * (EARTH_RADIUS_KM + y);
            assert!((axis.clearance_km2() - margin).abs() < 3e-8);
            let p = intersect_axis(moon, target, 0.25);
            assert_eq!(p.is_some(), offset < 0.0);
            if let Some(p) = p {
                assert!((p.lon - (y.atan2(margin.sqrt()) - 0.25)).abs() < 2e-8);
            }
            let tangent = axis.tangent_point(0.25).unwrap();
            assert!((tangent.lon - (FRAC_PI_2 - 0.25)).abs() < 1e-12);
            assert_eq!(tangent.lat, 0.0);
        }
        assert!(AxisSphereApproach::new([1.0; 3], [1.0; 3]).is_none());
    }

    #[test]
    fn center_line_edges_solve_signed_clearance() {
        let epoch = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut clearance = |t: JulianDate| Ok(173.0 - t.seconds_since(epoch).abs());
        for sign in [-1.0, 1.0] {
            let edge = find_edge(epoch, sign, &mut clearance).unwrap().unwrap();
            assert!((edge.seconds_since(epoch) - sign * 173.0).abs() < 1e-10);
        }
    }
}
