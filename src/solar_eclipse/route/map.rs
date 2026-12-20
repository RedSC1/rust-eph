//! Stitch the Taiyin map layers in their geographic (not time) order.

use super::{
    degrees_normalized, SolarEclipse, SolarEclipsePath, SolarEclipsePathPoint, WideBoundary,
};
use crate::{Ephemeris, Error, JulianDate};

/// The boundary curve from which a polygon vertex was taken.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SolarEclipseMapEdge {
    NorthLimit,
    SouthLimit,
    BeginHorizon,
    EndHorizon,
    SunriseA,
    SunriseB,
    SunsetA,
    SunsetB,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseMapVertex {
    pub point: SolarEclipsePathPoint,
    pub edge: SolarEclipseMapEdge,
    /// Longitude continued from the previous vertex; it can leave ±180°.
    pub unwrapped_longitude_deg: f64,
    /// The explicit closing copy of the first point, with unwrapped longitude
    /// continued from the last boundary vertex (not necessarily the first value).
    pub is_closing_vertex: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SolarEclipsePolygon {
    /// One ring in Taiyin boundary order, with a repeated closing vertex.
    pub vertices: Vec<SolarEclipseMapVertex>,
    pub crosses_antimeridian: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseMapBounds {
    pub min_latitude_deg: f64,
    pub max_latitude_deg: f64,
    pub min_unwrapped_longitude_deg: f64,
    pub max_unwrapped_longitude_deg: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SolarEclipseMap {
    pub path: SolarEclipsePath,
    /// Umbra or antumbra. Absent for partial eclipses or an incomplete boundary.
    pub core: Option<SolarEclipsePolygon>,
    pub penumbral: Option<SolarEclipsePolygon>,
    /// The region within the 0.5 eclipse magnitude contour, when present.
    pub half_magnitude: Option<SolarEclipsePolygon>,
    /// Bounds of all emitted rings, using each ring's unwrapped longitudes.
    pub bounds: Option<SolarEclipseMapBounds>,
}

/// The open 0.5-magnitude curves before any reversal or closure into a ring.
#[derive(Clone, Debug, PartialEq)]
pub struct SolarEclipseMagnitudeCurves {
    pub north_limit: Vec<SolarEclipsePathPoint>,
    pub south_limit: Vec<SolarEclipsePathPoint>,
    pub horizon: super::SolarEclipseHorizonCurves,
}

/// All populated Taiyin route-curve layers and the three closed map rings.
/// The center and the main shadow limits are in `map.path`. The remaining
/// open layers retain their scan order, independently of polygon assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct SolarEclipseMapProduct {
    pub map: SolarEclipseMap,
    pub partial_contacts: super::SolarEclipsePartialContactCurves,
    pub core_begin_horizon: Vec<SolarEclipsePathPoint>,
    pub core_end_horizon: Vec<SolarEclipsePathPoint>,
    pub half_magnitude: SolarEclipseMagnitudeCurves,
}

#[derive(Default)]
pub(super) struct MapLayers {
    pub(super) core_begin: Vec<SolarEclipsePathPoint>,
    pub(super) core_end: Vec<SolarEclipsePathPoint>,
    pub(super) half: WideBoundary,
    pub(super) partial: Option<super::contacts::PartialContactSweep>,
}

pub(super) fn signed_degrees(degrees: f64) -> f64 {
    degrees_normalized(degrees + 180.0) - 180.0
}

type RingPart<'a> = (&'a [SolarEclipsePathPoint], SolarEclipseMapEdge, bool);

fn ring(parts: &[RingPart<'_>]) -> Option<SolarEclipsePolygon> {
    let count = parts.iter().map(|p| p.0.len()).sum::<usize>();
    let mut vertices: Vec<SolarEclipseMapVertex> = Vec::with_capacity(count + 1);
    let mut crosses_antimeridian = false;
    let mut append = |mut point: SolarEclipsePathPoint, edge, is_closing_vertex| {
        point.longitude_deg = signed_degrees(point.longitude_deg);
        let mut unwrapped = point.longitude_deg;
        if let Some(prev) = vertices.last() {
            crosses_antimeridian |= (point.longitude_deg - prev.point.longitude_deg).abs() > 180.0;
            unwrapped = prev.unwrapped_longitude_deg
                + signed_degrees(point.longitude_deg - prev.unwrapped_longitude_deg);
        }
        vertices.push(SolarEclipseMapVertex {
            point,
            edge,
            unwrapped_longitude_deg: unwrapped,
            is_closing_vertex,
        });
    };
    let mut first = None;
    for &(points, edge, reverse) in parts {
        for i in 0..points.len() {
            let point = points[if reverse { points.len() - 1 - i } else { i }];
            if !point.latitude_deg.is_finite() || !point.longitude_deg.is_finite() {
                continue;
            }
            first.get_or_insert((point, edge));
            append(point, edge, false);
        }
    }
    let (mut point, edge) = first?;
    // C++ normalizes the first vertex, then passes it to the same append
    // routine to close the ring and update antimeridian/bounds metadata.
    point.longitude_deg = signed_degrees(point.longitude_deg);
    append(point, edge, true);
    (vertices.len() >= 4).then_some(SolarEclipsePolygon {
        vertices,
        crosses_antimeridian,
    })
}

fn wide_ring(
    north: &[SolarEclipsePathPoint],
    south: &[SolarEclipsePathPoint],
    horizon: &super::SolarEclipseHorizonCurves,
) -> Option<SolarEclipsePolygon> {
    use SolarEclipseMapEdge::*;
    ring(&[
        (&horizon.sunrise_a, SunriseA, false),
        (north, NorthLimit, false),
        (&horizon.sunset_a, SunsetA, false),
        (&horizon.sunset_b, SunsetB, true),
        (south, SouthLimit, true),
        (&horizon.sunrise_b, SunriseB, true),
    ])
}

fn map_bounds(rings: [&Option<SolarEclipsePolygon>; 3]) -> Option<SolarEclipseMapBounds> {
    let mut points = rings.into_iter().flatten().flat_map(|ring| &ring.vertices);
    let first = points.next()?;
    let mut bounds = SolarEclipseMapBounds {
        min_latitude_deg: first.point.latitude_deg,
        max_latitude_deg: first.point.latitude_deg,
        min_unwrapped_longitude_deg: first.unwrapped_longitude_deg,
        max_unwrapped_longitude_deg: first.unwrapped_longitude_deg,
    };
    for v in points {
        bounds.min_latitude_deg = bounds.min_latitude_deg.min(v.point.latitude_deg);
        bounds.max_latitude_deg = bounds.max_latitude_deg.max(v.point.latitude_deg);
        bounds.min_unwrapped_longitude_deg = bounds
            .min_unwrapped_longitude_deg
            .min(v.unwrapped_longitude_deg);
        bounds.max_unwrapped_longitude_deg = bounds
            .max_unwrapped_longitude_deg
            .max(v.unwrapped_longitude_deg);
    }
    Some(bounds)
}

impl Ephemeris {
    /// Return all raw route layers and closed rings from a single fit and scan.
    pub fn solar_eclipse_map_product_tt(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        models: crate::EclipseModels<'_>,
    ) -> Result<Option<SolarEclipseMapProduct>, Error> {
        let Some(eclipse) = self.solar_route_event(near_tt, samples, models)? else {
            return Ok(None);
        };
        let mut layers = MapLayers {
            partial: Some(Default::default()),
            ..MapLayers::default()
        };
        let path = self.solar_route_layers(eclipse, samples, Some(&mut layers), models)?;
        Ok(Some(SolarEclipseMapProduct {
            map: map_from_layers(path, &layers),
            partial_contacts: layers
                .partial
                .expect("product enables the partial sweep")
                .curves,
            core_begin_horizon: layers.core_begin,
            core_end_horizon: layers.core_end,
            half_magnitude: SolarEclipseMagnitudeCurves {
                north_limit: layers.half.north,
                south_limit: layers.half.south,
                horizon: layers.half.horizon,
            },
        }))
    }

    pub fn solar_eclipse_map_product_ut1(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        models: crate::EclipseModels<'_>,
    ) -> Result<Option<SolarEclipseMapProduct>, Error> {
        self.solar_eclipse_map_product_tt(self.ut1_to_tt(near_ut1)?, samples, models)
    }

    /// Closed central, penumbral and half-magnitude rings for the lunation
    /// near a TT epoch. Each ring retains normalized and unwrapped longitude;
    /// this does not split polygons at the antimeridian. Uses the same circular
    /// lunar limb and caller-selected ephemeris as [`Self::solar_eclipse_path_tt`].
    pub fn solar_eclipse_map_tt(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_eclipse_map_tt_with_models(near_tt, samples, crate::EclipseModels::default())
    }

    /// Same map as [`Self::solar_eclipse_map_tt`], with an anchor in UT1.
    pub fn solar_eclipse_map_ut1(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_eclipse_map_tt(self.ut1_to_tt(near_ut1)?, samples)
    }

    /// Build the closed rings with the same explicit optics as the TT path.
    pub fn solar_eclipse_map_tt_with_corrections(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        corrections: crate::ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_eclipse_map_tt_with_models(
            near_tt,
            samples,
            crate::EclipseModels::with_corrections(corrections)?,
        )
    }

    /// Build closed map rings using the selected optics, lunar radius and TLL1 profile.
    pub fn solar_eclipse_map_tt_with_models(
        &mut self,
        near_tt: JulianDate,
        samples: usize,
        models: crate::EclipseModels<'_>,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_route_event(near_tt, samples, models)?
            .map(|eclipse| self.solar_route_map(eclipse, samples, models))
            .transpose()
    }

    /// As [`Self::solar_eclipse_map_tt_with_models`], with a UT1 anchor.
    pub fn solar_eclipse_map_ut1_with_models(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        models: crate::EclipseModels<'_>,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_eclipse_map_tt_with_models(self.ut1_to_tt(near_ut1)?, samples, models)
    }

    /// As [`Self::solar_eclipse_map_tt_with_corrections`], with a UT1 anchor.
    pub fn solar_eclipse_map_ut1_with_corrections(
        &mut self,
        near_ut1: JulianDate,
        samples: usize,
        corrections: crate::ApparentCorrections<'_>,
    ) -> Result<Option<SolarEclipseMap>, Error> {
        self.solar_eclipse_map_tt_with_corrections(self.ut1_to_tt(near_ut1)?, samples, corrections)
    }

    pub(super) fn solar_route_map(
        &mut self,
        eclipse: SolarEclipse,
        samples: usize,
        models: crate::EclipseModels<'_>,
    ) -> Result<SolarEclipseMap, Error> {
        let mut layers = MapLayers::default();
        let path = self.solar_route_layers(eclipse, samples, Some(&mut layers), models)?;
        Ok(map_from_layers(path, &layers))
    }
}

fn map_from_layers(path: SolarEclipsePath, layers: &MapLayers) -> SolarEclipseMap {
    use SolarEclipseMapEdge::*;
    let core_parts: [RingPart<'_>; 4] = [
        (&path.north_limit, NorthLimit, false),
        (&layers.core_end, EndHorizon, false),
        (&path.south_limit, SouthLimit, true),
        (&layers.core_begin, BeginHorizon, false),
    ];
    let [north, end, south, begin] = core_parts.map(|p| {
        p.0.iter()
            .filter(|v| v.latitude_deg.is_finite() && v.longitude_deg.is_finite())
            .count()
    });
    let two_sided = north >= 2 && south >= 2 && begin >= 2 && end >= 2;
    let north_only = north >= 2 && south == 0 && begin == 0 && end >= 2;
    let south_only = south >= 2 && north == 0 && begin >= 2 && end == 0;
    let core = if two_sided || north_only || south_only {
        ring(&core_parts)
    } else {
        None
    };
    let penumbral = wide_ring(
        &path.penumbral_north_limit,
        &path.penumbral_south_limit,
        &path.penumbral_horizon,
    );
    let half_magnitude = wide_ring(&layers.half.north, &layers.half.south, &layers.half.horizon);
    let bounds = map_bounds([&core, &penumbral, &half_magnitude]);
    SolarEclipseMap {
        path,
        core,
        penumbral,
        half_magnitude,
        bounds,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn winding_ring_closes_after_a_continuous_antimeridian_crossing() {
        let tt = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let p = |longitude_deg| SolarEclipsePathPoint {
            jd_tt: tt,
            jd_ut1: tt,
            latitude_deg: 89.0,
            longitude_deg,
        };
        let points = [p(170.0), p(-170.0), p(-50.0), p(70.0)];
        let polygon = ring(&[(&points, SolarEclipseMapEdge::NorthLimit, false)]).unwrap();
        let last = polygon.vertices.last().unwrap();
        assert!(polygon.crosses_antimeridian);
        assert_eq!(last.point, points[0]);
        assert!(last.is_closing_vertex);
        assert_eq!(last.unwrapped_longitude_deg, 530.0);
    }
}
