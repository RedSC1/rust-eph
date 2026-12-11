//! Penumbral greatest-eclipse curves on the projected terrestrial limb.
//! Ports Taiyin's `find_horizon_curve_point` and wide-layer stitching.

use super::{
    projected_ellipse_line, push, EllipseRoot, Frame, Geo, PlanePoint, RouteSample,
    SolarEclipsePathPoint,
};
use crate::{Ephemeris, Error, JulianDate};

/// The two map branches (A and B, as in Taiyin) on each horizon. These use
/// the projected Earth limb, not atmospheric refraction or a site's rise/set
/// times. Branches are in curve order and may contain only a connector point.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SolarEclipseHorizonCurves {
    pub sunrise_a: Vec<SolarEclipsePathPoint>,
    pub sunrise_b: Vec<SolarEclipsePathPoint>,
    pub sunset_a: Vec<SolarEclipsePathPoint>,
    pub sunset_b: Vec<SolarEclipsePathPoint>,
}

struct HorizonProjection {
    point: PlanePoint,
    distance: f64,
}

impl HorizonProjection {
    fn for_radius(&self, frame: Frame, radius: f64) -> Option<Geo> {
        if self.distance > radius {
            return None;
        }
        frame.geodetic_on_limb(self.point)
    }
}

fn project_horizon_point(
    sample: &RouteSample,
    ratio: f64,
    root: EllipseRoot,
) -> Option<HorizonProjection> {
    let frame = sample.frame;
    let (mut point, mut distance) = (sample.axis, 0.0);
    // The line is normal to the shadow velocity relative to Earth at the
    // current candidate. Use the original three projections, not a new solver.
    for _ in 0..3 {
        let [vx, vy] = frame.relative_velocity(point, sample.velocity);
        (point, distance) = projected_ellipse_line(sample.axis, [vy, -vx], ratio, root)?;
    }
    Some(HorizonProjection { point, distance })
}

pub(super) fn horizon_point(
    sample: &RouteSample,
    ratio: f64,
    root: EllipseRoot,
    radius: f64,
) -> Option<Geo> {
    project_horizon_point(sample, ratio, root)?.for_radius(sample.frame, radius)
}

/// Both wide contours use the same projection and apply their own radius.
pub(super) struct HorizonProjections {
    frame: Frame,
    points: [Option<HorizonProjection>; 2],
}

impl HorizonProjections {
    pub(super) fn at(sample: &RouteSample) -> Self {
        let frame = sample.frame;
        let ratio = frame.projected_axis_ratio();
        let points = [EllipseRoot::Minus, EllipseRoot::Plus]
            .map(|root| project_horizon_point(sample, ratio, root));
        Self { frame, points }
    }
}

#[derive(Default)]
pub(super) struct HorizonSweep {
    curves: SolarEclipseHorizonCurves,
    in_sunset: [bool; 2],
}

impl HorizonSweep {
    pub(super) fn sample(
        &mut self,
        eph: &Ephemeris,
        projections: &HorizonProjections,
        tt: JulianDate,
        peak: JulianDate,
        radius: f64,
    ) -> Result<(), Error> {
        for (i, ((sunrise, sunset), point)) in [
            (&mut self.curves.sunrise_a, &mut self.curves.sunset_a),
            (&mut self.curves.sunrise_b, &mut self.curves.sunset_b),
        ]
        .into_iter()
        .zip(&projections.points)
        .enumerate()
        {
            if let Some(geo) = point
                .as_ref()
                .and_then(|p| p.for_radius(projections.frame, radius))
            {
                let branch = if self.in_sunset[i] {
                    sunset
                } else {
                    &mut *sunrise
                };
                push(eph, branch, tt, geo)?;
            } else if !sunrise.is_empty() {
                self.in_sunset[i] = true;
            }
            if tt > peak && sunrise.is_empty() {
                self.in_sunset[i] = true;
            }
        }
        Ok(())
    }

    pub(super) fn finish(
        mut self,
        north: &[SolarEclipsePathPoint],
        south: &[SolarEclipsePathPoint],
    ) -> SolarEclipseHorizonCurves {
        connect_limit(north, &mut self.curves.sunrise_a, &mut self.curves.sunset_a);
        connect_limit(south, &mut self.curves.sunrise_b, &mut self.curves.sunset_b);
        let SolarEclipseHorizonCurves {
            sunrise_a,
            sunrise_b,
            sunset_a,
            sunset_b,
        } = &mut self.curves;
        match (sunrise_a.first(), sunrise_b.first().copied()) {
            (None, Some(b)) => sunrise_a.push(b),
            (Some(&a), None) => sunrise_b.push(a),
            (Some(_), Some(b)) => {
                if sunrise_a.len() == 1 {
                    sunrise_a.insert(0, b);
                } else {
                    sunrise_a[0] = b;
                }
            }
            _ => {}
        }
        match (sunset_a.last().copied(), sunset_b.last()) {
            (None, Some(&b)) => sunset_a.push(b),
            (Some(a), None) => sunset_b.push(a),
            (Some(a), Some(_)) => sunset_b.push(a),
            _ => {}
        }
        self.curves
    }
}

fn connect_limit(
    limit: &[SolarEclipsePathPoint],
    sunrise: &mut Vec<SolarEclipsePathPoint>,
    sunset: &mut Vec<SolarEclipsePathPoint>,
) {
    if let (Some(&first), Some(&last)) = (limit.first(), limit.last()) {
        sunrise.push(first);
        sunset.insert(0, last);
    } else if sunset.is_empty() {
        sunset.extend(sunrise.last().copied());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn connector_only_branches_keep_map_order() {
        let jd = JulianDate::from_parts(2_460_409, 0.0).unwrap();
        let point = |second| SolarEclipsePathPoint {
            jd_tt: jd.add_seconds(second).unwrap(),
            jd_ut1: jd.add_seconds(second - 69.0).unwrap(),
            latitude_deg: 50.0,
            longitude_deg: -10.0,
        };
        let (n0, n1, s0, s1) = (point(2.0), point(7.0), point(1.0), point(8.0));
        let horizon = HorizonSweep::default().finish(&[n0, n1], &[s0, s1]);
        assert_eq!(horizon.sunrise_a, [s0, n0]);
        assert_eq!(horizon.sunrise_b, [s0]);
        assert_eq!(horizon.sunset_a, [n1]);
        assert_eq!(horizon.sunset_b, [s1, n1]);
    }
}
