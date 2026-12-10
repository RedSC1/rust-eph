//! Global contacts of the lunar shadow with an oblate Earth, using the
//! loaded SPK at each epoch. No observer or geographic path is needed.

use std::f64::consts::TAU;

use crate::apparent::direction;
use crate::event_root::{refine_root, require_interval, sample, Sample};
use crate::frames::{cross, dot};
use crate::{ApparentFrame, Ephemeris, Error, JulianDate, LunarPhase};

const SUN: i32 = 10;
const MOON: i32 = 301;
const EARTH_A_KM: f64 = 6_378.137;
const EARTH_AXIS_RATIO: f64 = 1.0 - 1.0 / 298.257_223_563;
// Almanac radius is defined with the reference 6378.1366 km, not the
// WGS84 radius used to normalize the intersection coordinates.
const MOON_RADIUS: f64 = 0.272_507_6 * 6_378.1366 / EARTH_A_KM;
const SUN_RADIUS: f64 = 695_700.0 / EARTH_A_KM;
const QUARTER_DAY_S: f64 = 21_600.0;
const CANDIDATE_PADDING_S: f64 = 2.0 * QUARTER_DAY_S;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SolarEclipseKind {
    Partial,
    Total,
    Annular,
    Hybrid,
}

/// Global contacts, on the same time scale as the search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseContacts {
    /// First intersection of the penumbra with Earth.
    pub p1: JulianDate,
    /// First intersection of the shadow axis with Earth, when central.
    pub c1: Option<JulianDate>,
    /// Last intersection of the shadow axis with Earth, when central.
    pub c4: Option<JulianDate>,
    /// Last intersection of the penumbra with Earth.
    pub p4: JulianDate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipse {
    pub kind: SolarEclipseKind,
    /// Closest approach of the shadow axis to the geocenter.
    pub maximum: JulianDate,
    pub contacts: SolarEclipseContacts,
}

type Vec3 = [f64; 3];

#[derive(Clone, Copy)]
enum Boundary {
    Penumbra,
    Axis,
    Core,
}

#[derive(Clone, Copy)]
struct Shadow {
    /// Unit vector from the Sun through the Moon.
    axis: Vec3,
    /// Axis point in the fundamental plane (through the geocenter).
    closest: Vec3,
    moon_axial: f64,
    penumbra_slope: f64,
    core_slope: f64,
}

fn scaled_to_unit_sphere([x, y, z]: Vec3) -> Vec3 {
    [x, y, z / EARTH_AXIS_RATIO]
}

/// Minimize the Earth ellipsoid's quadratic form along a straight line.
/// Return the signed clearance (positive outside), parameter of closest
/// approach, and squared length of the scaled line direction.
fn line_clearance(origin: Vec3, along: Vec3) -> (f64, f64, f64) {
    let o = scaled_to_unit_sphere(origin);
    let v = scaled_to_unit_sphere(along);
    let a = dot(v, v);
    let s = -dot(o, v) / a;
    let p = std::array::from_fn(|i| o[i] + s * v[i]);
    (dot(p, p) - 1.0, s, a)
}

impl Shadow {
    fn from_vectors(moon_km: Vec3, sun_km: Vec3) -> Result<Self, Error> {
        let moon = moon_km.map(|x| x / EARTH_A_KM);
        let difference = std::array::from_fn(|i| (moon_km[i] - sun_km[i]) / EARTH_A_KM);
        let (axis, separation) = direction(difference)?;
        let moon_axial = -dot(moon, axis);
        if !(moon_axial.is_finite() && moon_axial > 1.0) {
            return Err(Error::SolarEclipseDidNotConverge);
        }
        Ok(Self {
            axis,
            closest: std::array::from_fn(|i| moon[i] + moon_axial * axis[i]),
            moon_axial,
            penumbra_slope: (SUN_RADIUS + MOON_RADIUS) / separation,
            core_slope: -(SUN_RADIUS - MOON_RADIUS) / separation,
        })
    }

    fn distance2(self) -> f64 {
        dot(self.closest, self.closest)
    }

    fn radius(self, slope: f64, axial: f64) -> f64 {
        MOON_RADIUS + (self.moon_axial + axial) * slope
    }

    fn residual(self, boundary: Boundary) -> Result<f64, Error> {
        let slope = match boundary {
            Boundary::Axis => return Ok(line_clearance(self.closest, self.axis).0),
            Boundary::Penumbra => self.penumbra_slope,
            Boundary::Core => self.core_slope,
        };
        let pole = if self.axis[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let (x, _) = direction(cross(pole, self.axis))?;
        let y = cross(self.axis, x);
        let radius = self.radius(slope, 0.0);
        let clearance = |theta: f64| {
            let (sin, cos) = theta.sin_cos();
            let n: Vec3 = std::array::from_fn(|i| cos * x[i] + sin * y[i]);
            let origin = std::array::from_fn(|i| self.closest[i] + radius * n[i]);
            let along = std::array::from_fn(|i| self.axis[i] + slope * n[i]);
            let (value, axial, _) = line_clearance(origin, along);
            if axial > -self.moon_axial {
                value
            } else {
                f64::INFINITY
            }
        };
        // Locate the cone generator that comes closest to the ellipsoid,
        // then refine azimuth within its neighboring sectors.
        const SECTORS: u32 = 24;
        let step = TAU / f64::from(SECTORS);
        let mut best = f64::INFINITY;
        let mut angle = 0.0;
        for i in 0..SECTORS {
            let t = f64::from(i) * step;
            let value = clearance(t);
            if value < best {
                best = value;
                angle = t;
            }
        }
        if !best.is_finite() {
            return Err(Error::SolarEclipseDidNotConverge);
        }
        const GOLDEN: f64 = 0.618_033_988_749_894_9;
        let (mut lo, mut hi) = (angle - step, angle + step);
        let (mut l, mut r) = (hi - GOLDEN * (hi - lo), lo + GOLDEN * (hi - lo));
        let (mut fl, mut fr) = (clearance(l), clearance(r));
        for _ in 0..28 {
            if fl < fr {
                (hi, r, fr) = (r, l, fl);
                l = hi - GOLDEN * (hi - lo);
                fl = clearance(l);
            } else {
                (lo, l, fl) = (l, r, fr);
                r = lo + GOLDEN * (hi - lo);
                fr = clearance(r);
            }
        }
        Ok(best.min(fl).min(fr))
    }

    fn sunward_core_radius(self) -> f64 {
        let (clearance, s, a) = line_clearance(self.closest, self.axis);
        // At tangency use the repeated root; the returned contact epoch
        // itself can be just outside the ellipsoid by the root tolerance.
        let entry = s - ((-clearance).max(0.0) / a).sqrt();
        self.radius(self.core_slope, entry)
    }
}

fn greatest(
    new_moon: JulianDate,
    shadow_at: &mut dyn FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<JulianDate, Error> {
    let (day, fraction) = new_moon.parts();
    let anchor = JulianDate::from_parts(day, (fraction * 4.0).floor() / 4.0)?;
    let start = anchor.add_seconds(-QUARTER_DAY_S)?;
    let mut rate = |t: JulianDate| {
        let mut at = |dt| Ok::<_, Error>(shadow_at(t.add_seconds(dt)?)?.distance2());
        // Symmetric fourth-order derivative; normalization is irrelevant
        // when finding its zero.
        Ok(8.0 * (at(30.0)? - at(-30.0)?) - (at(60.0)? - at(-60.0)?))
    };
    let mut left = sample(start, &mut rate)?;
    for i in 1..=3 {
        let right = sample(start.add_seconds(f64::from(i) * QUARTER_DAY_S)?, &mut rate)?;
        if left.f == 0.0 && right.f > 0.0 {
            return Ok(left.t);
        }
        if left.f < 0.0 && right.f >= 0.0 {
            return refine_root(left, right, &mut rate);
        }
        left = right;
    }
    Err(Error::SolarEclipseDidNotConverge)
}

fn contact(
    peak: JulianDate,
    inside: f64,
    boundary: Boundary,
    direction: f64,
    shadow_at: &mut dyn FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<JulianDate, Error> {
    if inside == 0.0 {
        return Ok(peak);
    }
    if inside > 0.0 {
        return Err(Error::SolarEclipseDidNotConverge);
    }
    let mut evaluate = |tt| shadow_at(tt)?.residual(boundary);
    let mut inner = Sample { t: peak, f: inside };
    for hours in [0.5, 1.0, 2.0, 4.0, 8.0, 12.0] {
        let outer = sample(peak.add_seconds(direction * hours * 3600.0)?, &mut evaluate)?;
        if outer.f == 0.0 {
            return Ok(outer.t);
        }
        if outer.f > 0.0 {
            let (a, b) = if direction > 0.0 {
                (inner, outer)
            } else {
                (outer, inner)
            };
            return refine_root(a, b, &mut evaluate);
        }
        inner = outer;
    }
    Err(Error::SolarEclipseDidNotConverge)
}

impl Ephemeris {
    fn solar_shadow_at(&mut self, tt: JulianDate) -> Result<Shadow, Error> {
        // A true-of-date equator is needed for flattening. Longitude
        // (and so GAST) cancels for a rotationally symmetric ellipsoid.
        let frame = ApparentFrame::TrueEquatorOfDate;
        let moon = self.apparent_tt_in_frame(MOON, tt, frame)?.position_km;
        let sun = self.apparent_tt_in_frame(SUN, tt, frame)?.position_km;
        Shadow::from_vectors(moon, sun)
    }

    fn search_global_solar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        ut1: bool,
    ) -> Result<Option<SolarEclipse>, Error> {
        require_interval(start, end)?;
        let start_tt = if ut1 { self.ut1_to_tt(start)? } else { start };
        let end_tt = if ut1 { self.ut1_to_tt(end)? } else { end };
        let mut phase_start = start_tt.add_seconds(-CANDIDATE_PADDING_S)?;
        let phase_end = end_tt.add_seconds(CANDIDATE_PADDING_S)?;
        while let Some(new_moon) =
            self.search_lunar_phase_tt(phase_start, phase_end, LunarPhase::NewMoon)?
        {
            phase_start = new_moon;
            let mut shadow_at = |tt| self.solar_shadow_at(tt);
            let peak = greatest(new_moon, &mut shadow_at)?;
            let shadow = shadow_at(peak)?;
            let penumbra = shadow.residual(Boundary::Penumbra)?;
            if penumbra > 0.0 {
                continue;
            }
            let maximum = if ut1 { self.tt_to_ut1(peak)? } else { peak };
            if maximum <= start || maximum > end {
                continue;
            }
            let mut shadow_at = |tt| self.solar_shadow_at(tt);
            let axis = shadow.residual(Boundary::Axis)?;
            let (kind, c1, c4) = if axis <= 0.0 {
                let left = contact(peak, axis, Boundary::Axis, -1.0, &mut shadow_at)?;
                let right = contact(peak, axis, Boundary::Axis, 1.0, &mut shadow_at)?;
                // Check the signed umbra radius on the sunward Earth surface
                // at central ingress, greatest eclipse, and central egress.
                let radii = [
                    shadow_at(left)?.sunward_core_radius(),
                    shadow.sunward_core_radius(),
                    shadow_at(right)?.sunward_core_radius(),
                ];
                let kind = match (
                    radii.iter().any(|&r| r >= 0.0),
                    radii.iter().any(|&r| r < 0.0),
                ) {
                    (true, true) => SolarEclipseKind::Hybrid,
                    (true, false) => SolarEclipseKind::Total,
                    _ => SolarEclipseKind::Annular,
                };
                (kind, Some(left), Some(right))
            } else {
                let kind = if shadow.residual(Boundary::Core)? > 0.0 {
                    SolarEclipseKind::Partial
                } else if shadow.radius(shadow.core_slope, 0.0) >= 0.0 {
                    SolarEclipseKind::Total
                } else {
                    SolarEclipseKind::Annular
                };
                (kind, None, None)
            };
            let p1 = contact(peak, penumbra, Boundary::Penumbra, -1.0, &mut shadow_at)?;
            let p4 = contact(peak, penumbra, Boundary::Penumbra, 1.0, &mut shadow_at)?;
            let output = |t| if ut1 { self.tt_to_ut1(t) } else { Ok(t) };
            return Ok(Some(SolarEclipse {
                kind,
                maximum,
                contacts: SolarEclipseContacts {
                    p1: output(p1)?,
                    c1: c1.map(output).transpose()?,
                    c4: c4.map(output).transpose()?,
                    p4: output(p4)?,
                },
            }));
        }
        Ok(None)
    }

    /// First global solar eclipse with greatest eclipse in `(start, end]` (TT).
    ///
    /// Looks for new moons up to 12 hours outside this window. Contacts may
    /// fall outside the window. All required epochs must be covered by the
    /// loaded ephemeris; missing data is an error, not `None`.
    pub fn search_solar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, false)
    }

    /// Same global search as [Self::search_solar_eclipse_tt], with UT1
    /// input and output using the configured DE solution's ΔT.
    pub fn search_solar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<SolarEclipse>, Error> {
        self.search_global_solar_eclipse(start, end, true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oblate_limb_and_noncentral_cones() {
        let mut shadow = Shadow {
            axis: [1.0, 0.0, 0.0],
            closest: [0.0, 0.0, EARTH_AXIS_RATIO],
            moon_axial: 60.0,
            penumbra_slope: 0.0047,
            core_slope: -0.0045,
        };
        assert!(shadow.residual(Boundary::Axis).unwrap().abs() < 1e-14);
        shadow.closest[2] += 0.001;
        assert!(shadow.residual(Boundary::Axis).unwrap() > 0.0);
        assert!(shadow.residual(Boundary::Core).unwrap() < 0.0);
        shadow.closest[2] += 0.1;
        assert!(shadow.residual(Boundary::Core).unwrap() > 0.0);
        assert!(shadow.residual(Boundary::Penumbra).unwrap() < 0.0);
        shadow.closest[2] += 0.5;
        assert!(shadow.residual(Boundary::Penumbra).unwrap() > 0.0);
    }
}
