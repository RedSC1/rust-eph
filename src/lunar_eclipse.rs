//! Global lunar eclipses with Taiyin's default circular-limb shadow geometry.
//! Full moons are candidates; greatest eclipse and the contacts use real
//! apparent positions from the loaded SPK, not a substitute ephemeris.

use crate::event_root::{refine_root, require_interval, sample, Sample};
use crate::frames::dot;
use crate::{Ephemeris, Error, JulianDate, LunarPhase};

const SUN: i32 = 10;
const MOON: i32 = 301;
const EARTH_RADIUS_KM: f64 = 6378.137;
const SUN_RADIUS_KM: f64 = 695_700.0;
const MOON_RADIUS_KM: f64 = 0.2725076 * 6378.1366;
const SHADOW_ENLARGEMENT: f64 = 1.01;
const CONTACT_HALF_WINDOW_S: f64 = 6.0 * 3600.0;
const CONTACT_STEP_S: f64 = 30.0 * 60.0;
const STENCIL_S: f64 = 60.0;
const CANDIDATE_PADDING_S: f64 = 12.0 * 3600.0;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LunarEclipseKind {
    Penumbral,
    Partial,
    Total,
}

/// The times use the same scale as the search (TT or UT1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarEclipseContacts {
    /// Entry into the penumbra.
    pub p1: JulianDate,
    /// Entry into the umbra, if any.
    pub u1: Option<JulianDate>,
    /// Beginning of totality, if any.
    pub u2: Option<JulianDate>,
    /// End of totality, if any.
    pub u3: Option<JulianDate>,
    /// Complete exit from the umbra, if any.
    pub u4: Option<JulianDate>,
    /// Complete exit from the penumbra.
    pub p4: JulianDate,
}

/// A global event: no observer, visibility test or topographic limb correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarEclipse {
    pub kind: LunarEclipseKind,
    /// Closest approach of the Moon's center to the shadow axis, in the search scale.
    pub maximum: JulianDate,
    /// Penumbral magnitude at maximum, measured in lunar diameters.
    pub penumbral_magnitude: f64,
    /// Umbral magnitude at maximum, measured in lunar diameters.
    /// Negative for a purely penumbral eclipse.
    pub umbral_magnitude: f64,
    pub contacts: LunarEclipseContacts,
}

type Vec3 = [f64; 3];

#[derive(Clone, Copy)]
struct Shadow {
    distance2_km: f64,
    penumbra_km: f64,
    umbra_km: f64,
}

#[derive(Clone, Copy)]
enum Boundary {
    Penumbra,
    Umbra,
    Totality,
}

impl Shadow {
    fn from_apparent_vectors(moon: Vec3, sun: Vec3) -> Result<Self, Error> {
        // Orthogonal rotations preserve the projections and distances. ICRF
        // avoids evaluating a time-of-date rotation for the shadow itself.
        let (toward_sun, sun_distance) = crate::apparent::direction(sun)?;
        let axis = toward_sun.map(|v| -v);
        let axial_km = dot(moon, axis);
        if !(axial_km > 0.0 && axial_km.is_finite()) {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        let transverse = std::array::from_fn(|i| moon[i] - axial_km * axis[i]);
        let distance2_km = dot(transverse, transverse);
        let earth_shadow = EARTH_RADIUS_KM * SHADOW_ENLARGEMENT;
        let penumbra_km =
            earth_shadow + axial_km * (SUN_RADIUS_KM + EARTH_RADIUS_KM) / sun_distance;
        let umbra_km = earth_shadow - axial_km * (SUN_RADIUS_KM - EARTH_RADIUS_KM) / sun_distance;
        if !(distance2_km.is_finite() && penumbra_km.is_finite() && umbra_km.is_finite()) {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        Ok(Self {
            distance2_km,
            penumbra_km,
            umbra_km,
        })
    }

    fn radius(self, boundary: Boundary) -> f64 {
        match boundary {
            Boundary::Penumbra => self.penumbra_km + MOON_RADIUS_KM,
            Boundary::Umbra => self.umbra_km + MOON_RADIUS_KM,
            Boundary::Totality => self.umbra_km - MOON_RADIUS_KM,
        }
    }

    fn residual(self, boundary: Boundary) -> f64 {
        let radius = self.radius(boundary);
        self.distance2_km - radius * radius
    }

    fn kind(self) -> Option<LunarEclipseKind> {
        let within = |boundary| self.radius(boundary) >= 0.0 && self.residual(boundary) <= 0.0;
        if within(Boundary::Totality) {
            Some(LunarEclipseKind::Total)
        } else if self.umbra_km > 0.0 && within(Boundary::Umbra) {
            Some(LunarEclipseKind::Partial)
        } else if within(Boundary::Penumbra) {
            Some(LunarEclipseKind::Penumbral)
        } else {
            None
        }
    }

    fn magnitude(self, boundary: Boundary) -> f64 {
        (self.radius(boundary) - self.distance2_km.sqrt()) / (2.0 * MOON_RADIUS_KM)
    }
}

fn greatest_eclipse(
    full_moon: JulianDate,
    shadow_at: &mut dyn FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<JulianDate, Error> {
    // Bracket closest approach on a fixed split-TT mesh. The bracket does
    // not depend on bisection roundoff in the candidate full-moon search,
    // so requesting the next eclipse from a returned maximum is repeatable.
    let (day, fraction) = full_moon.parts();
    let anchor = JulianDate::from_parts(day, (fraction * 4.0).floor() / 4.0)?;
    let start = anchor.add_seconds(-CONTACT_HALF_WINDOW_S)?;
    let mut rate = |tt: JulianDate| {
        let a = shadow_at(tt.add_seconds(-STENCIL_S)?)?.distance2_km;
        let b = shadow_at(tt.add_seconds(STENCIL_S)?)?.distance2_km;
        Ok(b - a)
    };
    let mut left = sample(start, &mut rate)?;
    for i in 1..=3 {
        let next = start.add_seconds(f64::from(i) * CONTACT_HALF_WINDOW_S)?;
        let right = sample(next, &mut rate)?;
        if left.f == 0.0 && right.f > 0.0 {
            return Ok(left.t);
        }
        if left.f < 0.0 && right.f >= 0.0 {
            return refine_root(left, right, &mut rate);
        }
        left = right;
    }
    Err(Error::LunarEclipseDidNotConverge)
}

fn shadow_contact(
    maximum: JulianDate,
    at_maximum: Shadow,
    boundary: Boundary,
    later: bool,
    shadow_at: &mut dyn FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<JulianDate, Error> {
    let value = at_maximum.residual(boundary);
    if value == 0.0 {
        // An exactly tangent circular limb has coincident contacts.
        return Ok(maximum);
    }
    if value > 0.0 {
        return Err(Error::LunarEclipseDidNotConverge);
    }
    let direction = if later { 1.0 } else { -1.0 };
    let mut evaluate = |tt| Ok(shadow_at(tt)?.residual(boundary));
    let mut inner = Sample {
        t: maximum,
        f: value,
    };
    for i in 1..=12 {
        let t = maximum.add_seconds(direction * f64::from(i) * CONTACT_STEP_S)?;
        let outer = sample(t, &mut evaluate)?;
        if outer.f == 0.0 {
            return Ok(outer.t);
        }
        if outer.f > 0.0 {
            let (a, b) = if later {
                (inner, outer)
            } else {
                (outer, inner)
            };
            return refine_root(a, b, &mut evaluate);
        }
        inner = outer;
    }
    Err(Error::LunarEclipseDidNotConverge)
}

#[derive(Clone, Copy)]
enum Scale {
    Tt,
    Ut1,
}

impl Scale {
    fn to_tt(self, eph: &Ephemeris, date: JulianDate) -> Result<JulianDate, Error> {
        match self {
            Self::Tt => Ok(date),
            Self::Ut1 => eph.ut1_to_tt(date),
        }
    }

    fn output_date(self, eph: &Ephemeris, tt: JulianDate) -> Result<JulianDate, Error> {
        match self {
            Self::Tt => Ok(tt),
            Self::Ut1 => eph.tt_to_ut1(tt),
        }
    }
}

impl Ephemeris {
    fn lunar_shadow_at(&mut self, tt: JulianDate) -> Result<Shadow, Error> {
        let moon = self.apparent_tt(MOON, tt)?.position_km;
        let sun = self.apparent_tt(SUN, tt)?.position_km;
        Shadow::from_apparent_vectors(moon, sun)
    }

    fn search_global_lunar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
    ) -> Result<Option<LunarEclipse>, Error> {
        require_interval(start, end)?;
        let start_tt = scale.to_tt(self, start)?;
        let end_tt = scale.to_tt(self, end)?;
        let mut phase_start = start_tt.add_seconds(-CANDIDATE_PADDING_S)?;
        let phase_end = end_tt.add_seconds(CANDIDATE_PADDING_S)?;
        while let Some(full_moon) =
            self.search_lunar_phase_tt(phase_start, phase_end, LunarPhase::FullMoon)?
        {
            phase_start = full_moon;
            let peak_tt = greatest_eclipse(full_moon, &mut |tt| self.lunar_shadow_at(tt))?;
            let shadow = self.lunar_shadow_at(peak_tt)?;
            let Some(kind) = shadow.kind() else { continue };
            let maximum = scale.output_date(self, peak_tt)?;
            // Check the caller's scale directly, even for a window whose
            // start is a previously returned UT1 maximum.
            if maximum <= start || maximum > end {
                continue;
            }
            let mut contact = |boundary, later| {
                let tt = shadow_contact(peak_tt, shadow, boundary, later, &mut |tt| {
                    self.lunar_shadow_at(tt)
                })?;
                scale.output_date(self, tt)
            };
            let p1 = contact(Boundary::Penumbra, false)?;
            let p4 = contact(Boundary::Penumbra, true)?;
            let (u1, u4) = if kind != LunarEclipseKind::Penumbral {
                (
                    Some(contact(Boundary::Umbra, false)?),
                    Some(contact(Boundary::Umbra, true)?),
                )
            } else {
                (None, None)
            };
            let (u2, u3) = if kind == LunarEclipseKind::Total {
                (
                    Some(contact(Boundary::Totality, false)?),
                    Some(contact(Boundary::Totality, true)?),
                )
            } else {
                (None, None)
            };
            return Ok(Some(LunarEclipse {
                kind,
                maximum,
                penumbral_magnitude: shadow.magnitude(Boundary::Penumbra),
                umbral_magnitude: shadow.magnitude(Boundary::Umbra),
                contacts: LunarEclipseContacts {
                    p1,
                    u1,
                    u2,
                    u3,
                    u4,
                    p4,
                },
            }));
        }
        Ok(None)
    }

    /// First global lunar eclipse with maximum in `(start, end]` (TT).
    ///
    /// The search looks for full moons up to 12 hours outside the requested
    /// range, then refines the closest approach to the shadow axis. Contacts
    /// need not lie inside the requested range. All required reception and
    /// emission epochs must be covered by the loaded ephemeris. Evaluation
    /// errors are returned; `None` is reserved for a search without an event.
    pub fn search_lunar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(start, end, Scale::Tt)
    }

    /// Same global search as [Self::search_lunar_eclipse_tt], with UT1 input
    /// and output. Each reported time uses the selected DE solution's ΔT.
    pub fn search_lunar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(start, end, Scale::Ut1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_shadow_geometry_classifies_all_three_kinds_and_a_miss() {
        let sun = [149_597_870.7, 0.0, 0.0];
        for (y, expected) in [
            (0.0, Some(LunarEclipseKind::Total)),
            (5_000.0, Some(LunarEclipseKind::Partial)),
            (7_500.0, Some(LunarEclipseKind::Penumbral)),
            (11_000.0, None),
        ] {
            let s = Shadow::from_apparent_vectors([-384_400.0, y, 0.0], sun).unwrap();
            assert_eq!(s.kind(), expected);
        }
    }

    #[test]
    fn full_moon_mesh_changes_do_not_move_the_same_maximum() {
        let zero = JulianDate::from_parts(2_451_545, 0.28).unwrap();
        let mut eval = |t: JulianDate| {
            Ok(Shadow {
                distance2_km: (t.seconds_since(zero) + 1300.0).powi(2),
                penumbra_km: 2_000.0,
                umbra_km: 1_000.0,
            })
        };
        // The two candidate seeds fall on different six-hour mesh cells.
        let a = greatest_eclipse(zero.add_seconds(-4_000.0).unwrap(), &mut eval).unwrap();
        let b = greatest_eclipse(zero, &mut eval).unwrap();
        assert_eq!(a, b);
        assert!((b.seconds_since(zero) + 1300.0).abs() < 5e-5);
    }

    #[test]
    fn moving_penumbra_contacts_match_an_analytic_track() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let speed = 2.0;
        let growth = 0.005;
        let mut moving = |t: JulianDate| {
            let dt = t.seconds_since(maximum);
            Ok(Shadow {
                distance2_km: (dt * speed).powi(2),
                penumbra_km: 1_000.0 + growth * dt,
                umbra_km: 0.0,
            })
        };
        let center = moving(maximum).unwrap();
        let radius = center.radius(Boundary::Penumbra);
        for (later, expected) in [
            (false, -radius / (speed + growth)),
            (true, radius / (speed - growth)),
        ] {
            let actual =
                shadow_contact(maximum, center, Boundary::Penumbra, later, &mut moving).unwrap();
            assert!((actual.seconds_since(maximum) - expected).abs() < 5e-5);
        }
    }

    #[test]
    fn propagates_failed_contact_samples() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let at_maximum = Shadow {
            distance2_km: 0.0,
            penumbra_km: 6_000.0,
            umbra_km: 5_000.0,
        };
        assert!(matches!(
            shadow_contact(maximum, at_maximum, Boundary::Penumbra, true, &mut |_| {
                Err(Error::OutOfCoverage(MOON))
            }),
            Err(Error::OutOfCoverage(MOON))
        ));
    }
}
