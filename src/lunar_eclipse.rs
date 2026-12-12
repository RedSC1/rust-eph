//! Global lunar eclipses with Taiyin's default circular-limb shadow geometry.
//! Meeus selects candidates; Taiyin's greatest-eclipse refinement and
//! five-point cubic contact elements use the explicitly loaded ephemeris.

mod global;
mod local;
pub use local::{LocalLunarEclipse, LocalLunarEclipseContact, LocalLunarEclipseContacts};

use std::ops::ControlFlow;

use crate::apparent::AU_KM;
use crate::event_root::require_interval;
#[cfg(test)]
use crate::event_root::{refine_root, sample, Sample};
use crate::frames::dot;
use crate::{Ephemeris, Error, JulianDate, MOON_MEAN_RADIUS_KM as MOON_RADIUS_KM};

const MOON: i32 = 301;
const EARTH_RADIUS_KM: f64 = 6378.137;
const SUN_RADIUS_KM: f64 = 695_700.0;
const SHADOW_ENLARGEMENT: f64 = 1.01;
#[cfg(test)]
const CONTACT_STEP_S: f64 = 30.0 * 60.0;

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
    transverse_km: Vec3,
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
    fn from_apparent_au(moon_au: Vec3, sun_au: Vec3) -> Result<Self, Error> {
        let moon_distance_au = dot(moon_au, moon_au).sqrt();
        let sun_distance_au = dot(sun_au, sun_au).sqrt();
        if !(moon_distance_au > 0.0
            && moon_distance_au.is_finite()
            && sun_distance_au > 0.0
            && sun_distance_au.is_finite())
        {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        let axis = sun_au.map(|x| x * (-1.0 / sun_distance_au));
        let moon = moon_au.map(|x| x * AU_KM);
        let axial_km = dot(moon, axis);
        let transverse_km = std::array::from_fn(|i| moon[i] - axis[i] * axial_km);
        if !(axial_km > 0.0 && dot(transverse_km, transverse_km).sqrt().is_finite()) {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        let sun_distance_km = sun_distance_au * AU_KM;
        let earth_shadow = EARTH_RADIUS_KM * SHADOW_ENLARGEMENT;
        let penumbra_km =
            earth_shadow + axial_km * ((SUN_RADIUS_KM + EARTH_RADIUS_KM) / sun_distance_km);
        let umbra_km =
            earth_shadow - axial_km * ((SUN_RADIUS_KM - EARTH_RADIUS_KM) / sun_distance_km);
        if !(penumbra_km.is_finite() && umbra_km.is_finite()) {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        Ok(Self {
            transverse_km,
            penumbra_km,
            umbra_km,
        })
    }

    fn distance2(self) -> f64 {
        dot(self.transverse_km, self.transverse_km)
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
        self.distance2() - radius * radius
    }

    fn kind(self) -> Option<LunarEclipseKind> {
        let distance = self.distance2().sqrt();
        if self.umbra_km > 0.0 && distance <= self.radius(Boundary::Totality) {
            Some(LunarEclipseKind::Total)
        } else if self.umbra_km > 0.0 && distance <= self.radius(Boundary::Umbra) {
            Some(LunarEclipseKind::Partial)
        } else if distance <= self.radius(Boundary::Penumbra) {
            Some(LunarEclipseKind::Penumbral)
        } else {
            None
        }
    }

    fn magnitude(self, boundary: Boundary) -> f64 {
        (self.radius(boundary) - self.distance2().sqrt()) / (2.0 * MOON_RADIUS_KM)
    }
}

#[cfg(test)]
fn direct_shadow_contact(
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

#[derive(Clone, Copy)]
struct SearchWindow {
    start: JulianDate,
    end: JulianDate,
    include_start: bool,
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
        let [moon, sun] = self.lunar_shadow_apparent_pair_au(tt)?;
        Shadow::from_apparent_au(moon, sun)
    }

    fn solve_lunar_seed(
        &mut self,
        seed: JulianDate,
        scale: Scale,
        window: Option<SearchWindow>,
    ) -> Result<Option<LunarEclipse>, Error> {
        let (peak_tt, shadow) =
            global::refine_lunar_greatest(seed, &mut |tt| self.lunar_shadow_at(tt))?;
        let Some(kind) = shadow.kind() else {
            return Ok(None);
        };
        let contacts = global::solve_contacts(peak_tt, kind, &mut |tt| self.lunar_shadow_at(tt))?;
        let output = |tt| scale.output_date(self, tt);
        let maximum = output(peak_tt)?;
        // Compare in the caller's scale, not against the approximate seed or
        // the TT round trip of a previously returned UT1 maximum.
        if window.is_some_and(|w| {
            maximum < w.start || (!w.include_start && maximum == w.start) || maximum > w.end
        }) {
            return Ok(None);
        }
        Ok(Some(LunarEclipse {
            kind,
            maximum,
            penumbral_magnitude: shadow.magnitude(Boundary::Penumbra),
            umbral_magnitude: shadow.magnitude(Boundary::Umbra),
            contacts: LunarEclipseContacts {
                p1: output(contacts.p1)?,
                u1: contacts.u1.map(output).transpose()?,
                u2: contacts.u2.map(output).transpose()?,
                u3: contacts.u3.map(output).transpose()?,
                u4: contacts.u4.map(output).transpose()?,
                p4: output(contacts.p4)?,
            },
        }))
    }

    fn visit_global_lunar_eclipses<T>(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
        include_start: bool,
        mut visit: impl FnMut(LunarEclipse) -> ControlFlow<T>,
    ) -> Result<Option<T>, Error> {
        require_interval(start, end)?;
        let window = SearchWindow {
            start,
            end,
            include_start,
        };
        let start_tt = scale.to_tt(self, start)?;
        let end_tt = scale.to_tt(self, end)?;
        // Taiyin's bounded-range candidate window.
        let lower = global::shift_days(start_tt, -1.0)?;
        let upper = global::shift_days(end_tt, 1.0)?;
        for k in global::meeus_k_for_jd(start_tt)..=global::meeus_k_for_jd(end_tt) + 1 {
            if !global::meeus_filter_passes(k) {
                continue;
            }
            let seed = global::meeus_max_jd(k)?;
            if seed < lower {
                continue;
            }
            if seed > upper {
                break;
            }
            if let Some(event) = self.solve_lunar_seed(seed, scale, Some(window))? {
                if let ControlFlow::Break(value) = visit(event) {
                    return Ok(Some(value));
                }
            }
        }
        Ok(None)
    }

    fn search_global_lunar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.visit_global_lunar_eclipses(start, end, scale, false, ControlFlow::Break)
    }

    fn collect_global_lunar_eclipses(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
    ) -> Result<Vec<LunarEclipse>, Error> {
        let mut events = Vec::new();
        self.visit_global_lunar_eclipses(start, end, scale, true, |event| {
            events.push(event);
            ControlFlow::<()>::Continue(())
        })?;
        Ok(events)
    }

    /// First global lunar eclipse with maximum in `(start, end]` (TT).
    ///
    /// Meeus filters and seeds the candidates. Closest approach is refined
    /// on the ephemeris, then five samples in the true ecliptic of date fit
    /// cubic contact elements. Contacts need not lie inside the search
    /// range. All required reception and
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

    /// All global lunar eclipses with maximum in `[start, end]` (TT),
    /// earliest first. This includes the start and does not clip contacts.
    pub fn search_lunar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Tt)
    }

    /// As [`Self::search_lunar_eclipses_tt`], with input and output in UT1.
    pub fn search_lunar_eclipses_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Ut1)
    }

    fn solve_lunar_eclipse_near(
        &mut self,
        near: JulianDate,
        scale: Scale,
    ) -> Result<Option<LunarEclipse>, Error> {
        let k = global::meeus_k_for_jd(scale.to_tt(self, near)?);
        if !global::meeus_filter_passes(k) {
            return Ok(None);
        }
        self.solve_lunar_seed(global::meeus_max_jd(k)?, scale, None)
    }

    /// Solve the global lunar eclipse for the Meeus lunation selected by
    /// `near`, a TT instant close to the expected eclipse. This neither
    /// searches subsequent lunations nor clips contacts to a search window.
    pub fn solve_lunar_eclipse_at_tt(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Tt)
    }

    /// As [`Self::solve_lunar_eclipse_at_tt`], with input and output in UT1.
    pub fn solve_lunar_eclipse_at_ut1(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Ut1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_shadow_geometry_classifies_all_three_kinds_and_a_miss() {
        let sun = [1.0, 0.0, 0.0];
        for (y, expected) in [
            (0.0, Some(LunarEclipseKind::Total)),
            (5_000.0, Some(LunarEclipseKind::Partial)),
            (7_500.0, Some(LunarEclipseKind::Penumbral)),
            (11_000.0, None),
        ] {
            let s = Shadow::from_apparent_au([-384_400.0 / AU_KM, y / AU_KM, 0.0], sun).unwrap();
            assert_eq!(s.kind(), expected);
        }
    }

    #[test]
    fn greatest_refinement_recovers_the_analytic_minimum() {
        let zero = JulianDate::from_parts(2_451_545, 0.28).unwrap();
        let mut eval = |t: JulianDate| {
            Ok(Shadow {
                transverse_km: [t.seconds_since(zero) + 1300.0, 20.0, 0.0],
                penumbra_km: 2_000.0,
                umbra_km: 1_000.0,
            })
        };
        for seed in [zero.add_seconds(-4_000.0).unwrap(), zero] {
            let (peak, _) = global::refine_lunar_greatest(seed, &mut eval).unwrap();
            assert!((peak.seconds_since(zero) + 1300.0).abs() < 5e-5);
        }
    }

    #[test]
    fn moving_penumbra_contacts_match_an_analytic_track() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let speed = 2.0;
        let growth = 0.005;
        let mut moving = |t: JulianDate| {
            let dt = t.seconds_since(maximum);
            Ok(Shadow {
                transverse_km: [dt * speed, 0.0, 0.0],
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
                direct_shadow_contact(maximum, center, Boundary::Penumbra, later, &mut moving)
                    .unwrap();
            assert!((actual.seconds_since(maximum) - expected).abs() < 5e-5);
        }
    }

    #[test]
    fn propagates_failed_contact_samples() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let at_maximum = Shadow {
            transverse_km: [0.0; 3],
            penumbra_km: 6_000.0,
            umbra_km: 5_000.0,
        };
        assert!(matches!(
            direct_shadow_contact(maximum, at_maximum, Boundary::Penumbra, true, &mut |_| {
                Err(Error::OutOfCoverage(MOON))
            }),
            Err(Error::OutOfCoverage(MOON))
        ));
    }
}
