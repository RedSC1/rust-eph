//! Global lunar eclipses with Taiyin's shadow geometry.
//! Meeus selects candidates; Taiyin's greatest-eclipse refinement and
//! five-point cubic contact elements use the explicitly loaded ephemeris.

mod global;
mod local;
mod track;
#[cfg(test)]
mod trial_tests;
pub use local::{LocalLunarEclipse, LocalLunarEclipseContact, LocalLunarEclipseContacts};

use std::ops::ControlFlow;

use crate::apparent::{AU_KM, ECLIPSE_TARGETS};
use crate::eclipse_search::{EclipseModels, EclipseWindow};
use crate::event_root::require_interval;
#[cfg(test)]
use crate::event_root::{refine_root, sample, Sample};
use crate::frames::dot;
use crate::lunar_limb::{remove_parallel, view_in_rotated_frame};
use crate::{
    ApparentCorrections, ApparentFrame, EclipseSearchDirection, Ephemeris, Error, JulianDate,
    LunarLimbModel, MOON_MEAN_RADIUS_KM as MOON_RADIUS_KM,
};

const MOON: i32 = 301;
const EARTH_RADIUS_KM: f64 = 6378.137;
const SUN_RADIUS_KM: f64 = 695_700.0;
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

/// A global event, independent of observer and local visibility.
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
    pub geometry: LunarEclipseGeometry,
}

/// Global angular shadow geometry at greatest eclipse.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LunarEclipseGeometry {
    pub axis_distance_rad: f64,
    pub umbra_radius_rad: f64,
    pub penumbra_radius_rad: f64,
    /// The reference circular radius, not a directional TLL1 limb radius.
    pub moon_radius_rad: f64,
}

type Vec3 = [f64; 3];

#[derive(Clone, Copy)]
struct Shadow {
    transverse_km: Vec3,
    penumbra_km: f64,
    umbra_km: f64,
    moon_toward_km: f64,
    moon_away_km: f64,
    reference_moon_km: f64,
    axial_km: f64,
    moon_distance_km: f64,
}

impl Default for Shadow {
    fn default() -> Self {
        Self {
            transverse_km: [0.0; 3],
            penumbra_km: 0.0,
            umbra_km: 0.0,
            moon_toward_km: MOON_RADIUS_KM,
            moon_away_km: MOON_RADIUS_KM,
            reference_moon_km: MOON_RADIUS_KM,
            axial_km: 0.0,
            moon_distance_km: 0.0,
        }
    }
}

#[derive(Clone, Copy)]
enum Boundary {
    Penumbra,
    Umbra,
    Totality,
}

impl Shadow {
    fn from_apparent_au(
        moon_au: Vec3,
        sun_au: Vec3,
        models: EclipseModels<'_>,
    ) -> Result<Self, Error> {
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
        let (earth, sun, parallax) = models.shadow.scales();
        let earth_shadow = EARTH_RADIUS_KM * earth;
        let sun = SUN_RADIUS_KM * sun;
        let parallax = EARTH_RADIUS_KM * parallax;
        let penumbra_km = earth_shadow + axial_km * ((sun + parallax) / sun_distance_km);
        let umbra_km = earth_shadow - axial_km * ((sun - parallax) / sun_distance_km);
        if !(penumbra_km.is_finite() && umbra_km.is_finite()) {
            return Err(Error::LunarEclipseDidNotConverge);
        }
        Ok(Self {
            transverse_km,
            penumbra_km,
            umbra_km,
            moon_toward_km: models.moon_radius.km(),
            moon_away_km: models.moon_radius.km(),
            reference_moon_km: models.moon_radius.km(),
            axial_km,
            moon_distance_km: moon_distance_au * AU_KM,
        })
    }

    fn event_geometry(self) -> LunarEclipseGeometry {
        LunarEclipseGeometry {
            axis_distance_rad: self.distance2().sqrt().atan2(self.axial_km),
            umbra_radius_rad: self.umbra_km.atan2(self.moon_distance_km),
            penumbra_radius_rad: self.penumbra_km.atan2(self.moon_distance_km),
            moon_radius_rad: self.reference_moon_km.atan2(self.moon_distance_km),
        }
    }

    fn distance2(self) -> f64 {
        dot(self.transverse_km, self.transverse_km)
    }

    fn radius(self, boundary: Boundary) -> f64 {
        match boundary {
            Boundary::Penumbra => self.penumbra_km + self.moon_toward_km,
            Boundary::Umbra => self.umbra_km + self.moon_toward_km,
            Boundary::Totality => self.umbra_km - self.moon_away_km,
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
        // TLL1 uses directional radii for contacts, not reported magnitudes.
        let shadow_radius = match boundary {
            Boundary::Penumbra => self.penumbra_km,
            Boundary::Umbra | Boundary::Totality => self.umbra_km,
        };
        let moon = self.reference_moon_km;
        (shadow_radius + moon - self.distance2().sqrt()) / (2.0 * moon)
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
    fn lunar_shadow_at(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
        track: Option<&track::LunarApparentTrack>,
    ) -> Result<Shadow, Error> {
        let [moon, sun] = match (models.corrections, track.and_then(|fit| fit.at(tt))) {
            (Some(corrections), _) => self
                .eclipse_corrected(
                    tt,
                    ApparentFrame::TrueEclipticOfDate,
                    ECLIPSE_TARGETS,
                    None,
                    corrections,
                )?
                .map(|p| p.map(|x| x / AU_KM)),
            (None, Some(pair)) => pair,
            (None, None) => self.lunar_shadow_apparent_pair_au(tt)?,
        };
        let mut shadow = Shadow::from_apparent_au(moon, sun, models)?;
        if let Some(limb) = models.limb {
            let moon_unit = moon.map(|x| x * (1.0 / dot(moon, moon).sqrt()));
            let shadow_axis = sun.map(|x| x * (-1.0 / dot(sun, sun).sqrt()));
            let toward = remove_parallel(shadow_axis, moon_unit);
            let norm = dot(toward, toward).sqrt();
            // No preferred limb angle at exact alignment; same convention as Taiyin.
            if norm > 0.0 {
                let toward = toward.map(|x| x * (1.0 / norm));
                let to_body = self.lunar_limb_to_body_at(tt, ApparentFrame::TrueEclipticOfDate)?;
                let moon_to_observer = moon.map(|x| -x);
                let radius = |direction| {
                    Ok::<_, Error>(
                        limb.radius_m(view_in_rotated_frame(
                            to_body,
                            moon_to_observer,
                            direction,
                        )?)? / 1000.0,
                    )
                };
                shadow.moon_toward_km = radius(toward)?;
                shadow.moon_away_km = radius(toward.map(|x| -x))?;
            }
        }
        Ok(shadow)
    }

    fn solve_lunar_seed(
        &mut self,
        seed: JulianDate,
        scale: Scale,
        window: Option<EclipseWindow>,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
        use_track: bool,
    ) -> Result<Option<LunarEclipse>, Error> {
        // This Rust solver always returns contacts. As in the prototype,
        // missing fit samples leave the ordinary apparent-place path in use.
        let track = if use_track
            && models.limb.is_none()
            && models.corrections.is_none()
            && self.can_fit_eclipse_track()
        {
            track::LunarApparentTrack::fit(seed, |tt| self.lunar_shadow_apparent_pair_au(tt)).ok()
        } else {
            None
        };
        let mut at = |tt| self.lunar_shadow_at(tt, models, track.as_ref());
        let (peak_tt, shadow) = global::refine_lunar_greatest(seed, &mut at)?;
        let Some(kind) = shadow.kind() else {
            return Ok(None);
        };
        if !kinds.is_empty() && !kinds.contains(&kind) {
            return Ok(None);
        }
        let contacts = global::solve_contacts(peak_tt, kind, models.limb.is_some(), &mut at)?;
        let output = |tt| scale.output_date(self, tt);
        let maximum = output(peak_tt)?;
        // Compare in the caller's scale, not against the approximate seed or
        // the TT round trip of a previously returned UT1 maximum.
        if window.is_some_and(|w| !w.contains(maximum)) {
            return Ok(None);
        }
        Ok(Some(LunarEclipse {
            kind,
            maximum,
            penumbral_magnitude: shadow.magnitude(Boundary::Penumbra),
            umbral_magnitude: shadow.magnitude(Boundary::Umbra),
            geometry: shadow.event_geometry(),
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
        window: EclipseWindow,
        scale: Scale,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
        use_track: bool,
        mut visit: impl FnMut(LunarEclipse) -> ControlFlow<T>,
    ) -> Result<Option<T>, Error> {
        require_interval(window.start, window.end)?;
        let start_tt = scale.to_tt(self, window.start)?;
        let end_tt = scale.to_tt(self, window.end)?;
        // Taiyin's bounded-range candidate window.
        let lower = global::shift_days(start_tt, -1.0)?;
        let upper = global::shift_days(end_tt, 1.0)?;
        for k in direction
            .lunations(global::meeus_k_for_jd(start_tt)..=global::meeus_k_for_jd(end_tt) + 1)
        {
            if !global::meeus_filter_passes(k) {
                continue;
            }
            let seed = global::meeus_max_jd(k)?;
            if seed < lower {
                if direction == EclipseSearchDirection::Previous {
                    break;
                }
                continue;
            }
            if seed > upper {
                if direction == EclipseSearchDirection::Next {
                    break;
                }
                continue;
            }
            if let Some(event) =
                self.solve_lunar_seed(seed, scale, Some(window), kinds, models, use_track)?
            {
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
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse_using(start, end, scale, direction, kinds, models, true)
    }

    #[allow(clippy::too_many_arguments)]
    fn search_global_lunar_eclipse_using(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
        use_track: bool,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.visit_global_lunar_eclipses(
            EclipseWindow::for_direction(start, end, direction),
            scale,
            direction,
            kinds,
            models,
            use_track,
            ControlFlow::Break,
        )
    }

    fn collect_global_lunar_eclipses(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: Scale,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Vec<LunarEclipse>, Error> {
        let mut events = Vec::new();
        self.visit_global_lunar_eclipses(
            EclipseWindow::inclusive(start, end),
            scale,
            EclipseSearchDirection::Next,
            kinds,
            models,
            true,
            |event| {
                events.push(event);
                ControlFlow::<()>::Continue(())
            },
        )?;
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
        self.search_lunar_eclipse_tt_with_filter(start, end, EclipseSearchDirection::Next, &[])
    }

    /// Same global search as [Self::search_lunar_eclipse_tt], with UT1 input
    /// and output. Each reported time uses the selected DE solution's ΔT.
    pub fn search_lunar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_lunar_eclipse_ut1_with_filter(start, end, EclipseSearchDirection::Next, &[])
    }

    /// Find the first or last global lunar eclipse of one of the given kinds.
    /// An empty slice accepts all kinds. Supply `start < end` in both
    /// directions. `Next` uses `(start, end]`; `Previous` uses `[start, end)`.
    pub fn search_lunar_eclipse_tt_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Tt,
            direction,
            kinds,
            EclipseModels::default(),
        )
    }

    /// As [`Self::search_lunar_eclipse_tt_with_filter`], with UT1 input and output.
    pub fn search_lunar_eclipse_ut1_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Ut1,
            direction,
            kinds,
            EclipseModels::default(),
        )
    }

    /// Global TT search with explicit deflectors and optional Shapiro delay.
    /// The same corrections are evaluated at every physical sample used by
    /// the greatest-eclipse refinement and the existing contact fit.
    pub fn search_lunar_eclipse_tt_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Tt,
            direction,
            kinds,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::search_lunar_eclipse_tt_with_corrections`], with UT1 times.
    pub fn search_lunar_eclipse_ut1_with_corrections(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Ut1,
            direction,
            kinds,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::search_lunar_eclipse_tt_with_filter`], using TLL1 for
    /// classification and contact times. Missing model coverage or failed
    /// contact refinement is an error, not a circular-limb retry.
    pub fn search_lunar_eclipse_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        limb: &LunarLimbModel,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Tt,
            direction,
            kinds,
            EclipseModels::with_limb(limb),
        )
    }

    /// As [`Self::search_lunar_eclipse_tt_with_limb`], with UT1 input and output.
    pub fn search_lunar_eclipse_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        limb: &LunarLimbModel,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(
            start,
            end,
            Scale::Ut1,
            direction,
            kinds,
            EclipseModels::with_limb(limb),
        )
    }

    /// All global lunar eclipses with maximum in `[start, end]` (TT),
    /// earliest first. This includes the start and does not clip contacts.
    pub fn search_lunar_eclipses_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.search_lunar_eclipses_tt_with_filter(start, end, &[])
    }

    /// As [`Self::search_lunar_eclipses_tt`], with input and output in UT1.
    pub fn search_lunar_eclipses_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.search_lunar_eclipses_ut1_with_filter(start, end, &[])
    }

    /// All matching global lunar eclipses in `[start, end]` (TT), earliest
    /// first. An empty kind slice accepts all kinds.
    pub fn search_lunar_eclipses_tt_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Tt, kinds, EclipseModels::default())
    }

    /// As [`Self::search_lunar_eclipses_tt_with_filter`], with UT1 input and output.
    pub fn search_lunar_eclipses_ut1_with_filter(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Ut1, kinds, EclipseModels::default())
    }

    /// As [`Self::search_lunar_eclipses_tt_with_filter`], with TLL1
    /// classification and contacts. Includes both endpoints; a model error
    /// aborts the scan.
    pub fn search_lunar_eclipses_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
        limb: &LunarLimbModel,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(
            start,
            end,
            Scale::Tt,
            kinds,
            EclipseModels::with_limb(limb),
        )
    }

    /// As [`Self::search_lunar_eclipses_tt_with_limb`], with UT1 input and output.
    pub fn search_lunar_eclipses_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
        limb: &LunarLimbModel,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(
            start,
            end,
            Scale::Ut1,
            kinds,
            EclipseModels::with_limb(limb),
        )
    }

    /// Search with independently selected lunar limb and apparent optics (TT).
    pub fn search_lunar_eclipse_tt_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(start, end, Scale::Tt, direction, kinds, models)
    }

    /// List all eclipses in the inclusive interval with the selected models (TT).
    pub fn search_lunar_eclipses_tt_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Tt, kinds, models)
    }

    /// Solve one lunation with the selected models (TT).
    pub fn solve_lunar_eclipse_at_tt_with_models(
        &mut self,
        near: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Tt, models)
    }

    /// Search with independently selected lunar limb and apparent optics (UT1).
    pub fn search_lunar_eclipse_ut1_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.search_global_lunar_eclipse(start, end, Scale::Ut1, direction, kinds, models)
    }

    /// List all eclipses in the inclusive interval with the selected models (UT1).
    pub fn search_lunar_eclipses_ut1_with_models(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        kinds: &[LunarEclipseKind],
        models: EclipseModels<'_>,
    ) -> Result<Vec<LunarEclipse>, Error> {
        self.collect_global_lunar_eclipses(start, end, Scale::Ut1, kinds, models)
    }

    /// Solve one lunation with the selected models (UT1).
    pub fn solve_lunar_eclipse_at_ut1_with_models(
        &mut self,
        near: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Ut1, models)
    }

    fn solve_lunar_eclipse_near(
        &mut self,
        near: JulianDate,
        scale: Scale,
        models: EclipseModels<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        let k = global::meeus_k_for_jd(scale.to_tt(self, near)?);
        if !global::meeus_filter_passes(k) {
            return Ok(None);
        }
        self.solve_lunar_seed(global::meeus_max_jd(k)?, scale, None, &[], models, true)
    }

    /// Solve the global lunar eclipse for the Meeus lunation selected by
    /// `near`, a TT instant close to the expected eclipse. This neither
    /// searches subsequent lunations nor clips contacts to a search window.
    pub fn solve_lunar_eclipse_at_tt(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Tt, EclipseModels::default())
    }

    /// As [`Self::solve_lunar_eclipse_at_tt`], with input and output in UT1.
    pub fn solve_lunar_eclipse_at_ut1(
        &mut self,
        near: JulianDate,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Ut1, EclipseModels::default())
    }

    /// Solve one lunation with the same direct optics as
    /// [`Self::search_lunar_eclipse_tt_with_corrections`].
    pub fn solve_lunar_eclipse_at_tt_with_corrections(
        &mut self,
        near: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(
            near,
            Scale::Tt,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::solve_lunar_eclipse_at_tt_with_corrections`], with UT1 times.
    pub fn solve_lunar_eclipse_at_ut1_with_corrections(
        &mut self,
        near: JulianDate,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(
            near,
            Scale::Ut1,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// Solve a single lunation as in [`Self::solve_lunar_eclipse_at_tt`],
    /// with a TLL1 lunar limb. Classification and contacts use directional
    /// radii; greatest eclipse and magnitudes retain their usual definitions.
    /// A model coverage or contact refinement error is returned to the caller.
    pub fn solve_lunar_eclipse_at_tt_with_limb(
        &mut self,
        near: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Tt, EclipseModels::with_limb(limb))
    }

    /// As [`Self::solve_lunar_eclipse_at_tt_with_limb`], with UT1 input and output.
    pub fn solve_lunar_eclipse_at_ut1_with_limb(
        &mut self,
        near: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<Option<LunarEclipse>, Error> {
        self.solve_lunar_eclipse_near(near, Scale::Ut1, EclipseModels::with_limb(limb))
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
            let s = Shadow::from_apparent_au(
                [-384_400.0 / AU_KM, y / AU_KM, 0.0],
                sun,
                EclipseModels::default(),
            )
            .unwrap();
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
                ..Shadow::default()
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
                ..Shadow::default()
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
            ..Shadow::default()
        };
        assert!(matches!(
            direct_shadow_contact(maximum, at_maximum, Boundary::Penumbra, true, &mut |_| {
                Err(Error::OutOfCoverage(MOON))
            }),
            Err(Error::OutOfCoverage(MOON))
        ));
    }
}
