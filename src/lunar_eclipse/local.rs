//! Observer-dependent visibility of the global eclipse, following Taiyin's
//! local_lunar_eclipse.cpp. The global geometry and contacts stay geocentric.

use super::{LunarEclipse, Scale, MOON};
use crate::event_root::require_interval;
use crate::{
    Disc, EclipseSearchDirection, Ephemeris, Error, GeodeticObserver, HorizonOptions, JulianDate,
    LocalEclipseVisibility, LocalEclipseVisibilityOptions, LunarLimbModel, Refraction,
    RiseSetOutcome, VisibilitySearchMode,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalLunarEclipseContact {
    /// Global contact epoch, in the time scale of the result.
    pub time: JulianDate,
    /// Altitude of the Moon's center, with refraction if requested.
    pub moon_altitude_rad: f64,
    /// North-through-east azimuth; absent at the zenith or nadir.
    pub moon_azimuth_rad: Option<f64>,
    pub visible: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalLunarEclipseContacts {
    pub p1: LocalLunarEclipseContact,
    pub u1: Option<LocalLunarEclipseContact>,
    pub u2: Option<LocalLunarEclipseContact>,
    pub maximum: LocalLunarEclipseContact,
    pub u3: Option<LocalLunarEclipseContact>,
    pub u4: Option<LocalLunarEclipseContact>,
    pub p4: LocalLunarEclipseContact,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalLunarEclipse {
    /// The underlying global event, in the same time scale as the result.
    pub eclipse: LunarEclipse,
    pub contacts: LocalLunarEclipseContacts,
    /// At least one instant of the eclipse is at or above the site's horizon.
    /// This may be true even when `contacts.maximum.visible` is false.
    pub visible: bool,
    /// First Moon-center rise during the eclipse, if present.
    pub moonrise: Option<JulianDate>,
    /// First Moon-center set during the eclipse, if present.
    pub moonset: Option<JulianDate>,
}

fn prepare(observer: GeodeticObserver, refraction: Refraction) -> Result<HorizonOptions, Error> {
    observer.validate()?;
    let horizon = HorizonOptions {
        horizon_altitude_rad: 0.0,
        disc: Disc::Center,
        refraction,
    };
    horizon.geometric_threshold()?;
    Ok(horizon)
}

impl Ephemeris {
    fn project_lunar_eclipse(
        &mut self,
        eclipse: &LunarEclipse,
        observer: GeodeticObserver,
        horizon: HorizonOptions,
        scale: Scale,
        search_mode: VisibilitySearchMode,
    ) -> Result<LocalLunarEclipse, Error> {
        let to_ut1 = |eph: &Self, t| match scale {
            Scale::Tt => eph.tt_to_ut1(t),
            Scale::Ut1 => Ok(t),
        };
        let to_output = |eph: &Self, ut1| match scale {
            Scale::Tt => eph.ut1_to_tt(ut1),
            Scale::Ut1 => Ok(ut1),
        };
        let c = eclipse.contacts;
        let dates = [
            Some(c.p1),
            c.u1,
            c.u2,
            Some(eclipse.maximum),
            c.u3,
            c.u4,
            Some(c.p4),
        ];
        // Taiyin covers the full contact interval, not just maximum ± some
        // window. In particular, moonrise can occur after maximum.
        let (mut start, mut end) = (c.p1, c.p1);
        for t in dates.into_iter().flatten() {
            if t < start {
                start = t;
            }
            if t > end {
                end = t;
            }
        }
        require_interval(start, end)?;
        let (start, end) = (to_ut1(self, start)?, to_ut1(self, end)?);

        let mut above = false;
        let mut at = |t| -> Result<LocalLunarEclipseContact, Error> {
            let ut1 = to_ut1(self, t)?;
            let position = self.horizontal_ut1(MOON, ut1, observer)?;
            let altitude = horizon.observed_altitude(position.altitude_rad);
            let visible = altitude >= 0.0;
            above |= visible;
            Ok(LocalLunarEclipseContact {
                time: t,
                moon_altitude_rad: altitude,
                moon_azimuth_rad: position.azimuth_rad,
                visible,
            })
        };
        let contacts = LocalLunarEclipseContacts {
            p1: at(c.p1)?,
            u1: c.u1.map(&mut at).transpose()?,
            u2: c.u2.map(&mut at).transpose()?,
            maximum: at(eclipse.maximum)?,
            u3: c.u3.map(&mut at).transpose()?,
            u4: c.u4.map(&mut at).transpose()?,
            p4: at(c.p4)?,
        };

        let [rise, set] =
            self.search_lunar_eclipse_horizon_ut1(start, end, observer, horizon, search_mode)?;
        let mut crossing = |event| match event {
            RiseSetOutcome::Found(event) => {
                above = true;
                to_output(self, event.ut1).map(Some)
            }
            RiseSetOutcome::AboveHorizon => {
                above = true;
                Ok(None)
            }
            // A tangency alone is not a rise or a set. Contact visibility
            // uses altitude >= 0 at the named contact epochs, as in Taiyin.
            _ => Ok(None),
        };
        let moonrise = crossing(rise)?;
        let moonset = crossing(set)?;
        Ok(LocalLunarEclipse {
            eclipse: *eclipse,
            contacts,
            visible: above,
            moonrise,
            moonset,
        })
    }

    /// Projects an existing TT global lunar eclipse onto a WGS84 observer.
    /// The horizon is 0° at the Moon's center (no terrain or horizon dip).
    /// Refraction affects visibility and altitude, not the global contacts.
    pub fn local_lunar_eclipse_visibility_tt(
        &mut self,
        eclipse: &LunarEclipse,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<LocalLunarEclipse, Error> {
        self.local_lunar_eclipse_visibility_tt_with_mode(
            eclipse,
            observer,
            refraction,
            VisibilitySearchMode::Fast,
        )
    }

    /// Projects an existing TT eclipse with an explicit horizon search mode.
    pub fn local_lunar_eclipse_visibility_tt_with_mode(
        &mut self,
        eclipse: &LunarEclipse,
        observer: GeodeticObserver,
        refraction: Refraction,
        mode: VisibilitySearchMode,
    ) -> Result<LocalLunarEclipse, Error> {
        self.project_lunar_eclipse(
            eclipse,
            observer,
            prepare(observer, refraction)?,
            Scale::Tt,
            mode,
        )
    }

    /// Same projection as [`Self::local_lunar_eclipse_visibility_tt`], with
    /// the supplied global eclipse and all returned times in UT1.
    pub fn local_lunar_eclipse_visibility_ut1(
        &mut self,
        eclipse: &LunarEclipse,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<LocalLunarEclipse, Error> {
        self.local_lunar_eclipse_visibility_ut1_with_mode(
            eclipse,
            observer,
            refraction,
            VisibilitySearchMode::Fast,
        )
    }

    /// Projects an existing UT1 eclipse with an explicit horizon search mode.
    pub fn local_lunar_eclipse_visibility_ut1_with_mode(
        &mut self,
        eclipse: &LunarEclipse,
        observer: GeodeticObserver,
        refraction: Refraction,
        mode: VisibilitySearchMode,
    ) -> Result<LocalLunarEclipse, Error> {
        self.project_lunar_eclipse(
            eclipse,
            observer,
            prepare(observer, refraction)?,
            Scale::Ut1,
            mode,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn search_local_lunar_eclipse(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        scale: Scale,
        options: LocalEclipseVisibilityOptions,
        limb: Option<&LunarLimbModel>,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        require_interval(start, end)?;
        let horizon = prepare(observer, refraction)?;
        let mut cursor = start;
        while cursor < end {
            let Some(eclipse) = self.search_global_lunar_eclipse(
                cursor,
                end,
                scale,
                EclipseSearchDirection::Next,
                &[],
                limb,
            )?
            else {
                break;
            };
            let result = self.project_lunar_eclipse(
                &eclipse,
                observer,
                horizon,
                scale,
                options.search_mode,
            )?;
            if result.visible || options.visibility == LocalEclipseVisibility::IncludeInvisible {
                return Ok(Some(result));
            }
            cursor = eclipse.maximum;
        }
        Ok(None)
    }

    /// First locally visible lunar eclipse whose global maximum is in
    /// `(start, end]` (TT). Skips eclipses that never rise above the site
    /// horizon, even though Taiyin's next-event projection also returns
    /// invisible global events. Contacts may lie outside the search window.
    pub fn search_next_local_lunar_eclipse_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_next_local_lunar_eclipse_tt_with_visibility(
            start,
            end,
            observer,
            refraction,
            LocalEclipseVisibility::VisibleOnly,
        )
    }

    /// Same search as [`Self::search_next_local_lunar_eclipse_tt`], in UT1.
    pub fn search_next_local_lunar_eclipse_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_next_local_lunar_eclipse_ut1_with_visibility(
            start,
            end,
            observer,
            refraction,
            LocalEclipseVisibility::VisibleOnly,
        )
    }

    /// Search in TT with an explicit horizon filter. Invisible events still
    /// carry all global contact times and their local visibility flags.
    pub fn search_next_local_lunar_eclipse_tt_with_visibility(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        visibility: LocalEclipseVisibility,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_next_local_lunar_eclipse_tt_with_options(
            start,
            end,
            observer,
            refraction,
            visibility.into(),
        )
    }

    /// Same explicit horizon filter with UT1 input and output times.
    pub fn search_next_local_lunar_eclipse_ut1_with_visibility(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        visibility: LocalEclipseVisibility,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_next_local_lunar_eclipse_ut1_with_options(
            start,
            end,
            observer,
            refraction,
            visibility.into(),
        )
    }

    /// Searches in TT with explicit visibility filtering and horizon search mode.
    pub fn search_next_local_lunar_eclipse_tt_with_options(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        options: LocalEclipseVisibilityOptions,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_local_lunar_eclipse(start, end, observer, refraction, Scale::Tt, options, None)
    }

    /// Searches in UT1 with explicit visibility filtering and horizon search mode.
    pub fn search_next_local_lunar_eclipse_ut1_with_options(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        options: LocalEclipseVisibilityOptions,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_local_lunar_eclipse(start, end, observer, refraction, Scale::Ut1, options, None)
    }

    /// As [`Self::search_next_local_lunar_eclipse_tt_with_options`], with
    /// TLL1 global contact times. Horizon tests still use the observer's
    /// Moon-center altitude, not the topographic contact radius.
    pub fn search_next_local_lunar_eclipse_tt_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        options: LocalEclipseVisibilityOptions,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_local_lunar_eclipse(
            start,
            end,
            observer,
            refraction,
            Scale::Tt,
            options,
            Some(limb),
        )
    }

    /// As [`Self::search_next_local_lunar_eclipse_tt_with_limb`], with UT1 times.
    pub fn search_next_local_lunar_eclipse_ut1_with_limb(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        options: LocalEclipseVisibilityOptions,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalLunarEclipse>, Error> {
        self.search_local_lunar_eclipse(
            start,
            end,
            observer,
            refraction,
            Scale::Ut1,
            options,
            Some(limb),
        )
    }
}
