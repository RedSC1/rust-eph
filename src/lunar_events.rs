//! Bounded geocentric apparent longitude, lunar phase, and node searches.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::event_root::{next_epoch, refine_root, require_interval, sample, Evaluator};
use crate::{ApparentFrame, Ephemeris, Error, FramedApparentPosition, JulianDate};

const SUN: i32 = 10;
const MOON: i32 = 301;
const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;
const SOLAR_STEP_SECONDS: f64 = 2.0 * 86_400.0;
const LUNAR_STEP_SECONDS: f64 = 6.0 * 3600.0;

/// Apparent geocentric Moon minus Sun longitude, in the true ecliptic of date.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LunarPhase {
    NewMoon,
    FirstQuarter,
    FullMoon,
    LastQuarter,
}

impl LunarPhase {
    fn angle(self) -> f64 {
        match self {
            Self::NewMoon => 0.0,
            Self::FirstQuarter => FRAC_PI_2,
            Self::FullMoon => PI,
            Self::LastQuarter => 3.0 * FRAC_PI_2,
        }
    }
}

/// Direction of the apparent Moon's crossing through the true ecliptic of date.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LunarNode {
    Ascending,
    Descending,
}

#[derive(Clone, Copy)]
enum EpochScale {
    Tt,
    Ut1,
}

#[derive(Clone, Copy)]
enum Event {
    SolarLongitude(f64),
    LunarLongitude(f64),
    Phase(LunarPhase),
    Node(LunarNode),
}

impl Event {
    fn residual(self, eph: &mut Ephemeris, tt: JulianDate) -> Result<f64, Error> {
        let position = |eph: &mut Ephemeris, target| -> Result<FramedApparentPosition, Error> {
            eph.apparent_tt_in_frame(target, tt, ECLIPTIC)
        };
        Ok(match self {
            Self::SolarLongitude(target) => {
                signed_angle(position(eph, SUN)?.longitude_rad - target)
            }
            Self::LunarLongitude(target) => {
                signed_angle(position(eph, MOON)?.longitude_rad - target)
            }
            Self::Phase(phase) => {
                let moon = position(eph, MOON)?.longitude_rad;
                let sun = position(eph, SUN)?.longitude_rad;
                signed_angle(moon - sun - phase.angle())
            }
            Self::Node(node) => {
                let latitude = position(eph, MOON)?.latitude_rad;
                if node == LunarNode::Ascending {
                    latitude
                } else {
                    -latitude
                }
            }
        })
    }
}

fn normalize_target(longitude_rad: f64) -> Result<f64, Error> {
    if !longitude_rad.is_finite() {
        return Err(Error::InvalidEventLongitude);
    }
    let x = longitude_rad.rem_euclid(TAU);
    // Rounding a tiny negative remainder can produce the excluded endpoint.
    Ok(if x == TAU { 0.0 } else { x })
}

fn signed_angle(angle: f64) -> f64 {
    let a = angle % TAU;
    if a >= PI {
        a - TAU
    } else if a < -PI {
        a + TAU
    } else {
        a
    }
}

fn first_increasing_crossing(
    start: JulianDate,
    end: JulianDate,
    step_seconds: f64,
    periodic: bool,
    eval: &mut Evaluator<'_>,
) -> Result<Option<JulianDate>, Error> {
    require_interval(start, end)?;
    let mut a = sample(start, eval)?;
    while a.t < end {
        let b = sample(next_epoch(a.t, end, step_seconds)?, eval)?;
        // On this sub-orbit mesh the residual cannot travel half a turn
        // in a cell. In particular the branch cut opposite the requested
        // longitude is not a continuous bracket of a zero.
        let continuous = !periodic || (b.f - a.f).abs() < PI;
        if continuous && a.f < 0.0 && b.f >= 0.0 {
            return refine_root(a, b, eval).map(Some);
        }
        a = b;
    }
    Ok(None)
}

impl Ephemeris {
    fn search_lunar_solar_event(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        scale: EpochScale,
        event: Event,
    ) -> Result<Option<JulianDate>, Error> {
        let step = if matches!(event, Event::SolarLongitude(_)) {
            SOLAR_STEP_SECONDS
        } else {
            LUNAR_STEP_SECONDS
        };
        let periodic = !matches!(event, Event::Node(_));
        first_increasing_crossing(start, end, step, periodic, &mut |t| {
            let tt = match scale {
                EpochScale::Tt => t,
                EpochScale::Ut1 => self.ut1_to_tt(t)?,
            };
            event.residual(self, tt)
        })
    }

    /// First apparent geocentric Sun longitude crossing in `(start, end]` at TT.
    /// Longitude is in radians in the true ecliptic of date. The selected
    /// models and loaded SPKs are used without fallback. `None` means no
    /// crossing in the bounded search; missing data is an error.
    pub fn search_solar_longitude_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        longitude_rad: f64,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(
            start,
            end,
            EpochScale::Tt,
            Event::SolarLongitude(normalize_target(longitude_rad)?),
        )
    }

    /// Same search as [Self::search_solar_longitude_tt], with UT1 inputs and output.
    pub fn search_solar_longitude_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        longitude_rad: f64,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(
            start,
            end,
            EpochScale::Ut1,
            Event::SolarLongitude(normalize_target(longitude_rad)?),
        )
    }

    /// First apparent geocentric Moon longitude crossing in `(start, end]` at TT.
    /// Longitude is in radians in the true ecliptic of date.
    pub fn search_moon_longitude_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        longitude_rad: f64,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(
            start,
            end,
            EpochScale::Tt,
            Event::LunarLongitude(normalize_target(longitude_rad)?),
        )
    }

    /// Same search as [Self::search_moon_longitude_tt], with UT1 inputs and output.
    pub fn search_moon_longitude_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        longitude_rad: f64,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(
            start,
            end,
            EpochScale::Ut1,
            Event::LunarLongitude(normalize_target(longitude_rad)?),
        )
    }

    /// First specified lunar phase in `(start, end]` at TT, derived from
    /// apparent geocentric longitude difference, not illuminated fraction.
    pub fn search_lunar_phase_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        phase: LunarPhase,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(start, end, EpochScale::Tt, Event::Phase(phase))
    }

    /// Same search as [Self::search_lunar_phase_tt], with UT1 inputs and output.
    pub fn search_lunar_phase_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        phase: LunarPhase,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(start, end, EpochScale::Ut1, Event::Phase(phase))
    }

    /// All directional crossings of Moon minus Sun apparent longitude in
    /// `[start, end]`, at any phase angle in radians. Uses Taiyin's one-day
    /// default maximum step when none is given.
    pub fn search_lunar_phase_crossings_tt(
        &mut self,
        phase_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        self.search_body_aspect_crossings_tt(
            MOON,
            SUN,
            phase_rad,
            start,
            end,
            Some(max_step_days.unwrap_or(1.0)),
        )
    }

    /// As [Self::search_lunar_phase_crossings_tt], in UT1.
    pub fn search_lunar_phase_crossings_ut1(
        &mut self,
        phase_rad: f64,
        start: JulianDate,
        end: JulianDate,
        max_step_days: Option<f64>,
    ) -> Result<Vec<JulianDate>, Error> {
        self.search_body_aspect_crossings_ut1(
            MOON,
            SUN,
            phase_rad,
            start,
            end,
            Some(max_step_days.unwrap_or(1.0)),
        )
    }

    /// First crossing of the specified direction in `(start, end]` at TT.
    /// Solves zero apparent geocentric lunar latitude in the true ecliptic
    /// of date. This is an event, not an instantaneous osculating node.
    pub fn search_lunar_node_tt(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        node: LunarNode,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(start, end, EpochScale::Tt, Event::Node(node))
    }

    /// Same search as [Self::search_lunar_node_tt], with UT1 inputs and output.
    pub fn search_lunar_node_ut1(
        &mut self,
        start: JulianDate,
        end: JulianDate,
        node: LunarNode,
    ) -> Result<Option<JulianDate>, Error> {
        self.search_lunar_solar_event(start, end, EpochScale::Ut1, Event::Node(node))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::event_root::ROOT_TOLERANCE_S;

    #[test]
    fn wraps_at_zero_but_not_at_the_antipode() {
        let start = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let end = start.add_seconds(4.0).unwrap();
        let mut angle = |t: JulianDate| {
            assert!((start..=end).contains(&t));
            let angle = (359.9 + 0.1 * t.seconds_since(start))
                .to_radians()
                .rem_euclid(TAU);
            Ok(signed_angle(angle))
        };
        let root = first_increasing_crossing(start, end, 0.7, true, &mut angle)
            .unwrap()
            .unwrap();
        assert!((0.0..=ROOT_TOLERANCE_S).contains(&(root.seconds_since(start) - 1.0)));
        assert!(first_increasing_crossing(root, end, 0.7, true, &mut angle)
            .unwrap()
            .is_none());
        // The same trajectory crosses the antipode of a π target, not π.
        let mut opposite = |t| Ok(signed_angle(angle(t)? - PI));
        assert!(
            first_increasing_crossing(start, end, 0.7, true, &mut opposite)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn excludes_start_includes_end_and_propagates_evaluation_failure() {
        let start = JulianDate::from_parts(2_451_545, 0.0).unwrap();
        let end = start.add_seconds(4.0).unwrap();
        let mut at_start = |t: JulianDate| Ok(t.seconds_since(start));
        assert_eq!(
            first_increasing_crossing(start, end, 1.3, false, &mut at_start).unwrap(),
            None
        );
        let mut at_end = |t: JulianDate| Ok(t.seconds_since(end));
        assert_eq!(
            first_increasing_crossing(start, end, 1.3, false, &mut at_end).unwrap(),
            Some(end)
        );
        let mut no_coverage = |t| {
            if t == start {
                Ok(-1.0)
            } else {
                Err(Error::OutOfCoverage(MOON))
            }
        };
        assert!(matches!(
            first_increasing_crossing(start, end, 1.3, true, &mut no_coverage),
            Err(Error::OutOfCoverage(MOON))
        ));
    }
}
