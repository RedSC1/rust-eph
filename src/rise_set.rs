//! Bounded UT1 searches for horizon crossings and meridian transits.

use std::f64::consts::FRAC_PI_2;

use crate::event_root::{next_epoch, refine_root, require_interval, sample, Evaluator, Sample};
use crate::{Ephemeris, Error, GeodeticObserver, HorizontalPosition, JulianDate};

pub const SUN_MEAN_RADIUS_KM: f64 = 695_700.0;
pub const MOON_MEAN_RADIUS_KM: f64 = 1_737.4;

const SCAN_STEP_S: f64 = 3600.0;
const EXTREMUM_TOLERANCE_S: f64 = 0.0005;
const GRAZE_TOLERANCE_RAD: f64 = 1e-11;
const BENNETT_MIN_TRUE_RAD: f64 = -std::f64::consts::PI / 180.0;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RiseSet {
    Rise,
    Set,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Disc {
    Center,
    /// Spherical radius used to calculate the angular semidiameter from the
    /// instantaneous topocentric range. The target's ID does not pick a radius.
    UpperLimb {
        radius_km: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Refraction {
    None,
    /// Bennett/Saemundsson true-to-apparent refraction as used by Taiyin.
    /// Provide local pressure (hPa) and temperature (°C); no meteo is inferred.
    Bennett {
        pressure_hpa: f64,
        temperature_c: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizonOptions {
    /// Geometric altitude with `Refraction::None`, apparent altitude otherwise.
    /// Measured from the local tangent plane, radians; no implicit horizon dip.
    pub horizon_altitude_rad: f64,
    pub disc: Disc,
    pub refraction: Refraction,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HorizonEvent {
    pub ut1: JulianDate,
    /// Unrefracted topocentric body center, regardless of the disc option.
    pub center: HorizontalPosition,
    /// Altitude of the selected point in the same convention as the threshold.
    pub event_altitude_rad: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RiseSetOutcome {
    Found(HorizonEvent),
    /// Stays above the threshold within the search interval.
    AboveHorizon,
    /// Stays below the threshold within the search interval.
    BelowHorizon,
    /// A tangency, not a crossing in either direction.
    Grazes(HorizonEvent),
    /// There is a crossing in the interval, but not in the requested direction.
    NoRequestedCrossing,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TransitKind {
    Upper,
    Lower,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeridianTransit {
    pub ut1: JulianDate,
    /// Unrefracted body center; the event can occur below the horizon.
    pub center: HorizontalPosition,
}

impl HorizonOptions {
    fn geometric_threshold(self) -> Result<f64, Error> {
        let threshold = self.horizon_altitude_rad;
        if !(-FRAC_PI_2 < threshold && threshold < FRAC_PI_2)
            || matches!(self.disc, Disc::UpperLimb { radius_km } if !radius_km.is_finite() || radius_km <= 0.0)
        {
            return Err(Error::InvalidHorizonOptions);
        }
        let Refraction::Bennett {
            pressure_hpa,
            temperature_c,
        } = self.refraction
        else {
            return Ok(threshold);
        };
        // The terrestrial input domain keeps the altitude mapping monotone.
        if !(0.0 < pressure_hpa
            && pressure_hpa <= 1500.0
            && (-100.0..=100.0).contains(&temperature_c))
        {
            return Err(Error::InvalidHorizonOptions);
        }
        if threshold < self.apparent(BENNETT_MIN_TRUE_RAD) {
            return Err(Error::RefractionOutsideModel);
        }
        // Invert the requested altitude once. Sampling a piecewise refraction
        // correction would turn its -1° discontinuity into a false crossing.
        let (mut lo, mut hi) = (BENNETT_MIN_TRUE_RAD, FRAC_PI_2);
        for _ in 0..56 {
            let mid = (lo + hi) * 0.5;
            if self.apparent(mid) < threshold {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok((lo + hi) * 0.5)
    }

    fn apparent(self, geometric: f64) -> f64 {
        match self.refraction {
            Refraction::None => geometric,
            Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            } => {
                let deg = geometric.to_degrees();
                let tan = (deg + 10.3 / (deg + 5.11)).to_radians().tan();
                if tan <= 0.0 {
                    geometric
                } else {
                    geometric
                        + (1.02 / tan * (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c))
                            / 60.0)
                            .to_radians()
                }
            }
        }
    }

    fn geometric_limb(self, position: HorizontalPosition) -> Result<f64, Error> {
        match self.disc {
            Disc::Center => Ok(position.altitude_rad),
            Disc::UpperLimb { radius_km } => {
                let ratio = radius_km / position.distance_km;
                if !(0.0..1.0).contains(&ratio) {
                    return Err(Error::InvalidHorizonOptions);
                }
                Ok((position.altitude_rad + ratio.asin()).min(FRAC_PI_2))
            }
        }
    }
}

impl Ephemeris {
    /// First rise or set in `(start, end]`, using the selected DE solution's
    /// UT1-to-TT model. The site and supplied Earth rotation corrections are
    /// held fixed over the window. Samples never leave that window.
    /// The mesh and extremum refinement are intended for the Sun, Moon and
    /// planets, not rapidly orbiting artificial satellites.
    pub fn search_rise_set_ut1(
        &mut self,
        target: i32,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        direction: RiseSet,
        options: HorizonOptions,
    ) -> Result<RiseSetOutcome, Error> {
        let threshold = options.geometric_threshold()?;
        let mut altitude = |ut1| {
            let center = self.horizontal_ut1(target, ut1, observer)?;
            Ok(options.geometric_limb(center)? - threshold)
        };
        let result = search_crossing(start, end, direction, &mut altitude)?;
        let event_at = |eph: &mut Self, ut1| -> Result<HorizonEvent, Error> {
            let center = eph.horizontal_ut1(target, ut1, observer)?;
            let geometric = options.geometric_limb(center)?;
            // Roundoff near the lowest supported Bennett horizon is not a
            // reason to switch refraction off at the reported result.
            let geometric = match options.refraction {
                Refraction::None => geometric,
                _ => geometric.max(BENNETT_MIN_TRUE_RAD),
            };
            Ok(HorizonEvent {
                ut1,
                center,
                event_altitude_rad: options.apparent(geometric),
            })
        };
        Ok(match result {
            Crossing::Found(t) => RiseSetOutcome::Found(event_at(self, t)?),
            Crossing::Graze(t) => RiseSetOutcome::Grazes(event_at(self, t)?),
            Crossing::Above => RiseSetOutcome::AboveHorizon,
            Crossing::Below => RiseSetOutcome::BelowHorizon,
            Crossing::OtherDirection => RiseSetOutcome::NoRequestedCrossing,
        })
    }

    /// First upper or lower local meridian transit in `(start, end]`.
    /// Solves topocentric hour angle 0 or π, not the maximum or minimum
    /// altitude. Therefore it is independent of refraction and disc options.
    /// `None` means no such transit in this window, not an evaluation failure.
    pub fn search_meridian_transit_ut1(
        &mut self,
        target: i32,
        start: JulianDate,
        end: JulianDate,
        observer: GeodeticObserver,
        kind: TransitKind,
    ) -> Result<Option<MeridianTransit>, Error> {
        require_interval(start, end)?;
        let sign = if kind == TransitKind::Upper {
            1.0
        } else {
            -1.0
        };
        let mut evaluate = |ut1| {
            let tt = self.ut1_to_tt(ut1)?;
            Ok(sign
                * self
                    .horizon_geometry_at(target, ut1, tt, observer)?
                    .sin_hour_angle()?)
        };
        let mut a = sample(start, &mut evaluate)?;
        while a.t < end {
            let b = sample(next_epoch(a.t, end, SCAN_STEP_S)?, &mut evaluate)?;
            if crossing_direction(a, b) == Some(RiseSet::Rise) {
                let ut1 = refine_root(a, b, &mut evaluate)?;
                let center = self.horizontal_ut1(target, ut1, observer)?;
                return Ok(Some(MeridianTransit { ut1, center }));
            }
            a = b;
        }
        Ok(None)
    }
}

fn crossing_direction(a: Sample, b: Sample) -> Option<RiseSet> {
    if a.f < 0.0 && b.f >= 0.0 {
        Some(RiseSet::Rise)
    } else if a.f > 0.0 && b.f <= 0.0 {
        Some(RiseSet::Set)
    } else {
        None
    }
}

fn edge_slopes(a: Sample, b: Sample, eval: &mut Evaluator<'_>) -> Result<(f64, f64), Error> {
    let h = (b.t.seconds_since(a.t) * 0.2).min(1.0);
    let a1 = sample(a.t.add_seconds(h)?, eval)?.f - a.f;
    let a2 = sample(a.t.add_seconds(2.0 * h)?, eval)?.f - a.f;
    let b1 = sample(b.t.add_seconds(-h)?, eval)?.f - b.f;
    let b2 = sample(b.t.add_seconds(-2.0 * h)?, eval)?.f - b.f;
    Ok(((4.0 * a1 - a2) / (2.0 * h), (b2 - 4.0 * b1) / (2.0 * h)))
}

fn extremum(
    a: Sample,
    b: Sample,
    maximize: bool,
    eval: &mut Evaluator<'_>,
) -> Result<Sample, Error> {
    const R: f64 = 0.618_033_988_749_894_9;
    let span = b.t.seconds_since(a.t);
    let (mut l, mut r) = (0.0, span);
    let (mut x, mut y) = ((1.0 - R) * span, R * span);
    let mut px = sample(a.t.add_seconds(x)?, eval)?;
    let mut py = sample(a.t.add_seconds(y)?, eval)?;
    while r - l > EXTREMUM_TOLERANCE_S {
        if (px.f < py.f) == maximize {
            (l, x, px) = (x, y, py);
            y = l + R * (r - l);
            py = sample(a.t.add_seconds(y)?, eval)?;
        } else {
            (r, y, py) = (y, x, px);
            x = l + (1.0 - R) * (r - l);
            px = sample(a.t.add_seconds(x)?, eval)?;
        }
    }
    Ok(if (px.f < py.f) == maximize { py } else { px })
}

#[derive(Debug, PartialEq)]
enum Crossing {
    Found(JulianDate),
    Above,
    Below,
    Graze(JulianDate),
    OtherDirection,
}

fn search_crossing(
    start: JulianDate,
    end: JulianDate,
    direction: RiseSet,
    eval: &mut Evaluator<'_>,
) -> Result<Crossing, Error> {
    require_interval(start, end)?;
    let mut a = sample(start, eval)?;
    let (mut min, mut max) = (a.f, a.f);
    let mut graze = None;
    let mut other_crossing = false;
    while a.t < end {
        let b = sample(next_epoch(a.t, end, SCAN_STEP_S)?, eval)?;
        (min, max) = (min.min(b.f), max.max(b.f));
        // Opposite signs require one crossing. Otherwise look for an extremum
        // within the cell (including the first/last cell, without extra coverage).
        let middle = if a.f * b.f >= 0.0 {
            let (left, right) = edge_slopes(a, b, eval)?;
            if (left > 0.0 && right < 0.0) || (left < 0.0 && right > 0.0) {
                Some(extremum(a, b, left > 0.0, eval)?)
            } else if b.f == 0.0 && right.abs() < 1e-12 {
                graze.get_or_insert(b.t);
                a = b;
                continue;
            } else {
                None
            }
        } else {
            None
        };
        if let Some(m) = middle {
            (min, max) = (min.min(m.f), max.max(m.f));
            if m.f.abs() <= GRAZE_TOLERANCE_RAD && a.f * b.f >= 0.0 {
                graze.get_or_insert(m.t);
            } else {
                for (lo, hi) in [(a, m), (m, b)] {
                    if let Some(actual) = crossing_direction(lo, hi) {
                        if actual == direction {
                            return Ok(Crossing::Found(refine_root(lo, hi, eval)?));
                        }
                        other_crossing = true;
                    }
                }
            }
        } else if let Some(actual) = crossing_direction(a, b) {
            if actual == direction {
                return Ok(Crossing::Found(refine_root(a, b, eval)?));
            }
            other_crossing = true;
        }
        a = b;
    }
    Ok(
        if other_crossing || (min < -GRAZE_TOLERANCE_RAD && max > GRAZE_TOLERANCE_RAD) {
            Crossing::OtherDirection
        } else if let Some(t) = graze {
            Crossing::Graze(t)
        } else if min >= 0.0 {
            Crossing::Above
        } else if max <= 0.0 {
            Crossing::Below
        } else {
            Crossing::OtherDirection
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::event_root::ROOT_TOLERANCE_S;

    #[test]
    fn narrow_double_crossing_and_tangency_inside_one_sample_cell() {
        let start = JulianDate::from_parts(2_451_545, 0.3).unwrap();
        let end = start.add_seconds(3600.0).unwrap();
        for peak in [31.5, 1741.0, 3568.5] {
            // A 3-second visibility window, no coarse sample near the peak.
            let mut altitude = |t: JulianDate| {
                assert!(t >= start && t <= end);
                Ok(1e-8 * (2.25 - (t.seconds_since(start) - peak).powi(2)))
            };
            for (direction, offset) in [(RiseSet::Rise, -1.5), (RiseSet::Set, 1.5)] {
                let Crossing::Found(t) =
                    search_crossing(start, end, direction, &mut altitude).unwrap()
                else {
                    panic!("missed narrow crossing");
                };
                assert!((t.seconds_since(start) - (peak + offset)).abs() < ROOT_TOLERANCE_S);
            }
            let mut tangent = |t: JulianDate| Ok(-1e-8 * (t.seconds_since(start) - peak).powi(2));
            let Crossing::Graze(t) =
                search_crossing(start, end, RiseSet::Rise, &mut tangent).unwrap()
            else {
                panic!("missed tangency");
            };
            assert!((t.seconds_since(start) - peak).abs() < EXTREMUM_TOLERANCE_S);
        }
    }

    #[test]
    fn windows_are_open_at_start_and_closed_at_end() {
        let start = JulianDate::from_jd(2_451_545.0).unwrap();
        let end = start.add_seconds(20.0).unwrap();
        let mut linear = |t: JulianDate| Ok(t.seconds_since(end));
        assert_eq!(
            search_crossing(start, end, RiseSet::Rise, &mut linear).unwrap(),
            Crossing::Found(end)
        );
        assert_eq!(
            search_crossing(start, end, RiseSet::Set, &mut linear).unwrap(),
            Crossing::OtherDirection
        );
        assert_eq!(
            search_crossing(
                end,
                end.add_seconds(20.0).unwrap(),
                RiseSet::Rise,
                &mut linear
            )
            .unwrap(),
            Crossing::Above
        );
    }

    #[test]
    fn refraction_inverse_uses_the_requested_weather_and_rejects_the_cutoff_gap() {
        let mut options = HorizonOptions {
            horizon_altitude_rad: 0.0,
            disc: Disc::Center,
            refraction: Refraction::Bennett {
                pressure_hpa: 1010.0,
                temperature_c: 10.0,
            },
        };
        let true_threshold = options.geometric_threshold().unwrap();
        assert!((-0.58..-0.57).contains(&true_threshold.to_degrees()));
        assert!(options.apparent(true_threshold).abs() < 1e-15);
        options.horizon_altitude_rad = (-0.5_f64).to_radians();
        assert!(matches!(
            options.geometric_threshold(),
            Err(Error::RefractionOutsideModel)
        ));
        options.refraction = Refraction::None;
        assert_eq!(
            options.geometric_threshold().unwrap(),
            options.horizon_altitude_rad
        );
    }
}
