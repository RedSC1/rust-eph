//! Taiyin's local occultation visibility, separate from the contact solve.

use super::{
    days_between, shift, LunarBodyOccultation, LunarStarOccultation, Target, CONTACT_TOLERANCE,
};
use crate::{
    ApparentCorrections, Ephemeris, Error, GeodeticObserver, JulianDate, Refraction, StarAstrometry,
};

const SCAN_STEP: f64 = 5.0 / 1440.0;
const MAX_INTERVALS: usize = 8;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationHorizonDirection {
    /// Center altitude: unrefracted with `Refraction::None`.
    pub altitude_rad: f64,
    /// North through east; `None` at zenith or nadir.
    pub azimuth_rad: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationVisibilitySample {
    pub ut1: JulianDate,
    pub moon: OccultationHorizonDirection,
    pub target: OccultationHorizonDirection,
    pub sun: OccultationHorizonDirection,
}

impl OccultationVisibilitySample {
    /// The centers of both the Moon and target are on or above the horizon.
    pub fn is_visible(&self) -> bool {
        self.moon.altitude_rad >= 0.0 && self.target.altitude_rad >= 0.0
    }

    /// Also requires the Sun's center to be below the horizon. This is not
    /// a twilight model or a prediction of naked-eye visibility.
    pub fn is_visible_in_dark(&self) -> bool {
        self.is_visible() && self.sun.altitude_rad < 0.0
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccultationVisibilityInterval {
    pub begin_ut1: JulianDate,
    pub end_ut1: JulianDate,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LunarOccultationVisibility {
    pub c1: OccultationVisibilitySample,
    pub c2: Option<OccultationVisibilitySample>,
    pub maximum: OccultationVisibilitySample,
    pub c3: Option<OccultationVisibilitySample>,
    pub c4: OccultationVisibilitySample,
    /// First rise of the target's center between C1 and C4, if any.
    pub target_rise_ut1: Option<JulianDate>,
    /// First set of the target's center between C1 and C4, if any.
    pub target_set_ut1: Option<JulianDate>,
    pub visible_intervals: Vec<OccultationVisibilityInterval>,
    pub dark_intervals: Vec<OccultationVisibilityInterval>,
}

#[derive(Clone, Copy, PartialEq)]
enum Scalar {
    Target,
    Visible,
    Dark,
}

impl Scalar {
    fn at(self, sample: OccultationVisibilitySample) -> f64 {
        let visible = sample.moon.altitude_rad.min(sample.target.altitude_rad);
        match self {
            Self::Target => sample.target.altitude_rad,
            Self::Visible => visible,
            Self::Dark => visible.min(-sample.sun.altitude_rad),
        }
    }
}

#[derive(Default)]
struct Scan {
    rise: Option<JulianDate>,
    set: Option<JulianDate>,
    intervals: Vec<OccultationVisibilityInterval>,
}

struct ContactEpochs {
    c1: JulianDate,
    c2: Option<JulianDate>,
    maximum: JulianDate,
    c3: Option<JulianDate>,
    c4: JulianDate,
}

fn bisect(
    mut a: JulianDate,
    mut b: JulianDate,
    starts_inside: bool,
    eval: &mut impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<JulianDate, Error> {
    for _ in 0..54 {
        let span = days_between(a, b);
        if span <= CONTACT_TOLERANCE {
            break;
        }
        let mid = shift(a, 0.5 * span)?;
        if (eval(mid)? >= 0.0) == starts_inside {
            a = mid;
        } else {
            b = mid;
        }
    }
    shift(a, 0.5 * days_between(a, b))
}

fn scan(
    start: JulianDate,
    end: JulianDate,
    scalar: Scalar,
    mut eval: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Scan, Error> {
    let mut result = Scan::default();
    if start >= end {
        return Ok(result);
    }
    let mut previous = start;
    let mut inside = eval(previous)? >= 0.0;
    let mut open = inside.then_some(start);
    loop {
        let next = shift(previous, SCAN_STEP)?;
        let t = if next < end { next } else { end };
        if t <= previous {
            break;
        }
        let now_inside = eval(t)? >= 0.0;
        if now_inside != inside {
            if scalar == Scalar::Target {
                let first_crossing = if now_inside {
                    &mut result.rise
                } else {
                    &mut result.set
                };
                if first_crossing.is_none() {
                    *first_crossing = Some(bisect(previous, t, inside, &mut eval)?);
                    if result.rise.is_some() && result.set.is_some() {
                        break;
                    }
                }
            } else {
                let crossing = bisect(previous, t, inside, &mut eval)?;
                if now_inside {
                    open = Some(crossing);
                } else if let Some(begin_ut1) = open.take() {
                    if result.intervals.len() < MAX_INTERVALS {
                        result.intervals.push(OccultationVisibilityInterval {
                            begin_ut1,
                            end_ut1: crossing,
                        });
                    }
                }
            }
        }
        if t >= end {
            break;
        }
        previous = t;
        inside = now_inside;
    }
    if scalar != Scalar::Target && result.intervals.len() < MAX_INTERVALS {
        if let Some(begin_ut1) = open {
            result.intervals.push(OccultationVisibilityInterval {
                begin_ut1,
                end_ut1: end,
            });
        }
    }
    Ok(result)
}

impl Ephemeris {
    pub(super) fn occultation_visibility_sample<const EARTH_ORIGIN: bool>(
        &mut self,
        target: Target,
        ut1: JulianDate,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<OccultationVisibilitySample, Error> {
        let [moon, target, sun] = self
            .occultation_horizontal_directions::<EARTH_ORIGIN>(target, ut1, observer, corrections)?
            .map(|(azimuth_rad, altitude)| OccultationHorizonDirection {
                azimuth_rad,
                altitude_rad: refraction.observed_altitude(altitude),
            });
        if [moon, target, sun]
            .iter()
            .any(|v| !v.altitude_rad.is_finite())
        {
            return Err(Error::UndefinedDirection);
        }
        Ok(OccultationVisibilitySample {
            ut1,
            moon,
            target,
            sun,
        })
    }

    /// Check visibility using a fixed-star event from the local search and
    /// the same star and observer. Contact epochs are not changed.
    pub fn lunar_star_occultation_visibility_ut1(
        &mut self,
        star: StarAstrometry,
        event: &LunarStarOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<LunarOccultationVisibility, Error> {
        self.project_star_occultation(star, event, observer, refraction, None)
    }

    /// Project the supplied star occultation with specified optics for the
    /// Moon, star and Sun, without changing the event's contact epochs.
    pub fn lunar_star_occultation_visibility_ut1_with_corrections(
        &mut self,
        star: StarAstrometry,
        event: &LunarStarOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LunarOccultationVisibility, Error> {
        self.project_star_occultation(star, event, observer, refraction, Some(corrections))
    }

    fn project_star_occultation(
        &mut self,
        star: StarAstrometry,
        event: &LunarStarOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LunarOccultationVisibility, Error> {
        self.lunar_occultation_visibility(
            Target::Star(star),
            ContactEpochs {
                c1: event.ingress_ut1,
                c2: None,
                maximum: event.maximum_ut1,
                c3: None,
                c4: event.egress_ut1,
            },
            observer,
            refraction,
            corrections,
        )
    }

    /// Check visibility using a planet event from the local search and the
    /// same observer. Uses the event's explicit body ID and leaves its
    /// contact epochs unchanged. No ephemeris or atmosphere fallback.
    pub fn lunar_body_occultation_visibility_ut1(
        &mut self,
        event: &LunarBodyOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
    ) -> Result<LunarOccultationVisibility, Error> {
        self.project_body_occultation(event, observer, refraction, None)
    }

    /// Project the supplied planetary occultation with specified optics for
    /// all three bodies, without changing the event's contact epochs.
    pub fn lunar_body_occultation_visibility_ut1_with_corrections(
        &mut self,
        event: &LunarBodyOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LunarOccultationVisibility, Error> {
        self.project_body_occultation(event, observer, refraction, Some(corrections))
    }

    fn project_body_occultation(
        &mut self,
        event: &LunarBodyOccultation,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LunarOccultationVisibility, Error> {
        let c = event.contacts;
        self.lunar_occultation_visibility(
            Target::body(event.body_id, 0.0)?,
            ContactEpochs {
                c1: c.c1,
                c2: c.c2,
                maximum: event.maximum_ut1,
                c3: c.c3,
                c4: c.c4,
            },
            observer,
            refraction,
            corrections,
        )
    }

    fn lunar_occultation_visibility(
        &mut self,
        target: Target,
        epochs: ContactEpochs,
        observer: GeodeticObserver,
        refraction: Refraction,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LunarOccultationVisibility, Error> {
        if let Some(corrections) = corrections {
            corrections.validate()?;
        }
        observer.validate()?;
        if observer.earth_rotation != crate::EarthRotationCorrections::default() {
            return Err(Error::InvalidObserver);
        }
        refraction.validate()?;
        let mut sample = |ut1| {
            self.occultation_visibility_sample::<false>(
                target,
                ut1,
                observer,
                refraction,
                corrections,
            )
        };
        let c1 = sample(epochs.c1)?;
        let c2 = epochs.c2.map(&mut sample).transpose()?;
        let maximum = sample(epochs.maximum)?;
        let c3 = epochs.c3.map(&mut sample).transpose()?;
        let c4 = sample(epochs.c4)?;
        // Same three passes as Taiyin, on the unmodified C1–C4 interval.
        let mut for_scalar =
            |mode: Scalar| scan(c1.ut1, c4.ut1, mode, |t| sample(t).map(|p| mode.at(p)));
        let crossings = for_scalar(Scalar::Target)?;
        Ok(LunarOccultationVisibility {
            c1,
            c2,
            maximum,
            c3,
            c4,
            target_rise_ut1: crossings.rise,
            target_set_ut1: crossings.set,
            visible_intervals: for_scalar(Scalar::Visible)?.intervals,
            dark_intervals: for_scalar(Scalar::Dark)?.intervals,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn horizon_scan_clips_disjoint_windows_and_keeps_first_crossing() {
        let start = JulianDate::from_jd(2_451_545.0).unwrap();
        let end = start.add_seconds(1500.0).unwrap();
        let p = |t: JulianDate| {
            let x = t.seconds_since(start);
            Ok(-(x - 420.0) * (x - 780.0) * (x - 1210.0))
        };
        let result = scan(start, end, Scalar::Dark, p).unwrap();
        assert_eq!(result.intervals.len(), 2);
        let actual = &result.intervals;
        for (time, seconds) in [
            actual[0].begin_ut1,
            actual[0].end_ut1,
            actual[1].begin_ut1,
            actual[1].end_ut1,
        ]
        .into_iter()
        .zip([0.0, 420.0, 780.0, 1210.0])
        {
            assert!((time.seconds_since(start) - seconds).abs() < 0.0001);
        }
        let target = scan(start, end, Scalar::Target, p).unwrap();
        assert!((target.set.unwrap().seconds_since(start) - 420.0).abs() < 0.0001);
        assert!((target.rise.unwrap().seconds_since(start) - 780.0).abs() < 0.0001);
    }
}
