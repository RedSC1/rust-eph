//! Date-level heliacal transitions, following Taiyin's daily window search.

use crate::{
    Disc, Ephemeris, Error, GeodeticObserver, HeliacalOptions, HeliacalTarget, HeliacalVisibility,
    HorizonOptions, JulianDate, Refraction, RiseSet, RiseSetOutcome,
};

const DAY_SECONDS: f64 = 86_400.0;
const UPPER_SUN_ALTITUDE_DEG: f64 = -0.85;
const ASTRONOMICAL_TWILIGHT_DEG: f64 = -18.0;
const GOLDEN_RATIO_CONJUGATE: f64 = 0.3819660112501051;
const WINDOW_TOLERANCE_DAYS: f64 = 1.0 / DAY_SECONDS;
const WINDOW_ITERATIONS: usize = 32;
const COARSE_SAMPLES: usize = 13;
const REFINE_MARGIN_MAG: f64 = 2.5;
const MAX_SEARCH_DAYS: f64 = 10_000.0;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HeliacalEventKind {
    MorningFirst,
    MorningLast,
    EveningFirst,
    EveningLast,
}

impl HeliacalEventKind {
    fn direction(self) -> RiseSet {
        match self {
            Self::MorningFirst | Self::MorningLast => RiseSet::Rise,
            Self::EveningFirst | Self::EveningLast => RiseSet::Set,
        }
    }

    fn is_first(self) -> bool {
        matches!(self, Self::MorningFirst | Self::EveningFirst)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HeliacalEvent {
    pub kind: HeliacalEventKind,
    /// Best modeled visibility within the selected twilight window.
    /// Not an absolute time of the first or last observable photon.
    pub best_ut1: JulianDate,
    pub window_start_ut1: JulianDate,
    pub window_end_ut1: JulianDate,
    pub visibility: HeliacalVisibility,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HeliacalSearchResult {
    /// No event in the requested bounds is not an ephemeris error.
    pub event: Option<HeliacalEvent>,
    pub scanned_day_count: u32,
    pub sampled_window_count: u32,
    /// Instantaneous visibility evaluations, including refinement, but
    /// excluding the solar altitude evaluations used to find the windows.
    pub visibility_evaluation_count: u32,
}

#[derive(Clone, Copy)]
struct TwilightWindow {
    start: JulianDate,
    end: JulianDate,
}

#[derive(Clone, Copy)]
struct WindowPeak {
    ut1: JulianDate,
    visibility: HeliacalVisibility,
}

#[derive(Clone, Copy)]
struct DailyVisibility {
    window: TwilightWindow,
    peak: WindowPeak,
}

fn matches_transition(first: bool, previous: DailyVisibility, current: DailyVisibility) -> bool {
    let previous = previous.peak.visibility.visible;
    let current = current.peak.visibility.visible;
    previous != current && current == first
}

fn evaluate_at(
    window: TwilightWindow,
    offset_days: f64,
    evaluate: &mut impl FnMut(JulianDate) -> Result<HeliacalVisibility, Error>,
    evaluations: &mut u32,
) -> Result<WindowPeak, Error> {
    let ut1 = window.start.add_seconds(offset_days * DAY_SECONDS)?;
    let visibility = evaluate(ut1)?;
    *evaluations += 1;
    if !visibility.visibility_margin_magnitude.is_finite() {
        return Err(Error::InvalidHeliacalOptions);
    }
    Ok(WindowPeak { ut1, visibility })
}

fn window_maximum(
    window: TwilightWindow,
    force_refine: bool,
    mut evaluate: impl FnMut(JulianDate) -> Result<HeliacalVisibility, Error>,
    evaluations: &mut u32,
) -> Result<DailyVisibility, Error> {
    let span = window.end.seconds_since(window.start) / DAY_SECONDS;
    let offsets: [f64; COARSE_SAMPLES] =
        std::array::from_fn(|i| i as f64 / (COARSE_SAMPLES - 1) as f64 * span);
    let margin = |p: WindowPeak| p.visibility.visibility_margin_magnitude;
    let mut best = evaluate_at(window, offsets[0], &mut evaluate, evaluations)?;
    let mut best_index = 0;
    for (i, &offset) in offsets.iter().enumerate().skip(1) {
        let sample = evaluate_at(window, offset, &mut evaluate, evaluations)?;
        if margin(sample) > margin(best) {
            best = sample;
            best_index = i;
        }
    }
    if !force_refine && margin(best).abs() > REFINE_MARGIN_MAG {
        return Ok(DailyVisibility { window, peak: best });
    }

    let mut left = offsets[best_index.saturating_sub(1)];
    let mut right = offsets[(best_index + 1).min(COARSE_SAMPLES - 1)];
    let mut x = offsets[best_index];
    let mut w = x;
    let mut v = x;
    let mut fx = margin(best);
    let mut fw = fx;
    let mut fv = fx;
    let mut step: f64 = 0.0;
    let mut previous_step: f64 = 0.0;
    let relative_tolerance = f64::EPSILON.sqrt();

    // Same bounded Brent maximizer as Taiyin: an admissible parabolic step
    // saves evaluations, otherwise take a golden-section step in the bracket.
    for _ in 0..WINDOW_ITERATIONS {
        let midpoint = 0.5 * (left + right);
        let tolerance = WINDOW_TOLERANCE_DAYS + relative_tolerance * x.abs();
        let double_tolerance = 2.0 * tolerance;
        if (x - midpoint).abs() <= double_tolerance - 0.5 * (right - left) {
            break;
        }
        let mut used_parabola = false;
        if previous_step.abs() > tolerance {
            let r = (x - w) * (fx - fv);
            let q = (x - v) * (fx - fw);
            let mut numerator = (x - v) * q - (x - w) * r;
            let denominator = 2.0 * (q - r);
            if denominator > 0.0 {
                numerator = -numerator;
            }
            let denominator = denominator.abs();
            let old_previous_step = previous_step;
            previous_step = step;
            if denominator > 0.0
                && numerator.abs() < (0.5 * denominator * old_previous_step).abs()
                && numerator > denominator * (left - x)
                && numerator < denominator * (right - x)
            {
                step = numerator / denominator;
                let candidate = x + step;
                if candidate - left < double_tolerance || right - candidate < double_tolerance {
                    step = if midpoint >= x { tolerance } else { -tolerance };
                }
                used_parabola = true;
            }
        }
        if !used_parabola {
            previous_step = if x >= midpoint { left - x } else { right - x };
            step = GOLDEN_RATIO_CONJUGATE * previous_step;
        }
        let candidate = x + if step.abs() >= tolerance {
            step
        } else if step >= 0.0 {
            tolerance
        } else {
            -tolerance
        };
        let sample = evaluate_at(window, candidate, &mut evaluate, evaluations)?;
        let f = margin(sample);
        if f > margin(best) {
            best = sample;
        }
        if f >= fx {
            if candidate >= x {
                left = x;
            } else {
                right = x;
            }
            (v, fv) = (w, fw);
            (w, fw) = (x, fx);
            (x, fx) = (candidate, f);
        } else {
            if candidate < x {
                left = candidate;
            } else {
                right = candidate;
            }
            if f >= fw || w == x {
                (v, fv) = (w, fw);
                (w, fw) = (candidate, f);
            } else if f >= fv || v == x || v == w {
                (v, fv) = (candidate, f);
            }
        }
    }
    Ok(DailyVisibility { window, peak: best })
}

impl Ephemeris {
    fn heliacal_twilight_window(
        &mut self,
        day_start: JulianDate,
        site: GeodeticObserver,
        kind: HeliacalEventKind,
    ) -> Result<Option<TwilightWindow>, Error> {
        let direction = kind.direction();
        let mut find = |start, end, altitude_deg: f64| {
            self.search_rise_set_ut1(
                crate::apparent::SUN,
                start,
                end,
                site,
                direction,
                HorizonOptions {
                    horizon_altitude_rad: altitude_deg.to_radians(),
                    disc: Disc::Center,
                    refraction: Refraction::None,
                },
            )
            .map(|result| match result {
                // Taiyin accepts the finite epoch of a grazing twilight
                // boundary, but still requires a real, ordered window.
                RiseSetOutcome::Found(event) | RiseSetOutcome::Grazes(event) => Some(event.ut1),
                _ => None,
            })
        };
        let Some(upper) = find(
            day_start,
            day_start.add_seconds(DAY_SECONDS)?,
            UPPER_SUN_ALTITUDE_DEG,
        )?
        else {
            return Ok(None);
        };
        let morning = direction == RiseSet::Rise;
        let (lower_start, lower_end) = if morning {
            (upper.add_seconds(-DAY_SECONDS)?, upper)
        } else {
            (upper, upper.add_seconds(DAY_SECONDS)?)
        };
        let Some(lower) = find(lower_start, lower_end, ASTRONOMICAL_TWILIGHT_DEG)? else {
            return Ok(None);
        };
        let (start, end) = if morning {
            (lower, upper)
        } else {
            (upper, lower)
        };
        Ok((start < end).then_some(TwilightWindow { start, end }))
    }

    /// Return the first matching morning or evening visibility transition
    /// with its best UT1 inside the inclusive search bounds. The caller
    /// supplies a positive search duration of at most 10,000 days.
    ///
    /// Uses UT1-midnight anchored windows between unrefracted Sun-center
    /// altitudes −18° and −0.85°. A missing twilight window breaks the
    /// sequence; it does not count as an invisible day. The previous day
    /// and complete twilight windows may require data outside the bounds.
    pub fn search_next_heliacal_visibility_ut1(
        &mut self,
        target: HeliacalTarget,
        start: JulianDate,
        kind: HeliacalEventKind,
        max_search_days: f64,
        site: GeodeticObserver,
        options: HeliacalOptions,
    ) -> Result<HeliacalSearchResult, Error> {
        if !max_search_days.is_finite()
            || max_search_days <= 0.0
            || max_search_days > MAX_SEARCH_DAYS
        {
            return Err(Error::InvalidSearchInterval);
        }
        site.validate()?;
        if matches!(
            target,
            HeliacalTarget::Body {
                id: 0 | 10 | 301 | 399,
                ..
            }
        ) {
            return Err(Error::InvalidEventBodies);
        }
        let end = start.add_seconds(max_search_days * DAY_SECONDS)?;
        if end <= start {
            return Err(Error::InvalidSearchInterval);
        }
        let (day, fraction) = start.parts();
        let midnight = if fraction >= 0.5 { day } else { day - 1 };
        let first_day = JulianDate::from_parts(midnight - 1, 0.5)?;
        let first = kind.is_first();
        let mut result = HeliacalSearchResult::default();
        let mut previous = None;
        for i in 0..(max_search_days.ceil() as u32 + 2) {
            let day_start = first_day.add_seconds(f64::from(i) * DAY_SECONDS)?;
            if day_start >= end {
                break;
            }
            result.scanned_day_count += 1;
            let Some(window) = self.heliacal_twilight_window(day_start, site, kind)? else {
                previous = None;
                continue;
            };
            let mut evaluate = |t| self.heliacal_visibility_ut1(target, t, site, options);
            let mut current = window_maximum(
                window,
                false,
                &mut evaluate,
                &mut result.visibility_evaluation_count,
            )?;
            result.sampled_window_count += 1;
            if current.peak.ut1 >= start {
                if let Some(prior) = previous.filter(|p| matches_transition(first, *p, current)) {
                    let prior = window_maximum(
                        prior.window,
                        true,
                        &mut evaluate,
                        &mut result.visibility_evaluation_count,
                    )?;
                    current = window_maximum(
                        window,
                        true,
                        &mut evaluate,
                        &mut result.visibility_evaluation_count,
                    )?;
                    if matches_transition(first, prior, current) {
                        let event = if first { current } else { prior };
                        if event.peak.ut1 >= start && event.peak.ut1 <= end {
                            result.event = Some(HeliacalEvent {
                                kind,
                                best_ut1: event.peak.ut1,
                                window_start_ut1: event.window.start,
                                window_end_ut1: event.window.end,
                                visibility: event.peak.visibility,
                            });
                            return Ok(result);
                        }
                    }
                }
            }
            previous = Some(current);
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::HeliacalModel;

    fn sample_visibility(margin: f64) -> HeliacalVisibility {
        HeliacalVisibility {
            model: HeliacalModel::Belokrylov2011,
            visible: margin >= 0.0,
            target_magnitude: 0.0,
            limiting_magnitude: margin,
            visibility_margin_magnitude: margin,
            target_altitude_rad: 0.1,
            sun_altitude_rad: -0.1,
            target_sun_separation_rad: 0.2,
            airmass: 1.0,
            extinction_mag_per_airmass: 0.25,
            extinction_mag: 0.0,
            required_sun_altitude_rad: None,
            solar_depression_margin_rad: None,
            sky_brightness_nanolambert: None,
            moonlight_brightness_nanolambert: None,
            threshold_illuminance_footcandles: None,
            target_illuminance_footcandles: None,
        }
    }

    #[test]
    fn twilight_optimizer_skips_far_margins_but_refines_on_demand() {
        let start = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let end = start.add_seconds(3600.0).unwrap();
        let window = TwilightWindow { start, end };
        // The 13-point grid samples at 300 s intervals; the peak is between them.
        let f = |t: JulianDate| {
            assert!(t >= start && t <= end);
            Ok(sample_visibility(
                4.0 - ((t.seconds_since(start) - 1573.0) / 500.0).powi(2),
            ))
        };
        let mut count = 0;
        let coarse = window_maximum(window, false, f, &mut count).unwrap();
        assert_eq!(count, 13);
        assert!((coarse.peak.ut1.seconds_since(start) - 1500.0).abs() < 1e-9);
        let refined = window_maximum(window, true, f, &mut count).unwrap();
        assert!(count > 26 && count <= 58);
        assert!((refined.peak.ut1.seconds_since(start) - 1573.0).abs() < 1.0);
    }
}
