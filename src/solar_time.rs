//! Equation of time and local solar clocks.
//! Port of Taiyin's runtime/events/solar_time.cpp (Apache-2.0).

use std::f64::consts::{PI, TAU};

use crate::apparent::SUN;
use crate::{ApparentFrame, Ephemeris, Error, JulianDate};

const DAY: f64 = 86_400.0;
const CONVERSION_TOLERANCE_SECONDS: f64 = 1e-11 * DAY;
const TT_INVERSE_ITERATIONS: usize = 8;
const INVERSE_ITERATIONS: usize = 12;

/// Apparent (true) solar time minus mean solar time at the same instant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EquationOfTime {
    pub ut1: JulianDate,
    pub tt: JulianDate,
    pub equation_days: f64,
    pub equation_seconds: f64,
    /// Geocentric apparent right ascension, in the true equator of date.
    pub apparent_sun_right_ascension_rad: f64,
    pub gast_rad: f64,
}

fn equation_angle(ut1: JulianDate, gast: f64, sun_ra: f64) -> f64 {
    // A Julian day starts at noon; the mean solar clock starts at midnight.
    let shifted = ut1.parts().1 + 0.5;
    let mean_angle = (TAU * (shifted - shifted.floor())).rem_euclid(TAU);
    let apparent_angle = (gast - sun_ra + PI).rem_euclid(TAU);
    (apparent_angle - mean_angle + PI).rem_euclid(TAU) - PI
}

fn longitude_offset_seconds(longitude_rad: f64) -> Result<f64, Error> {
    if !(-PI..=PI).contains(&longitude_rad) {
        return Err(Error::InvalidSolarTimeLongitude);
    }
    Ok((longitude_rad / TAU) * DAY)
}

impl Ephemeris {
    fn equation_of_time_at(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
    ) -> Result<EquationOfTime, Error> {
        let sun = self.apparent_tt_in_frame(SUN, tt, ApparentFrame::TrueEquatorOfDate)?;
        let gast = self.greenwich_apparent_sidereal_time(ut1, tt);
        let equation_days = equation_angle(ut1, gast, sun.longitude_rad) / TAU;
        Ok(EquationOfTime {
            ut1,
            tt,
            equation_days,
            equation_seconds: equation_days * DAY,
            apparent_sun_right_ascension_rad: sun.longitude_rad,
            gast_rad: gast,
        })
    }

    /// Equation of time at UT1, from geocentric apparent solar RA and GAST.
    /// Uses this ephemeris's selected precession, nutation, and ΔT preset.
    pub fn equation_of_time_ut1(&mut self, ut1: JulianDate) -> Result<EquationOfTime, Error> {
        self.equation_of_time_at(ut1, self.ut1_to_tt(ut1)?)
    }

    /// Same as [Self::equation_of_time_ut1], with the instant supplied in TT.
    pub fn equation_of_time_tt(&mut self, tt: JulianDate) -> Result<EquationOfTime, Error> {
        let ut1 =
            self.tt_to_ut1_with_tolerance(tt, TT_INVERSE_ITERATIONS, CONVERSION_TOLERANCE_SECONDS)?;
        self.equation_of_time_at(ut1, tt)
    }

    /// Convert a local mean-solar clock reading to local apparent solar time.
    /// Longitude is east-positive, in radians in `[-π, π]`. The input is
    /// `UT1 + longitude / 2π` in Julian days, not UTC or time-zone civil time.
    pub fn local_mean_to_apparent_solar_time(
        &mut self,
        local_mean: JulianDate,
        longitude_rad: f64,
    ) -> Result<JulianDate, Error> {
        let longitude_offset = longitude_offset_seconds(longitude_rad)?;
        let ut1 = local_mean.add_seconds(-longitude_offset)?;
        let delta = self.equation_of_time_ut1(ut1)?.equation_seconds;
        let apparent = local_mean.add_seconds(delta)?;
        if delta != 0.0 && apparent == local_mean {
            return Err(Error::InvalidEpoch);
        }
        Ok(apparent)
    }

    /// Convert a local apparent-solar clock reading back to local mean solar time.
    /// Longitude has the same units and sign as [Self::local_mean_to_apparent_solar_time].
    pub fn local_apparent_to_mean_solar_time(
        &mut self,
        local_apparent: JulianDate,
        longitude_rad: f64,
    ) -> Result<JulianDate, Error> {
        let longitude_offset = longitude_offset_seconds(longitude_rad)?;
        let mut trial = local_apparent;
        for _ in 0..INVERSE_ITERATIONS {
            let ut1 = trial.add_seconds(-longitude_offset)?;
            let delta = self.equation_of_time_ut1(ut1)?.equation_seconds;
            let next = local_apparent.add_seconds(-delta)?;
            if next.seconds_since(trial).abs() <= CONVERSION_TOLERANCE_SECONDS {
                return Ok(next);
            }
            trial = next;
        }
        Err(Error::SolarTimeDidNotConverge)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equation_of_time_wraps_across_mean_and_apparent_midnights() {
        let midnight = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let after_midnight = midnight.add_seconds(15.0).unwrap();
        let before_midnight = midnight.add_seconds(-15.0).unwrap();
        let angle = |seconds| seconds * TAU / DAY;
        // Apparent clock reads 23:59:55 while the mean clock reads 00:00:15.
        let negative = equation_angle(after_midnight, PI - angle(5.0), 0.0);
        assert!((negative - angle(-20.0)).abs() < 1e-14);
        // Apparent clock reads 00:00:05 while the mean clock reads 23:59:45.
        let positive = equation_angle(before_midnight, PI + angle(5.0), 0.0);
        assert!((positive - angle(20.0)).abs() < 1e-14);
    }

    #[test]
    fn east_positive_longitude_is_measured_from_greenwich() {
        assert_eq!(longitude_offset_seconds(0.0).unwrap(), 0.0);
        assert!((longitude_offset_seconds(PI * 2.0 / 3.0).unwrap() - 28_800.0).abs() < 1e-10);
        assert_eq!(longitude_offset_seconds(-PI).unwrap(), -43_200.0);
        assert_eq!(longitude_offset_seconds(PI).unwrap(), 43_200.0);
        for invalid in [PI + 1e-14, -PI - 1e-14, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                longitude_offset_seconds(invalid),
                Err(Error::InvalidSolarTimeLongitude)
            ));
        }
    }
}
