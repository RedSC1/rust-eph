//! Shared analytic starting estimate for the solar horizon solvers.

use std::f64::consts::{PI, TAU};

use crate::JulianDate;

const TROPICAL_YEAR_DAYS: f64 = 365.2422;

pub(crate) enum SolarHorizonSeed {
    Crosses {
        equation_of_time_hours: f64,
        hour_angle_hours: f64,
    },
    Polar,
    Undefined,
}

// The seasonal approximation only supplies a starting point. Callers keep
// their own horizon geometry and their own rules for refining that estimate.
pub(crate) fn solar_horizon_seed(
    tt: JulianDate,
    latitude_rad: f64,
    horizon_rad: f64,
) -> SolarHorizonSeed {
    let (day, fraction) = tt.parts();
    let d = ((day - 2_451_545) as f64 + fraction).rem_euclid(TROPICAL_YEAR_DAYS);
    let phase = (d - 80.0) / TROPICAL_YEAR_DAYS * TAU;
    let dec = 0.409092804222 * phase.sin();
    let divisor = latitude_rad.cos() * dec.cos();
    if !divisor.is_finite() || divisor.abs() < 1e-12 {
        return SolarHorizonSeed::Undefined;
    }
    let cos_h = (horizon_rad.sin() - latitude_rad.sin() * dec.sin()) / divisor;
    if !cos_h.is_finite() {
        return SolarHorizonSeed::Undefined;
    }
    if cos_h.abs() > 1.0 {
        return SolarHorizonSeed::Polar;
    }
    let b = TAU * (d - 81.0) / 364.0;
    let eqtime_minutes = 9.87 * (2.0 * b).sin() - 7.53 * b.cos() - 1.5 * b.sin();
    SolarHorizonSeed::Crosses {
        equation_of_time_hours: eqtime_minutes / 60.0,
        hour_angle_hours: cos_h.acos() * 12.0 / PI,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seeds_support_a_nonzero_horizon_and_distinguish_polar_from_undefined() {
        let tt = JulianDate::from_parts(2_451_545 + 171, 0.0).unwrap();
        let hour_angle = |horizon| match solar_horizon_seed(tt, 0.0, horizon) {
            SolarHorizonSeed::Crosses {
                hour_angle_hours, ..
            } => hour_angle_hours,
            _ => panic!("expected a crossing at the equator"),
        };
        assert_eq!(hour_angle(0.0), 6.0);
        assert!(hour_angle(2_f64.to_radians()) < hour_angle(0.0));
        assert!(matches!(
            solar_horizon_seed(tt, 78_f64.to_radians(), 0.0),
            SolarHorizonSeed::Polar
        ));
        assert!(matches!(
            solar_horizon_seed(tt, PI / 2.0, 0.0),
            SolarHorizonSeed::Undefined
        ));
    }
}
