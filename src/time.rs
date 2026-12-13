use crate::delta_t_data::{ANNUAL, ANNUAL_START, HISTORICAL};
use crate::{Ephemeris, Error, JplRelease};

mod eop;
mod policy;
mod utc;

pub use eop::{Dut1Sample, EopTable};
pub(crate) use policy::UtcPolicy;
pub use policy::{UtcConversion, UtcEstimateReason, UtcTimeScales, UtcTimeSource};
pub use utc::{tai_to_tt, tt_to_tai, LeapSeconds, UtcDateTime};

const J2000: i64 = 2_451_545;
const DAY: f64 = 86_400.0;
const MIN_JD_DAY: i64 = -10_000_000;
const MAX_JD_DAY: i64 = 10_000_000;
const S15_TIDAL_ACCELERATION: f64 = -25.85;
const TIDAL_REFERENCE_YEAR: f64 = 1955.5;

/// A split Julian date. The method taking the date specifies its time scale.
/// Use `from_parts` to preserve sub-second resolution at remote epochs.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub struct JulianDate {
    day: i64,
    fraction: f64,
}

impl JulianDate {
    pub fn from_parts(day: i64, fraction: f64) -> Result<Self, Error> {
        if !(MIN_JD_DAY..=MAX_JD_DAY).contains(&day) || !(0.0..1.0).contains(&fraction) {
            return Err(Error::InvalidEpoch);
        }
        Ok(Self { day, fraction })
    }

    pub fn from_jd(jd: f64) -> Result<Self, Error> {
        let day = jd.floor();
        Self::from_parts(day as i64, jd - day)
    }

    pub fn parts(self) -> (i64, f64) {
        (self.day, self.fraction)
    }

    pub fn add_seconds(self, seconds: f64) -> Result<Self, Error> {
        if !seconds.is_finite() || seconds.abs() > (MAX_JD_DAY - MIN_JD_DAY + 1) as f64 * DAY {
            return Err(Error::InvalidEpoch);
        }
        let remainder = seconds % DAY;
        let days = ((seconds - remainder) / DAY).round() as i64;
        let mut fraction = self.fraction + remainder / DAY;
        let mut day = self.day + days;
        if fraction < 0.0 {
            fraction += 1.0;
            day -= 1;
        }
        if fraction >= 1.0 {
            fraction -= 1.0;
            day += 1;
        }
        Self::from_parts(day, fraction)
    }

    pub fn seconds_since(self, earlier: Self) -> f64 {
        ((self.day - earlier.day) as f64 + (self.fraction - earlier.fraction)) * DAY
    }
}

/// Split TDB seconds for kernel evaluation. Subtract a segment/record boundary
/// before adding the small term, rather than adding light time to a large ET.
#[derive(Clone, Copy)]
pub(crate) struct Epoch {
    base: f64,
    offset: f64,
}

impl Epoch {
    pub(crate) fn from_split_jd(tdb: JulianDate) -> Self {
        let (day, fraction) = tdb.parts();
        Self {
            base: (day - J2000) as f64 * DAY,
            offset: fraction * DAY,
        }
    }

    pub(crate) fn split_jd(self) -> Result<JulianDate, Error> {
        let whole_days = (self.base / DAY).trunc();
        if !whole_days.is_finite() || whole_days.abs() > (MAX_JD_DAY - MIN_JD_DAY) as f64 {
            return Err(Error::InvalidEpoch);
        }
        JulianDate::from_parts(J2000, 0.0)?
            .add_seconds(whole_days * DAY)?
            .add_seconds((self.base % DAY) + self.offset)
    }

    pub(crate) fn from_seconds(seconds: f64) -> Self {
        Self {
            base: seconds,
            offset: 0.0,
        }
    }

    pub(crate) fn shifted(self, seconds: f64) -> Self {
        Self {
            offset: self.offset + seconds,
            ..self
        }
    }

    pub(crate) fn seconds_from(self, boundary: f64) -> f64 {
        (self.base - boundary) + self.offset
    }

    pub(crate) fn seconds_since(self, other: Self) -> f64 {
        (self.base - other.base) + (self.offset - other.offset)
    }
}

impl JplRelease {
    /// Lunar secular tidal acceleration used by the historical time model,
    /// in arcseconds per century squared.
    pub fn lunar_tidal_acceleration(self) -> f64 {
        match self {
            Self::De441 => -25.936,
            // No DE442-specific adjustment: retain Taiyin's S15 baseline.
            Self::De442 => S15_TIDAL_ACCELERATION,
        }
    }
}

impl Ephemeris {
    /// Effective historical lunar tidal acceleration, in arcseconds per
    /// century squared. A named group's explicit setting takes precedence
    /// over the legacy solution preset.
    pub fn lunar_tidal_acceleration(&self) -> f64 {
        self.tidal_override
            .unwrap_or_else(|| self.release().lunar_tidal_acceleration())
    }

    /// Estimated TT minus UT1 in seconds, evaluated at the supplied UT1 date.
    /// This uses the loaded solution's historical preset, not UTC or EOP.
    pub fn delta_t_seconds(&self, ut1: JulianDate) -> f64 {
        let year = decimal_year(ut1);
        base_delta_t(year)
            + tidal_correction_for_acceleration(year, self.lunar_tidal_acceleration())
    }

    pub fn ut1_to_tt(&self, ut1: JulianDate) -> Result<JulianDate, Error> {
        ut1.add_seconds(self.delta_t_seconds(ut1))
    }

    pub fn tt_to_ut1(&self, tt: JulianDate) -> Result<JulianDate, Error> {
        self.tt_to_ut1_with_tolerance(tt, 12, 1e-8)
    }

    pub(crate) fn tt_to_ut1_with_tolerance(
        &self,
        tt: JulianDate,
        iterations: usize,
        tolerance_seconds: f64,
    ) -> Result<JulianDate, Error> {
        let mut trial = tt;
        for _ in 0..iterations {
            let next = tt.add_seconds(-self.delta_t_seconds(trial))?;
            if next.seconds_since(trial).abs() <= tolerance_seconds {
                return Ok(next);
            }
            trial = next;
        }
        // The inherited, rounded historical table has tiny jumps at some
        // knots. Do not pretend to invert a TT epoch in one of these gaps.
        Err(Error::TimeConversionDidNotConverge)
    }
}

pub(crate) fn tdb_from_tt(tt: JulianDate) -> Epoch {
    // Same short periodic TT/TDB model as Taiyin's fast path.
    let t = (((tt.day - J2000) as f64) + tt.fraction) / 36_525.0;
    let delta = 0.001657 * (628.3076 * t + 6.2401).sin()
        + 0.000022 * (575.3385 * t + 4.2970).sin()
        + 0.000014 * (1256.6152 * t + 6.1969).sin()
        + 0.000005 * (606.9777 * t + 4.0212).sin()
        + 0.000005 * (52.9691 * t + 0.4444).sin()
        + 0.000002 * (21.3299 * t + 5.5431).sin()
        + 0.000010 * t * (628.3076 * t + 4.2490).sin();
    Epoch {
        base: (tt.day - J2000) as f64 * DAY,
        offset: tt.fraction * DAY + delta,
    }
}

fn january_first(year: i64) -> i64 {
    // JDN at noon on Jan 1; Julian up to the 1582 reform, Gregorian afterward.
    let y = year + 4799;
    let common = 1 + (153 * 10 + 2) / 5 + 365 * y + y.div_euclid(4);
    if year > 1582 {
        common - y.div_euclid(100) + y.div_euclid(400) - 32045
    } else {
        common - 32083
    }
}

fn decimal_year(jd: JulianDate) -> f64 {
    let jdn = jd.day + i64::from(jd.fraction >= 0.5);
    let mut year = ((jdn - january_first(0)) as f64 / 365.25).floor() as i64;
    while january_first(year) > jdn {
        year -= 1;
    }
    while january_first(year + 1) <= jdn {
        year += 1;
    }
    let start = january_first(year);
    year as f64
        + ((jd.day - start) as f64 + (jd.fraction + 0.5)) / (january_first(year + 1) - start) as f64
}

#[cfg(test)]
fn tidal_correction(year: f64, release: JplRelease) -> f64 {
    tidal_correction_for_acceleration(year, release.lunar_tidal_acceleration())
}

fn tidal_correction_for_acceleration(year: f64, acceleration: f64) -> f64 {
    // Historical occultation-based estimates, not the modern measured dates.
    let centuries = ((year - TIDAL_REFERENCE_YEAR) / 100.0).min(0.0);
    -0.91072 * (acceleration - S15_TIDAL_ACCELERATION) * centuries * centuries
}

fn parabola(year: f64) -> f64 {
    let u = (year - 1820.0) / 100.0;
    -20.0 + 32.0 * u * u
}

fn hermite(x: f64, p0: f64, p1: f64, m0: f64, m1: f64) -> f64 {
    let x2 = x * x;
    let x3 = x2 * x;
    (2.0 * x3 - 3.0 * x2 + 1.0) * p0
        + (x3 - 2.0 * x2 + x) * m0
        + (-2.0 * x3 + 3.0 * x2) * p1
        + (x3 - x2) * m1
}

fn base_delta_t(year: f64) -> f64 {
    if year < -820.0 {
        return parabola(year);
    }
    if year < -720.0 {
        let [start, end, _, _, slope, value] = HISTORICAL[0];
        return hermite(
            (year + 820.0) / 100.0,
            parabola(-820.0),
            value,
            64.0 * (-820.0 - 1820.0) / 100.0,
            slope * 100.0 / (end - start),
        );
    }
    if year < ANNUAL_START as f64 {
        let i = HISTORICAL.partition_point(|row| year >= row[1]);
        let [start, end, a3, a2, a1, a0] = HISTORICAL[i];
        let u = (year - start) / (end - start);
        return ((a3 * u + a2) * u + a1) * u + a0;
    }
    let last = ANNUAL.len() - 1;
    let last_year = (ANNUAL_START + last as i64) as f64;
    if year >= last_year {
        let transition = (1.0 - (year - last_year) / 100.0).max(0.0);
        return parabola(year) - (parabola(last_year) - ANNUAL[last]) * transition;
    }
    let row = (year - ANNUAL_START as f64).floor() as usize;
    let prev = row.saturating_sub(1);
    let next = (row + 2).min(last);
    let m0 = (ANNUAL[row + 1] - ANNUAL[prev]) / (row + 1 - prev) as f64;
    let m1 = (ANNUAL[next] - ANNUAL[row]) / (next - row) as f64;
    hermite(
        year - (ANNUAL_START + row as i64) as f64,
        ANNUAL[row],
        ANNUAL[row + 1],
        m0,
        m1,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calendar_and_tidal_preset() {
        assert_eq!(
            decimal_year(JulianDate::from_jd(2451544.5).unwrap()),
            2000.0
        );
        assert_eq!(january_first(1583) - january_first(1582), 355);
        assert_eq!(decimal_year(JulianDate::from_jd(-0.5).unwrap()), -4712.0);
        assert!((tidal_correction(-720.0, JplRelease::De441) - 56.065181951648).abs() < 1e-8);
        assert_eq!(tidal_correction(1962.0, JplRelease::De441), 0.0);
        assert_eq!(base_delta_t(1972.0), 42.2294859);
    }

    #[test]
    fn de442_uses_the_unadjusted_historical_baseline() {
        for year in [-720.0, 1800.0, 1955.5, 2000.0] {
            assert_eq!(tidal_correction(year, JplRelease::De442), 0.0);
        }
        assert!(tidal_correction(1800.0, JplRelease::De441) > 0.0);
    }

    #[test]
    fn sub_second_offsets_survive_at_remote_dates() {
        let date = JulianDate::from_parts(-2_500_000, 0.0).unwrap();
        let previous = date.add_seconds(-1e-6).unwrap();
        assert!((date.seconds_since(previous) - 1e-6).abs() < 1e-11);
        assert!(date.add_seconds(f64::NAN).is_err());
        assert!(JulianDate::from_parts(i64::MIN, 0.0).is_err());
    }
}
