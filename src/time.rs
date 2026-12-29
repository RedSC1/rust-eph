use crate::delta_t_data::{ANNUAL, ANNUAL_START, HISTORICAL};
use crate::{Ephemeris, Error, JplRelease, Source};

mod calendar;
mod eop;
mod fairhead;
mod policy;
mod utc;
pub use calendar::CalendarDateTime;

pub(crate) use eop::EarthOrientationMotion;
pub use eop::{Dut1Sample, EarthOrientationSample, EopTable};
pub(crate) use policy::UtcPolicy;
pub use policy::{UtcConversion, UtcEstimateReason, UtcTimeScales, UtcTimeSource};
pub use utc::{tai_to_tt, tt_to_tai, LeapSeconds, UtcDateTime};

const J2000: i64 = 2_451_545;
const DAY: f64 = 86_400.0;
const MIN_JD_DAY: i64 = -10_000_000;
const MAX_JD_DAY: i64 = 10_000_000;
// Morrison & Stephenson (2004) extrapolation and Morrison et al. (2021), table S5.
const PARABOLA_TIDAL_ACCELERATION: f64 = -26.0;
const HISTORICAL_SPLINE_TIDAL_ACCELERATION: f64 = -25.82;
const DE441_TIDAL_ACCELERATION: f64 = -25.936;
const TIDAL_REFERENCE_YEAR: f64 = 1955.5;

pub(crate) enum TidalOverride {
    FollowSource,
    Unadjusted,
    Explicit(f64),
}

/// Geocentric TT/TDB conversion model. The fast model remains the default.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum TdbModel {
    #[default]
    FastPeriodic,
    /// Full Fairhead–Bretagnon series as evaluated by Taiyin's ERFA-derived path.
    /// This geocentric form does not add a site-dependent term.
    SofaFull,
}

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
    /// Target acceleration for the DE441 historical profile, or the observed
    /// historical spline's reference value for the unadjusted DE442 profile.
    /// The latter is not a DE442-specific tidal constant. Units: arcsec/century².
    pub fn lunar_tidal_acceleration(self) -> f64 {
        self.tidal_profile()
            .unwrap_or(HISTORICAL_SPLINE_TIDAL_ACCELERATION)
    }

    pub(crate) fn tidal_profile(self) -> Option<f64> {
        match self {
            Self::De441 => Some(DE441_TIDAL_ACCELERATION),
            Self::De442 => None,
        }
    }
}

impl Ephemeris {
    /// Select the TT/TDB model for this instance, including UTC conversions.
    pub fn set_tdb_model(&mut self, model: TdbModel) {
        self.tdb_model = model;
    }

    pub fn tdb_model(&self) -> TdbModel {
        self.tdb_model
    }

    /// Explicit target acceleration in arcsec/century², or the historical
    /// spline's reference value if the effective setting is unadjusted.
    pub fn lunar_tidal_acceleration(&self) -> f64 {
        self.effective_tidal_acceleration()
            .unwrap_or(HISTORICAL_SPLINE_TIDAL_ACCELERATION)
    }

    fn effective_tidal_acceleration(&self) -> Option<f64> {
        match self.tidal_override {
            TidalOverride::FollowSource => match &self.source {
                Source::Named(group) => group.tidal_acceleration(),
                _ => self.release().tidal_profile(),
            },
            TidalOverride::Unadjusted => None,
            TidalOverride::Explicit(value) => Some(value),
        }
    }

    /// Estimated TT minus UT1 in seconds, evaluated at the supplied UT1 date.
    /// This uses the instance's effective historical profile, not UTC or EOP.
    pub fn delta_t_seconds(&self, ut1: JulianDate) -> f64 {
        let year = decimal_year(ut1);
        match self.effective_tidal_acceleration() {
            Some(acceleration) => adjusted_delta_t(year, acceleration),
            None => base_delta_t(year),
        }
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

fn fast_tdb_minus_tt(tt: JulianDate) -> f64 {
    // Same short periodic TT/TDB model as Taiyin's fast path.
    let t = (((tt.day - J2000) as f64) + tt.fraction) / 36_525.0;
    0.001657 * (628.3076 * t + 6.2401).sin()
        + 0.000022 * (575.3385 * t + 4.2970).sin()
        + 0.000014 * (1256.6152 * t + 6.1969).sin()
        + 0.000005 * (606.9777 * t + 4.0212).sin()
        + 0.000005 * (52.9691 * t + 0.4444).sin()
        + 0.000002 * (21.3299 * t + 5.5431).sin()
        + 0.000010 * t * (628.3076 * t + 4.2490).sin()
}

fn full_tdb_minus_tt(tt: JulianDate) -> f64 {
    let t = ((tt.day - J2000) as f64 + tt.fraction) / 365_250.0;
    let sum = |start: usize, end: usize| {
        fairhead::TERMS[start..end]
            .iter()
            .rev()
            .fold(0.0, |value, [a, w, p]| value + a * (w * t + p).sin())
    };
    let w0 = sum(0, 474);
    let w1 = sum(474, 679);
    let w2 = sum(679, 764);
    let w3 = sum(764, 784);
    let w4 = sum(784, 787);
    let wf = t * (t * (t * (t * w4 + w3) + w2) + w1) + w0;
    let wj = 0.00065e-6 * (6069.776754 * t + 4.021194).sin()
        + 0.00033e-6 * (213.299095 * t + 5.543132).sin()
        - 0.00196e-6 * (6208.294251 * t + 5.696701).sin()
        - 0.00173e-6 * (74.781599 * t + 2.435900).sin()
        + 0.03638e-6 * t * t;
    wf + wj
}

fn tdb_minus_tt(tt: JulianDate, model: TdbModel) -> f64 {
    match model {
        TdbModel::FastPeriodic => fast_tdb_minus_tt(tt),
        TdbModel::SofaFull => full_tdb_minus_tt(tt),
    }
}

/// Convert a split TT Julian date to geocentric TDB using the selected model.
pub fn tt_to_tdb(tt: JulianDate, model: TdbModel) -> Result<JulianDate, Error> {
    tt.add_seconds(tdb_minus_tt(tt, model))
}

/// Invert the selected geocentric TT/TDB model using Taiyin's four updates.
pub fn tdb_to_tt(tdb: JulianDate, model: TdbModel) -> Result<JulianDate, Error> {
    let mut tt = tdb;
    for _ in 0..4 {
        tt = tdb.add_seconds(-tdb_minus_tt(tt, model))?;
    }
    Ok(tt)
}

pub(crate) fn tdb_from_tt(tt: JulianDate, model: TdbModel) -> Epoch {
    let delta = tdb_minus_tt(tt, model);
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

fn tidal_coefficient(acceleration: f64, baseline: f64) -> f64 {
    -0.91072 * (acceleration - baseline)
}

fn tidal_correction(year: f64, acceleration: f64, baseline: f64) -> f64 {
    let u = (year - TIDAL_REFERENCE_YEAR) / 100.0;
    tidal_coefficient(acceleration, baseline) * u * u
}

fn tidal_correction_rate(year: f64, acceleration: f64, baseline: f64) -> f64 {
    let u = (year - TIDAL_REFERENCE_YEAR) / 100.0;
    tidal_coefficient(acceleration, baseline) * 2.0 * u / 100.0
}

fn parabola(year: f64) -> f64 {
    let u = (year - 1820.0) / 100.0;
    -20.0 + 32.0 * u * u
}

fn parabola_rate(year: f64) -> f64 {
    64.0 * (year - 1820.0) / 10_000.0
}

fn historical_spline(year: f64) -> (f64, f64) {
    let i = HISTORICAL.partition_point(|row| year >= row[1]);
    let [start, end, a3, a2, a1, a0] = HISTORICAL[i];
    let span = end - start;
    let u = (year - start) / span;
    (
        ((a3 * u + a2) * u + a1) * u + a0,
        (3.0 * a3 * u * u + 2.0 * a2 * u + a1) / span,
    )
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
    if year >= 2026.0 {
        return future_delta_t(year);
    }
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
        return historical_spline(year).0;
    }
    let last = ANNUAL.len() - 1;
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

// Same IERS Bulletin A 2026-12-17 forecast and 200-year periodic
// bridge as Taiyin. The old annual interpolation is unchanged before 2026.
fn future_delta_t(year: f64) -> f64 {
    const START: f64 = 2026.0;
    const MIDDLE: f64 = 2027.0;
    const END: f64 = 2027.978082191781;
    const LONG_END: f64 = END + 200.0;
    const P0: f64 = 69.11;
    const P1: f64 = 69.3090088;
    const P2: f64 = 69.502062;
    const M0: f64 = (69.10 - 69.1376779) / 2.0;
    const M1: f64 = (P2 - P0) / (END - START);
    const M2: f64 = 0.20390351342465754;
    let future = |y: f64| {
        let u = (y - 1825.0) / 100.0;
        // Offset anchors the 1500 / 18.613-year cycles to P2 at END.
        -293.9754415302561
            + 32.50725 * u * u
            + 348.7880578 * (0.41887902047863906 * u).cos()
            + 0.58635 * (0.33756972584642919 * (y - 2013.91314)).sin()
    };
    if year >= LONG_END {
        return future(year);
    }
    if year >= END {
        let span = LONG_END - END;
        return hermite(
            (year - END) / span,
            P2,
            future(LONG_END),
            M2 * span,
            0.9710321129081669 * span, // periodic derivative at LONG_END, scaled by span
        );
    }
    if year >= MIDDLE {
        let span = END - MIDDLE;
        return hermite((year - MIDDLE) / span, P1, P2, M1 * span, M2 * span);
    }
    hermite(year - START, P0, P1, M0, M1)
}

fn adjusted_delta_t(year: f64, acceleration: f64) -> f64 {
    let annual_start = ANNUAL_START as f64;
    if year >= annual_start {
        return base_delta_t(year);
    }
    const EARLY: f64 = -820.0;
    let spline_start = HISTORICAL[0][0];
    if year < EARLY {
        return parabola(year) + tidal_correction(year, acceleration, PARABOLA_TIDAL_ACCELERATION);
    }
    let corrected_spline = |y| {
        let (value, rate) = historical_spline(y);
        (
            value + tidal_correction(y, acceleration, HISTORICAL_SPLINE_TIDAL_ACCELERATION),
            rate + tidal_correction_rate(y, acceleration, HISTORICAL_SPLINE_TIDAL_ACCELERATION),
        )
    };
    if year < spline_start {
        let span = spline_start - EARLY;
        let (right, right_rate) = corrected_spline(spline_start);
        return hermite(
            (year - EARLY) / span,
            parabola(EARLY) + tidal_correction(EARLY, acceleration, PARABOLA_TIDAL_ACCELERATION),
            right,
            (parabola_rate(EARLY)
                + tidal_correction_rate(EARLY, acceleration, PARABOLA_TIDAL_ACCELERATION))
                * span,
            right_rate * span,
        );
    }
    let [start, last_knot, a3, a2, a1, a0] = HISTORICAL[HISTORICAL.len() - 2];
    if year < last_knot {
        return corrected_spline(year).0;
    }
    // Use the left limits at the final knot even if the published rounded
    // coefficients do not give exactly the same result from the right.
    let left = ((a3 + a2) + a1)
        + a0
        + tidal_correction(
            last_knot,
            acceleration,
            HISTORICAL_SPLINE_TIDAL_ACCELERATION,
        );
    let left_rate = (3.0 * a3 + 2.0 * a2 + a1) / (last_knot - start)
        + tidal_correction_rate(
            last_knot,
            acceleration,
            HISTORICAL_SPLINE_TIDAL_ACCELERATION,
        );
    let span = annual_start - last_knot;
    hermite(
        (year - last_knot) / span,
        left,
        ANNUAL[0],
        left_rate * span,
        (ANNUAL[1] - ANNUAL[0]) * span,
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
        assert_eq!(base_delta_t(1972.0), 42.2294859);
    }

    #[test]
    fn de441_adjusts_each_historical_source_and_preserves_annual_values() {
        let de441 = |year| adjusted_delta_t(year, DE441_TIDAL_ACCELERATION);
        for (year, expected) in [
            (-1000.0, 25_376.76722423501),
            (-820.0, 22_237.81989967564),
            (-720.0, 20_447.47080356269),
            (0.0, 10_481.71044940205),
            (1800.0, 18.622448672448),
        ] {
            assert!((de441(year) - expected).abs() < 1e-9, "{year}");
        }
        for year in [-820.0, -720.0, 1950.0, 1953.0] {
            let value = de441(year);
            assert!((de441(year - 1e-8) - value).abs() < 1e-6, "{year}");
            assert!((de441(year + 1e-8) - value).abs() < 1e-6, "{year}");
            let h = 1e-4;
            let left = (3.0 * value - 4.0 * de441(year - h) + de441(year - 2.0 * h)) / (2.0 * h);
            let right = (-3.0 * value + 4.0 * de441(year + h) - de441(year + 2.0 * h)) / (2.0 * h);
            assert!((left - right).abs() < 1e-6, "{year}: {left} vs {right}");
        }
        assert_eq!(de441(1953.0), 30.0);
        for quarter in (1953 * 4)..=(2200 * 4) {
            let year = f64::from(quarter) / 4.0;
            assert_eq!(de441(year), base_delta_t(year), "{year}");
        }
    }

    #[test]
    fn de442_uses_the_unadjusted_historical_baseline() {
        let eph = Ephemeris::from_backend(crate::Source::Spk(Vec::new()), JplRelease::De442);
        for year in [-1000, -720, 1800, 1950, 1953, 2000] {
            let jd = JulianDate::from_parts(january_first(year), 0.0).unwrap();
            assert_eq!(eph.delta_t_seconds(jd), base_delta_t(decimal_year(jd)));
        }
    }

    #[test]
    fn future_delta_t_matches_taiyin_and_joins_smoothly() {
        for (year, expected) in [
            (2025.5, 69.122116143750006),
            (2026.0, 69.11),
            (2027.0, 69.3090088),
            (2027.978082191781, 69.502062),
            (2050.0, 75.12918044167697),
            (2100.0, 95.94877435888078),
            (2200.0, 167.13572676517316),
            (2500.0, 855.8079820551554),
            (2800.0, 2591.81562783489),
            (3000.0, 4266.494523492896),
        ] {
            assert!((base_delta_t(year) - expected).abs() < 1e-10, "{year}");
        }
        for year in [2026.0, 2027.0, 2027.978082191781, 2227.978082191781] {
            let h = 1e-5;
            let center = base_delta_t(year);
            let left = (center - base_delta_t(year - h)) / h;
            let right = (base_delta_t(year + h) - center) / h;
            assert!((left - right).abs() < 2e-5, "{year}");
        }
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
