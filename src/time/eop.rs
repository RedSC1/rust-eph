//! Explicit finals2000A Bulletin A UT1−UTC, without extrapolation.

use std::{fs, path::Path};

use super::utc::{civil_mjd, mjd_midnight};
use super::{tai_to_tt, tt_to_tai, JulianDate, LeapSeconds, UtcDateTime, DAY};
use crate::Error;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dut1Sample {
    /// UT1 − UTC in seconds, with the UTC step at the end of a leap day.
    pub seconds: f64,
    /// At least one daily sample used for this result was a prediction.
    pub predicted: bool,
}

#[derive(Clone, Debug)]
struct DailyDut1 {
    mjd: i64,
    ut1: JulianDate,
    dut1: Dut1Sample,
}

/// Daily UT1 data loaded explicitly from the Bulletin A columns of an IERS
/// `finals2000A` file. Predictions are accepted and identified in `dut1`.
/// This table does not load polar motion, LOD, or celestial pole offsets.
#[derive(Clone, Debug)]
pub struct EopTable {
    rows: Vec<DailyDut1>,
}

impl EopTable {
    pub fn load_finals2000a(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::from_finals2000a(&fs::read_to_string(path)?)
    }

    /// Parse midnight MJD, the Bulletin A I/P flag and UT1−UTC. Rows without
    /// any DUT1 are skipped; other EOP columns are not required. Duplicate
    /// or out-of-order midnight records containing DUT1 are invalid.
    pub fn from_finals2000a(text: &str) -> Result<Self, Error> {
        let mut rows: Vec<DailyDut1> = Vec::new();
        for (i, line) in text.lines().enumerate() {
            if line.trim().is_empty() || line.trim_start().starts_with('#') {
                continue;
            }
            let invalid = |reason| Error::InvalidEopFile {
                line: i + 1,
                reason,
            };
            let mjd_field = line
                .get(7..15)
                .ok_or_else(|| invalid("missing midnight MJD"))?;
            let mjd: f64 = mjd_field
                .trim()
                .parse()
                .map_err(|_| invalid("invalid MJD"))?;
            if !mjd.is_finite() || mjd.fract() != 0.0 || !civil_mjd(mjd as i64) {
                return Err(invalid("expected a UTC midnight MJD"));
            }
            let mjd = mjd as i64;
            let bytes = line.as_bytes();
            let flag = bytes.get(57).copied().unwrap_or(b' ');
            if flag == b' '
                && bytes[58.min(bytes.len())..68.min(bytes.len())]
                    .iter()
                    .all(u8::is_ascii_whitespace)
            {
                continue;
            }
            let dut1_field = line
                .get(58..68)
                .ok_or_else(|| invalid("truncated UT1−UTC field"))?;
            let seconds: f64 = dut1_field
                .trim()
                .parse()
                .map_err(|_| invalid("invalid UT1−UTC"))?;
            if !seconds.is_finite() || !matches!(flag, b'I' | b'P') {
                return Err(invalid("expected finite UT1−UTC with an I or P flag"));
            }
            let ut1 = mjd_midnight(mjd)?.add_seconds(seconds)?;
            if rows
                .last()
                .is_some_and(|prev| mjd <= prev.mjd || ut1 <= prev.ut1)
            {
                return Err(invalid("daily records must be strictly ordered"));
            }
            rows.push(DailyDut1 {
                mjd,
                ut1,
                dut1: Dut1Sample {
                    seconds,
                    predicted: flag == b'P',
                },
            });
        }
        if rows.is_empty() {
            return Err(Error::InvalidEopFile {
                line: 0,
                reason: "no daily UT1−UTC values",
            });
        }
        Ok(Self { rows })
    }

    /// First and last daily UTC samples, inclusive. There can be gaps in
    /// between; leap-second coverage is checked separately when converting.
    pub fn coverage(&self) -> (UtcDateTime, UtcDateTime) {
        (
            UtcDateTime::midnight(self.rows[0].mjd),
            UtcDateTime::midnight(self.rows[self.rows.len() - 1].mjd),
        )
    }

    pub fn dut1(&self, utc: UtcDateTime, leaps: &LeapSeconds) -> Result<Dut1Sample, Error> {
        let (_, length) = leaps.validate(utc)?;
        self.sample_at_day(utc.mjd, utc.elapsed(), length)
            .map(|(_, dut1)| dut1)
    }

    pub fn utc_to_ut1(&self, utc: UtcDateTime, leaps: &LeapSeconds) -> Result<JulianDate, Error> {
        let (_, length) = leaps.validate(utc)?;
        self.sample_at_day(utc.mjd, utc.elapsed(), length)
            .map(|(ut1, _)| ut1)
    }

    pub(super) fn sample_at_day(
        &self,
        mjd: i64,
        elapsed: f64,
        length: f64,
    ) -> Result<(JulianDate, Dut1Sample), Error> {
        let (left, right) = self.utc_bracket(mjd, elapsed)?;
        if let Some(right) = right {
            let correction = continuous_change(left, right, length) * (elapsed / length);
            let sample = Dut1Sample {
                seconds: left.dut1.seconds + correction,
                predicted: left.dut1.predicted || right.dut1.predicted,
            };
            Ok((left.ut1.add_seconds(elapsed + correction)?, sample))
        } else {
            Ok((left.ut1, left.dut1))
        }
    }

    /// Invert the same linear UT1−TAI interpolation by locating the two
    /// bounding UT1 midnights. A leap second is returned as a UTC label,
    /// not folded onto the first second of the next day.
    pub fn ut1_to_utc(&self, ut1: JulianDate, leaps: &LeapSeconds) -> Result<UtcDateTime, Error> {
        let (mjd, elapsed, _, length) = self.day_at_ut1(ut1, leaps)?;
        Ok(UtcDateTime::from_elapsed(mjd, elapsed, length))
    }

    // MJD, elapsed SI seconds, TAI−UTC offset and the civil day's length.
    fn day_at_ut1(
        &self,
        ut1: JulianDate,
        leaps: &LeapSeconds,
    ) -> Result<(i64, f64, i32, f64), Error> {
        let i = self.rows.partition_point(|r| r.ut1 < ut1);
        let right = self.rows.get(i).ok_or(Error::EopOutOfCoverage)?;
        if right.ut1 == ut1 {
            let (offset, length) = leaps.day(right.mjd)?;
            return Ok((right.mjd, 0.0, offset, length));
        }
        let left = self.previous_day(i)?;
        let (offset, length) = leaps.day(left.mjd)?;
        let elapsed =
            ut1.seconds_since(left.ut1) / (1.0 + continuous_change(left, right, length) / length);
        Ok((left.mjd, elapsed, offset, length))
    }

    /// Observed/predicted UT1 path, not the ephemeris's historical ΔT model.
    pub fn tt_to_ut1(&self, tt: JulianDate, leaps: &LeapSeconds) -> Result<JulianDate, Error> {
        let tai = tt_to_tai(tt)?;
        let (mjd, midnight, length) = leaps.day_at_tai(tai)?;
        self.sample_at_day(mjd, tai.seconds_since(midnight), length)
            .map(|(ut1, _)| ut1)
    }

    /// Observed/predicted UT1 path, not the ephemeris's historical ΔT model.
    pub fn ut1_to_tt(&self, ut1: JulianDate, leaps: &LeapSeconds) -> Result<JulianDate, Error> {
        let (mjd, elapsed, offset, _) = self.day_at_ut1(ut1, leaps)?;
        tai_to_tt(mjd_midnight(mjd)?.add_seconds(f64::from(offset) + elapsed)?)
    }

    fn utc_bracket(
        &self,
        mjd: i64,
        elapsed: f64,
    ) -> Result<(&DailyDut1, Option<&DailyDut1>), Error> {
        let i = self.rows.partition_point(|r| r.mjd < mjd);
        let left = self
            .rows
            .get(i)
            .filter(|r| r.mjd == mjd)
            .ok_or(Error::EopOutOfCoverage)?;
        if elapsed == 0.0 {
            return Ok((left, None));
        }
        let right = self
            .rows
            .get(i + 1)
            .filter(|r| r.mjd == mjd + 1)
            .ok_or(Error::EopOutOfCoverage)?;
        Ok((left, Some(right)))
    }

    fn previous_day(&self, right: usize) -> Result<&DailyDut1, Error> {
        right
            .checked_sub(1)
            .map(|i| &self.rows[i])
            .filter(|left| self.rows[right].mjd == left.mjd + 1)
            .ok_or(Error::EopOutOfCoverage)
    }
}

fn continuous_change(left: &DailyDut1, right: &DailyDut1, length: f64) -> f64 {
    // The observed DUT1 jumps by the change in TAI−UTC. Remove that jump
    // before interpolation, accounting for the actual length of the day.
    (right.dut1.seconds - left.dut1.seconds) - (length - DAY)
}
