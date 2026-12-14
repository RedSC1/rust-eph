//! Explicit finals2000A Earth orientation, without extrapolation.

use std::{fs, path::Path};

use super::utc::{civil_mjd, mjd_midnight};
use super::{tai_to_tt, tt_to_tai, JulianDate, LeapSeconds, UtcDateTime, DAY};
use crate::Error;

const ARCSEC: f64 = crate::frames::ARCSEC;
const SP_PER_CENTURY: f64 = -47e-6 * ARCSEC;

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
    // xp, yp, LOD, dX, dY, in radians or seconds after decoding.
    orientation: [Option<f64>; 5],
    orientation_predicted: bool,
}

/// Full sample from IERS finals2000A. Angles are in radians, times in seconds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EarthOrientationSample {
    pub dut1: Dut1Sample,
    pub xp_rad: f64,
    pub yp_rad: f64,
    pub tio_locator_rad: f64,
    pub lod_seconds: f64,
    pub dx_rad: f64,
    pub dy_rad: f64,
    /// At least one contributing DUT1, polar-motion or CIP sample is predicted.
    pub predicted: bool,
}

pub(crate) struct EarthOrientationMotion {
    pub(crate) sample: EarthOrientationSample,
    pub(crate) polar_rate_per_day: [f64; 3],
    pub(crate) dut1_rate_per_day: f64,
    pub(crate) lod_rate_per_day: f64,
}

/// Daily orientation records. DUT1-only conversions remain available when
/// polar motion, LOD, or celestial pole offsets are not supplied.
#[derive(Clone, Debug)]
pub struct EopTable {
    rows: Vec<DailyDut1>,
}

impl EopTable {
    pub fn load_finals2000a(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::from_finals2000a(&fs::read_to_string(path)?)
    }

    /// Parse Bulletin A DUT1, polar motion and LOD. For dX/dY, prefer the
    /// Bulletin B pair when present, otherwise use the Bulletin A pair.
    /// Rows without DUT1 are skipped; the other columns can be absent.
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
            let field = |start: usize, end: usize, unit: f64| -> Result<Option<f64>, Error> {
                let Some(s) = line.get(start..end.min(line.len())) else {
                    return Ok(None);
                };
                let s = s.trim();
                if s.is_empty() {
                    return Ok(None);
                }
                let v: f64 = s
                    .parse()
                    .map_err(|_| invalid("invalid orientation column"))?;
                if end > line.len() || !v.is_finite() {
                    return Err(invalid("truncated or nonfinite orientation column"));
                }
                Ok(Some(v * unit))
            };
            // USNO readme.finals2000A: B 135–154 contains polar motion, not dX/dY.
            let dx_b = field(165, 175, ARCSEC / 1000.0)?;
            let dy_b = field(175, 185, ARCSEC / 1000.0)?;
            let final_cip = dx_b.is_some() && dy_b.is_some();
            let (dx, dy) = if final_cip {
                (dx_b, dy_b)
            } else {
                (
                    field(97, 106, ARCSEC / 1000.0)?,
                    field(116, 125, ARCSEC / 1000.0)?,
                )
            };
            rows.push(DailyDut1 {
                mjd,
                ut1,
                dut1: Dut1Sample {
                    seconds,
                    predicted: flag == b'P',
                },
                orientation: [
                    field(18, 27, ARCSEC)?,
                    field(37, 46, ARCSEC)?,
                    field(79, 86, 1e-3)?,
                    dx,
                    dy,
                ],
                orientation_predicted: flag == b'P'
                    || bytes.get(16) == Some(&b'P')
                    || (!final_cip && bytes.get(95) == Some(&b'P')),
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

    /// Return a complete EOP sample, without treating absent fields as zero.
    pub fn earth_orientation(
        &self,
        utc: UtcDateTime,
        leaps: &LeapSeconds,
    ) -> Result<EarthOrientationSample, Error> {
        let (_, length) = leaps.validate(utc)?;
        let (a, b) = self.utc_bracket(utc.mjd, utc.elapsed())?;
        self.orientation_at(a, b, utc.elapsed(), length)
    }

    fn orientation_at(
        &self,
        a: &DailyDut1,
        b: Option<&DailyDut1>,
        elapsed: f64,
        length: f64,
    ) -> Result<EarthOrientationSample, Error> {
        let first = full_orientation(a)?;
        let (values, predicted) = if let Some(b) = b {
            let next = full_orientation(b)?;
            (
                std::array::from_fn(|i| first[i] + (next[i] - first[i]) * (elapsed / length)),
                a.orientation_predicted || b.orientation_predicted,
            )
        } else {
            (first, a.orientation_predicted)
        };
        let [xp_rad, yp_rad, lod_seconds, dx_rad, dy_rad] = values;
        let (_, dut1) = self.sample_at_day(a.mjd, elapsed, length)?;
        Ok(EarthOrientationSample {
            dut1,
            xp_rad,
            yp_rad,
            lod_seconds,
            dx_rad,
            dy_rad,
            tio_locator_rad: sp(a.mjd, elapsed / length),
            predicted,
        })
    }

    pub(crate) fn orientation_motion(
        &self,
        utc: UtcDateTime,
        leaps: &LeapSeconds,
    ) -> Result<EarthOrientationMotion, Error> {
        let (_, length) = leaps.validate(utc)?;
        let (at, next) = self.utc_bracket(utc.mjd, utc.elapsed())?;
        let sample = self.orientation_at(at, next, utc.elapsed(), length)?;
        let (a, b, length) = if let Some(next) = next {
            (at, next, length)
        } else {
            let index = self.rows.partition_point(|r| r.mjd < at.mjd);
            if let Some(next) = self
                .rows
                .get(index + 1)
                .filter(|next| next.mjd == at.mjd + 1)
            {
                (at, next, length)
            } else {
                let prev = self.previous_day(index)?;
                (prev, at, leaps.day(prev.mjd)?.1)
            }
        };
        let first = full_orientation(a)?;
        let last = full_orientation(b)?;
        let inv_days = DAY / length;
        Ok(EarthOrientationMotion {
            sample: EarthOrientationSample {
                predicted: sample.predicted || a.orientation_predicted || b.orientation_predicted,
                ..sample
            },
            polar_rate_per_day: [
                (last[0] - first[0]) * inv_days,
                (last[1] - first[1]) * inv_days,
                (sp(b.mjd, 0.0) - sp(a.mjd, 0.0)) * inv_days,
            ],
            dut1_rate_per_day: continuous_change(a, b, length) * inv_days,
            lod_rate_per_day: (last[2] - first[2]) * inv_days,
        })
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

fn full_orientation(row: &DailyDut1) -> Result<[f64; 5], Error> {
    let [Some(x), Some(y), Some(lod), Some(dx), Some(dy)] = row.orientation else {
        return Err(Error::IncompleteEarthOrientation);
    };
    Ok([x, y, lod, dx, dy])
}

fn sp(mjd: i64, fraction: f64) -> f64 {
    SP_PER_CENTURY * ((mjd as f64 - 51_544.5 + fraction) / 36_525.0)
}

fn continuous_change(left: &DailyDut1, right: &DailyDut1, length: f64) -> f64 {
    // The observed DUT1 jumps by the change in TAI−UTC. Remove that jump
    // before interpolation, accounting for the actual length of the day.
    (right.dut1.seconds - left.dut1.seconds) - (length - DAY)
}
