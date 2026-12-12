//! The post-1972 UTC civil clock. UTC is not a uniformly ticking Julian date.

use std::{fs, path::Path};

use super::{JulianDate, DAY};
use crate::Error;

pub(super) const TT_MINUS_TAI: f64 = 32.184;
const NTP_EPOCH_MJD: i64 = 15_020;
const UTC_START_MJD: i64 = 41_317; // 1972-01-01
const NANOS_PER_SECOND: u64 = 1_000_000_000;

/// A nanosecond-resolution UTC civil label, including `23:59:60` on a
/// positive leap-second day. Uses the proleptic Gregorian calendar. The
/// leap-second table, not this value alone, determines which labels exist.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct UtcDateTime {
    pub(super) mjd: i64,
    nanos_of_day: u64,
}

impl UtcDateTime {
    /// Construct a label; validate it against a [`LeapSeconds`] table when
    /// converting. `second` can be fractional and must be in `[0, 60)` except
    /// at 23:59, when `[60, 61)` is also syntactically valid. The fraction
    /// rounds to the nearest nanosecond without carrying to a new label.
    pub fn new(
        year: i32,
        month: u8,
        day: u8,
        hour: u8,
        minute: u8,
        second: f64,
    ) -> Result<Self, Error> {
        if !(1..=9999).contains(&year)
            || !(1..=12).contains(&month)
            || day == 0
            || day > month_length(year, month)
            || hour >= 24
            || minute >= 60
            || !(0.0..if hour == 23 && minute == 59 {
                61.0
            } else {
                60.0
            })
                .contains(&second)
        {
            return Err(Error::InvalidUtcDateTime);
        }
        let whole = second as u64;
        let fraction = ((second - whole as f64) * NANOS_PER_SECOND as f64).round() as u64;
        let whole = 3600 * u64::from(hour) + 60 * u64::from(minute) + whole;
        Ok(Self {
            mjd: gregorian_mjd(year, month, day),
            nanos_of_day: whole * NANOS_PER_SECOND + fraction.min(NANOS_PER_SECOND - 1),
        })
    }

    /// `(year, month, day, hour, minute, second)`, retaining a leap second.
    pub fn calendar_parts(self) -> (i32, u8, u8, u8, u8, f64) {
        let (y, m, d) = mjd_gregorian(self.mjd);
        let whole = self.nanos_of_day / NANOS_PER_SECOND;
        let fraction = (self.nanos_of_day % NANOS_PER_SECOND) as f64 / NANOS_PER_SECOND as f64;
        if whole == 86_400 {
            return (y, m, d, 23, 59, 60.0 + fraction);
        }
        (
            y,
            m,
            d,
            (whole / 3600) as u8,
            (whole / 60 % 60) as u8,
            (whole % 60) as f64 + fraction,
        )
    }

    pub(super) fn elapsed(self) -> f64 {
        self.nanos_of_day as f64 / NANOS_PER_SECOND as f64
    }

    pub(super) fn midnight(mjd: i64) -> Self {
        Self {
            mjd,
            nanos_of_day: 0,
        }
    }

    pub(super) fn from_elapsed(mjd: i64, elapsed: f64, day_seconds: f64) -> Self {
        // The enclosing split-JD bracket decides the civil day. Even after
        // rounding, never return the excluded end as a label on that day.
        let elapsed = (elapsed * NANOS_PER_SECOND as f64).round() as u64;
        Self {
            mjd,
            nanos_of_day: elapsed.min(day_seconds as u64 * NANOS_PER_SECOND - 1),
        }
    }

    // Nominal 86,400-second clock for the explicitly estimated UTC path.
    // Never collapse a leap-second label onto the following midnight.
    pub(super) fn estimated_ut1(self) -> Result<JulianDate, Error> {
        let elapsed = self.elapsed();
        if elapsed >= DAY {
            return Err(Error::UtcLeapSecondCannotEstimate);
        }
        mjd_midnight(self.mjd)?.add_seconds(elapsed)
    }

    pub(super) fn tai_at_offset(self, offset: i32) -> Result<JulianDate, Error> {
        mjd_midnight(self.mjd)?.add_seconds(f64::from(offset) + self.elapsed())
    }

    pub(super) fn from_estimated_ut1(ut1: JulianDate) -> Result<Self, Error> {
        let (day, fraction) = ut1.parts();
        let on_second_half = fraction >= 0.5;
        let mjd = day - 2_400_001 + i64::from(on_second_half);
        if !civil_mjd(mjd) {
            return Err(Error::InvalidUtcDateTime);
        }
        let elapsed = (if on_second_half {
            fraction - 0.5
        } else {
            fraction + 0.5
        }) * DAY;
        Ok(Self::from_elapsed(mjd, elapsed, DAY))
    }
}

#[derive(Clone, Debug)]
struct Leap {
    mjd: i64,
    tai_minus_utc: i32,
    tai_start: JulianDate,
}

/// An explicitly supplied `leap-seconds.list`. Coverage starts at the first
/// record (no earlier than 1972) and ends at the exclusive `#@` expiration.
/// Before 1972, UTC had rate offsets and is not supported by this table.
#[derive(Clone, Debug)]
pub struct LeapSeconds {
    entries: Vec<Leap>,
    expires_mjd: i64,
    expires_tai: JulianDate,
}

impl LeapSeconds {
    pub fn load(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::from_iers_list(&fs::read_to_string(path)?)
    }

    /// Parse the IERS/NTP list syntax. The file's optional checksum is not
    /// checked; load the file from a trusted source.
    pub fn from_iers_list(text: &str) -> Result<Self, Error> {
        let mut entries: Vec<Leap> = Vec::new();
        let mut expires_mjd = None;
        for line in text.lines().map(str::trim).filter(|s| !s.is_empty()) {
            if let Some(expiry) = line.strip_prefix("#@") {
                if expires_mjd.is_some() {
                    return Err(Error::InvalidLeapSecondTable("duplicate expiration"));
                }
                expires_mjd = Some(parse_ntp_midnight(expiry.trim())?);
            } else if !line.starts_with('#') {
                let mut fields = line.split('#').next().unwrap_or("").split_whitespace();
                let mjd = parse_ntp_midnight(fields.next().unwrap_or(""))?;
                let tai_minus_utc: i32 = fields
                    .next()
                    .unwrap_or("")
                    .parse()
                    .map_err(|_| Error::InvalidLeapSecondTable("invalid TAI−UTC offset"))?;
                if fields.next().is_some() || i64::from(tai_minus_utc).abs() >= 43_200 {
                    return Err(Error::InvalidLeapSecondTable("invalid TAI−UTC record"));
                }
                if entries.last().is_some_and(|prev| {
                    mjd <= prev.mjd || (tai_minus_utc - prev.tai_minus_utc).abs() != 1
                }) {
                    return Err(Error::InvalidLeapSecondTable(
                        "transitions must be ordered and change by one second",
                    ));
                }
                let tai_start = mjd_midnight(mjd)?.add_seconds(f64::from(tai_minus_utc))?;
                entries.push(Leap {
                    mjd,
                    tai_minus_utc,
                    tai_start,
                });
            }
        }
        let expires_mjd =
            expires_mjd.ok_or(Error::InvalidLeapSecondTable("missing #@ expiration"))?;
        let last = entries
            .last()
            .ok_or(Error::InvalidLeapSecondTable("no transitions"))?;
        if expires_mjd <= last.mjd {
            return Err(Error::InvalidLeapSecondTable(
                "expiration must follow the last transition",
            ));
        }
        let expires_tai = mjd_midnight(expires_mjd)?.add_seconds(f64::from(last.tai_minus_utc))?;
        Ok(Self {
            entries,
            expires_mjd,
            expires_tai,
        })
    }

    /// First known UTC label and exclusive expiration at midnight.
    pub fn coverage(&self) -> (UtcDateTime, UtcDateTime) {
        (
            UtcDateTime::midnight(self.entries[0].mjd),
            UtcDateTime::midnight(self.expires_mjd),
        )
    }

    pub fn tai_minus_utc_seconds(&self, utc: UtcDateTime) -> Result<i32, Error> {
        self.validate(utc).map(|(offset, _)| offset)
    }

    pub fn utc_to_tai(&self, utc: UtcDateTime) -> Result<JulianDate, Error> {
        let offset = self.tai_minus_utc_seconds(utc)?;
        utc.tai_at_offset(offset)
    }

    pub fn tai_to_utc(&self, tai: JulianDate) -> Result<UtcDateTime, Error> {
        let (mjd, tai_midnight, length) = self.day_at_tai(tai)?;
        Ok(UtcDateTime::from_elapsed(
            mjd,
            tai.seconds_since(tai_midnight),
            length,
        ))
    }

    pub(super) fn day_at_tai(&self, tai: JulianDate) -> Result<(i64, JulianDate, f64), Error> {
        let upper = self.entries.partition_point(|row| row.tai_start <= tai);
        if upper == 0 || tai >= self.expires_tai {
            return Err(Error::LeapSecondsOutOfCoverage);
        }
        let row = &self.entries[upper - 1];
        let offset = f64::from(row.tai_minus_utc);
        let nominal = tai.add_seconds(-offset)?;
        let (day, frac) = nominal.parts();
        let exclusive = self
            .entries
            .get(upper)
            .map_or(self.expires_mjd, |next| next.mjd);
        // A positive leap second has a nominal label on the following day
        // but is still before its TAI start; retain it on the previous day.
        let mut mjd = (day - 2_400_001 + i64::from(frac >= 0.5)).clamp(row.mjd, exclusive - 1);
        let mut tai_midnight = mjd_midnight(mjd)?.add_seconds(offset)?;
        if tai < tai_midnight && mjd > row.mjd {
            mjd -= 1;
            tai_midnight = mjd_midnight(mjd)?.add_seconds(offset)?;
        } else if mjd + 1 < exclusive {
            let next = mjd_midnight(mjd + 1)?.add_seconds(offset)?;
            if tai >= next {
                mjd += 1;
                tai_midnight = next;
            }
        }
        Ok((mjd, tai_midnight, self.day(mjd)?.1))
    }

    pub fn utc_to_tt(&self, utc: UtcDateTime) -> Result<JulianDate, Error> {
        tai_to_tt(self.utc_to_tai(utc)?)
    }

    pub fn tt_to_utc(&self, tt: JulianDate) -> Result<UtcDateTime, Error> {
        self.tai_to_utc(tt_to_tai(tt)?)
    }

    pub(super) fn validate(&self, utc: UtcDateTime) -> Result<(i32, f64), Error> {
        let (offset, length) = self.day(utc.mjd)?;
        if utc.nanos_of_day >= length as u64 * NANOS_PER_SECOND {
            return Err(Error::InvalidUtcDateTime);
        }
        Ok((offset, length))
    }

    pub(super) fn day(&self, mjd: i64) -> Result<(i32, f64), Error> {
        let i = self.entries.partition_point(|row| row.mjd <= mjd);
        if i == 0 || mjd >= self.expires_mjd {
            return Err(Error::LeapSecondsOutOfCoverage);
        }
        let offset = self.entries[i - 1].tai_minus_utc;
        let change = self
            .entries
            .get(i)
            .filter(|row| row.mjd == mjd + 1)
            .map_or(0, |next| next.tai_minus_utc - offset);
        Ok((offset, DAY + f64::from(change)))
    }
}

/// Convert continuous TAI to TT (TAI + 32.184 seconds), without a table.
pub fn tai_to_tt(tai: JulianDate) -> Result<JulianDate, Error> {
    tai.add_seconds(TT_MINUS_TAI)
}

/// Convert continuous TT to TAI (TT − 32.184 seconds), without a table.
pub fn tt_to_tai(tt: JulianDate) -> Result<JulianDate, Error> {
    tt.add_seconds(-TT_MINUS_TAI)
}

pub(super) fn mjd_midnight(mjd: i64) -> Result<JulianDate, Error> {
    JulianDate::from_parts(mjd + 2_400_000, 0.5)
}

pub(super) fn civil_mjd(mjd: i64) -> bool {
    (gregorian_mjd(1, 1, 1)..=gregorian_mjd(9999, 12, 31)).contains(&mjd)
}

fn parse_ntp_midnight(field: &str) -> Result<i64, Error> {
    let ntp: i64 = field
        .parse()
        .map_err(|_| Error::InvalidLeapSecondTable("invalid NTP timestamp"))?;
    let mjd = ntp / 86_400 + NTP_EPOCH_MJD;
    if ntp % 86_400 != 0 || mjd < UTC_START_MJD || !civil_mjd(mjd) {
        return Err(Error::InvalidLeapSecondTable(
            "expected a UTC midnight from 1972 onward",
        ));
    }
    Ok(mjd)
}

fn month_length(y: i32, m: u8) -> u8 {
    match m {
        2 if y % 4 == 0 && (y % 100 != 0 || y % 400 == 0) => 29,
        2 => 28,
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    }
}

// Integer Gregorian calendar conversions; input years are positive.
fn gregorian_mjd(y: i32, m: u8, d: u8) -> i64 {
    let m = i64::from(m);
    let a = (14 - m) / 12;
    let y = i64::from(y) + 4800 - a;
    let m = m + 12 * a - 3;
    i64::from(d) + (153 * m + 2) / 5 + 365 * y + y / 4 - y / 100 + y / 400 - 2_432_046
}

fn mjd_gregorian(mjd: i64) -> (i32, u8, u8) {
    let a = mjd + 2_400_001 + 32_044;
    let b = (4 * a + 3) / 146_097;
    let c = a - (146_097 * b) / 4;
    let y = (4 * c + 3) / 1461;
    let e = c - (1461 * y) / 4;
    let m = (5 * e + 2) / 153;
    (
        (100 * b + y - 4800 + m / 10) as i32,
        (m + 3 - 12 * (m / 10)) as u8,
        (e - (153 * m + 2) / 5 + 1) as u8,
    )
}
