//! The mixed Julian/Gregorian civil-date conversion in Taiyin's time.cpp.

use crate::{Error, JulianDate};

/// Calendar coordinates on the caller's time scale, not necessarily UTC.
/// Years use astronomical numbering (year 0 is 1 BCE). The calendar is
/// Julian through 1582-10-04 and Gregorian from 1582-10-15.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CalendarDateTime {
    pub year: i32,
    pub month: u8,
    pub day: u8,
    pub hour: u8,
    pub minute: u8,
    pub second: f64,
}

impl JulianDate {
    /// Convert calendar coordinates without mixing a large day number with
    /// its time-of-day fraction. Reject invalid dates and the omitted dates
    /// of the 1582 reform. Use `UtcDateTime` for UTC leap-second labels.
    pub fn from_calendar(date: CalendarDateTime) -> Result<Self, Error> {
        let CalendarDateTime {
            year,
            month,
            day,
            hour,
            minute,
            second,
        } = date;
        let gregorian = (year, month, day) >= (1582, 10, 15);
        let leap = year % 4 == 0 && (!gregorian || year % 100 != 0 || year % 400 == 0);
        let month_days = match month {
            2 => 28 + u8::from(leap),
            4 | 6 | 9 | 11 => 30,
            1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
            _ => 0,
        };
        if day == 0
            || day > month_days
            || hour >= 24
            || minute >= 60
            || !(0.0..60.0).contains(&second)
            || (year == 1582 && month == 10 && (5..15).contains(&day))
        {
            return Err(Error::InvalidEpoch);
        }
        let y = i64::from(year) - i64::from(month <= 2);
        let m = i64::from(month) + if month <= 2 { 12 } else { 0 };
        let century = y / 100;
        let b = if gregorian {
            2 - century + century / 4
        } else {
            0
        };
        let whole =
            (1461 * (y + 4716)).div_euclid(4) + (306001 * (m + 1)) / 10000 + i64::from(day) + b
                - 1525;
        let hour = f64::from(hour) + (f64::from(minute) + second / 60.0) / 60.0;
        let fraction = 0.5 + hour / 24.0;
        let carry = fraction.floor();
        Self::from_parts(whole + carry as i64, fraction - carry)
    }

    /// Inverse of [Self::from_calendar]; the result uses the input time scale.
    pub fn to_calendar(self) -> CalendarDateTime {
        let (z, fraction) = self.parts();
        let f = fraction + 0.5;
        let z = z + f.floor() as i64;
        let a = if z >= 2_299_161 {
            let alpha = ((4 * z - 7_468_865) / 146_097).max(0);
            z + 1 + alpha - alpha / 4
        } else {
            z
        };
        let b = a + 1524;
        let c = (40 * b - 4884).div_euclid(14610);
        let d = (1461 * c).div_euclid(4);
        let e = ((b - d) * 10000).div_euclid(306001);
        let month = if e < 14 { e - 1 } else { e - 13 };
        let mut seconds = (f - f.floor()) * 86400.0;
        let hour = (seconds / 3600.0).floor() as u8;
        seconds -= f64::from(hour) * 3600.0;
        let minute = (seconds / 60.0).floor() as u8;
        CalendarDateTime {
            year: (if month > 2 { c - 4716 } else { c - 4715 }) as i32,
            month: month as u8,
            day: (b - d - (306001 * e).div_euclid(10000)) as u8,
            hour,
            minute,
            second: seconds - f64::from(minute) * 60.0,
        }
    }
}
