//! Per-ephemeris UTC convenience policy. Explicit table conversions stay strict.

use std::sync::Arc;

use super::{tai_to_tt, tdb_from_tt, Dut1Sample, EopTable, JulianDate, LeapSeconds, UtcDateTime};
use crate::{Ephemeris, Error};

#[cfg(test)]
mod tests;

#[derive(Default)]
pub(crate) struct UtcPolicy {
    leaps: Option<Arc<LeapSeconds>>,
    eop: Option<Arc<EopTable>>,
    allow_estimate: bool,
}

/// Why a requested observed/predicted UTC conversion could not be made.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum UtcEstimateReason {
    MissingEopTable,
    EopOutOfCoverage,
    MissingLeapSecondTable,
    LeapSecondsOutOfCoverage,
}

impl UtcEstimateReason {
    fn for_error(error: &Error) -> Option<Self> {
        Some(match error {
            Error::MissingEopTable => Self::MissingEopTable,
            Error::EopOutOfCoverage => Self::EopOutOfCoverage,
            Error::MissingLeapSecondTable => Self::MissingLeapSecondTable,
            Error::LeapSecondsOutOfCoverage => Self::LeapSecondsOutOfCoverage,
            _ => return None,
        })
    }
}

/// Time-scale provenance, separate from an ephemeris position or search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum UtcTimeSource {
    /// Bulletin A, which can be observed or predicted; see `dut1.predicted`.
    Eop {
        dut1: Dut1Sample,
        tai_minus_utc_seconds: i32,
    },
    /// The clock label was treated as nominal UT1, not as measured UTC.
    EstimatedDeltaT(UtcEstimateReason),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UtcConversion<T> {
    pub value: T,
    pub source: UtcTimeSource,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UtcTimeScales {
    /// The original civil input, not necessarily a resolved UTC instant.
    pub utc: UtcDateTime,
    /// Only provided on the EOP route. TT on the estimate route is derived
    /// from nominal UT1 and could disagree with independently resolved TAI.
    pub tai: Option<JulianDate>,
    pub tt: JulianDate,
    pub ut1: JulianDate,
    /// TDB using the instance's selected TT/TDB model, as in position calls.
    pub tdb: JulianDate,
    pub delta_t_seconds: f64,
    pub source: UtcTimeSource,
}

impl Ephemeris {
    pub(crate) fn precise_observer_time(
        &self,
        utc: UtcDateTime,
    ) -> Result<(JulianDate, JulianDate, super::EarthOrientationMotion), Error> {
        let eop = self
            .utc_policy
            .eop
            .as_deref()
            .ok_or(Error::MissingEopTable)?;
        let leaps = self
            .utc_policy
            .leaps
            .as_deref()
            .ok_or(Error::MissingLeapSecondTable)?;
        let motion = eop.orientation_motion(utc, leaps)?;
        Ok((eop.utc_to_ut1(utc, leaps)?, leaps.utc_to_tt(utc)?, motion))
    }

    /// Attach explicitly loaded tables, or pass `None` to remove either one.
    /// The data is immutable and can be shared by multiple instances.
    pub fn set_utc_tables(&mut self, leaps: Option<Arc<LeapSeconds>>, eop: Option<Arc<EopTable>>) {
        self.utc_policy.leaps = leaps;
        self.utc_policy.eop = eop;
    }

    /// Default: `false`. Opt in to nominal UT1 plus historical ΔT when
    /// UTC convenience methods cannot use EOP or leap-second data. Does not
    /// affect direct TT/UT1 methods or the strict table APIs.
    pub fn set_allow_utc_out_of_range_estimate(&mut self, allow: bool) {
        self.utc_policy.allow_estimate = allow;
    }

    pub fn allow_utc_out_of_range_estimate(&self) -> bool {
        self.utc_policy.allow_estimate
    }

    /// Resolve UTC using the instance's data and explicit estimate policy.
    pub fn scales_from_utc(&self, utc: UtcDateTime) -> Result<UtcTimeScales, Error> {
        let UtcConversion { value: ut1, source } = self.utc_to_ut1(utc)?;
        let (tai, tt, delta_t_seconds) = match source {
            UtcTimeSource::Eop {
                dut1,
                tai_minus_utc_seconds,
            } => {
                let tai = utc.tai_at_offset(tai_minus_utc_seconds)?;
                let tt = tai_to_tt(tai)?;
                (
                    Some(tai),
                    tt,
                    f64::from(tai_minus_utc_seconds) + super::utc::TT_MINUS_TAI - dut1.seconds,
                )
            }
            UtcTimeSource::EstimatedDeltaT(_) => {
                let delta_t = self.delta_t_seconds(ut1);
                (None, ut1.add_seconds(delta_t)?, delta_t)
            }
        };
        Ok(UtcTimeScales {
            utc,
            tai,
            tt,
            ut1,
            tdb: tdb_from_tt(tt, self.tdb_model).split_jd()?,
            delta_t_seconds,
            source,
        })
    }

    /// UTC to UT1, with an explicit source. Opening the estimate policy
    /// does not use it when the required tables cover the supplied label.
    pub fn utc_to_ut1(&self, utc: UtcDateTime) -> Result<UtcConversion<JulianDate>, Error> {
        let precise = self.precise_utc_to_ut1(utc);
        self.with_utc_estimate(precise, || utc.estimated_ut1())
    }

    /// UT1 to UTC. On the estimate route the returned label is only the UTC
    /// *approximation* obtained by formatting the UT1 clock as civil time.
    pub fn ut1_to_utc(&self, ut1: JulianDate) -> Result<UtcConversion<UtcDateTime>, Error> {
        let precise = self.precise_ut1_to_utc(ut1);
        self.with_utc_estimate(precise, || {
            let label = UtcDateTime::from_estimated_ut1(ut1)?;
            if let Some(table) = self.utc_policy.leaps.as_deref() {
                // Don't return a civil second known to have been deleted.
                match table.validate(label) {
                    Ok(_) | Err(Error::LeapSecondsOutOfCoverage) => (),
                    Err(err) => return Err(err),
                }
            }
            Ok(label)
        })
    }

    fn with_utc_estimate<T>(
        &self,
        precise: Result<UtcConversion<T>, Error>,
        estimate: impl FnOnce() -> Result<T, Error>,
    ) -> Result<UtcConversion<T>, Error> {
        match precise {
            Err(error) if self.utc_policy.allow_estimate => {
                let reason = UtcEstimateReason::for_error(&error).ok_or(error)?;
                Ok(UtcConversion {
                    value: estimate()?,
                    source: UtcTimeSource::EstimatedDeltaT(reason),
                })
            }
            other => other,
        }
    }

    fn precise_utc_to_ut1(&self, utc: UtcDateTime) -> Result<UtcConversion<JulianDate>, Error> {
        let checked = self
            .utc_policy
            .leaps
            .as_deref()
            .ok_or(Error::MissingLeapSecondTable)
            .and_then(|leaps| leaps.validate(utc));
        // An invalid label is not missing coverage, even without an EOP table.
        if matches!(checked, Err(Error::InvalidUtcDateTime)) {
            return Err(Error::InvalidUtcDateTime);
        }
        let eop = self
            .utc_policy
            .eop
            .as_deref()
            .ok_or(Error::MissingEopTable)?;
        let (offset, length) = checked?;
        let (value, dut1) = eop.sample_at_day(utc.mjd, utc.elapsed(), length)?;
        Ok(UtcConversion {
            value,
            source: UtcTimeSource::Eop {
                dut1,
                tai_minus_utc_seconds: offset,
            },
        })
    }

    fn precise_ut1_to_utc(&self, ut1: JulianDate) -> Result<UtcConversion<UtcDateTime>, Error> {
        let eop = self
            .utc_policy
            .eop
            .as_deref()
            .ok_or(Error::MissingEopTable)?;
        let leaps = self
            .utc_policy
            .leaps
            .as_deref()
            .ok_or(Error::MissingLeapSecondTable)?;
        let value = eop.ut1_to_utc(ut1, leaps)?;
        let dut1 = eop.dut1(value, leaps)?;
        let offset = leaps.tai_minus_utc_seconds(value)?;
        Ok(UtcConversion {
            value,
            source: UtcTimeSource::Eop {
                dut1,
                tai_minus_utc_seconds: offset,
            },
        })
    }
}
