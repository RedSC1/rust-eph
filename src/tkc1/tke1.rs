//! Taiyin's text form of an explicitly supplied elliptic orbit.

use std::collections::HashMap;
use std::path::Path;
use std::str::FromStr;

use super::orbit::Elements;
use crate::{Error, JulianDate, State};

const RANGE_EPS_DAYS: f64 = 1e-9;
const ELEMENT_FIELDS: [&str; 7] = [
    "mu_au3_day2",
    "semi_major_axis_au",
    "eccentricity",
    "inclination_rad",
    "longitude_ascending_node_rad",
    "argument_periapsis_rad",
    "mean_anomaly_at_epoch_rad",
];

#[derive(Debug)]
struct Segment {
    start: JulianDate,
    end: JulianDate,
    orbit: Elements,
}

/// A TKE1 v1 orbit for one target and center, in ICRF/J2000 equatorial axes.
#[derive(Debug)]
pub struct KeplerFile {
    pub(crate) target: i32,
    pub(crate) center: i32,
    method: i32,
    range: (JulianDate, JulianDate),
    segments: Vec<Segment>,
}

fn field<T: FromStr>(fields: &HashMap<&str, &str>, key: &str) -> Result<T, Error> {
    fields
        .get(key)
        .and_then(|s| s.parse().ok())
        .ok_or(Error::InvalidTke1("missing or invalid field"))
}

fn range(start: f64, end: f64) -> Result<(JulianDate, JulianDate), Error> {
    if end <= start {
        return Err(Error::InvalidTke1("invalid coverage range"));
    }
    let split = |jd| JulianDate::from_jd(jd).map_err(|_| Error::InvalidTke1("invalid date"));
    Ok((split(start)?, split(end)?))
}

impl KeplerFile {
    pub fn load_tke1(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::from_tke1(&std::fs::read_to_string(path)?)
    }

    pub fn from_tke1(text: &str) -> Result<Self, Error> {
        let mut lines = text
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty() && !line.starts_with('#'));
        if lines.next() != Some("TKE1") {
            return Err(Error::InvalidTke1("missing TKE1 header"));
        }
        let mut fields = HashMap::new();
        for line in lines {
            let (key, value) = line
                .split_once('=')
                .map(|(k, v)| (k.trim(), v.trim()))
                .filter(|(k, v)| !k.is_empty() && !v.is_empty())
                .ok_or(Error::InvalidTke1("expected key=value"))?;
            fields.insert(key, value);
        }
        if field::<i32>(&fields, "version")? != 1 || field::<i32>(&fields, "frame_id")? != 1 {
            return Err(Error::InvalidTke1("unsupported version or reference frame"));
        }
        let target = field(&fields, "target_id")?;
        let center = field(&fields, "center_id")?;
        let method = field(&fields, "method_id")?;
        let count: usize = field(&fields, "element_count")?;
        // Each element needs ten distinct keys. Bound allocation by file size.
        if target == center || method == 0 || count == 0 || count > fields.len() / 10 {
            return Err(Error::InvalidTke1(
                "invalid target, method or element count",
            ));
        }
        let start = field(&fields, "jd_tdb_start")?;
        let end = field(&fields, "jd_tdb_end")?;
        let file_range = range(start, end)?;
        let mut segments = Vec::with_capacity(count);
        for i in 0..count {
            let get = |key| field::<f64>(&fields, &format!("element.{i}.{key}"));
            let (start, end) = range(get("jd_tdb_start")?, get("jd_tdb_end")?)?;
            let mut elements = [0.0; 7];
            for (value, key) in elements.iter_mut().zip(ELEMENT_FIELDS) {
                *value = get(key)?;
            }
            let orbit = Elements::from_values(get("epoch_jd_tdb")?, elements)
                .ok_or(Error::InvalidTke1("invalid elliptic elements"))?;
            if start <= file_range.1 && end >= file_range.0 {
                segments.push(Segment { start, end, orbit });
            }
        }
        // JulianDate has only finite, normalized fractions.
        segments.sort_by(|a, b| (a.start, a.end).partial_cmp(&(b.start, b.end)).unwrap());
        let first = segments
            .first()
            .ok_or(Error::InvalidTke1("no elements cover declared range"))?;
        // Match the C++ file compiler's binary64 tolerance at validation,
        // while selecting elements with exact split dates at evaluation.
        let scalar = |t: JulianDate| {
            let (day, fraction) = t.parts();
            day as f64 + fraction
        };
        if scalar(first.start) > start + RANGE_EPS_DAYS {
            return Err(Error::InvalidTke1("gap in declared coverage"));
        }
        let mut covered = scalar(first.end);
        for segment in &segments[1..] {
            if covered >= end - RANGE_EPS_DAYS {
                break;
            }
            if scalar(segment.start) > covered + RANGE_EPS_DAYS {
                return Err(Error::InvalidTke1("gap in declared coverage"));
            }
            covered = covered.max(scalar(segment.end));
        }
        if covered < end - RANGE_EPS_DAYS {
            return Err(Error::InvalidTke1("gap in declared coverage"));
        }
        Ok(Self {
            target,
            center,
            method,
            range: file_range,
            segments,
        })
    }

    pub fn target_id(&self) -> i32 {
        self.target
    }

    pub fn center_id(&self) -> i32 {
        self.center
    }

    pub fn method_id(&self) -> i32 {
        self.method
    }

    pub fn coverage(&self) -> (JulianDate, JulianDate) {
        self.range
    }

    /// Geometric state relative to the file's center, in km and km/s.
    pub fn state_tdb_jd(&self, tdb: JulianDate) -> Result<State, Error> {
        self.evaluate::<false>(tdb).map(|(state, _)| state)
    }

    /// The geometric state and analytic acceleration relative to the center,
    /// with acceleration in km/s².
    pub fn state_with_acceleration_tdb_jd(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        self.evaluate::<true>(tdb)
    }

    pub(crate) fn covers(&self, tdb: JulianDate) -> bool {
        self.range.0 <= tdb && tdb <= self.range.1
    }

    pub(crate) fn evaluate<const ACCEL: bool>(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        self.evaluate_components::<true, ACCEL>(tdb)
    }

    pub(crate) fn evaluate_components<const VELOCITY: bool, const ACCEL: bool>(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        if !self.covers(tdb) {
            return Err(Error::OutOfCoverage(self.target));
        }
        self.segments
            .iter()
            .take_while(|s| s.start <= tdb)
            .find(|s| tdb <= s.end)
            .ok_or(Error::OutOfCoverage(self.target))?
            .orbit
            .evaluate_components::<VELOCITY, ACCEL>(tdb)
    }
}
