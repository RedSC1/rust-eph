//! Taiyin's fast upper solar meridian passage, not a planetary transit.

use super::{CorrectionSeries, DAY};
use crate::apparent::SUN;
use crate::frames::dot;
use crate::observer::{horizontal_angles, ObserverAtEpoch};
use crate::{Ephemeris, Error, GeodeticObserver, JulianDate, TransitKind};
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarMeridianTransitFast {
    pub tt: JulianDate,
    pub ut1: JulianDate,
    pub altitude_rad: f64,
    pub azimuth_rad: Option<f64>,
    pub sample_count: u32,
    pub refine_count: u32,
}

#[derive(Clone, Copy)]
struct Sample {
    tt: JulianDate,
    ut1: JulianDate,
    hour: f64,
    altitude: f64,
    azimuth: Option<f64>,
}

fn signed(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

struct Search<'a> {
    series: CorrectionSeries<'a, 1>,
    observer: GeodeticObserver,
    samples: u32,
    refinements: u32,
}

impl Search<'_> {
    fn sample(
        &mut self,
        tt: JulianDate,
        reference: Option<f64>,
        exact: bool,
    ) -> Result<Sample, Error> {
        let ut1 = self.series.eph.tt_to_ut1(tt)?;
        let (ray, altitude, azimuth) = if exact {
            let g = self
                .series
                .eph
                .horizon_geometry_at(SUN, ut1, tt, self.observer)?;
            (
                g.target_equator,
                g.position.altitude_rad,
                g.position.azimuth_rad,
            )
        } else {
            let [sun] = self.series.at(tt)?;
            let site =
                ObserverAtEpoch::new(self.observer, ut1, self.series.eph.of_date_rotations(tt))?;
            let ray = std::array::from_fn(|i| sun[i] - site.position_equator_km[i]);
            let (azimuth, altitude) =
                horizontal_angles(site.east_north_up.map(|axis| dot(axis, ray)));
            (ray, altitude, azimuth)
        };
        let lst =
            self.series.eph.greenwich_apparent_sidereal_time(ut1, tt) + self.observer.longitude_rad;
        let hour = signed(lst - ray[1].atan2(ray[0]));
        if !hour.is_finite() || !altitude.is_finite() {
            return Err(Error::UndefinedDirection);
        }
        self.samples += 1;
        Ok(Sample {
            tt,
            ut1,
            hour: reference.map_or(hour, |h| h + signed(hour - h)),
            altitude,
            azimuth,
        })
    }

    fn predicted(&mut self, noon: JulianDate) -> Result<Option<Sample>, Error> {
        let step = 1.0 / 24.0;
        let minus = self
            .sample(noon.add_seconds(-step * DAY)?, None, false)?
            .hour;
        let mid = self.sample(noon, Some(minus), false)?.hour;
        let plus = self
            .sample(noon.add_seconds(step * DAY)?, Some(mid), false)?
            .hour;
        let a = (plus + minus - 2.0 * mid) / (2.0 * step * step);
        let b = (plus - minus) / (2.0 * step);
        if !a.is_finite() || !b.is_finite() || b.abs() <= 1e-12 {
            return Ok(None);
        }
        let mut dt = -mid / b;
        let disc = b * b - 4.0 * a * mid;
        if a.abs() > 1e-12 && disc >= 0.0 {
            let r = disc.sqrt();
            for candidate in [(-b - r) / (2.0 * a), (-b + r) / (2.0 * a)] {
                if candidate.abs() < dt.abs() {
                    dt = candidate;
                }
            }
        }
        if !dt.is_finite() || dt.abs() > 0.25 {
            return Ok(None);
        }
        let seed = noon.add_seconds(dt * DAY)?;
        let Ok(mut previous) = self.sample(seed.add_seconds(-60.0)?, Some(mid), true) else {
            return Ok(None);
        };
        let Ok(mut current) = self.sample(seed, Some(previous.hour), true) else {
            return Ok(None);
        };
        for _ in 0..5 {
            if current.hour.abs() < 1e-8 {
                break;
            }
            let denom = current.hour - previous.hour;
            if !denom.is_finite() || denom.abs() < 1e-12 {
                return Ok(None);
            }
            self.refinements += 1;
            let next = current
                .tt
                .add_seconds(-current.hour * current.tt.seconds_since(previous.tt) / denom)?;
            if next.seconds_since(noon).abs() > 0.25 * DAY {
                return Ok(None);
            }
            previous = current;
            let Ok(hit) = self.sample(next, Some(current.hour), true) else {
                return Ok(None);
            };
            current = hit;
        }
        Ok(self
            .sample(current.tt, Some(current.hour), true)
            .ok()
            .filter(|hit| hit.hour.abs() < 1e-8))
    }

    fn bracketed(&mut self, noon: JulianDate) -> Result<Option<Sample>, Error> {
        let start = noon.add_seconds(-0.25 * DAY)?;
        let end = noon.add_seconds(0.25 * DAY)?;
        let mut lo = self.sample(start, None, false)?;
        while lo.tt < end {
            let next = lo.tt.add_seconds(3600.0)?;
            let mut hi = self.sample(if next < end { next } else { end }, Some(lo.hour), false)?;
            if lo.hour * hi.hour <= 0.0 {
                for _ in 0..24 {
                    let t = lo.tt.add_seconds(0.5 * hi.tt.seconds_since(lo.tt))?;
                    let m = self.sample(t, Some(0.5 * (lo.hour + hi.hour)), false)?;
                    self.refinements += 1;
                    if lo.hour * m.hour <= 0.0 {
                        hi = m;
                    } else {
                        lo = m;
                    }
                }
                let tt = lo.tt.add_seconds(0.5 * hi.tt.seconds_since(lo.tt))?;
                return self.sample(tt, None, false).map(Some);
            }
            lo = hi;
        }
        Ok(None)
    }
}

impl Ephemeris {
    /// Fast upper Sun transit near the local mean noon closest to the TT input.
    /// Uses Taiyin's three-point hour-angle predictor, exact secant refinement,
    /// and bracketed search if the predictor cannot be confirmed. No
    /// refraction, observed polar motion or ephemeris substitution.
    pub fn solar_meridian_transit_fast_tt(
        &mut self,
        center_tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<SolarMeridianTransitFast>, Error> {
        observer.validate()?;
        if observer.earth_rotation != Default::default() {
            return Err(Error::InvalidObserver);
        }
        let offset = observer.longitude_rad / TAU * DAY;
        let (day, frac) = center_tt.add_seconds(offset)?.parts();
        let noon =
            JulianDate::from_parts(day + (frac + 0.5).floor() as i64, 0.0)?.add_seconds(-offset)?;
        let first = noon.add_seconds(-3600.0)?;
        let mut search = Search {
            series: CorrectionSeries::for_targets(self, first, 1, [SUN], None)?,
            observer,
            samples: 0,
            refinements: 0,
        };
        let hit = if let Some(hit) = search.predicted(noon)? {
            hit
        } else if let Some(hit) = search.bracketed(noon)? {
            hit
        } else {
            let start = search
                .series
                .eph
                .tt_to_ut1(center_tt.add_seconds(-0.5 * DAY)?)?;
            let end = search
                .series
                .eph
                .tt_to_ut1(center_tt.add_seconds(0.5 * DAY)?)?;
            let Some(transit) = search.series.eph.search_meridian_transit_ut1(
                SUN,
                start,
                end,
                observer,
                TransitKind::Upper,
            )?
            else {
                return Ok(None);
            };
            let tt = search.series.eph.ut1_to_tt(transit.ut1)?;
            search.sample(tt, None, false)?
        };
        Ok(Some(SolarMeridianTransitFast {
            tt: hit.tt,
            ut1: hit.ut1,
            altitude_rad: hit.altitude,
            azimuth_rad: hit.azimuth,
            sample_count: search.samples,
            refine_count: search.refinements,
        }))
    }

    /// Same fast transit, with a UT1 search center.
    pub fn solar_meridian_transit_fast_ut1(
        &mut self,
        center_ut1: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<SolarMeridianTransitFast>, Error> {
        self.solar_meridian_transit_fast_tt(self.ut1_to_tt(center_ut1)?, observer)
    }
}
