//! Geometric upper-limb sunrise and sunset for Taiyin's local-eclipse search.
//! This is the default (no-refraction) branch of `compute_solar_rise_set_fast_tt`.

use super::{
    days_from, degrees, gast_at, horizontal_components, norm, shift_days, sub, Site, AU_KM, DAY,
    FAILURE, SUN_KM,
};
use crate::apparent::SUN;
use crate::rise_set::{search_crossing, Crossing};
use crate::solar_eclipse::CorrectionSeries;
use crate::solar_horizon_seed::{solar_horizon_seed, SolarHorizonSeed};
use crate::{
    ApparentCorrections, ApparentFrame, Disc, Ephemeris, Error, GeodeticObserver, HorizonOptions,
    JulianDate, Refraction, RiseSet, RiseSetOutcome,
};
use std::f64::consts::{PI, TAU};

const RESIDUAL_TOL: f64 = 1e-10;

#[derive(Clone, Copy, Default)]
pub(super) struct Horizon {
    pub rise: Option<JulianDate>,
    pub set: Option<JulianDate>,
    pub always_above: bool,
}

impl Horizon {
    fn crosses(self) -> bool {
        self.rise.is_some() || self.set.is_some()
    }

    fn above_between_crossings(self, t: JulianDate) -> bool {
        if let (Some(rise), Some(set)) = (self.rise, self.set) {
            if set < rise {
                // These crossings bound the night: there is daylight on
                // both sides, not an empty daylight interval.
                return t <= set || t >= rise;
            }
        }
        self.rise.is_none_or(|r| t >= r) && self.set.is_none_or(|s| t <= s)
    }

    pub fn contains(self, t: JulianDate) -> bool {
        self.always_above || (self.crosses() && self.above_between_crossings(t))
    }

    pub fn clip(self, t: JulianDate) -> Option<JulianDate> {
        // With no rise/set times, C++ preserves all contacts for a visible
        // event (e.g. polar day); the event visibility is decided separately.
        self.above_between_crossings(t).then_some(t)
    }
}

#[derive(Clone, Copy)]
enum Direction {
    Rise,
    Set,
}

impl Direction {
    fn orient(self, x: f64) -> f64 {
        match self {
            Self::Rise => x,
            Self::Set => -x,
        }
    }
    fn bracket(self, lo: f64, hi: f64, tolerance: f64) -> bool {
        self.orient(lo) < -tolerance && self.orient(hi) > tolerance
    }
}

#[derive(Clone, Copy)]
struct Range {
    start: JulianDate,
    end: JulianDate,
}

impl Range {
    fn contains(self, t: JulianDate) -> bool {
        self.start <= t && t <= self.end
    }
}

enum Seed {
    Hour(f64),
    Polar,
    Undefined,
}

fn estimated_hour(tt: JulianDate, latitude: f64, direction: Direction) -> Seed {
    match solar_horizon_seed(tt, latitude, 0.0) {
        SolarHorizonSeed::Crosses {
            equation_of_time_hours,
            hour_angle_hours,
        } => Seed::Hour((12.0 - equation_of_time_hours) - direction.orient(hour_angle_hours)),
        SolarHorizonSeed::Polar => Seed::Polar,
        SolarHorizonSeed::Undefined => Seed::Undefined,
    }
}

fn sun_exact(eph: &mut Ephemeris, tt: JulianDate) -> Result<[f64; 3], Error> {
    Ok(eph
        .apparent_tt_in_frame(SUN, tt, ApparentFrame::TrueEquatorOfDate)?
        .position_km)
}

fn topocentric_sun(site: &Site, sun_km: [f64; 3], gast: f64) -> [f64; 3] {
    sub(
        sun_km.map(|v| v / AU_KM),
        site.position_km(gast).map(|v| v / AU_KM),
    )
}

fn upper_limb(sun_au: [f64; 3], altitude: f64) -> Result<f64, Error> {
    let radius_ratio = SUN_KM / (norm(sun_au) * AU_KM);
    if !radius_ratio.is_finite() || !altitude.is_finite() {
        return Err(FAILURE);
    }
    Ok(altitude + radius_ratio.clamp(-1.0, 1.0).asin())
}

fn fast_sample(eph: &mut Ephemeris, site: &Site, tt: JulianDate) -> Result<(f64, f64), Error> {
    let sun = sun_exact(eph, tt)?;
    let gast = gast_at(eph, tt)?;
    let [x, y, z] = topocentric_sun(site, sun, gast);
    let ra = y.atan2(x);
    let dec = z.atan2(x.hypot(y));
    let ha = (gast + site.lon - ra + PI).rem_euclid(TAU) - PI;
    let sin_alt = site.lat.sin() * dec.sin() + site.lat.cos() * dec.cos() * ha.cos();
    let alt = sin_alt.clamp(-1.0, 1.0).asin();
    let slope = -TAU * site.lat.cos() * dec.cos() * ha.sin() / alt.cos().max(1e-12);
    if !slope.is_finite() {
        return Err(FAILURE);
    }
    Ok((upper_limb([x, y, z], alt)?, slope))
}

fn fast_event(
    eph: &mut Ephemeris,
    site: &Site,
    range: Range,
    offset: f64,
    direction: Direction,
) -> Result<Option<JulianDate>, Error> {
    let local_origin = shift_days(range.start, offset)?;
    let (day, f) = local_origin.parts();
    let noon_index = day + (f + 0.5).floor() as i64;
    let seed_for_noon = |index| -> Result<_, Error> {
        let noon = shift_days(JulianDate::from_parts(index, 0.0)?, -offset)?;
        let Seed::Hour(hour) = estimated_hour(noon, site.lat, direction) else {
            return Ok(None);
        };
        Ok(Some(shift_days(noon, (hour - 12.0) / 24.0)?))
    };
    let Some(seed) = seed_for_noon(noon_index)? else {
        return Ok(None);
    };
    let mut solve = |mut t: JulianDate| -> Result<Option<JulianDate>, Error> {
        for _ in 0..2 {
            let (value, slope) = fast_sample(eph, site, t)?;
            if direction.orient(slope) <= 0.2 {
                return Ok(None);
            }
            let next = shift_days(t, -value / slope)?;
            if next < shift_days(range.start, -0.05)?
                || next > shift_days(range.end, 0.05)?
                || days_from(next, t).abs() > 0.25
            {
                return Ok(None);
            }
            t = next;
        }
        Ok(Some(t))
    };
    let past = days_from(range.start, seed);
    let mut out = None;
    if past <= 1.0 / 24.0 {
        out = solve(seed)?;
    }
    let try_tomorrow = past > 0.0 || out.is_some_and(|t| t < range.start);
    out = out.filter(|&t| range.contains(t));
    if try_tomorrow {
        if let Some(next_seed) = seed_for_noon(noon_index + 1)? {
            if let Some(next) = solve(next_seed)?.filter(|&t| range.contains(t)) {
                out = Some(out.map_or(next, |prior| if prior < next { prior } else { next }));
            }
        }
    }
    Ok(out)
}

struct SlowHorizon<'a, 'e> {
    series: CorrectionSeries<'e, 1>,
    site: &'a Site,
    range: Range,
}

impl SlowHorizon<'_, '_> {
    fn residual(&mut self, tt: JulianDate, exact: bool) -> Result<f64, Error> {
        let sun = if exact {
            sun_exact(self.series.eph, tt)?
        } else {
            self.series.at(tt)?[0]
        };
        let gast = gast_at(self.series.eph, tt)?;
        let [x, y, z] = topocentric_sun(self.site, sun, gast);
        let lst = (gast + self.site.lon).rem_euclid(TAU);
        let (sh, ch) = (lst.sin(), lst.cos());
        let (sl, cl) = (self.site.lat.sin(), self.site.lat.cos());
        let east = -sh * x + ch * y;
        let north = -sl * ch * x - sl * sh * y + cl * z;
        let up = cl * ch * x + cl * sh * y + sl * z;
        upper_limb([x, y, z], up.atan2((east * east + north * north).sqrt()))
    }

    fn shallow_crossing(&mut self, tt: JulianDate) -> Result<bool, Error> {
        let [x, y, z] = self.series.at(tt)?[0];
        let dec = z.atan2(x.hypot(y));
        let denominator = self.site.lat.cos() * dec.cos();
        if !denominator.is_finite() || denominator.abs() < 1e-12 {
            return Ok(true);
        }
        let cos_h = -self.site.lat.sin() * dec.sin() / denominator;
        Ok(!cos_h.is_finite()
            || cos_h.abs() > 1.0
            || TAU * denominator.abs() * (1.0 - cos_h * cos_h).max(0.0).sqrt() < 1.0)
    }

    fn validate(&mut self, t: JulianDate, direction: Direction) -> Result<bool, Error> {
        let half = 15.0 / DAY;
        let lo = later(self.range.start, shift_days(t, -half)?);
        let hi = earlier(self.range.end, shift_days(t, half)?);
        if hi <= lo {
            return Ok(true);
        }
        Ok(direction.bracket(
            self.residual(lo, true)?,
            self.residual(hi, true)?,
            RESIDUAL_TOL,
        ))
    }

    fn fast_bracket(
        &mut self,
        mut lo: JulianDate,
        mut hi: JulianDate,
        mut fl: f64,
        mut fh: f64,
    ) -> Result<JulianDate, Error> {
        let mut root = shift_days(lo, 0.5 * days_from(hi, lo))?;
        for _ in 0..8 {
            let denominator = fh - fl;
            if !denominator.is_finite() || denominator.abs() < 1e-14 {
                break;
            }
            let width = days_from(hi, lo);
            root = shift_days(hi, -fh * width / denominator)?;
            if root <= shift_days(lo, 1e-12)? || root >= shift_days(hi, -1e-12)? {
                root = shift_days(lo, 0.5 * width)?;
            }
            let f = self.residual(root, false)?;
            if f.abs() < 1e-8 || width.abs() < 1e-9 {
                break;
            }
            if (fl <= 0.0 && f >= 0.0) || (fl >= 0.0 && f <= 0.0) {
                hi = root;
                fh = f;
            } else {
                lo = root;
                fl = f;
            }
        }
        Ok(root)
    }

    fn try_seed(
        &mut self,
        seed: JulianDate,
        direction: Direction,
        shallow: bool,
    ) -> Result<Option<JulianDate>, Error> {
        if seed < shift_days(self.range.start, -0.25)? || seed > shift_days(self.range.end, 0.25)? {
            return Ok(None);
        }
        for width in [
            5.0 / 1440.0,
            15.0 / 1440.0,
            1.0 / 24.0,
            2.0 / 24.0,
            4.0 / 24.0,
            6.0 / 24.0,
        ] {
            let lo = later(self.range.start, shift_days(seed, -width)?);
            let hi = earlier(self.range.end, shift_days(seed, width)?);
            if hi <= lo {
                continue;
            }
            let a = self.residual(lo, false)?;
            let b = self.residual(hi, false)?;
            if direction.orient(a) <= 0.0 && direction.orient(b) >= 0.0 {
                let t = self.fast_bracket(lo, hi, a, b)?;
                if !shallow || self.validate(t, direction)? {
                    return Ok(Some(t));
                }
            }
        }
        Ok(None)
    }

    fn predict(
        &mut self,
        center: JulianDate,
        midnight: JulianDate,
        direction: Direction,
        shallow: bool,
    ) -> Result<Option<JulianDate>, Error> {
        match estimated_hour(center, self.site.lat, direction) {
            Seed::Hour(hour) => {
                let seed = shift_days(midnight, hour / 24.0)?;
                let mut out = None;
                for d in [0.0, -1.0, 1.0] {
                    if let Some(root) = self.try_seed(shift_days(seed, d)?, direction, shallow)? {
                        out = Some(out.map_or(root, |previous| earlier(previous, root)));
                    }
                }
                if out.is_some() {
                    return Ok(out);
                }
            }
            Seed::Polar => return Ok(None),
            Seed::Undefined => (),
        }
        let h0 = match direction {
            Direction::Rise => 5.0,
            Direction::Set => 18.0,
        };
        let t0 = shift_days(midnight, h0 / 24.0)?;
        let t1 = shift_days(midnight, (h0 + 1.0) / 24.0)?;
        let f0 = self.residual(t0, false)?;
        let slope = self.residual(t1, false)? - f0;
        if !slope.is_finite() || slope.abs() < 1e-8 || direction.orient(slope) <= 0.0 {
            return Ok(None);
        }
        self.try_seed(
            shift_days(t0, -f0 * days_from(t1, t0) / slope)?,
            direction,
            shallow,
        )
    }

    fn bisect(
        &mut self,
        mut lo: JulianDate,
        mut hi: JulianDate,
        mut fl: f64,
        exact: bool,
    ) -> Result<JulianDate, Error> {
        for _ in 0..24 {
            let mid = shift_days(lo, 0.5 * days_from(hi, lo))?;
            let fm = self.residual(mid, exact)?;
            if (fl <= 0.0 && fm > 0.0) || (fl >= 0.0 && fm < 0.0) {
                hi = mid;
            } else {
                lo = mid;
                fl = fm;
            }
        }
        shift_days(lo, 0.5 * days_from(hi, lo))
    }

    fn scan(&mut self, exact: bool) -> Result<Horizon, Error> {
        let mut out = Horizon::default();
        let mut lo = self.range.start;
        let mut f = self.residual(lo, exact)?;
        let mut min = f;
        let tolerance = if exact { RESIDUAL_TOL } else { 0.0 };
        while lo < self.range.end {
            let hi = earlier(self.range.end, shift_days(lo, 0.01)?);
            let g = self.residual(hi, exact)?;
            min = min.min(g);
            for (slot, direction) in [
                (&mut out.rise, Direction::Rise),
                (&mut out.set, Direction::Set),
            ] {
                if slot.is_none() && direction.bracket(f, g, tolerance) {
                    let root = self.bisect(lo, hi, f, exact)?;
                    if self.validate(root, direction)? {
                        *slot = Some(root);
                    }
                }
            }
            lo = hi;
            f = g;
        }
        out.always_above = !out.crosses() && min > 0.0;
        Ok(out)
    }
}

fn earlier(a: JulianDate, b: JulianDate) -> JulianDate {
    if a < b {
        a
    } else {
        b
    }
}
fn later(a: JulianDate, b: JulianDate) -> JulianDate {
    if a > b {
        a
    } else {
        b
    }
}

pub(super) fn rise_set(
    eph: &mut Ephemeris,
    site: &Site,
    center: JulianDate,
) -> Result<Horizon, Error> {
    let ut1 = eph.tt_to_ut1(center)?;
    let range = Range {
        start: eph.ut1_to_tt(shift_days(ut1, -0.5)?)?,
        end: eph.ut1_to_tt(shift_days(ut1, 0.5)?)?,
    };
    let offset = degrees(site.lon) / 360.0;
    let high_latitude = degrees(site.lat).abs() > 65.0;
    if !high_latitude {
        let out = Horizon {
            rise: fast_event(eph, site, range, offset, Direction::Rise)?,
            set: fast_event(eph, site, range, offset, Direction::Set)?,
            always_above: false,
        };
        if out.crosses() {
            return Ok(out);
        }
    }

    if high_latitude {
        let width = days_from(range.end, range.start) / 4.0;
        let radius = ((width * 0.5 + 5.0 / 1440.0) / (3.0 / 24.0)).ceil() as i32;
        let first = shift_days(range.start, 0.5 * width)?;
        let mut series = CorrectionSeries::for_targets(eph, first, radius.max(1), [SUN], None)?;
        for i in 1..4 {
            series.at(shift_days(range.start, (f64::from(i) + 0.5) * width)?)?;
        }
        return SlowHorizon {
            series,
            site,
            range,
        }
        .scan(false);
    }

    let (day, f) = shift_days(center, offset)?.parts();
    let local_time = |fraction: f64| {
        let n = day + (f - fraction + 0.5_f64).floor() as i64;
        shift_days(JulianDate::from_parts(n, fraction)?, -offset)
    };
    let rise = local_time(0.75)?;
    let set = local_time(0.25)?;
    let midnight = shift_days(
        JulianDate::from_parts(day + (f - 0.5).floor() as i64, 0.5)?,
        -offset,
    )?;
    let mut series = CorrectionSeries::for_targets(eph, rise, 1, [SUN], None)?;
    series.at(set)?;
    let mut slow = SlowHorizon {
        series,
        site,
        range,
    };
    let shallow_rise = slow.shallow_crossing(rise)?;
    let shallow_set = slow.shallow_crossing(set)?;
    let out = Horizon {
        rise: slow.predict(center, midnight, Direction::Rise, shallow_rise)?,
        set: slow.predict(center, midnight, Direction::Set, shallow_set)?,
        always_above: false,
    };
    if out.crosses() && !shallow_rise && !shallow_set {
        return Ok(out);
    }
    slow.scan(shallow_rise || shallow_set)
}

pub(super) fn rise_set_precise(
    eph: &mut Ephemeris,
    observer: GeodeticObserver,
    center_tt: JulianDate,
    refraction: Refraction,
) -> Result<Horizon, Error> {
    let ut1 = eph.tt_to_ut1(center_tt)?;
    let start = shift_days(ut1, -0.5)?;
    let end = shift_days(ut1, 0.5)?;
    let options = HorizonOptions {
        horizon_altitude_rad: 0.0,
        disc: Disc::UpperLimb { radius_km: SUN_KM },
        refraction,
    };
    let rise = eph.search_rise_set_ut1(SUN, start, end, observer, RiseSet::Rise, options)?;
    let set = eph.search_rise_set_ut1(SUN, start, end, observer, RiseSet::Set, options)?;
    let tt = |outcome| match outcome {
        RiseSetOutcome::Found(event) => eph.ut1_to_tt(event.ut1).map(Some),
        _ => Ok(None),
    };
    Ok(Horizon {
        rise: tt(rise)?,
        set: tt(set)?,
        always_above: matches!(rise, RiseSetOutcome::AboveHorizon)
            && matches!(set, RiseSetOutcome::AboveHorizon),
    })
}

/// The same precise crossing solver, with the Sun evaluated at the station
/// before light-time and aberration. There is no geocentric-ray shortcut.
pub(super) fn rise_set_corrected(
    eph: &mut Ephemeris,
    site: &Site,
    center_tt: JulianDate,
    corrections: ApparentCorrections<'_>,
    refraction: Refraction,
) -> Result<Horizon, Error> {
    let ut1 = eph.tt_to_ut1(center_tt)?;
    let start = shift_days(ut1, -0.5)?;
    let end = shift_days(ut1, 0.5)?;
    let options = HorizonOptions {
        horizon_altitude_rad: 0.0,
        disc: Disc::UpperLimb { radius_km: SUN_KM },
        refraction,
    };
    let mut sample = |ut1| {
        let tt = eph.ut1_to_tt(ut1)?;
        let (offset, gast) =
            eph.true_equator_station_at(site.ecef_m.map(|m| m / 1000.0), ut1, tt)?;
        let [sun] = eph.eclipse_corrected(
            tt,
            ApparentFrame::TrueEquatorOfDate,
            [SUN],
            Some(offset),
            corrections,
        )?;
        let sun_au = sun.map(|x| x / AU_KM);
        let (east, north, up) = horizontal_components(sun_au, gast + site.lon, site.lat);
        let altitude = upper_limb(sun_au, up.atan2((east * east + north * north).sqrt()))?;
        Ok(options.observed_altitude(altitude))
    };
    let rise = search_crossing(start, end, RiseSet::Rise, &mut sample)?;
    let set = search_crossing(start, end, RiseSet::Set, &mut sample)?;
    let tt = |crossing| match crossing {
        Crossing::Found(ut1) => eph.ut1_to_tt(ut1).map(Some),
        _ => Ok(None),
    };
    let always_above = rise == Crossing::Above && set == Crossing::Above;
    Ok(Horizon {
        rise: tt(rise)?,
        set: tt(set)?,
        always_above,
    })
}
