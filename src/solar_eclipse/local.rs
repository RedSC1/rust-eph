//! Taiyin's local geometric eclipse solver (circular lunar limb by default).
pub(super) mod besselian;
mod horizon;
mod profiled;
mod search;

pub use search::{
    LocalSolarEclipseSearchMatch, LocalSolarEclipseSearchResult, LocalSolarVisibleMaximum,
    VisibleLocalSolarContacts,
};

use std::f64::consts::{FRAC_PI_2, PI};

use super::{CorrectionSample, CorrectionSeries, SolarEclipseKind, DAY, FAILURE};
use crate::apparent::{AU_KM, ECLIPSE_TARGETS};
use crate::eclipse_search::EclipseModels;
use crate::frames::{cross, dot, Vector};
use crate::lunar_limb::{limb_direction_toward, view_in_rotated_frame};
use crate::observer::{WGS84_A_M, WGS84_E2, WGS84_F};
use crate::rise_set::{MOON_MEAN_RADIUS_KM as MOON_KM, SUN_MEAN_RADIUS_KM as SUN_KM};
use crate::{
    ApparentCorrections, ApparentFrame, EarthRotationCorrections, Ephemeris, Error,
    GeodeticObserver, JulianDate, LunarLimbModel,
};
use besselian::{BesselianSite, Polynomial};

const EARTH_KM: f64 = WGS84_A_M / 1000.0;

/// Local geometric contacts, in the time scale used for the calculation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarEclipseContacts {
    /// First exterior tangency (start of the partial phase).
    pub c1: JulianDate,
    /// First interior tangency; absent for a partial eclipse.
    pub c2: Option<JulianDate>,
    /// Last interior tangency; absent for a partial eclipse.
    pub c3: Option<JulianDate>,
    /// Last exterior tangency (end of the partial phase).
    pub c4: JulianDate,
}

/// Position angle from celestial north toward east, and vertex angle
/// measured relative to the local vertical. Both are signed radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarEclipseContactAngles {
    pub position_angle_rad: f64,
    pub vertex_angle_rad: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarEclipse {
    pub kind: SolarEclipseKind,
    /// Time of greatest geometric eclipse at the site, in the input scale.
    pub maximum: JulianDate,
    pub contacts: LocalSolarEclipseContacts,
    /// Fraction of the Sun's diameter covered (Moon/Sun radius ratio in the central phase).
    pub magnitude: f64,
    /// Fraction of the solar disc area that is covered at maximum.
    pub obscuration: f64,
    /// Unrefracted altitude of the solar center at maximum, in radians.
    pub sun_altitude_rad: f64,
    /// Time between the two interior contacts, if present.
    pub central_duration_seconds: Option<f64>,
}

/// Geometric eclipse and unrefracted solar position at one site and instant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarEclipseCircumstances {
    pub jd_tt: JulianDate,
    pub jd_ut1: JulianDate,
    /// Negative when the solar and lunar discs do not overlap.
    pub magnitude: f64,
    /// Obscured fraction of the solar disc, from 0 to 1.
    pub obscuration: f64,
    pub center_separation_deg: f64,
    pub sun_angular_radius_deg: f64,
    pub moon_angular_radius_deg: f64,
    pub sun_altitude_deg: f64,
    /// North through east, in degrees.
    pub sun_azimuth_deg: f64,
}

pub(super) fn shift_days(tt: JulianDate, days: f64) -> Result<JulianDate, Error> {
    let (day, fraction) = tt.parts();
    let fractional_day = fraction + days;
    let whole = fractional_day.floor();
    JulianDate::from_parts(day + whole as i64, fractional_day - whole)
}

pub(super) fn days_from(later: JulianDate, earlier: JulianDate) -> f64 {
    let (d1, f1) = later.parts();
    let (d0, f0) = earlier.parts();
    (d1 - d0) as f64 + (f1 - f0)
}

fn degrees(x: f64) -> f64 {
    x * 180.0 / PI
}

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

fn angular_separation_deg(a: Vector, b: Vector) -> f64 {
    // acos loses the small transverse component when the rays nearly coincide.
    let (sin_scaled, cos_scaled) = (norm(cross(a, b)), dot(a, b));
    if sin_scaled == 0.0 && cos_scaled == 0.0 {
        f64::NAN // Undefined for a zero ray.
    } else {
        degrees(sin_scaled.atan2(cos_scaled))
    }
}

fn sub(a: Vector, b: Vector) -> Vector {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

struct Site {
    lon: f64,
    lat: f64,
    ecef_m: Vector,
}

impl Site {
    fn new(observer: GeodeticObserver) -> Result<Self, Error> {
        let GeodeticObserver {
            longitude_rad: lon,
            latitude_rad: lat,
            height_m,
            earth_rotation,
        } = observer;
        if !lon.is_finite()
            || !(-FRAC_PI_2..=FRAC_PI_2).contains(&lat)
            || !height_m.is_finite()
            || height_m <= -WGS84_A_M * (1.0 - WGS84_F)
            || earth_rotation != EarthRotationCorrections::default()
        {
            return Err(Error::InvalidObserver);
        }
        let (sin_lat, cos_lat) = (lat.sin(), lat.cos());
        let n = WGS84_A_M / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();
        let ecef_m = [
            (n + height_m) * cos_lat * lon.cos(),
            (n + height_m) * cos_lat * lon.sin(),
            (n * (1.0 - WGS84_E2) + height_m) * sin_lat,
        ];
        if !ecef_m.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidObserver);
        }
        Ok(Self { lon, lat, ecef_m })
    }

    fn besselian(&self) -> BesselianSite {
        let [x, y, z] = self.ecef_m;
        BesselianSite {
            rho_cos_phi: x.hypot(y) / (EARTH_KM * 1000.0),
            rho_sin_phi: z / (EARTH_KM * 1000.0),
            longitude_deg: degrees(self.lon),
        }
    }

    fn position_km(&self, gast: f64) -> Vector {
        // The Besselian seed and route-map geometry use geocentric rays.
        let [x, y, z] = self.ecef_m;
        let (s, c) = (gast.sin(), gast.cos());
        [
            (x * c - y * s) / 1000.0,
            (x * s + y * c) / 1000.0,
            z / 1000.0,
        ]
    }

    fn geometry(&self, [moon, sun]: [Vector; 2], gast: f64) -> Result<LocalGeometry, Error> {
        let obs = self.position_km(gast);
        self.station_geometry([sub(moon, obs), sub(sun, obs)], gast)
    }

    fn station_geometry(
        &self,
        [moon, sun]: [Vector; 2],
        gast: f64,
    ) -> Result<LocalGeometry, Error> {
        let sun_distance = norm(sun);
        let moon_distance = norm(moon);
        let separation = angular_separation_deg(sun, moon);
        let sr = degrees(SUN_KM.atan2(sun_distance));
        let mr = degrees(MOON_KM.atan2(moon_distance));
        if !separation.is_finite() || !(sr > 0.0 && mr > 0.0) {
            return Err(FAILURE);
        }
        Ok(LocalGeometry {
            separation,
            sr,
            mr,
            sun,
            moon,
            lst: gast + self.lon,
        })
    }
}

struct LocalGeometry {
    separation: f64,
    sr: f64,
    mr: f64,
    sun: Vector,
    moon: Vector,
    lst: f64,
}

impl LocalGeometry {
    fn xy(&self) -> (f64, f64) {
        let angles = |[x, y, z]: Vector| (y.atan2(x), z.atan2(x.hypot(y)));
        let (sun_ra, sun_dec) = angles(self.sun);
        let (moon_ra, moon_dec) = angles(self.moon);
        let mut dra = moon_ra - sun_ra;
        if dra > PI {
            dra -= 2.0 * PI;
        }
        if dra < -PI {
            dra += 2.0 * PI;
        }
        (
            degrees(dra * ((moon_dec + sun_dec) / 2.0).cos()),
            degrees(moon_dec - sun_dec),
        )
    }

    fn contact(&self, inner: bool) -> f64 {
        self.separation
            - if inner {
                (self.sr - self.mr).abs()
            } else {
                self.sr + self.mr
            }
    }

    fn overlap_magnitude(&self) -> f64 {
        (self.mr + self.sr - self.separation) / (2.0 * self.sr)
    }

    fn magnitude(&self) -> f64 {
        if self.contact(true) <= 0.0 {
            self.mr / self.sr
        } else {
            (self.sr + self.mr - self.separation) / (2.0 * self.sr)
        }
    }

    fn obscuration(&self) -> f64 {
        let (d, sr, mr) = (self.separation, self.sr, self.mr);
        if d >= sr + mr {
            return 0.0;
        }
        if d <= (mr - sr).abs() {
            return if mr >= sr { 1.0 } else { (mr * mr) / (sr * sr) };
        }
        let (d, sr, mr) = (d * PI / 180.0, sr * PI / 180.0, mr * PI / 180.0);
        let a = sr
            * sr
            * ((d * d + sr * sr - mr * mr) / (2.0 * d * sr))
                .clamp(-1.0, 1.0)
                .acos();
        let b = mr
            * mr
            * ((d * d + mr * mr - sr * sr) / (2.0 * d * mr))
                .clamp(-1.0, 1.0)
                .acos();
        let lens = a + b
            - 0.5
                * ((-d + sr + mr) * (d + sr - mr) * (d - sr + mr) * (d + sr + mr))
                    .max(0.0)
                    .sqrt();
        lens / (PI * sr * sr)
    }

    fn horizontal_components(&self, latitude: f64) -> (f64, f64, f64) {
        horizontal_components(self.sun.map(|km| km / AU_KM), self.lst, latitude)
    }

    fn altitude(&self, latitude: f64) -> f64 {
        let (east, north, up) = self.horizontal_components(latitude);
        up.atan2((east * east + north * north).sqrt())
    }
}

fn horizontal_components([x, y, z]: Vector, lst: f64, latitude: f64) -> (f64, f64, f64) {
    let (sh, ch) = (lst.sin(), lst.cos());
    let (sl, cl) = (latitude.sin(), latitude.cos());
    let east = -sh * x + ch * y;
    let north = -sl * ch * x - sl * sh * y + cl * z;
    let up = cl * ch * x + cl * sh * y + sl * z;
    (east, north, up)
}

fn horizontal_angles_deg((east, north, up): (f64, f64, f64)) -> (f64, f64) {
    let horizontal = (east * east + north * north).sqrt();
    (
        degrees(up.atan2(horizontal)),
        degrees(east.atan2(north).rem_euclid(2.0 * PI)),
    )
}

pub(super) fn route_sun_angles(
    geocentric_sun_km: Vector,
    gast: f64,
    observer: GeodeticObserver,
) -> Result<(f64, f64), Error> {
    let site = Site::new(observer)?;
    // Match the route geometry: translate the same geocentric apparent ray
    // to the site, without another ephemeris lookup or refraction.
    let sun_au = sub(geocentric_sun_km, site.position_km(gast)).map(|km| km / AU_KM);
    Ok(horizontal_angles_deg(horizontal_components(
        sun_au,
        gast + site.lon,
        site.lat,
    )))
}

pub(super) fn circumstances_from_pair(
    pair: [Vector; 2],
    gast: f64,
    tt: JulianDate,
    ut1: JulianDate,
    observer: GeodeticObserver,
    moon_radius_km: f64,
) -> Result<LocalSolarEclipseCircumstances, Error> {
    let site = Site::new(observer)?;
    let mut geometry = site.geometry(pair, gast)?;
    geometry.mr = degrees(moon_radius_km.atan2(norm(geometry.moon)));
    Ok(circumstances_at_site(geometry, tt, ut1, &site))
}

fn circumstances_at_site(
    g: LocalGeometry,
    tt: JulianDate,
    ut1: JulianDate,
    site: &Site,
) -> LocalSolarEclipseCircumstances {
    let (sun_altitude_deg, sun_azimuth_deg) =
        horizontal_angles_deg(g.horizontal_components(site.lat));
    LocalSolarEclipseCircumstances {
        jd_tt: tt,
        jd_ut1: ut1,
        magnitude: g.magnitude(),
        obscuration: g.obscuration(),
        center_separation_deg: g.separation,
        sun_angular_radius_deg: g.sr,
        moon_angular_radius_deg: g.mr,
        sun_altitude_deg,
        sun_azimuth_deg,
    }
}

pub(super) fn exact_pair(eph: &mut Ephemeris, tt: JulianDate) -> Result<[Vector; 2], Error> {
    let corrections = CorrectionSample::at(eph, tt, ECLIPSE_TARGETS, None)?;
    let mut pair = eph.eclipse_geometric(tt, ECLIPSE_TARGETS)?;
    for (v, deltas) in pair.iter_mut().zip(corrections.bodies) {
        for delta in deltas {
            for (component, correction) in v.iter_mut().zip(delta) {
                *component += correction;
            }
        }
        *v = corrections.frame.map(|row| dot(row, *v));
    }
    Ok(pair)
}

pub(super) fn seed_pair(
    eph: &mut Ephemeris,
    tt: JulianDate,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<[Vector; 2], Error> {
    match corrections {
        Some(corrections) => eph.eclipse_corrected(
            tt,
            ApparentFrame::TrueEquatorOfDate,
            ECLIPSE_TARGETS,
            None,
            corrections,
        ),
        None => exact_pair(eph, tt),
    }
}

fn gast_at(eph: &mut Ephemeris, tt: JulianDate) -> Result<f64, Error> {
    let ut1 = eph.tt_to_ut1(tt)?;
    Ok(eph.greenwich_apparent_sidereal_time(ut1, tt))
}

fn station_apparent_pair(
    eph: &mut Ephemeris,
    site: &Site,
    tt: JulianDate,
    ut1: JulianDate,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<([Vector; 2], f64), Error> {
    let (offset, gast) = eph.true_equator_station_at(site.ecef_m.map(|m| m / 1000.0), ut1, tt)?;
    let pair = match corrections {
        Some(corrections) => eph.eclipse_corrected(
            tt,
            ApparentFrame::TrueEquatorOfDate,
            ECLIPSE_TARGETS,
            Some(offset),
            corrections,
        )?,
        None => eph.solar_eclipse_station_pair(tt, offset)?,
    };
    Ok((pair, gast))
}

fn station_geometry_at(
    eph: &mut Ephemeris,
    site: &Site,
    tt: JulianDate,
    ut1: JulianDate,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<LocalGeometry, Error> {
    let (pair, gast) = station_apparent_pair(eph, site, tt, ut1, corrections)?;
    site.station_geometry(pair, gast)
}

#[cfg(test)]
fn geometry(eph: &mut Ephemeris, site: &Site, tt: JulianDate) -> Result<LocalGeometry, Error> {
    geometry_with_optics(eph, site, tt, None)
}

fn geometry_with_optics(
    eph: &mut Ephemeris,
    site: &Site,
    tt: JulianDate,
    corrections: Option<ApparentCorrections<'_>>,
) -> Result<LocalGeometry, Error> {
    let ut1 = eph.tt_to_ut1(tt)?;
    station_geometry_at(eph, site, tt, ut1, corrections)
}

fn geometry_with_models(
    eph: &mut Ephemeris,
    site: &Site,
    tt: JulianDate,
    models: EclipseModels<'_>,
) -> Result<LocalGeometry, Error> {
    let mut g = geometry_with_optics(eph, site, tt, models.corrections)?;
    g.mr = degrees(models.moon_radius.km().atan2(norm(g.moon)));
    Ok(g)
}

fn contact_geometry(
    eph: &mut Ephemeris,
    site: &Site,
    tt: JulianDate,
    inner: bool,
    models: EclipseModels<'_>,
) -> Result<LocalGeometry, Error> {
    let mut geo = geometry_with_models(eph, site, tt, models)?;
    if let Some(model) = models.limb {
        // C++ selects the opposite limb only for annular inner contacts,
        // using the smooth radius ratio to choose the direction.
        let toward = limb_direction_toward(geo.moon, geo.sun, inner && geo.mr < geo.sr)?;
        let to_body = eph.lunar_limb_to_body_at(tt, ApparentFrame::TrueEquatorOfDate)?;
        let view = view_in_rotated_frame(to_body, geo.moon.map(|x| -x), toward)?;
        let radius_km = model.radius_m(view)? / 1000.0;
        if !radius_km.is_finite() || radius_km <= 0.0 {
            return Err(Error::InvalidLunarLimbView);
        }
        geo.mr = degrees(radius_km.atan2(norm(geo.moon)));
    }
    Ok(geo)
}

fn refine_maximum(
    mut t: JulianDate,
    mut magnitude: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<JulianDate, Error> {
    let mut step = 1.0 / 96.0;
    for _ in 0..10 {
        let fm = magnitude(shift_days(t, -step)?)?;
        let f0 = magnitude(t)?;
        let fp = magnitude(shift_days(t, step)?)?;
        let curvature = fp + fm - 2.0 * f0;
        if curvature < 0.0 && curvature.abs() >= 1e-15 {
            let offset = step * (fm - fp) / (2.0 * curvature);
            if offset.is_finite() {
                t = shift_days(t, offset.clamp(-2.0 * step, 2.0 * step))?;
            }
        }
        step *= 0.5;
    }
    Ok(t)
}

struct LocalPeak {
    kind: SolarEclipseKind,
    maximum: JulianDate,
    magnitude: f64,
    obscuration: f64,
    altitude: f64,
    profiled_contacts: Option<LocalSolarEclipseContacts>,
}

impl LocalPeak {
    fn with_contacts(&self, contacts: LocalSolarEclipseContacts) -> LocalSolarEclipse {
        LocalSolarEclipse {
            kind: self.kind,
            maximum: self.maximum,
            magnitude: self.magnitude,
            obscuration: self.obscuration,
            sun_altitude_rad: self.altitude,
            contacts,
            central_duration_seconds: contacts
                .c2
                .zip(contacts.c3)
                .map(|(a, b)| days_from(b, a) * DAY),
        }
    }
}

fn fit_local_station_track(
    eph: &mut Ephemeris,
    site: &Site,
    seed: JulianDate,
    models: EclipseModels<'_>,
) -> Option<super::track::ApparentTrack> {
    if models.limb.is_some() || models.corrections.is_some() || !eph.can_fit_eclipse_track() {
        return None;
    }
    super::track::ApparentTrack::fit_with_half_span(seed, 3.0 * 3600.0, |tt| {
        let ut1 = eph.tt_to_ut1(tt)?;
        Ok(station_apparent_pair(eph, site, tt, ut1, None)?.0)
    })
    .ok()
}

fn track_station_geometry(
    site: &Site,
    pair: [Vector; 2],
    models: EclipseModels<'_>,
) -> Result<LocalGeometry, Error> {
    // Contact and overlap residuals depend on the rays, not the hour angle.
    let mut g = site.station_geometry(pair, 0.0)?;
    g.mr = degrees(models.moon_radius.km().atan2(norm(g.moon)));
    Ok(g)
}

fn refine_peak(
    eph: &mut Ephemeris,
    site: &Site,
    seed: JulianDate,
    models: EclipseModels<'_>,
    track: Option<&super::track::ApparentTrack>,
) -> Result<Option<LocalPeak>, Error> {
    let geometry = |eph: &mut Ephemeris, tt| geometry_with_models(eph, site, tt, models);
    // The exact geometry still determines the output and type.
    let maximum = refine_maximum(seed, |tt| {
        if let Some(pair) = track.and_then(|fit| fit.at(tt)) {
            Ok(track_station_geometry(site, pair, models)?.overlap_magnitude())
        } else {
            Ok(geometry(eph, tt)?.overlap_magnitude())
        }
    })?;
    if let Some(limb) = models.limb {
        let Some((maximum, kind, contacts)) =
            profiled::solve(eph, site, maximum, limb, models.corrections)?
        else {
            return Ok(None);
        };
        let g = geometry(eph, maximum)?;
        return Ok(Some(LocalPeak {
            kind,
            maximum,
            magnitude: g.magnitude().max(0.0),
            obscuration: g.obscuration(),
            altitude: g.altitude(site.lat),
            profiled_contacts: Some(contacts),
        }));
    }
    let peak = geometry(eph, maximum)?;
    let magnitude = peak.magnitude();
    if magnitude <= 0.0 {
        return Ok(None);
    }

    let mut kind = SolarEclipseKind::Partial;
    if peak.contact(true) <= 0.0 {
        let mut total = peak.mr >= peak.sr;
        let mut annular = !total;
        for offset in [-1.0 / 24.0, 1.0 / 24.0] {
            let sample = geometry(eph, shift_days(maximum, offset)?)?;
            if sample.contact(true) <= 0.0 {
                if sample.mr >= sample.sr {
                    total = true;
                } else {
                    annular = true;
                }
            }
        }
        kind = if total && annular {
            SolarEclipseKind::Hybrid
        } else if peak.mr >= peak.sr {
            SolarEclipseKind::Total
        } else {
            SolarEclipseKind::Annular
        };
    }
    Ok(Some(LocalPeak {
        kind,
        maximum,
        magnitude,
        obscuration: peak.obscuration(),
        altitude: peak.altitude(site.lat),
        profiled_contacts: None,
    }))
}

fn correct_contact(
    mut t: JulianDate,
    eval: &mut impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Option<JulianDate>, Error> {
    const DERIVATIVE_STEP: f64 = 0.5 / DAY;
    for _ in 0..2 {
        let f0 = eval(t)?;
        let fm = eval(shift_days(t, -DERIVATIVE_STEP)?)?;
        let fp = eval(shift_days(t, DERIVATIVE_STEP)?)?;
        if !f0.is_finite() || !fm.is_finite() || !fp.is_finite() {
            return Ok(None);
        }
        let slope = (fp - fm) / (2.0 * DERIVATIVE_STEP);
        if !slope.is_finite() || slope.abs() < 1e-12 {
            return Ok(None);
        }
        let correction = -f0 / slope;
        if !correction.is_finite() || correction.abs() > 30.0 / DAY {
            return Ok(None);
        }
        t = shift_days(t, correction)?;
        if correction.abs() < 0.01 / DAY {
            break;
        }
    }
    Ok(Some(t))
}

fn refine_contact(
    seed: JulianDate,
    inner: bool,
    mut eval: impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<JulianDate, Error> {
    if let Some(t) = correct_contact(seed, &mut eval)? {
        return Ok(t);
    }
    // Same recovery as the original solver for a poor polynomial seed.
    let radius = if inner { 2.0 / 1440.0 } else { 20.0 / 1440.0 };
    let step = if inner { 2.0 / DAY } else { 5.0 / DAY };
    let mut previous_t = shift_days(seed, -radius)?;
    let mut previous_v = eval(previous_t)?;
    let mut offset = -radius + step;
    let mut bracket = None;
    while offset <= radius + step * 0.5 {
        let t = shift_days(seed, offset)?;
        let v = eval(t)?;
        if previous_v.is_finite() && v.is_finite() && previous_v * v <= 0.0 {
            bracket = Some((previous_t, t, previous_v));
            break;
        }
        previous_t = t;
        previous_v = v;
        offset += step;
    }
    let (mut lo, mut hi, mut flo) = bracket.ok_or(FAILURE)?;
    for _ in 0..24 {
        let width = days_from(hi, lo);
        if width * DAY <= 0.02 {
            break;
        }
        let mid = shift_days(lo, 0.5 * width)?;
        let fm = eval(mid)?;
        if !fm.is_finite() {
            return Err(FAILURE);
        }
        if flo * fm <= 0.0 {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    let root = shift_days(lo, 0.5 * days_from(hi, lo))?;
    Ok(correct_contact(root, &mut eval)?.unwrap_or(root))
}

pub(super) fn route_inner_contact_duration(
    eph: &mut Ephemeris,
    tt: JulianDate,
    observer: GeodeticObserver,
    seed_seconds: f64,
    models: EclipseModels<'_>,
) -> Result<f64, Error> {
    if !(seed_seconds.is_finite() && seed_seconds > 0.0) {
        return Err(FAILURE);
    }
    let site = Site::new(observer)?;
    let mut evaluate = |epoch| Ok(contact_geometry(eph, &site, epoch, true, models)?.contact(true));
    let start = refine_contact(tt.add_seconds(-0.5 * seed_seconds)?, true, &mut evaluate)?;
    let end = refine_contact(tt.add_seconds(0.5 * seed_seconds)?, true, &mut evaluate)?;
    if !(start <= tt && tt <= end && start < end) {
        return Err(FAILURE);
    }
    Ok(end.seconds_since(start))
}

fn complete_contacts(
    eph: &mut Ephemeris,
    site: &Site,
    peak: &LocalPeak,
    polynomial: &Polynomial,
    models: EclipseModels<'_>,
) -> Result<LocalSolarEclipse, Error> {
    complete_contacts_from_seeds(eph, site, peak, models, |inner| {
        polynomial.contact_seeds(site.besselian(), peak.maximum, inner)
    })
}

fn complete_contacts_from_seeds(
    eph: &mut Ephemeris,
    site: &Site,
    peak: &LocalPeak,
    models: EclipseModels<'_>,
    mut seeds: impl FnMut(bool) -> Result<(JulianDate, JulianDate), Error>,
) -> Result<LocalSolarEclipse, Error> {
    let mut solve_pair = |inner| {
        let (before, after) = seeds(inner)?;
        let mut scalar = |tt| Ok(geometry_with_models(eph, site, tt, models)?.contact(inner));
        let before = refine_contact(before, inner, &mut scalar)?;
        let after = refine_contact(after, inner, &mut scalar)?;
        Ok::<_, Error>((before, after))
    };
    let (c1, c4) = solve_pair(false)?;
    let inner = if peak.kind == SolarEclipseKind::Partial {
        None
    } else {
        let (c2, c3) = solve_pair(true)?;
        (c3 >= c2).then_some((c2, c3))
    };
    Ok(peak.with_contacts(LocalSolarEclipseContacts {
        c1,
        c2: inner.map(|(c2, _)| c2),
        c3: inner.map(|(_, c3)| c3),
        c4,
    }))
}

fn contacts_from_station_track(
    eph: &mut Ephemeris,
    site: &Site,
    peak: &LocalPeak,
    track: &super::track::ApparentTrack,
    models: EclipseModels<'_>,
) -> Option<LocalSolarEclipse> {
    let center = track.fraction_at(peak.maximum);
    let seeds = |inner| {
        let scalar = |x| {
            let pair = track.at_fraction(x)?;
            Some(
                track_station_geometry(site, pair, models)
                    .ok()?
                    .contact(inner),
            )
        };
        if !(scalar(center)? < 0.0) {
            return None;
        }
        let find = |boundary| {
            if !(scalar(boundary)? > 0.0) {
                return None;
            }
            let (mut inside, mut outside) = (center, boundary);
            // Sub-millisecond initial bracket. The final correction uses
            // the same true-ephemeris solver as the Besselian-seeded path.
            for _ in 0..25 {
                let x = 0.5 * (inside + outside);
                if scalar(x)? > 0.0 {
                    outside = x;
                } else {
                    inside = x;
                }
            }
            track.time_at_fraction(0.5 * (inside + outside)).ok()
        };
        Some((find(-1.0)?, find(1.0)?))
    };
    let outer = seeds(false)?;
    let inner = if peak.kind == SolarEclipseKind::Partial {
        None
    } else {
        Some(seeds(true)?)
    };
    let result = complete_contacts_from_seeds(eph, site, peak, models, |inner_contact| {
        if inner_contact {
            inner.ok_or(FAILURE)
        } else {
            Ok(outer)
        }
    })
    .ok()?;
    let c = result.contacts;
    if !(c.c1 < peak.maximum && peak.maximum < c.c4) {
        return None;
    }
    if inner.is_some() {
        let (c2, c3) = (c.c2?, c.c3?);
        if !(c.c1 < c2 && c2 <= peak.maximum && peak.maximum <= c3 && c3 < c.c4) {
            return None;
        }
    }
    Some(result)
}

impl Ephemeris {
    /// Position and vertex angles for the first and last exterior contacts.
    /// The epochs are TT and should come from the same site and optics.
    pub fn local_solar_eclipse_contact_angles_tt(
        &mut self,
        event: &LocalSolarEclipse,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<[SolarEclipseContactAngles; 2], Error> {
        self.local_solar_eclipse_contact_angles(event, observer, models, false)
    }

    /// As the TT contact-angle query, with an event whose epochs use UT1.
    pub fn local_solar_eclipse_contact_angles_ut1(
        &mut self,
        event: &LocalSolarEclipse,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<[SolarEclipseContactAngles; 2], Error> {
        self.local_solar_eclipse_contact_angles(event, observer, models, true)
    }

    fn local_solar_eclipse_contact_angles(
        &mut self,
        event: &LocalSolarEclipse,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
        ut1: bool,
    ) -> Result<[SolarEclipseContactAngles; 2], Error> {
        let site = Site::new(observer)?;
        let mut at = |t| {
            let tt = if ut1 { self.ut1_to_tt(t)? } else { t };
            let g = geometry_with_models(self, &site, tt, models)?;
            let (x, y) = g.xy();
            let pa = x.atan2(y);
            let [x, y, z] = g.sun;
            let hour = g.lst - y.atan2(x);
            let dec = z.atan2(x.hypot(y));
            let q = hour
                .sin()
                .atan2(dec.tan() * site.lat.cos() - site.lat.sin() * hour.cos());
            Ok::<_, Error>(SolarEclipseContactAngles {
                position_angle_rad: pa,
                vertex_angle_rad: pa - q,
            })
        };
        Ok([at(event.contacts.c1)?, at(event.contacts.c4)?])
    }

    /// Compute local solar eclipse circumstances at an exact TT instant.
    /// This does not search for an event or discard results below the horizon.
    pub fn local_solar_eclipse_circumstances_tt(
        &mut self,
        tt: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        self.local_solar_eclipse_circumstances(tt, self.tt_to_ut1(tt)?, observer)
    }

    /// Compute local solar eclipse circumstances at an exact UT1 instant.
    pub fn local_solar_eclipse_circumstances_ut1(
        &mut self,
        ut1: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        self.local_solar_eclipse_circumstances(self.ut1_to_tt(ut1)?, ut1, observer)
    }

    /// Compute local solar eclipse circumstances at an exact TT instant with
    /// explicit optics. There is no event search or horizon clipping.
    pub fn local_solar_eclipse_circumstances_tt_with_corrections(
        &mut self,
        tt: JulianDate,
        observer: GeodeticObserver,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        self.local_solar_eclipse_circumstances_configured(
            tt,
            self.tt_to_ut1(tt)?,
            observer,
            Some(corrections),
        )
    }

    /// As the TT circumstances query, with the instant supplied in UT1.
    pub fn local_solar_eclipse_circumstances_ut1_with_corrections(
        &mut self,
        ut1: JulianDate,
        observer: GeodeticObserver,
        corrections: ApparentCorrections<'_>,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        self.local_solar_eclipse_circumstances_configured(
            self.ut1_to_tt(ut1)?,
            ut1,
            observer,
            Some(corrections),
        )
    }

    pub(super) fn local_solar_eclipse_circumstances(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        self.local_solar_eclipse_circumstances_configured(tt, ut1, observer, None)
    }

    pub(super) fn local_solar_eclipse_circumstances_configured(
        &mut self,
        tt: JulianDate,
        ut1: JulianDate,
        observer: GeodeticObserver,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<LocalSolarEclipseCircumstances, Error> {
        let site = Site::new(observer)?;
        let station = station_geometry_at(self, &site, tt, ut1, corrections)?;
        Ok(circumstances_at_site(station, tt, ut1, &site))
    }

    /// Solve the local geometric eclipse near an approximate global eclipse
    /// maximum or conjunction in TT. Supply a WGS84 observer with no polar
    /// motion/LOD corrections. Returns `None` if the discs do not overlap at
    /// the site. Contact times are not clipped to the horizon; there is no
    /// atmospheric refraction or terrain-dependent lunar limb profile.
    ///
    /// This is a fixed-event solve, not a date-range search. Use a nearby
    /// global maximum from [`Self::search_solar_eclipse_tt`] as the seed.
    /// For eligible optics the solver reuses a station fit for the peak and
    /// contact brackets, then refines the contacts against the ephemeris.
    pub fn solve_local_solar_eclipse_tt(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse(seed, observer, EclipseModels::default())
    }

    /// Solve a local eclipse with the selected limb and optics.
    pub fn solve_local_solar_eclipse_tt_with_models(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse(seed, observer, models)
    }

    /// Solve a local eclipse with the selected limb and optics.
    pub fn solve_local_solar_eclipse_ut1_with_models(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse_in_ut1(seed, observer, models)
    }

    fn solve_local_solar_eclipse(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse_using_track(seed, observer, models, true)
    }

    fn solve_local_solar_eclipse_using_track(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
        use_track: bool,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        let site = Site::new(observer)?;
        let besselian_site = site.besselian();
        let polynomial = Polynomial::fit(seed, models.moon_radius.km(), |tt| {
            Ok((seed_pair(self, tt, models.corrections)?, gast_at(self, tt)?))
        })?;
        let local_seed = polynomial.maximum_seed(besselian_site)?;
        let track = if use_track {
            fit_local_station_track(self, &site, local_seed, models)
        } else {
            None
        };
        let Some(peak) = refine_peak(self, &site, local_seed, models, track.as_ref())? else {
            return Ok(None);
        };
        if let Some(contacts) = peak.profiled_contacts {
            return Ok(Some(peak.with_contacts(contacts)));
        }
        if let Some(event) = track
            .as_ref()
            .and_then(|track| contacts_from_station_track(self, &site, &peak, track, models))
        {
            return Ok(Some(event));
        }

        // Without usable fitted contact seeds, rebuild the ordinary
        // Besselian polynomial at maximum for both contact pairs.
        let contacts = {
            let mut series = CorrectionSeries::for_targets(
                self,
                peak.maximum,
                2,
                ECLIPSE_TARGETS,
                models.corrections,
            )?;
            Polynomial::fit(peak.maximum, models.moon_radius.km(), |tt| {
                Ok((series.at(tt)?, gast_at(series.eph, tt)?))
            })?
        };
        complete_contacts(self, &site, &peak, &contacts, models).map(Some)
    }

    /// Same geometric solve as [`Self::solve_local_solar_eclipse_tt`], with
    /// UT1 input and output. Uses the loaded DE solution's Delta T preset.
    pub fn solve_local_solar_eclipse_ut1(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse_in_ut1(seed, observer, EclipseModels::default())
    }

    /// Solve an identified eclipse with explicit deflectors and optional
    /// Shapiro delay. The Besselian seeds use corrected geocentric rays;
    /// maximum and contacts use corrected rays from the actual WGS84 station.
    /// The circular limb, contact solver and absence of horizon clipping are
    /// the same as in [`Self::solve_local_solar_eclipse_tt`].
    pub fn solve_local_solar_eclipse_tt_with_corrections(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse(
            seed,
            observer,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    /// As [`Self::solve_local_solar_eclipse_tt_with_corrections`], with UT1 times.
    pub fn solve_local_solar_eclipse_ut1_with_corrections(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        corrections: ApparentCorrections<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse_in_ut1(
            seed,
            observer,
            EclipseModels::with_corrections(corrections)?,
        )
    }

    fn solve_local_solar_eclipse_in_ut1(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        models: EclipseModels<'_>,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        let tt = self.ut1_to_tt(seed)?;
        let Some(mut e) = self.solve_local_solar_eclipse(tt, observer, models)? else {
            return Ok(None);
        };
        e.maximum = self.tt_to_ut1(e.maximum)?;
        e.contacts.c1 = self.tt_to_ut1(e.contacts.c1)?;
        e.contacts.c2 = e.contacts.c2.map(|t| self.tt_to_ut1(t)).transpose()?;
        e.contacts.c3 = e.contacts.c3.map(|t| self.tt_to_ut1(t)).transpose()?;
        e.contacts.c4 = self.tt_to_ut1(e.contacts.c4)?;
        Ok(Some(e))
    }

    /// As [`Self::solve_local_solar_eclipse_tt`], using an explicit TLL1
    /// model for the contacts and eclipse kind. The maximum uses smooth
    /// discs unless it falls outside the TLL1 eclipse, in which case the
    /// maximum directional overlap is used. C2/C3 delimit one contiguous
    /// central interval when the terrain causes several. Magnitude and
    /// obscuration still use smooth discs at the reported time.
    /// Model coverage errors are not retried with a circular limb.
    pub fn solve_local_solar_eclipse_tt_with_limb(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse(seed, observer, EclipseModels::with_limb(limb))
    }

    /// As [`Self::solve_local_solar_eclipse_tt_with_limb`], with UT1 times.
    pub fn solve_local_solar_eclipse_ut1_with_limb(
        &mut self,
        seed: JulianDate,
        observer: GeodeticObserver,
        limb: &LunarLimbModel,
    ) -> Result<Option<LocalSolarEclipse>, Error> {
        self.solve_local_solar_eclipse_in_ut1(seed, observer, EclipseModels::with_limb(limb))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn separation_resolves_nearly_aligned_station_rays() {
        let sun = [1.5e8, 0.0, 0.0];
        let moon = [4e5, 4e-5, 0.0];
        let opposite = [-4e5, 4e-5, 0.0];
        assert!((angular_separation_deg(sun, moon) - degrees(1e-10)).abs() < 1e-16);
        assert!((angular_separation_deg(sun, opposite) - degrees(PI - 1e-10)).abs() < 1e-13);
        assert!(angular_separation_deg(sun, [0.0; 3]).is_nan());
    }

    #[test]
    fn exact_contact_refinement_recovers_a_poor_seed() {
        let root = JulianDate::from_parts(2_460_409, 0.9999).unwrap();
        for (inner, offset_seconds) in [(false, 480.0), (true, 40.0)] {
            let seed = root.add_seconds(offset_seconds).unwrap();
            let recovered = refine_contact(seed, inner, |tt| Ok(tt.seconds_since(root))).unwrap();
            assert!(recovered.seconds_since(root).abs() < 1e-8);
        }
    }
}
