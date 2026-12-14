//! Geocentric Mercury and Venus transits.
//! Port of the next/previous search in Taiyin's runtime/events/event_search.cpp
//! (Apache-2.0). All candidate and contact dates here are UT1.

use std::f64::consts::TAU;

use crate::apparent::SUN;
use crate::{
    ApparentFrame, Ephemeris, Error, GeodeticObserver, HorizonOptions, InnerPlanet, JulianDate,
    Refraction, RiseSet, RiseSetOutcome,
};

const DAY: f64 = 86_400.0;
const CONTACT_PROBE_DAYS: f64 = 0.02;
const TIME_TOLERANCE_DAYS: f64 = 1e-7;
const CONTACT_RESIDUAL_RAD: f64 = 1e-12;
const MAX_CONTACT_ITERATIONS: usize = 64;
const MAX_CANDIDATE_CYCLES: usize = 100_000;
const NODE_GATE_RAD: f64 = 2.0_f64.to_radians();
// This is the C++ apparent-disc convention used by planetary transits,
// not its solar-eclipse or rise/set radius.
const APPARENT_SUN_RADIUS_KM: f64 = 696_000.0;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SolarTransitDirection {
    #[default]
    Forward,
    Backward,
}

/// Ephemeris target to use for the planet's distance when sizing its disc.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SolarTransitRadiusTarget {
    /// Require the physical center (NAIF 199 or 299).
    #[default]
    PhysicalCenter,
    /// Explicitly use the system barycenter with the same physical disc radius.
    Barycenter,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolarTransitOptions {
    pub direction: SolarTransitDirection,
    pub radius_target: SolarTransitRadiusTarget,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolarTransitKind {
    Grazing,
    FullDisc,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarTransitContacts {
    pub t1_ut1: JulianDate,
    pub t2_ut1: Option<JulianDate>,
    pub t3_ut1: Option<JulianDate>,
    pub t4_ut1: JulianDate,
}

/// Transit as seen from Earth's center, independent of local daylight.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarTransit {
    pub planet: InnerPlanet,
    pub kind: SolarTransitKind,
    pub greatest_ut1: JulianDate,
    pub minimum_separation_rad: f64,
    pub sun_radius_rad: f64,
    pub planet_radius_rad: f64,
    pub contacts: SolarTransitContacts,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarTransitContactVisibility {
    pub ut1: JulianDate,
    pub altitude_rad: f64,
    pub azimuth_rad: Option<f64>,
    pub visible: bool,
}

/// The station's geometry is not clipped to the horizon.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalSolarTransit {
    pub global: SolarTransit,
    pub topocentric: SolarTransit,
    /// T1, T2, greatest, T3, T4 in that order.
    pub visibility: [Option<SolarTransitContactVisibility>; 5],
    pub sunrise_ut1: Option<JulianDate>,
    pub sunset_ut1: Option<JulianDate>,
    pub visible: bool,
}

type PoissonTerm = (f64, u8, f64, f64);

const MERCURY_TERMS: &[PoissonTerm] = &[
    (
        0.017247859678,
        0,
        -6.20638946776787037e+00,
        3.26711984637353270e+00,
    ),
    (
        0.017247859678,
        1,
        -8.54038736447258251e-01,
        -8.18940812350077985e-01,
    ),
    (
        0.015504280643,
        0,
        -5.56425077575121052e-01,
        -7.33997267195320990e-01,
    ),
    (
        0.015504280643,
        1,
        -3.09314315764283643e-01,
        1.39710409246646905e-01,
    ),
    (
        0.001743579035,
        0,
        -3.93980171670783030e-02,
        1.66951167833826769e-01,
    ),
    (
        0.001743579035,
        1,
        -1.05431449956147671e-01,
        -1.55626554371668373e-02,
    ),
];
const VENUS_TERMS: &[PoissonTerm] = &[
    (
        0.001368061037,
        0,
        2.02521593051717907e+00,
        5.07866972848727505e-01,
    ),
    (
        0.001368061037,
        1,
        -2.30283733010666403e+00,
        -3.68834758209282487e+00,
    ),
    (
        0.001368061037,
        2,
        -2.28714726775616484e+00,
        6.08633826811089307e+00,
    ),
];

struct Model {
    body: i32,
    body_radius_km: f64,
    base: JulianDate,
    period: f64,
    conjunction_step: f64,
    candidate_half_window: f64,
    empirical_half_window: f64,
    minimum_wide_half_window: f64,
    poly: [f64; 4],
    terms: &'static [PoissonTerm],
}

impl Model {
    fn for_planet(planet: InnerPlanet) -> Result<Self, Error> {
        let (body, _, body_radius_km) = planet.target_step_radius();
        let (base, period, step, candidate, empirical, wide, poly, terms) = match planet {
            InnerPlanet::Mercury => (
                JulianDate::from_parts(2_458_799, 0.138751322404)?,
                115.8774777586,
                5.0,
                1.5,
                3.0,
                16.0,
                [
                    -2.65805822841193162e+00,
                    3.09964177813690372e-02,
                    -2.44183172519672961e-02,
                    -2.01749954676924241e-02,
                ],
                MERCURY_TERMS,
            ),
            InnerPlanet::Venus => (
                JulianDate::from_parts(2_453_164, 0.847039)?,
                583.921361,
                20.0,
                3.0,
                1.0,
                20.0,
                [
                    -3.11120064292121801e-01,
                    6.34635798888830038e-01,
                    -6.83170651565805009e+00,
                    -4.43787328901102396e-01,
                ],
                VENUS_TERMS,
            ),
        };
        Ok(Self {
            body,
            body_radius_km,
            base,
            period,
            conjunction_step: step,
            candidate_half_window: candidate,
            empirical_half_window: empirical,
            minimum_wide_half_window: wide,
            poly,
            terms,
        })
    }

    fn start_cycle(&self, start: JulianDate, reverse: bool) -> i64 {
        let raw = span(start, self.base) / self.period;
        if reverse {
            raw.ceil() as i64 + 1
        } else {
            raw.floor() as i64 - 1
        }
    }

    fn empirical_correction_days(&self, k: i64) -> f64 {
        let x = k as f64 / 50_000.0;
        let [p0, p1, p2, p3] = self.poly;
        let mut correction = ((p3 * x + p2) * x + p1) * x + p0;
        for &(freq, power, sin_coeff, cos_coeff) in self.terms {
            let mut scale = 1.0;
            for _ in 0..power {
                scale *= x;
            }
            let angle = TAU * freq * k as f64;
            correction += scale * (sin_coeff * angle.sin() + cos_coeff * angle.cos());
        }
        correction
    }

    fn wide_half_window(&self, k: i64) -> f64 {
        (0.52 * self.period).min(
            self.minimum_wide_half_window
                .max(2.0 + (k as f64).abs() * 0.0012),
        )
    }

    fn radius_id(&self, target: SolarTransitRadiusTarget) -> i32 {
        match target {
            SolarTransitRadiusTarget::PhysicalCenter => self.body * 100 + 99,
            SolarTransitRadiusTarget::Barycenter => self.body,
        }
    }
}

fn offset(t: JulianDate, days: f64) -> Result<JulianDate, Error> {
    t.add_seconds(days * DAY)
}

fn span(later: JulianDate, earlier: JulianDate) -> f64 {
    later.seconds_since(earlier) / DAY
}

fn solve_contact(
    greatest: JulianDate,
    direction: f64,
    max_offset: f64,
    eval: &mut impl FnMut(JulianDate) -> Result<f64, Error>,
) -> Result<Option<JulianDate>, Error> {
    if eval(greatest)? > 0.0 {
        return Ok(None);
    }
    let mut inside = greatest;
    let mut distance = CONTACT_PROBE_DAYS;
    let outside = loop {
        if distance > max_offset + 1e-12 {
            return Ok(None);
        }
        let t = offset(greatest, direction * distance)?;
        if eval(t)? >= 0.0 {
            break t;
        }
        inside = t;
        distance += CONTACT_PROBE_DAYS;
    };
    let (mut lo, mut hi) = if direction < 0.0 {
        (outside, inside)
    } else {
        (inside, outside)
    };
    for _ in 0..MAX_CONTACT_ITERATIONS {
        let width = span(hi, lo);
        let mid = offset(lo, 0.5 * width)?;
        let residual = eval(mid)?;
        if width <= TIME_TOLERANCE_DAYS || residual.abs() <= CONTACT_RESIDUAL_RAD {
            return Ok(Some(mid));
        }
        if (direction < 0.0) == (residual <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(Some(offset(lo, 0.5 * span(hi, lo))?))
}

impl Ephemeris {
    fn transit_conjunction_near(
        &mut self,
        model: &Model,
        seed: JulianDate,
        half_window: f64,
    ) -> Result<Option<JulianDate>, Error> {
        let dates = self.search_body_aspect_crossings_ut1(
            model.body,
            SUN,
            0.0,
            offset(seed, -half_window)?,
            offset(seed, half_window)?,
            Some(model.conjunction_step),
        )?;
        let mut best = None;
        let mut best_delta = f64::INFINITY;
        for t in dates {
            let tt = self.ut1_to_tt(t)?;
            let body_distance = self.apparent_tt(model.body, tt)?.distance_km;
            let sun_distance = self.apparent_tt(SUN, tt)?.distance_km;
            let delta = span(t, seed).abs();
            if body_distance < sun_distance && delta < best_delta {
                best = Some(t);
                best_delta = delta;
            }
        }
        Ok(best)
    }

    fn transit_conjunction(&mut self, model: &Model, k: i64) -> Result<Option<JulianDate>, Error> {
        let mean = offset(model.base, k as f64 * model.period)?;
        let empirical = offset(mean, model.empirical_correction_days(k))?;
        if let Some(t) =
            self.transit_conjunction_near(model, empirical, model.empirical_half_window)?
        {
            return Ok(Some(t));
        }
        // A wider numerical bracket on the SAME ephemeris. An evaluation
        // error above never triggers this branch.
        self.transit_conjunction_near(model, mean, model.wide_half_window(k))
    }

    fn transit_radii(
        &mut self,
        model: &Model,
        ut1: JulianDate,
        target: SolarTransitRadiusTarget,
    ) -> Result<(f64, f64), Error> {
        let sun = self.phenomena_ut1(SUN, ut1, APPARENT_SUN_RADIUS_KM)?;
        let body = self.phenomena_ut1(model.radius_id(target), ut1, model.body_radius_km)?;
        Ok((
            0.5 * sun.apparent_diameter_rad,
            0.5 * body.apparent_diameter_rad,
        ))
    }

    fn transit_contact_pair(
        &mut self,
        model: &Model,
        greatest: JulianDate,
        target: SolarTransitRadiusTarget,
        radius_sign: f64,
    ) -> Result<Option<(JulianDate, JulianDate)>, Error> {
        let mut residual = |ut1| {
            let sep = self.angular_separation_at_ut1(model.body, SUN, ut1)?;
            let (sun, body) = self.transit_radii(model, ut1, target)?;
            let radius = sun + radius_sign * body;
            if !radius.is_finite() || radius <= 0.0 {
                return Err(Error::UndefinedDirection);
            }
            Ok(sep - radius)
        };
        let Some(ingress) =
            solve_contact(greatest, -1.0, model.candidate_half_window, &mut residual)?
        else {
            return Ok(None);
        };
        let egress = solve_contact(greatest, 1.0, model.candidate_half_window, &mut residual)?;
        Ok(egress.map(|end| (ingress, end)))
    }

    fn geocentric_solar_transit_candidate(
        &mut self,
        planet: InnerPlanet,
        model: &Model,
        conjunction: JulianDate,
        target: SolarTransitRadiusTarget,
    ) -> Result<Option<SolarTransit>, Error> {
        let start = offset(conjunction, -model.candidate_half_window)?;
        let end = offset(conjunction, model.candidate_half_window)?;
        let minimum =
            self.search_minimum_angular_separation_ut1(model.body, SUN, start, end, 0.03)?;
        let greatest = minimum.time;
        if greatest <= offset(start, TIME_TOLERANCE_DAYS)?
            || greatest >= offset(end, -TIME_TOLERANCE_DAYS)?
        {
            return Ok(None);
        }
        let (sun, body) = self.transit_radii(model, greatest, target)?;
        let exterior = sun + body;
        let interior = sun - body;
        let separation = minimum.separation_rad;
        if !exterior.is_finite()
            || !interior.is_finite()
            || interior <= 0.0
            || separation > exterior
        {
            return Ok(None);
        }
        let Some((t1, t4)) = self.transit_contact_pair(model, greatest, target, 1.0)? else {
            return Ok(None);
        };
        let (kind, t2, t3) = if separation <= interior {
            let Some((t2, t3)) = self.transit_contact_pair(model, greatest, target, -1.0)? else {
                return Ok(None);
            };
            (SolarTransitKind::FullDisc, Some(t2), Some(t3))
        } else {
            (SolarTransitKind::Grazing, None, None)
        };
        Ok(Some(SolarTransit {
            planet,
            kind,
            greatest_ut1: greatest,
            minimum_separation_rad: separation,
            sun_radius_rad: sun,
            planet_radius_rad: body,
            contacts: SolarTransitContacts {
                t1_ut1: t1,
                t2_ut1: t2,
                t3_ut1: t3,
                t4_ut1: t4,
            },
        }))
    }

    /// Search for the next or previous geocentric transit of Mercury or Venus.
    /// The start is exclusive at greatest transit, not at first or last contact.
    /// A grazing transit has no inner contacts. Missing data is an error,
    /// including the padding needed to resolve the initial conjunction.
    pub fn search_solar_transit_ut1(
        &mut self,
        planet: InnerPlanet,
        start: JulianDate,
        options: SolarTransitOptions,
    ) -> Result<Option<SolarTransit>, Error> {
        let model = Model::for_planet(planet)?;
        let reverse = options.direction == SolarTransitDirection::Backward;
        let direction = if reverse { -1 } else { 1 };
        let limit = offset(start, direction as f64 * TIME_TOLERANCE_DAYS)?;
        let first = model.start_cycle(start, reverse);
        for i in 0..MAX_CANDIDATE_CYCLES {
            let k = first + direction * i as i64;
            let Some(conjunction) = self.transit_conjunction(&model, k)? else {
                continue;
            };
            let tt = self.ut1_to_tt(conjunction)?;
            let body =
                self.apparent_tt_in_frame(model.body, tt, ApparentFrame::TrueEclipticOfDate)?;
            if body.latitude_rad.abs() > NODE_GATE_RAD {
                continue;
            }
            if let Some(r) = self.geocentric_solar_transit_candidate(
                planet,
                &model,
                conjunction,
                options.radius_target,
            )? {
                let beyond_start = if reverse {
                    r.greatest_ut1 < limit
                } else {
                    r.greatest_ut1 > limit
                };
                if beyond_start {
                    return Ok(Some(r));
                }
            }
        }
        Ok(None)
    }

    /// Compute station contacts and daylight for a supplied global transit.
    /// Use the same explicit radius target as the global search.
    pub fn local_solar_transit_ut1(
        &mut self,
        global: &SolarTransit,
        site: GeodeticObserver,
        radius_target: SolarTransitRadiusTarget,
        refraction: Refraction,
    ) -> Result<Option<LocalSolarTransit>, Error> {
        site.validate()?;
        refraction.validate()?;
        if site.earth_rotation != crate::EarthRotationCorrections::default() {
            return Err(Error::InvalidObserver);
        }
        let model = Model::for_planet(global.planet)?;
        let start = offset(global.greatest_ut1, -0.35)?;
        let end = offset(global.greatest_ut1, 0.35)?;
        let mut a = 0.0;
        let mut b = span(end, start);
        let phi = 0.618_033_988_749_894_9;
        let mut c = b - phi * (b - a);
        let mut d = a + phi * (b - a);
        let eval = |eph: &mut Self, id, tt, station| {
            eph.apparent_cartesian_for_body_configured(
                id,
                crate::body_id::EARTH,
                tt,
                ApparentFrame::TrueEclipticOfDate,
                Some(station),
                None,
            )
        };
        let separation = |eph: &mut Self, t| -> Result<f64, Error> {
            let tt = eph.ut1_to_tt(t)?;
            let station = eph.simple_station_at(site, t, tt)?;
            let body = eval(eph, model.body, tt, station)?.position_km();
            let sun = eval(eph, SUN, tt, station)?.position_km();
            let (body, _) = crate::apparent::direction(body)?;
            let (sun, _) = crate::apparent::direction(sun)?;
            Ok(crate::frames::dot(body, sun).clamp(-1.0, 1.0).acos())
        };
        let mut fc = separation(self, offset(start, c)?)?;
        let mut fd = separation(self, offset(start, d)?)?;
        for _ in 0..64 {
            if b - a <= TIME_TOLERANCE_DAYS {
                break;
            }
            if fc > fd {
                (a, c, fc) = (c, d, fd);
                d = a + phi * (b - a);
                fd = separation(self, offset(start, d)?)?;
            } else {
                (b, d, fd) = (d, c, fc);
                c = b - phi * (b - a);
                fc = separation(self, offset(start, c)?)?;
            }
        }
        let greatest = offset(start, 0.5 * (a + b))?;
        if greatest <= offset(start, TIME_TOLERANCE_DAYS)?
            || greatest >= offset(end, -TIME_TOLERANCE_DAYS)?
        {
            return Ok(None);
        }
        let radii = |eph: &mut Self, t| -> Result<(f64, f64), Error> {
            let tt = eph.ut1_to_tt(t)?;
            let station = eph.simple_station_at(site, t, tt)?;
            let sun = eval(eph, SUN, tt, station)?.distance_km;
            let body = eval(eph, model.radius_id(radius_target), tt, station)?.distance_km;
            Ok((
                (APPARENT_SUN_RADIUS_KM / sun).asin(),
                (model.body_radius_km / body).asin(),
            ))
        };
        let minimum = separation(self, greatest)?;
        let (sr, br) = radii(self, greatest)?;
        if !sr.is_finite() || !br.is_finite() || sr <= br || minimum > sr + br {
            return Ok(None);
        }
        let mut pair = |sign| -> Result<Option<(JulianDate, JulianDate)>, Error> {
            let mut residual = |t| {
                let sep = separation(self, t)?;
                let (sr, br) = radii(self, t)?;
                Ok(sep - (sr + sign * br))
            };
            let t1 = solve_contact(greatest, -1.0, model.candidate_half_window, &mut residual)?;
            let t4 = solve_contact(greatest, 1.0, model.candidate_half_window, &mut residual)?;
            Ok(t1.zip(t4))
        };
        let Some((t1, t4)) = pair(1.0)? else {
            return Ok(None);
        };
        let (kind, t2, t3) = if minimum <= sr - br {
            let Some((t2, t3)) = pair(-1.0)? else {
                return Ok(None);
            };
            (SolarTransitKind::FullDisc, Some(t2), Some(t3))
        } else {
            (SolarTransitKind::Grazing, None, None)
        };
        let topocentric = SolarTransit {
            planet: global.planet,
            kind,
            greatest_ut1: greatest,
            minimum_separation_rad: minimum,
            sun_radius_rad: sr,
            planet_radius_rad: br,
            contacts: SolarTransitContacts {
                t1_ut1: t1,
                t2_ut1: t2,
                t3_ut1: t3,
                t4_ut1: t4,
            },
        };
        let mut vis = [None; 5];
        for (slot, t) in vis
            .iter_mut()
            .zip([Some(t1), t2, Some(greatest), t3, Some(t4)])
        {
            if let Some(ut1) = t {
                let h = self
                    .horizontal_ut1(SUN, ut1, site)?
                    .with_refraction(refraction)?;
                *slot = Some(SolarTransitContactVisibility {
                    ut1,
                    altitude_rad: h.altitude_rad,
                    azimuth_rad: h.azimuth_rad,
                    visible: h.altitude_rad >= 0.0,
                });
            }
        }
        let mut visible = vis.iter().flatten().any(|c| c.visible);
        let horizon = HorizonOptions {
            refraction,
            disc: crate::Disc::Center,
            horizon_altitude_rad: 0.0,
        };
        let mut crossing = |event| {
            self.search_rise_set_ut1(
                SUN,
                offset(t1, -0.25)?,
                offset(t4, 0.25)?,
                site,
                event,
                horizon,
            )
            .map(|out| match out {
                RiseSetOutcome::Found(event) if (t1..=t4).contains(&event.ut1) => {
                    visible = true;
                    Some(event.ut1)
                }
                RiseSetOutcome::AboveHorizon => {
                    visible = true;
                    None
                }
                _ => None,
            })
        };
        let sunrise_ut1 = crossing(RiseSet::Rise)?;
        let sunset_ut1 = crossing(RiseSet::Set)?;
        Ok(Some(LocalSolarTransit {
            global: *global,
            topocentric,
            visibility: vis,
            sunrise_ut1,
            sunset_ut1,
            visible,
        }))
    }

    /// Search forward or backward by the station's greatest transit. Like
    /// Taiyin, this may return a real but locally invisible transit.
    pub fn search_local_solar_transit_ut1(
        &mut self,
        planet: InnerPlanet,
        start: JulianDate,
        site: GeodeticObserver,
        options: SolarTransitOptions,
        refraction: Refraction,
    ) -> Result<Option<LocalSolarTransit>, Error> {
        site.validate()?;
        refraction.validate()?;
        let reverse = options.direction == SolarTransitDirection::Backward;
        let direction = if reverse { -1.0 } else { 1.0 };
        // The local greatest can be on the other side of the starting
        // epoch from the geocentric greatest. Include its full solve window.
        let mut cursor = offset(start, -direction * 0.35)?;
        let boundary = offset(start, direction * TIME_TOLERANCE_DAYS)?;
        for _ in 0..MAX_CANDIDATE_CYCLES {
            let Some(global) = self.search_solar_transit_ut1(planet, cursor, options)? else {
                return Ok(None);
            };
            if let Some(local) =
                self.local_solar_transit_ut1(&global, site, options.radius_target, refraction)?
            {
                if direction * span(local.topocentric.greatest_ut1, boundary) > 0.0 {
                    return Ok(Some(local));
                }
            }
            cursor = global.greatest_ut1;
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contact_bisection_uses_the_inside_side_for_each_direction() {
        let greatest = JulianDate::from_parts(2_451_545, 0.99).unwrap();
        let expected = 0.035;
        let mut residual = |t| Ok(span(t, greatest).abs() - expected);
        for direction in [-1.0, 1.0] {
            let root = solve_contact(greatest, direction, 0.10, &mut residual)
                .unwrap()
                .unwrap();
            assert!((span(root, greatest) - direction * expected).abs() <= TIME_TOLERANCE_DAYS);
        }
        assert_eq!(
            solve_contact(greatest, 1.0, 0.02, &mut residual).unwrap(),
            None
        );
    }
}
