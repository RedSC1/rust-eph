//! Taiyin apparent states for the Moon and its occultation targets.
//!
//! The seed needs the analytic longitude rate. As in calc_apparent_matrices,
//! only the output rotation derivative uses a centered 0.001-day step.

use super::eclipse_state::{deflect, unit_rate};
use super::*;
use crate::frames::{equator_at, j2000_days, mean_equator, multiply, rx, rz, Matrix};
use crate::observer::{WGS84_A_M, WGS84_E2};
use crate::occultation::Target;
use crate::{GeodeticObserver, OccultationPlace};

const MOON: i32 = 301;
const DAY: f64 = 86_400.0;
const MATRIX_STEP_DAYS: f64 = 1.0e-3;
const ERA_RATE: f64 = std::f64::consts::TAU * 1.002_737_811_911_354_5 / DAY;

fn state_difference(a: State, b: State) -> State {
    State {
        position_km: sub(a.position_km, b.position_km),
        velocity_km_s: sub(a.velocity_km_s, b.velocity_km_s),
    }
}

fn transpose(m: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

fn matrix_rate(lo: Matrix, hi: Matrix) -> Matrix {
    let scale = 1.0 / (2.0 * MATRIX_STEP_DAYS * DAY);
    std::array::from_fn(|i| std::array::from_fn(|j| (hi[i][j] - lo[i][j]) * scale))
}

fn apply_mat(m: Matrix, v: Vector) -> Vector {
    m.map(|row| dot(row, v))
}

// Position and first derivative of Taiyin's relativistic aberration,
// including observer acceleration for the longitude seed.
fn aberrate_state(
    p: Vector,
    p_rate: Vector,
    observer_velocity: Vector,
    observer_acceleration: Vector,
    sun_distance: f64,
    sun_rate: f64,
) -> Result<(Vector, Vector), Error> {
    let beta = scale(observer_velocity, LIGHT_SECONDS_PER_KM);
    let beta_rate = scale(observer_acceleration, LIGHT_SECONDS_PER_KM);
    let g = (1.0 - dot(beta, beta)).sqrt();
    let g_rate = -dot(beta, beta_rate) / g;
    let ub = dot(p, beta);
    let ub_rate = dot(p_rate, beta) + dot(p, beta_rate);
    let q = 1.0 + g;
    let w1 = 1.0 + ub / q;
    let w1_rate = (ub_rate * q - ub * g_rate) / (q * q);
    let w2 = SOLAR_SCHWARZSCHILD_KM / sun_distance;
    let w2_rate = -w2 * sun_rate / sun_distance;
    let potential = sub(beta, scale(p, ub));
    let potential_rate = sub(beta_rate, add(scale(p_rate, ub), scale(p, ub_rate)));
    let raw = add(add(scale(p, g), scale(beta, w1)), scale(potential, w2));
    let raw_rate = add(
        add(
            add(scale(p_rate, g), scale(p, g_rate)),
            add(scale(beta_rate, w1), scale(beta, w1_rate)),
        ),
        add(scale(potential_rate, w2), scale(potential, w2_rate)),
    );
    let (p, p_rate, _, _) = unit_rate(raw, raw_rate)?;
    Ok((p, p_rate))
}

#[derive(Clone, Copy)]
pub(crate) struct OccultationAngles {
    pub(crate) lon: f64,
    pub(crate) lat: f64,
    pub(crate) range_km: f64,
    pub(crate) lon_rate_per_day: f64,
}

impl Ephemeris {
    pub(crate) fn occultation_horizontal_directions<const EARTH_ORIGIN: bool>(
        &mut self,
        target: Target,
        ut1: JulianDate,
        site: GeodeticObserver,
    ) -> Result<[(Option<f64>, f64); 3], Error> {
        let tt = self.ut1_to_tt(ut1)?;
        let frame = ApparentFrame::TrueEquatorOfDate;
        let [moon, target, sun] = if EARTH_ORIGIN {
            let place = OccultationPlace::default();
            let [m, p] =
                self.occultation_places::<false, true>(target, ut1, Some(site), frame, place)?;
            let [_, s] = self.occultation_places::<false, true>(
                Target::Body {
                    id: SUN,
                    radius_km: 0.0,
                },
                ut1,
                Some(site),
                frame,
                place,
            )?;
            [m, p, s].map(|a| crate::occultation::sphere(a.lon, a.lat, a.range_km))
        } else {
            let [body_offset, target_offset] =
                self.occultation_site_offsets(site, ut1, tt, matches!(target, Target::Star(_)))?;
            let moon = self
                .apparent_cartesian_at_offset(MOON, tt, frame, Some(body_offset))?
                .position_km();
            let target = match target {
                Target::Star(star) => {
                    self.star_apparent_at_offset(star, tt, frame, Some(target_offset))?
                        .position_km
                }
                Target::Body { id, .. } => self
                    .apparent_cartesian_at_offset(id, tt, frame, Some(target_offset))?
                    .position_km(),
            };
            let sun = self
                .apparent_cartesian_at_offset(SUN, tt, frame, Some(body_offset))?
                .position_km();
            [moon, target, sun]
        };
        let gast = self.of_date_rotations(tt).house_angles(ut1).0;
        let (s, c) = (gast + site.longitude_rad)
            .rem_euclid(std::f64::consts::TAU)
            .sin_cos();
        let (sp, cp) = site.latitude_rad.sin_cos();
        let project = |[x, y, z]: Vector| {
            crate::observer::horizontal_angles([
                -s * x + c * y,
                -sp * c * x - sp * s * y + cp * z,
                cp * c * x + cp * s * y + sp * z,
            ])
        };
        Ok([project(moon), project(target), project(sun)])
    }

    fn occultation_site_offsets(
        &mut self,
        site: GeodeticObserver,
        ut1: JulianDate,
        tt: JulianDate,
        stellar: bool,
    ) -> Result<[State; 2], Error> {
        let (slat, clat) = site.latitude_rad.sin_cos();
        let (slon, clon) = site.longitude_rad.sin_cos();
        let n = WGS84_A_M / (1.0 - WGS84_E2 * slat * slat).sqrt();
        let ecef = [
            (n + site.height_m) * clat * clon / 1_000.0,
            (n + site.height_m) * clat * slon / 1_000.0,
            (n * (1.0 - WGS84_E2) + site.height_m) * slat / 1_000.0,
        ];
        let h = MATRIX_STEP_DAYS * DAY;
        let before = tt.add_seconds(-h)?;
        let after = tt.add_seconds(h)?;

        // calc_observed_ut uses the true-equator/GAST terrestrial transform
        // and differences the entire matrix around the reception epoch.
        let mut body_matrix = |ut1, tt| {
            let rot = self.of_date_rotations(tt);
            let inverse = std::array::from_fn(|i| {
                let mut axis = [0.0; 3];
                axis[i] = 1.0;
                rot.rotate(ApparentFrame::TrueEquatorOfDate, axis)
            });
            multiply(inverse, rz(-rot.house_angles(ut1).0))
        };
        let moon_rotation = body_matrix(ut1, tt);
        let moon_rate = matrix_rate(
            body_matrix(ut1.add_seconds(-h)?, before),
            body_matrix(ut1.add_seconds(h)?, after),
        );
        let moon = State {
            position_km: apply_mat(moon_rotation, ecef),
            velocity_km_s: apply_mat(moon_rate, ecef),
        };
        if !stellar {
            // C++ evaluates the Moon and planet in the same observed batch.
            return Ok([moon; 2]);
        }

        // calc_observed_star_ut refreshes the simple observer. Its slow
        // transform is mean precession times GMST−ERA, with analytic spin.
        let prec = self.precession_model();
        let mut star_slow = |epoch| {
            let eo = crate::earth_orientation::mean_equation_of_origins(
                &mut self.origin_cache,
                prec,
                epoch,
            );
            let p = mean_equator(j2000_days(epoch), prec).0;
            multiply(transpose(p), rz(eo))
        };
        let slow = star_slow(tt);
        let slow_rate = matrix_rate(star_slow(before), star_slow(after));
        let xyz = apply_mat(rz(-crate::iers::era(ut1)), ecef);
        let spin_velocity = [-xyz[1] * ERA_RATE, xyz[0] * ERA_RATE, 0.0];
        let star = State {
            position_km: apply_mat(slow, xyz),
            velocity_km_s: add(apply_mat(slow, spin_velocity), apply_mat(slow_rate, xyz)),
        };
        Ok([moon, star])
    }

    pub(crate) fn occultation_places<const SPEED: bool, const EARTH_ORIGIN: bool>(
        &mut self,
        target: Target,
        ut1: JulianDate,
        site: Option<GeodeticObserver>,
        frame: ApparentFrame,
        place: OccultationPlace,
    ) -> Result<[OccultationAngles; 2], Error> {
        let tt = self.ut1_to_tt(ut1)?;
        let reception = tdb_from_tt(tt);
        let (stellar, target_id) = match target {
            Target::Star(star) => (Some(star.state_at_epoch(reception)?), None),
            Target::Body { id, .. } => (None, Some(id)),
        };
        let (aberration, deflection) = match place {
            OccultationPlace::Apparent {
                aberration,
                solar_deflection,
            } => (aberration, solar_deflection),
            OccultationPlace::Geometric | OccultationPlace::Astrometric => (false, false),
        };
        let (earth, acc) = if SPEED && aberration {
            self.state_at_epoch_with_derivatives::<true>(EARTH, SSB, reception)?
        } else {
            (self.state_at_epoch(EARTH, SSB, reception)?, [0.0; 3])
        };
        // Taiyin's ground projection selects Earth as the ephemeris origin.
        // For its topocentric samples only the site offset remains on that
        // origin. The stellar adapter still uses the barycentric observer.
        let moon_origin = if EARTH_ORIGIN { EARTH } else { SSB };
        let mut observers = [earth; 2];
        if EARTH_ORIGIN {
            debug_assert!(!SPEED);
            observers[0] = State::default();
            if stellar.is_none() {
                observers[1] = State::default();
            }
        }
        if let Some(site) = site {
            debug_assert!(
                !SPEED,
                "the C++ occultation longitude seeds are always geocentric"
            );
            for (observer, offset) in observers.iter_mut().zip(self.occultation_site_offsets(
                site,
                ut1,
                tt,
                stellar.is_some(),
            )?) {
                observer.accumulate(offset, 1.0);
            }
        }
        let suns = if aberration || deflection {
            let sun = self.state_at_epoch(SUN, SSB, reception)?;
            let moon_sun = if EARTH_ORIGIN {
                self.state_at_epoch(SUN, EARTH, reception)?
            } else {
                sun
            };
            [moon_sun, if stellar.is_some() { sun } else { moon_sun }]
        } else {
            [State::default(); 2]
        };
        let moon = self.state_at_epoch(MOON, moon_origin, reception)?;
        let body = match stellar {
            Some(state) => state,
            None => self.state_at_epoch(target_id.expect("body id"), moon_origin, reception)?,
        };
        let mut sources = [
            state_difference(moon, observers[0]),
            state_difference(body, observers[1]),
        ];
        if place != OccultationPlace::Geometric {
            for (i, id) in [Some(MOON), target_id].into_iter().enumerate() {
                let Some(id) = id else { continue };
                let observer = observers[i];
                let (source, unit, _, delay) = self.astrometric_direction_from_origin(
                    id,
                    moon_origin,
                    reception,
                    observer.position_km,
                    sources[i].position_km,
                )?;
                sources[i].position_km = source;
                if SPEED {
                    let v = self
                        .state_at_epoch(id, moon_origin, reception.shifted(-delay))?
                        .velocity_km_s;
                    let target_rate = dot(unit, v);
                    let observer_rate = dot(unit, observer.velocity_km_s);
                    let delay_rate = LIGHT_SECONDS_PER_KM * (target_rate - observer_rate)
                        / (1.0 + LIGHT_SECONDS_PER_KM * target_rate);
                    sources[i].velocity_km_s =
                        sub(scale(v, 1.0 - delay_rate), observer.velocity_km_s);
                }
            }
        }

        let prec = self.precession_model();
        let nut = self.nutation_model();
        let rotation = self.of_date_rotations(tt);
        let mut frame_rate = [[0.0; 3]; 3];
        if SPEED && frame != ApparentFrame::Icrf {
            let matrix = |epoch: JulianDate| -> Matrix {
                let e = equator_at(j2000_days(epoch), prec, nut);
                if frame == ApparentFrame::TrueEclipticOfDate {
                    multiply(rx(e.true_eps), e.equator)
                } else {
                    e.equator
                }
            };
            frame_rate = matrix_rate(
                matrix(tt.add_seconds(-MATRIX_STEP_DAYS * DAY)?),
                matrix(tt.add_seconds(MATRIX_STEP_DAYS * DAY)?),
            );
        }
        let sample = |source: State,
                      observer: State,
                      sun: State,
                      deflection: bool|
         -> Result<OccultationAngles, Error> {
            let from_sun = state_difference(observer, sun);
            let (p, rate, range_km, _) = if SPEED {
                unit_rate(source.position_km, source.velocity_km_s)?
            } else {
                let (p, r) = direction(source.position_km)?;
                (p, [0.0; 3], r, 0.0)
            };
            let (p, rate) = if deflection && SPEED {
                deflect(p, rate, source, from_sun)?
            } else if deflection {
                (
                    solar_deflection(p, source.position_km, from_sun.position_km)?,
                    rate,
                )
            } else {
                (p, rate)
            };
            let (p, rate) = if aberration && SPEED {
                let (_, _, r, dr) = unit_rate(from_sun.position_km, from_sun.velocity_km_s)?;
                aberrate_state(p, rate, observer.velocity_km_s, acc, r, dr)?
            } else if aberration {
                let (_, r) = direction(from_sun.position_km)?;
                (annual_aberration(p, observer.velocity_km_s, r)?, rate)
            } else {
                (p, rate)
            };
            let [x, y, z] = rotation.rotate(frame, p);
            let lon_rate_per_day = if SPEED {
                let [dx, dy, _] = add(rotation.rotate(frame, rate), apply_mat(frame_rate, p));
                (x * dy - y * dx) / (x * x + y * y) * DAY
            } else {
                0.0
            };
            Ok(OccultationAngles {
                lon: y.atan2(x).rem_euclid(std::f64::consts::TAU),
                lat: z.atan2(x.hypot(y)),
                range_km,
                lon_rate_per_day,
            })
        };
        Ok([
            sample(sources[0], observers[0], suns[0], deflection)?,
            sample(
                sources[1],
                observers[1],
                suns[1],
                deflection && target_id != Some(SUN),
            )?,
        ])
    }
}
