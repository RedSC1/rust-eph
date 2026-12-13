//! Explicit position-only deflection and Shapiro options. The default event
//! and analytical-derivative paths keep their original solar-only model.

use super::*;
use crate::{observer::ObserverAtEpoch, GeodeticObserver};

/// Physical radius for relativistic terms, not the body's disc radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Deflector {
    pub body_id: i32,
    pub schwarzschild_radius_km: f64,
    /// The floor for the ERFA angular denominator (dimensionless).
    pub deflection_limit: f64,
}

impl Deflector {
    pub const SUN: Self = Self {
        body_id: SUN,
        schwarzschild_radius_km: SOLAR_SCHWARZSCHILD_KM,
        deflection_limit: SOLAR_DEFLECTION_LIMIT,
    };
}

/// Caller-selected deflectors in application order. Missing states and
/// singularities are errors. No terms are substituted by another model.
/// This list does not change the Sun term in annual aberration.
#[derive(Clone, Copy, Debug)]
pub struct ApparentCorrections<'a> {
    pub deflectors: &'a [Deflector],
    pub shapiro_delay: bool,
}

impl Default for ApparentCorrections<'_> {
    fn default() -> Self {
        Self {
            deflectors: &[Deflector::SUN],
            shapiro_delay: false,
        }
    }
}

impl ApparentCorrections<'_> {
    pub(super) fn validate(self) -> Result<(), Error> {
        if (self.shapiro_delay && self.deflectors.is_empty())
            || self.deflectors.iter().enumerate().any(|(i, d)| {
                !d.schwarzschild_radius_km.is_finite()
                    || d.schwarzschild_radius_km < 0.0
                    || !d.deflection_limit.is_finite()
                    || d.deflection_limit < 0.0
                    || self.deflectors[..i]
                        .iter()
                        .any(|other| other.body_id == d.body_id)
            })
        {
            return Err(Error::InvalidApparentCorrections);
        }
        Ok(())
    }
}

fn shapiro_term(
    observer_from_deflector: Vector,
    target_from_deflector: Vector,
    distance: f64,
    radius: f64,
) -> Result<f64, Error> {
    let (_, ro) = direction(scale(observer_from_deflector, 1.0 / AU_KM))?;
    let (_, rt) = direction(scale(target_from_deflector, 1.0 / AU_KM))?;
    let range = distance / AU_KM;
    let sum = ro + rt;
    let denominator = sum - range;
    if denominator <= 0.0 || sum * sum - range * range == 0.0 {
        return Err(Error::UndefinedDirection);
    }
    let delay = radius * LIGHT_SECONDS_PER_KM * ((sum + range) / denominator).ln();
    if !delay.is_finite() {
        return Err(Error::UndefinedDirection);
    }
    Ok(delay)
}

impl Ephemeris {
    /// Geocentric apparent position with explicitly selected deflection
    /// and optional Shapiro delay. Light time and annual aberration remain on.
    pub fn apparent_tt_with_corrections(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_from_body_tt_with_corrections(target, EARTH, tt, frame, corrections)
    }

    /// As above, using this instance's ΔT to convert UT1 to TT.
    pub fn apparent_ut1_with_corrections(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        self.apparent_tt_with_corrections(target, self.ut1_to_tt(ut1)?, frame, corrections)
    }

    /// Apparent position for a specified body observer, using the same
    /// inertial geometry and frame conventions as the default API.
    pub fn apparent_from_body_tt_with_corrections(
        &mut self,
        target: i32,
        observer: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        Ok(self
            .apparent_cartesian_for_body_configured(
                target,
                observer,
                tt,
                frame,
                None,
                Some(corrections),
            )?
            .framed(frame))
    }

    /// Topocentric apparent position from a site, without atmospheric refraction.
    pub fn topocentric_at_with_corrections(
        &mut self,
        target: i32,
        ut1: JulianDate,
        tt: JulianDate,
        observer: GeodeticObserver,
        frame: ApparentFrame,
        corrections: ApparentCorrections<'_>,
    ) -> Result<FramedApparentPosition, Error> {
        let site = ObserverAtEpoch::new(observer, ut1, self.of_date_rotations(tt))?;
        Ok(self
            .apparent_cartesian_for_body_configured(
                target,
                EARTH,
                tt,
                frame,
                Some(site.icrf),
                Some(corrections),
            )?
            .framed(frame))
    }

    pub(super) fn solve_multi_shapiro(
        &mut self,
        target: i32,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Vector,
        target_at_reception: Vector,
        mut position_ssb: impl FnMut(&mut Self, Epoch) -> Result<Vector, Error>,
    ) -> Result<(Vector, Vector, f64, f64), Error> {
        let evaluate = |eph: &mut Self, epoch, emitted| {
            let source = sub(emitted, observer);
            let (p, distance) = direction(source)?;
            let mut correction = 0.0;
            for deflector in deflectors {
                if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                    continue;
                }
                let center = eph
                    .state_at_epoch(deflector.body_id, SSB, epoch)?
                    .position_km;
                correction += shapiro_term(
                    sub(observer, center),
                    sub(emitted, center),
                    distance,
                    deflector.schwarzschild_radius_km,
                )?;
            }
            let delay = distance * LIGHT_SECONDS_PER_KM + correction;
            if !delay.is_finite() {
                return Err(Error::UndefinedDirection);
            }
            Ok((source, p, distance, delay))
        };
        let mut delay = evaluate(self, reception, target_at_reception)?.3;
        for _ in 0..8 {
            let epoch = reception.shifted(-delay);
            let target = position_ssb(self, epoch)?;
            let next = evaluate(self, epoch, target)?;
            if (next.3 - delay).abs() <= LIGHT_TIME_TOLERANCE {
                return Ok(next);
            }
            delay = next.3;
        }
        Err(Error::LightTimeDidNotConverge)
    }

    pub(super) fn deflect_by_bodies(
        &mut self,
        target: i32,
        deflectors: &[Deflector],
        reception: Epoch,
        observer: Vector,
        source: Vector,
        mut p: Vector,
    ) -> Result<Vector, Error> {
        for deflector in deflectors {
            if deflector.body_id == target || deflector.schwarzschild_radius_km == 0.0 {
                continue;
            }
            let center = self
                .state_at_epoch(deflector.body_id, SSB, reception)?
                .position_km;
            let from_deflector = sub(observer, center);
            let (e, distance) = direction(from_deflector)?;
            let (q, _) = direction(add(from_deflector, source))?;
            let denominator = (1.0 + dot(q, e)).max(deflector.deflection_limit);
            let factor = deflector.schwarzschild_radius_km / (distance * denominator);
            let delta = scale(sub(scale(e, dot(p, q)), scale(q, dot(p, e))), factor);
            p = direction(add(p, delta))?.0;
        }
        Ok(p)
    }
}
