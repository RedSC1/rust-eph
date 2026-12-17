//! Taiyin's built-in satellite models; the native legs are satellite/planet
//! and planet/barycenter. All intermediate vectors are fixed J2000 ecliptic
//! in km, before the same rotation and unit conversion as in C++.

mod jupiter;
mod mars;
mod neptune;
mod pluto;
mod residual;
#[cfg(test)]
mod tests;

use super::{j2000_days, polynomial, Jet, AU_KM};
use crate::JulianDate;
use residual::Residual;

const J2000: f64 = 2_451_545.0;
const CENTURY_DAYS: f64 = 36_525.0;
const OBLIQUITY: f64 = 84381.406 * (std::f64::consts::PI / 180.0 / 3600.0);
const MAX_DEGREE: usize = 6; // Taiyin's checked-in table limit.

#[derive(Clone, Copy)]
enum Model {
    Residual(&'static Residual),
    Poisson(&'static pluto::Poisson),
    Jupiter(&'static jupiter::Elements),
}

struct Moon {
    target: i32,
    model: Model,
    mass_fraction: f64,
}

struct System {
    primary: i32,
    barycenter: i32,
    moons: &'static [Moon],
}

#[derive(Clone, Copy)]
pub(crate) struct Route {
    system: &'static System,
    moon: Option<&'static Moon>,
}

pub(super) fn route(target: i32) -> Option<Route> {
    for system in [
        &mars::SYSTEM,
        &jupiter::SYSTEM,
        &neptune::SYSTEM,
        &pluto::SYSTEM,
    ] {
        if system.primary == target {
            return Some(Route { system, moon: None });
        }
        if let Some(moon) = system.moons.iter().find(|moon| moon.target == target) {
            return Some(Route {
                system,
                moon: Some(moon),
            });
        }
    }
    None
}

impl Model {
    fn bounds(self) -> (f64, f64) {
        match self {
            Self::Residual(model) => (model.start, model.end),
            Self::Poisson(model) => (model.start, model.end),
            Self::Jupiter(_) => jupiter::BOUNDS,
        }
    }

    fn ecliptic<const ORDER: u8>(self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        match self {
            Self::Residual(model) => model.ecliptic(tdb),
            Self::Poisson(model) => model.ecliptic(tdb),
            Self::Jupiter(model) => model.ecliptic(tdb),
        }
    }
}

impl Route {
    pub(super) fn center(self) -> i32 {
        match self.moon {
            Some(_) => self.system.primary,
            None => self.system.barycenter,
        }
    }

    fn bounds(self) -> (f64, f64) {
        if let Some(moon) = self.moon {
            return moon.model.bounds();
        }
        // Reconstruct the physical center only if all the modeled
        // companions are covered, not with a partial sum.
        self.system
            .moons
            .iter()
            .map(|m| m.model.bounds())
            .reduce(|a, b| (a.0.max(b.0), a.1.min(b.1)))
            .expect("satellite systems always have at least one model")
    }

    pub(super) fn covers(self, tdb: JulianDate) -> bool {
        let (start, end) = self.bounds();
        JulianDate::from_jd(start).unwrap() <= tdb && tdb <= JulianDate::from_jd(end).unwrap()
    }

    pub(super) fn icrf<const ORDER: u8>(self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        let [x, y, z]: [Jet<ORDER>; 3] = match self.moon {
            Some(moon) => moon.model.ecliptic(tdb),
            None => {
                let mut sum = [Jet::default(); 3];
                // Same order, signs, and system masses as Taiyin.
                for moon in self.system.moons {
                    for (dst, value) in sum.iter_mut().zip(moon.model.ecliptic(tdb)) {
                        *dst = *dst + value * -moon.mass_fraction;
                    }
                }
                sum
            }
        };
        let (s, c) = OBLIQUITY.sin_cos();
        [x, y * c - z * s, y * s + z * c].map(|v| {
            // C++ stores the resulting state in AU, with a direct divide.
            Jet::new(v.value / AU_KM, v.first / AU_KM, v.second / AU_KM)
        })
    }
}

fn unit_coordinate<const ORDER: u8>(tdb: JulianDate, start: f64, end: f64) -> Jet<ORDER> {
    let midpoint = (start + end) / 2.0;
    let half_span = (end - start) / 2.0;
    Jet::new(
        (j2000_days(tdb) - (midpoint - J2000)) / half_span,
        1.0 / half_span,
        0.0,
    )
}

fn centuries<const ORDER: u8>(tdb: JulianDate) -> Jet<ORDER> {
    Jet::new(j2000_days(tdb) / CENTURY_DAYS, 1.0 / CENTURY_DAYS, 0.0)
}

fn chebyshev<const ORDER: u8>(x: Jet<ORDER>, degree: usize) -> [Jet<ORDER>; MAX_DEGREE + 1] {
    let mut out = [Jet::default(); MAX_DEGREE + 1];
    out[0] = Jet::constant(1.0);
    if degree != 0 {
        out[1] = x;
        for index in 2..=degree {
            out[index] = x * out[index - 1] * 2.0 - out[index - 2];
        }
    }
    out
}

#[derive(Clone, Copy)]
struct Harmonic<const ORDER: u8> {
    cos: Jet<ORDER>,
    sin: Jet<ORDER>,
}

impl<const ORDER: u8> Harmonic<ORDER> {
    fn phase(angle: Jet<ORDER>) -> Self {
        let (sin, cos) = angle.sin_cos();
        Self { cos, sin }
    }

    fn mul(self, rhs: Self) -> Self {
        Self {
            cos: self.cos * rhs.cos - self.sin * rhs.sin,
            sin: self.cos * rhs.sin + self.sin * rhs.cos,
        }
    }
}

fn plane_to_ecliptic<const ORDER: u8>(
    plane: &[[f64; 3]; 3],
    radius: Jet<ORDER>,
    phase: Jet<ORDER>,
    height: Jet<ORDER>,
) -> [Jet<ORDER>; 3] {
    let x = radius * phase.cos();
    let y = radius * phase.sin();
    std::array::from_fn(|i| x * plane[0][i] + y * plane[1][i] + height * plane[2][i])
}
