//! Taiyin's frozen semi-analytical ephemeris; see NOTICE.md for provenance.

mod coefficients;
mod legacy;
mod moon;
#[cfg(feature = "analytic-satellites")]
mod satellites;
mod solar_barycenter;
mod sun_cache;
pub(crate) use sun_cache::SunCache;
#[cfg(test)]
mod tests;

use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::OnceLock;

use crate::apparent::AU_KM;
use crate::frames::{j2000_days, mean_equator, multiply, rx};
use crate::{JulianDate, PrecessionModel, State};

const SCALE_DAYS: f64 = 365_250.0;
const DAY_SECONDS: f64 = 86_400.0;
const COVERAGE_START: i64 = -470_455;
const COVERAGE_END: i64 = 5_373_545;
pub(super) const SUN: i32 = crate::body_id::SUN;

#[derive(Clone, Copy)]
pub(super) enum Route {
    Planet(Model),
    Emb,
    PlutoBarycenter,
    Moon,
    Sun,
    #[cfg(feature = "analytic-satellites")]
    Satellite(satellites::Route),
}

pub(super) fn route(target: i32) -> Option<Route> {
    match target {
        crate::body_id::EMB => Some(Route::Emb),
        crate::body_id::PLUTO_BARYCENTER => Some(Route::PlutoBarycenter),
        crate::body_id::MOON => Some(Route::Moon),
        SUN => Some(Route::Sun),
        _ => {
            if let Some(model) = model(target) {
                return Some(Route::Planet(model));
            }
            #[cfg(feature = "analytic-satellites")]
            if let Some(route) = satellites::route(target) {
                return Some(Route::Satellite(route));
            }
            None
        }
    }
}

impl Route {
    pub(super) fn center(self) -> i32 {
        match self {
            Self::Planet(_) | Self::Emb | Self::PlutoBarycenter => SUN,
            Self::Moon => crate::body_id::EARTH,
            Self::Sun => crate::body_id::SSB,
            #[cfg(feature = "analytic-satellites")]
            Self::Satellite(route) => route.center(),
        }
    }

    pub(super) fn covers(self, tdb: JulianDate) -> bool {
        #[cfg(feature = "analytic-satellites")]
        if let Self::Satellite(route) = self {
            return route.covers(tdb);
        }
        let (day, fraction) = tdb.parts();
        (COVERAGE_START..COVERAGE_END).contains(&day) || (day == COVERAGE_END && fraction == 0.0)
    }

    pub(super) fn evaluate<const ACCEL: bool>(
        self,
        tdb: JulianDate,
        velocity: bool,
    ) -> (State, [f64; 3]) {
        if ACCEL {
            self.evaluate_order::<2>(tdb)
        } else if velocity {
            self.evaluate_order::<1>(tdb)
        } else {
            self.evaluate_order::<0>(tdb)
        }
    }

    fn evaluate_order<const ORDER: u8>(self, tdb: JulianDate) -> (State, [f64; 3]) {
        from_au(match self {
            Self::Planet(model) => model.icrf::<ORDER>(tdb),
            Self::Emb => solar_barycenter::emb::<ORDER>(tdb),
            Self::PlutoBarycenter => solar_barycenter::pluto::<ORDER>(tdb),
            Self::Moon => moon::icrf::<ORDER>(tdb),
            Self::Sun => solar_barycenter::icrf::<ORDER>(tdb),
            #[cfg(feature = "analytic-satellites")]
            Self::Satellite(route) => route.icrf::<ORDER>(tdb),
        })
    }
}

#[derive(Clone, Copy)]
pub(super) struct Model {
    pub(super) target: i32,
    offset: usize,
    count: usize,
    degree: usize,
}

pub(super) fn model(target: i32) -> Option<Model> {
    coefficients::MODELS
        .iter()
        .find(|m| m.target == target)
        .copied()
}

#[derive(Clone, Copy, Default)]
struct Jet<const ORDER: u8> {
    value: f64,
    first: f64,
    second: f64,
}

impl<const ORDER: u8> Jet<ORDER> {
    fn new(value: f64, first: f64, second: f64) -> Self {
        Self {
            value,
            first: if ORDER >= 1 { first } else { 0.0 },
            second: if ORDER >= 2 { second } else { 0.0 },
        }
    }

    fn constant(value: f64) -> Self {
        Self::new(value, 0.0, 0.0)
    }

    fn sin(self) -> Self {
        if ORDER == 0 {
            return Self::constant(self.value.sin());
        }
        let (s, c) = self.value.sin_cos();
        Self::new(
            s,
            c * self.first,
            c * self.second - s * self.first * self.first,
        )
    }

    fn cos(self) -> Self {
        if ORDER == 0 {
            return Self::constant(self.value.cos());
        }
        let (s, c) = self.value.sin_cos();
        Self::new(
            c,
            -s * self.first,
            -s * self.second - c * self.first * self.first,
        )
    }

    fn cos_with_tail(self, tail: f64) -> Self {
        let (s, c) = self.value.sin_cos();
        let (sine, cosine) = (s + c * tail, c - s * tail);
        Self::new(
            cosine,
            -sine * self.first,
            -sine * self.second - cosine * self.first * self.first,
        )
    }

    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.value.sin_cos();
        (
            Self::new(
                s,
                c * self.first,
                c * self.second - s * self.first * self.first,
            ),
            Self::new(
                c,
                -s * self.first,
                -s * self.second - c * self.first * self.first,
            ),
        )
    }

    fn sqrt(self) -> Self {
        let root = self.value.sqrt();
        Self::new(
            root,
            self.first / (2.0 * root),
            self.second / (2.0 * root) - self.first * self.first / (4.0 * root * root * root),
        )
    }

    fn exp(self) -> Self {
        let exp = self.value.exp();
        Self::new(
            exp,
            exp * self.first,
            exp * (self.second + self.first * self.first),
        )
    }
}

impl<const ORDER: u8> Add for Jet<ORDER> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::new(
            self.value + rhs.value,
            self.first + rhs.first,
            self.second + rhs.second,
        )
    }
}

impl<const ORDER: u8> Sub for Jet<ORDER> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self::new(
            self.value - rhs.value,
            self.first - rhs.first,
            self.second - rhs.second,
        )
    }
}

impl<const ORDER: u8> Neg for Jet<ORDER> {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(-self.value, -self.first, -self.second)
    }
}

impl<const ORDER: u8> Mul for Jet<ORDER> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.value * rhs.value,
            self.first * rhs.value + self.value * rhs.first,
            self.second * rhs.value + 2.0 * self.first * rhs.first + self.value * rhs.second,
        )
    }
}

impl<const ORDER: u8> Mul<f64> for Jet<ORDER> {
    type Output = Self;

    fn mul(self, rhs: f64) -> Self {
        Self::new(self.value * rhs, self.first * rhs, self.second * rhs)
    }
}

impl<const ORDER: u8> Div<f64> for Jet<ORDER> {
    type Output = Self;

    fn div(self, divisor: f64) -> Self {
        let inverse = divisor.recip();
        Self::new(
            self.value * inverse,
            self.first * inverse,
            self.second * inverse,
        )
    }
}

fn polynomial<const ORDER: u8>(coefficients: &[f64], x: Jet<ORDER>) -> Jet<ORDER> {
    coefficients
        .iter()
        .rev()
        .fold(Jet::default(), |acc, &c| acc * x + Jet::constant(c))
}

// Reduce the secular angle before adding periodic terms. The derivative
// stays unwrapped. Keep both the time and product rounding remainders.
fn linear_longitude<const ORDER: u8>(tdb: JulianDate, scale: f64, slope: f64) -> Jet<ORDER> {
    let (day, fraction) = tdb.parts();
    let days = (day - 2451545) as f64;
    let t = days / scale;
    let tail_days = (-t).mul_add(scale, days) + fraction;
    let angle = t * slope;
    let tail = t.mul_add(slope, -angle) + tail_days * (slope / scale);
    Jet::new(angle.sin().atan2(angle.cos()) + tail, slope / scale, 0.0)
}

fn days_from(tdb: JulianDate, epoch: f64) -> f64 {
    let (day, fraction) = tdb.parts();
    let epoch_day = epoch.floor();
    (day - epoch_day as i64) as f64 + (fraction - (epoch - epoch_day))
}

fn lbr_to_cartesian<const ORDER: u8>(
    l: Jet<ORDER>,
    b: Jet<ORDER>,
    r: Jet<ORDER>,
) -> [Jet<ORDER>; 3] {
    let rcosb = r * b.cos();
    [rcosb * l.cos(), rcosb * l.sin(), r * b.sin()]
}

fn theory_lbr_to_icrf<const ORDER: u8>([l, b, r]: [Jet<ORDER>; 3]) -> [Jet<ORDER>; 3] {
    let ecliptic = rotate(
        &coefficients::THEORY_TO_J2000_ECLIPTIC,
        lbr_to_cartesian(l, b, r),
    );
    rotate(j2000_ecliptic_to_icrf(), ecliptic)
}

fn from_au<const ORDER: u8>(icrf: [Jet<ORDER>; 3]) -> (State, [f64; 3]) {
    (
        State {
            position_km: icrf.map(|jet| jet.value * AU_KM),
            velocity_km_s: icrf.map(|jet| jet.first * (AU_KM / DAY_SECONDS)),
        },
        icrf.map(|jet| jet.second * (AU_KM / (DAY_SECONDS * DAY_SECONDS))),
    )
}

fn j2000_ecliptic_to_icrf() -> &'static [[f64; 3]; 3] {
    static ROTATION: OnceLock<[[f64; 3]; 3]> = OnceLock::new();
    ROTATION.get_or_init(|| {
        // This is the fixed fit frame, not the instance's model of date.
        let (precession, _) = mean_equator(0.0, PrecessionModel::Vondrak2011);
        let (_, obliquity) = mean_equator(0.0, PrecessionModel::Iau2006);
        let to_ecliptic = multiply(rx(obliquity), precession);
        std::array::from_fn(|i| std::array::from_fn(|j| to_ecliptic[j][i]))
    })
}

fn rotate<const ORDER: u8>(matrix: &[[f64; 3]; 3], [x, y, z]: [Jet<ORDER>; 3]) -> [Jet<ORDER>; 3] {
    matrix.map(|r| x * r[0] + y * r[1] + z * r[2])
}

impl Model {
    fn icrf<const ORDER: u8>(self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        self.icrf_with_basis(tdb, SCALE_DAYS, false)
    }

    fn icrf_with_basis<const ORDER: u8>(
        self,
        tdb: JulianDate,
        span: f64,
        legendre: bool,
    ) -> [Jet<ORDER>; 3] {
        let days = j2000_days(tdb);
        let t = Jet::<ORDER>::new(days / SCALE_DAYS, 1.0 / SCALE_DAYS, 0.0);
        let x = Jet::new(days / span, span.recip(), 0.0);
        let mut basis = [Jet::default(); coefficients::MAX_DEGREE + 1];
        basis[0] = Jet::constant(1.0);
        if self.degree > 0 {
            basis[1] = x;
        }
        for degree in 2..=self.degree {
            basis[degree] = if legendre {
                (x * basis[degree - 1] * (2 * degree - 1) as f64
                    - basis[degree - 2] * (degree - 1) as f64)
                    / degree as f64
            } else {
                basis[degree - 1] * x
            };
        }
        let mut coords = [Jet::default(); 3];
        // The apparent Moon amplifies errors in the difference between
        // Earth's positions at emission and reception by about 400.
        let earth = self.target == crate::body_id::EARTH;
        let (day, fraction) = tdb.parts();
        let time_tail =
            ((-t.value).mul_add(SCALE_DAYS, (day - 2451545) as f64) + fraction) / SCALE_DAYS;
        let mut linear_rate = 0.0;
        for &[offset, count, coord, degree] in
            &coefficients::GROUPS[self.offset..self.offset + self.count]
        {
            let mut subtotal = Jet::default();
            for &[amplitude, phase, frequency] in &coefficients::TERMS[offset..offset + count] {
                if earth && coord == 0 && degree == 1 && frequency == 0.0 {
                    let half_sine = (phase * 0.5).sin();
                    linear_rate += amplitude;
                    subtotal = subtotal + Jet::constant(-2.0 * amplitude * half_sine * half_sine);
                    continue;
                }
                let mut argument = t * frequency + Jet::constant(phase);
                let cosine = if earth {
                    argument.value = t.value.mul_add(frequency, phase);
                    let tail =
                        t.value.mul_add(frequency, -argument.value) + phase + time_tail * frequency;
                    argument.cos_with_tail(tail)
                } else {
                    argument.cos()
                };
                subtotal = subtotal + cosine * amplitude;
            }
            coords[coord] = coords[coord] + basis[degree] * subtotal;
        }
        if earth {
            coords[0] = coords[0] + linear_longitude(tdb, span, linear_rate);
        }
        theory_lbr_to_icrf(coords)
    }
}
