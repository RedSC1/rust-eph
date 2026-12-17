//! Taiyin's compact planetary evaluator, used only by the Sun and Pluto
//! model components. It does not contain or evaluate a lunar series.

#[path = "legacy_coefficients.rs"]
mod data;

use super::{polynomial, Jet};
use crate::apparent::AU_KM;
use crate::JulianDate;

const MAX_ANGLES: usize = 9;
const MAX_HARMONICS: usize = 20;
const MAX_CARRIER: usize = 7;

struct Factor {
    angle: u8,
    harmonic: u8,
    negative: bool,
}

struct Argument {
    first: u16,
    count: u8,
    carrier: i8,
    degree: u8,
    amplitude: u16,
}

pub(super) struct LegacyModel {
    target: i32,
    pub(super) start: f64,
    pub(super) end: f64,
    epoch: f64,
    span: f64,
    radius: f64,
    secular_degree: usize,
    secular: usize,
    angle: usize,
    angle_coefficient: usize,
    angle_count: usize,
    maximum: usize,
    argument: usize,
    argument_count: usize,
    carrier: usize,
    carrier_count: usize,
    carrier_max: usize,
}

#[derive(Clone, Copy, Default)]
struct Complex<const ORDER: u8> {
    real: Jet<ORDER>,
    imaginary: Jet<ORDER>,
}

impl<const ORDER: u8> Complex<ORDER> {
    fn phase(angle: Jet<ORDER>) -> Self {
        let (imaginary, real) = angle.sin_cos();
        Self { real, imaginary }
    }

    fn multiply(self, rhs: Self) -> Self {
        Self {
            real: self.real * rhs.real - self.imaginary * rhs.imaginary,
            imaginary: self.real * rhs.imaginary + self.imaginary * rhs.real,
        }
    }

    fn conjugate(self) -> Self {
        Self {
            real: self.real,
            imaginary: -self.imaginary,
        }
    }

    fn harmonics(angle: Jet<ORDER>, terms: &mut [Self]) {
        let Some((first, tail)) = terms.split_first_mut() else {
            return;
        };
        let base = Self::phase(angle);
        *first = base;
        let mut previous = base;
        for value in tail {
            *value = previous.multiply(base);
            previous = *value;
        }
    }
}

pub(super) fn model(target: i32) -> &'static LegacyModel {
    data::MODELS
        .iter()
        .find(|m| m.target == target)
        .expect("all nine legacy planets are imported")
}

impl LegacyModel {
    pub(super) fn ecliptic_km<const ORDER: u8>(&self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        let u = Jet::new(
            super::days_from(tdb, self.epoch) / self.span,
            self.span.recip(),
            0.0,
        );
        let mut channels: [Jet<ORDER>; 3] = std::array::from_fn(|axis| {
            let mut value =
                Jet::constant(data::SECULAR[self.secular + self.secular_degree * 3 + axis]);
            for i in (0..self.secular_degree).rev() {
                value = value * u + Jet::constant(data::SECULAR[self.secular + i * 3 + axis]);
            }
            value
        });
        let mut harmonics = [[Complex::default(); MAX_HARMONICS]; MAX_ANGLES];
        let mut cursor = self.angle_coefficient;
        for (i, row) in harmonics[..self.angle_count].iter_mut().enumerate() {
            let n = usize::from(data::ANGLE_DEGREES[self.angle + i]) + 1;
            let angle = polynomial(&data::ANGLES[cursor..cursor + n], u);
            cursor += n;
            let max = usize::from(data::MAX_HARMONICS[self.maximum + i]);
            Complex::harmonics(angle, &mut row[..max]);
        }
        let mut carrier = [Complex::default(); MAX_CARRIER];
        if self.carrier_count > 0 {
            let angle = polynomial(
                &data::CARRIER[self.carrier..self.carrier + self.carrier_count],
                u,
            );
            Complex::harmonics(angle, &mut carrier[..self.carrier_max]);
        }
        for argument in &data::ARGUMENTS[self.argument..self.argument + self.argument_count] {
            let mut phase = Complex {
                real: Jet::constant(1.0),
                imaginary: Jet::default(),
            };
            if argument.carrier != 0 {
                phase = carrier[usize::from(argument.carrier.unsigned_abs()) - 1];
                if argument.carrier < 0 {
                    phase = phase.conjugate();
                }
            } else {
                let start = usize::from(argument.first);
                for factor in &data::FACTORS[start..start + usize::from(argument.count)] {
                    let mut v =
                        harmonics[usize::from(factor.angle)][usize::from(factor.harmonic) - 1];
                    if factor.negative {
                        v = v.conjugate();
                    }
                    phase = phase.multiply(v);
                }
            }
            let degree = usize::from(argument.degree);
            for (axis, channel) in channels.iter_mut().enumerate() {
                let start = usize::from(argument.amplitude) + axis * (degree + 1) * 2;
                let mut real = Jet::constant(data::AMPLITUDES[start + 2 * degree]);
                let mut imag = Jet::constant(data::AMPLITUDES[start + 2 * degree + 1]);
                for i in (0..degree).rev() {
                    real = real * u + Jet::constant(data::AMPLITUDES[start + 2 * i]);
                    imag = imag * u + Jet::constant(data::AMPLITUDES[start + 2 * i + 1]);
                }
                *channel = *channel + (real * phase.real - imag * phase.imaginary);
            }
        }
        let [l, b, log_r] = channels;
        super::lbr_to_cartesian(l, b, log_r.exp() * self.radius)
    }
}

pub(super) fn ecliptic_km_to_icrf_au<const ORDER: u8>(
    [x, y, z]: [Jet<ORDER>; 3],
) -> [Jet<ORDER>; 3] {
    // This legacy fit uses the obliquity-only rotation in semi_analytic.cpp.
    // The primary series uses a different, bias-aware fixed frame.
    let (s, c) = (84381.406 * (std::f64::consts::PI / 180.0 / 3600.0)).sin_cos();
    [x, y * c - z * s, y * s + z * c].map(|x| x / AU_KM)
}
