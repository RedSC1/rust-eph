//! Dots' event-local, one-day Chebyshev fit of the true ecliptic XYZ pair.

use std::f64::consts::PI;
use std::sync::OnceLock;

use super::{global::shift_days, Error, JulianDate, Vec3};

const NODES: usize = 9;
const HALF_DAYS: f64 = 0.5;

struct Basis {
    nodes: [f64; NODES],
    weights: [[f64; NODES]; NODES],
}

fn basis() -> &'static Basis {
    static BASIS: OnceLock<Basis> = OnceLock::new();
    BASIS.get_or_init(|| {
        let angles: [f64; NODES] = std::array::from_fn(|k| PI * (k as f64 + 0.5) / NODES as f64);
        Basis {
            nodes: angles.map(f64::cos),
            weights: std::array::from_fn(|j| {
                let scale = if j == 0 { 1.0 } else { 2.0 } / NODES as f64;
                angles.map(|theta| scale * (j as f64 * theta).cos())
            }),
        }
    })
}

pub(super) struct LunarApparentTrack {
    center: JulianDate,
    coefficients: [[f64; NODES]; 6],
}

impl LunarApparentTrack {
    pub(super) fn fit(
        center: JulianDate,
        mut at: impl FnMut(JulianDate) -> Result<[Vec3; 2], Error>,
    ) -> Result<Self, Error> {
        let basis = basis();
        let mut samples = [[[0.0; 3]; 2]; NODES];
        for (sample, x) in samples.iter_mut().zip(basis.nodes) {
            *sample = at(shift_days(center, HALF_DAYS * x)?)?;
        }
        Ok(Self {
            center,
            coefficients: std::array::from_fn(|axis| {
                basis.weights.map(|weights| {
                    samples
                        .iter()
                        .zip(weights)
                        .map(|(s, w)| s[axis / 3][axis % 3] * w)
                        .sum()
                })
            }),
        })
    }

    pub(super) fn at(&self, tt: JulianDate) -> Option<[Vec3; 2]> {
        let (day, fraction) = tt.parts();
        let (center_day, center_fraction) = self.center.parts();
        let x = ((day - center_day) as f64 + (fraction - center_fraction)) / HALF_DAYS;
        if x.abs() > 1.0 {
            return None;
        }
        let interpolate = |c: &[f64; NODES]| {
            let (mut b1, mut b2) = (0.0, 0.0);
            for coefficient in c[1..].iter().rev() {
                (b1, b2) = (2.0 * x * b1 - b2 + coefficient, b1);
            }
            x * b1 - b2 + c[0]
        };
        Some(std::array::from_fn(|body| {
            std::array::from_fn(|axis| interpolate(&self.coefficients[3 * body + axis]))
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nine_nodes_fit_both_vectors_without_extrapolation() {
        let center = JulianDate::from_parts(2_451_545, 0.99).unwrap();
        let mut count = 0;
        let fit = LunarApparentTrack::fit(center, |tt| {
            count += 1;
            let x = tt.seconds_since(center) / (86_400.0 * HALF_DAYS);
            Ok([
                [0.0026, x.powi(8) * 0.001, x * x * 0.001],
                [1.0, x * 0.1, 0.1],
            ])
        })
        .unwrap();
        assert_eq!(count, NODES);
        for x in [-1.0, -0.75, 0.0, 0.4, 1.0] {
            let [moon, sun] = fit.at(shift_days(center, HALF_DAYS * x).unwrap()).unwrap();
            assert!((moon[1] - x.powi(8) * 0.001).abs() < 1e-16);
            assert!((sun[1] - x * 0.1).abs() < 1e-15);
        }
        assert!(fit.at(shift_days(center, -0.5001).unwrap()).is_none());
        assert!(fit.at(shift_days(center, 0.5001).unwrap()).is_none());
    }
}
