//! Event-owned degree-eight fit of fully corrected equatorial positions.
//! Sample through the ordinary runtime; do not interpret ephemeris file boundaries.

use std::f64::consts::PI;
use std::sync::OnceLock;

use super::{CorrectionSample, DAY};
use crate::apparent::ECLIPSE_TARGETS;
use crate::frames::{dot, Vector};
use crate::{Ephemeris, Error, JulianDate};

const NODES: usize = 9;
const HALF_SECONDS: f64 = 0.5 * DAY;

pub(super) fn full_pair(eph: &mut Ephemeris, tt: JulianDate) -> Result<[Vector; 2], Error> {
    // Use the same physical corrections and TT frame as CorrectionSeries,
    // but generate them at the query itself rather than interpolating them.
    let sample = CorrectionSample::at(eph, tt, ECLIPSE_TARGETS, None)?;
    let mut pair = eph.eclipse_geometric(tt, ECLIPSE_TARGETS)?;
    for (position, corrections) in pair.iter_mut().zip(sample.bodies) {
        for correction in corrections {
            for (component, delta) in position.iter_mut().zip(correction) {
                *component += delta;
            }
        }
        *position = sample.frame.map(|row| dot(row, *position));
    }
    Ok(pair)
}

struct Basis {
    nodes: [f64; NODES],
    weights: [[f64; NODES]; NODES],
}

fn basis() -> &'static Basis {
    static BASE: OnceLock<Basis> = OnceLock::new();
    BASE.get_or_init(|| {
        let theta = PI / NODES as f64;
        Basis {
            nodes: std::array::from_fn(|k| (theta * (k as f64 + 0.5)).cos()),
            weights: std::array::from_fn(|j| {
                std::array::from_fn(|k| (theta * j as f64 * (k as f64 + 0.5)).cos())
            }),
        }
    })
}

pub(super) struct ApparentTrack {
    center: JulianDate,
    half_seconds: f64,
    coefficients: [[f64; NODES]; 6],
}

impl ApparentTrack {
    pub(super) fn fit(
        center: JulianDate,
        sample: impl FnMut(JulianDate) -> Result<[Vector; 2], Error>,
    ) -> Result<Self, Error> {
        Self::fit_with_half_span(center, HALF_SECONDS, sample)
    }

    pub(super) fn fit_with_half_span(
        center: JulianDate,
        half_seconds: f64,
        mut sample: impl FnMut(JulianDate) -> Result<[Vector; 2], Error>,
    ) -> Result<Self, Error> {
        let basis = basis();
        let mut samples = [[[0.0; 3]; 2]; NODES];
        for (row, x) in samples.iter_mut().zip(basis.nodes) {
            *row = sample(center.add_seconds(x * half_seconds)?)?;
        }
        Ok(Self {
            center,
            half_seconds,
            coefficients: std::array::from_fn(|axis| {
                std::array::from_fn(|j| {
                    let sum: f64 = samples
                        .iter()
                        .zip(basis.weights[j])
                        .map(|(s, w)| s[axis / 3][axis % 3] * w)
                        .sum();
                    let scale = if j == 0 { 1.0 } else { 2.0 };
                    sum * scale / NODES as f64
                })
            }),
        })
    }

    pub(super) fn at(&self, tt: JulianDate) -> Option<[Vector; 2]> {
        self.at_fraction(self.fraction_at(tt))
    }

    pub(super) fn fraction_at(&self, tt: JulianDate) -> f64 {
        tt.seconds_since(self.center) / self.half_seconds
    }

    pub(super) fn time_at_fraction(&self, x: f64) -> Result<JulianDate, Error> {
        self.center.add_seconds(x * self.half_seconds)
    }

    pub(super) fn at_fraction(&self, x: f64) -> Option<[Vector; 2]> {
        if !x.is_finite() || x.abs() > 1.0 {
            return None;
        }
        let interpolation = |c: &[f64; NODES]| {
            let (mut b1, mut b2) = (0.0, 0.0);
            for coefficient in c[1..].iter().rev() {
                (b1, b2) = (2.0 * x * b1 - b2 + coefficient, b1);
            }
            x * b1 - b2 + c[0]
        };
        Some(std::array::from_fn(|i| {
            std::array::from_fn(|j| interpolation(&self.coefficients[3 * i + j]))
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_for_an_eighth_degree_curve_but_never_extrapolates() {
        let center = JulianDate::from_jd(2_451_545.0).unwrap();
        let sample = |tt: JulianDate| {
            let x = tt.seconds_since(center) / HALF_SECONDS;
            Ok([[400_000.0 + 10.0 * x.powi(8), x, 0.0], [150e6, x * x, 1.0]])
        };
        let track = ApparentTrack::fit(center, sample).unwrap();
        for x in [-1.0, -0.33, 0.0, 0.71, 1.0] {
            let tt = center.add_seconds(x * HALF_SECONDS).unwrap();
            let expected = sample(tt).unwrap();
            let actual = track.at(tt).unwrap();
            for (a, b) in expected.iter().flatten().zip(actual.iter().flatten()) {
                // The cosine sum rounds at the scale of each coordinate.
                let tolerance = 32.0 * f64::EPSILON * a.abs().max(1.0);
                assert!((a - b).abs() < tolerance, "{a} {b}");
            }
        }
        assert!(track
            .at(center.add_seconds(HALF_SECONDS + 1.0).unwrap())
            .is_none());
        assert!(track
            .at(center.add_seconds(-HALF_SECONDS - 1.0).unwrap())
            .is_none());
    }

    #[test]
    fn fit_only_queries_nine_nodes_and_propagates_sample_error() {
        let center = JulianDate::from_jd(2_451_545.0).unwrap();
        let mut times = Vec::new();
        ApparentTrack::fit(center, |tt| {
            times.push(tt);
            Ok([[400_000.0, 0.0, 0.0], [150e6, 0.0, 0.0]])
        })
        .unwrap();
        assert_eq!(times.len(), NODES);
        assert!(times[4].seconds_since(center).abs() < 1e-10);
        assert!(times.windows(2).all(|pair| pair[0] > pair[1]));
        let gap = ApparentTrack::fit(center, |tt| {
            if tt == times[2] {
                Err(Error::SolarEclipseDidNotConverge)
            } else {
                Ok([[400_000.0, 0.0, 0.0], [150e6, 0.0, 0.0]])
            }
        });
        assert!(matches!(gap, Err(Error::SolarEclipseDidNotConverge)));
    }
}
