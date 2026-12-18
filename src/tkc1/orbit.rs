//! Taiyin's elliptic Kepler evaluation: Newton iteration and analytic state.

use std::f64::consts::{PI, TAU};

use super::{f64_at, span};
use crate::apparent::AU_KM;
use crate::{Error, JulianDate, State};

const DAY: f64 = 86_400.0;
const MAX_ITERATIONS: usize = 32;
const ANOMALY_TOLERANCE: f64 = 1e-14;

#[derive(Debug)]
pub(super) struct Elements {
    epoch: JulianDate,
    mu: f64,
    a: f64,
    e: f64,
    inclination: f64,
    node: f64,
    periapsis: f64,
    mean: f64,
}

impl Elements {
    pub(super) fn parse(row: &[u8]) -> Result<Self, Error> {
        span(f64_at(row, 0), f64_at(row, 8))?;
        Self::from_values(
            f64_at(row, 16),
            std::array::from_fn(|i| f64_at(row, 24 + i * 8)),
        )
        .ok_or(Error::InvalidTkc1("invalid elliptic elements"))
    }

    pub(super) fn from_values(epoch: f64, values: [f64; 7]) -> Option<Self> {
        let epoch = JulianDate::from_jd(epoch).ok()?;
        let [mu, a, e, inclination, node, periapsis, mean] = values;
        if ![mu, a, e, inclination, node, periapsis, mean]
            .into_iter()
            .all(f64::is_finite)
            || mu <= 0.0
            || a <= 0.0
            || !(0.0..1.0).contains(&e)
        {
            return None;
        }
        Some(Self {
            epoch,
            mu,
            a,
            e,
            inclination,
            node,
            periapsis,
            mean,
        })
    }

    pub(super) fn evaluate_components<const VELOCITY: bool, const ACCEL: bool>(
        &self,
        tdb: JulianDate,
    ) -> Result<(State, [f64; 3]), Error> {
        let (day, fraction) = tdb.parts();
        let (epoch_day, epoch_fraction) = self.epoch.parts();
        let dt = day
            .checked_sub(epoch_day)
            .map_or_else(|| day as f64 - epoch_day as f64, |days| days as f64)
            + (fraction - epoch_fraction);
        let n = (self.mu / (self.a * self.a * self.a)).sqrt();
        let mean = normalize_angle(self.mean + n * dt);
        let eccentric = eccentric_anomaly(mean, self.e)?;
        let c = eccentric.cos();
        let s = eccentric.sin();
        let denom = 1.0 - self.e * c;
        if !(denom > 0.0) {
            return Err(Error::KeplerEvaluationFailed);
        }
        let b = self.a * (1.0 - self.e * self.e).sqrt();

        let cos_o = self.node.cos();
        let sin_o = self.node.sin();
        let cos_i = self.inclination.cos();
        let sin_i = self.inclination.sin();
        let cos_w = self.periapsis.cos();
        let sin_w = self.periapsis.sin();
        let rotation = [
            [
                cos_o * cos_w - sin_o * sin_w * cos_i,
                -cos_o * sin_w - sin_o * cos_w * cos_i,
            ],
            [
                sin_o * cos_w + cos_o * sin_w * cos_i,
                -sin_o * sin_w + cos_o * cos_w * cos_i,
            ],
            [sin_w * sin_i, cos_w * sin_i],
        ];
        let rotate = |x, y| rotation.map(|[a, b]| a * x + b * y);
        let position = rotate(self.a * (c - self.e), b * s);
        let velocity = if VELOCITY {
            let de_dt = n / denom;
            rotate(-self.a * s * de_dt, b * c * de_dt)
        } else {
            [0.0; 3]
        };
        let acceleration = if ACCEL {
            let [x, y, z] = position;
            let r2 = x * x + y * y + z * z;
            if !(r2 > 0.0) {
                return Err(Error::KeplerEvaluationFailed);
            }
            let scale = -self.mu * (1.0 / (r2 * r2.sqrt()));
            position.map(|x| (scale * x) * (AU_KM / (DAY * DAY)))
        } else {
            [0.0; 3]
        };
        let state = State {
            position_km: position.map(|p| p * AU_KM),
            velocity_km_s: velocity.map(|v| v * (AU_KM / DAY)),
        };
        if state
            .position_km
            .into_iter()
            .chain(state.velocity_km_s)
            .chain(acceleration)
            .all(f64::is_finite)
        {
            Ok((state, acceleration))
        } else {
            Err(Error::KeplerEvaluationFailed)
        }
    }
}

fn normalize_angle(value: f64) -> f64 {
    let angle = value % TAU;
    if angle > PI {
        angle - TAU
    } else if angle < -PI {
        angle + TAU
    } else {
        angle
    }
}

fn eccentric_anomaly(mean: f64, e: f64) -> Result<f64, Error> {
    let mut value = if e < 0.8 {
        mean
    } else if mean >= 0.0 {
        PI
    } else {
        -PI
    };
    for _ in 0..MAX_ITERATIONS {
        let f = value - e * value.sin() - mean;
        let derivative = 1.0 - e * value.cos();
        if derivative == 0.0 {
            return Err(Error::KeplerEvaluationFailed);
        }
        let delta = f / derivative;
        value -= delta;
        if delta.abs() < ANOMALY_TOLERANCE {
            break;
        }
    }
    // As in Taiyin, keep a finite final iterate at the iteration limit.
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::KeplerEvaluationFailed)
    }
}
