//! The internal Besselian fit used to seed local maximum and contacts.
//! Sample and solve as in Taiyin's `solar_besselian.cpp` and
//! `local_solar_eclipse.cpp`; the polynomial is not used for final times.

use super::{days_from, degrees, norm, shift_days, sub, EARTH_KM, FAILURE, MOON_KM, SUN_KM};
use crate::apparent::direction;
use crate::frames::{cross, dot, Vector};
use crate::{Error, JulianDate};
use std::f64::consts::PI;

const HALF_SPAN_HOURS: f64 = 6.0;
const SAMPLES: usize = 13;
const DEGREE: usize = 4;
const COEFFICIENTS: usize = DEGREE + 1;
const FIELDS: usize = 6;

#[derive(Clone, Copy)]
pub(super) struct BesselianSite {
    pub rho_cos_phi: f64,
    pub rho_sin_phi: f64,
    pub longitude_deg: f64,
}

fn normalize_degrees(x: f64) -> f64 {
    let x = x % 360.0;
    if x < 0.0 {
        x + 360.0
    } else {
        x
    }
}

fn signed_degree_delta(mut delta: f64) -> f64 {
    while delta > 180.0 {
        delta -= 360.0;
    }
    while delta < -180.0 {
        delta += 360.0;
    }
    delta
}

fn elements([moon, sun]: [Vector; 2], gast: f64) -> Result<([f64; FIELDS], [f64; 2]), Error> {
    let (axis, distance) = direction(sub(moon, sun))?;
    let mut x_axis = cross([0.0, 0.0, 1.0], axis);
    if norm(x_axis) < 1e-12 {
        x_axis = cross([1.0, 0.0, 0.0], axis);
    }
    let (x_hat, _) = direction(x_axis)?;
    let (y_hat, _) = direction(cross(axis, x_hat))?;
    let zeta = -dot(moon, axis);
    let tan_f1 = (SUN_KM + MOON_KM) / distance;
    let tan_f2 = (SUN_KM - MOON_KM) / distance;
    let ra = normalize_degrees(degrees(axis[1].atan2(axis[0])));
    let gast = normalize_degrees(degrees(gast));
    Ok((
        [
            dot(moon, x_hat) / EARTH_KM,
            dot(moon, y_hat) / EARTH_KM,
            degrees(axis[2].clamp(-1.0, 1.0).asin()),
            normalize_degrees(gast - ra),
            (MOON_KM + zeta * tan_f1) / EARTH_KM,
            (MOON_KM - zeta * tan_f2) / EARTH_KM,
        ],
        [tan_f1, tan_f2],
    ))
}

fn fit(values: &[f64], step: f64, degree: usize) -> Result<[f64; COEFFICIENTS], Error> {
    let x = |i: usize| i as f64 * step - HALF_SPAN_HOURS;
    let n = degree + 1;
    let mut powers = [0.0; 2 * DEGREE + 1];
    for (power, sum) in powers.iter_mut().take(2 * degree + 1).enumerate() {
        for i in 0..values.len() {
            *sum += x(i).powf(power as f64);
        }
    }
    let mut matrix = [[0.0; COEFFICIENTS]; COEFFICIENTS];
    let mut rhs = [0.0; COEFFICIENTS];
    for (row, a) in matrix.iter_mut().take(n).enumerate() {
        a[..n].copy_from_slice(&powers[row..row + n]);
        for (i, y) in values.iter().enumerate() {
            rhs[row] += y * x(i).powf(row as f64);
        }
    }
    for column in 0..n {
        let mut pivot = column;
        for row in column + 1..n {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() < 1e-14 {
            return Err(FAILURE);
        }
        for j in column..n {
            let tmp = matrix[column][j];
            matrix[column][j] = matrix[pivot][j];
            matrix[pivot][j] = tmp;
        }
        rhs.swap(column, pivot);
        let divisor = matrix[column][column];
        for j in column..n {
            matrix[column][j] /= divisor;
        }
        rhs[column] /= divisor;
        for row in 0..n {
            if row == column {
                continue;
            }
            let factor = matrix[row][column];
            for j in column..n {
                matrix[row][j] -= factor * matrix[column][j];
            }
            rhs[row] -= factor * rhs[column];
        }
    }
    Ok(rhs)
}

pub(super) struct Polynomial {
    center: JulianDate,
    coefficients: [[f64; COEFFICIENTS]; FIELDS],
    tan_f: [f64; 2],
    degree: usize,
}

impl Polynomial {
    pub(super) fn fit(
        center: JulianDate,
        sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        Self::fit_at_spacing(center, 1.0, SAMPLES, DEGREE, sample)
    }

    // Taiyin's next-local search uses 5 samples at 3 h spacing and a
    // quadratic seed; the fixed-event solve uses 13 samples and degree 4.
    pub(super) fn fit_for_search(
        center: JulianDate,
        sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        Self::fit_at_spacing(center, 3.0, 5, 2, sample)
    }

    fn fit_at_spacing(
        center: JulianDate,
        step: f64,
        samples: usize,
        degree: usize,
        mut sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        let mut values = [[0.0; SAMPLES]; FIELDS];
        let mut tan_f = [0.0; 2];
        for i in 0..samples {
            let offset = i as f64 * step - HALF_SPAN_HOURS;
            let (position, gast) = sample(shift_days(center, offset / 24.0)?)?;
            let (mut fields, cone) = elements(position, gast)?;
            if offset == 0.0 {
                tan_f = cone;
            }
            if i > 0 {
                let previous = values[3][i - 1];
                fields[3] = previous + signed_degree_delta(fields[3] - previous);
            }
            for (row, value) in fields.into_iter().enumerate() {
                values[row][i] = value;
            }
        }
        let mut coefficients = [[0.0; COEFFICIENTS]; FIELDS];
        for (out, y) in coefficients.iter_mut().zip(values) {
            *out = fit(&y[..samples], step, degree)?;
        }
        Ok(Self {
            center,
            coefficients,
            tan_f,
            degree,
        })
    }

    fn at(&self, t: f64) -> [f64; FIELDS] {
        let mut values = self.coefficients.map(|p| {
            p[..=self.degree]
                .iter()
                .rev()
                .fold(0.0, |value, coefficient| value * t + coefficient)
        });
        values[3] = normalize_degrees(values[3]);
        values
    }

    pub(super) fn maximum_seed(&self, site: BesselianSite) -> Result<JulianDate, Error> {
        let metric = |t| {
            let [x, y, d, mu, ..] = self.at(t);
            let h = normalize_degrees(mu + site.longitude_deg) * PI / 180.0;
            let d = d * PI / 180.0;
            let xi = site.rho_cos_phi * h.sin();
            let eta = site.rho_sin_phi * d.cos() - site.rho_cos_phi * h.cos() * d.sin();
            let dx = xi - x;
            let dy = eta - y;
            dx * dx + dy * dy
        };
        let mut best_t: f64 = 0.0;
        let mut best_value = 1e100;
        for i in -12..=12 {
            let t = f64::from(i) * 0.5;
            let v = metric(t);
            if v < best_value {
                best_t = t;
                best_value = v;
            }
        }
        let mut lo = (-HALF_SPAN_HOURS).max(best_t - 1.0);
        let mut hi = HALF_SPAN_HOURS.min(best_t + 1.0);
        let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
        let mut c = hi - (hi - lo) / phi;
        let mut d = lo + (hi - lo) / phi;
        let mut fc = metric(c);
        let mut fd = metric(d);
        for _ in 0..32 {
            if fc < fd {
                hi = d;
                d = c;
                fd = fc;
                c = hi - (hi - lo) / phi;
                fc = metric(c);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = lo + (hi - lo) / phi;
                fd = metric(d);
            }
        }
        let hours = (lo + hi) * 0.5;
        if !hours.is_finite() || hours.abs() > HALF_SPAN_HOURS {
            return Err(FAILURE);
        }
        shift_days(self.center, hours / 24.0)
    }

    pub(super) fn contact_seeds(
        &self,
        site: BesselianSite,
        maximum: JulianDate,
        inner: bool,
    ) -> Result<(JulianDate, JulianDate), Error> {
        let scalar = |t| {
            let [x, y, d, mu, l1, l2] = self.at(t);
            let h = normalize_degrees(mu + site.longitude_deg) * PI / 180.0;
            let d = d * PI / 180.0;
            let xi = site.rho_cos_phi * h.sin();
            let eta = site.rho_sin_phi * d.cos() - site.rho_cos_phi * h.cos() * d.sin();
            let zeta = site.rho_sin_phi * d.sin() + site.rho_cos_phi * h.cos() * d.cos();
            let radius = if inner {
                (l2 - zeta * self.tan_f[1]).abs()
            } else {
                l1 + zeta * self.tan_f[0]
            };
            (x - xi).hypot(y - eta) - radius
        };
        let t_max = days_from(maximum, self.center) * 24.0;
        let lo = (-HALF_SPAN_HOURS).max(t_max - 6.0);
        let hi = HALF_SPAN_HOURS.min(t_max + 6.0);
        let step = if inner { 0.01 } else { 0.025 };
        let (mut before, mut after) = (None, None);
        let (mut previous_t, mut previous_value) = (lo, scalar(lo));
        let mut t = lo + step;
        while t <= hi + step * 0.5 {
            let current_t = t.min(hi);
            let value = scalar(current_t);
            if previous_value.is_finite() && value.is_finite() && previous_value * value <= 0.0 {
                let (mut a, mut b, mut fa) = (previous_t, current_t, previous_value);
                for _ in 0..50 {
                    let mid = (a + b) * 0.5;
                    let f = scalar(mid);
                    if fa * f <= 0.0 {
                        b = mid;
                    } else {
                        a = mid;
                        fa = f;
                    }
                }
                let root = (a + b) * 0.5;
                if root < t_max {
                    before = Some(shift_days(self.center, root / 24.0)?);
                }
                if root > t_max && after.is_none() {
                    after = Some(shift_days(self.center, root / 24.0)?);
                }
            }
            previous_t = current_t;
            previous_value = value;
            t += step;
        }
        before.zip(after).ok_or(FAILURE)
    }
}
