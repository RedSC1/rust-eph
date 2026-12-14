//! Taiyin's Besselian fit, shared by local seeds and geographic paths.
//! For local contacts the polynomial is only a seed, not the final solver.

use super::{days_from, degrees, norm, shift_days, sub, EARTH_KM, FAILURE, SUN_KM};
use crate::apparent::direction;
use crate::frames::{cross, dot, Vector};
use crate::{Error, JulianDate, State};
use std::f64::consts::PI;

mod output;
pub use output::{
    SolarBesselianCoefficients, SolarBesselianElements, SolarBesselianFitOptions,
    SolarBesselianPolynomial, SolarBesselianResiduals,
};

const HALF_SPAN_HOURS: f64 = 6.0;
const SAMPLES: usize = 13;
const DEGREE: usize = 4;
const COEFFICIENTS: usize = DEGREE + 1;
const LOCAL_FIELDS: usize = 6;
const FIELDS: usize = 7;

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

struct PlaneBasis {
    axis: Vector,
    distance: f64,
    reference_axis: Vector,
    x_axis_norm: f64,
    x_hat: Vector,
    y_hat: Vector,
}

fn plane_basis(moon: Vector, sun: Vector) -> Result<PlaneBasis, Error> {
    let (axis, distance) = direction(sub(moon, sun))?;
    let mut reference_axis = [0.0, 0.0, 1.0];
    let mut x_axis = cross(reference_axis, axis);
    if norm(x_axis) < 1e-12 {
        reference_axis = [1.0, 0.0, 0.0];
        x_axis = cross(reference_axis, axis);
    }
    let (x_hat, x_axis_norm) = direction(x_axis)?;
    let (y_hat, _) = direction(cross(axis, x_hat))?;
    Ok(PlaneBasis {
        axis,
        distance,
        reference_axis,
        x_axis_norm,
        x_hat,
        y_hat,
    })
}

fn project_elements(
    moon: Vector,
    gast: f64,
    basis: &PlaneBasis,
    moon_km: f64,
) -> ([f64; FIELDS], [f64; 2]) {
    let PlaneBasis {
        axis,
        distance,
        x_hat,
        y_hat,
        ..
    } = *basis;
    let zeta = -dot(moon, axis);
    let tan_f1 = (SUN_KM + moon_km) / distance;
    let tan_f2 = (SUN_KM - moon_km) / distance;
    let ra = normalize_degrees(degrees(axis[1].atan2(axis[0])));
    let gast = normalize_degrees(degrees(gast));
    (
        [
            dot(moon, x_hat) / EARTH_KM,
            dot(moon, y_hat) / EARTH_KM,
            degrees(axis[2].clamp(-1.0, 1.0).asin()),
            normalize_degrees(gast - ra),
            (moon_km + zeta * tan_f1) / EARTH_KM,
            (moon_km - zeta * tan_f2) / EARTH_KM,
            zeta / EARTH_KM,
        ],
        [tan_f1, tan_f2],
    )
}

fn elements(
    [moon, sun]: [Vector; 2],
    gast: f64,
    moon_km: f64,
) -> Result<([f64; FIELDS], [f64; 2]), Error> {
    Ok(project_elements(
        moon,
        gast,
        &plane_basis(moon, sun)?,
        moon_km,
    ))
}

fn fit<const N: usize>(
    xs: &[f64],
    y: impl Fn(usize) -> f64,
    degree: usize,
) -> Result<[f64; N], Error> {
    let n = degree + 1;
    debug_assert!(n <= N && N <= output::MAX_DEGREE + 1);
    let mut powers = [0.0; 2 * output::MAX_DEGREE + 1];
    for (power, sum) in powers.iter_mut().take(2 * degree + 1).enumerate() {
        for &x in xs {
            *sum += x.powf(power as f64);
        }
    }
    let mut matrix = [[0.0; N]; N];
    let mut rhs = [0.0; N];
    for (row, a) in matrix.iter_mut().take(n).enumerate() {
        a[..n].copy_from_slice(&powers[row..row + n]);
        for (i, &x) in xs.iter().enumerate() {
            rhs[row] += y(i) * x.powf(row as f64);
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

pub(in crate::solar_eclipse) struct Polynomial {
    center: JulianDate,
    coefficients: [[f64; COEFFICIENTS]; FIELDS],
    tan_f: [f64; 2],
    degree: usize,
}

pub(in crate::solar_eclipse) struct RouteElements {
    pub x: f64,
    pub y: f64,
    pub d_deg: f64,
    pub mu_deg: f64,
    pub l1: f64,
    pub l2: f64,
    pub zeta: f64,
    pub tan_f2: f64,
}

/// Instantaneous Besselian elements and x/y rates, in Earth radii per day.
/// Unlike a path sweep, an exact-time query has no polynomial fit.
pub(in crate::solar_eclipse) fn instantaneous_route(
    [moon, sun]: [State; 2],
    gast: f64,
    moon_km: f64,
) -> Result<(RouteElements, [f64; 2]), Error> {
    let basis = plane_basis(moon.position_km, sun.position_km)?;
    let ([x, y, d_deg, mu_deg, l1, l2, zeta], [_, tan_f2]) =
        project_elements(moon.position_km, gast, &basis, moon_km);
    let unit_rate = |u: Vector, v: Vector, norm: f64| -> Vector {
        let radial = dot(u, v);
        std::array::from_fn(|i| (v[i] - u[i] * radial) / norm)
    };
    let axis_rate = unit_rate(
        basis.axis,
        sub(moon.velocity_km_s, sun.velocity_km_s),
        basis.distance,
    );
    let x_rate = unit_rate(
        basis.x_hat,
        cross(basis.reference_axis, axis_rate),
        basis.x_axis_norm,
    );
    let a = cross(axis_rate, basis.x_hat);
    let b = cross(basis.axis, x_rate);
    let y_rate = std::array::from_fn(|i| a[i] + b[i]);
    let project_rate = |unit, rate| {
        (dot(moon.velocity_km_s, unit) + dot(moon.position_km, rate)) / EARTH_KM * super::DAY
    };
    Ok((
        RouteElements {
            x,
            y,
            d_deg,
            mu_deg,
            l1,
            l2,
            zeta,
            tan_f2,
        },
        [
            project_rate(basis.x_hat, x_rate),
            project_rate(basis.y_hat, y_rate),
        ],
    ))
}

impl Polynomial {
    pub(super) fn fit(
        center: JulianDate,
        moon_km: f64,
        sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        Self::fit_at_spacing(center, 1.0, SAMPLES, DEGREE, moon_km, sample)
    }

    // Taiyin's next-local search uses 5 samples at 3 h spacing and a
    // quadratic seed; the fixed-event solve uses 13 samples and degree 4.
    pub(super) fn fit_for_search(
        center: JulianDate,
        moon_km: f64,
        sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        Self::fit_at_spacing(center, 3.0, 5, 2, moon_km, sample)
    }

    fn fit_at_spacing(
        center: JulianDate,
        step: f64,
        samples: usize,
        degree: usize,
        moon_km: f64,
        mut sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        let mut values = [[0.0; SAMPLES]; FIELDS];
        let xs: [f64; SAMPLES] = std::array::from_fn(|i| i as f64 * step - HALF_SPAN_HOURS);
        let mut tan_f = [0.0; 2];
        for (i, &offset) in xs[..samples].iter().enumerate() {
            let ([moon, sun], gast) = sample(shift_days(center, offset / 24.0)?)?;
            let (mut fields, cone) =
                project_elements(moon, gast, &plane_basis(moon, sun)?, moon_km);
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
        for (out, y) in coefficients.iter_mut().zip(values).take(LOCAL_FIELDS) {
            *out = fit(&xs[..samples], |i| y[i], degree)?;
        }
        Ok(Self {
            center,
            coefficients,
            tan_f,
            degree,
        })
    }

    pub(in crate::solar_eclipse) fn fit_for_path(
        center: JulianDate,
        span_hours: f64,
        moon_km: f64,
        mut sample: impl FnMut(JulianDate) -> Result<([Vector; 2], f64), Error>,
    ) -> Result<Self, Error> {
        // The map span is usually not aligned to whole hours. C++ starts at
        // -span/2, steps one hour and appends t=0 if that grid missed it.
        let half_span = span_hours * 0.5;
        let mut xs = Vec::new();
        let mut t = -half_span;
        while t <= half_span + 1e-9 {
            xs.push(if t.abs() < 1e-12 { 0.0 } else { t });
            t += 1.0;
        }
        if !xs.contains(&0.0) {
            xs.push(0.0);
        }
        let mut values: Vec<[f64; FIELDS]> = Vec::with_capacity(xs.len());
        let mut tan_f = [0.0; 2];
        for &offset in &xs {
            let (pair, gast) = sample(shift_days(center, offset / 24.0)?)?;
            let (mut fields, cone) = elements(pair, gast, moon_km)?;
            if offset == 0.0 {
                tan_f = cone;
            }
            if let Some(previous) = values.last() {
                fields[3] = previous[3] + signed_degree_delta(fields[3] - previous[3]);
            }
            values.push(fields);
        }
        let mut coefficients = [[0.0; COEFFICIENTS]; FIELDS];
        for (field, out) in coefficients.iter_mut().enumerate() {
            *out = fit(&xs, |i| values[i][field], DEGREE)?;
        }
        Ok(Self {
            center,
            coefficients,
            tan_f,
            degree: DEGREE,
        })
    }

    pub(in crate::solar_eclipse) fn route_at(&self, t: f64) -> RouteElements {
        let [x, y, d_deg, mu_deg, l1, l2, zeta] = self.at(t);
        RouteElements {
            x,
            y,
            d_deg,
            mu_deg,
            l1,
            l2,
            zeta,
            tan_f2: self.tan_f[1],
        }
    }

    fn at<const N: usize>(&self, t: f64) -> [f64; N] {
        let mut values = std::array::from_fn(|i| {
            let p = &self.coefficients[i];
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
            let [x, y, d, mu, ..] = self.at::<LOCAL_FIELDS>(t);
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
