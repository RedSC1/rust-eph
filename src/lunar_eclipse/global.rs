//! Global solver from Taiyin's lunar_eclipse_search.cpp.

use super::{
    dot, Boundary, Error, JulianDate, LunarEclipseContacts, LunarEclipseKind, Shadow, Vec3,
};

const DAY_SECONDS: f64 = 86_400.0;
const STEP_DAYS: f64 = 60.0 / DAY_SECONDS;
const ELEMENT_COUNT: usize = 5;
const ELEMENT_HALF_SPAN: f64 = 0.25;

pub(super) fn shift_days(tt: JulianDate, days: f64) -> Result<JulianDate, Error> {
    let (day, fraction) = tt.parts();
    let fraction = fraction + days;
    let whole = fraction.floor();
    JulianDate::from_parts(day + whole as i64, fraction - whole)
}

fn degnorm(x: f64) -> f64 {
    let x = x % 360.0;
    if x < 0.0 {
        x + 360.0
    } else {
        x
    }
}

fn meeus_f_normalized(k_half: f64, t2: f64, t3: f64, t4: f64) -> f64 {
    let f = degnorm(
        160.7108 + 390.67050274 * k_half - 0.0016341 * t2 - 0.00000227 * t3 + 0.000000011 * t4,
    );
    if f > 180.0 {
        f - 180.0
    } else {
        f
    }
}

pub(super) fn meeus_k_for_jd(tt: JulianDate) -> i32 {
    let (day, fraction) = tt.parts();
    (((day - 2_451_545) as f64 + fraction) / 365.2425 * 12.3685).floor() as i32
}

pub(super) fn meeus_filter_passes(k: i32) -> bool {
    let k_half = f64::from(k) + 0.5;
    let t = k_half / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let f = meeus_f_normalized(k_half, t2, t3, t3 * t);
    f <= 23.0 || f >= 180.0 - 23.0
}

pub(super) fn meeus_max_jd(k: i32) -> Result<JulianDate, Error> {
    let k_half = f64::from(k) + 0.5;
    let t = k_half / 1236.85;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let m = degnorm(2.5534 + 29.10535669 * k_half - 0.0000218 * t2 - 0.00000011 * t3);
    let mp = degnorm(
        201.5643 + 385.81693528 * k_half + 0.1017438 * t2 + 0.00001239 * t3 + 0.000000058 * t4,
    );
    let omega = degnorm(124.7746 - 1.56375580 * k_half + 0.0020691 * t2 + 0.00000215 * t3);
    let e = 1.0 - 0.002516 * t - 0.0000074 * t2;
    let a1 = degnorm(299.77 + 0.107408 * k_half - 0.009173 * t2);
    let mean = shift_days(
        JulianDate::from_parts(2_451_550, 0.0)?,
        0.09765 + 29.530588853 * k_half + 0.0001337 * t2 - 0.000000150 * t3 + 0.00000000073 * t4,
    )?;
    let rad = |degrees| degrees * std::f64::consts::PI / 180.0;
    let omega = rad(omega);
    let f1 = rad(meeus_f_normalized(k_half, t2, t3, t4) - 0.02665 * omega.sin());
    let m = rad(m);
    let mp = rad(mp);
    let a1 = rad(a1);
    shift_days(
        mean,
        -0.4065 * mp.sin() + 0.1727 * e * m.sin() + 0.0161 * (2.0 * mp).sin()
            - 0.0097 * (2.0 * f1).sin()
            + 0.0073 * e * (mp - m).sin()
            - 0.0050 * e * (mp + m).sin()
            - 0.0023 * (mp - 2.0 * f1).sin()
            + 0.0021 * e * (2.0 * m).sin()
            + 0.0012 * (mp + 2.0 * f1).sin()
            + 0.0006 * e * (2.0 * mp + m).sin()
            - 0.0004 * (3.0 * mp).sin()
            - 0.0003 * e * (m + 2.0 * f1).sin()
            + 0.0003 * a1.sin()
            - 0.0002 * e * (m - 2.0 * f1).sin()
            - 0.0002 * e * (2.0 * mp - m).sin()
            - 0.0002 * omega.sin(),
    )
}

fn sample_motion(
    center: JulianDate,
    at: &mut impl FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<(Shadow, Shadow, Shadow), Error> {
    let minus = at(shift_days(center, -STEP_DAYS)?)?;
    let current = at(center)?;
    let plus = at(shift_days(center, STEP_DAYS)?)?;
    Ok((minus, current, plus))
}

fn transverse_velocity(minus: Shadow, plus: Shadow) -> Vec3 {
    std::array::from_fn(|i| {
        (plus.transverse_km[i] - minus.transverse_km[i]) * (1.0 / (2.0 * STEP_DAYS))
    })
}

pub(super) fn refine_lunar_greatest(
    seed: JulianDate,
    at: &mut impl FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<(JulianDate, Shadow), Error> {
    let mut center = seed;
    for _ in 0..4 {
        let (minus, current, plus) = sample_motion(center, at)?;
        let fm = minus.distance2();
        let f0 = current.distance2();
        let fp = plus.distance2();
        let curvature = fm - 2.0 * f0 + fp;
        let mut correction = f64::NAN;
        if curvature.is_finite() && curvature > 0.0 {
            correction = 0.5 * STEP_DAYS * (fm - fp) / curvature;
        }
        if !correction.is_finite() {
            let velocity = transverse_velocity(minus, plus);
            let speed2 = dot(velocity, velocity);
            if !(speed2 > 0.0) {
                return Err(Error::LunarEclipseDidNotConverge);
            }
            correction = -dot(current.transverse_km, velocity) / speed2;
        }
        correction = (-0.25_f64).max(0.25_f64.min(correction));
        center = shift_days(center, correction)?;
        if correction.abs() < 0.001 / DAY_SECONDS {
            break;
        }
    }
    Ok((center, at(center)?))
}

impl Boundary {
    const ALL: [Self; 3] = [Self::Penumbra, Self::Umbra, Self::Totality];

    fn index(self) -> usize {
        match self {
            Self::Penumbra => 0,
            Self::Umbra => 1,
            Self::Totality => 2,
        }
    }
}

struct ShadowMotion {
    center: Shadow,
    velocity: Vec3,
    radius_rate: [f64; 3],
}

impl ShadowMotion {
    fn evaluate(
        maximum: JulianDate,
        at: &mut impl FnMut(JulianDate) -> Result<Shadow, Error>,
    ) -> Result<Self, Error> {
        let (minus, center, plus) = sample_motion(maximum, at)?;
        Ok(Self {
            center,
            velocity: transverse_velocity(minus, plus),
            radius_rate: Boundary::ALL
                .map(|b| (plus.radius(b) - minus.radius(b)) / (2.0 * STEP_DAYS)),
        })
    }

    fn solve(&self, boundary: Boundary, later: bool) -> Option<f64> {
        let q = self.center.transverse_km;
        let v = self.velocity;
        let radius = self.center.radius(boundary);
        let rate = self.radius_rate[boundary.index()];
        if !(radius > 0.0 && rate.is_finite()) {
            return None;
        }
        let a = dot(v, v) - rate * rate;
        let b = dot(q, v) - radius * rate;
        let c = dot(q, q) - radius * radius;
        let dt = if a.abs() < 1.0e-20 {
            if b.abs() < 1.0e-20 {
                return None;
            }
            -c / (2.0 * b)
        } else {
            let discriminant = b * b - a * c;
            if !(discriminant >= 0.0) {
                return None;
            }
            let root = discriminant.sqrt();
            let first = (-b - root) / a;
            let second = (-b + root) / a;
            if later {
                first.max(second)
            } else {
                first.min(second)
            }
        };
        dt.is_finite().then_some(dt)
    }
}

struct ShadowElements {
    offsets_days: [f64; ELEMENT_COUNT],
    samples: [Shadow; ELEMENT_COUNT],
    q: [[f64; 4]; 3],
    radius: [[f64; 4]; 3],
}

fn fit_cubic(values: [f64; ELEMENT_COUNT]) -> Option<[f64; 4]> {
    let mut normal = [[0.0_f64; 5]; 4];
    for (sample, value) in values.into_iter().enumerate() {
        let x = -1.0 + 2.0 * sample as f64 / (ELEMENT_COUNT - 1) as f64;
        let mut powers = [1.0; 7];
        for i in 1..7 {
            powers[i] = powers[i - 1] * x;
        }
        for row in 0..4 {
            for column in 0..4 {
                normal[row][column] += powers[row + column];
            }
            normal[row][4] += value * powers[row];
        }
    }
    for column in 0..4 {
        let mut pivot = column;
        for row in column + 1..4 {
            if normal[row][column].abs() > normal[pivot][column].abs() {
                pivot = row;
            }
        }
        if normal[pivot][column].abs() < 1.0e-18 {
            return None;
        }
        if pivot != column {
            for item in column..5 {
                let tmp = normal[pivot][item];
                normal[pivot][item] = normal[column][item];
                normal[column][item] = tmp;
            }
        }
        let divisor = normal[column][column];
        for item in column..5 {
            normal[column][item] /= divisor;
        }
        for row in 0..4 {
            if row == column {
                continue;
            }
            let factor = normal[row][column];
            for item in column..5 {
                normal[row][item] -= factor * normal[column][item];
            }
        }
    }
    Some(normal.map(|row| row[4]))
}

fn cubic(coeff: [f64; 4], offset: f64) -> f64 {
    let x = offset / ELEMENT_HALF_SPAN;
    coeff[0] + x * (coeff[1] + x * (coeff[2] + x * coeff[3]))
}

fn cubic_derivative(coeff: [f64; 4], offset: f64) -> f64 {
    let x = offset / ELEMENT_HALF_SPAN;
    (coeff[1] + x * (2.0 * coeff[2] + 3.0 * x * coeff[3])) / ELEMENT_HALF_SPAN
}

impl ShadowElements {
    fn fit(
        maximum: JulianDate,
        at: &mut impl FnMut(JulianDate) -> Result<Shadow, Error>,
    ) -> Result<Self, Error> {
        let spacing = 2.0 * ELEMENT_HALF_SPAN / (ELEMENT_COUNT - 1) as f64;
        let offsets_days = std::array::from_fn(|i| -ELEMENT_HALF_SPAN + spacing * i as f64);
        let mut elements = Self {
            offsets_days,
            samples: [Shadow::default(); ELEMENT_COUNT],
            q: [[0.0; 4]; 3],
            radius: [[0.0; 4]; 3],
        };
        for (geo, offset) in elements.samples.iter_mut().zip(offsets_days) {
            *geo = at(shift_days(maximum, offset)?)?;
        }
        for i in 0..3 {
            elements.q[i] = fit_cubic(elements.samples.map(|s| s.transverse_km[i]))
                .ok_or(Error::LunarEclipseDidNotConverge)?;
        }
        for boundary in Boundary::ALL {
            elements.radius[boundary.index()] =
                fit_cubic(elements.samples.map(|s| s.radius(boundary)))
                    .ok_or(Error::LunarEclipseDidNotConverge)?;
        }
        Ok(elements)
    }

    fn residual(&self, boundary: Boundary, offset: f64) -> f64 {
        let q = self.q.map(|c| cubic(c, offset));
        let radius = cubic(self.radius[boundary.index()], offset);
        dot(q, q) - radius * radius
    }

    fn refine_tll1(&self, boundary: Boundary, offset: f64, exact: Shadow) -> Result<f64, Error> {
        let q = self.q.map(|c| cubic(c, offset));
        let velocity = self.q.map(|c| cubic_derivative(c, offset));
        let coeff = self.radius[boundary.index()];
        let radius = cubic(coeff, offset);
        let radius_rate = cubic_derivative(coeff, offset);
        let derivative = 2.0 * dot(q, velocity) - 2.0 * radius * radius_rate;
        let residual = exact.residual(boundary);
        if !residual.is_finite() || !derivative.is_finite() || derivative.abs() < 1.0e-12 {
            return Err(Error::LunarLimbContactDidNotConverge);
        }
        let correction = -residual / derivative;
        if !correction.is_finite() || correction.abs() > 30.0 / DAY_SECONDS {
            return Err(Error::LunarLimbContactDidNotConverge);
        }
        Ok(offset + correction)
    }

    fn solve(&self, boundary: Boundary, later: bool) -> Option<f64> {
        let center = ELEMENT_COUNT / 2;
        let bracket = if later {
            (center..ELEMENT_COUNT - 1).find(|&i| {
                self.samples[i].residual(boundary) <= 0.0
                    && self.samples[i + 1].residual(boundary) >= 0.0
            })
        } else {
            (0..center).rev().find(|&i| {
                self.samples[i].residual(boundary) >= 0.0
                    && self.samples[i + 1].residual(boundary) <= 0.0
            })
        }?;
        let mut left = self.offsets_days[bracket];
        let mut right = self.offsets_days[bracket + 1];
        let mut f_left = self.residual(boundary, left);
        let f_right = self.residual(boundary, right);
        if !f_left.is_finite() || !f_right.is_finite() || f_left * f_right > 0.0 {
            return None;
        }
        for _ in 0..64 {
            let middle = 0.5 * (left + right);
            let f_middle = self.residual(boundary, middle);
            if !f_middle.is_finite() {
                return None;
            }
            if f_left * f_middle <= 0.0 {
                right = middle;
            } else {
                left = middle;
                f_left = f_middle;
            }
            if right - left < 1.0e-11 {
                break;
            }
        }
        let dt = 0.5 * (left + right);
        dt.is_finite().then_some(dt)
    }
}

pub(super) fn solve_contacts(
    maximum: JulianDate,
    kind: LunarEclipseKind,
    tll1: bool,
    at: &mut impl FnMut(JulianDate) -> Result<Shadow, Error>,
) -> Result<LunarEclipseContacts, Error> {
    let elements = ShadowElements::fit(maximum, at)?;
    let mut motion = None;
    let mut contact = |boundary, later| {
        let dt = if let Some(dt) = elements.solve(boundary, later) {
            dt
        } else {
            // Same ephemeris and same tangent-motion branch as C++; this is
            // not a search with a different provider or a direct-root retry.
            if motion.is_none() {
                motion = Some(ShadowMotion::evaluate(maximum, at)?);
            }
            motion
                .as_ref()
                .and_then(|m| m.solve(boundary, later))
                .ok_or(Error::LunarEclipseDidNotConverge)?
        };
        if tll1 {
            let exact = at(shift_days(maximum, dt)?)?;
            return shift_days(maximum, elements.refine_tll1(boundary, dt, exact)?);
        }
        shift_days(maximum, dt)
    };
    let p1 = contact(Boundary::Penumbra, false)?;
    let p4 = contact(Boundary::Penumbra, true)?;
    let (u1, u4) = if kind != LunarEclipseKind::Penumbral {
        (
            Some(contact(Boundary::Umbra, false)?),
            Some(contact(Boundary::Umbra, true)?),
        )
    } else {
        (None, None)
    };
    let (u2, u3) = if kind == LunarEclipseKind::Total {
        (
            Some(contact(Boundary::Totality, false)?),
            Some(contact(Boundary::Totality, true)?),
        )
    } else {
        (None, None)
    };
    Ok(LunarEclipseContacts {
        p1,
        u1,
        u2,
        u3,
        u4,
        p4,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lunar_eclipse::{direct_shadow_contact, MOON, MOON_RADIUS_KM};

    #[test]
    fn cubic_contact_uses_the_same_five_epoch_samples_for_all_contacts() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let mut geometry = |tt: JulianDate| {
            let t = tt.seconds_since(maximum) / DAY_SECONDS;
            Ok(Shadow {
                transverse_km: [50_000.0 * t + 500.0 * t * t * t, 500.0, 100.0],
                penumbra_km: 8000.0 + 40.0 * t,
                umbra_km: 4500.0 + 10.0 * t,
                ..Shadow::default()
            })
        };
        let mut samples = Vec::new();
        let contacts = solve_contacts(maximum, LunarEclipseKind::Total, false, &mut |tt| {
            samples.push(tt);
            geometry(tt)
        })
        .unwrap();
        assert_eq!(
            samples,
            [-0.25, -0.125, 0.0, 0.125, 0.25].map(|dt| shift_days(maximum, dt).unwrap())
        );
        let center = geometry(maximum).unwrap();
        for (actual, boundary, later) in [
            (contacts.p1, Boundary::Penumbra, false),
            (contacts.p4, Boundary::Penumbra, true),
            (contacts.u1.unwrap(), Boundary::Umbra, false),
            (contacts.u4.unwrap(), Boundary::Umbra, true),
            (contacts.u2.unwrap(), Boundary::Totality, false),
            (contacts.u3.unwrap(), Boundary::Totality, true),
        ] {
            let direct =
                direct_shadow_contact(maximum, center, boundary, later, &mut geometry).unwrap();
            assert!(actual.seconds_since(direct).abs() < 5.1e-5);
        }
    }

    #[test]
    fn missing_cubic_bracket_samples_linear_motion_once() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let mut samples = Vec::new();
        let contacts = solve_contacts(maximum, LunarEclipseKind::Penumbral, false, &mut |tt| {
            samples.push(tt);
            let t = tt.seconds_since(maximum) / DAY_SECONDS;
            Ok(Shadow {
                transverse_km: [20_000.0 * t, 0.0, 0.0],
                penumbra_km: 6000.0 - MOON_RADIUS_KM,
                umbra_km: 0.0,
                ..Shadow::default()
            })
        })
        .unwrap();
        assert_eq!(samples.len(), 8);
        assert_eq!(
            samples[5..],
            [-STEP_DAYS, 0.0, STEP_DAYS].map(|dt| shift_days(maximum, dt).unwrap())
        );
        assert!((contacts.p1.seconds_since(maximum) + 0.3 * DAY_SECONDS).abs() < 1e-7);
        assert!((contacts.p4.seconds_since(maximum) - 0.3 * DAY_SECONDS).abs() < 1e-7);
    }

    #[test]
    fn failed_fitting_sample_propagates_without_trying_linear_motion() {
        let maximum = JulianDate::from_parts(2_451_545, 0.5).unwrap();
        let mut calls = 0;
        let result = solve_contacts(maximum, LunarEclipseKind::Penumbral, false, &mut |_| {
            calls += 1;
            Err(Error::OutOfCoverage(MOON))
        });
        assert!(matches!(result, Err(Error::OutOfCoverage(MOON))));
        assert_eq!(calls, 1);
    }
}
