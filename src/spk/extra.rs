//! SPK Type 3, 20, and 21 record evaluators in native km and seconds.

use crate::{Epoch, Error, JulianDate, State};

const DAY: f64 = 86_400.0;
const MAX_COEFFICIENTS: usize = 128;
pub(super) const TYPE21_TERMS: usize = 25;
const RECORD_TOLERANCE: f64 = 1e-12;

/// Type 3 stores six polynomials, including velocity independently of position.
pub(super) fn eval_type3<const VELOCITY: bool, const ACCEL: bool>(
    word: impl Fn(usize) -> f64,
    n: usize,
    x: f64,
    radius: f64,
) -> (State, [f64; 3]) {
    let mut terms = [0.0; MAX_COEFFICIENTS];
    let mut derivatives = [0.0; MAX_COEFFICIENTS];
    terms[0] = 1.0;
    terms[1] = x;
    derivatives[1] = 1.0;
    for i in 2..n {
        terms[i] = (2.0 * x) * terms[i - 1] - terms[i - 2];
        if ACCEL {
            derivatives[i] =
                2.0 * terms[i - 1] + (2.0 * x) * derivatives[i - 1] - derivatives[i - 2];
        }
    }
    let mut state = State::default();
    let mut acceleration = [0.0; 3];
    for axis in 0..3 {
        let mut dv = 0.0;
        for i in 0..n {
            let p = word(2 + axis * n + i);
            state.position_km[axis] += p * terms[i];
            if VELOCITY {
                let v = word(2 + (axis + 3) * n + i);
                state.velocity_km_s[axis] += v * terms[i];
                if ACCEL {
                    dv += v * derivatives[i];
                }
            }
        }
        if ACCEL {
            acceleration[axis] = dv / radius;
        }
    }
    (state, acceleration)
}

#[derive(Clone, Copy)]
pub(super) struct Type20Grid {
    distance_scale: f64,
    time_scale: f64,
    origin: JulianDate,
    interval: f64,
}

impl Type20Grid {
    pub(super) fn new(
        distance_scale: f64,
        time_scale: f64,
        jd: f64,
        fraction: f64,
        days: f64,
    ) -> Result<Self, Error> {
        let invalid = Error::InvalidSpk("invalid Type 20 scales or grid");
        let interval = days * DAY;
        if ![distance_scale, time_scale, interval]
            .into_iter()
            .all(|v| v.is_finite() && v > 0.0)
            || !jd.is_finite()
            || jd.fract() != 0.0
            || !fraction.is_finite()
        {
            return Err(invalid);
        }
        // Normalize INITJD and INITFR separately; their sum as a single JD
        // can move every record boundary by tens of microseconds.
        let days_in_fraction = fraction.floor();
        let origin =
            JulianDate::from_parts((jd + days_in_fraction) as i64, fraction - days_in_fraction)
                .map_err(|_| invalid)?;
        Ok(Self {
            distance_scale,
            time_scale,
            origin,
            interval,
        })
    }

    fn offset(self, index: f64, et: Epoch) -> Result<f64, Error> {
        let reference = self
            .origin
            .add_seconds(index * self.interval)
            .map_err(|_| Error::InvalidSpk("invalid Type 20 record epoch"))?;
        Ok(et.seconds_since(Epoch::from_split_jd(reference)))
    }

    pub(super) fn record_index(self, count: u64, et: Epoch) -> Result<u64, Error> {
        let mut index = ((self.offset(0.0, et)? / self.interval) as u64).min(count - 1);
        while index > 0 && self.offset(index as f64, et)? < 0.0 {
            index -= 1;
        }
        while index + 1 < count && self.offset((index + 1) as f64, et)? >= 0.0 {
            index += 1;
        }
        Ok(index)
    }
}

/// Type 20 integrates the velocity polynomials from each record's midpoint.
pub(super) fn eval_type20<const VELOCITY: bool, const ACCEL: bool>(
    word: impl Fn(usize) -> f64,
    words: usize,
    grid: Type20Grid,
    record: u64,
    et: Epoch,
) -> Result<(State, [f64; 3]), Error> {
    let n = words / 3 - 1;
    let radius = 0.5 * grid.interval;
    let x = grid.offset(record as f64 + 0.5, et)? / radius;
    if !x.is_finite() || x.abs() > 1.0 + RECORD_TOLERANCE {
        return Err(Error::InvalidSpk(
            "epoch does not lie in the selected Type 20 record",
        ));
    }
    let mut terms = [0.0; MAX_COEFFICIENTS + 1];
    let mut at_zero = [0.0; MAX_COEFFICIENTS + 1];
    let mut derivatives = [0.0; MAX_COEFFICIENTS];
    let mut integrals = [0.0; MAX_COEFFICIENTS];
    terms[0] = 1.0;
    terms[1] = x;
    at_zero[0] = 1.0;
    derivatives[1] = 1.0;
    integrals[0] = x;
    integrals[1] = 0.5 * x * x;
    for i in 2..=n {
        terms[i] = (2.0 * x) * terms[i - 1] - terms[i - 2];
        at_zero[i] = -at_zero[i - 2];
    }
    for i in 2..n {
        let high = 2.0 * (i + 1) as f64;
        let low = 2.0 * (i - 1) as f64;
        integrals[i] = (terms[i + 1] / high - terms[i - 1] / low)
            - (at_zero[i + 1] / high - at_zero[i - 1] / low);
        if ACCEL {
            derivatives[i] =
                2.0 * terms[i - 1] + (2.0 * x) * derivatives[i - 1] - derivatives[i - 2];
        }
    }
    let velocity_scale = grid.distance_scale / grid.time_scale;
    let mut state = State::default();
    let mut acceleration = [0.0; 3];
    for axis in 0..3 {
        // NAIF puts the integration constant after *each* axis' coefficients.
        let start = axis * (n + 1);
        let mut v = 0.0;
        let mut a = 0.0;
        let mut p = 0.0;
        for i in 0..n {
            let c = word(start + i);
            if VELOCITY {
                v += c * terms[i];
            }
            p += c * integrals[i];
            if ACCEL {
                a += c * derivatives[i];
            }
        }
        state.position_km[axis] =
            word(start + n) * grid.distance_scale + radius * velocity_scale * p;
        if VELOCITY {
            state.velocity_km_s[axis] = v * velocity_scale;
        }
        if ACCEL {
            acceleration[axis] = a * velocity_scale / radius;
        }
    }
    Ok((state, acceleration))
}

/// Type 21: same MDA recurrence and summation order as Taiyin/SPICELIB.
pub(super) fn eval_type21<const VELOCITY: bool>(
    word: impl Fn(usize) -> f64,
    maxdim: usize,
    et: Epoch,
) -> Result<State, Error> {
    let invalid = || Error::InvalidSpk("invalid Type 21 difference line");
    let delta = et.seconds_from(word(0));
    if !delta.is_finite() {
        return Err(invalid());
    }
    let order =
        super::whole(word(4 * maxdim + 7), 2, (maxdim + 1) as u64).ok_or_else(invalid)? as usize;
    let mut kq = [0; 3];
    for (axis, k) in kq.iter_mut().enumerate() {
        *k = super::whole(word(4 * maxdim + 8 + axis), 1, maxdim as u64).ok_or_else(invalid)?
            as usize;
        if *k >= order {
            return Err(invalid());
        }
    }
    let mut fc = [0.0; TYPE21_TERMS + 2];
    let mut wc = [0.0; TYPE21_TERMS + 2];
    let mut w = [0.0; TYPE21_TERMS + 3];
    fc[0] = 1.0;
    let mut tp = delta;
    for j in 1..=order - 2 {
        let g = word(j);
        if !g.is_finite() || g == 0.0 {
            return Err(invalid());
        }
        fc[j] = tp / g;
        wc[j - 1] = delta / g;
        tp = delta + g;
    }
    for j in 1..=order {
        w[j - 1] = 1.0 / j as f64;
    }
    let mut jx = 0;
    let mut ks = order - 1;
    while ks >= 2 {
        jx += 1;
        for j in 1..=jx {
            w[j + ks - 1] = fc[j] * w[j + ks - 2] - wc[j - 1] * w[j + ks - 1];
        }
        ks -= 1;
    }
    let sum = |axis, ks, w: &[f64]| {
        let base = maxdim + 7 + axis * maxdim;
        let mut value = 0.0;
        for j in (1..=kq[axis]).rev() {
            value += word(base + j - 1) * w[j + ks - 1];
        }
        value
    };
    let mut state = State::default();
    for axis in 0..3 {
        let p = word(maxdim + 1 + 2 * axis);
        let v = word(maxdim + 2 + 2 * axis);
        state.position_km[axis] = p + delta * (v + delta * sum(axis, ks, &w));
    }
    if VELOCITY {
        for j in 1..=jx {
            w[j + ks - 1] = fc[j] * w[j + ks - 2] - wc[j - 1] * w[j + ks - 1];
        }
        for axis in 0..3 {
            state.velocity_km_s[axis] = word(maxdim + 2 + 2 * axis) + delta * sum(axis, ks - 1, &w);
        }
    }
    Ok(state)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn type3_acceleration_is_the_derivative_of_the_stored_velocity() {
        let record = [
            0.0, 5.0, 100.0, 10.0, 0.0, 0.0, 0.0, 0.0, 13.0, 20.0, 0.0, 0.0, 0.0, 0.0,
        ];
        let (state, accel) = eval_type3::<true, true>(|i| record[i], 2, 0.5, 5.0);
        assert_eq!(state.position_km, [105.0, 0.0, 0.0]);
        assert_eq!(state.velocity_km_s, [23.0, 0.0, 0.0]);
        assert_eq!(accel, [4.0, 0.0, 0.0]);
        assert_eq!(
            state,
            eval_type3::<true, false>(|i| record[i], 2, 0.5, 5.0).0
        );
        let position = eval_type3::<false, false>(|i| record[i], 2, 0.5, 5.0).0;
        assert_eq!(position.position_km, state.position_km);
        assert_eq!(position.velocity_km_s, [0.0; 3]);
    }

    #[test]
    fn type20_acceleration_differentiates_velocity_with_the_record_scales() {
        let grid = Type20Grid::new(1000.0, DAY, 2451545.0, -0.25, 1.0).unwrap();
        let record = [
            1.0, 2.0, 3.0, 100.0, -2.0, -3.0, 4.0, 20.0, 0.5, 0.0, 0.0, 300.0,
        ];
        let epoch = Epoch::from_seconds(0.5 * DAY);
        let (state, accel) = eval_type20::<true, true>(|i| record[i], 12, grid, 0, epoch).unwrap();
        assert_eq!(state.position_km[0], 99_750.0);
        assert_eq!(state.velocity_km_s[0], 0.5 * 1000.0 / DAY);
        for (a, expected) in accel.into_iter().zip([8.0, 5.0, 0.0]) {
            assert_eq!(a, expected * (1000.0 / DAY) / (0.5 * DAY));
        }
        assert_eq!(
            state,
            eval_type20::<true, false>(|i| record[i], 12, grid, 0, epoch)
                .unwrap()
                .0
        );
        let position = eval_type20::<false, false>(|i| record[i], 12, grid, 0, epoch)
            .unwrap()
            .0;
        assert_eq!(position.position_km, state.position_km);
        assert_eq!(position.velocity_km_s, [0.0; 3]);
    }
}
