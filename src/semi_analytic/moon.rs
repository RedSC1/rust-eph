//! Taiyin's folded DE441-calibrated runtime Moon fit. This is not the
//! original ELP/MPP02 tables or their reference evaluator.

#[path = "moon_coefficients.rs"]
mod data;

use super::{j2000_days, j2000_ecliptic_to_icrf, lbr_to_cartesian, polynomial, rotate, Jet};
use crate::apparent::AU_KM;
use crate::JulianDate;

pub(super) const LONG_SCALE_DAYS: f64 = data::SCALE_DAYS;

pub(super) fn icrf<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    let x = Jet::new(
        j2000_days(tdb) / data::SCALE_DAYS,
        data::SCALE_DAYS.recip(),
        0.0,
    );
    let mut powers = [Jet::constant(1.0); 7];
    for i in 1..powers.len() {
        powers[i] = powers[i - 1] * x;
    }
    let mut arguments = [None; data::ARGUMENTS.len()];
    let mut coordinates = [Jet::default(); 3];
    for &[offset, count, axis, degree] in &data::GROUPS {
        let mut subtotal = Jet::default();
        for &(sine_amplitude, cosine_amplitude, argument) in &data::TERMS[offset..offset + count] {
            let index = usize::from(argument);
            let (sine, cosine) = *arguments[index]
                .get_or_insert_with(|| (polynomial(&data::ARGUMENTS[index], x) * x).sin_cos());
            subtotal = subtotal + (sine * sine_amplitude + cosine * cosine_amplitude);
        }
        coordinates[axis] = coordinates[axis] + powers[degree] * subtotal;
    }
    let [l, b, r] = coordinates;
    let mean = &data::MEAN_LONGITUDE;
    let l = l
        + super::linear_longitude(tdb, data::SCALE_DAYS, mean[1])
        + (Jet::constant(mean[0]) + powers[2] * polynomial(&mean[2..], x));
    let [nx, ny, nz] = lbr_to_cartesian(l, b, r / AU_KM);
    let centuries = x * 80.0;
    let p = polynomial(&data::PRECESSION_P, centuries) * centuries;
    let q = polynomial(&data::PRECESSION_Q, centuries) * centuries;
    let one = Jet::constant(1.0);
    let r = (one - p * p - q * q).sqrt() * 2.0;
    rotate(
        j2000_ecliptic_to_icrf(),
        [
            nx * (one - p * p * 2.0) + ny * (p * q * 2.0) + nz * (p * r),
            nx * (p * q * 2.0) + ny * (one - q * q * 2.0) - nz * (q * r),
            -nx * (p * r) + ny * (q * r) + nz * (one - p * p * 2.0 - q * q * 2.0),
        ],
    )
}
