//! Sidereal rotation of the selected precession and nutation frames.
//! Ported from Taiyin's earth_orientation.cpp (Apache-2.0); see NOTICE.md.

use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

use crate::frame_data::NUTATION_TERMS;
use crate::frames::{dot, equator_at, mean_equator, EquatorOfDate, Vector, ARCSEC, CENTURY_DAYS};
use crate::{iers, JulianDate, NutationModel, PrecessionModel};

const YEAR: f64 = 365.25;
const MEAN_TILE: f64 = 8.0 * YEAR;
const MEAN_PANEL: f64 = 96.0 * YEAR;

/// Numerical state only; the two selected models live independently on Ephemeris.
#[derive(Default)]
pub(crate) struct OriginCache {
    tile: Option<Tile>,
    at_j2000: Option<(PrecessionModel, NutationModel, f64)>,
}

struct Tile {
    model: PrecessionModel,
    start: f64,
    start_value: f64,
    correction: [f64; 4],
}

fn signed(angle: f64) -> f64 {
    let a = angle % TAU;
    if a.abs() >= PI {
        a - TAU.copysign(a)
    } else {
        a
    }
}

fn gmst06_offset(t: f64) -> f64 {
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let t5 = t4 * t;
    (0.014506 + 4612.156534 * t + 1.3915817 * t2
        - 0.00000044 * t3
        - 0.000029956 * t4
        - 0.0000000368 * t5)
        * ARCSEC
}

fn standard_mean_eo(p: PrecessionModel, t: f64, tt: JulianDate) -> Option<f64> {
    match p {
        PrecessionModel::Iau2006 => Some(-gmst06_offset(t)),
        PrecessionModel::Iau2000 => Some(-iers::gmst00_offset(t)),
        PrecessionModel::Iau1976 => Some(signed(
            iers::era(tt) - iers::gmst82_same_epoch(t, tt.parts().1),
        )),
        _ => None,
    }
}

pub(crate) fn mean_equation_of_origins(
    cache: &mut OriginCache,
    p: PrecessionModel,
    tt: JulianDate,
) -> f64 {
    let days = crate::frames::j2000_days(tt);
    standard_mean_eo(p, days / CENTURY_DAYS, tt).unwrap_or_else(|| {
        iers::equation_of_origins(mean_equator(days, p).0, mean_locator(cache, p, days))
    })
}

fn anchor(model: PrecessionModel) -> f64 {
    let j2000 = JulianDate::from_parts(2_451_545, 0.0).expect("valid J2000");
    if let Some(eo) = standard_mean_eo(model, 0.0, j2000) {
        return eo - iers::equation_of_origins(mean_equator(0.0, model).0, 0.0);
    }
    // Use the IAU reference CIO at J2000 only as the integration constant.
    // s06 is not evaluated at later epochs for a nonstandard pole path.
    static REFERENCE: OnceLock<f64> = OnceLock::new();
    *REFERENCE.get_or_init(|| {
        let f = equator_at(0.0, PrecessionModel::Iau2006, NutationModel::Iau2000A);
        iers::cio_locator(0.0, f.equator[2][0], f.equator[2][1])
    })
}

// Eq. 5.8 integrates the signed solid angle of the geodesic polygon.
fn transport(a: Vector, b: Vector) -> f64 {
    -2.0 * (a[0] * b[1] - a[1] * b[0]).atan2(1.0 + a[2] + b[2] + dot(a, b))
}

fn integral(pole: impl Fn(f64) -> Vector, a: f64, b: f64, panel_days: f64) -> f64 {
    let count = ((b - a).abs() / panel_days).ceil() as usize;
    if count == 0 {
        return 0.0;
    }
    let h = (b - a) / count as f64;
    let mut nodes = [[0.0; 3]; 9];
    let (mut sum, mut lost) = (0.0, 0.0);
    nodes[0] = pole(a);
    for panel in 0..count {
        for (j, node) in nodes.iter_mut().enumerate().skip(1) {
            *node = pole(a + h * (panel as f64 + j as f64 / 8.0));
        }
        let mut row = [0.0; 4];
        for (level, acc) in row.iter_mut().enumerate() {
            let stride = 8 >> level;
            for j in (stride..=8).step_by(stride) {
                *acc += transport(nodes[j - stride], nodes[j]);
            }
        }
        // Richardson extrapolation of the second-order geodesic polygon.
        for (order, scale) in [4.0, 16.0, 64.0].into_iter().enumerate() {
            for k in (order + 1..4).rev() {
                row[k] += (row[k] - row[k - 1]) / (scale - 1.0);
            }
        }
        let increment = row[3] - lost;
        let total = sum + increment;
        lost = (total - sum) - increment;
        sum = total;
        nodes[0] = nodes[8];
    }
    sum
}

// Vondrak, Capitaine & Wallace (2011), equation 26 / Table 9.
// Each row: period (Julian centuries), cosine and sine amplitudes (arcsec).
const VONDRAK_S: [[f64; 3]; 14] = [
    [256.75, 861.759585, 17367.906013],
    [402.79, -3534.781660, -206.865955],
    [708.15, -1757.969632, 937.453020],
    [288.92, -379.971514, 794.788562],
    [274.20, 808.400066, 101.350197],
    [537.22, 528.646661, -509.801031],
    [241.45, 566.991239, -302.310637],
    [729.81, -164.251097, -538.092166],
    [483.00, 239.102099, 383.848135],
    [438.22, -239.146933, -373.925805],
    [128.38, -61.768986, -344.946642],
    [1552.00, -279.716974, -85.660616],
    [2022.00, -96.750819, -132.781674],
    [230.44, -57.265608, 38.452480],
];

fn predictor(model: PrecessionModel, days: f64) -> (f64, f64) {
    if model != PrecessionModel::Vondrak2011 {
        return (0.0, 0.0);
    }
    let t = days / CENTURY_DAYS;
    let mut s = t * (-414.3015011 + t * (0.00085448 + t * 365e-9));
    let mut v = -414.3015011 + t * (2.0 * 0.00085448 + t * 3.0 * 365e-9);
    for [period, c, d] in VONDRAK_S {
        let w = TAU / period;
        let arg = w * t;
        let half = (0.5 * arg).sin();
        let (sin, cos) = arg.sin_cos();
        s += -2.0 * c * half * half + d * sin;
        v += w * (-c * sin + d * cos);
    }
    // Zero at J2000 and express the sign in the IERS integral convention.
    (-s * ARCSEC, -v * ARCSEC / CENTURY_DAYS)
}

fn mean_locator(cache: &mut OriginCache, model: PrecessionModel, days: f64) -> f64 {
    let start = (days / MEAN_TILE).floor() * MEAN_TILE;
    if !cache
        .tile
        .as_ref()
        .is_some_and(|v| v.start == start && v.model == model)
    {
        let pole = |d| mean_equator(d, model).0[2];
        let rate = |d: f64| {
            let (a, p, b) = (pole(d - 0.5), pole(d), pole(d + 0.5));
            -(p[0] * (b[1] - a[1]) - p[1] * (b[0] - a[0])) / (1.0 + p[2])
        };
        let (from, at_from) = match &cache.tile {
            Some(tile) if tile.model == model && (start - tile.start).abs() <= start.abs() => {
                (tile.start, tile.start_value)
            }
            _ => (0.0, anchor(model)),
        };
        let start_value = at_from + integral(pole, from, start, MEAN_PANEL);
        let end = start + MEAN_TILE;
        let end_value = start_value + integral(pole, start, end, MEAN_PANEL);
        let (a, da) = predictor(model, start);
        let (b, db) = predictor(model, end);
        cache.tile = Some(Tile {
            model,
            start,
            start_value,
            correction: [
                start_value - a,
                end_value - b,
                MEAN_TILE * (rate(start) - da),
                MEAN_TILE * (rate(end) - db),
            ],
        });
    }
    let [y0, y1, d0, d1] = cache
        .tile
        .as_ref()
        .expect("initialized mean CIO tile")
        .correction;
    let f = (days - start) / MEAN_TILE;
    let g = 1.0 - f;
    predictor(model, days).0
        + g * g * ((1.0 + 2.0 * f) * y0 + f * d0)
        + f * f * ((3.0 - 2.0 * f) * y1 - g * d1)
}

const ARGUMENTS: [f64; 5] = [
    485868.249036,
    1287104.79305,
    335779.526232,
    1072260.70369,
    450160.398036,
];
const FREQUENCIES: [f64; 5] = [
    1717915923.2178,
    129596581.0481,
    1739527262.8478,
    1602961601.2090,
    -6962890.5431,
];
const NUT_UNIT: f64 = 1e-7 * ARCSEC;

fn phase(m: &[i32], values: [f64; 5]) -> f64 {
    m.iter().zip(values).map(|(&k, v)| f64::from(k) * v).sum()
}

fn averaged_area(t: f64, eps: f64) -> f64 {
    static COEFFS: OnceLock<[f64; 3]> = OnceLock::new();
    let [a, b, c] = *COEFFS.get_or_init(|| {
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
        for q in NUTATION_TERMS {
            let [ps, pst, pc, ec, ect, es] = <[i32; 6]>::try_from(&q[5..]).unwrap().map(f64::from);
            let w = 0.5 * phase(&q[..5], FREQUENCIES) * ARCSEC * NUT_UNIT * NUT_UNIT;
            a += w * (ps * ec - pc * es);
            b += w * (ps * ect + pst * ec) / 2.0;
            c += w * pst * ect / 3.0;
        }
        [a, b, c]
    });
    eps.sin() * t * (a + t * (b + t * c))
}

fn periodic_area(
    model: PrecessionModel,
    n: NutationModel,
    days: f64,
    frame: &EquatorOfDate,
) -> f64 {
    let t = days / CENTURY_DAYS;
    let a = mean_equator(days - 0.5, model).0[2];
    let b = mean_equator(days + 0.5, model).0[2];
    let v = std::array::from_fn(|i| (b[i] - a[i]) * CENTURY_DAYS);
    let (vx, vy) = (dot(v, frame.mean[0]), dot(v, frame.mean[1]));
    let fa = if n == NutationModel::Iau2000A {
        iers::delaunay_args(t)
    } else {
        std::array::from_fn(|i| ((ARGUMENTS[i] + t * FREQUENCIES[i]) % 1_296_000.0) * ARCSEC)
    };
    let sineps = frame.mean_eps.sin();
    let mut area = 0.0;
    for q in NUTATION_TERMS.iter().take(12) {
        let [ps, pst, pc, ec, ect, es] = <[i32; 6]>::try_from(&q[5..]).unwrap().map(f64::from);
        let w = phase(&q[..5], FREQUENCIES) * ARCSEC;
        let (s, c) = phase(&q[..5], fa).sin_cos();
        let x = -(ps + t * pst) * c + pc * s;
        let y = (ec + t * ect) * s - es * c;
        area += (vx * y - vy * sineps * x) * (NUT_UNIT / w);
    }
    area
}

fn mixed_locator(
    cache: &mut OriginCache,
    p: PrecessionModel,
    n: NutationModel,
    days: f64,
    frame: &EquatorOfDate,
) -> f64 {
    let at0 = match cache.at_j2000 {
        Some((q, m, offset)) if p == q && n == m => offset,
        _ => {
            let base = equator_at(0.0, p, n);
            let offset = periodic_area(p, n, 0.0, &base) + transport(base.mean[2], base.equator[2]);
            cache.at_j2000 = Some((p, n, offset));
            offset
        }
    };
    // Preserve the actual instantaneous nutation pole. Only the small
    // path-dependent periodic and secular contributions to s are approximated.
    mean_locator(cache, p, days)
        + (transport(frame.mean[2], frame.equator[2]) + periodic_area(p, n, days, frame) - at0
            + averaged_area(days / CENTURY_DAYS, frame.mean_eps))
}

pub(crate) fn equation_of_origins(
    cache: &mut OriginCache,
    tt: JulianDate,
    days: f64,
    p: PrecessionModel,
    n: NutationModel,
    frame: &EquatorOfDate,
) -> f64 {
    use NutationModel::{Iau1980, Iau2000A, Iau2000B};
    use PrecessionModel::{Iau1976, Iau2000, Iau2006};
    let t = days / CENTURY_DAYS;
    match (p, n) {
        (Iau2006, Iau2000A) => {
            let [x, y, _] = frame.equator[2];
            iers::equation_of_origins(frame.equator, iers::cio_locator(t, x, y))
        }
        (Iau2000, Iau2000A | Iau2000B) => {
            -iers::gmst00_offset(t)
                - (frame.dpsi * frame.mean_eps.cos() + iers::complementary_terms_00(t))
        }
        (Iau1976, Iau1980) => {
            // The legacy one-date gst94 is recovered by passing the same
            // date for TT and UT1. With split scales the origin stays on TT.
            standard_mean_eo(p, t, tt).unwrap() - iers::equation_equinoxes_94(t, frame.dpsi)
        }
        _ => iers::equation_of_origins(frame.equator, mixed_locator(cache, p, n, days, frame)),
    }
}

// These tests cover the estimated locator independently of the angle
// construction. The full reference samples the actual moving nutation pole.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::{j2000_days, multiply, rz};
    use std::io::Write;
    use std::process::{Command, Stdio};

    const PRECESSIONS: [PrecessionModel; 5] = [
        PrecessionModel::Vondrak2011,
        PrecessionModel::Iau2006,
        PrecessionModel::Iau1976,
        PrecessionModel::Newcomb1895,
        PrecessionModel::Iau2000,
    ];
    const NUTATIONS: [NutationModel; 3] = [
        NutationModel::Iau2000B,
        NutationModel::Iau2000A,
        NutationModel::Iau1980,
    ];

    fn epoch(days: f64) -> JulianDate {
        let day = days.floor();
        JulianDate::from_parts(2_451_545 + day as i64, days - day).unwrap()
    }

    fn eval(
        cache: &mut OriginCache,
        p: PrecessionModel,
        n: NutationModel,
        tt: JulianDate,
        ut: JulianDate,
    ) -> (f64, EquatorOfDate) {
        let days = j2000_days(tt);
        let frame = equator_at(days, p, n);
        let eo = equation_of_origins(cache, tt, days, p, n, &frame);
        ((iers::era(ut) - eo).rem_euclid(TAU), frame)
    }

    #[test]
    fn published_erfa_sidereal_time_fixtures() {
        // ERFA's t_erfa_c standard GST cases at MJD 53736.
        let d = JulianDate::from_parts(2_453_736, 0.5).unwrap();
        let mut cache = OriginCache::default();
        for (p, n, expected) in [
            (
                PrecessionModel::Iau1976,
                NutationModel::Iau1980,
                1.754_166_136_020_645_2,
            ),
            (
                PrecessionModel::Iau2000,
                NutationModel::Iau2000A,
                1.754_166_138_018_281_4,
            ),
            (
                PrecessionModel::Iau2000,
                NutationModel::Iau2000B,
                1.754_166_136_510_680_6,
            ),
            (
                PrecessionModel::Iau2006,
                NutationModel::Iau2000A,
                1.754_166_137_675_019_2,
            ),
        ] {
            let (actual, _) = eval(&mut cache, p, n, d, d);
            assert!(
                signed(actual - expected).abs() < 1e-12,
                "{p:?}/{n:?}: {actual} vs {expected}"
            );
        }
    }

    #[test]
    fn long_term_mean_locator_and_tile_boundaries() {
        let p = PrecessionModel::Vondrak2011;
        let mut cache = OriginCache::default();
        for y in [
            0.0, 2.3, -5000.0, 8000.0, -200_000.0, -199_997.6, 199_997.6, 200_000.0,
        ] {
            let days = y * YEAR;
            let exact = anchor(p) + integral(|d| mean_equator(d, p).0[2], 0.0, days, 6.0 * YEAR);
            let fast = mean_locator(&mut cache, p, days);
            assert!(
                (fast - exact).abs() / ARCSEC < 1e-5,
                "{y}: {fast} vs {exact}"
            );
        }
        // Query both sides and come back with a different cache history.
        for boundary in [-4.0 * MEAN_TILE, 0.0, 4.0 * MEAN_TILE] {
            let a = mean_locator(&mut cache, p, boundary - 1e-7);
            let b = mean_locator(&mut cache, p, boundary + 1e-7);
            assert!((a - b).abs() < 5e-14);
            let fresh = mean_locator(&mut OriginCache::default(), p, boundary + 1e-7);
            assert!((fresh - b).abs() < 5e-14);
        }
    }

    #[test]
    fn exact_circular_pole_integral() {
        let r: f64 = 0.13;
        let z = (1.0 - r * r).sqrt();
        let omega = 0.002;
        let f = |d: f64| {
            let (s, c) = (omega * d).sin_cos();
            [r * c, r * s, z]
        };
        for years in [-150.0, 1.0, 100.0] {
            let days = years * YEAR;
            let expected = -(1.0 - z) * omega * days;
            assert!((integral(f, 0.0, days, 4.0) - expected).abs() < 2e-10);
        }
    }

    fn compare_true_locator(deep: bool) {
        let mut cache = OriginCache::default();
        for n in NUTATIONS {
            let years = if !deep && n == NutationModel::Iau2000A {
                // Keep the default debug test quick; the full nutation
                // reference is much costlier than 00B or 1980.
                2.27
            } else if !deep {
                24.27
            } else if n == NutationModel::Iau2000A {
                250.27
            } else {
                2000.27
            };
            let p = PrecessionModel::Vondrak2011;
            let mut max: f64 = 0.0;
            for y in [-years, years] {
                let days = y * YEAR;
                let frame = equator_at(days, p, n);
                let fast = mixed_locator(&mut cache, p, n, days, &frame);
                let reference =
                    anchor(p) + integral(|d| equator_at(d, p, n).equator[2], 0.0, days, 2.0);
                assert!(fast.is_finite() && reference.is_finite(), "{p:?}/{n:?} {y}");
                max = max.max(signed(fast - reference).abs() / ARCSEC);
            }
            println!("Vondrak/{n:?} ±{years:.2} y max locator delta: {max:.9} arcsec");
            assert!(max < if deep { 0.002 } else { 0.0001 });
        }
    }

    #[test]
    fn mixed_locator_against_actual_pole() {
        compare_true_locator(false);
    }

    #[test]
    #[ignore = "long reference integration; run in release mode"]
    fn deep_mixed_locator_against_actual_pole() {
        compare_true_locator(true);
    }

    #[test]
    #[ignore = "requires the separate ERFA and Taiyin earth-orientation oracle"]
    fn external_earth_orientation_oracle() {
        let mut child = Command::new(
            std::env::var_os("LUNA_EARTH_ORIENTATION_ORACLE").expect("set oracle path"),
        )
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
        let samples: Vec<_> = [
            0.0, 0.19, 24.3, -499.73, 500.91, -4999.3, 8024.51, -34_000.17, 20_000.43,
        ]
        .into_iter()
        .flat_map(|y| {
            let tt = epoch(y * YEAR);
            [(tt, tt), (tt, tt.add_seconds(-69.1).unwrap())]
        })
        .collect();
        {
            let mut input = child.stdin.take().unwrap();
            for &(tt, ut) in &samples {
                let ((d, f), (u, v)) = (tt.parts(), ut.parts());
                writeln!(input, "{d} {f:.17e} {u} {v:.17e}").unwrap();
            }
        }
        let run = child.wait_with_output().unwrap();
        assert!(run.status.success());
        let stdout = std::str::from_utf8(&run.stdout).unwrap();
        let mut rows = stdout.lines();
        let mut caches: [OriginCache; 15] = std::array::from_fn(|_| OriginCache::default());
        let (mut std_error, mut mixed_error, mut matrix_error, mut closure_error) =
            (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
        for (tt, ut) in samples {
            for (i, p) in PRECESSIONS.into_iter().enumerate() {
                for (j, n) in NUTATIONS.into_iter().enumerate() {
                    let reference: Vec<f64> = rows
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|v| v.parse().unwrap())
                        .collect();
                    let (gast, f) = eval(&mut caches[i * 3 + j], p, n, tt, ut);
                    assert!(gast.is_finite() && f.equator.iter().flatten().all(|x| x.is_finite()));
                    let d = signed(gast - reference[1]).abs() / ARCSEC;
                    if reference[0] == 1.0 {
                        std_error = std_error.max(d);
                    } else {
                        mixed_error = mixed_error.max(d);
                    }
                    for (&a, &b) in f.equator.iter().flatten().zip(&reference[2..11]) {
                        matrix_error = matrix_error.max((a - b).abs());
                    }
                    let cio: [[f64; 3]; 3] =
                        std::array::from_fn(|i| std::array::from_fn(|j| reference[11 + i * 3 + j]));
                    let erfa_route = multiply(rz(iers::era(ut)), cio);
                    let rust_route = multiply(rz(gast), f.equator);
                    for (&a, &b) in erfa_route.iter().flatten().zip(rust_route.iter().flatten()) {
                        closure_error = closure_error.max((a - b).abs());
                    }
                }
            }
        }
        assert!(rows.next().is_none());
        println!("max arcsec: ERFA std={std_error:.9e}, Taiyin mixed={mixed_error:.9e}; PN elements={matrix_error:.9e}, CIO/equinox closure vs Taiyin={closure_error:.9e}");
        assert!(std_error < 1e-5 && mixed_error < 1e-5);
        // At the remote split-date limits, ~1e-5 arcsec of angle arithmetic
        // also gives ~5e-11 in the terrestrial matrix. The pole itself is
        // checked separately, at a tighter matrix-only tolerance.
        assert!(matrix_error < 1e-11 && closure_error < 1e-10);
    }
}
