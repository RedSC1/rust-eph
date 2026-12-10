//! IAU 2006/2000A Earth orientation, adapted from ERFA (NumFOCUS Foundation).
//! See ERFA-LICENSE. The sidereal time path is ERA - EO, not GMST + EE.

use std::f64::consts::TAU;

use crate::frame_data::NUTATION_TERMS;
use crate::frames::{multiply, rx, ry, rz, Matrix};
use crate::iers_data::{CIO_PERIODIC, CIO_POLY, LUNI_SOLAR_TAIL, PLANETARY};
use crate::sidereal_terms::{EECT00, NUT80};
use crate::JulianDate;

const ARCSEC: f64 = 4.848_136_811_095_36e-6;

fn delaunay(t: f64, constant: f64, c: [f64; 4]) -> f64 {
    let angle = constant + t * (c[0] + t * (c[1] + t * (c[2] + t * c[3])));
    (angle % 1_296_000.0) * ARCSEC
}

fn arguments(t: f64) -> [f64; 8] {
    [
        delaunay(
            t,
            485868.249036,
            [1717915923.2178, 31.8792, 0.051635, -0.00024470],
        ),
        delaunay(
            t,
            1287104.793048,
            [129596581.0481, -0.5532, 0.000136, -0.00001149],
        ),
        delaunay(
            t,
            335779.526232,
            [1739527262.8478, -12.7512, -0.001037, 0.00000417],
        ),
        delaunay(
            t,
            1072260.703692,
            [1602961601.2090, -6.3706, 0.006593, -0.00003169],
        ),
        delaunay(
            t,
            450160.398036,
            [-6962890.5431, 7.4722, 0.007702, -0.00005939],
        ),
        (3.176146697 + 1021.3285546211 * t) % TAU, // Venus
        (1.753470314 + 628.3075849991 * t) % TAU,  // Earth
        (0.024381750 + 0.00000538691 * t) * t,     // General precession
    ]
}

pub(crate) fn delaunay_args(t: f64) -> [f64; 5] {
    let [l, lp, f, d, om, ..] = arguments(t);
    [l, lp, f, d, om]
}

fn phase<T: Copy + Into<f64>>(multipliers: &[T], args: &[f64]) -> f64 {
    multipliers
        .iter()
        .zip(args)
        .map(|(&n, &a)| n.into() * a)
        .sum()
}

/// Full MHB2000 luni-solar and planetary nutation.
pub(crate) fn nutation_00a(t: f64) -> (f64, f64) {
    let [l, _, f, _, om, venus, earth, pa] = arguments(t);
    // MHB2000 uses slightly different arguments for some parts of the series.
    let lunar = [
        l,
        delaunay(
            t,
            1287104.79305,
            [129596581.0481, -0.5532, 0.000136, -0.00001149],
        ),
        f,
        delaunay(
            t,
            1072260.70369,
            [1602961601.2090, -6.3706, 0.006593, -0.00003169],
        ),
        om,
    ];
    let planetary = [
        (2.35555598 + 8328.6914269554 * t) % TAU,
        (1.627905234 + 8433.466158131 * t) % TAU,
        (5.198466741 + 7771.3771468121 * t) % TAU,
        (2.18243920 - 33.757045 * t) % TAU,
        (4.402608842 + 2608.7903141574 * t) % TAU,
        venus,
        earth,
        (6.203480913 + 334.0612426700 * t) % TAU,
        (0.599546497 + 52.9690962641 * t) % TAU,
        (0.874016757 + 21.3299104960 * t) % TAU,
        (5.481293872 + 7.4781598567 * t) % TAU,
        (5.321159000 + 3.8127774000 * t) % TAU,
        pa,
    ];

    let (mut ls_p, mut ls_e) = (0.0, 0.0);
    // The 77 rows shared with 2000B are the largest terms; retain ERFA's
    // small-to-large summation order for the complete series.
    for row in NUTATION_TERMS.iter().chain(LUNI_SOLAR_TAIL.iter()).rev() {
        let (s, c) = (phase(&row[..5], &lunar) % TAU).sin_cos();
        ls_p += (row[5] as f64 + row[6] as f64 * t) * s + row[7] as f64 * c;
        ls_e += (row[8] as f64 + row[9] as f64 * t) * c + row[10] as f64 * s;
    }
    let (mut pl_p, mut pl_e) = (0.0, 0.0);
    for row in PLANETARY.iter().rev() {
        let (s, c) = (phase(&row[..13], &planetary) % TAU).sin_cos();
        pl_p += f64::from(row[13]) * s + f64::from(row[14]) * c;
        pl_e += f64::from(row[15]) * s + f64::from(row[16]) * c;
    }
    let to_rad = ARCSEC / 1e7;
    (ls_p * to_rad + pl_p * to_rad, ls_e * to_rad + pl_e * to_rad)
}

/// IAU 2000A nutation with the IAU 2006 (P03) adjustment.
pub(crate) fn nutation_06a(t: f64) -> (f64, f64) {
    let (dp, de) = nutation_00a(t);
    let fj2 = -2.7774e-6 * t;
    (dp + dp * (0.4697e-6 + fj2), de + de * fj2)
}

pub(crate) fn cio_locator(t: f64, x: f64, y: f64) -> f64 {
    let fa = arguments(t);
    let mut w = CIO_POLY;
    for (power, group) in CIO_PERIODIC.iter().enumerate() {
        for (factors, sin_coeff, cos_coeff) in group.iter().rev() {
            let (s, c) = phase(factors, &fa).sin_cos();
            w[power] += sin_coeff * s + cos_coeff * c;
        }
    }
    w.into_iter()
        .rev()
        .fold(0.0, |acc, coefficient| coefficient + t * acc)
        * ARCSEC
        - x * y / 2.0
}

/// Equation of the origins from a frame-consistent CIO locator (ERFA eors).
pub(crate) fn equation_of_origins(rnpb: Matrix, locator: f64) -> f64 {
    let [x, y, z] = rnpb[2];
    let ax = x / (1.0 + z);
    let v = [1.0 - ax * x, -ax * y, -x];
    let projected = |row: [f64; 3]| row[0] * v[0] + row[1] * v[1] + row[2] * v[2];
    locator - projected(rnpb[1]).atan2(projected(rnpb[0]))
}

/// IAU 2000 Earth-rotation angle. Keep the daily fraction separate from the
/// slowly accumulating part to avoid losing precision in whole rotations.
pub(crate) fn era(ut1: JulianDate) -> f64 {
    let (day, fraction) = ut1.parts();
    let day = day as f64;
    let since_j2000 = if day < fraction {
        day + (fraction - 2_451_545.0)
    } else {
        fraction + (day - 2_451_545.0)
    };
    (TAU * (fraction + 0.7790572732640 + 0.00273781191135448 * since_j2000)).rem_euclid(TAU)
}

pub(crate) fn obl80(t: f64) -> f64 {
    (84381.448 + (-46.8150 + (-0.00059 + 0.001813 * t) * t) * t) * ARCSEC
}

/// Frame bias and precession for the IAU 2000 convention (ERFA bp00/pr00).
pub(crate) fn bias_precession_00(t: f64) -> (Matrix, f64) {
    let eps_j2000 = 84381.448 * ARCSEC;
    let deps_pr = (-0.02524 * ARCSEC) * t;
    let psi = (5038.7784 + (-1.07259 - 0.001147 * t) * t) * t * ARCSEC + (-0.29965 * ARCSEC) * t;
    let omega = eps_j2000 + ((0.05127 - 0.007726 * t) * t) * t * ARCSEC + deps_pr;
    let chi = (10.5526 + (-2.38064 - 0.001125 * t) * t) * t * ARCSEC;
    let bias = multiply(
        rx(0.0068192 * ARCSEC),
        multiply(
            ry((-0.041775 * ARCSEC) * eps_j2000.sin()),
            rz(-0.0146 * ARCSEC),
        ),
    );
    let p = multiply(
        rz(chi),
        multiply(rx(-omega), multiply(rz(-psi), rx(eps_j2000))),
    );
    (multiply(p, bias), obl80(t) + deps_pr)
}

fn nut80_arg(t: f64, a: [f64; 4], turns: f64) -> f64 {
    let w = ((a[0] + (a[1] + (a[2] + a[3] * t) * t) * t) * ARCSEC + (turns * t % 1.0) * TAU) % TAU;
    if w.abs() >= std::f64::consts::PI {
        w - TAU.copysign(w)
    } else {
        w
    }
}

fn nut80_node(t: f64) -> f64 {
    nut80_arg(t, [450160.280, -482890.539, 7.455, 0.008], -5.0)
}

pub(crate) fn nutation_80(t: f64) -> (f64, f64) {
    let fa = [
        nut80_arg(t, [485866.733, 715922.633, 31.310, 0.064], 1325.0),
        nut80_arg(t, [1287099.804, 1292581.224, -0.577, -0.012], 99.0),
        nut80_arg(t, [335778.877, 295263.137, -13.257, 0.011], 1342.0),
        nut80_arg(t, [1072261.307, 1105601.328, -6.891, 0.019], 1236.0),
        nut80_node(t),
    ];
    let (mut dp, mut de) = (0.0, 0.0);
    for (m, [p, pt, e, et]) in NUT80.iter().rev() {
        let arg = phase(m, &fa);
        let (p, e) = (p + pt * t, e + et * t);
        if p != 0.0 {
            dp += p * arg.sin();
        }
        if e != 0.0 {
            de += e * arg.cos();
        }
    }
    let unit = ARCSEC / 10_000.0;
    (dp * unit, de * unit)
}

pub(crate) fn equation_equinoxes_94(t: f64, dpsi: f64) -> f64 {
    let om = nut80_node(t);
    dpsi * obl80(t).cos() + ARCSEC * (0.00264 * om.sin() + 0.000063 * (om + om).sin())
}

pub(crate) fn complementary_terms_00(t: f64) -> f64 {
    let fa = arguments(t);
    let mut s0 = 0.0;
    for (k, s, c) in EECT00.iter().rev() {
        let (sin, cos) = phase(k, &fa).sin_cos();
        s0 += s * sin + c * cos;
    }
    (s0 + (-0.87e-6 * fa[4].sin()) * t) * ARCSEC
}

pub(crate) fn gmst82_same_epoch(t: f64, fraction: f64) -> f64 {
    let a = 24110.54841 - 43_200.0;
    ((TAU / 86_400.0)
        * ((a + (8640184.812866 + (0.093104 - 6.2e-6 * t) * t) * t) + 86_400.0 * fraction))
        .rem_euclid(TAU)
}

pub(crate) fn gmst00_offset(t: f64) -> f64 {
    (0.014506 + (4612.15739966 + (1.39667721 + (-0.00009344 + 0.00001882 * t) * t) * t) * t)
        * ARCSEC
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nut06a_and_era00_match_erfa_fixtures() {
        let (dp, de) = nutation_06a((2_453_736.5 - 2_451_545.0) / 36_525.0);
        assert!((dp - (-9.630_912_025_821_214e-6)).abs() < 1e-15);
        assert!((de - 4.063_238_496_887_236e-5).abs() < 1e-15);
        let jd = JulianDate::from_parts(2_454_388, 0.5).unwrap();
        assert!((era(jd) - 0.402_283_724_002_815_8).abs() < 1e-12);
    }
}
