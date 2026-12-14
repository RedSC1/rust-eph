use std::f64::consts::{PI, TAU};

use crate::earth_orientation::{self, OriginCache};
use crate::frame_data::{
    ECLIPTIC_TERMS, EQUATOR_TERMS, NUTATION_TERMS, POLY_P, POLY_Q, POLY_X, POLY_Y,
};
use crate::{iers, JulianDate};

pub(crate) const ARCSEC: f64 = (PI / 180.0) / 3600.0;
pub(crate) const CENTURY_DAYS: f64 = 36_525.0;
pub(crate) type Vector = [f64; 3];
pub(crate) type Matrix = [[f64; 3]; 3];
const IDENTITY: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const ZERO: Matrix = [[0.0; 3]; 3];

/// Orientation of the axes of an apparent place.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ApparentFrame {
    /// Fixed ICRF axes (no precession or nutation).
    Icrf,
    /// True equator and equinox at the reception TT epoch.
    TrueEquatorOfDate,
    /// Ecliptic of date, with longitude measured from the true equinox.
    TrueEclipticOfDate,
    /// Selected precession model's mean equator and equinox at J2000 TT.
    J2000MeanEquator,
    /// Selected precession model's mean ecliptic and equinox at J2000 TT.
    J2000Ecliptic,
    /// Mean equator and equinox at reception TT, without nutation.
    MeanEquatorOfDate,
    /// Mean ecliptic and equinox at reception TT, without nutation.
    MeanEclipticOfDate,
    /// Celestial intermediate pole and CIO at reception TT. The output
    /// orientation is model-based; it does not apply observed dX/dY.
    Cirs,
}

impl ApparentFrame {
    fn mean_epoch(self, tt: JulianDate) -> Option<JulianDate> {
        match self {
            Self::J2000MeanEquator | Self::J2000Ecliptic => {
                JulianDate::from_parts(2_451_545, 0.0).ok()
            }
            Self::MeanEquatorOfDate | Self::MeanEclipticOfDate => Some(tt),
            _ => None,
        }
    }

    fn orient_mean(self, equator: Matrix, eps: f64) -> Matrix {
        if matches!(self, Self::J2000Ecliptic | Self::MeanEclipticOfDate) {
            multiply(rx(eps), equator)
        } else {
            equator
        }
    }

    fn is_fixed(self) -> bool {
        matches!(
            self,
            Self::Icrf | Self::J2000MeanEquator | Self::J2000Ecliptic
        )
    }
}

/// Selects the mean equator, mean equinox, and mean obliquity of date.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum PrecessionModel {
    #[default]
    Vondrak2011,
    Iau2006,
    Iau1976,
    Newcomb1895,
    /// IAU 2000 bias and mean precession.
    Iau2000,
}

/// Selects the nutation series applied in the chosen precession frame.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum NutationModel {
    #[default]
    Iau2000B,
    /// The full IAU 2000A series. Uses the P03 adjustments with IAU 2006 only.
    Iau2000A,
    /// IAU 1980 nutation (the legacy IAU 1976 convention's standard pairing).
    Iau1980,
}

pub(crate) struct EquatorOfDate {
    pub(crate) mean: Matrix,
    pub(crate) equator: Matrix,
    pub(crate) mean_eps: f64,
    pub(crate) true_eps: f64,
    pub(crate) dpsi: f64,
}

pub(crate) struct OfDateRotations {
    pub(crate) tt: JulianDate,
    pub(crate) longitude_nutation_rad: f64,
    precession: PrecessionModel,
    equator: Matrix,
    ecliptic: Matrix,
    ecliptic_derivatives: Option<(Matrix, Matrix)>,
    true_eps: f64,
    equation_of_origins: f64,
}

impl OfDateRotations {
    #[cfg(test)]
    pub(crate) fn at(tt: JulianDate, precession: PrecessionModel, nutation: NutationModel) -> Self {
        Self::at_cached(tt, precession, nutation, &mut OriginCache::default())
    }

    pub(crate) fn at_cached(
        tt: JulianDate,
        precession: PrecessionModel,
        nutation: NutationModel,
        cache: &mut OriginCache,
    ) -> Self {
        let days = j2000_days(tt);
        let f = equator_at(days, precession, nutation);
        let equation_of_origins =
            earth_orientation::equation_of_origins(cache, tt, days, precession, nutation, &f);
        Self {
            tt,
            longitude_nutation_rad: f.dpsi,
            precession,
            equator: f.equator,
            ecliptic: multiply(rx(f.true_eps), f.equator),
            ecliptic_derivatives: None,
            true_eps: f.true_eps,
            equation_of_origins,
        }
    }

    pub(crate) fn rotation_matrix(&self, frame: ApparentFrame) -> Matrix {
        match frame {
            ApparentFrame::Icrf => IDENTITY,
            ApparentFrame::TrueEquatorOfDate => self.equator,
            ApparentFrame::TrueEclipticOfDate => self.ecliptic,
            ApparentFrame::Cirs => self.cirs_matrix(),
            ApparentFrame::J2000MeanEquator | ApparentFrame::J2000Ecliptic => {
                let (equator, eps) = mean_equator(0.0, self.precession);
                frame.orient_mean(equator, eps)
            }
            ApparentFrame::MeanEquatorOfDate | ApparentFrame::MeanEclipticOfDate => {
                let (equator, eps) = mean_equator(j2000_days(self.tt), self.precession);
                frame.orient_mean(equator, eps)
            }
        }
    }

    pub(crate) fn rotate(&self, frame: ApparentFrame, direction: Vector) -> Vector {
        if frame == ApparentFrame::Icrf {
            return direction;
        }
        self.rotation_matrix(frame).map(|row| dot(row, direction))
    }

    pub(crate) fn true_equator_to_icrf(&self, direction: Vector) -> Vector {
        std::array::from_fn(|i| {
            dot(
                [self.equator[0][i], self.equator[1][i], self.equator[2][i]],
                direction,
            )
        })
    }

    pub(crate) fn house_angles(&self, ut1: JulianDate) -> (f64, f64) {
        (
            (iers::era(ut1) - self.equation_of_origins).rem_euclid(TAU),
            self.true_eps,
        )
    }

    pub(crate) fn cirs_matrix(&self) -> Matrix {
        multiply(rz(-self.equation_of_origins), self.equator)
    }
}

impl crate::Ephemeris {
    /// The currently selected precession model.
    pub fn precession_model(&self) -> PrecessionModel {
        self.precession_model
    }

    /// Changes precession without changing the selected nutation or ephemeris.
    pub fn set_precession_model(&mut self, model: PrecessionModel) {
        if self.precession_model != model {
            self.precession_model = model;
            self.of_date_cache = None;
            self.mean_frame_cache = None;
        }
    }

    /// The currently selected nutation model.
    pub fn nutation_model(&self) -> NutationModel {
        self.nutation_model
    }

    /// Changes nutation without changing the selected precession or ephemeris.
    pub fn set_nutation_model(&mut self, model: NutationModel) {
        if self.nutation_model != model {
            self.nutation_model = model;
            self.of_date_cache = None;
        }
    }

    /// Greenwich apparent sidereal angle (radians), with explicitly supplied UT1 and TT.
    /// This uses the selected precession and nutation and does not estimate TT or UT1.
    pub fn greenwich_apparent_sidereal_time(&mut self, ut1: JulianDate, tt: JulianDate) -> f64 {
        self.of_date_rotations(tt).house_angles(ut1).0
    }

    /// Row-major ICRF-to-output-frame rotation at reception TT. This only
    /// rotates axes: it does not apply light time, aberration or deflection,
    /// and does not need loaded planetary ephemeris data.
    pub fn apparent_frame_matrix_tt(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> [[f64; 3]; 3] {
        if frame == ApparentFrame::Icrf {
            return IDENTITY;
        }
        if let Some(epoch) = frame.mean_epoch(tt) {
            // Mean frames do not evaluate nutation or integrate the CIO.
            if let Some((cached, equator, eps)) = self.mean_frame_cache {
                if cached == epoch {
                    return frame.orient_mean(equator, eps);
                }
            }
            let (equator, eps) = mean_equator(j2000_days(epoch), self.precession_model);
            self.mean_frame_cache = Some((epoch, equator, eps));
            return frame.orient_mean(equator, eps);
        }
        self.of_date_rotations(tt).rotation_matrix(frame)
    }

    pub(crate) fn rotate_apparent_direction(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
        p: Vector,
    ) -> Vector {
        if frame == ApparentFrame::Icrf {
            p
        } else {
            self.apparent_frame_matrix_tt(tt, frame)
                .map(|row| dot(row, p))
        }
    }

    pub(crate) fn apparent_frame_rotation_with_rate(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<(Matrix, Matrix), crate::Error> {
        let (matrix, rate, _) =
            self.apparent_frame_rotation_with_derivatives::<false>(tt, frame)?;
        Ok((matrix, rate))
    }

    pub(crate) fn apparent_frame_rotation_with_derivatives<const ACCEL: bool>(
        &mut self,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Result<(Matrix, Matrix, Matrix), crate::Error> {
        if frame.is_fixed() {
            return Ok((self.apparent_frame_matrix_tt(tt, frame), ZERO, ZERO));
        }
        if frame == ApparentFrame::TrueEclipticOfDate {
            return self.true_ecliptic_rotation_with_derivatives(tt);
        }
        // Same matrix-only central derivative as Taiyin, in units per day.
        const STEP: f64 = 0.001;
        let before = self.apparent_frame_matrix_tt(tt.add_seconds(-STEP * 86_400.0)?, frame);
        let after = self.apparent_frame_matrix_tt(tt.add_seconds(STEP * 86_400.0)?, frame);
        let matrix = self.apparent_frame_matrix_tt(tt, frame);
        let rate = std::array::from_fn(|i| {
            std::array::from_fn(|j| (after[i][j] - before[i][j]) * (0.5 / STEP))
        });
        let acceleration = if ACCEL {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    ((after[i][j] - 2.0 * matrix[i][j]) + before[i][j]) * (1.0 / (STEP * STEP))
                })
            })
        } else {
            ZERO
        };
        Ok((matrix, rate, acceleration))
    }

    pub(crate) fn of_date_rotations(&mut self, tt: JulianDate) -> &OfDateRotations {
        self.cached_of_date_rotations(tt)
    }

    fn cached_of_date_rotations(&mut self, tt: JulianDate) -> &mut OfDateRotations {
        if self
            .of_date_cache
            .as_ref()
            .is_some_and(|cache| cache.tt != tt)
        {
            self.of_date_cache = None;
        }
        self.of_date_cache.get_or_insert_with(|| {
            OfDateRotations::at_cached(
                tt,
                self.precession_model,
                self.nutation_model,
                &mut self.origin_cache,
            )
        })
    }

    pub(crate) fn true_ecliptic_rotation_with_derivatives(
        &mut self,
        tt: JulianDate,
    ) -> Result<(Matrix, Matrix, Matrix), crate::Error> {
        let p = self.precession_model;
        let n = self.nutation_model;
        let rotations = self.cached_of_date_rotations(tt);
        if let Some((rate, acceleration)) = rotations.ecliptic_derivatives {
            return Ok((rotations.ecliptic, rate, acceleration));
        }
        // Taiyin differences only the output matrix at TT ±0.001 day.
        // No off-epoch ephemeris state or Earth rotation angle is needed.
        const STEP_DAYS: f64 = 1.0e-3;
        let matrix = |epoch| {
            let f = equator_at(j2000_days(epoch), p, n);
            multiply(rx(f.true_eps), f.equator)
        };
        let before = matrix(tt.add_seconds(-STEP_DAYS * 86_400.0)?);
        let after = matrix(tt.add_seconds(STEP_DAYS * 86_400.0)?);
        let rate = std::array::from_fn(|i| {
            std::array::from_fn(|j| (after[i][j] - before[i][j]) * (0.5 / STEP_DAYS))
        });
        let acceleration = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                ((after[i][j] - 2.0 * rotations.ecliptic[i][j]) + before[i][j])
                    * (1.0 / (STEP_DAYS * STEP_DAYS))
            })
        });
        rotations.ecliptic_derivatives = Some((rate, acceleration));
        Ok((rotations.ecliptic, rate, acceleration))
    }
}

pub(crate) fn j2000_days(date: JulianDate) -> f64 {
    let (day, fraction) = date.parts();
    (day - 2_451_545) as f64 + fraction
}

fn fukushima_williams_angles(t: f64) -> [f64; 4] {
    fn evaluate(coef: [f64; 6], t: f64) -> f64 {
        coef.into_iter().rev().fold(0.0, |sum, c| c + t * sum) * ARCSEC
    }
    let gamma = evaluate(
        [
            -0.052928,
            10.556378,
            0.4932044,
            -0.00031238,
            -0.000002788,
            0.0000000260,
        ],
        t,
    );
    let phi = evaluate(
        [
            84381.412819,
            -46.811016,
            0.0511268,
            0.00053289,
            -0.000000440,
            -0.0000000176,
        ],
        t,
    );
    let psi = evaluate(
        [
            -0.041775,
            5038.481484,
            1.5584175,
            -0.00018522,
            -0.000026452,
            -0.0000000148,
        ],
        t,
    );
    let eps = evaluate(
        [
            84381.406,
            -46.836769,
            -0.0001831,
            0.00200340,
            -0.000000576,
            -0.0000000434,
        ],
        t,
    );
    [gamma, phi, psi, eps]
}

fn fw_matrix(gamma: f64, phi: f64, psi: f64, eps: f64) -> Matrix {
    multiply(rx(-eps), multiply(rz(-psi), multiply(rx(phi), rz(gamma))))
}

pub(crate) fn equator_at(days: f64, p: PrecessionModel, n: NutationModel) -> EquatorOfDate {
    let t = days / CENTURY_DAYS;
    let (dpsi, deps) = match n {
        NutationModel::Iau2000B => nutation_2000b(t),
        NutationModel::Iau2000A if p == PrecessionModel::Iau2006 => iers::nutation_06a(t),
        NutationModel::Iau2000A => iers::nutation_00a(t),
        NutationModel::Iau1980 => iers::nutation_80(t),
    };
    let (mean, mean_eps) = mean_equator(days, p);
    let true_eps = mean_eps + deps;
    let nutation = multiply(rx(-true_eps), multiply(rz(-dpsi), rx(mean_eps)));
    EquatorOfDate {
        mean,
        equator: multiply(nutation, mean),
        mean_eps,
        true_eps,
        dpsi,
    }
}

/// Rows of the ICRF to mean ecliptic-of-date rotation.
pub(crate) fn mean_ecliptic(tt: JulianDate, model: PrecessionModel) -> Matrix {
    let (equator, eps) = mean_equator(j2000_days(tt), model);
    multiply(rx(eps), equator)
}

pub(crate) fn mean_equator(days: f64, model: PrecessionModel) -> (Matrix, f64) {
    let t = days / CENTURY_DAYS;
    match model {
        PrecessionModel::Vondrak2011 => vondrak_precession(t),
        PrecessionModel::Iau1976 => iau1976_precession(t),
        PrecessionModel::Newcomb1895 => newcomb1895_precession(days),
        PrecessionModel::Iau2000 => iers::bias_precession_00(t),
        PrecessionModel::Iau2006 => {
            let [gamma, phi, psi, eps] = fukushima_williams_angles(t);
            (fw_matrix(gamma, phi, psi, eps), eps)
        }
    }
}

fn precession_zeta_z_theta(zeta: f64, z: f64, theta: f64) -> Matrix {
    multiply(
        rz(-z * ARCSEC),
        multiply(ry(theta * ARCSEC), rz(-zeta * ARCSEC)),
    )
}

fn iau1976_precession(t: f64) -> (Matrix, f64) {
    let zeta = ((0.017998 * t + 0.30188) * t + 2306.2181) * t;
    let z = ((0.018203 * t + 1.09468) * t + 2306.2181) * t;
    let theta = ((-0.041833 * t - 0.42665) * t + 2004.3109) * t;
    let eps = (((0.001813 * t - 0.00059) * t - 46.8150) * t + 84381.448) * ARCSEC;
    (precession_zeta_z_theta(zeta, z, theta), eps)
}

fn newcomb1895_precession(j2000_days: f64) -> (Matrix, f64) {
    // Taiyin's Kinoshita (1975) form and nominal B1850 JD 2396758.0.
    const TROPICAL_MILLENNIUM: f64 = 365242.198782;
    const J2000_MINUS_B1850: f64 = 54_787.0;
    let t0 = J2000_MINUS_B1850 / TROPICAL_MILLENNIUM;
    let t = j2000_days / TROPICAL_MILLENNIUM;
    let (t2, t3) = (t * t, t * t * t);
    let z1 = 23035.5548 + 139.720 * t0 + 0.069 * t0 * t0;
    let zeta = z1 * t + (30.242 - 0.269 * t0) * t2 + 17.996 * t3;
    let z = z1 * t + (109.478 - 0.387 * t0) * t2 + 18.324 * t3;
    let theta =
        (20051.125 - 85.294 * t0 - 0.365 * t0 * t0) * t + (-42.647 - 0.365 * t0) * t2 - 41.802 * t3;
    let tn = (j2000_days + J2000_MINUS_B1850) / CENTURY_DAYS;
    let eps = (0.0017 * tn * tn * tn - 0.0085 * tn * tn - 46.837 * tn + 84451.68) * ARCSEC;
    (precession_zeta_z_theta(zeta, z, theta), eps)
}

pub(crate) fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn multiply(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| dot(a[i], [b[0][j], b[1][j], b[2][j]])))
}

// Coordinate rotations, matching the Taiyin/SOFA sign convention.
pub(crate) fn rx(angle: f64) -> Matrix {
    let (s, c) = angle.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
}

pub(crate) fn ry(angle: f64) -> Matrix {
    let (s, c) = angle.sin_cos();
    [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]
}

pub(crate) fn rz(angle: f64) -> Matrix {
    let (s, c) = angle.sin_cos();
    [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]
}

fn polynomial(coeff: [f64; 4], t: f64) -> f64 {
    let mut sum = 0.0;
    let mut power = 1.0;
    for c in coeff {
        sum += c * power;
        power *= t;
    }
    sum
}

fn pole_parameters(t: f64, first: [f64; 4], second: [f64; 4], rows: &[[f64; 5]]) -> [f64; 2] {
    let (mut a, mut b) = (0.0, 0.0);
    for &[period, ca, cb, sa, sb] in rows {
        let (s, c) = (TAU * t / period).sin_cos();
        a += c * ca + s * sa;
        b += c * cb + s * sb;
    }
    [
        (a + polynomial(first, t)) * ARCSEC,
        (b + polynomial(second, t)) * ARCSEC,
    ]
}

fn vondrak_precession(t: f64) -> (Matrix, f64) {
    let [p, q] = pole_parameters(t, POLY_P, POLY_Q, &ECLIPTIC_TERMS);
    let [x, y] = pole_parameters(t, POLY_X, POLY_Y, &EQUATOR_TERMS);
    let (sin_eps0, cos_eps0) = (84381.406 * ARCSEC).sin_cos();
    let ez = (1.0 - p * p - q * q).max(0.0).sqrt();
    let ecliptic = [
        p,
        -q * cos_eps0 - ez * sin_eps0,
        -q * sin_eps0 + ez * cos_eps0,
    ];
    let equator = [x, y, (1.0 - x * x - y * y).max(0.0).sqrt()];
    let intersection = cross(equator, ecliptic);
    let inv_norm = dot(intersection, intersection).sqrt().recip();
    let equinox = intersection.map(|component| component * inv_norm);
    let precession = [equinox, cross(equator, equinox), equator];
    let bias = multiply(
        multiply(rx(0.0068192 * ARCSEC), ry(-0.016617 * ARCSEC)),
        rz(-0.0146 * ARCSEC),
    );
    (
        multiply(precession, bias),
        dot(equator, ecliptic).clamp(-1.0, 1.0).acos(),
    )
}

fn nutation_2000b(t: f64) -> (f64, f64) {
    let fa = [
        485868.249036 + t * 1717915923.2178,
        1287104.79305 + t * 129596581.0481,
        335779.526232 + t * 1739527262.8478,
        1072260.70369 + t * 1602961601.2090,
        450160.398036 - t * 6962890.5431,
    ]
    .map(|arcsec| (arcsec % 1_296_000.0) * ARCSEC);
    let (mut dp, mut de) = (0.0, 0.0);
    for &[l, lp, f, d, om, ps, pst, pc, ec, ect, es] in NUTATION_TERMS.iter().rev() {
        let arg = l as f64 * fa[0]
            + lp as f64 * fa[1]
            + f as f64 * fa[2]
            + d as f64 * fa[3]
            + om as f64 * fa[4];
        let (s, c) = arg.sin_cos();
        dp += (ps as f64 + pst as f64 * t) * s + pc as f64 * c;
        de += (ec as f64 + ect as f64 * t) * c + es as f64 * s;
    }
    (
        (-0.000135 + dp * 1e-7) * ARCSEC,
        (0.000388 + de * 1e-7) * ARCSEC,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotations_are_right_handed_and_share_the_true_equinox() {
        for day in [-3_099_000, 2_451_545, 5_373_000, 7_990_000] {
            let frames = OfDateRotations::at(
                JulianDate::from_parts(day, 0.2).unwrap(),
                PrecessionModel::default(),
                NutationModel::default(),
            );
            for m in [frames.equator, frames.ecliptic] {
                for (i, a) in m.iter().enumerate() {
                    for (j, b) in m.iter().enumerate() {
                        let expected = if i == j { 1.0 } else { 0.0 };
                        assert!((dot(*a, *b) - expected).abs() < 3e-15);
                    }
                }
                assert!((dot(cross(m[0], m[1]), m[2]) - 1.0).abs() < 3e-15);
            }
            assert_eq!(frames.equator[0], frames.ecliptic[0]);
        }
    }

    #[test]
    fn nutation_matches_the_iau_2000b_reference_case() {
        let (dpsi, deps) = nutation_2000b((2_453_736.5 - 2_451_545.0) / CENTURY_DAYS);
        assert!((dpsi - (-0.9632552291148363e-5)).abs() < 1e-15);
        assert!((deps - 4.063_197_106_621_16e-5).abs() < 1e-15);
    }

    #[test]
    fn iers_apparent_sidereal_time_matches_gst06a_fixture() {
        // The ERFA fixture deliberately passes the same numeric JD as UT1 and TT.
        let jd = JulianDate::from_parts(2_453_736, 0.5).unwrap();
        let frames = OfDateRotations::at(jd, PrecessionModel::Iau2006, NutationModel::Iau2000A);
        assert!((frames.house_angles(jd).0 - 1.754_166_137_675_019_2).abs() < 1e-12);
        assert!((frames.equator[2][0] - 0.579_130_848_283_529_3e-3).abs() < 1e-13);
        assert!((frames.equator[2][1] - 0.402_058_009_945_402e-4).abs() < 1e-13);
    }

    #[test]
    fn all_precession_and_nutation_pairs_are_selectable_at_the_same_epoch() {
        let ut1 = JulianDate::from_parts(2_460_409, 0.26).unwrap();
        let tt = ut1.add_seconds(69.0).unwrap();
        let mut eph = crate::Ephemeris::from_backend(
            crate::Source::Spk(Vec::new()),
            crate::JplRelease::De441,
        );
        assert_eq!(eph.precession_model(), PrecessionModel::Vondrak2011);
        assert_eq!(eph.nutation_model(), NutationModel::Iau2000B);
        let baseline = eph.greenwich_apparent_sidereal_time(ut1, tt);
        let mut values = Vec::new();
        for precession in [
            PrecessionModel::Vondrak2011,
            PrecessionModel::Iau2006,
            PrecessionModel::Iau1976,
            PrecessionModel::Newcomb1895,
            PrecessionModel::Iau2000,
        ] {
            let previous_precession = eph.precession_model();
            let previous_nutation = eph.nutation_model();
            let previous_gast = eph.greenwich_apparent_sidereal_time(ut1, tt);
            eph.set_precession_model(precession);
            assert_eq!(eph.precession_model(), precession);
            assert_eq!(eph.nutation_model(), previous_nutation);
            if precession != previous_precession {
                assert_ne!(eph.greenwich_apparent_sidereal_time(ut1, tt), previous_gast);
            }
            for nutation in [
                NutationModel::Iau2000B,
                NutationModel::Iau2000A,
                NutationModel::Iau1980,
            ] {
                eph.set_nutation_model(nutation);
                assert_eq!(eph.precession_model(), precession);
                assert_eq!(eph.nutation_model(), nutation);
                let frames = eph.of_date_rotations(tt);
                assert_eq!(frames.equator[0], frames.ecliptic[0]);
                for matrix in [frames.equator, frames.ecliptic] {
                    assert!((dot(cross(matrix[0], matrix[1]), matrix[2]) - 1.0).abs() < 3e-15);
                }
                let gast = eph.greenwich_apparent_sidereal_time(ut1, tt);
                assert!((0.0..TAU).contains(&gast));
                assert!(
                    !values.contains(&gast),
                    "{precession:?}/{nutation:?} reused a different model's GAST"
                );
                values.push(gast);
            }
        }
        eph.set_precession_model(PrecessionModel::default());
        eph.set_nutation_model(NutationModel::default());
        assert_eq!(eph.greenwich_apparent_sidereal_time(ut1, tt), baseline);
    }
}
