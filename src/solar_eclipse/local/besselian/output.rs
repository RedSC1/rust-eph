//! Public, position-only Besselian elements and their offline polynomial fit.

use super::{
    degrees, elements, fit, normalize_degrees, shift_days, signed_degree_delta, FAILURE, FIELDS,
};
use crate::solar_eclipse::local::seed_pair;
use crate::{EclipseModels, Ephemeris, Error, JulianDate};

pub(super) const MAX_DEGREE: usize = 7;
const COEFFICIENTS: usize = MAX_DEGREE + 1;
const MAX_SAMPLES: usize = 4096;

/// Circular-limb Besselian elements. Distances use WGS84 equatorial Earth
/// radii. Angles are degrees; `mu_deg` is in `[0, 360)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarBesselianElements {
    /// Hours relative to the fit center, or zero for an instantaneous query.
    pub t_hours: f64,
    pub x: f64,
    pub y: f64,
    pub zeta: f64,
    pub d_deg: f64,
    pub mu_deg: f64,
    pub l1: f64,
    /// Central shadow radius on the fundamental plane: positive for umbra,
    /// negative for antumbra. The radius at Earth's surface can differ.
    pub l2: f64,
    pub f1_deg: f64,
    pub f2_deg: f64,
    pub tan_f1: f64,
    pub tan_f2: f64,
    /// Distance of the shadow axis from the geocenter, `hypot(x, y)`.
    pub gamma: f64,
}

impl SolarBesselianElements {
    fn from_fields(
        t_hours: f64,
        [x, y, d_deg, mu_deg, l1, l2, zeta]: [f64; FIELDS],
        [tan_f1, tan_f2]: [f64; 2],
    ) -> Self {
        Self {
            t_hours,
            x,
            y,
            zeta,
            d_deg,
            mu_deg,
            l1,
            l2,
            f1_deg: degrees(tan_f1.atan()),
            f2_deg: degrees(tan_f2.atan()),
            tan_f1,
            tan_f2,
            gamma: x.hypot(y),
        }
    }

    fn fields(self) -> [f64; FIELDS] {
        [
            self.x,
            self.y,
            self.d_deg,
            self.mu_deg,
            self.l1,
            self.l2,
            self.zeta,
        ]
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarBesselianFitOptions {
    /// Full fit span centered on the supplied TT epoch.
    pub span_hours: f64,
    pub sample_step_hours: f64,
    /// Supported degrees: 1 through 7.
    pub degree: usize,
}

impl Default for SolarBesselianFitOptions {
    fn default() -> Self {
        Self {
            span_hours: 12.0,
            sample_step_hours: 1.0,
            degree: 4,
        }
    }
}

/// Coefficients in ascending powers of hours from `center_tt`. The angle
/// `mu_deg` is fitted on the continuous (unwrapped) branch. Entries above the
/// fit degree are zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarBesselianCoefficients {
    pub x: [f64; COEFFICIENTS],
    pub y: [f64; COEFFICIENTS],
    pub zeta: [f64; COEFFICIENTS],
    pub d_deg: [f64; COEFFICIENTS],
    pub mu_deg: [f64; COEFFICIENTS],
    pub l1: [f64; COEFFICIENTS],
    pub l2: [f64; COEFFICIENTS],
}

impl SolarBesselianCoefficients {
    fn fields(&self) -> [&[f64; COEFFICIENTS]; FIELDS] {
        [
            &self.x,
            &self.y,
            &self.d_deg,
            &self.mu_deg,
            &self.l1,
            &self.l2,
            &self.zeta,
        ]
    }
}

/// Maximum absolute residual on the fitting grid, not an off-grid bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolarBesselianResiduals {
    pub x: f64,
    pub y: f64,
    pub zeta: f64,
    pub d_deg: f64,
    pub mu_deg: f64,
    pub l1: f64,
    pub l2: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SolarBesselianPolynomial {
    center_tt: JulianDate,
    options: SolarBesselianFitOptions,
    center: SolarBesselianElements,
    coefficients: SolarBesselianCoefficients,
    max_residual: SolarBesselianResiduals,
}

impl SolarBesselianPolynomial {
    pub fn center_tt(&self) -> JulianDate {
        self.center_tt
    }
    pub fn options(&self) -> SolarBesselianFitOptions {
        self.options
    }
    /// Exact elements evaluated at the fit center, not the intercepts.
    pub fn center(&self) -> SolarBesselianElements {
        self.center
    }
    pub fn coefficients(&self) -> &SolarBesselianCoefficients {
        &self.coefficients
    }
    pub fn max_residual(&self) -> SolarBesselianResiduals {
        self.max_residual
    }

    /// Evaluate at hours from `center_tt` without consulting the ephemeris.
    /// Values outside the fitted span are extrapolations of the polynomial;
    /// use an instantaneous query there if actual elements are required.
    pub fn evaluate(&self, t_hours: f64) -> Result<SolarBesselianElements, Error> {
        let [tan_f1, tan_f2] = [self.center.tan_f1, self.center.tan_f2];
        let fields = evaluate_fields(&self.coefficients, self.options.degree, t_hours)?;
        let elements = SolarBesselianElements::from_fields(t_hours, fields, [tan_f1, tan_f2]);
        if !elements.gamma.is_finite() {
            return Err(FAILURE);
        }
        Ok(elements)
    }
}

fn evaluate_fields(
    coefficients: &SolarBesselianCoefficients,
    degree: usize,
    t: f64,
) -> Result<[f64; FIELDS], Error> {
    if !t.is_finite() {
        return Err(Error::InvalidEpoch);
    }
    let mut fields = coefficients.fields().map(|p| {
        p[..=degree]
            .iter()
            .rev()
            .fold(0.0, |value, coefficient| value * t + coefficient)
    });
    if fields.iter().any(|v| !v.is_finite()) {
        return Err(FAILURE);
    }
    fields[3] = normalize_degrees(fields[3]);
    Ok(fields)
}

fn offsets(options: SolarBesselianFitOptions) -> Result<Vec<f64>, Error> {
    let SolarBesselianFitOptions {
        span_hours,
        sample_step_hours: step,
        degree,
    } = options;
    let invalid = Error::InvalidSolarBesselianFit;
    if !span_hours.is_finite()
        || !step.is_finite()
        || span_hours <= 0.0
        || step <= 0.0
        || !(1..=MAX_DEGREE).contains(&degree)
        || span_hours / step >= MAX_SAMPLES as f64
    {
        return Err(invalid);
    }
    let half = span_hours * 0.5;
    let mut offsets = Vec::new();
    let mut t = -half;
    while t <= half + step * 1e-9 {
        if offsets.len() == MAX_SAMPLES {
            return Err(invalid);
        }
        offsets.push(if t.abs() < 1e-12 { 0.0 } else { t });
        let next = t + step;
        if next <= t {
            return Err(invalid);
        }
        t = next;
    }
    if !offsets.contains(&0.0) {
        if offsets.len() == MAX_SAMPLES {
            return Err(invalid);
        }
        offsets.push(0.0);
    }
    if offsets.len() <= degree {
        return Err(invalid);
    }
    Ok(offsets)
}

impl Ephemeris {
    /// Instantaneous geocentric Besselian elements. TT is used for the rays;
    /// the historical ΔT model supplies UT1 for Earth's rotation.
    pub fn solar_besselian_elements_tt(
        &mut self,
        tt: JulianDate,
    ) -> Result<SolarBesselianElements, Error> {
        self.solar_besselian_elements_at(self.tt_to_ut1(tt)?, tt)
    }

    /// Instantaneous elements with explicit UT1 and TT at the same epoch.
    /// Useful when the caller has measured or predicted EOP data.
    pub fn solar_besselian_elements_at(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
    ) -> Result<SolarBesselianElements, Error> {
        self.solar_besselian_elements_at_with_models(ut1, tt, EclipseModels::default())
    }

    /// Instantaneous circular-cone elements with the selected optics and radius.
    /// TLL1 is directional and affects evaluated contours, not these elements.
    pub fn solar_besselian_elements_at_with_models(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarBesselianElements, Error> {
        let gast = self.greenwich_apparent_sidereal_time(ut1, tt);
        let (fields, cone) = elements(
            seed_pair(self, tt, models.corrections)?,
            gast,
            models.moon_radius.km(),
        )?;
        Ok(SolarBesselianElements::from_fields(0.0, fields, cone))
    }

    /// As [`Self::solar_besselian_elements_at_with_models`], deriving UT1 from TT.
    pub fn solar_besselian_elements_tt_with_models(
        &mut self,
        tt: JulianDate,
        models: EclipseModels<'_>,
    ) -> Result<SolarBesselianElements, Error> {
        self.solar_besselian_elements_at_with_models(self.tt_to_ut1(tt)?, tt, models)
    }

    /// Fit Taiyin's power polynomials around a TT epoch; at most 4096 samples.
    /// Each sampled position uses the loaded ephemeris with no source fallback.
    /// This does not search for an eclipse or alter the path/contacts solver.
    pub fn solar_besselian_polynomial_tt(
        &mut self,
        center_tt: JulianDate,
        options: SolarBesselianFitOptions,
    ) -> Result<SolarBesselianPolynomial, Error> {
        self.solar_besselian_polynomial_tt_with_models(center_tt, options, EclipseModels::default())
    }

    /// Fit the circular-cone elements using explicit optics and lunar radius.
    pub fn solar_besselian_polynomial_tt_with_models(
        &mut self,
        center_tt: JulianDate,
        options: SolarBesselianFitOptions,
        models: EclipseModels<'_>,
    ) -> Result<SolarBesselianPolynomial, Error> {
        let xs = offsets(options)?;
        let mut points: Vec<[f64; FIELDS]> = Vec::with_capacity(xs.len());
        let mut center = None;
        for &hours in &xs {
            let mut sample = self.solar_besselian_elements_tt_with_models(
                shift_days(center_tt, hours / 24.0)?,
                models,
            )?;
            sample.t_hours = hours;
            if hours == 0.0 {
                center = Some(sample);
            }
            let mut fields = sample.fields();
            if let Some(last) = points.last() {
                fields[3] = last[3] + signed_degree_delta(fields[3] - last[3]);
            }
            points.push(fields);
        }
        let [x, y, d_deg, mu_deg, l1, l2, zeta] = fit_all(&xs, &points, options.degree)?;
        let coefficients = SolarBesselianCoefficients {
            x,
            y,
            zeta,
            d_deg,
            mu_deg,
            l1,
            l2,
        };
        let mut residual = [0.0_f64; FIELDS];
        for (&hours, point) in xs.iter().zip(points) {
            let fitted = evaluate_fields(&coefficients, options.degree, hours)?;
            for i in 0..FIELDS {
                let delta = fitted[i] - point[i];
                let delta = if i == 3 {
                    signed_degree_delta(delta)
                } else {
                    delta
                };
                residual[i] = residual[i].max(delta.abs());
            }
        }
        let [x, y, d_deg, mu_deg, l1, l2, zeta] = residual;
        Ok(SolarBesselianPolynomial {
            center_tt,
            options,
            center: center.ok_or(FAILURE)?,
            coefficients,
            max_residual: SolarBesselianResiduals {
                x,
                y,
                zeta,
                d_deg,
                mu_deg,
                l1,
                l2,
            },
        })
    }
}

fn fit_all(
    xs: &[f64],
    points: &[[f64; FIELDS]],
    degree: usize,
) -> Result<[[f64; COEFFICIENTS]; FIELDS], Error> {
    let mut coefficients = [[0.0; COEFFICIENTS]; FIELDS];
    for (field, out) in coefficients.iter_mut().enumerate() {
        *out = fit(xs, |i| points[i][field], degree)?;
    }
    Ok(coefficients)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn configured_grid_keeps_the_center_and_rejects_invalid_dimensions() {
        let default = SolarBesselianFitOptions::default();
        assert_eq!(
            offsets(default).unwrap(),
            (-6..=6).map(f64::from).collect::<Vec<_>>()
        );
        let off_grid = SolarBesselianFitOptions {
            span_hours: 10.25,
            sample_step_hours: 0.5,
            degree: 7,
        };
        let xs = offsets(off_grid).unwrap();
        assert_eq!(
            (xs.len(), xs[0], xs[xs.len() - 2], xs[xs.len() - 1]),
            (22, -5.125, 4.875, 0.0)
        );
        for invalid in [
            SolarBesselianFitOptions {
                span_hours: f64::INFINITY,
                ..default
            },
            SolarBesselianFitOptions {
                span_hours: 0.25,
                degree: 7,
                ..default
            },
            SolarBesselianFitOptions {
                sample_step_hours: 0.0,
                ..default
            },
            SolarBesselianFitOptions {
                sample_step_hours: 1e-9,
                ..default
            },
            SolarBesselianFitOptions {
                degree: 8,
                ..default
            },
        ] {
            assert!(matches!(
                offsets(invalid),
                Err(Error::InvalidSolarBesselianFit)
            ));
        }
    }
}
