//! Interpolate continuous station rays only to propose peaks and roots.

use super::super::angular_separation_deg;
use super::{degrees, norm, offset, width, Sample, Site, FAILURE};
use crate::frames::{dot, Vector};
use crate::lunar_limb::{limb_direction_toward, lunar_limb_view_body_fixed};
use crate::rise_set::SUN_MEAN_RADIUS_KM;
use crate::{ApparentCorrections, ApparentFrame, Ephemeris, Error, JulianDate, LunarLimbModel};

const STEP: f64 = 120.0;
const SIZE: usize = 2 * 183 + 1; // +/-6 hours plus cubic stencil padding.
const SHELL_SIZE: usize = 2 * 48 + 1;
pub(super) const SHELL_STEP: f64 = 480.0;
const RELATIVE_ERROR: f64 = 5e-11;
const SHELL_RELATIVE_ERROR: f64 = 2e-8;

pub(super) fn can_scout(eph: &mut Ephemeris, anchor: JulianDate) -> bool {
    stays_in_source(eph, anchor, ((SIZE - 1) / 2) as f64 * STEP)
}

pub(super) fn can_scout_shells(eph: &mut Ephemeris, anchor: JulianDate) -> bool {
    stays_in_source(eph, anchor, ((SHELL_SIZE - 1) / 2) as f64 * SHELL_STEP)
}

fn stays_in_source(eph: &mut Ephemeris, anchor: JulianDate, half_span: f64) -> bool {
    // SPK descriptors can overlap and are selected independently. Until the
    // predictor can check those transitions, keep them on the full search.
    // Allow for the cubic stencil and the light time of the Sun.
    let guard = half_span + 600.0;
    matches!((offset(anchor, -guard), offset(anchor, guard)),
        (Ok(lo), Ok(hi)) if eph.opm_stencil_safe(lo, hi))
}

#[derive(Clone, Copy)]
struct Rays {
    equatorial: [Vector; 2],
    body: [Vector; 2],
}

impl Rays {
    fn exact(
        eph: &mut Ephemeris,
        site: &Site,
        tt: JulianDate,
        corrections: Option<ApparentCorrections<'_>>,
    ) -> Result<Self, Error> {
        let g = super::super::geometry_with_optics(eph, site, tt, corrections)?;
        let equatorial = [g.moon, g.sun];
        let matrix = eph.lunar_limb_to_body_at(tt, ApparentFrame::TrueEquatorOfDate)?;
        Ok(Self {
            equatorial,
            body: equatorial.map(|v| matrix.map(|row| dot(row, v))),
        })
    }

    fn interpolate(nodes: [Self; 4], f: f64) -> Self {
        let weights = [
            -f * (f - 1.0) * (f - 2.0) / 6.0,
            (f + 1.0) * (f - 1.0) * (f - 2.0) / 2.0,
            -(f + 1.0) * f * (f - 2.0) / 2.0,
            (f + 1.0) * f * (f - 1.0) / 6.0,
        ];
        let mut out = Self {
            equatorial: [[0.; 3]; 2],
            body: [[0.; 3]; 2],
        };
        for (n, w) in nodes.iter().zip(weights) {
            for j in 0..2 {
                for k in 0..3 {
                    out.equatorial[j][k] += w * n.equatorial[j][k];
                    out.body[j][k] += w * n.body[j][k];
                }
            }
        }
        out
    }

    fn agrees_with(self, predicted: Self, relative_error: f64) -> bool {
        self.equatorial
            .into_iter()
            .chain(self.body)
            .zip(predicted.equatorial.into_iter().chain(predicted.body))
            .all(|(exact, predicted)| {
                let delta = std::array::from_fn(|i| exact[i] - predicted[i]);
                dot(delta, delta) <= relative_error * relative_error * dot(exact, exact)
            })
    }

    fn profile(self, tt: JulianDate, limb: &LunarLimbModel) -> Result<Sample, Error> {
        let [moon, sun] = self.body;
        let direction = limb_direction_toward(moon, sun, false)?;
        let view = lunar_limb_view_body_fixed(moon.map(|x| -x), direction)?;
        let [moon, sun] = self.equatorial;
        let distance = norm(moon);
        let sun_distance = norm(sun);
        let separation = angular_separation_deg(sun, moon);
        let sr = degrees(SUN_MEAN_RADIUS_KM.atan2(sun_distance));
        let radius = |view| {
            let km = limb.radius_m(view)? / 1000.0;
            if !km.is_finite() || km <= 0.0 {
                return Err(Error::InvalidLunarLimbView);
            }
            Ok(degrees(km.atan2(distance)))
        };
        let near = radius(view)?;
        let far = radius(crate::LunarLimbView {
            position_angle_deg: view.position_angle_deg + 180.,
            ..view
        })?;
        let upper = degrees((limb.maximum_representable_radius_m() / 1000.0).atan2(distance));
        Ok(Sample {
            time: tt,
            value: [
                (near + sr - separation) / (2.0 * sr),
                near - sr - separation,
                sr - far - separation,
            ],
            upper: upper + sr - separation,
            pa: view.position_angle_deg,
        })
    }
}

pub(super) struct Grid<'a, const N: usize = SIZE> {
    anchor: JulianDate,
    step: f64,
    relative_error: f64,
    nodes: [Option<Rays>; N],
    checked: [bool; N],
    pub(super) corrections: Option<ApparentCorrections<'a>>,
}

pub(super) type ShellGrid<'a> = Grid<'a, SHELL_SIZE>;

impl<'a> Grid<'a, SIZE> {
    pub(super) fn new(anchor: JulianDate, corrections: Option<ApparentCorrections<'a>>) -> Self {
        Self::with_step(anchor, STEP, RELATIVE_ERROR, corrections)
    }
}

impl<'a> Grid<'a, SHELL_SIZE> {
    pub(super) fn for_shells(
        anchor: JulianDate,
        corrections: Option<ApparentCorrections<'a>>,
    ) -> Self {
        Self::with_step(anchor, SHELL_STEP, SHELL_RELATIVE_ERROR, corrections)
    }
}

impl<'a, const N: usize> Grid<'a, N> {
    fn with_step(
        anchor: JulianDate,
        step: f64,
        relative_error: f64,
        corrections: Option<ApparentCorrections<'a>>,
    ) -> Self {
        Self {
            anchor,
            step,
            relative_error,
            nodes: [None; N],
            checked: [false; N],
            corrections,
        }
    }

    pub(super) fn sample(
        &mut self,
        eph: &mut Ephemeris,
        site: &Site,
        tt: JulianDate,
        limb: &LunarLimbModel,
    ) -> Result<Sample, Error> {
        let (stencil, fraction) = self.stencil(eph, site, tt)?;
        Rays::interpolate(stencil, fraction).profile(tt, limb)
    }

    fn stencil(
        &mut self,
        eph: &mut Ephemeris,
        site: &Site,
        tt: JulianDate,
    ) -> Result<([Rays; 4], f64), Error> {
        let radius = ((N - 1) / 2) as i32;
        let x = width(self.anchor, tt) / self.step;
        if x < f64::from(1 - radius) || x >= f64::from(radius - 1) {
            return Err(FAILURE);
        }
        let i = x.floor() as i32;
        let first = (i - 1 + radius) as usize;
        for j in 0..4 {
            if self.nodes[first + j].is_none() {
                let t = offset(self.anchor, f64::from(i - 1 + j as i32) * self.step)?;
                self.nodes[first + j] = Some(Rays::exact(eph, site, t, self.corrections)?);
            }
        }
        let stencil = std::array::from_fn(|j| self.nodes[first + j].unwrap());
        if !self.checked[first + 1] {
            let middle = offset(self.anchor, (f64::from(i) + 0.5) * self.step)?;
            if !Rays::exact(eph, site, middle, self.corrections)?
                .agrees_with(Rays::interpolate(stencil, 0.5), self.relative_error)
            {
                return Err(FAILURE);
            }
            self.checked[first + 1] = true;
        }
        Ok((stencil, x - f64::from(i)))
    }
}

impl Grid<'_, SHELL_SIZE> {
    pub(super) fn equatorial_and_speed_bound(
        &mut self,
        eph: &mut Ephemeris,
        site: &Site,
        tt: JulianDate,
        interval: bool,
    ) -> Result<([Vector; 2], [f64; 2]), Error> {
        let (nodes, f) = self.stencil(eph, site, tt)?;
        let rays = Rays::interpolate(nodes, f).equatorial;
        if !interval {
            return Ok((rays, [0.; 2]));
        }
        // A cubic ray's derivative is a quadratic Bézier curve. Its norm
        // cannot exceed the largest norm among the three control vectors.
        let speed = std::array::from_fn(|b| {
            let d = |a: usize, c: usize, j: usize| {
                nodes[a].equatorial[b][j] - nodes[c].equatorial[b][j]
            };
            let lo = std::array::from_fn(|j| {
                d(1, 0, j) / 3.0 + 5.0 * d(2, 1, j) / 6.0 - d(3, 2, j) / 6.0
            });
            let hi = std::array::from_fn(|j| {
                -d(1, 0, j) / 6.0 + 5.0 * d(2, 1, j) / 6.0 + d(3, 2, j) / 3.0
            });
            let mid = std::array::from_fn(|j| 3.0 * d(2, 1, j) - lo[j] - hi[j]);
            norm(lo).max(norm(mid)).max(norm(hi)) / self.step * 1.000001
        });
        Ok((rays, speed))
    }
}
