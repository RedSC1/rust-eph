use std::ops::RangeInclusive;

use crate::{ApparentCorrections, Error, JulianDate, LunarLimbModel, Refraction};

/// Lunar eclipse shadow scalings from Taiyin.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum LunarEclipseShadowModel {
    #[default]
    NasaDanjon,
    Chauvenet,
    Geometric,
    RawDanjon,
}

impl LunarEclipseShadowModel {
    pub(crate) const fn scales(self) -> (f64, f64, f64) {
        match self {
            Self::NasaDanjon => (1.01, 1.0, 1.0),
            Self::Chauvenet => (1.02 * 0.998340, 1.02, 1.02),
            Self::Geometric => (1.0, 1.0, 1.0),
            Self::RawDanjon => (1.0 + 1.0 / 85.0, 1.0, 1.0),
        }
    }
}

/// Adopted circular lunar radius for eclipse geometry and magnitudes.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum EclipseMoonRadius {
    #[default]
    Mean,
    Almanac,
}

impl EclipseMoonRadius {
    pub(crate) const fn km(self) -> f64 {
        match self {
            Self::Mean => crate::MOON_MEAN_RADIUS_KM,
            Self::Almanac => 0.2725076 * 6378.1366,
        }
    }
}

/// Optional lunar terrain and apparent-place corrections for an event
/// query. Both are borrowed for the duration of the call.
#[derive(Clone, Copy, Default)]
pub struct EclipseModels<'a> {
    pub(crate) limb: Option<&'a LunarLimbModel>,
    pub(crate) corrections: Option<ApparentCorrections<'a>>,
    pub(crate) shadow: LunarEclipseShadowModel,
    pub(crate) moon_radius: EclipseMoonRadius,
    pub(crate) solar_refraction: Option<Refraction>,
}

impl<'a> EclipseModels<'a> {
    /// Use a TLL1 profile and the ordinary apparent-place calculation.
    pub fn with_limb(limb: &'a LunarLimbModel) -> Self {
        Self {
            limb: Some(limb),
            ..Self::default()
        }
    }

    /// Use the specified optics and a circular limb.
    pub fn with_corrections(corrections: ApparentCorrections<'a>) -> Result<Self, Error> {
        corrections.validate()?;
        Ok(Self {
            corrections: Some(corrections),
            ..Self::default()
        })
    }

    /// Apply both a TLL1 profile and the specified optics.
    pub fn with_limb_and_corrections(
        limb: &'a LunarLimbModel,
        corrections: ApparentCorrections<'a>,
    ) -> Result<Self, Error> {
        let mut models = Self::with_corrections(corrections)?;
        models.limb = Some(limb);
        Ok(models)
    }

    /// Select Earth's shadow model for a lunar eclipse.
    pub fn with_lunar_shadow(mut self, shadow: LunarEclipseShadowModel) -> Self {
        self.shadow = shadow;
        self
    }

    /// Select a circular lunar radius for both solar and lunar eclipses.
    pub fn with_moon_radius(mut self, moon_radius: EclipseMoonRadius) -> Self {
        self.moon_radius = moon_radius;
        self
    }

    /// Apply refraction to local solar-eclipse visibility only.
    pub fn with_solar_refraction(mut self, refraction: Refraction) -> Result<Self, Error> {
        refraction.validate()?;
        self.solar_refraction = Some(refraction);
        Ok(self)
    }
}

/// Scan a bounded, chronologically ordered window from its early or late end.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum EclipseSearchDirection {
    /// First greatest eclipse in `(start, end]`.
    #[default]
    Next,
    /// Last greatest eclipse in `[start, end)`.
    Previous,
}

impl EclipseSearchDirection {
    pub(crate) fn lunations(self, mut indices: RangeInclusive<i32>) -> impl Iterator<Item = i32> {
        std::iter::from_fn(move || match self {
            Self::Next => indices.next(),
            Self::Previous => indices.next_back(),
        })
    }
}

#[derive(Clone, Copy)]
pub(crate) struct EclipseWindow {
    pub(crate) start: JulianDate,
    pub(crate) end: JulianDate,
    include_start: bool,
    include_end: bool,
}

impl EclipseWindow {
    pub(crate) fn for_direction(
        start: JulianDate,
        end: JulianDate,
        direction: EclipseSearchDirection,
    ) -> Self {
        Self {
            start,
            end,
            include_start: direction == EclipseSearchDirection::Previous,
            include_end: direction == EclipseSearchDirection::Next,
        }
    }

    pub(crate) fn inclusive(start: JulianDate, end: JulianDate) -> Self {
        Self {
            start,
            end,
            include_start: true,
            include_end: true,
        }
    }

    pub(crate) fn contains(self, t: JulianDate) -> bool {
        (t > self.start || (self.include_start && t == self.start))
            && (t < self.end || (self.include_end && t == self.end))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn open_endpoint_follows_the_direction_without_rounding() {
        let start = JulianDate::from_parts(2_460_000, 0.75).unwrap();
        let end = start.add_seconds(1e-6).unwrap();
        let next = EclipseWindow::for_direction(start, end, EclipseSearchDirection::Next);
        let previous = EclipseWindow::for_direction(start, end, EclipseSearchDirection::Previous);
        let batch = EclipseWindow::inclusive(start, end);
        assert!(!next.contains(start) && next.contains(end));
        assert!(previous.contains(start) && !previous.contains(end));
        assert!(batch.contains(start) && batch.contains(end));
        assert!(!batch.contains(end.add_seconds(1e-6).unwrap()));
    }

    #[test]
    fn reverse_lunations_change_only_the_order() {
        assert_eq!(
            EclipseSearchDirection::Next
                .lunations(-1..=2)
                .collect::<Vec<_>>(),
            [-1, 0, 1, 2]
        );
        assert_eq!(
            EclipseSearchDirection::Previous
                .lunations(-1..=2)
                .collect::<Vec<_>>(),
            [2, 1, 0, -1]
        );
    }
}
