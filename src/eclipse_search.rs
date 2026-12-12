use std::ops::RangeInclusive;

use crate::JulianDate;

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
