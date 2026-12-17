//! Exact-epoch, per-instance memoization of the frozen Sun/SSB series.

use super::Route;
use crate::{JulianDate, State};

type ResultState = (State, [f64; 3]);

#[derive(Clone, Copy)]
struct Entry {
    tdb: JulianDate,
    order: u8,
    value: ResultState,
}

#[derive(Default)]
pub(crate) struct SunCache {
    // Most recent first. A fixed array avoids allocations on cache misses.
    entries: [Option<Entry>; 4],
}

impl SunCache {
    pub(crate) fn evaluate<const ACCEL: bool>(
        &mut self,
        tdb: JulianDate,
        velocity: bool,
    ) -> ResultState {
        let order = if ACCEL { 2 } else { u8::from(velocity) };
        let mut value =
            self.get_or_evaluate(tdb, order, || Route::Sun.evaluate::<ACCEL>(tdb, velocity));
        if !ACCEL {
            value.1 = [0.0; 3];
        }
        value
    }

    fn get_or_evaluate(
        &mut self,
        tdb: JulianDate,
        order: u8,
        evaluate: impl FnOnce() -> ResultState,
    ) -> ResultState {
        let found = self.entries.iter().position(|entry| {
            entry.is_some_and(|e| e.tdb == tdb && (e.order == 0) == (order == 0))
        });
        let entry = found
            .and_then(|i| self.entries[i])
            .filter(|e| e.order >= order)
            .unwrap_or_else(|| Entry {
                tdb,
                order,
                value: evaluate(),
            });
        // Position-only takes a different trigonometric path. Keep it
        // separate, but let PVA answer PV and upgrade PV in place for PVA.
        let slot = found.unwrap_or(self.entries.len() - 1);
        self.entries[..=slot].rotate_right(1);
        self.entries[0] = Some(entry);
        entry.value
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn epoch(seconds: f64) -> JulianDate {
        JulianDate::from_parts(2_451_545, 0.0)
            .unwrap()
            .add_seconds(seconds)
            .unwrap()
    }

    fn marker(n: f64) -> ResultState {
        (
            State {
                position_km: [n; 3],
                velocity_km_s: [n; 3],
            },
            [n; 3],
        )
    }

    #[test]
    fn matches_exact_epochs_tracks_derivatives_and_evicts_the_least_recent_entry() {
        let mut cache = SunCache::default();
        for i in 0..4 {
            let n = f64::from(i);
            assert_eq!(cache.get_or_evaluate(epoch(n), 1, || marker(n)), marker(n));
        }
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 1, || panic!("expected hit")),
            marker(0.0)
        );
        // An epoch just one microsecond away is different, and evicts epoch 1.
        cache.get_or_evaluate(epoch(0.000_001), 1, || marker(99.0));
        assert_eq!(
            cache.get_or_evaluate(epoch(1.0), 1, || marker(10.0)),
            marker(10.0)
        );
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 2, || marker(20.0)),
            marker(20.0)
        );
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 1, || panic!("expected PVA hit")),
            marker(20.0)
        );
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 0, || marker(30.0)),
            marker(30.0)
        );
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 2, || panic!("still cached")),
            marker(20.0)
        );
        assert_eq!(
            cache.get_or_evaluate(epoch(0.0), 0, || panic!("still cached")),
            marker(30.0)
        );
    }

    #[test]
    fn cache_history_preserves_sun_state_and_zeros_unrequested_acceleration() {
        for day in [250_000, 626_000, 2_451_545, 4_500_000] {
            let t = JulianDate::from_parts(day, 0.314).unwrap();
            let mut cache = SunCache::default();
            let pv = Route::Sun.evaluate::<false>(t, true);
            let pva = Route::Sun.evaluate::<true>(t, true);
            let p = Route::Sun.evaluate::<false>(t, false);
            assert_eq!(cache.evaluate::<false>(t, true), pv);
            assert_eq!(cache.evaluate::<true>(t, true), pva);
            let from_pva = cache.evaluate::<false>(t, true);
            let bits = |s: State| {
                s.position_km
                    .map(f64::to_bits)
                    .into_iter()
                    .chain(s.velocity_km_s.map(f64::to_bits))
            };
            assert!(bits(from_pva.0).eq(bits(pv.0)));
            assert_eq!(from_pva.1, [0.0; 3]);
            assert_eq!(cache.evaluate::<false>(t, false), p);
        }
    }
}
