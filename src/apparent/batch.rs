//! Same-instant geocentric batch evaluation, following Taiyin's ordered loop.

use super::*;
use crate::{UtcConversion, UtcDateTime};

impl Ephemeris {
    /// Evaluate geocentric positions at one TT epoch. Each result corresponds
    /// to the input at the same index; a failed target does not stop the batch.
    pub fn positions_tt_with_options(
        &mut self,
        targets: &[i32],
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        self.positions_at_epoch(
            targets,
            (tt, tdb_from_tt(tt, self.tdb_model)),
            frame,
            options,
        )
    }

    /// As above, converting the common UT1 epoch to TT once.
    pub fn positions_ut1_with_options(
        &mut self,
        targets: &[i32],
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<Vec<Result<FramedApparentPosition, Error>>, Error> {
        if targets.is_empty() {
            return Ok(Vec::new());
        }
        Ok(self.positions_tt_with_options(targets, self.ut1_to_tt(ut1)?, frame, options))
    }

    /// Explicit reception TDB and frame epoch TT, like Taiyin's TDB batch.
    pub fn positions_tdb_with_options(
        &mut self,
        targets: &[i32],
        tdb: JulianDate,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        self.positions_at_epoch(targets, (tt, Epoch::from_split_jd(tdb)), frame, options)
    }

    /// UTC batch using the instance's UTC policy. The source records whether
    /// the shared epoch was resolved from EOP or explicitly estimated.
    pub fn positions_utc_with_options(
        &mut self,
        targets: &[i32],
        utc: UtcDateTime,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<UtcConversion<Vec<Result<FramedApparentPosition, Error>>>, Error> {
        let time = self.scales_from_utc(utc)?;
        Ok(UtcConversion {
            value: self.positions_tdb_with_options(targets, time.tdb, time.tt, frame, options),
            source: time.source,
        })
    }

    fn positions_at_epoch(
        &mut self,
        targets: &[i32],
        epoch: (JulianDate, Epoch),
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        targets
            .iter()
            .map(|&target| {
                self.body_position_cartesian_at(target, EARTH, epoch, frame, None, options)
                    .map(|point| point.framed(frame))
            })
            .collect()
    }

    /// Batch geocentric Cartesian positions and velocities, in km and km/s.
    /// Time and the output frame derivative are shared, but each target gets
    /// its own light-time solve. Errors from individual targets are preserved.
    pub fn states_tt_with_position_options(
        &mut self,
        targets: &[i32],
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        self.states_at_epoch(
            targets,
            (tt, tdb_from_tt(tt, self.tdb_model)),
            frame,
            options,
        )
    }

    pub fn states_ut1_with_position_options(
        &mut self,
        targets: &[i32],
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        if targets.is_empty() {
            return Ok(Vec::new());
        }
        self.states_tt_with_position_options(targets, self.ut1_to_tt(ut1)?, frame, options)
    }

    pub fn states_tdb_with_position_options(
        &mut self,
        targets: &[i32],
        tdb: JulianDate,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        self.states_at_epoch(targets, (tt, Epoch::from_split_jd(tdb)), frame, options)
    }

    /// UTC counterpart of the same-epoch Cartesian state batch.
    pub fn states_utc_with_position_options(
        &mut self,
        targets: &[i32],
        utc: UtcDateTime,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<UtcConversion<Vec<Result<State, Error>>>, Error> {
        let time = self.scales_from_utc(utc)?;
        Ok(UtcConversion {
            value: self
                .states_tdb_with_position_options(targets, time.tdb, time.tt, frame, options)?,
            source: time.source,
        })
    }

    fn states_at_epoch(
        &mut self,
        targets: &[i32],
        (tt, tdb): (JulianDate, Epoch),
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        if targets.is_empty() {
            return Ok(Vec::new());
        }
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(targets
            .iter()
            .map(|&target| {
                self.motion_with_position_options_at::<false>(target, EARTH, tdb, None, options)
                    .map(|(motion, _)| rotate_state(motion.as_state(), matrix, rate))
            })
            .collect())
    }
}
