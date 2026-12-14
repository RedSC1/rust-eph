//! Ordered fixed-star batches with one reception epoch.

use super::*;
use crate::{UtcConversion, UtcDateTime};

/// A fixed star specified by its astrometry or a name in the instance's
/// selected catalog. A failed lookup is returned for that row only.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum StarTarget<'a> {
    Name(&'a str),
    Astrometry(StarAstrometry),
}

impl StarTarget<'_> {
    pub(crate) fn resolve(self, eph: &Ephemeris) -> Result<StarAstrometry, Error> {
        match self {
            Self::Name(name) => eph.star(name),
            Self::Astrometry(star) => Ok(star),
        }
    }
}

impl Ephemeris {
    /// Several geocentric stellar positions at a common TT using the same
    /// default optics as `star_apparent_tt`. Output order matches the input.
    pub fn star_apparent_positions_tt(
        &mut self,
        stars: &[StarTarget<'_>],
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        self.star_positions_at_epoch(stars, (tt, tdb_from_tt(tt, self.tdb_model)), frame)
    }

    pub fn star_apparent_positions_ut1(
        &mut self,
        stars: &[StarTarget<'_>],
        ut1: JulianDate,
        frame: ApparentFrame,
    ) -> Result<Vec<Result<FramedApparentPosition, Error>>, Error> {
        if stars.is_empty() {
            return Ok(Vec::new());
        }
        Ok(self.star_apparent_positions_tt(stars, self.ut1_to_tt(ut1)?, frame))
    }

    /// Several stellar positions sharing explicit reception TDB and frame TT.
    pub fn star_apparent_positions_tdb(
        &mut self,
        stars: &[StarTarget<'_>],
        tdb: JulianDate,
        tt: JulianDate,
        frame: ApparentFrame,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        self.star_positions_at_epoch(stars, (tt, Epoch::from_split_jd(tdb)), frame)
    }

    pub fn star_apparent_positions_utc(
        &mut self,
        stars: &[StarTarget<'_>],
        utc: UtcDateTime,
        frame: ApparentFrame,
    ) -> Result<UtcConversion<Vec<Result<FramedApparentPosition, Error>>>, Error> {
        let time = self.scales_from_utc(utc)?;
        Ok(UtcConversion {
            value: self.star_apparent_positions_tdb(stars, time.tdb, time.tt, frame),
            source: time.source,
        })
    }

    fn star_positions_at_epoch(
        &mut self,
        stars: &[StarTarget<'_>],
        epoch: (JulianDate, Epoch),
        frame: ApparentFrame,
    ) -> Vec<Result<FramedApparentPosition, Error>> {
        stars
            .iter()
            .map(|&star| self.star_apparent_at_reception(star.resolve(self)?, epoch, frame, None))
            .collect()
    }

    /// Several geocentric stellar positions and velocities at one TT.
    /// Only epoch/frame setup errors fail the outer result; an invalid star
    /// or unavailable ephemeris state is an error at the matching row.
    pub fn star_apparent_states_tt(
        &mut self,
        stars: &[StarTarget<'_>],
        tt: JulianDate,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        self.star_states_at_epoch(stars, (tt, tdb_from_tt(tt, self.tdb_model)), frame, options)
    }

    pub fn star_apparent_states_ut1(
        &mut self,
        stars: &[StarTarget<'_>],
        ut1: JulianDate,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        if stars.is_empty() {
            return Ok(Vec::new());
        }
        self.star_apparent_states_tt(stars, self.ut1_to_tt(ut1)?, frame, options)
    }

    pub fn star_apparent_states_tdb(
        &mut self,
        stars: &[StarTarget<'_>],
        tdb: JulianDate,
        tt: JulianDate,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        self.star_states_at_epoch(stars, (tt, Epoch::from_split_jd(tdb)), frame, options)
    }

    pub fn star_apparent_states_utc(
        &mut self,
        stars: &[StarTarget<'_>],
        utc: UtcDateTime,
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<UtcConversion<Vec<Result<State, Error>>>, Error> {
        let time = self.scales_from_utc(utc)?;
        Ok(UtcConversion {
            value: self.star_apparent_states_tdb(stars, time.tdb, time.tt, frame, options)?,
            source: time.source,
        })
    }

    fn star_states_at_epoch(
        &mut self,
        stars: &[StarTarget<'_>],
        (tt, tdb): (JulianDate, Epoch),
        frame: ApparentFrame,
        options: StarMotionOptions,
    ) -> Result<Vec<Result<State, Error>>, Error> {
        if stars.is_empty() {
            return Ok(Vec::new());
        }
        let (matrix, rate) = self.apparent_frame_rotation_with_rate(tt, frame)?;
        Ok(stars
            .iter()
            .map(|&star| {
                self.star_icrf_motion_at(star.resolve(self)?, tdb, None, options)
                    .map(|state| rotate_state(state, matrix, rate))
            })
            .collect())
    }
}
