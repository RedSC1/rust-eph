use super::*;
use crate::body_id::*;

/// Value and the NAIF ID actually evaluated. An exact solution keeps the
/// requested physical body's ID.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanetResolution<T> {
    pub value: T,
    pub evaluated_target_id: i32,
    pub used_barycenter_approximation: bool,
}

impl Ephemeris {
    /// Try a physical planet first. If its ephemeris is missing or outside
    /// coverage, permit its system barycenter from the *same* source.
    pub fn position_tt_allow_barycenter_approximation(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<PlanetResolution<FramedApparentPosition>, Error> {
        resolve(target, |id| {
            self.position_tt_with_options(id, tt, frame, options)
        })
    }

    pub fn position_ut1_allow_barycenter_approximation(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<PlanetResolution<FramedApparentPosition>, Error> {
        self.position_tt_allow_barycenter_approximation(
            target,
            self.ut1_to_tt(ut1)?,
            frame,
            options,
        )
    }

    /// Cartesian position and velocity counterpart of the explicit opt-in.
    pub fn state_tt_allow_barycenter_approximation(
        &mut self,
        target: i32,
        tt: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<PlanetResolution<State>, Error> {
        resolve(target, |id| {
            self.state_tt_with_position_options(id, tt, frame, options)
        })
    }

    pub fn state_ut1_allow_barycenter_approximation(
        &mut self,
        target: i32,
        ut1: JulianDate,
        frame: ApparentFrame,
        options: PositionOptions<'_>,
    ) -> Result<PlanetResolution<State>, Error> {
        self.state_tt_allow_barycenter_approximation(target, self.ut1_to_tt(ut1)?, frame, options)
    }
}

fn resolve<T>(
    target: i32,
    mut evaluate: impl FnMut(i32) -> Result<T, Error>,
) -> Result<PlanetResolution<T>, Error> {
    match evaluate(target) {
        Ok(value) => Ok(PlanetResolution {
            value,
            evaluated_target_id: target,
            used_barycenter_approximation: false,
        }),
        Err(exact_error) => {
            if !matches!(&exact_error, Error::MissingTarget(id) | Error::OutOfCoverage(id)
                if *id == target)
            {
                return Err(exact_error);
            }
            let proxy = match target {
                MARS => MARS_BARYCENTER,
                JUPITER => JUPITER_BARYCENTER,
                SATURN => SATURN_BARYCENTER,
                URANUS => URANUS_BARYCENTER,
                NEPTUNE => NEPTUNE_BARYCENTER,
                PLUTO => PLUTO_BARYCENTER,
                _ => return Err(exact_error),
            };
            match evaluate(proxy) {
                Ok(value) => Ok(PlanetResolution {
                    value,
                    evaluated_target_id: proxy,
                    used_barycenter_approximation: true,
                }),
                Err(_) => Err(exact_error),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_requested_targets_data_error_permits_substitution() {
        assert_eq!(resolve(MARS, Ok).unwrap().evaluated_target_id, MARS);
        let substitute = |id| {
            if id == MARS {
                Err(Error::OutOfCoverage(MARS))
            } else {
                Ok(id)
            }
        };
        let result = resolve(MARS, substitute).unwrap();
        assert_eq!(result.value, MARS_BARYCENTER);
        assert!(result.used_barycenter_approximation);
        for error in [Error::MissingTarget(EARTH), Error::AmbiguousTarget(MARS)] {
            assert!(resolve::<()>(MARS, |id| {
                assert_eq!(id, MARS);
                Err(match error {
                    Error::MissingTarget(x) => Error::MissingTarget(x),
                    Error::AmbiguousTarget(x) => Error::AmbiguousTarget(x),
                    _ => unreachable!(),
                })
            })
            .is_err());
        }
        assert!(matches!(
            resolve::<()>(MARS, |id| Err(Error::MissingTarget(id))),
            Err(Error::MissingTarget(MARS))
        ));
    }
}
