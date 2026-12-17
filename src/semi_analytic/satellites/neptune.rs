use super::{Model, Moon, Residual, System};
use crate::body_id;

#[path = "neptune_coefficients.rs"]
mod coefficients;

// NEP098 complete-system denominator, with Triton alone in the numerator.
pub(super) static SYSTEM: System = System {
    primary: body_id::NEPTUNE,
    barycenter: body_id::NEPTUNE_BARYCENTER,
    moons: &[Moon {
        target: body_id::TRITON,
        model: Model::Residual(&coefficients::TRITON),
        mass_fraction: 1428.495462910464 / 6836531.640925204,
    }],
};
