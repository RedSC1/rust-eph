use super::{Model, Moon, Residual, System};
use crate::body_id;

#[path = "mars_coefficients.rs"]
mod coefficients;

// MAR099 fitted GMs (km³/s²): both mass-bearing satellites are modeled.
const SYSTEM_GM: f64 = 4.282837566226656e4;
pub(super) static SYSTEM: System = System {
    primary: body_id::MARS,
    barycenter: body_id::MARS_BARYCENTER,
    moons: &[
        Moon {
            target: body_id::PHOBOS,
            model: Model::Residual(&coefficients::PHOBOS),
            mass_fraction: 7.087546066894452e-4 / SYSTEM_GM,
        },
        Moon {
            target: body_id::DEIMOS,
            model: Model::Residual(&coefficients::DEIMOS),
            mass_fraction: 9.615569648120313e-5 / SYSTEM_GM,
        },
    ],
};
