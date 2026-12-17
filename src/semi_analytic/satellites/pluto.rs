use super::{
    centuries, chebyshev, plane_to_ecliptic, polynomial, unit_coordinate, Harmonic, Jet,
    JulianDate, Model, Moon, Residual, System,
};
use crate::body_id;

#[path = "pluto_coefficients.rs"]
mod coefficients;

// PLU060's fitted system GMs (km³/s²), in the C++ accumulation order.
const SYSTEM_GM: f64 = 975.4308664317557;
pub(super) static SYSTEM: System = System {
    primary: body_id::PLUTO,
    barycenter: body_id::PLUTO_BARYCENTER,
    moons: &[
        Moon {
            target: body_id::CHARON,
            model: Model::Residual(&coefficients::CHARON),
            mass_fraction: 106.1011388236118 / SYSTEM_GM,
        },
        Moon {
            target: body_id::NIX,
            model: Model::Poisson(&coefficients::NIX),
            mass_fraction: 0.001496176095836919 / SYSTEM_GM,
        },
        Moon {
            target: body_id::HYDRA,
            model: Model::Poisson(&coefficients::HYDRA),
            mass_fraction: 0.002007962473606101 / SYSTEM_GM,
        },
        Moon {
            target: body_id::KERBEROS,
            model: Model::Poisson(&coefficients::KERBEROS),
            mass_fraction: 0.00006038450780269370 / SYSTEM_GM,
        },
        Moon {
            target: body_id::STYX,
            model: Model::Poisson(&coefficients::STYX),
            mass_fraction: 0.00004045391585487917 / SYSTEM_GM,
        },
    ],
};

pub(super) struct Poisson {
    pub(super) start: f64,
    pub(super) end: f64,
    plane: &'static [[f64; 3]; 3],
    carrier: &'static [f64],
    perturber: &'static [f64],
    terms: &'static [(i16, i16)],
    coefficients: &'static [f64],
    count: usize,
    degree: usize,
}

impl Poisson {
    fn channel<const ORDER: u8>(
        &self,
        channel: usize,
        u: Jet<ORDER>,
        carrier: Jet<ORDER>,
        perturber: Jet<ORDER>,
    ) -> Jet<ORDER> {
        let basis = chebyshev(u, self.degree);
        let mut coefficients = self.coefficients[channel * self.count..].iter().copied();
        let mut value = Jet::default();
        for term in &basis[..=self.degree] {
            value = value + *term * coefficients.next().unwrap();
        }
        for &(km, kp) in self.terms {
            let phase = Harmonic::phase(carrier * f64::from(km) + perturber * f64::from(kp));
            let cosine = coefficients.next().unwrap();
            let sine = coefficients.next().unwrap();
            value = value + (phase.cos * cosine + phase.sin * sine);
        }
        value
    }

    pub(super) fn ecliptic<const ORDER: u8>(&self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        let u = unit_coordinate(tdb, self.start, self.end);
        let t = centuries(tdb);
        let carrier = polynomial(self.carrier, t);
        let perturber = polynomial(self.perturber, t);
        let radius = self.channel(0, u, carrier, perturber);
        let phase = carrier + self.channel(1, u, carrier, perturber);
        let height = self.channel(2, u, carrier, perturber);
        plane_to_ecliptic(self.plane, radius, phase, height)
    }
}
