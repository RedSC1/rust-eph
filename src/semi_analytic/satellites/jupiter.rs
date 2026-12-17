//! Taiyin's differentiated evaluation of the compact L1.2 element series.
//! The Astronomy Engine tables retain their MIT notice.

use super::{j2000_days, Jet, JulianDate, Model, Moon, System, AU_KM, OBLIQUITY};
use crate::body_id;

#[path = "jupiter_coefficients.rs"]
mod coefficients;

pub(super) const BOUNDS: (f64, f64) = (2305456.5, 2524602.5);
// JUP365 complete system GM; the reconstruction includes the four
// Galileans, not the smaller mass-bearing moons of that kernel.
const SYSTEM_GM: f64 = 1.267127618414429e8;
pub(super) static SYSTEM: System = System {
    primary: body_id::JUPITER,
    barycenter: body_id::JUPITER_BARYCENTER,
    moons: &[
        Moon {
            target: body_id::IO,
            model: Model::Jupiter(&coefficients::IO),
            mass_fraction: 5959.915466180539 / SYSTEM_GM,
        },
        Moon {
            target: body_id::EUROPA,
            model: Model::Jupiter(&coefficients::EUROPA),
            mass_fraction: 3202.712099607295 / SYSTEM_GM,
        },
        Moon {
            target: body_id::GANYMEDE,
            model: Model::Jupiter(&coefficients::GANYMEDE),
            mass_fraction: 9887.832752719638 / SYSTEM_GM,
        },
        Moon {
            target: body_id::CALLISTO,
            model: Model::Jupiter(&coefficients::CALLISTO),
            mass_fraction: 7179.283402579837 / SYSTEM_GM,
        },
    ],
};

pub(super) struct Elements {
    phase: f64,
    frequency: f64,
    axis: &'static [[f64; 3]],
    longitude: &'static [[f64; 3]],
    eccentricity: &'static [[f64; 3]],
    inclination: &'static [[f64; 3]],
}

fn series<const ORDER: u8>(terms: &[[f64; 3]], time: Jet<ORDER>, sine: bool) -> Jet<ORDER> {
    let mut result = Jet::default();
    for &[amplitude, phase, frequency] in terms {
        let angle = Jet::constant(phase) + time * frequency;
        result = result + (if sine { angle.sin() } else { angle.cos() }) * amplitude;
    }
    result
}

fn inverse<const ORDER: u8>(value: Jet<ORDER>) -> Jet<ORDER> {
    let inv = 1.0 / value.value;
    let inv2 = inv * inv;
    Jet::new(
        inv,
        -value.first * inv2,
        2.0 * value.first * value.first * inv2 * inv - value.second * inv2,
    )
}

fn sqrt<const ORDER: u8>(value: Jet<ORDER>) -> Jet<ORDER> {
    let root = value.value.sqrt();
    if root.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Jet::constant(root);
    }
    let first = value.first / (2.0 * root);
    Jet::new(
        root,
        first,
        value.second / (2.0 * root) - first * first / root,
    )
}

impl Elements {
    pub(super) fn ecliptic<const ORDER: u8>(&self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        // Like Taiyin, use the runtime TDB epoch in the L1.2 TT argument.
        let time = Jet::new(j2000_days(tdb) + 18262.5, 1.0, 0.0);
        let axis = series(self.axis, time, false);
        let longitude =
            Jet::constant(self.phase) + time * self.frequency + series(self.longitude, time, true);
        let k = series(self.eccentricity, time, false);
        let h = series(self.eccentricity, time, true);
        let q = series(self.inclination, time, false);
        let p = series(self.inclination, time, true);

        let one = Jet::constant(1.0);
        let mut anomaly = longitude + k * longitude.sin() - h * longitude.cos();
        for _ in 0..6 {
            let (sin, cos) = anomaly.sin_cos();
            let delta =
                (longitude - anomaly + k * sin - h * cos) * inverse(one - k * cos - h * sin);
            anomaly = anomaly + delta;
        }
        let (sin, cos) = anomaly.sin_cos();
        let dle = h * cos - k * sin;
        let phi = sqrt(one - k * k - h * h);
        let psi = inverse(one + phi);
        let x1 = axis * (cos - k - psi * h * dle);
        let y1 = axis * (sin - h + psi * k * dle);
        let factor = Jet::constant(2.0) * sqrt(one - q * q - p * p);
        let p2 = one - p * p * 2.0;
        let q2 = one - q * q * 2.0;
        let pq = p * q * 2.0;
        let x = x1 * p2 + y1 * pq;
        let y = x1 * pq + y1 * q2;
        let z = (q * y1 - x1 * p) * factor;
        let icrf_x = x * 0.999432765338654 + y * 0.0303959428906285 + z * -0.014499455961337;
        let icrf_y = x * -0.0336771074697641 + y * 0.902057912352809 + z * -0.430299169401;
        let icrf_z = y * 0.430543388542295 + z * 0.9025698812754;
        let (s, c) = OBLIQUITY.sin_cos();
        [
            icrf_x * AU_KM,
            (icrf_y * c + icrf_z * s) * AU_KM,
            (-icrf_y * s + icrf_z * c) * AU_KM,
        ]
    }
}
