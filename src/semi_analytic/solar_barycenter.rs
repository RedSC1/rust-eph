//! Taiyin's Sun/SSB and private Pluto component: two frozen sets blended in
//! their original coverage windows. This never consults a different source.

use super::{
    coefficients, days_from, j2000_days, legacy, model, moon, theory_lbr_to_icrf, Jet, SCALE_DAYS,
};
use crate::JulianDate;

const SUN_GM: f64 = 1.3271244004127942e11;
const EARTH_MOON_MASS_RATIO: f64 = 81.30056822149722;
const GM: [(i32, f64); 9] = [
    (1, 2.2031868551400003e4),
    (2, 3.2485859200000000e5),
    (3, 4.0350323562548019e5),
    (4, 4.2828375815756102e4),
    (5, 1.2671276409999998e8),
    (6, 3.7940584841799997e7),
    (7, 5.7945563999999985e6),
    (8, 6.8365271005803989e6),
    (9, 9.7550000000000000e2),
];
const BLEND_DAYS: f64 = 3652.5;

fn blend<const ORDER: u8>(
    a: [Jet<ORDER>; 3],
    b: [Jet<ORDER>; 3],
    z: Jet<ORDER>,
) -> [Jet<ORDER>; 3] {
    let weight = z * z * z * (Jet::constant(10.0) - z * 15.0 + z * z * 6.0);
    std::array::from_fn(|i| a[i] + weight * (b[i] - a[i]))
}

fn chebyshev<const ORDER: u8>(coef: &[f64], x: Jet<ORDER>) -> Jet<ORDER> {
    let (mut b1, mut b2) = (Jet::default(), Jet::default());
    for &c in coef[1..].iter().rev() {
        (b1, b2) = (x * b1 * 2.0 - b2 + Jet::constant(c), b1);
    }
    x * b1 - b2 + Jet::constant(coef[0])
}

fn pluto_near<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    use coefficients::{
        PLUTO_NEAR, PLUTO_NEAR_EPOCH, PLUTO_NEAR_MOTION, PLUTO_NEAR_PHASE, PLUTO_NEAR_SCALE,
    };
    let x = Jet::new(
        days_from(tdb, PLUTO_NEAR_EPOCH) / PLUTO_NEAR_SCALE,
        PLUTO_NEAR_SCALE.recip(),
        0.0,
    );
    let mut lbr = PLUTO_NEAR.each_ref().map(|coef| chebyshev(coef, x));
    let t = Jet::new(j2000_days(tdb) / SCALE_DAYS, SCALE_DAYS.recip(), 0.0);
    lbr[0] = lbr[0] + (Jet::constant(PLUTO_NEAR_PHASE) + t * PLUTO_NEAR_MOTION);
    theory_lbr_to_icrf(lbr)
}

pub(super) fn pluto<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    let old = legacy::model(9);
    let year = 2000.0 + j2000_days(tdb) / 365.25;
    let near = || pluto_near(tdb);
    let legacy = || legacy::ecliptic_km_to_icrf_au(old.ecliptic_km(tdb));
    let far = || coefficients::PLUTO_FAR.icrf_with_basis(tdb, moon::LONG_SCALE_DAYS, true);
    if (1600.0..=2200.0).contains(&year) {
        return near();
    }
    if 1590.0 < year && year < 1600.0 {
        return blend(
            legacy(),
            near(),
            Jet::new((year - 1590.0) / 10.0, BLEND_DAYS.recip(), 0.0),
        );
    }
    if 2200.0 < year && year < 2210.0 {
        return blend(
            near(),
            legacy(),
            Jet::new((year - 2200.0) / 10.0, BLEND_DAYS.recip(), 0.0),
        );
    }
    let from_start = days_from(tdb, old.start);
    let to_end = -days_from(tdb, old.end);
    if from_start < 0.0 || to_end < 0.0 {
        return far();
    }
    if from_start < BLEND_DAYS {
        return blend(
            far(),
            legacy(),
            Jet::new(from_start / BLEND_DAYS, BLEND_DAYS.recip(), 0.0),
        );
    }
    if to_end < BLEND_DAYS {
        return blend(
            legacy(),
            far(),
            Jet::new((BLEND_DAYS - to_end) / BLEND_DAYS, BLEND_DAYS.recip(), 0.0),
        );
    }
    legacy()
}

fn weighted<const ORDER: u8>(mut planet: impl FnMut(i32) -> [Jet<ORDER>; 3]) -> [Jet<ORDER>; 3] {
    let mut total = SUN_GM;
    let mut sum = [Jet::default(); 3];
    for (id, gm) in GM {
        for (dst, value) in sum.iter_mut().zip(planet(id)) {
            *dst = *dst + value * gm;
        }
        total += gm;
    }
    sum.map(|x| x * (-1.0 / total))
}

pub(super) fn emb<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    let earth = model(crate::body_id::EARTH).unwrap().icrf(tdb);
    let moon = moon::icrf(tdb);
    std::array::from_fn(|i| earth[i] + moon[i] * (1.0 / (1.0 + EARTH_MOON_MASS_RATIO)))
}

fn long_range<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    weighted(|id| match id {
        crate::body_id::EMB => emb(tdb),
        crate::body_id::PLUTO_BARYCENTER => pluto(tdb),
        _ => model(id)
            .expect("all primary planets are imported")
            .icrf(tdb),
    })
}

pub(super) fn icrf<const ORDER: u8>(tdb: JulianDate) -> [Jet<ORDER>; 3] {
    let bounds = legacy::model(9);
    let from_start = days_from(tdb, bounds.start);
    let to_end = -days_from(tdb, bounds.end);
    let compact =
        || legacy::ecliptic_km_to_icrf_au(weighted(|id| legacy::model(id).ecliptic_km(tdb)));
    if from_start >= BLEND_DAYS && to_end >= BLEND_DAYS {
        return compact();
    }
    let long = long_range(tdb);
    if from_start < 0.0 || to_end < 0.0 {
        return long;
    }
    if from_start < BLEND_DAYS {
        blend(
            long,
            compact(),
            Jet::new(from_start / BLEND_DAYS, BLEND_DAYS.recip(), 0.0),
        )
    } else {
        blend(
            compact(),
            long,
            Jet::new((BLEND_DAYS - to_end) / BLEND_DAYS, BLEND_DAYS.recip(), 0.0),
        )
    }
}
