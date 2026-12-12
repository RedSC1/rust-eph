use std::path::PathBuf;

use luna_ephemeris::{Ephemeris, Error, JplRelease, JulianDate};

fn path(name: &str) -> PathBuf {
    std::env::var_os(name)
        .unwrap_or_else(|| panic!("set {name}"))
        .into()
}

fn difference(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

#[test]
#[ignore = "requires Taiyin's DE442 OPM2 bundle and the original DE442 BSP"]
fn de442_selects_the_bundle_and_matches_the_original_kernel() {
    let root = path("DE442_OPM2_BUNDLE");
    let native = [
        ("sun", 10, 0),
        ("emb", 3, 0),
        ("moon", 301, 399),
        ("mercury", 1, 10),
        ("venus", 2, 10),
        ("mars", 4, 0),
        ("jupiter", 5, 0),
        ("saturn", 6, 0),
        ("uranus", 7, 0),
        ("neptune", 8, 0),
        ("pluto", 9, 0),
    ];
    let files = native.map(|(name, _, _)| root.join(format!("{name}.opm2")));
    let mut opm = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let mut bsp = Ephemeris::load_spk(path("DE442_BSP"), JplRelease::De442).unwrap();
    assert_eq!(opm.release(), JplRelease::De442);
    assert_eq!(bsp.release(), JplRelease::De442);
    assert!(matches!(
        Ephemeris::load_opm2_parts(&files, JplRelease::De441),
        Err(Error::UnsupportedOpm2(_, 2))
    ));
    let mut only_moon = Ephemeris::load_opm2(&files[2], JplRelease::De442).unwrap();
    assert!(only_moon.state(301, 399, 0.0).is_ok());
    assert!(matches!(
        only_moon.state(301, 0, 0.0),
        Err(Error::MissingTarget(3))
    ));

    let epochs = (0..=128)
        .map(|i| 2_289_434.75 + 398_249.5 * f64::from(i) / 128.0)
        .chain([2_451_545.0]);
    let pairs = native
        .map(|(_, target, center)| (target, center))
        .into_iter()
        .chain([(399, 0), (301, 0), (1, 399), (2, 399), (8, 399)]);
    let (mut max_p, mut max_v, mut count) = (0_f64, 0_f64, 0);
    for (target, center) in pairs {
        for epoch in epochs.clone() {
            let t = JulianDate::from_jd(epoch).unwrap();
            let packed = opm.state_tdb_jd(target, center, t).unwrap();
            let raw = bsp.state_tdb_jd(target, center, t).unwrap();
            let p = difference(packed.position_km, raw.position_km);
            let v = difference(packed.velocity_km_s, raw.velocity_km_s);
            // Bundle-level sanity limits, not estimates of the original BSP's accuracy.
            assert!(
                p < 3.0 && v < 2e-6,
                "{target}/{center} JD {epoch}: {p:e} km, {v:e} km/s"
            );
            max_p = max_p.max(p);
            max_v = max_v.max(v);
            count += 1;
        }
    }
    println!("{count} DE442 states: max {max_p:e} km, {max_v:e} km/s vs BSP");

    // A supported modern date should yield the same time conversion for the
    // two storage formats, and run the full apparent pipeline on OPM2.
    let ut1 = JulianDate::from_parts(2_451_545, 0.0).unwrap();
    assert_eq!(opm.ut1_to_tt(ut1).unwrap(), bsp.ut1_to_tt(ut1).unwrap());
    let moon = opm.apparent_ut1(301, ut1).unwrap();
    assert!((350_000.0..410_000.0).contains(&moon.distance_km));
    let outside = JulianDate::from_jd(2_100_000.0).unwrap();
    assert!(matches!(
        opm.state_tdb_jd(3, 0, outside),
        Err(Error::OutOfCoverage(3))
    ));
}
