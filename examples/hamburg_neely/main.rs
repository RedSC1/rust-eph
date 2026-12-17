use rust_eph::{JulianDate, SmallBodyCatalog};

const DATA: &[u8] = include_bytes!("hamburg-neely.tkc1");
const NAMES: [&str; 8] = [
    "Cupido", "Hades", "Zeus", "Kronos", "Apollon", "Admetos", "Vulkanus", "Poseidon",
];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let jd = match std::env::args().nth(1) {
        Some(value) => value.parse()?,
        None => 2_451_545.0,
    };
    let tdb = JulianDate::from_jd(jd)?;
    let catalog = SmallBodyCatalog::from_tkc1_bytes(DATA.to_vec())?;
    println!("Heliocentric ICRF at JD TDB {jd} (km and km/s)");
    for name in NAMES {
        let orbit = catalog.find(name)?;
        let state = orbit.state_tdb_jd(tdb)?;
        println!(
            "{name} {} {:?} {:?}",
            orbit.target_id(),
            state.position_km,
            state.velocity_km_s,
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_eph::{
        load_with_options, register_semi_analytic, Ephemeris, EphemerisOptions, FileType,
        LoadOptions,
    };
    use std::path::Path;

    #[test]
    fn explicit_mounts_feed_the_same_orbits_to_apparent_position() {
        let id = "hamburg-example-test";
        register_semi_analytic(id).unwrap();
        let mut before = Ephemeris::new(id, EphemerisOptions::default()).unwrap();
        let path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/hamburg_neely/hamburg-neely.tkc1");
        let epoch = JulianDate::from_jd(2_451_545.0).unwrap();
        load_with_options(&path, FileType::Tkc1, LoadOptions { id: Some(id) }).unwrap();
        let catalog = SmallBodyCatalog::from_tkc1_bytes(DATA.to_vec()).unwrap();
        assert_eq!(catalog.len(), 8);
        assert_eq!(catalog.find("Vulcanus").unwrap().target_id(), 2_100_000_006);
        let mut eph = Ephemeris::new(id, EphemerisOptions::default()).unwrap();
        for (i, name) in NAMES.into_iter().enumerate() {
            let orbit = catalog.find(name).unwrap();
            let target = 2_100_000_000 + i as i32;
            assert!(before.state_tdb_jd(target, 10, epoch).is_err());
            assert_eq!(orbit.target_id(), target);
            assert_eq!(orbit.center_id(), 10);
            assert_eq!(orbit.coverage_tdb(), (None, None));
            for jd in [-10_000_000.0, 2_415_020.0, 2_451_545.0, 10_000_000.0] {
                let tdb = JulianDate::from_jd(jd).unwrap();
                let expected = orbit.state_tdb_jd(tdb).unwrap();
                let actual = eph.state_tdb_jd(target, 10, tdb).unwrap();
                assert_eq!(expected.position_km, actual.position_km);
                assert_eq!(expected.velocity_km_s, actual.velocity_km_s);
            }
            assert!(eph
                .apparent_tt(target, epoch)
                .unwrap()
                .right_ascension_rad
                .is_finite());
        }
    }
}
