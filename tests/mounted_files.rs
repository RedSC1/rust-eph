use std::path::PathBuf;

use rust_eph::{
    load_mapped, ApparentFrame, Ephemeris, FileType, JplRelease, JulianDate, LoadOptions,
    StarCatalog,
};

#[test]
#[ignore = "requires the Taiyin DE442 bundle and a Chiron SPK"]
fn named_files_match_explicit_loading_and_compose_real_spk_with_opm2() {
    let bundle = PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").unwrap());
    let chiron = PathBuf::from(std::env::var_os("SPK_CHIRON").unwrap());
    let opts = LoadOptions {
        id: Some("real_de442_plus_chiron"),
    };
    // The test fixtures are read-only; other workers do not generate them
    // during this test.
    unsafe {
        load_mapped(&bundle, FileType::Opm2, opts).unwrap();
        load_mapped(&chiron, FileType::Spk, opts).unwrap();
    }
    let mut mounted = Ephemeris::from_source(opts.id.unwrap()).unwrap();
    let mut major = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "venus", "mars"].map(|s| bundle.join(format!("{s}.opm2"))),
        JplRelease::De442,
    )
    .unwrap();
    let mut minor = Ephemeris::load_spk(chiron, JplRelease::De442).unwrap();
    for date in [2_400_000.25, 2_451_545.0, 2_460_409.263] {
        let tdb = JulianDate::from_jd(date).unwrap();
        for target in [10, 301, 2, 4] {
            let a = mounted.state_tdb_jd(target, 399, tdb).unwrap();
            let b = major.state_tdb_jd(target, 399, tdb).unwrap();
            assert_eq!(a, b, "target={target} JD={date}");
        }
        let from_sun = minor.state_tdb_jd(20_002_060, 10, tdb).unwrap();
        let sun_from_earth = major.state_tdb_jd(10, 399, tdb).unwrap();
        let total = mounted.state_tdb_jd(20_002_060, 399, tdb).unwrap();
        for i in 0..3 {
            assert!(
                (total.position_km[i] - (from_sun.position_km[i] + sun_from_earth.position_km[i]))
                    .abs()
                    < 1e-5
            );
            assert!(
                (total.velocity_km_s[i]
                    - (from_sun.velocity_km_s[i] + sun_from_earth.velocity_km_s[i]))
                    .abs()
                    < 1e-12
            );
        }
    }
}

#[test]
#[ignore = "requires the indexed full 51-shard asteroid OPM2 package"]
fn full_asteroid_opm2_catalog_reads_all_targets_at_seams() {
    let root = PathBuf::from(std::env::var_os("ASTEROID_OPM2_SHARDS").unwrap());
    assert!(root.join("index.opc").is_file());
    let opts = LoadOptions {
        id: Some("real_full_asteroids"),
    };
    // The generated fixture stays read-only while mapped.
    unsafe { load_mapped(root, FileType::Opm2, opts).unwrap() };
    let mut eph = Ephemeris::from_source(opts.id.unwrap()).unwrap();
    let ids = [
        2_000_001, 2_000_002, 2_000_003, 2_000_004, 2_000_433, 20_002_060, 20_005_145, 20_007_066,
        20_001_181,
    ];
    for boundary in 1..51 {
        let jd = (-3_092_455 + boundary * 219_150) as i64;
        for offset in [-1e-9, 0.0, 1e-9] {
            let tdb = JulianDate::from_parts(jd, 0.0)
                .unwrap()
                .add_seconds(offset * 86_400.0)
                .unwrap();
            for target in ids {
                let state = eph
                    .state_tdb_jd(target, 10, tdb)
                    .unwrap_or_else(|err| panic!("{target} at {jd}+{offset}: {err}"));
                assert!(state
                    .position_km
                    .iter()
                    .chain(&state.velocity_km_s)
                    .all(|v| v.is_finite()));
            }
        }
    }
    println!("read nine targets before, on and after each of the 50 file boundaries");
}

#[test]
#[ignore = "requires the Taiyin DE442 bundle and TSC1 lite"]
fn mounted_tsc1_has_the_same_apparent_places_as_the_standalone_catalog() {
    let bundle = PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").unwrap());
    let path = PathBuf::from(std::env::var_os("TAIYIN_LITE_TSC1").unwrap());
    let opts = LoadOptions {
        id: Some("real_de442_plus_stars"),
    };
    // Read-only DE442 and TSC1 fixtures.
    unsafe {
        load_mapped(&bundle, FileType::Opm2, opts).unwrap();
        load_mapped(&path, FileType::Tsc1, opts).unwrap();
    }
    let mut mounted = Ephemeris::from_source("real_de442_plus_stars").unwrap();
    let stars = StarCatalog::load_tsc1(path).unwrap();
    let mut explicit = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon"].map(|s| bundle.join(format!("{s}.opm2"))),
        JplRelease::De442,
    )
    .unwrap();
    for name in ["角宿一", "Sirius"] {
        let astrometry = mounted.star(name).unwrap();
        assert_eq!(astrometry, stars.find(name).unwrap().astrometry);
        for date in [2_451_545.0, 2_460_409.263] {
            let date = JulianDate::from_jd(date).unwrap();
            let frame = ApparentFrame::TrueEquatorOfDate;
            let actual = mounted.star_apparent_tt(astrometry, date, frame).unwrap();
            let expected = explicit.star_apparent_tt(astrometry, date, frame).unwrap();
            assert_eq!(actual, expected, "star={name} date={date:?}");
        }
    }
}
