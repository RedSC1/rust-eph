use super::*;
use rust_eph::{
    load_with_options, Error, FileType, HouseGeometry, HousePositionOptions, KeplerFile,
    LoadOptions, ObservedMotion, ObservedOptions, StarTarget,
};
use std::{f64::consts::TAU, fmt::Write as _};

const OPT_IN: HousePositionOptions = HousePositionOptions {
    allow_koch_approximation: true,
};
const FIXTURE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/crate-orbit.tke1"
);

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin position-map oracle"]
fn koch_explicit_limits_and_strict_placidus_match_taiyin() {
    let mut queries = Vec::new();
    let mut input = String::new();
    for (phi, lon, lat) in [
        (40.0_f64, 120.0_f64, 15.0_f64),
        (75.0, 120.0, 15.0),
        (75.0, 210.0, -30.0),
        (75.0, 5.0, 45.0),
        (-75.0, 120.0, -55.0),
    ] {
        let (armc, eps) = (0.0, 23.44_f64.to_radians());
        let (phi, lon, lat) = (phi.to_radians(), lon.to_radians(), lat.to_radians());
        let g = HouseGeometry::from_armc(armc, phi, eps).unwrap();
        for (system, koch) in [(HouseSystem::Koch, 1), (HouseSystem::Placidus, 0)] {
            for opts in [HousePositionOptions::default(), OPT_IN] {
                writeln!(
                    input,
                    "Q 0 0 {armc} {phi} {eps} {lon} {lat} {koch} {}",
                    u8::from(opts.allow_koch_approximation)
                )
                .unwrap();
                queries.push((
                    system,
                    g.geometric_position_with_options(system, lon, lat, opts),
                ));
            }
        }
        let strict = g.geometric_position(HouseSystem::Koch, lon, lat);
        assert_eq!(strict.is_ok(), queries[queries.len() - 4].1.is_ok());
    }
    let cpp = reference(&input);
    assert_eq!(cpp.len(), queries.len());
    let (mut approximated, mut undefined, mut exact) = (0, 0, 0);
    for ((system, rust), row) in queries.into_iter().zip(cpp) {
        match rust {
            Ok(v) => {
                assert_eq!(row[0], 0.0);
                assert_eq!(v.used_koch_approximation, row[1] != 0.0);
                if v.used_koch_approximation {
                    assert_eq!(system, HouseSystem::Koch);
                    approximated += 1;
                } else {
                    exact += 1;
                }
                diff(v.position.continuous(), row[2], 1e-12, "fractional house");
            }
            Err(Error::UndefinedHouse(s)) => {
                assert_eq!(s, system);
                assert!(row[0] < 0.0);
                undefined += 1;
            }
            other => panic!("{other:?}"),
        }
    }
    assert!(approximated > 0 && exact > 0 && undefined > 0);
}

#[test]
fn tke1_mount_roundtrips_and_rejects_invalid_coverage() {
    let file = KeplerFile::load_tke1(FIXTURE).unwrap();
    assert_eq!(
        (file.target_id(), file.center_id(), file.method_id()),
        (2_000_001, 10, 3001)
    );
    let id = "tke1-compat-fixture";
    load_with_options(FIXTURE, FileType::Tke1, LoadOptions { id: Some(id) }).unwrap();
    let mut eph = Ephemeris::from_source(id).unwrap();
    let (start, end) = file.coverage();
    for epoch in [start, jd(2451550, 0.0), end] {
        let exact = file.state_tdb_jd(epoch).unwrap();
        assert_eq!(
            exact,
            eph.state_from(id, file.target_id(), file.center_id(), epoch)
                .unwrap()
        );
    }
    for epoch in [
        start.add_seconds(-0.001).unwrap(),
        end.add_seconds(0.001).unwrap(),
    ] {
        assert!(matches!(
            eph.state_from(id, file.target_id(), file.center_id(), epoch),
            Err(Error::OutOfCoverage(2_000_001))
        ));
    }
    let file_text = include_str!("../fixtures/crate-orbit.tke1");
    for bad in [
        file_text.replace(
            "element.0.jd_tdb_start = 2451550",
            "element.0.jd_tdb_start = 2451551",
        ),
        file_text.replace("frame_id = 1", "frame_id = 2"),
        file_text.replace("element_count = 2", "element_count = 0"),
        file_text.replace("0.092", "1.092"),
    ] {
        assert!(matches!(
            KeplerFile::from_tke1(&bad),
            Err(Error::InvalidTke1(_))
        ));
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin position-map oracle"]
fn tke1_matches_taiyin_on_both_sides_of_an_element_change() {
    let file = KeplerFile::load_tke1(FIXTURE).unwrap();
    let breakpoint = jd(2451550, 0.0);
    let epochs = [
        jd(2451545, 0.),
        breakpoint.add_seconds(-0.001).unwrap(),
        breakpoint,
        breakpoint.add_seconds(0.001).unwrap(),
        jd(2451555, 0.0),
        jd(2451555, 0.1),
    ];
    let mut input = String::new();
    for epoch in epochs {
        let (day, frac) = epoch.parts();
        writeln!(input, "F {day} {frac:.17e} {FIXTURE}").unwrap();
    }
    let cpp = reference(&input);
    assert_eq!(cpp.len(), epochs.len());
    for (epoch, row) in epochs.into_iter().zip(cpp) {
        if row[0] == 0.0 {
            assert!(matches!(
                file.state_tdb_jd(epoch),
                Err(Error::OutOfCoverage(_))
            ));
        } else {
            let (state, acc) = file.state_with_acceleration_tdb_jd(epoch).unwrap();
            vector_diff(state, &row[1..], 5e-15, 5e-17, "TKE1");
            for (i, a) in acc.into_iter().enumerate() {
                diff(a / AU * DAY.powi(2), row[i + 7], 5e-18, "TKE1 acceleration");
            }
        }
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin position-map oracle"]
fn planet_barycenter_opt_in_matches_taiyin_and_keeps_exact_targets() {
    let mut eph = source();
    let tt = jd(2460409, 0.25);
    let frame = ApparentFrame::Icrf;
    let options = PositionOptions::default();
    assert!(matches!(
        eph.position_tt_with_options(499, tt, frame, options),
        Err(Error::MissingTarget(499))
    ));
    let position = eph
        .position_tt_allow_barycenter_approximation(499, tt, frame, options)
        .unwrap();
    let state = eph
        .state_tt_allow_barycenter_approximation(499, tt, frame, options)
        .unwrap();
    assert!(position.used_barycenter_approximation && state.used_barycenter_approximation);
    assert_eq!(position.evaluated_target_id, 4);
    assert_eq!(state.evaluated_target_id, 4);
    assert_eq!(
        state.value,
        eph.state_tt_with_position_options(4, tt, frame, options)
            .unwrap()
    );
    let exact = eph
        .position_tt_allow_barycenter_approximation(301, tt, frame, options)
        .unwrap();
    assert!(!exact.used_barycenter_approximation);
    assert_eq!(exact.evaluated_target_id, 301);
    let cpp = reference("Y 2460409 0.25 499 0\nY 2460409 0.25 499 1024\nY 2460409 0.25 301 1024\n");
    assert!(cpp[0][0] < 0.0);
    assert_eq!(&cpp[1][..2], &[0.0, 1.0]);
    assert_eq!(&cpp[2][..2], &[0.0, 0.0]);
    vector_diff(
        state.value,
        &cpp[1][2..],
        4e-13,
        3e-11,
        "Mars barycentric substitute",
    );
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the Taiyin position-map oracle"]
fn observed_body_and_star_batches_match_taiyin() {
    let mut eph = source();
    let ut1 = jd(2460409, 0.25);
    let site = GeodeticObserver::wgs84((-96.8_f64).to_radians(), 32.8_f64.to_radians(), 180.);
    let options = ObservedOptions::default();
    let bodies = [10, 67_890, 301, 4];
    let rows = eph
        .observed_motions_ut1(&bodies, ut1, site, options)
        .unwrap();
    let catalog = StarCatalog::load_tsc1(catalog_path()).unwrap();
    let stars = ["Spica", "Sirius", "Aldebaran"];
    let targets = stars.map(|s| StarTarget::Astrometry(catalog.find(s).unwrap().astrometry));
    let sr = eph
        .star_observed_motions_ut1(
            &targets,
            ut1,
            site,
            StarMotionOptions::default(),
            Refraction::None,
        )
        .unwrap();
    // The native C++ batch rejects unknown IDs as invalid input to the
    // whole batch. The Rust batch preserves its standard per-row errors.
    let cpp = reference("V 2460409 0.25 -96.8 32.8 180 3 10 301 4\nv 2460409 0.25 -96.8 32.8 180 3 Spica Sirius Aldebaran\n");
    let compare = |rust: ObservedMotion, row: &[f64]| {
        assert_eq!(row[0], 0.0);
        diff(
            wrap(rust.horizontal.azimuth_rad.unwrap() - row[1], TAU),
            0.0,
            2e-9,
            "azimuth",
        );
        diff(rust.horizontal.altitude_rad, row[2], 2e-9, "altitude");
        diff(
            rust.rates.azimuth_rad_per_day.unwrap(),
            row[3],
            2e-7,
            "azimuth rate",
        );
        diff(
            rust.rates.altitude_rad_per_day.unwrap(),
            row[4],
            2e-7,
            "altitude rate",
        );
    };
    assert_eq!(cpp.len(), 8);
    assert_eq!([cpp[0][0], cpp[4][0]], [0.0, 0.0]);
    let mut body_oracle = cpp[1..4].iter();
    for (row, body) in rows.into_iter().zip(bodies) {
        match row {
            Ok(row) => {
                assert_eq!(
                    row,
                    eph.observed_motion_ut1(body, ut1, site, options).unwrap()
                );
                compare(row, body_oracle.next().unwrap());
            }
            Err(Error::MissingTarget(67_890)) => assert_eq!(body, 67_890),
            other => panic!("{other:?}"),
        }
    }
    assert!(body_oracle.next().is_none());
    for (row, p) in sr.into_iter().zip(&cpp[5..]) {
        compare(row.unwrap(), p);
    }
}
