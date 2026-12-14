use std::{
    io::Write,
    path::PathBuf,
    process::{Command, Stdio},
};

use rust_eph::{
    register_orbit, ApparentCorrections, ApparentFrame, Ephemeris, GeodeticObserver, JplRelease,
    JulianDate, NutationModel, PrecessionModel, StarAstrometry, State,
};

const FRAMES: [ApparentFrame; 8] = [
    ApparentFrame::Icrf,
    ApparentFrame::TrueEquatorOfDate,
    ApparentFrame::TrueEclipticOfDate,
    ApparentFrame::J2000MeanEquator,
    ApparentFrame::J2000Ecliptic,
    ApparentFrame::MeanEquatorOfDate,
    ApparentFrame::MeanEclipticOfDate,
    ApparentFrame::Cirs,
];

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn error(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

#[test]
fn frame_ids_rotation_cache_and_position_entry_points_agree() {
    const SOURCE: &str = "apparent_frame_example";
    let j2000 = JulianDate::from_parts(2_451_545, 0.0).unwrap();
    let tt = JulianDate::from_parts(2_460_409, 0.25).unwrap();
    let bounds = (
        tt.add_seconds(-10_000.0).unwrap(),
        tt.add_seconds(10_000.0).unwrap(),
    );
    for (id, position) in [
        (10, [1.0e6, 2.0e6, -1.0e6]),
        (399, [1.5e8, 1.0e7, 4.0e6]),
        (4, [-1.8e8, 5.0e7, 1.0e6]),
    ] {
        register_orbit(
            SOURCE,
            id,
            0,
            bounds,
            move |_| Ok(position),
            |_| Ok([0.0; 3]),
        )
        .unwrap();
    }
    let mut eph = Ephemeris::from_source(SOURCE).unwrap();
    let star = StarAstrometry {
        right_ascension_rad: 3.5,
        declination_rad: 0.5,
        pm_ra_cos_dec_mas_per_year: 0.0,
        pm_dec_mas_per_year: 0.0,
        parallax_mas: 300.0,
        radial_velocity_km_s: 0.0,
        reference_tdb: j2000,
    };
    let site = GeodeticObserver::wgs84(1.0, 0.5, 0.0);
    let icrf = eph
        .apparent_tt_in_frame(4, tt, ApparentFrame::Icrf)
        .unwrap();
    let icrf_star = eph.star_apparent_tt(star, tt, ApparentFrame::Icrf).unwrap();
    let icrf_topo = eph
        .topocentric_at(4, tt, tt, site, ApparentFrame::Icrf)
        .unwrap();
    for (id, frame) in FRAMES.into_iter().enumerate() {
        assert_eq!(frame.taiyin_id(), id as i32);
        assert_eq!(ApparentFrame::from_taiyin_id(id as i32), Some(frame));
        let rotation = eph.apparent_frame_matrix_tt(tt, frame);
        for (i, row) in rotation.into_iter().enumerate() {
            for (j, other) in rotation.into_iter().enumerate() {
                assert!((dot(row, other) - f64::from(i == j)).abs() < 2e-14);
            }
        }
        for (base, actual) in [
            (icrf, eph.apparent_tt_in_frame(4, tt, frame).unwrap()),
            (icrf_star, eph.star_apparent_tt(star, tt, frame).unwrap()),
            (
                icrf_topo,
                eph.topocentric_at(4, tt, tt, site, frame).unwrap(),
            ),
        ] {
            let scale = base.distance_km;
            let rotated = rotation.map(|row| dot(row, base.position_km) / scale);
            assert!(error(&actual.position_km.map(|x| x / scale), &rotated) < 2e-15);
            assert_eq!(base.distance_km, actual.distance_km);
            assert_eq!(base.light_time_seconds, actual.light_time_seconds);
        }
    }
    assert_eq!(ApparentFrame::from_taiyin_id(8), None); // C++ custom slot, not a preset
    assert_eq!(
        eph.apparent_frame_matrix_tt(tt, ApparentFrame::J2000MeanEquator),
        eph.apparent_frame_matrix_tt(j2000, ApparentFrame::MeanEquatorOfDate),
    );
    assert_eq!(
        eph.apparent_frame_matrix_tt(tt, ApparentFrame::J2000Ecliptic),
        eph.apparent_frame_matrix_tt(j2000, ApparentFrame::MeanEclipticOfDate),
    );
    let mean = eph.apparent_frame_matrix_tt(tt, ApparentFrame::MeanEclipticOfDate);
    let cirs = eph.apparent_frame_matrix_tt(tt, ApparentFrame::Cirs);
    assert_eq!(
        cirs[2],
        eph.apparent_frame_matrix_tt(tt, ApparentFrame::TrueEquatorOfDate)[2]
    );
    eph.set_nutation_model(NutationModel::Iau2000A);
    assert_eq!(
        mean,
        eph.apparent_frame_matrix_tt(tt, ApparentFrame::MeanEclipticOfDate)
    );
    assert_ne!(cirs, eph.apparent_frame_matrix_tt(tt, ApparentFrame::Cirs));
    eph.set_precession_model(PrecessionModel::Iau1976);
    assert_ne!(
        mean,
        eph.apparent_frame_matrix_tt(tt, ApparentFrame::MeanEclipticOfDate)
    );
}

enum Reference {
    Matrix([[f64; 3]; 3]),
    State(State),
}

#[test]
#[ignore = "requires the DE441 OPM2 shard and Taiyin apparent observer oracle"]
fn apparent_frames_and_native_velocities_match_taiyin() {
    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mars", "venus"].map(|name| data.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let mut input = Vec::new();
    let mut results = Vec::new();
    for (p, n) in [
        (PrecessionModel::Vondrak2011, NutationModel::Iau2000B),
        (PrecessionModel::Iau2006, NutationModel::Iau2000A),
        (PrecessionModel::Iau1976, NutationModel::Iau1980),
        (PrecessionModel::Newcomb1895, NutationModel::Iau2000B),
        (PrecessionModel::Iau2000, NutationModel::Iau2000A),
        (PrecessionModel::Iau2000, NutationModel::Iau2000B),
        (PrecessionModel::Vondrak2011, NutationModel::Iau2000A),
    ] {
        eph.set_precession_model(p);
        eph.set_nutation_model(n);
        for (day, fraction) in [
            (990_575, 0.25),
            (2_378_497, 0.5),
            (2_451_545, 0.0),
            (2_460_409, 0.263),
            (2_597_640, 0.5),
            (3_182_030, 0.25),
            (5_373_485, 0.375),
        ] {
            let tt = JulianDate::from_parts(day, fraction).unwrap();
            for frame in FRAMES {
                let ask = |input: &mut Vec<u8>, target, observer| {
                    writeln!(
                        input,
                        "{target} {observer} {} {day} {fraction:.17e} {} {}",
                        frame.taiyin_id(),
                        p.taiyin_id(),
                        n.taiyin_id()
                    )
                    .unwrap();
                };
                ask(&mut input, -1, 0);
                results.push((
                    (p, n, day, frame, -1),
                    Reference::Matrix(eph.apparent_frame_matrix_tt(tt, frame)),
                ));
                if !(2_378_497..=2_597_640).contains(&day) {
                    continue;
                }
                for (target, observer) in [(301, 399), (10, 399), (2, 4)] {
                    ask(&mut input, target, observer);
                    let state = eph
                        .apparent_state_from_body_tt_in_frame_with_corrections(
                            target,
                            observer,
                            tt,
                            frame,
                            ApparentCorrections::default(),
                        )
                        .unwrap();
                    let p_only = eph
                        .apparent_from_body_tt(target, observer, tt, frame)
                        .unwrap();
                    assert!(error(&p_only.position_km, &state.position_km) < 1e-6);
                    results.push(((p, n, day, frame, target), Reference::State(state)));
                }
            }
        }
    }
    let mut proc = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg(data)
        .arg("--frames")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = proc.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let output = proc.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "C++ oracle {}", output.status);
    let output = String::from_utf8(output.stdout).unwrap();
    assert_eq!(output.lines().count(), results.len());
    let mut max_matrix = 0.0_f64;
    let mut max_position = 0.0_f64;
    let mut max_velocity = 0.0_f64;
    let mut matrices = 0;
    for ((label, value), row) in results.iter().zip(output.lines()) {
        let cpp: Vec<f64> = row.split_whitespace().map(|x| x.parse().unwrap()).collect();
        match value {
            Reference::Matrix(matrix) => {
                matrices += 1;
                assert_eq!(cpp.len(), 9);
                let err = matrix
                    .iter()
                    .flatten()
                    .zip(cpp)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0.0, f64::max);
                assert!(err < 2e-11, "{label:?}: matrix error {err}");
                max_matrix = max_matrix.max(err);
            }
            Reference::State(state) => {
                assert_eq!(cpp.len(), 6);
                let p = error(&state.position_km, &cpp[..3]);
                let v = error(&state.velocity_km_s, &cpp[3..]);
                assert!(p < 3e-4, "{label:?}: position {p:e} km");
                // In legacy CIRS the IAU 1982 sidereal angle subtracts two
                // wrapped angles. Taiyin's contracted GMST polynomial on
                // arm64 changes its +/-0.001-day rate at the rounding floor.
                // Rebuilding only that ERFA TU with contraction disabled
                // yields < 1e-9 km/s at every fixture. Keep a tight bound on
                // all the other frames and precession/nutation pairings.
                let legacy_cirs = label.0 == PrecessionModel::Iau1976
                    && label.1 == NutationModel::Iau1980
                    && label.3 == ApparentFrame::Cirs;
                let floor = if legacy_cirs { 2e-6 } else { 1e-8 };
                assert!(v < floor, "{label:?}: velocity {v:e} km/s");
                max_position = max_position.max(p);
                max_velocity = max_velocity.max(v);
            }
        }
    }
    println!("{matrices} rotations / {} states: max {max_matrix:.3e} matrix / {max_position:.3e} km / {max_velocity:.3e} km/s", results.len() - matrices);
}
