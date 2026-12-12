use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApsisKind, ApsisSearchDirection, Ephemeris, Error, JplRelease, JulianDate, OrbitFrame,
    OrbitNodeKind, OrbitalSearchDirection, OsculatingOrbit,
};

const FRAMES: [OrbitFrame; 8] = [
    OrbitFrame::Icrf,
    OrbitFrame::J2000MeanEquator,
    OrbitFrame::J2000Ecliptic,
    OrbitFrame::MeanEquatorOfDate,
    OrbitFrame::TrueEquatorOfDate,
    OrbitFrame::MeanEclipticOfDate,
    OrbitFrame::TrueEclipticOfDate,
    OrbitFrame::Cirs,
];

#[derive(Clone, Copy)]
struct Query {
    body: i32,
    t: JulianDate,
    ut1: bool,
    task: Task,
}

#[derive(Clone, Copy)]
enum Task {
    Elements(usize),
    Apsis(ApsisKind, ApsisSearchDirection),
    Points(usize),
    Node(usize, OrbitNodeKind, OrbitalSearchDirection),
}

fn path(key: &str) -> PathBuf {
    std::env::var_os(key)
        .unwrap_or_else(|| panic!("set {key}"))
        .into()
}

fn opm2_files() -> [PathBuf; 11] {
    let bundle = path("DE442_OPM2_BUNDLE");
    [
        "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune",
        "pluto",
    ]
    .map(|name| bundle.join(format!("{name}.opm2")))
}

fn run_oracle(mode: &str, files: &[PathBuf], queries: &[Query]) -> Vec<Vec<f64>> {
    let mut input = String::new();
    for q in queries {
        let (d, f) = q.t.parts();
        let scale = if q.ut1 { 'U' } else { 'T' };
        let (op, arg, reverse) = match q.task {
            Task::Elements(i) => ('O', i, 0),
            Task::Points(i) => ('R', i, 0),
            Task::Node(i, kind, direction) => (
                'N',
                2 * i + usize::from(kind == OrbitNodeKind::Descending),
                usize::from(direction == OrbitalSearchDirection::Previous),
            ),
            Task::Apsis(kind, direction) => (
                'A',
                usize::from(kind == ApsisKind::Apocenter),
                usize::from(direction == ApsisSearchDirection::Previous),
            ),
        };
        writeln!(
            input,
            "{op} {scale} {} {d} {f:.17e} {arg} {reverse}",
            q.body
        )
        .unwrap();
    }
    let mut child = Command::new(path("LUNA_ORBITAL_ORACLE"))
        .arg(mode)
        .args(files)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    let stdout = std::str::from_utf8(&result.stdout).unwrap();
    assert_eq!(stdout.lines().count(), queries.len());
    stdout
        .lines()
        .map(|r| r.split_whitespace().map(|v| v.parse().unwrap()).collect())
        .collect()
}

fn orbital_fields(o: OsculatingOrbit) -> [f64; 14] {
    [
        f64::from(o.center_id),
        o.gravitational_parameter_au3_per_day2,
        o.semi_major_axis_au,
        o.eccentricity,
        o.inclination_rad,
        o.longitude_of_ascending_node_rad,
        o.argument_of_periapsis_rad,
        o.true_anomaly_rad,
        o.mean_anomaly_rad.unwrap(),
        o.periapsis_distance_au,
        o.apoapsis_distance_au.unwrap(),
        o.osculating_period_days.unwrap(),
        o.current_distance_au,
        o.radial_velocity_au_per_day,
    ]
}

fn unwrap_angle(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

fn compare_orbital_fields(q: Query, orbit: OsculatingOrbit, expected: &[f64]) -> (f64, usize) {
    assert_eq!(expected.len(), 14);
    let fields = orbital_fields(orbit);
    assert_eq!(fields[0], expected[0]);
    assert_eq!(orbit.center_id, if q.body == 301 { 399 } else { 10 });
    let mut angular_max = (0_f64, 0);
    for (i, (x, y)) in fields.into_iter().zip(expected).enumerate().skip(1) {
        let (error, tolerance) = if (4..=8).contains(&i) {
            let error = unwrap_angle(x - y).abs();
            if error > angular_max.0 {
                angular_max = (error, i);
            }
            (error, 1e-8)
        } else {
            ((x - y).abs(), 2e-11 * y.abs().max(1.0))
        };
        assert!(
            error < tolerance,
            "body {}, {:?}, field {i}: {x:e} vs {y:e}; diff {error:e}",
            q.body,
            q.t
        );
    }
    angular_max
}

#[test]
#[ignore = "requires a separately built C++ oracle and the bundled DE442 OPM2 parts"]
fn orbital_elements_and_apsides_match_cpp_on_the_same_opm2() {
    let files = opm2_files();
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let mut queries = Vec::new();
    for t in [2_300_100.25, 2_451_545.0, 2_460_415.5, 2_680_004.9] {
        let t = JulianDate::from_jd(t).unwrap();
        for body in [301, 399, 3, 1, 2, 4, 5, 6, 7, 8, 9] {
            for frame in 0..FRAMES.len() {
                queries.push(Query {
                    body,
                    t,
                    ut1: frame % 2 == 0,
                    task: Task::Elements(frame),
                });
            }
        }
    }
    let start = JulianDate::from_jd(2_460_415.5).unwrap();
    for body in [301, 399, 1, 2, 4, 5, 8] {
        for kind in [ApsisKind::Pericenter, ApsisKind::Apocenter] {
            for direction in [ApsisSearchDirection::Next, ApsisSearchDirection::Previous] {
                queries.push(Query {
                    body,
                    t: start,
                    ut1: body % 2 == 0,
                    task: Task::Apsis(kind, direction),
                });
            }
        }
    }
    let reference = run_oracle("opm2", &files, &queries);
    let (mut angles, mut dt_max, mut dr_max) = (0_f64, 0_f64, 0_f64);
    let (mut furthest_diff, mut worst_angle) = (None, None);
    for (q, row) in queries.into_iter().zip(reference) {
        assert_eq!(
            row[0], 0.0,
            "C++ status for body {} at {:?}: {row:?}",
            q.body, q.t
        );
        match q.task {
            Task::Points(_) | Task::Node(..) => unreachable!(),
            Task::Elements(i) => {
                let o = if q.ut1 {
                    eph.osculating_orbit_ut1(q.body, q.t, FRAMES[i])
                } else {
                    eph.osculating_orbit_tt(q.body, q.t, FRAMES[i])
                }
                .unwrap();
                let (error, field) = compare_orbital_fields(q, o, &row[1..]);
                if error > angles {
                    angles = error;
                    worst_angle = Some((q.body, q.t, FRAMES[i], field));
                }
            }
            Task::Apsis(kind, direction) => {
                let search = |e: &mut Ephemeris, t| {
                    if q.ut1 {
                        e.search_body_apsis_ut1(q.body, kind, t, direction)
                    } else {
                        e.search_body_apsis_tt(q.body, kind, t, direction)
                    }
                };
                let hit = search(&mut eph, q.t).unwrap().unwrap();
                assert_eq!(hit.center_id, row[1] as i32);
                assert_eq!(hit.time > q.t, direction == ApsisSearchDirection::Next);
                let dt = (hit.time.seconds_since(q.t) - row[2]).abs();
                let dr = (hit.distance_au - row[3]).abs();
                if dt > dt_max {
                    furthest_diff = Some((q.body, q.ut1, kind, direction));
                }
                dt_max = dt_max.max(dt);
                dr_max = dr_max.max(dr);
                assert!(
                    dt < 0.01 && dr < 1e-9,
                    "body {}, {kind:?} {direction:?}: {dt:e} s, {dr:e} au",
                    q.body
                );
                assert!((hit.radial_velocity_au_per_day - row[4]).abs() < 1e-10);
                let hs = 0.13 * 86_400.0;
                for side in [-1.0, 1.0] {
                    let t = hit.time.add_seconds(side * hs).unwrap();
                    let o = if q.ut1 {
                        eph.osculating_orbit_ut1(q.body, t, OrbitFrame::J2000Ecliptic)
                    } else {
                        eph.osculating_orbit_tt(q.body, t, OrbitFrame::J2000Ecliptic)
                    }
                    .unwrap();
                    assert_eq!(
                        o.radial_velocity_au_per_day.is_sign_positive(),
                        (side > 0.0) == (kind == ApsisKind::Pericenter)
                    );
                }
                if q.body == 301 {
                    let following = search(&mut eph, hit.time).unwrap().unwrap();
                    assert!(following.time.seconds_since(hit.time).abs() > 20.0 * 86_400.0);
                    assert_eq!(
                        following.time > hit.time,
                        direction == ApsisSearchDirection::Next
                    );
                }
            }
        }
    }
    println!("352 element sets, max angle {angles:e} rad ({worst_angle:?}); 28 apsides, max {dt_max:e} s ({furthest_diff:?}), distance {dr_max:e} au");
    assert!(matches!(
        eph.osculating_orbit_tt(499, start, OrbitFrame::Icrf),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.osculating_orbit_tt(10, start, OrbitFrame::Icrf),
        Err(Error::UnsupportedOrbitalBody(10))
    ));
    let outside = JulianDate::from_jd(2_100_000.0).unwrap();
    assert!(matches!(
        eph.search_body_apsis_tt(
            2,
            ApsisKind::Pericenter,
            outside,
            ApsisSearchDirection::Next
        ),
        Err(Error::OutOfCoverage(_))
    ));
}

#[test]
#[ignore = "requires a separately built C++ oracle and the bundled DE442 OPM2 parts"]
fn orbit_reference_points_match_cpp_on_the_same_opm2() {
    let files = opm2_files();
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let mut queries = Vec::new();
    for date in [2_300_100.25, 2_460_415.5] {
        let t = JulianDate::from_jd(date).unwrap();
        for body in [301, 399, 3, 1, 2, 4, 5, 6, 7, 8, 9] {
            for i in 0..FRAMES.len() {
                queries.push(Query {
                    body,
                    t,
                    ut1: i % 2 == 0,
                    task: Task::Points(i),
                });
            }
        }
    }
    let reference = run_oracle("opm2", &files, &queries);
    let mut worst = (0.0, None);
    for (q, row) in queries.into_iter().zip(reference) {
        assert_eq!(row[0], 0.0, "C++ status: {} {:?}: {row:?}", q.body, q.t);
        assert_eq!(row.len(), 32);
        let Task::Points(i) = q.task else {
            unreachable!()
        };
        let frame = FRAMES[i];
        let p = if q.ut1 {
            eph.orbit_reference_points_ut1(q.body, q.t, frame)
        } else {
            eph.orbit_reference_points_tt(q.body, q.t, frame)
        }
        .unwrap();
        assert_eq!(
            (p.body_id, p.center_id, p.frame),
            (q.body, row[1] as i32, frame)
        );
        assert_eq!(p.ascending_node.position_au[2], 0.0);
        assert_eq!(p.descending_node.position_au[2], 0.0);
        assert_eq!(p.ascending_node.latitude_rad, Some(0.0));
        assert_eq!(p.descending_node.latitude_rad, Some(0.0));
        assert!(
            (p.second_focus.distance_au - (p.apoapsis.distance_au - p.periapsis.distance_au)).abs()
                < 1e-13
        );
        for ((label, point), expected) in [
            ("ascending node", p.ascending_node),
            ("descending node", p.descending_node),
            ("periapsis", p.periapsis),
            ("apoapsis", p.apoapsis),
            ("second focus", p.second_focus),
        ]
        .into_iter()
        .zip(row[2..].chunks_exact(6))
        {
            let dx = point
                .position_au
                .into_iter()
                .zip(expected)
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt();
            if dx > worst.0 {
                worst = (dx, Some((q.body, q.t, frame, label)));
            }
            assert!(dx < 2e-9, "body {}, {frame:?}, {label}: {dx:e} au", q.body);
            assert!(unwrap_angle(point.longitude_rad.unwrap() - expected[3]).abs() < 1e-8);
            assert!((point.latitude_rad.unwrap() - expected[4]).abs() < 1e-8);
            assert!((point.distance_au - expected[5]).abs() < 2e-9);
        }
    }
    let inside = JulianDate::from_jd(2_460_415.5).unwrap();
    let outside = JulianDate::from_jd(2_100_000.0).unwrap();
    assert!(matches!(
        eph.orbit_reference_points_tt(499, inside, OrbitFrame::Icrf),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.orbit_reference_points_ut1(301, outside, OrbitFrame::Icrf),
        Err(Error::OutOfCoverage(_))
    ));
    println!(
        "176 sets of 5 reference points: max position {:.5e} au ({:?})",
        worst.0, worst.1
    );
}

#[test]
#[ignore = "requires a separately built C++ oracle and the bundled DE442 OPM2 parts"]
fn orbit_plane_crossings_match_cpp_on_the_same_opm2() {
    let files = opm2_files();
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let start = JulianDate::from_jd(2_460_415.5).unwrap();
    let older = JulianDate::from_jd(2_300_100.25).unwrap();
    let mut queries = Vec::new();
    for t in [older, start] {
        for body in [301, 1, 4, 5] {
            for i in 0..FRAMES.len() {
                for kind in [OrbitNodeKind::Ascending, OrbitNodeKind::Descending] {
                    for dir in [
                        OrbitalSearchDirection::Next,
                        OrbitalSearchDirection::Previous,
                    ] {
                        queries.push(Query {
                            body,
                            t,
                            ut1: (i % 2 == 0) == (kind == OrbitNodeKind::Ascending),
                            task: Task::Node(i, kind, dir),
                        });
                    }
                }
            }
        }
    }
    let reference = run_oracle("opm2", &files, &queries);
    let (mut time_max, mut angle_max, mut distance_max) = (0_f64, 0_f64, 0_f64);
    let mut checked_mars_stall = false;
    for (q, row) in queries.into_iter().zip(reference) {
        let Task::Node(i, kind, direction) = q.task else {
            unreachable!()
        };
        let frame = FRAMES[i];
        assert_eq!(
            row[0], 0.0,
            "C++ status: {} {:?} {frame:?} {row:?}",
            q.body, q.t
        );
        assert_eq!(row.len(), 5);
        let search = |e: &mut Ephemeris, t| {
            if q.ut1 {
                e.search_body_plane_node_ut1(q.body, kind, t, frame, direction)
            } else {
                e.search_body_plane_node_tt(q.body, kind, t, frame, direction)
            }
        };
        let hit = search(&mut eph, q.t).unwrap().unwrap();
        assert_eq!(
            (hit.body_id, hit.center_id, hit.frame, hit.kind),
            (q.body, row[1] as i32, frame, kind)
        );
        assert_eq!(hit.time > q.t, direction == OrbitalSearchDirection::Next);
        let dt = (hit.time.seconds_since(q.t) - row[2]).abs();
        let angle = unwrap_angle(hit.reference_plane_angle_rad - row[3]).abs();
        let dr = (hit.distance_au - row[4]).abs();
        time_max = time_max.max(dt);
        angle_max = angle_max.max(angle);
        distance_max = distance_max.max(dr);
        assert!(
            dt < 0.0002 && angle < 2e-10 && dr < 1e-11,
            "body {}, {:?} {frame:?} {kind:?} {direction:?}: {dt:e} s, {angle:e} rad, {dr:e} au",
            q.body,
            q.t
        );
        if q.body == 301 && frame == OrbitFrame::TrueEclipticOfDate {
            let following = search(&mut eph, hit.time).unwrap().unwrap();
            assert!(following.time.seconds_since(hit.time).abs() > 20.0 * 86_400.0);
            assert_eq!(
                following.time > hit.time,
                direction == OrbitalSearchDirection::Next
            );
        }
        if q.body == 4
            && q.t == start
            && frame == OrbitFrame::J2000MeanEquator
            && kind == OrbitNodeKind::Ascending
            && direction == OrbitalSearchDirection::Previous
        {
            assert!(!q.ut1);
            let expected = JulianDate::from_parts(2_459_794, 0.628_347_972_542_810_9).unwrap();
            assert!(hit.time.seconds_since(expected).abs() <= 1e-9 * 86_400.0);
            checked_mars_stall = true;
        }
    }
    assert!(checked_mars_stall);
    assert!(matches!(
        eph.search_body_plane_node_tt(
            499,
            OrbitNodeKind::Ascending,
            start,
            OrbitFrame::Icrf,
            OrbitalSearchDirection::Next
        ),
        Err(Error::MissingTarget(499))
    ));
    let outside = JulianDate::from_jd(2_100_000.0).unwrap();
    assert!(matches!(
        eph.search_body_plane_node_ut1(
            301,
            OrbitNodeKind::Ascending,
            outside,
            OrbitFrame::Icrf,
            OrbitalSearchDirection::Previous
        ),
        Err(Error::OutOfCoverage(_))
    ));
    println!(
        "256 nodes: max time {time_max:e} s, angle {angle_max:e} rad, distance {distance_max:e} au"
    );
}

#[test]
#[ignore = "requires the original DE442 BSP and a separately built C++ oracle"]
fn physical_mercury_matches_cpp_on_the_same_spk() {
    let files = [path("DE442_BSP")];
    let mut eph = Ephemeris::load_spk(&files[0], JplRelease::De442).unwrap();
    let start = JulianDate::from_jd(2_460_415.5).unwrap();
    let q = Query {
        body: 199,
        t: start,
        ut1: false,
        task: Task::Elements(2),
    };
    let node_query = Query {
        task: Task::Node(2, OrbitNodeKind::Descending, OrbitalSearchDirection::Next),
        ..q
    };
    let result = run_oracle("spk", &files, &[q, node_query]);
    assert_eq!(result[0][0], 0.0);
    let orbit = eph
        .osculating_orbit_tt(199, start, OrbitFrame::J2000Ecliptic)
        .unwrap();
    compare_orbital_fields(q, orbit, &result[0][1..]);
    assert_eq!(orbit.body_id, 199);
    let hit = eph
        .search_body_plane_node_tt(
            199,
            OrbitNodeKind::Descending,
            start,
            OrbitFrame::J2000Ecliptic,
            OrbitalSearchDirection::Next,
        )
        .unwrap()
        .unwrap();
    assert_eq!(result[1][0], 0.0);
    assert_eq!((hit.body_id, hit.center_id), (199, 10));
    assert!((hit.time.seconds_since(start) - result[1][2]).abs() < 0.0002);
}
