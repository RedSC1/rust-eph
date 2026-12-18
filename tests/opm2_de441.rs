use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{ApparentFrame, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate};

fn shard() -> Vec<PathBuf> {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"));
    [
        "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune",
        "pluto",
    ]
    .into_iter()
    .map(|name| root.join(format!("{name}.opm2")))
    .collect()
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard"]
fn horizontal_projection_matches_the_framed_apparent_place() {
    let mut eph = Ephemeris::load_opm2_parts(shard(), JplRelease::De441).unwrap();
    let ut1 = JulianDate::from_jd(2_460_409.25).unwrap();
    let tt = eph.ut1_to_tt(ut1).unwrap();
    let site = GeodeticObserver::wgs84((-104.99_f64).to_radians(), 39.74_f64.to_radians(), 1609.0);
    let gast = eph.greenwich_apparent_sidereal_time(ut1, tt);
    let (sin_lat, cos_lat) = site.latitude_rad.sin_cos();
    for body in [10, 301, 5] {
        let horiz = eph.horizontal_at(body, ut1, tt, site).unwrap();
        let framed = eph
            .topocentric_at(body, ut1, tt, site, ApparentFrame::TrueEquatorOfDate)
            .unwrap();
        let hour_angle = gast + site.longitude_rad - framed.longitude_rad;
        let (sin_dec, cos_dec) = framed.latitude_rad.sin_cos();
        let altitude = (sin_lat * sin_dec + cos_lat * cos_dec * hour_angle.cos()).asin();
        assert!((horiz.altitude_rad - altitude).abs() < 2.0e-14);
        assert_eq!(horiz.distance_km, framed.distance_km);
        assert_eq!(horiz.light_time_seconds, framed.light_time_seconds);
    }
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard and the separately built C++ oracle"]
fn same_opm2_files_match_cpp_including_internal_seams() {
    let paths = shard();
    let mut eph = Ephemeris::load_opm2_parts(&paths, JplRelease::De441).unwrap();
    let mut input = String::new();
    let mut epochs: Vec<_> = (0..=256)
        .map(|i| 2_389_000.0 + 815.53 * f64::from(i))
        .collect();
    epochs.push(2_451_545.0);
    let mut times: Vec<_> = epochs
        .into_iter()
        .map(|v| JulianDate::from_jd(v).unwrap())
        .collect();
    // Native grids from the 600-year shard that contains J2000.
    for (origin, step) in [
        (-3_099_979.465529, 87.969349505206),
        (-3_099_988.6648125756, 27.554538221087),
        (-3_100_455.499990447, 4000.0),
    ] {
        let index = ((2_451_545.0_f64 - origin) / step).floor();
        let seam = JulianDate::from_jd(index.mul_add(step, origin)).unwrap();
        for dt in [-0.125, -0.0001, 0.0, 0.0001, 0.125] {
            times.push(seam.add_seconds(dt).unwrap());
        }
    }
    let pairs = [
        (10, 0),
        (3, 0),
        (301, 399),
        (1, 10),
        (2, 10),
        (4, 0),
        (5, 0),
        (6, 0),
        (7, 0),
        (8, 0),
        (9, 0),
        (399, 0),
        (301, 0),
        (1, 399),
        (2, 399),
        (8, 399),
        (8, 10),
    ];
    let mut states = Vec::new();
    for (target, center) in pairs {
        for &t in &times {
            let (day, fraction) = t.parts();
            writeln!(input, "{target} {center} {day} {fraction:.17e}").unwrap();
            let state = eph
                .state_tdb_jd(target, center, t)
                .unwrap_or_else(|e| panic!("{target}/{center} at {t:?}: {e}"));
            assert_eq!(
                eph.position_tdb_jd(target, center, t).unwrap(),
                state.position_km,
                "position-only {target}/{center} at {t:?}"
            );
            states.push((target, center, t, state));
        }
    }
    let mut child =
        Command::new(std::env::var_os("LUNA_OPM2_ORACLE").expect("set LUNA_OPM2_ORACLE"))
            .args(&paths)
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
    assert_eq!(stdout.lines().count(), states.len());
    let (mut p_max, mut v_max) = (0_f64, 0_f64);
    for ((target, center, t, state), row) in states.iter().zip(stdout.lines()) {
        let expected = row
            .split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(expected.len(), 6);
        let norm = |values: [f64; 3], offset: usize| {
            (0..3)
                .map(|i| (values[i] - expected[offset + i]).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        let p = norm(state.position_km, 0);
        let v = norm(state.velocity_km_s, 3);
        p_max = p_max.max(p);
        v_max = v_max.max(v);
        assert!(
            p < 1e-5 && v < 1e-10,
            "{target}/{center} at {t:?}: {p:e} km, {v:e} km/s"
        );
    }
    println!(
        "{} same-file OPM2 states: max {p_max:e} km, {v_max:e} km/s",
        states.len()
    );

    let tt = JulianDate::from_jd(2_451_545.0).unwrap();
    let moon = eph.apparent_tt(301, tt).unwrap();
    assert!((350_000.0..410_000.0).contains(&moon.distance_km));
    assert!(matches!(
        eph.state(499, 399, 0.0),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.state_tdb_jd(8, 0, JulianDate::from_jd(2_000_000.0).unwrap()),
        Err(Error::OutOfCoverage(8))
    ));
    let mut only_moon = Ephemeris::load_opm2(&paths[2], JplRelease::De441).unwrap();
    assert!(only_moon.state(301, 399, 0.0).is_ok());
    assert!(matches!(
        only_moon.state(301, 0, 0.0),
        Err(Error::MissingTarget(3))
    ));
}
