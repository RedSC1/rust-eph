use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{Ephemeris, Error, JplRelease, JulianDate, NutationModel, PrecessionModel};

#[derive(Clone, Copy, Debug)]
enum Task {
    Ut1,
    Tt,
    Local(f64),
}

fn midnight_day(t: JulianDate) -> i64 {
    let (day, fraction) = t.parts();
    day - i64::from(fraction < 0.5)
}

fn angle_difference(a: f64, b: f64) -> f64 {
    (a - b + PI).rem_euclid(TAU) - PI
}

#[test]
#[ignore = "requires the bundled DE442 OPM2 and a separately built Taiyin oracle"]
fn solar_time_matches_taiyin_on_the_same_opm2() {
    let bundle =
        PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
    let files = ["sun", "emb", "moon"].map(|name| bundle.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let models = [
        (PrecessionModel::Vondrak2011, NutationModel::Iau2000B),
        (PrecessionModel::Iau2006, NutationModel::Iau2000A),
        (PrecessionModel::Iau2000, NutationModel::Iau2000B),
        (PrecessionModel::Iau1976, NutationModel::Iau1980),
        (PrecessionModel::Newcomb1895, NutationModel::Iau2000B),
    ];
    let mut queries = Vec::new();
    for i in 0..models.len() {
        for (day, f) in [
            (2_300_100, 0.25),
            (2_451_545, 0.0),
            (2_460_251, 0.499_999_9), // Northern autumn, positive equation.
            (2_460_310, 0.500_000_1), // Northern winter, negative equation.
            (2_680_004, 0.9),
        ] {
            let t = JulianDate::from_parts(day, f).unwrap();
            queries.push((i, t, Task::Ut1));
            queries.push((i, t, Task::Tt));
            if day == 2_460_251 || day == 2_460_310 {
                for longitude_deg in [-180.0_f64, -73.987_41, 0.0, 120.0, 180.0] {
                    queries.push((i, t, Task::Local(longitude_deg.to_radians())));
                }
            }
        }
    }
    let mut input = String::new();
    for (model, t, task) in &queries {
        let (day, f) = t.parts();
        let (op, longitude) = match task {
            Task::Ut1 => ('U', 0.0),
            Task::Tt => ('T', 0.0),
            Task::Local(longitude) => ('L', *longitude),
        };
        writeln!(input, "{model} {op} {day} {f:.17e} {longitude:.17e}").unwrap();
    }
    let oracle = std::env::var_os("LUNA_SOLAR_TIME_ORACLE").expect("set LUNA_SOLAR_TIME_ORACLE");
    let mut child = Command::new(oracle)
        .arg(&bundle)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    writer.join().unwrap().unwrap();
    let stdout = std::str::from_utf8(&output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), queries.len());

    let (mut equation_max, mut local_max, mut roundtrip_max) = (0_f64, 0_f64, 0_f64);
    let (mut moved_to_previous, mut moved_to_next) = (false, false);
    for ((i, t, task), line) in queries.into_iter().zip(stdout.lines()) {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|n| n.parse().unwrap())
            .collect();
        assert_eq!(row[0], 0.0, "Taiyin status: {:?} {t:?} {task:?}", models[i]);
        eph.set_precession_model(models[i].0);
        eph.set_nutation_model(models[i].1);
        match task {
            Task::Ut1 | Task::Tt => {
                let r = match task {
                    Task::Ut1 => eph.equation_of_time_ut1(t),
                    _ => eph.equation_of_time_tt(t),
                }
                .unwrap();
                let diff = (r.equation_seconds - row[3]).abs();
                equation_max = equation_max.max(diff);
                assert!(
                    diff < 5e-6,
                    "{:?}, {task:?} {t:?}: {r:?} {row:?}",
                    models[i]
                );
                assert!((r.ut1.seconds_since(t) - row[1]).abs() < 1e-6);
                assert!((r.tt.seconds_since(t) - row[2]).abs() < 1e-6);
                assert!(angle_difference(r.apparent_sun_right_ascension_rad, row[4]).abs() < 2e-10);
                assert!(angle_difference(r.gast_rad, row[5]).abs() < 3e-10);
                let from_tt = eph.equation_of_time_tt(r.tt).unwrap();
                let from_ut1 = eph.equation_of_time_ut1(r.ut1).unwrap();
                assert!((from_tt.equation_seconds - from_ut1.equation_seconds).abs() < 1e-7);
            }
            Task::Local(longitude) => {
                let local_apparent = eph.local_mean_to_apparent_solar_time(t, longitude).unwrap();
                let expected = JulianDate::from_parts(row[1] as i64, row[2]).unwrap();
                let diff = local_apparent.seconds_since(expected).abs();
                local_max = local_max.max(diff);
                assert!(diff < 5e-6, "{:?}, {t:?}, {longitude}: {diff:e}", models[i]);
                assert_eq!(row[3], 0.0, "Taiyin conversion back to local mean");
                let restored_mean = eph
                    .local_apparent_to_mean_solar_time(local_apparent, longitude)
                    .unwrap();
                let roundtrip = restored_mean.seconds_since(t).abs();
                roundtrip_max = roundtrip_max.max(roundtrip);
                assert!(roundtrip < 1e-6);
                let from_cpp = eph
                    .local_apparent_to_mean_solar_time(expected, longitude)
                    .unwrap();
                assert!((from_cpp.seconds_since(t) - row[4]).abs() < 5e-6);
                moved_to_previous |= midnight_day(local_apparent) < midnight_day(t);
                moved_to_next |= midnight_day(local_apparent) > midnight_day(t);
            }
        }
    }
    assert!(moved_to_previous && moved_to_next);
    println!("50 equations, max {equation_max:e} s; 50 local clock pairs, max {local_max:e} s, Rust round trip {roundtrip_max:e} s");

    let inside = JulianDate::from_parts(2_460_310, 0.5).unwrap();
    let outside = JulianDate::from_parts(2_100_000, 0.5).unwrap();
    assert!(matches!(
        eph.equation_of_time_ut1(outside),
        Err(Error::OutOfCoverage(_))
    ));
    assert!(matches!(
        eph.local_mean_to_apparent_solar_time(inside, f64::NAN),
        Err(Error::InvalidSolarTimeLongitude)
    ));
    assert!(matches!(
        eph.local_apparent_to_mean_solar_time(inside, PI + 0.01),
        Err(Error::InvalidSolarTimeLongitude)
    ));
}
