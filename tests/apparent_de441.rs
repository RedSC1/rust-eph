use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{ApparentFrame, Ephemeris, Error, JplRelease, JulianDate};

fn norm(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn position_and_direction_errors(a: [f64; 3], b: [f64; 3]) -> (f64, f64) {
    let p = norm(std::array::from_fn(|i| a[i] - b[i]));
    let (da, db) = (norm(a), norm(b));
    let chord = norm(std::array::from_fn(|i| a[i] / da - b[i] / db));
    let angle = (2.0 * (chord * 0.5).asin()).to_degrees() * 3_600_000.0;
    (p, angle)
}

#[test]
#[ignore = "needs the full DE441 BSP and a locally built Taiyin oracle"]
fn apparent_tt_and_ut1_against_taiyin() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let oracle = std::env::var_os("TAIYIN_ORACLE").expect("set TAIYIN_ORACLE");
    let mut luna = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let mut dates = vec![
        (-3_025_000, 0.95),
        (0, 0.314159),
        (1_400_000, 0.5),
        (2_299_160, 0.375),
        (2_299_161, 0.125),
        (2_414_000, 0.3),
        (2_434_379, 0.475),
        (2_437_666, 0.75),
        (2_451_545, 0.0),
        // Near the 2019 Mercury transit and 2024 total solar eclipse.
        (2_458_799, 0.137),
        (2_460_409, 0.26),
        (2_469_807, 0.625),
        // Year 10000: a frame using IAU 2006 obliquity here diverges from Vondrak.
        (5_373_484, 0.5),
        (7_900_000, 0.1),
    ];
    for i in 0..96 {
        dates.push((-3_050_000 + i * 115_100, 0.174 + (i % 17) as f64 / 20.0));
    }
    let targets = [10, 301, 199, 299, 4, 5, 6, 7, 8, 9];
    let mut queries = Vec::new();
    let mut input = String::new();
    for (day, fraction) in dates {
        let jd = JulianDate::from_parts(day, fraction).unwrap();
        let tt = luna.ut1_to_tt(jd).unwrap();
        assert!(luna.tt_to_ut1(tt).unwrap().seconds_since(jd).abs() <= 1e-7);
        for target in targets {
            for scale in ['T', 'U'] {
                writeln!(input, "{scale} {target} {day} {fraction:.17e}").unwrap();
                queries.push((scale, target, jd));
            }
        }
    }
    let mut child = Command::new(oracle)
        .arg(&bsp)
        .arg("apparent")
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
    let result = String::from_utf8(result.stdout).unwrap();
    assert_eq!(result.lines().count(), queries.len());
    let (mut max_p, mut max_angle, mut max_lt, mut max_dt, mut max_tidal_shift) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut maxima = [(0.0_f64, 0.0_f64); 2];
    for ((scale, target, jd), line) in queries.iter().copied().zip(result.lines()) {
        let exp: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(exp.len(), 12);
        assert!(exp.iter().all(|x| x.is_finite()));
        let actual = if scale == 'U' {
            let error = (luna.delta_t_seconds(jd) - exp[1]).abs();
            max_dt = max_dt.max(error);
            max_tidal_shift = max_tidal_shift.max((exp[1] - exp[0]).abs());
            assert!(error <= 1e-7, "Delta T at {jd:?}: {error:e} s");
            let apparent = luna.apparent_ut1(target, jd).unwrap();
            let tt = luna.ut1_to_tt(jd).unwrap();
            assert_eq!(apparent, luna.apparent_tt(target, tt).unwrap());
            apparent
        } else {
            luna.apparent_tt(target, jd).unwrap()
        };
        let (p, angle) =
            position_and_direction_errors(actual.position_km, [exp[2], exp[3], exp[4]]);
        let lt = (actual.light_time_seconds - exp[5]).abs();
        max_p = max_p.max(p);
        max_angle = max_angle.max(angle);
        max_lt = max_lt.max(lt);
        assert!(
            p < 1e-5 && angle < 1e-3 && lt < 1e-9,
            "{scale} {jd:?} target {target}: {p:e} km, {angle:e} mas, {lt:e} s"
        );
        for (i, frame) in [
            ApparentFrame::TrueEquatorOfDate,
            ApparentFrame::TrueEclipticOfDate,
        ]
        .into_iter()
        .enumerate()
        {
            let place = if scale == 'U' {
                luna.apparent_ut1_in_frame(target, jd, frame).unwrap()
            } else {
                luna.apparent_tt_in_frame(target, jd, frame).unwrap()
            };
            assert_eq!(place.frame, frame);
            assert_eq!(place.distance_km, actual.distance_km);
            assert_eq!(place.light_time_seconds, actual.light_time_seconds);
            assert!((0.0..std::f64::consts::TAU).contains(&place.longitude_rad));
            let (s, c) = place.longitude_rad.sin_cos();
            let (sb, cb) = place.latitude_rad.sin_cos();
            let as_cartesian = [c * cb, s * cb, sb].map(|v| v * place.distance_km);
            assert!(
                norm(std::array::from_fn(
                    |j| as_cartesian[j] - place.position_km[j]
                )) < place.distance_km * 3e-15
            );
            let offset = 6 + i * 3;
            let (p, angle) = position_and_direction_errors(
                place.position_km,
                [exp[offset], exp[offset + 1], exp[offset + 2]],
            );
            maxima[i].0 = maxima[i].0.max(p);
            maxima[i].1 = maxima[i].1.max(angle);
            // Matrix rounding scales with range; also check the direction
            // independently of the Cartesian distance tolerance.
            assert!(
                p < 1e-5 + 5e-15 * place.distance_km && angle < 1e-3,
                "{frame:?} {scale} {jd:?} target {target}: {p:e} km, {angle:e} mas"
            );
        }
    }
    assert!(max_tidal_shift > 50.0);
    println!("{} apparent places: max {max_p:.6e} km, {max_angle:.6e} mas, {max_lt:.6e} s light time; max delta T difference {max_dt:.6e} s", queries.len());
    println!("{} per of-date frame: true equator {:.6e} km / {:.6e} mas; true ecliptic {:.6e} km / {:.6e} mas", queries.len(), maxima[0].0, maxima[0].1, maxima[1].0, maxima[1].1);

    let j2000 = JulianDate::from_jd(2_451_545.0).unwrap();
    let near_start = j2000.add_seconds(-479_654_827_200.0 + 10.0).unwrap();
    // Reception is covered, but the Sun's emission epoch is not.
    assert!(matches!(
        luna.apparent_tt(10, near_start),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(matches!(
        luna.apparent_tt_in_frame(10, near_start, ApparentFrame::TrueEclipticOfDate),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(matches!(
        luna.apparent_tt(499, j2000),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        luna.apparent_tt(399, j2000),
        Err(Error::UndefinedDirection)
    ));
}
