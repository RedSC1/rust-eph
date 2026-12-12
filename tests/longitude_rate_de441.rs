use std::f64::consts::TAU;
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{ApparentFrame, Ephemeris, Error, JplRelease, JulianDate};

const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;

fn longitude(eph: &mut Ephemeris, target: i32, tt: JulianDate) -> f64 {
    eph.apparent_tt_in_frame(target, tt, ECLIPTIC)
        .unwrap()
        .longitude_rad
}

fn signed(longitude: f64) -> f64 {
    if longitude > TAU / 2.0 {
        longitude - TAU
    } else {
        longitude
    }
}

fn bracketed_zero(
    mut lo: JulianDate,
    mut hi: JulianDate,
    mut value: impl FnMut(JulianDate) -> f64,
) -> JulianDate {
    let sign = value(lo).is_sign_positive();
    assert_ne!(sign, value(hi).is_sign_positive());
    while hi.seconds_since(lo) > 0.05 {
        let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
        if value(mid).is_sign_positive() == sign {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap()
}

fn oracle_lines(input: String, bsp: &std::ffi::OsStr) -> String {
    let mut child = Command::new(std::env::var_os("TAIYIN_ORACLE").expect("set TAIYIN_ORACLE"))
        .arg(bsp)
        .arg("longitude-rate")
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
        "{}: {}",
        result.status,
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    String::from_utf8(result.stdout).unwrap()
}

#[test]
#[ignore = "needs the full DE441 BSP and a locally built Taiyin oracle"]
fn apparent_longitude_rate_against_taiyin() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let targets = [10, 301, 199, 299, 4, 5, 6, 7, 8, 9];
    let mut dates = vec![
        (-3_025_000, 0.95),
        (1_400_000, 0.5),
        (2_451_545, 0.0),
        (2_458_799, 0.137),
        (2_460_409, 0.26),
        (5_373_484, 0.5),
        (7_900_000, 0.1),
    ];
    for i in 0..96 {
        dates.push((-3_050_000 + i * 115_100, 0.174 + (i % 17) as f64 / 20.0));
    }
    let mut queries = Vec::new();
    for (day, fraction) in dates {
        let jd = JulianDate::from_parts(day, fraction).unwrap();
        for target in targets {
            for scale in ['T', 'U'] {
                queries.push((scale, target, jd, None));
            }
        }
    }

    // Bracket both Mercury stations in April 2024. Refine in Luna and check
    // Taiyin's rate independently on both sides and at the resulting root.
    for (lo, hi, positive_before) in [
        (2_460_399.5, 2_460_406.5, true),
        (2_460_422.5, 2_460_431.5, false),
    ] {
        let root = bracketed_zero(
            JulianDate::from_jd(lo).unwrap(),
            JulianDate::from_jd(hi).unwrap(),
            |tt| eph.apparent_longitude_rate_tt(199, tt).unwrap(),
        );
        let root_rate = eph.apparent_longitude_rate_tt(199, root).unwrap();
        assert!(root_rate.to_degrees().abs() < 1e-7);
        for (offset, positive) in [(-120.0, positive_before), (120.0, !positive_before)] {
            queries.push(('T', 199, root.add_seconds(offset).unwrap(), Some(positive)));
        }
        queries.push(('T', 199, root, None));
        let (day, fraction) = root.parts();
        println!("Mercury station JD(TT) {day}+{fraction:.10}, direct before: {positive_before}");
    }

    // Locate the Sun's increasing-longitude 2π -> 0 seam. Both query
    // centers here are close enough that their stencils cross the seam.
    let zero = bracketed_zero(
        JulianDate::from_jd(2_460_388.5).unwrap(),
        JulianDate::from_jd(2_460_390.5).unwrap(),
        |tt| signed(longitude(&mut eph, 10, tt)),
    );
    let before = zero.add_seconds(-15.0).unwrap();
    let after = zero.add_seconds(15.0).unwrap();
    assert!(longitude(&mut eph, 10, before).to_degrees() > 359.99);
    assert!(longitude(&mut eph, 10, after).to_degrees() < 0.01);
    for epoch in [before, zero, after] {
        queries.push(('T', 10, epoch, Some(true)));
    }

    let mut input = String::new();
    for &(scale, target, jd, _) in &queries {
        let (day, f) = jd.parts();
        writeln!(input, "{scale} {target} {day} {f:.17e}").unwrap();
    }
    let result = oracle_lines(input, &bsp);
    assert_eq!(result.lines().count(), queries.len());
    let mut max_error = 0.0_f64;
    let mut max_boundary_error = 0.0_f64;
    let total = queries.len();
    for ((scale, target, jd, positive), row) in queries.into_iter().zip(result.lines()) {
        let reference: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert_eq!(reference.len(), 2);
        assert!(reference.iter().all(|x| x.is_finite()));
        let tt = if scale == 'U' {
            eph.ut1_to_tt(jd).unwrap()
        } else {
            jd
        };
        let rate = eph.apparent_longitude_rate_tt(target, tt).unwrap();
        if scale == 'U' {
            assert_eq!(rate, eph.apparent_longitude_rate_ut1(target, jd).unwrap());
        }
        let lon_error = signed((longitude(&mut eph, target, tt) - reference[0]).rem_euclid(TAU));
        assert!(lon_error.abs() < 1e-9, "{target} {tt:?}: {lon_error:e} rad");
        let error = (rate - reference[1]).abs().to_degrees();
        max_error = max_error.max(error);
        assert!(error < 1e-7, "{target} {scale} {jd:?}: {error:e} deg/day");
        if let Some(positive) = positive {
            max_boundary_error = max_boundary_error.max(error);
            assert_eq!(rate.is_sign_positive(), positive);
            assert_eq!(reference[1].is_sign_positive(), positive);
        }
    }
    println!("{total} rates against Taiyin, max {max_error:.6e} deg/day; station and wrap sides max {max_boundary_error:.6e} deg/day");
}

#[test]
#[ignore = "needs the full DE441 BSP"]
fn longitude_rate_does_not_extrapolate_at_emission_coverage_edge() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let j2000 = JulianDate::from_jd(2_451_545.0).unwrap();
    let start_tt = j2000.add_seconds(-479_654_827_200.0).unwrap();
    // Find the first covered solar apparent position. Its reception epoch
    // is already in the kernel when the emission epoch enters coverage.
    let mut lo = start_tt.add_seconds(100.0).unwrap();
    let mut hi = start_tt.add_seconds(900.0).unwrap();
    assert!(matches!(
        eph.apparent_tt_in_frame(10, lo, ECLIPTIC),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(eph.apparent_tt_in_frame(10, hi, ECLIPTIC).is_ok());
    while hi.seconds_since(lo) > 1.0 {
        let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
        match eph.apparent_tt_in_frame(10, mid, ECLIPTIC) {
            Ok(_) => hi = mid,
            Err(Error::OutOfCoverage(10)) => lo = mid,
            other => panic!("unexpected result near the coverage edge: {other:?}"),
        }
    }
    assert!(eph.apparent_tt_in_frame(10, hi, ECLIPTIC).is_ok());
    assert!(eph.apparent_longitude_rate_tt(10, hi).is_ok());
    assert!(matches!(
        eph.apparent_longitude_rate_differential_tt(10, hi),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(eph
        .apparent_longitude_rate_tt(10, hi.add_seconds(61.0).unwrap())
        .is_ok());
    assert!(matches!(
        eph.apparent_longitude_rate_tt(499, j2000),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.apparent_longitude_rate_tt(399, j2000),
        Err(Error::UndefinedDirection)
    ));
}
