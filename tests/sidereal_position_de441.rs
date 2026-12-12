use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use rust_eph::{ApparentFrame, Ayanamsha, Ephemeris, Error, HouseSystem, JplRelease, JulianDate};

const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;

fn angular_difference(a: f64, b: f64) -> f64 {
    (a - b + PI).rem_euclid(TAU) - PI
}

fn bracketed_zero(
    mut lo: JulianDate,
    mut hi: JulianDate,
    mut f: impl FnMut(JulianDate) -> f64,
) -> JulianDate {
    let positive = f(lo).is_sign_positive();
    assert_ne!(positive, f(hi).is_sign_positive());
    while hi.seconds_since(lo) > 0.05 {
        let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
        if f(mid).is_sign_positive() == positive {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap()
}

#[test]
#[ignore = "requires DE441 and the sidereal position oracle with Swiss .se3 data and sefstars.txt"]
fn sidereal_position_and_speed_against_taiyin_and_swiss() {
    use Ayanamsha::*;
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let j2000 = JulianDate::from_jd(2_451_545.0).unwrap();
    let models = [
        (0, FaganBradley),
        (1, Lahiri),
        (3, Raman),
        (5, Krishnamurti),
        (17, GalacticCenter0Sagittarius),
        (27, TrueChitra),
        (28, TrueRevati),
        (29, TruePushya),
        (35, TrueMula),
        (
            255,
            ReferenceEpoch {
                reference_tt: j2000,
                mean_offset_rad: 23.75_f64.to_radians(),
            },
        ),
        (
            255,
            ReferenceEpoch {
                reference_tt: JulianDate::from_parts(2_446_895, 0.625).unwrap(),
                mean_offset_rad: (-3.5_f64).to_radians(),
            },
        ),
    ];
    let targets = [10, 301, 199, 299, 4, 5, 6, 7, 8, 9];
    let mut queries = Vec::new();
    for (day, fraction) in [
        (2_451_545, 0.0),
        (2_460_409, 0.26),
        (2_458_799, 0.137),
        (2_440_587, 0.5),
        (2_460_310, 0.8),
    ] {
        let ut1 = JulianDate::from_parts(day, fraction).unwrap();
        let tt = eph.ut1_to_tt(ut1).unwrap();
        for (id, model) in models {
            for target in targets {
                queries.push((id, model, target, tt, None));
            }
        }
        // The position and rate UT1 paths convert the epoch, not the units.
        let p = eph.sidereal_position_ut1(301, ut1, TrueChitra).unwrap();
        assert_eq!(p, eph.sidereal_position_tt(301, tt, TrueChitra).unwrap());
        assert_eq!(
            eph.sidereal_longitude_rate_ut1(301, ut1, TrueChitra)
                .unwrap(),
            eph.sidereal_longitude_rate_tt(301, tt, TrueChitra).unwrap(),
        );
        let chart = eph
            .sidereal_houses_ut1(ut1, 1.0, 0.5, HouseSystem::WholeSign, TrueChitra)
            .unwrap();
        assert_eq!(p.ayanamsha, chart.ayanamsha);
        // A fixed subtraction at the central date would leave this rate
        // unchanged. Measure the changing offset separately.
        let step_seconds = 120.0;
        let before = eph
            .ayanamsha_tt(tt.add_seconds(-step_seconds).unwrap(), TrueChitra)
            .unwrap();
        let after = eph
            .ayanamsha_tt(tt.add_seconds(step_seconds).unwrap(), TrueChitra)
            .unwrap();
        let offset_rate =
            angular_difference(after.true_rad, before.true_rad) * 86_400.0 / (2.0 * step_seconds);
        let tropical_rate = eph.apparent_longitude_rate_tt(301, tt).unwrap();
        let sidereal_rate = eph.sidereal_longitude_rate_tt(301, tt, TrueChitra).unwrap();
        assert!(offset_rate.abs() > 1e-8);
        assert!((tropical_rate - sidereal_rate - offset_rate).abs() < 1e-9);
    }

    let wrap = bracketed_zero(
        JulianDate::from_jd(2_460_410.5).unwrap(),
        JulianDate::from_jd(2_460_418.5).unwrap(),
        |tt| {
            angular_difference(
                eph.sidereal_position_tt(10, tt, Lahiri)
                    .unwrap()
                    .longitude_rad,
                0.0,
            )
        },
    );
    let before = wrap.add_seconds(-15.0).unwrap();
    let after = wrap.add_seconds(15.0).unwrap();
    assert!(
        eph.sidereal_position_tt(10, before, Lahiri)
            .unwrap()
            .longitude_rad
            .to_degrees()
            > 359.99
    );
    assert!(
        eph.sidereal_position_tt(10, after, Lahiri)
            .unwrap()
            .longitude_rad
            .to_degrees()
            < 0.01
    );
    for tt in [before, wrap, after] {
        queries.push((1, Lahiri, 10, tt, Some(true)));
    }
    let station = bracketed_zero(
        JulianDate::from_jd(2_460_399.5).unwrap(),
        JulianDate::from_jd(2_460_406.5).unwrap(),
        |tt| eph.sidereal_longitude_rate_tt(199, tt, TrueRevati).unwrap(),
    );
    for (offset, direct) in [(-120.0, true), (120.0, false)] {
        queries.push((
            28,
            TrueRevati,
            199,
            station.add_seconds(offset).unwrap(),
            Some(direct),
        ));
    }

    let mut input = String::new();
    for &(id, model, target, tt, _) in &queries {
        let (ref_day, ref_fraction, ref_offset) = match model {
            ReferenceEpoch {
                reference_tt,
                mean_offset_rad,
            } => {
                let (day, fraction) = reference_tt.parts();
                (day, fraction, mean_offset_rad)
            }
            _ => (0, 0.0, 0.0),
        };
        let (day, fraction) = tt.parts();
        writeln!(
            input,
            "{id} {target} {day} {fraction:.17e} {ref_day} {ref_fraction:.17e} {ref_offset:.17e}"
        )
        .unwrap();
    }
    let mut child = Command::new(
        std::env::var_os("SIDEREAL_POSITION_ORACLE").expect("set SIDEREAL_POSITION_ORACLE"),
    )
    .arg(&bsp)
    .arg(std::env::var_os("SWISS_EPHE_PATH").expect("set SWISS_EPHE_PATH"))
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .stderr(Stdio::piped())
    .spawn()
    .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{}: {}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    writer.join().unwrap().unwrap();
    let rows = String::from_utf8(out.stdout).unwrap();
    let mut lines = rows.lines();
    let version = lines.next().unwrap();
    assert_eq!(lines.clone().count(), queries.len());
    let mut taiyin_max = [0.0_f64; 4];
    let mut swiss_max = [0.0_f64; 5];
    let mut swiss_distance_case = None;
    let total = queries.len();
    let arcsec = |radians: f64| radians.abs().to_degrees() * 3600.0;
    for ((_, model, target, tt, direct), row) in queries.into_iter().zip(lines) {
        let reference: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert_eq!(reference.len(), 9);
        assert!(reference.iter().all(|x| x.is_finite()));
        let tropical = eph.apparent_tt_in_frame(target, tt, ECLIPTIC).unwrap();
        let p = eph.sidereal_position_tt(target, tt, model).unwrap();
        let rate = eph.sidereal_longitude_rate_tt(target, tt, model).unwrap();
        assert!((0.0..TAU).contains(&p.longitude_rad));
        assert_eq!(p.latitude_rad, tropical.latitude_rad);
        assert_eq!(p.distance_km, tropical.distance_km);
        assert_eq!(p.light_time_seconds, tropical.light_time_seconds);
        assert_eq!(
            tropical,
            eph.apparent_tt_in_frame(target, tt, ECLIPTIC).unwrap()
        );
        assert!(
            angular_difference(
                p.longitude_rad,
                tropical.longitude_rad - p.ayanamsha.true_rad
            )
            .abs()
                < 1e-14
        );

        let taiyin = [
            arcsec(angular_difference(p.longitude_rad, reference[0])),
            arcsec(p.latitude_rad - reference[1]),
            (p.distance_km - reference[2]).abs(),
            (rate - reference[3]).abs().to_degrees(),
        ];
        let swiss = [
            arcsec(angular_difference(p.longitude_rad, reference[4])),
            arcsec(p.latitude_rad - reference[5]),
            (p.distance_km - reference[6]).abs(),
            (rate - reference[7]).abs().to_degrees(),
            (rate - reference[8]).abs().to_degrees(),
        ];
        assert!(
            taiyin[0] < 1e-6 && taiyin[1] < 1e-6 && taiyin[2] < 1e-4 && taiyin[3] < 1e-7,
            "Taiyin {target} {model:?} {tt:?}: {taiyin:?}"
        );
        assert!(
            swiss[0] < 0.06
                && swiss[1] < 0.005
                && swiss[2] < 25.0
                && swiss[3] < 2e-6
                && swiss[4] < 2e-6,
            "Swiss {target} {model:?} {tt:?}: {swiss:?}"
        );
        if let Some(direct) = direct {
            assert_eq!(rate.is_sign_positive(), direct);
            assert_eq!(reference[3].is_sign_positive(), direct);
            assert_eq!(reference[7].is_sign_positive(), direct);
            assert_eq!(reference[8].is_sign_positive(), direct);
        }
        if swiss[2] > swiss_max[2] {
            swiss_distance_case = Some((target, tt, p.distance_km, reference[6]));
        }
        for (max, value) in taiyin_max.iter_mut().zip(taiyin) {
            *max = max.max(value);
        }
        for (max, value) in swiss_max.iter_mut().zip(swiss) {
            *max = max.max(value);
        }
    }
    println!("{total} sidereal positions: Taiyin (lon, lat, km, deg/day) {taiyin_max:?}; Swiss {version} (lon, lat, km, reported deg/day, position derivative deg/day) {swiss_max:?}; Swiss radius case {swiss_distance_case:?}");

    let invalid = ReferenceEpoch {
        reference_tt: j2000,
        mean_offset_rad: f64::NAN,
    };
    assert!(matches!(
        eph.sidereal_position_tt(10, j2000, invalid),
        Err(Error::InvalidAyanamsha)
    ));
    assert!(matches!(
        eph.sidereal_longitude_rate_tt(10, j2000, invalid),
        Err(Error::InvalidAyanamsha)
    ));
    assert!(matches!(
        eph.sidereal_position_tt(499, j2000, Lahiri),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.sidereal_longitude_rate_tt(399, j2000, Lahiri),
        Err(Error::UndefinedDirection)
    ));

    let start = j2000.add_seconds(-479_654_827_200.0).unwrap();
    let edge = bracketed_zero(
        start.add_seconds(100.0).unwrap(),
        start.add_seconds(900.0).unwrap(),
        |tt| match eph.sidereal_position_tt(10, tt, Lahiri) {
            Ok(_) => 1.0,
            Err(Error::OutOfCoverage(10)) => -1.0,
            other => panic!("unexpected sidereal solar place near DE441 start: {other:?}"),
        },
    );
    let just_covered = edge.add_seconds(5.0).unwrap();
    assert!(eph.sidereal_position_tt(10, just_covered, Lahiri).is_ok());
    // The rate needs the apparent Sun once, not neighboring apparent Sun
    // positions that would query an emission time outside the SPK.
    assert!(eph
        .sidereal_longitude_rate_tt(10, just_covered, Lahiri)
        .unwrap()
        .is_finite());
    assert!(matches!(
        eph.sidereal_longitude_rate_tt(10, edge.add_seconds(-5.0).unwrap(), Lahiri),
        Err(Error::OutOfCoverage(10))
    ));
}
