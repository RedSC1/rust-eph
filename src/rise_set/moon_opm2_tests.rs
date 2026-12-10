use super::*;

#[test]
#[ignore = "requires DE441 OPM2 and the separately built moon_rise_set_oracle.cpp"]
fn moon_daily_brackets_preserve_roots_and_match_taiyin_opm2() {
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::path::PathBuf;
    use std::process::{Command, Stdio};
    use std::time::Instant;

    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|n| data.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&paths, crate::JplRelease::De441).unwrap();
    eph.set_precession_model(crate::PrecessionModel::Vondrak2011);
    eph.set_nutation_model(crate::NutationModel::Iau2000B);

    let base = HorizonOptions {
        horizon_altitude_rad: 0.,
        disc: Disc::Center,
        refraction: Refraction::None,
    };
    let upper = HorizonOptions {
        disc: Disc::UpperLimb {
            radius_km: MOON_MEAN_RADIUS_KM,
        },
        ..base
    };
    let refracted = Refraction::Bennett {
        pressure_hpa: 1010.,
        temperature_c: 10.,
    };
    let starts = [
        base,
        upper,
        HorizonOptions {
            refraction: refracted,
            ..base
        },
        HorizonOptions {
            refraction: refracted,
            ..upper
        },
    ];

    let mut input = String::new();
    let mut results = Vec::new();
    let mut rust_time = [0.; 2];
    let mut regular = 0;
    let mut predicted = [0; 4];
    let mut compare =
        |start: JulianDate, seconds: f64, lat: f64, lon: f64, dir, index: usize, special: bool| {
            let end = start.add_seconds(seconds).unwrap();
            let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 0.);
            let options = starts[index];
            let threshold = options.geometric_threshold().unwrap();
            if daily_moon_bracket(&mut eph, 301, start, end, site, dir, options, threshold)
                .is_some()
            {
                predicted[index] += 1;
            }
            let now = Instant::now();
            let old = search_crossing(start, end, dir, &mut |t| {
                Ok(options.geometric_limb(eph.horizontal_ut1(301, t, site)?)? - threshold)
            });
            let elapsed_old = now.elapsed();
            let now = Instant::now();
            let new = eph.search_rise_set_ut1(301, start, end, site, dir, options);
            if !special {
                regular += 1;
                rust_time[0] += elapsed_old.as_secs_f64();
                rust_time[1] += now.elapsed().as_secs_f64();
            }
            match (old, &new) {
                (Ok(Crossing::Found(t)), Ok(RiseSetOutcome::Found(event))) => {
                    assert_eq!(t, event.ut1)
                }
                (Ok(Crossing::Above), Ok(RiseSetOutcome::AboveHorizon))
                | (Ok(Crossing::Below), Ok(RiseSetOutcome::BelowHorizon))
                | (Ok(Crossing::OtherDirection), Ok(RiseSetOutcome::NoRequestedCrossing)) => (),
                (Ok(Crossing::Graze(t)), Ok(RiseSetOutcome::Grazes(event))) => {
                    assert_eq!(t, event.ut1)
                }
                (Err(a), Err(b)) => assert_eq!(format!("{a:?}"), format!("{b:?}")),
                (a, b) => panic!("legacy/new mismatch {a:?} {b:?} on {start:?} at {lat}, {lon}"),
            }
            let (day, frac) = start.parts();
            let d = if dir == RiseSet::Rise { 1 } else { 2 };
            let l = if options.disc == Disc::Center { 2 } else { 1 };
            let r = u8::from(options.refraction != Refraction::None);
            writeln!(input, "{day} {frac:.17e} {seconds} {lon} {lat} {d} {l} {r}").unwrap();
            results.push((start, new, index, special));
        };

    for (lat, lon) in [(39.9, 116.4), (0., 0.), (-35.3, 149.1), (60.2, 24.9)] {
        for offset in [0, 11, 44, 132, 308, 517] {
            let center = JulianDate::from_parts(2460311 + offset, 0.).unwrap();
            let start = center.add_seconds(-43200. - lon * 240.).unwrap();
            for index in 0..starts.len() {
                for dir in [RiseSet::Rise, RiseSet::Set] {
                    compare(start, 86400., lat, lon, dir, index, false);
                }
            }
        }
    }
    // The lunar OPM2 Chebyshev seam nearest J2000, and the outer coverage
    // edge. A failed predictor sample must not leak into the legacy scan.
    let origin = -3099988.6648125756;
    let step = 27.554538221087_f64;
    let seam = (((2451545. - origin) / step).floor() * step) + origin;
    for date in [seam, 2378459.7333803843, 2597711.1940055736] {
        let start = JulianDate::from_jd(date)
            .unwrap()
            .add_seconds(-43200.)
            .unwrap();
        for index in [0, 3] {
            for dir in [RiseSet::Rise, RiseSet::Set] {
                compare(start, 86400., 39.9, 116.4, dir, index, true);
            }
        }
    }
    let polar_start = JulianDate::from_parts(2460872, 0.)
        .unwrap()
        .add_seconds(-43200. - 15.6 * 240.)
        .unwrap();
    compare(polar_start, 86400., 78.2, 15.6, RiseSet::Rise, 0, true);
    compare(polar_start, 86400., 78.2, 15.6, RiseSet::Set, 0, true);
    compare(
        polar_start.add_seconds(43200.).unwrap(),
        43200.,
        78.2,
        15.6,
        RiseSet::Rise,
        0,
        true,
    );
    let difference_from_start =
        |(start, result, _, _): &(JulianDate, Result<RiseSetOutcome, Error>, _, _)| {
            if let Ok(RiseSetOutcome::Found(event)) = result {
                event.ut1.seconds_since(*start)
            } else {
                panic!("missing polar crossing: {result:?}")
            }
        };
    for (row, offset) in results[results.len() - 3..]
        .iter()
        .zip([1103.09, 27382.0, 38865.5])
    {
        assert!(
            (difference_from_start(row) - offset).abs() < 2.,
            "polar {row:?}"
        );
    }
    assert!(
        predicted.into_iter().all(|n| n > 5),
        "prediction not exercised: {predicted:?}"
    );

    let mut child = Command::new(std::env::var_os("LUNA_MOON_RISE_SET_ORACLE").unwrap())
        .arg(&data)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success());
    let output = String::from_utf8(output.stdout).unwrap();
    assert_eq!(results.len(), output.lines().count());
    let (mut cpp, mut max_diff, mut cross_count) = ([0.; 2], [0_f64; 4], [0; 4]);
    let mut cpp_fast = [0; 4];
    for ((start, r, index, special), row) in results.iter().zip(output.lines()) {
        let f: Vec<f64> = row.split_whitespace().map(|i| i.parse().unwrap()).collect();
        assert_eq!(f.len(), 10);
        assert_eq!((f[0], f[2]), (f[1], f[3]), "C++ old/new: {row}");
        assert!(
            f[4] == f[5] || (f[4].is_nan() && f[5].is_nan()),
            "C++ root changed: {row}"
        );
        if !special {
            cpp[0] += f[8];
            cpp[1] += f[9];
            if f[6] != f[7] {
                cpp_fast[*index] += 1;
            }
        }
        if let Ok(RiseSetOutcome::Found(event)) = r {
            assert_eq!(
                (f[1], f[3]),
                (0., 1.),
                "cross-language missing root {start:?}"
            );
            let dt = (event.ut1.seconds_since(*start) - f[5]).abs();
            max_diff[*index] = max_diff[*index].max(dt);
            cross_count[*index] += 1;
        } else if f[1] == 0. {
            assert!(
                f[3] != 1. || f[5].is_nan(),
                "cross-language extra root {start:?}"
            );
        }
    }
    eprintln!("Rust predictions by option {predicted:?}; C++ sample-count changes {cpp_fast:?}");
    eprintln!("cross-language roots {cross_count:?}, max seconds {max_diff:?}");
    assert!(
        cpp_fast.into_iter().all(|n| n > 5),
        "C++ prediction not exercised: {cpp_fast:?}"
    );
    assert!(
        max_diff.into_iter().all(|d| d < 0.001),
        "C++/Rust timing diverged: {max_diff:?}"
    );
    eprintln!("{regular} regular single event searches: Rust old/new {rust_time:?} s, C++ old/new {cpp:?} us");
}
