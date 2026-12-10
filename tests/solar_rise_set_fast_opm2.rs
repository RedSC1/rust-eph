use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::time::Instant;

use luna_ephemeris::{
    Disc, Ephemeris, GeodeticObserver, HorizonOptions, JplRelease, JulianDate, Refraction, RiseSet,
    RiseSetOutcome, SUN_MEAN_RADIUS_KM,
};

#[test]
#[ignore = "requires DE441 OPM2 and the separately built moon_rise_set_oracle.cpp"]
fn solar_fast2_matches_taiyin_and_handles_polar_days() {
    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|n| data.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut input = String::new();
    let mut results = Vec::new();
    let mut rust_us = [0.; 2];
    let mut regular = 0.;
    for day in [2460389, 2460482, 2460665] {
        for (lat, lon) in [
            (39.9_f64, 116.4_f64),
            (-35.3, 149.1),
            (60.2, 24.9),
            (78.2, 15.6),
        ] {
            let center = JulianDate::from_parts(day, 0.)
                .unwrap()
                .add_seconds(-lon * 240.)
                .unwrap();
            let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 0.);
            for (index, (disc, refraction)) in [
                (Disc::Center, Refraction::None),
                (
                    Disc::UpperLimb {
                        radius_km: SUN_MEAN_RADIUS_KM,
                    },
                    Refraction::None,
                ),
                (
                    Disc::Center,
                    Refraction::Bennett {
                        pressure_hpa: 1010.,
                        temperature_c: 10.,
                    },
                ),
                (
                    Disc::UpperLimb {
                        radius_km: SUN_MEAN_RADIUS_KM,
                    },
                    Refraction::Bennett {
                        pressure_hpa: 1010.,
                        temperature_c: 10.,
                    },
                ),
            ]
            .into_iter()
            .enumerate()
            {
                let options = HorizonOptions {
                    horizon_altitude_rad: 0.,
                    disc,
                    refraction,
                };
                let start = center.add_seconds(-43200.).unwrap();
                let end = center.add_seconds(43200.).unwrap();
                let now = Instant::now();
                let exact = [RiseSet::Rise, RiseSet::Set].map(|dir| {
                    match eph
                        .search_rise_set_ut1(10, start, end, observer, dir, options)
                        .unwrap()
                    {
                        RiseSetOutcome::Found(event) => Some(event.ut1),
                        _ => None,
                    }
                });
                let exact_us = now.elapsed().as_secs_f64() * 1e6;
                let now = Instant::now();
                let fast = eph
                    .solar_rise_set_fast_ut1(center, observer, options)
                    .unwrap();
                let fast_us = now.elapsed().as_secs_f64() * 1e6;
                let roots = [fast.rise_ut1, fast.set_ut1];
                let polar = lat > 65.;
                for (actual, reference) in roots.into_iter().zip(exact) {
                    assert_eq!(
                        actual.is_some(),
                        reference.is_some(),
                        "Rust solar {day}, {lat}"
                    );
                    if let (Some(a), Some(b)) = (actual, reference) {
                        assert!(
                            a.seconds_since(b).abs() < 0.15,
                            "Rust fast vs full: {} s",
                            a.seconds_since(b)
                        );
                    }
                }
                if polar && day != 2460389 {
                    assert_eq!(roots, [None, None]);
                }
                if !polar {
                    regular += 1.;
                    rust_us[0] += exact_us;
                    rust_us[1] += fast_us;
                }
                let (d, f) = center.parts();
                writeln!(
                    input,
                    "{d} {f:.17e} 86400 {lon} {lat} 1 {} {}",
                    if disc == Disc::Center { 2 } else { 1 },
                    u8::from(refraction != Refraction::None)
                )
                .unwrap();
                results.push((center, roots, index, polar));
            }
        }
    }

    let mut child = Command::new(std::env::var_os("LUNA_MOON_RISE_SET_ORACLE").unwrap())
        .arg(&data)
        .arg("sun")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(result.status.success(), "solar oracle: {}", result.status);
    let output = String::from_utf8(result.stdout).unwrap();
    assert_eq!(results.len(), output.lines().count());
    let mut max_seconds = [0_f64; 4];
    let mut cpp_us = 0.;
    for ((center, roots, index, polar), row) in results.into_iter().zip(output.lines()) {
        let f: Vec<f64> = row.split_whitespace().map(|i| i.parse().unwrap()).collect();
        assert_eq!(f.len(), 4);
        if polar {
            continue;
        } // Fast2 is intentionally bypassed for these sites.
        assert_eq!(
            f[2],
            if index < 2 { 4. } else { 6. },
            "C++ Fast2 sample count: {row}"
        );
        cpp_us += f[3];
        for (actual, reference) in roots.into_iter().zip(&f[..2]) {
            let delta = actual.unwrap().seconds_since(center) - reference;
            max_seconds[index] = max_seconds[index].max(delta.abs());
        }
    }
    eprintln!("Solar C++/Rust fast max seconds {max_seconds:?}");
    assert!(max_seconds.into_iter().all(|dt| dt < 0.01));
    eprintln!(
        "Per daily pair, Rust full/fast {:.1}/{:.1} µs, C++ fast {:.1} µs",
        rust_us[0] / regular,
        rust_us[1] / regular,
        cpp_us / regular
    );
}
