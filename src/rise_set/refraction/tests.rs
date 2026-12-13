use super::*;
use crate::{
    Disc, Ephemeris, GeodeticObserver, HorizonOptions, JplRelease, JulianDate, RiseSet,
    RiseSetOutcome, MOON_MEAN_RADIUS_KM, SUN_MEAN_RADIUS_KM,
};
use std::{
    fmt::Write as _,
    io::Write as _,
    path::PathBuf,
    process::{Command, Stdio},
};

#[derive(Clone, Copy, Debug)]
struct Atmosphere {
    pressure: f64,
    temperature: f64,
    humidity: f64,
    wavelength: f64,
}

const SEA: Atmosphere = Atmosphere {
    pressure: 1010.0,
    temperature: 10.0,
    humidity: 50.0,
    wavelength: 0.55,
};
const HIGH: Atmosphere = Atmosphere {
    pressure: 730.0,
    temperature: 2.0,
    humidity: 70.0,
    wavelength: 0.40,
};
const RADIO: Atmosphere = Atmosphere {
    wavelength: 1.3e4,
    ..SEA
};

fn model(id: u8, a: Atmosphere) -> Refraction {
    let (pressure_hpa, temperature_c) = (a.pressure, a.temperature);
    match id {
        1 => Refraction::Skyfield {
            pressure_hpa,
            temperature_c,
        },
        2 => Refraction::Hybrid {
            pressure_hpa,
            temperature_c,
        },
        3 => Refraction::AuerStandish {
            pressure_hpa,
            temperature_c,
        },
        4 => Refraction::Sofa {
            pressure_hpa,
            temperature_c,
            relative_humidity_percent: a.humidity,
            wavelength_micrometer: a.wavelength,
        },
        _ => unreachable!(),
    }
}

fn options(refraction: Refraction, disc: Disc, altitude: f64) -> HorizonOptions {
    HorizonOptions {
        horizon_altitude_rad: altitude,
        disc,
        refraction,
    }
}

#[test]
fn model_cutoffs_do_not_become_false_crossings() {
    for id in 1..=4 {
        let model = model(id, SEA);
        for (disc, path) in [
            (Disc::Center, RefractionPath::ObservedCenter),
            (
                Disc::UpperLimb {
                    radius_km: SUN_MEAN_RADIUS_KM,
                },
                RefractionPath::Visibility,
            ),
        ] {
            let cutoff = model.apparent(MIN_TRUE_ALTITUDE_RAD, path);
            let below = MIN_TRUE_ALTITUDE_RAD - 1e-8;
            assert_eq!(model.apparent(below, path), below);
            assert!(matches!(
                options(model, disc, cutoff - 1e-7).geometric_threshold(),
                Err(Error::RefractionOutsideModel)
            ));
            let limit = options(model, disc, cutoff).geometric_threshold().unwrap();
            assert!(
                (limit - MIN_TRUE_ALTITUDE_RAD).abs() < 1e-14,
                "{model:?}: {limit}"
            );
        }
    }
    let skyfield = model(1, SEA);
    let corrected = skyfield.apparent(SKYFIELD_MAX_TRUE_RAD, RefractionPath::Visibility);
    assert!(corrected > SKYFIELD_MAX_TRUE_RAD);
    let overlap = (corrected + SKYFIELD_MAX_TRUE_RAD) / 2.0;
    assert!(matches!(
        options(skyfield, Disc::Center, overlap).geometric_threshold(),
        Err(Error::RefractionOutsideModel)
    ));
    let sofa_invalid = model(
        4,
        Atmosphere {
            humidity: f64::NAN,
            ..SEA
        },
    );
    assert!(matches!(
        options(sofa_invalid, Disc::Center, 0.0).geometric_threshold(),
        Err(Error::InvalidHorizonOptions)
    ));
}

fn write_header(request: &mut String, kind: u8, id: u8, a: Atmosphere) {
    write!(
        request,
        "{kind} {id} {} {} {} {}",
        a.pressure, a.temperature, a.humidity, a.wavelength
    )
    .unwrap();
}

#[derive(Clone, Copy)]
struct Case {
    start: JulianDate,
    site: [f64; 3],
    target: i32,
    limb: u8,
    direction: RiseSet,
    options: HorizonOptions,
    fast: bool,
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ refraction rise/set oracle"]
fn four_refraction_models_match_taiyin_on_opm2() {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut request = String::new();
    let mut angles = Vec::new();
    let mut cases = Vec::new();
    for (id, a) in [
        (1, SEA),
        (2, SEA),
        (3, SEA),
        (4, SEA),
        (4, RADIO),
        (3, HIGH),
    ] {
        let model = model(id, a);
        for (kind, path) in [
            (0, RefractionPath::ObservedCenter),
            (1, RefractionPath::Visibility),
        ] {
            for deg in [
                -1.000001, -1.0, -0.999999, -0.9, -0.55, -0.1, 0.0, 0.1, 1.0, 13.9, 14.0, 15.0,
                16.0, 16.1, 45.0, 89.9, 89.9001, 90.0,
            ] {
                let altitude = deg * DEG_TO_RAD;
                write_header(&mut request, kind, id, a);
                writeln!(request, " {altitude:.17e}").unwrap();
                angles.push((model, path, altitude));
            }
        }
    }
    for (id, a) in [
        (1, SEA),
        (2, HIGH),
        (3, SEA),
        (3, HIGH),
        (4, SEA),
        (4, RADIO),
    ] {
        let model = model(id, a);
        let first = cases.len();
        for (jd, site) in [
            (2_460_409.0, [-96.8, 32.78, 150.0]),
            (2_460_389.0, [-78.47, -0.18, 2850.0]),
            (2_460_482.0, [18.95, 69.65, 0.0]),
            (2_460_666.0, [18.95, 69.65, 0.0]),
        ] {
            for target in [10, 301] {
                for limb in [1, 2] {
                    let disc = if limb == 2 {
                        Disc::Center
                    } else {
                        Disc::UpperLimb {
                            radius_km: if target == 10 {
                                SUN_MEAN_RADIUS_KM
                            } else {
                                MOON_MEAN_RADIUS_KM
                            },
                        }
                    };
                    let start = JulianDate::from_jd(jd).unwrap();
                    let path = options(model, disc, 0.0).refraction_path();
                    for threshold in [
                        0.0,
                        0.1 * DEG_TO_RAD,
                        model.apparent(-0.9996 * DEG_TO_RAD, path),
                    ] {
                        for direction in [RiseSet::Rise, RiseSet::Set] {
                            let case = Case {
                                start,
                                site,
                                target,
                                limb,
                                direction,
                                options: options(model, disc, threshold),
                                fast: false,
                            };
                            cases.push(case);
                        }
                    }
                    if target == 10 && site[1].abs() < 65.0 {
                        cases.push(Case {
                            start,
                            site,
                            target,
                            limb,
                            direction: RiseSet::Rise,
                            options: options(model, disc, 0.0),
                            fast: true,
                        });
                    }
                }
            }
        }
        // Only emit the newly-added cases for this model and atmosphere.
        for case in &cases[first..] {
            let (day, frac) = case.start.parts();
            let [lon, lat, height] = case.site;
            let event = if case.direction == RiseSet::Rise {
                1
            } else {
                2
            };
            write_header(&mut request, if case.fast { 3 } else { 2 }, id, a);
            writeln!(
                request,
                " {} {event} {} {day} {frac:.17e} 1.08 {lon} {lat} {height} {:.17e}",
                case.target, case.limb, case.options.horizon_altitude_rad
            )
            .unwrap();
        }
    }
    let mut proc = Command::new(std::env::var_os("LUNA_REFRACTION_ORACLE").unwrap())
        .arg(root)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = proc.stdin.take().unwrap();
    let write = std::thread::spawn(move || input.write_all(request.as_bytes()));
    let output = proc.wait_with_output().unwrap();
    write.join().unwrap().unwrap();
    assert!(output.status.success(), "C++ oracle {}", output.status);
    let mut lines = std::str::from_utf8(&output.stdout).unwrap().lines();
    let mut formula_max = 0.0_f64;
    for &(m, path, alt) in &angles {
        let cpp: f64 = lines.next().unwrap().parse().unwrap();
        let rust = match path {
            RefractionPath::ObservedCenter => crate::HorizontalPosition {
                azimuth_rad: Some(0.0),
                altitude_rad: alt,
                distance_km: 1.0,
                light_time_seconds: 0.0,
            }
            .with_refraction(m)
            .unwrap()
            .altitude_rad,
            RefractionPath::Visibility => m.apparent(alt, path),
        };
        let diff = (rust - cpp).abs();
        assert!(
            diff < 5e-12,
            "{m:?}, altitude {:?}: {cpp:.17e} vs {rust:.17e}",
            alt.to_degrees()
        );
        formula_max = formula_max.max(diff);
    }
    let (mut ordinary_count, mut fast_count) = (0, 0);
    let (mut ordinary_max, mut fast_max) = (0.0_f64, 0.0_f64);
    let mut high_latitude_sofa_moonrise = None;
    for case in cases {
        let cs: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let [lon, lat, h] = case.site;
        let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), h);
        let opts = case.options;
        let start = case.start;
        assert_eq!(cs[0], 0.0, "{opts:?}, site {:?}", case.site);
        if case.fast {
            assert_eq!(cs.len(), 3);
            let actual = eph.solar_rise_set_fast_ut1(start, observer, opts).unwrap();
            for (epoch, &expected) in [actual.rise_ut1, actual.set_ut1].into_iter().zip(&cs[1..]) {
                if let Some(epoch) = epoch {
                    let diff = (epoch.seconds_since(start) - expected).abs();
                    assert!(
                        diff < 0.002,
                        "{opts:?}, Fast2, {:?}: {diff:.9} s",
                        case.site
                    );
                    fast_max = fast_max.max(diff);
                    fast_count += 1;
                } else {
                    assert!(expected.is_nan(), "{opts:?}, Fast2 missing event");
                }
            }
            continue;
        }
        assert_eq!(cs.len(), 3);
        let end = start.add_seconds(1.08 * 86400.0).unwrap();
        let result = eph
            .search_rise_set_ut1(case.target, start, end, observer, case.direction, opts)
            .unwrap();
        let state = match result {
            RiseSetOutcome::Found(_) => 1.0,
            RiseSetOutcome::AboveHorizon => 2.0,
            RiseSetOutcome::BelowHorizon => 3.0,
            RiseSetOutcome::Grazes(_) => 4.0,
            RiseSetOutcome::NoRequestedCrossing => 0.0,
        };
        assert_eq!(
            state, cs[1],
            "{opts:?}, body {}, {:?}, {:?}",
            case.target, case.direction, case.site
        );
        if let RiseSetOutcome::Found(event) = result {
            let diff = (event.ut1.seconds_since(start) - cs[2]).abs();
            assert!(
                diff < 0.00025,
                "{opts:?}, day {:?}, body {}, {:?}, {:?}: {diff:.9} s",
                start.parts(),
                case.target,
                case.direction,
                case.site
            );
            ordinary_max = ordinary_max.max(diff);
            if matches!(opts.refraction, Refraction::Sofa { wavelength_micrometer, .. } if wavelength_micrometer > 100.0)
                && opts.disc == Disc::Center
                && opts.horizon_altitude_rad == 0.0
                && case.target == 301
                && case.direction == RiseSet::Rise
                && case.start.parts().0 == 2_460_666
                && lat > 65.0
            {
                high_latitude_sofa_moonrise = Some((event.ut1.seconds_since(start), cs[2]));
            }
        }
        ordinary_count += 1;
    }
    assert!(lines.next().is_none());
    println!("{} forward samples: maximum {formula_max:.3e} rad; {ordinary_count} horizon searches: maximum {ordinary_max:.3e} s; {fast_count} Fast2 results: maximum {fast_max:.3e} s", angles.len());
    let (rust, cpp) =
        high_latitude_sofa_moonrise.expect("SOFA radio, 50% humidity, Tromsø Moon center rise");
    println!("High-latitude SOFA moonrise: Rust {rust:.9} s, Taiyin {cpp:.9} s after JD 2460666.0 UT1 (difference {:.3e} s)", (rust - cpp).abs());
}
