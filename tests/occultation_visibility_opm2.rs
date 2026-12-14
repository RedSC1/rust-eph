use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    ApparentCorrections, BodyOccultationOptions, Deflector, Ephemeris, Error, GeodeticObserver,
    JplRelease, JulianDate, LunarOccultationVisibility, Refraction, StarCatalog,
    StarOccultationOptions,
};

fn required(var: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(var).unwrap_or_else(|| panic!("set {var}")))
}

fn refraction(id: i8) -> Refraction {
    let (pressure_hpa, temperature_c) = (1008.0, 12.0);
    match id {
        0 => Refraction::Bennett {
            pressure_hpa,
            temperature_c,
        },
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
            relative_humidity_percent: 65.0,
            wavelength_micrometer: 0.55,
        },
        _ => Refraction::None,
    }
}

fn compare_time(
    rust: Option<JulianDate>,
    cpp: f64,
    origin: JulianDate,
    label: &str,
    worst: &mut f64,
) {
    assert_eq!(rust.is_some(), cpp.is_finite(), "{label}");
    if let Some(rust) = rust {
        let delta = (rust.seconds_since(origin) - cpp).abs();
        *worst = worst.max(delta);
        assert!(delta < 0.001, "{label}: {delta} s");
    }
}

fn compare(
    label: &str,
    result: &LunarOccultationVisibility,
    row: &[f64],
    worst_time: &mut f64,
    worst_angle: &mut f64,
) {
    let s = [
        Some(result.c1),
        result.c2,
        Some(result.maximum),
        result.c3,
        Some(result.c4),
    ];
    let flags = u8::from(s.iter().flatten().any(|s| s.is_visible()))
        | (u8::from(result.maximum.is_visible()) << 1)
        | (u8::from(s.iter().flatten().any(|s| s.is_visible_in_dark())) << 2)
        | (u8::from(result.maximum.is_visible_in_dark()) << 3)
        | (u8::from(!result.visible_intervals.is_empty()) << 4)
        | (u8::from(!result.dark_intervals.is_empty()) << 5);
    assert_eq!(f64::from(flags), row[0], "{label} visibility flags");
    for (i, (rust, cpp)) in s.into_iter().zip(row[1..36].chunks_exact(7)).enumerate() {
        assert_eq!(rust.is_some(), cpp[0] >= 0.0, "{label} sample {i}");
        if let Some(rust) = rust {
            let flags = u8::from(rust.moon.altitude_rad >= 0.0)
                | (u8::from(rust.target.altitude_rad >= 0.0) << 1)
                | (u8::from(rust.sun.altitude_rad < 0.0) << 2);
            assert_eq!(f64::from(flags), cpp[0], "{label} sample {i} flags");
            for (dir, expected) in [rust.moon, rust.target, rust.sun]
                .into_iter()
                .zip(cpp[1..].chunks_exact(2))
            {
                let altitude = dir.altitude_rad - expected[0];
                let azimuth = dir.azimuth_rad.unwrap() - expected[1];
                let azimuth = azimuth.sin().atan2(azimuth.cos());
                let delta = altitude.abs().max(azimuth.abs());
                *worst_angle = worst_angle.max(delta);
                assert!(delta < 1e-8, "{label} sample {i}: {delta:.3e} rad");
            }
        }
    }
    let start = result.c1.ut1;
    compare_time(result.target_rise_ut1, row[36], start, label, worst_time);
    compare_time(result.target_set_ut1, row[37], start, label, worst_time);
    let mut i = 38;
    for intervals in [&result.visible_intervals, &result.dark_intervals] {
        assert_eq!(intervals.len(), row[i] as usize, "{label} interval count");
        i += 1;
        for span in intervals {
            compare_time(Some(span.begin_ut1), row[i], start, label, worst_time);
            compare_time(Some(span.end_ut1), row[i + 1], start, label, worst_time);
            i += 2;
        }
    }
    assert_eq!(i, row.len());
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite and the Taiyin visibility oracle"]
fn star_and_planet_windows_match_taiyin() {
    compare_star_and_planet_windows(None);
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite and the Taiyin visibility oracle"]
fn corrected_star_and_planet_windows_match_taiyin() {
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    compare_star_and_planet_windows(Some(ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    }));
}

fn compare_star_and_planet_windows(corrections: Option<ApparentCorrections<'_>>) {
    let shard = required("DE441_OPM2_SHARD");
    let lite_path = required("TAIYIN_LITE_TSC1");
    let stars = StarCatalog::load_tsc1(&lite_path).unwrap();
    let names = [
        "sun", "emb", "moon", "mercury", "venus", "saturn", "jupiter",
    ];
    let mut eph = Ephemeris::load_opm2_parts(
        names[..6 + usize::from(corrections.is_some())]
            .iter()
            .map(|name| shard.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let mut input = String::new();
    let mut expected = Vec::new();
    for (key, id, radius, epoch, lon, lat) in [
        (
            "spica",
            0,
            0.0,
            2_460_310.5,
            76.028_162_365_901_f64,
            61.248_881_660_487_f64,
        ),
        (
            "antares",
            0,
            0.0,
            2_460_310.5,
            -78.709_289_952_229,
            24.897_937_227_562,
        ),
        ("spica", 0, 0.0, 2_460_478.0, 33.0, 58.0), // Sun crosses the horizon; both targets stay up.
        ("antares", 0, 0.0, 2_460_317.8, -135.0, 40.0), // Rises after closest approach.
        (
            "regulus",
            0,
            0.0,
            2_460_310.5,
            -0.589_914_666_297,
            62.108_000_036_335,
        ),
        (
            "mercury",
            1,
            2439.7,
            2_460_900.5,
            -144.104_686_755_054,
            -10.079_501_905_368,
        ),
        (
            "venus",
            2,
            6051.8,
            2_464_925.5,
            121.228_398_466_012,
            27.170_778_406_424,
        ),
        (
            "saturn",
            6,
            58_232.0,
            2_460_310.5,
            101.040_927_690_585,
            -61.791_365_228_873,
        ),
        (
            "saturn-partial",
            6,
            58_232.0,
            2_460_406.68,
            101.040_927_690_585,
            -25.7,
        ),
    ] {
        let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 0.0);
        let start = JulianDate::from_jd(epoch).unwrap();
        let star = if id == 0 {
            Some(stars.find(key).unwrap().astrometry)
        } else {
            None
        };
        let (star_event, body_event) = if let Some(star) = star {
            (
                eph.search_local_lunar_star_occultation_ut1(
                    star,
                    start,
                    observer,
                    StarOccultationOptions::default(),
                )
                .unwrap()
                .event,
                None,
            )
        } else {
            (
                None,
                eph.search_local_lunar_body_occultation_ut1(
                    id,
                    radius,
                    start,
                    observer,
                    BodyOccultationOptions::default(),
                )
                .unwrap()
                .event,
            )
        };
        let original = if let Some(event) = star_event {
            [
                Some(event.ingress_ut1),
                None,
                Some(event.maximum_ut1),
                None,
                Some(event.egress_ut1),
            ]
        } else {
            let event = body_event.unwrap();
            let invalid = Refraction::Bennett {
                pressure_hpa: -1.0,
                temperature_c: 12.0,
            };
            assert!(matches!(
                eph.lunar_body_occultation_visibility_ut1(&event, observer, invalid),
                Err(Error::InvalidHorizonOptions)
            ));
            [
                Some(event.contacts.c1),
                event.contacts.c2,
                Some(event.maximum_ut1),
                event.contacts.c3,
                Some(event.contacts.c4),
            ]
        };
        for mode in -1..=4 {
            let refr = refraction(mode);
            let result = if let Some(optics) = corrections {
                if let Some(star) = star {
                    eph.lunar_star_occultation_visibility_ut1_with_corrections(
                        star,
                        &star_event.unwrap(),
                        observer,
                        refr,
                        optics,
                    )
                } else {
                    eph.lunar_body_occultation_visibility_ut1_with_corrections(
                        &body_event.unwrap(),
                        observer,
                        refr,
                        optics,
                    )
                }
            } else if let Some(star) = star {
                eph.lunar_star_occultation_visibility_ut1(
                    star,
                    &star_event.unwrap(),
                    observer,
                    refr,
                )
            } else {
                eph.lunar_body_occultation_visibility_ut1(&body_event.unwrap(), observer, refr)
            }
            .unwrap();
            let dates = [
                Some(result.c1),
                result.c2,
                Some(result.maximum),
                result.c3,
                Some(result.c4),
            ]
            .map(|s| s.map(|s| s.ut1));
            assert_eq!(dates, original);
            if key == "spica" && epoch == 2_460_310.5 && mode == -1 {
                assert!(result.c1.is_visible() && !result.c4.is_visible());
                assert!(result.target_set_ut1.is_some());
                assert_eq!(result.visible_intervals.len(), 1);
            }
            if key == "spica" && epoch == 2_460_478.0 && mode == -1 {
                assert!(result.c1.is_visible() && result.c4.is_visible());
                assert_ne!(
                    result.c1.is_visible_in_dark(),
                    result.c4.is_visible_in_dark()
                );
                assert_eq!(result.dark_intervals.len(), 1);
                assert_ne!(result.visible_intervals, result.dark_intervals);
            }
            if key == "antares" && epoch == 2_460_317.8 && mode == -1 {
                assert!(!result.maximum.is_visible());
                assert!(result.target_rise_ut1.unwrap() > result.maximum.ut1);
                assert!(result.visible_intervals[0].begin_ut1 > result.maximum.ut1);
                assert!(result.c4.is_visible());
            }
            if key == "saturn-partial" {
                assert!(result.c2.is_none() && result.c3.is_none());
            }
            write!(&mut input, "{key} {id} {mode} {lon:.17e} {lat:.17e} 0").unwrap();
            for epoch in dates {
                let (day, frac) = epoch.map_or((0, 0.0), JulianDate::parts);
                write!(&mut input, " {day} {frac:.17e}").unwrap();
            }
            input.push('\n');
            expected.push((format!("{key} at {lon:.3}, {lat:.3}"), mode, result));
        }
    }
    let mut process = Command::new(required("LUNA_OCCULTATION_VISIBILITY_ORACLE"))
        .args([&shard, &lite_path])
        .args(corrections.is_some().then_some("--corrections"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = process.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = process.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "oracle {}", output.status);
    let text = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len(), expected.len());
    let mut worst_time = 0.0_f64;
    let mut worst_angle = 0.0_f64;
    for ((key, model, rust), line) in expected.iter().zip(lines) {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|word| word.parse().unwrap())
            .collect();
        compare(
            &format!("{key} model={model}"),
            rust,
            &row,
            &mut worst_time,
            &mut worst_angle,
        );
        if *model == -1 {
            eprintln!(
                "{key}: maximum visible={}, windows={} dark={} rise={} set={}",
                rust.maximum.is_visible(),
                rust.visible_intervals.len(),
                rust.dark_intervals.len(),
                rust.target_rise_ut1.is_some(),
                rust.target_set_ut1.is_some()
            );
        }
    }
    eprintln!(
        "{} comparisons, max time {worst_time:.6e} s, max horizontal angle {worst_angle:.6e} rad",
        expected.len()
    );
}
