use rust_eph::{
    ApparentCorrections, Deflector, EclipseSearchDirection, Ephemeris, Error, GeodeticObserver,
    JplRelease, JulianDate, LocalEclipseVisibility, LocalLunarEclipse, LocalLunarEclipseContact,
    LunarEclipse, LunarEclipseKind, LunarLimbModel, Refraction,
};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

fn load() -> (PathBuf, Ephemeris) {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"));
    let paths = ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2")));
    let eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    (root, eph)
}

fn kind(e: LunarEclipse) -> u32 {
    match e.kind {
        LunarEclipseKind::Penumbral => 1,
        LunarEclipseKind::Partial => 2,
        LunarEclipseKind::Total => 4,
    }
}

fn contacts(e: LocalLunarEclipse) -> [Option<LocalLunarEclipseContact>; 7] {
    let c = e.contacts;
    [
        Some(c.p1),
        c.u1,
        c.u2,
        Some(c.maximum),
        c.u3,
        c.u4,
        Some(c.p4),
    ]
}

#[test]
#[ignore = "requires the DE441 OPM2 shard and the separately built lunar_local_oracle.cpp"]
fn local_lunar_visibility_matches_taiyin_on_same_opm2() {
    compare_local_lunar_visibility(false);
}

#[test]
#[ignore = "requires the DE441 OPM2 shard and the separately built lunar_local_oracle.cpp"]
fn corrected_local_lunar_visibility_matches_taiyin_on_same_opm2() {
    compare_local_lunar_visibility(true);
}

fn compare_local_lunar_visibility(corrected: bool) {
    use LunarEclipseKind::*;
    let (root, mut eph) = load();
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let optics = ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    };
    if corrected {
        let paths = ["sun", "emb", "moon", "jupiter"].map(|n| root.join(format!("{n}.opm2")));
        eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    }
    let queries: [(&str, f64, bool, [f64; 3], bool, LunarEclipseKind); 8] = [
        (
            "London geometric moonrise",
            2_460_925.0,
            true,
            [-0.1276, 51.5072, 15.],
            false,
            Total,
        ),
        (
            "London refracted moonrise TT",
            2_460_925.0,
            false,
            [-0.1276, 51.5072, 15.],
            true,
            Total,
        ),
        (
            "Beijing visible",
            2_460_925.0,
            false,
            [116.4074, 39.9042, 43.],
            false,
            Total,
        ),
        (
            "New York invisible",
            2_460_925.0,
            true,
            [-74.006, 40.7128, 10.],
            false,
            Total,
        ),
        (
            "Sydney moonset",
            2_460_925.0,
            true,
            [151.21, -33.87, 40.],
            true,
            Total,
        ),
        (
            "2024 partial",
            2_460_571.5,
            true,
            [-74.006, 40.7128, 10.],
            true,
            Partial,
        ),
        (
            "2024 penumbral",
            2_460_394.5,
            false,
            [-97.7431, 30.2672, 149.],
            false,
            Penumbral,
        ),
        (
            "Arctic elevated observer",
            2_460_925.0,
            true,
            [15.63, 78.22, 200.],
            true,
            Total,
        ),
    ];
    let mut results = Vec::new();
    let mut request = String::new();
    for (name, date, ut, [lon, lat, height], refract, expected_kind) in queries {
        let (start, end) = (jd(date - 2.), jd(date + 2.));
        let global = if corrected && ut {
            eph.search_lunar_eclipse_ut1_with_corrections(
                start,
                end,
                EclipseSearchDirection::Next,
                &[],
                optics,
            )
        } else if corrected {
            eph.search_lunar_eclipse_tt_with_corrections(
                start,
                end,
                EclipseSearchDirection::Next,
                &[],
                optics,
            )
        } else if ut {
            eph.search_lunar_eclipse_ut1(start, end)
        } else {
            eph.search_lunar_eclipse_tt(start, end)
        }
        .unwrap()
        .unwrap();
        assert_eq!(global.kind, expected_kind, "{name}");
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let temperature = 10.0;
        let pressure = if refract { 1010.0 } else { 0.0 };
        let refraction = if refract {
            Refraction::Bennett {
                pressure_hpa: pressure,
                temperature_c: temperature,
            }
        } else {
            Refraction::None
        };
        let local = if corrected && ut {
            eph.local_lunar_eclipse_visibility_ut1_with_corrections(
                &global, site, refraction, optics,
            )
        } else if corrected {
            eph.local_lunar_eclipse_visibility_tt_with_corrections(
                &global, site, refraction, optics,
            )
        } else if ut {
            eph.local_lunar_eclipse_visibility_ut1(&global, site, refraction)
        } else {
            eph.local_lunar_eclipse_visibility_tt(&global, site, refraction)
        }
        .unwrap();
        assert_eq!(
            local.eclipse, global,
            "projection must not move global contacts"
        );
        if corrected {
            let search = if ut {
                Ephemeris::search_next_local_lunar_eclipse_ut1_with_corrections
            } else {
                Ephemeris::search_next_local_lunar_eclipse_tt_with_corrections
            };
            for visibility in [
                LocalEclipseVisibility::IncludeInvisible,
                LocalEclipseVisibility::VisibleOnly,
            ] {
                let expected =
                    local.visible || visibility == LocalEclipseVisibility::IncludeInvisible;
                assert_eq!(
                    search(&mut eph, start, end, site, refraction, visibility, optics).unwrap(),
                    expected.then_some(local),
                    "{name}: corrected local search"
                );
            }
            let (_, mut incomplete) = load();
            assert!(matches!(
                search(
                    &mut incomplete,
                    start,
                    end,
                    site,
                    refraction,
                    LocalEclipseVisibility::IncludeInvisible,
                    optics
                ),
                Err(Error::MissingTarget(5))
            ));
        } else {
            let precise = if ut {
                eph.local_lunar_eclipse_visibility_ut1_with_mode(
                    &global,
                    site,
                    refraction,
                    rust_eph::VisibilitySearchMode::Precise,
                )
            } else {
                eph.local_lunar_eclipse_visibility_tt_with_mode(
                    &global,
                    site,
                    refraction,
                    rust_eph::VisibilitySearchMode::Precise,
                )
            };
            assert_eq!(
                precise.unwrap(),
                local,
                "{name}: sample reuse changes the result"
            );
            let selected = if ut {
                eph.search_next_local_lunar_eclipse_ut1(start, end, site, refraction)
            } else {
                eph.search_next_local_lunar_eclipse_tt(start, end, site, refraction)
            }
            .unwrap();
            assert_eq!(selected, local.visible.then_some(local), "{name}");
            let options = rust_eph::LocalEclipseVisibilityOptions {
                visibility: LocalEclipseVisibility::IncludeInvisible,
                search_mode: rust_eph::VisibilitySearchMode::Precise,
            };
            let selected_precise = if ut {
                eph.search_next_local_lunar_eclipse_ut1_with_options(
                    start, end, site, refraction, options,
                )
            } else {
                eph.search_next_local_lunar_eclipse_tt_with_options(
                    start, end, site, refraction, options,
                )
            };
            assert_eq!(selected_precise.unwrap(), Some(local), "{name}");
        }
        if name.starts_with("London") {
            assert!(local.visible && !local.contacts.maximum.visible, "{name}");
            let rise = local.moonrise.unwrap();
            assert!(global.maximum < rise && rise < global.contacts.p4);
            assert!(local.moonset.is_none());
        } else if name.starts_with("New York") {
            assert!(!local.visible && !local.contacts.maximum.visible);
            assert!(local.moonrise.is_none() && local.moonset.is_none());
        } else if name.starts_with("Sydney") {
            let set = local.moonset.unwrap();
            assert!(global.contacts.p1 < set && set < global.contacts.p4);
        } else if name.starts_with("Beijing") {
            assert!(local.visible && local.contacts.maximum.visible);
            assert!(local.moonrise.is_none() && local.moonset.is_none());
        }
        let epoch = global.maximum;
        let (d, f) = epoch.parts();
        for shared in [true, false] {
            writeln!(
                request,
                "{} {} {d} {f:.17e} {lon} {lat} {height} {pressure} {temperature}",
                u8::from(ut),
                u8::from(shared)
            )
            .unwrap();
            if shared {
                write!(
                    request,
                    "{} {:.17e} {:.17e}",
                    kind(global),
                    global.penumbral_magnitude,
                    global.umbral_magnitude
                )
                .unwrap();
                for c in contacts(local) {
                    let (day, fraction) = c.map_or((0, -1.0), |c| c.time.parts());
                    write!(request, " {day} {fraction:.17e}").unwrap();
                }
                request.push('\n');
            }
            results.push((local, epoch, name, shared));
        }
    }
    // Changing altitude convention must change only the visibility, not the
    // eclipse itself; the two London entries use different output scales.
    let geometric = results[0].0;
    let refracted = results[2].0;
    let advance = geometric
        .moonrise
        .unwrap()
        .seconds_since(eph.tt_to_ut1(refracted.moonrise.unwrap()).unwrap());
    assert!(
        advance > 60.0 && advance < 600.0,
        "London refraction advance {advance}s"
    );

    let mut child = Command::new(
        std::env::var_os("LUNA_LUNAR_LOCAL_ORACLE").expect("set LUNA_LUNAR_LOCAL_ORACLE"),
    )
    .arg(root)
    .args(corrected.then_some("--corrections"))
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(request.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "oracle returned {}", output.status);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(results.len(), stdout.lines().count());

    let mut worst = [[0_f64; 4]; 2]; // contact seconds, rise/set seconds, alt°, az°
    for ((local, epoch, name, shared), row) in results.into_iter().zip(stdout.lines()) {
        let vals: Vec<f64> = row.split_whitespace().map(|f| f.parse().unwrap()).collect();
        assert_eq!(vals.len(), 25);
        assert_eq!(vals[0] as u32, kind(local.eclipse), "{name}: {shared}");
        let flags = vals[1] as u32;
        assert_eq!(flags & (1 << 7) != 0, local.visible, "{name}: {shared}");
        let w = &mut worst[usize::from(!shared)];
        for (actual, reference) in [local.moonrise, local.moonset].into_iter().zip(&vals[2..4]) {
            if let Some(t) = actual {
                assert!(reference.is_finite(), "{name}: C++ missing crossing");
                w[1] = w[1].max((t.seconds_since(epoch) - reference).abs());
            } else {
                assert!(reference.is_nan(), "{name}: unexpected C++ crossing");
            }
        }
        for ((actual, reference), bit) in contacts(local)
            .into_iter()
            .zip(vals[4..].chunks_exact(3))
            .zip([13, 9, 10, 8, 11, 12, 14])
        {
            let [time, altitude, azimuth] = <[f64; 3]>::try_from(reference).unwrap();
            if let Some(c) = actual {
                assert!(time.is_finite(), "{name}: contact {bit} absent");
                assert_eq!(flags & (1 << bit) != 0, c.visible, "{name}: contact {bit}");
                w[0] = w[0].max((c.time.seconds_since(epoch) - time).abs());
                w[2] = w[2].max((c.moon_altitude_rad.to_degrees() - altitude).abs());
                let az_diff = (c.moon_azimuth_rad.unwrap().to_degrees() - azimuth + 180.)
                    .rem_euclid(360.)
                    - 180.;
                w[3] = w[3].max(az_diff.abs());
            } else {
                assert!(
                    time.is_nan() && altitude.is_nan() && azimuth.is_nan(),
                    "{name}: unexpected contact {bit}"
                );
            }
        }
    }
    println!("C++/Rust worst same contacts / independent [contact seconds, crossing seconds, alt°, az°]: {worst:?}; London refraction advances moonrise by {advance:.1} s");
    assert!(worst[0][0] < 1e-7 && worst[0][1] < 0.0002 && worst[0][2] < 1e-6 && worst[0][3] < 1e-6);
    assert!(worst[1][0] < 0.1 && worst[1][1] < 0.0002 && worst[1][2] < 8e-4 && worst[1][3] < 8e-4);
}

#[test]
#[ignore = "requires the DE441 OPM2 shard"]
fn visible_search_skips_a_hidden_eclipse_and_preserves_scale_and_coverage() {
    let (_, mut eph) = load();
    let new_york =
        GeodeticObserver::wgs84((-74.006_f64).to_radians(), 40.7128_f64.to_radians(), 10.);
    let (start, end) = (jd(2_460_924.5), jd(2_461_115.5));
    let hidden = eph.search_lunar_eclipse_ut1(start, end).unwrap().unwrap();
    let next = eph
        .search_lunar_eclipse_ut1(hidden.maximum, end)
        .unwrap()
        .unwrap();
    assert!(eph
        .search_next_local_lunar_eclipse_ut1(start, hidden.maximum, new_york, Refraction::None)
        .unwrap()
        .is_none());
    let found = eph
        .search_next_local_lunar_eclipse_ut1(start, end, new_york, Refraction::None)
        .unwrap()
        .unwrap();
    assert_eq!(found.eclipse, next);
    assert!(found.contacts.p1.visible && found.moonset.is_some());
    let tt = eph
        .search_next_local_lunar_eclipse_tt(
            eph.ut1_to_tt(start).unwrap(),
            eph.ut1_to_tt(end).unwrap(),
            new_york,
            Refraction::None,
        )
        .unwrap()
        .unwrap();
    assert!(
        eph.tt_to_ut1(tt.eclipse.maximum)
            .unwrap()
            .seconds_since(found.eclipse.maximum)
            .abs()
            < 1e-7
    );
    assert!(
        eph.tt_to_ut1(tt.moonset.unwrap())
            .unwrap()
            .seconds_since(found.moonset.unwrap())
            .abs()
            < 1e-7
    );
    assert!(matches!(
        eph.search_next_local_lunar_eclipse_ut1(
            start,
            end,
            GeodeticObserver::wgs84(0., 2., 0.),
            Refraction::None
        ),
        Err(Error::InvalidObserver)
    ));
    assert!(matches!(
        eph.search_next_local_lunar_eclipse_ut1(
            start,
            end,
            new_york,
            Refraction::Bennett {
                pressure_hpa: 0.,
                temperature_c: 10.
            }
        ),
        Err(Error::InvalidHorizonOptions)
    ));
    assert!(matches!(
        eph.search_next_local_lunar_eclipse_ut1(end, start, new_york, Refraction::None),
        Err(Error::InvalidSearchInterval)
    ));
    assert!(matches!(
        eph.search_next_local_lunar_eclipse_ut1(
            jd(1_400_000.5),
            jd(1_400_380.5),
            new_york,
            Refraction::None
        ),
        Err(Error::OutOfCoverage(_))
    ));
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ lunar visibility oracle"]
fn explicit_lunar_visibility_matches_cpp() {
    compare_explicit_lunar_visibility(None, false);
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the C++ lunar visibility oracle"]
fn profiled_lunar_visibility_matches_cpp() {
    compare_explicit_lunar_visibility(
        Some(Path::new(&std::env::var_os("TLL1_PATH").unwrap())),
        false,
    );
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the C++ lunar visibility oracle"]
fn profiled_lunar_visibility_with_optics_matches_cpp() {
    compare_explicit_lunar_visibility(
        Some(Path::new(&std::env::var_os("TLL1_PATH").unwrap())),
        true,
    );
}

fn compare_explicit_lunar_visibility(limb_path: Option<&Path>, corrected: bool) {
    use LocalEclipseVisibility::*;
    let (root, mut eph) = load();
    let limb = limb_path.map(|p| LunarLimbModel::load_tll1(p).unwrap());
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let optics = ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    };
    if corrected {
        eph = Ephemeris::load_opm2_parts(
            ["sun", "emb", "moon", "jupiter"].map(|b| root.join(format!("{b}.opm2"))),
            JplRelease::De441,
        )
        .unwrap();
    }
    let start = jd(2_460_924.5);
    let end = jd(2_461_115.5);
    let cases = [
        (2, 0, -74.006_f64, 40.7128_f64, false),
        (2, 1, -74.006, 40.7128, false),
        (3, 0, -74.006, 40.7128, true),
        (3, 1, -74.006, 40.7128, true),
        (3, 1, -0.1276, 51.5072, true), // London: first visible after moonrise
    ];
    let mut oracle = Command::new(std::env::var_os("LUNA_LUNAR_LOCAL_ORACLE").unwrap())
        .arg(root)
        .args(corrected.then_some("--corrections"))
        .args(limb_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = oracle.stdin.take().unwrap();
    let (d, f) = start.parts();
    for (mode, ut, lon, lat, _) in cases {
        writeln!(input, "{ut} {mode} {d} {f:.17e} {lon} {lat} 10 0 0").unwrap();
    }
    drop(input);
    let output = oracle.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle {}", output.status);
    let mut lines = std::str::from_utf8(&output.stdout).unwrap().lines();
    let mut worst = 0_f64;
    for (mode, ut, lon, lat, visible) in cases {
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 10.);
        let filter = if mode == 2 {
            IncludeInvisible
        } else {
            VisibleOnly
        };
        let search = if ut == 1 {
            Ephemeris::search_next_local_lunar_eclipse_ut1_with_visibility
        } else {
            Ephemeris::search_next_local_lunar_eclipse_tt_with_visibility
        };
        let local = if let Some(limb) = &limb {
            let profiled = if ut == 1 {
                Ephemeris::search_next_local_lunar_eclipse_ut1_with_models
            } else {
                Ephemeris::search_next_local_lunar_eclipse_tt_with_models
            };
            profiled(
                &mut eph,
                start,
                end,
                site,
                Refraction::None,
                filter.into(),
                if corrected {
                    rust_eph::EclipseModels::with_limb_and_corrections(limb, optics).unwrap()
                } else {
                    rust_eph::EclipseModels::with_limb(limb)
                },
            )
        } else {
            search(&mut eph, start, end, site, Refraction::None, filter)
        }
        .unwrap()
        .unwrap();
        let row: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(kind(local.eclipse), row[0] as u32);
        assert_eq!(local.visible, visible);
        assert_eq!(row[1] as u32 & (1 << 7) != 0, visible);
        if lon == -0.1276 {
            assert!(!local.contacts.maximum.visible);
            assert!(local.moonrise.unwrap() > local.eclipse.maximum);
        }
        for (contact, expected) in contacts(local).into_iter().zip(row[4..].chunks_exact(3)) {
            if let Some(contact) = contact {
                let difference = (contact.time.seconds_since(start) - expected[0]).abs();
                assert!(difference < 0.0001,
                    "mode {mode}, UT1 {ut}, lon {lon}, contact {:?}: Rust {}, C++ {}, difference {difference}",
                    contact.time.parts(), contact.time.seconds_since(start), expected[0]);
                worst = worst.max(difference);
            } else {
                assert!(expected[0].is_nan());
            }
        }
    }
    assert!(lines.next().is_none());
    println!(
        "Explicit local lunar (TLL1={}): maximum C++/Rust contact time difference {worst:.9} s",
        limb.is_some()
    );
}
