use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rust_eph::{
    Ephemeris, GeodeticObserver, JplRelease, JulianDate, LunarBodyOccultationKind, LunarLimbModel,
    LunarOccultationFilter, OccultationCentrality, OccultationDirection, OccultationPlace,
    SolarEclipseKind, StarCatalog, StarOccultationOptions,
};

fn path(var: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(var).unwrap_or_else(|| panic!("set {var}")))
}

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

fn eph(shard: &Path) -> Ephemeris {
    Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mercury", "venus", "saturn"]
            .map(|b| shard.join(format!("{b}.opm2"))),
        JplRelease::De441,
    )
    .unwrap()
}

fn results(exe: &str, args: &[&Path], queries: String) -> Vec<Vec<f64>> {
    let mut child = Command::new(path(exe))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(queries.as_bytes()));
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(out.status.success(), "{exe}: {}", out.status);
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse::<f64>().unwrap())
                .collect()
        })
        .collect()
}

fn date_diff(actual: Option<JulianDate>, start: JulianDate, seconds: f64) -> f64 {
    if let Some(actual) = actual {
        assert!(seconds.is_finite());
        (actual.seconds_since(start) - seconds).abs()
    } else {
        assert!(seconds.is_nan());
        0.0
    }
}

fn site(lon: f64, lat: f64, height: f64) -> GeodeticObserver {
    GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height)
}

fn centrality(flags: u32) -> OccultationCentrality {
    match flags & (16 | 32 | 64) {
        16 => OccultationCentrality::Central,
        32 => OccultationCentrality::Noncentral,
        64 => OccultationCentrality::Unavailable,
        _ => panic!("unexpected centrality flags: {flags}"),
    }
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1, Kaguya TLL1 and the Taiyin occultation limb oracle"]
fn star_and_body_topographic_contacts_match_taiyin() {
    let shard = path("DE441_OPM2_SHARD");
    let limb_path = path("TLL1_PATH");
    let catalog_path = path("TAIYIN_LITE_TSC1");
    let model = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let catalog = StarCatalog::load_tsc1(&catalog_path).unwrap();
    let mut eph = eph(&shard);
    // Each tuple: target, radius, start, site, move backward, one candidate,
    // apparent-place mode, and type filter mask.
    let mut cases = Vec::new();
    for (key, start, lon, lat) in [
        (
            "antares",
            2_460_310.5,
            -78.709_289_952_229,
            24.897_937_227_562,
        ),
        ("spica", 2_460_478.1, 76.028_162_365_901, 61.248_881_660_487),
        (
            "regulus",
            2_460_310.5,
            -0.589_914_666_297,
            62.108_000_036_335,
        ),
        (
            "aldebaran",
            2_460_310.5,
            107.096_221_490_181,
            72.588_443_626_740,
        ),
    ] {
        cases.push((key, 0, 0.0, start, None, false, false, 0, 0));
        cases.push((key, 0, 0.0, start, Some((lon, lat)), false, false, 0, 0));
    }
    let spica_site = Some((76.028_162_365_901, 61.248_881_660_487));
    cases.push(("spica", 0, 0.0, 2_460_479.0, spica_site, true, true, 1, 0));
    cases.push(("spica", 0, 0.0, 2_460_478.1, spica_site, false, true, 2, 8));
    for (id, radius, start, lon, lat) in [
        (
            1,
            2439.7,
            2_460_900.5,
            -144.104_686_755_054,
            -10.079_501_905_368,
        ),
        (
            2,
            6051.8,
            2_464_925.5,
            121.228_398_466_012,
            27.170_778_406_424,
        ),
        (
            6,
            58_232.0,
            2_460_310.5,
            101.040_927_690_585,
            -61.791_365_228_873,
        ),
    ] {
        cases.push(("-", id, radius, start, None, false, false, 0, 0));
        cases.push(("-", id, radius, start, Some((lon, lat)), false, false, 0, 0));
    }
    let mut input = String::new();
    for &(key, id, radius, start, local, back, one, mode, filter) in &cases {
        let (day, fraction) = jd(start).parts();
        let (lon, lat) = local.unwrap_or((0.0, 0.0));
        let (local, back, one) = (u8::from(local.is_some()), u8::from(back), u8::from(one));
        writeln!(input, "{key} {id} {radius} {local} {lon} {lat} {day} {fraction:.17e} {back} {one} {mode} {filter}").unwrap();
    }
    let rows = results(
        "TLL1_OCCULTATION_ORACLE",
        &[&shard, &limb_path, &catalog_path],
        input,
    );
    assert_eq!(rows.len(), cases.len());

    let mut max_diff = [0.0_f64; 2];
    let mut contact_diff = [0.0_f64; 2];
    let mut correction = [0.0_f64; 2];
    let mut count = [0_usize; 2];
    let mut shared_mercury_radius_diff = None;
    for ((key, id, radius, start, observer, back, one, mode, filter), r) in
        cases.into_iter().zip(rows)
    {
        let start = jd(start);
        let observer = observer.map(|(lon, lat)| site(lon, lat, 0.0));
        let options = StarOccultationOptions {
            direction: if back {
                OccultationDirection::Backward
            } else {
                OccultationDirection::Forward
            },
            one_candidate: one,
            place: match mode {
                1 => OccultationPlace::Geometric,
                2 => OccultationPlace::Astrometric,
                _ => OccultationPlace::default(),
            },
        };
        let filter = LunarOccultationFilter {
            central: filter == 8,
            ..Default::default()
        };
        let j = usize::from(id != 0);
        let (candidate_count, event, smooth_c1) = if id == 0 {
            let star = catalog.find(key).unwrap().astrometry;
            let corrected = eph
                .search_lunar_star_occultation_ut1_with_limb(
                    star, start, observer, options, filter, &model,
                )
                .unwrap_or_else(|err| panic!("{key} {start:?} {observer:?}: {err}; C++ {r:?}"));
            let smooth = eph
                .search_lunar_star_occultation_ut1(star, start, observer, options, filter)
                .unwrap();
            let event = corrected.event.map(|e| {
                (
                    e.maximum_ut1,
                    [Some(e.ingress_ut1), None, None, Some(e.egress_ut1)],
                    [e.separation_rad, e.moon_radius_rad, 0.0, e.margin_rad],
                    true,
                    e.grazing,
                    e.centrality,
                )
            });
            (
                corrected.candidate_count,
                event,
                smooth.event.map(|e| e.ingress_ut1),
            )
        } else {
            let corrected = eph
                .search_lunar_body_occultation_ut1_with_limb(
                    id, radius, start, observer, options, filter, &model,
                )
                .unwrap_or_else(|err| panic!("{id} {start:?} {observer:?}: {err}; C++ {r:?}"));
            let smooth = eph
                .search_lunar_body_occultation_ut1(id, radius, start, observer, options, filter)
                .unwrap();
            let event = corrected.event.map(|e| {
                (
                    e.maximum_ut1,
                    [
                        Some(e.contacts.c1),
                        e.contacts.c2,
                        e.contacts.c3,
                        Some(e.contacts.c4),
                    ],
                    [
                        e.separation_rad,
                        e.moon_radius_rad,
                        e.target_radius_rad,
                        e.margin_rad,
                    ],
                    e.kind == LunarBodyOccultationKind::Total,
                    e.grazing,
                    e.centrality,
                )
            });
            (
                corrected.candidate_count,
                event,
                smooth.event.map(|e| e.contacts.c1),
            )
        };
        assert_eq!(candidate_count, r[1] as u32, "{key}/{id}, {start:?}");
        let Some((peak, contacts, geometry, total, grazing, central)) = event else {
            assert_eq!(r[0], 1.0, "{key}/{id}, {start:?}");
            continue;
        };
        assert_eq!(r[0], 0.0, "{key}/{id}, {start:?}");
        count[j] += 1;
        let flags = r[2] as u32;
        assert_eq!(total, flags & 2 != 0);
        assert_eq!(grazing, flags & 8 != 0);
        assert_eq!(central, centrality(flags));
        let peak_delta = date_diff(Some(peak), start, r[3]);
        max_diff[j] = max_diff[j].max(peak_delta);
        for (&t, &expected) in contacts.iter().zip(&r[4..8]) {
            let dt = date_diff(t, start, expected);
            assert!(
                dt < 0.002,
                "{key}/{id}, {start:?}: contact difference {dt} s"
            );
            contact_diff[j] = contact_diff[j].max(dt);
        }
        assert!(
            peak_delta < 0.008,
            "{key}/{id}, {start:?}: maximum difference {peak_delta} s"
        );
        let geo_diff = std::array::from_fn::<_, 4, _>(|i| (geometry[i] - r[8 + i]).abs());
        if let Some(s) = observer.filter(|_| id == 1) {
            let (day, fraction) = peak.parts();
            let lon = s.longitude_rad.to_degrees();
            let lat = s.latitude_rad.to_degrees();
            let request =
                format!("- 1 {radius} 1 {lon:.17e} {lat:.17e} {day} {fraction:.17e} 0 0 3 0\n");
            let (cpp_radius, cpp_pa) = {
                let rows = results(
                    "TLL1_OCCULTATION_ORACLE",
                    &[&shard, &limb_path, &catalog_path],
                    request,
                );
                (rows[0][0], rows[0][1])
            };
            let dt = r[3];
            let (day, fraction) = start.add_seconds(dt).unwrap().parts();
            let request =
                format!("- 1 {radius} 1 {lon:.17e} {lat:.17e} {day} {fraction:.17e} 0 0 3 0\n");
            let rows = results(
                "TLL1_OCCULTATION_ORACLE",
                &[&shard, &limb_path, &catalog_path],
                request,
            );
            eprintln!("Near-center Mercury: angle at the two maxima {:.6}° / {:.6}°, UTC-independent UT1 delta {:.3} ms; same-epoch lunar radius difference {:e} rad", cpp_pa, rows[0][1], peak_delta * 1000.0, (geometry[1] - cpp_radius).abs());
            assert!((rows[0][0] - r[9]).abs() < 1e-10);
            let shared = (geometry[1] - cpp_radius).abs();
            assert!(
                shared < 1e-9,
                "same-epoch lunar radius for Mercury: {shared:e} rad"
            );
            shared_mercury_radius_diff = Some(shared);
        } else {
            assert!(
                geo_diff.into_iter().all(|d| d < 1e-8),
                "{key}/{id}: geometry difference {geo_diff:?}"
            );
        }
        if let Some(smooth) = smooth_c1 {
            correction[j] = correction[j].max(contacts[0].unwrap().seconds_since(smooth).abs());
        }
    }
    assert_eq!(count, [9, 6]);
    assert!(shared_mercury_radius_diff.is_some());
    assert!(correction.into_iter().all(|dt| dt > 0.1));
    eprintln!("TLL1 star/body counts {count:?}; peak {max_diff:?} s, contacts {contact_diff:?} s, C1 correction {correction:?} s");
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin local solar eclipse oracle"]
fn local_solar_topographic_contacts_match_taiyin() {
    use SolarEclipseKind::{Annular, Partial, Total};
    let shard = path("DE441_OPM2_SHARD");
    let limb_path = path("TLL1_PATH");
    let model = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let mut eph = eph(&shard);
    let cases = [
        (
            "Dallas",
            2_460_409.263,
            -96.797,
            32.7767,
            131.0,
            Total,
            false,
        ),
        ("Mazatlan", 2_460_409.263, -106.4, 23.2, 0.0, Total, true),
        ("New York", 2_460_409.263, -74.0, 40.7, 0.0, Partial, true),
        (
            "Albuquerque",
            2_460_232.25,
            -106.65,
            35.08,
            1619.0,
            Annular,
            true,
        ),
        ("Exmouth", 2_460_054.68, 114.13, -21.94, 15.0, Total, true),
        (
            "2013 penumbra edge",
            2_456_600.03,
            1.890748209487,
            43.433276516731,
            0.0,
            Partial,
            false,
        ),
        (
            "2013 totality edge",
            2_456_600.03,
            -11.601539,
            3.744735,
            0.0,
            Total,
            false,
        ),
        (
            "2023 totality edge",
            2_460_054.68,
            125.612050761211,
            -9.422328859377,
            0.0,
            Total,
            false,
        ),
        (
            "London",
            2_460_409.263,
            -0.1276,
            51.5072,
            0.0,
            Partial,
            false,
        ),
    ];
    let mut input = String::new();
    for (_, seed, lon, lat, height, _, ut1) in cases {
        let (day, fraction) = jd(seed).parts();
        let mode = if ut1 { 13 } else { 12 };
        writeln!(input, "{mode} {day} {fraction:.17e} {lon} {lat} {height}").unwrap();
    }
    let rows = results("LUNA_SOLAR_LOCAL_ORACLE", &[&shard, &limb_path], input);
    assert_eq!(rows.len(), cases.len());
    let mut max_diff = 0.0_f64;
    let mut contact_diff = 0.0_f64;
    let mut max_shift = 0.0_f64;
    for ((name, seed, lon, lat, height, kind, ut1), r) in cases.into_iter().zip(rows) {
        assert_eq!(r[0], 0.0, "{name}: C++ {r:?}");
        let start = jd(seed);
        let observer = site(lon, lat, height);
        let e = if ut1 {
            eph.solve_local_solar_eclipse_ut1_with_limb(start, observer, &model)
        } else {
            eph.solve_local_solar_eclipse_tt_with_limb(start, observer, &model)
        }
        .unwrap_or_else(|err| panic!("{name}: {err}"))
        .unwrap();
        let smooth = if ut1 {
            eph.solve_local_solar_eclipse_ut1(start, observer)
        } else {
            eph.solve_local_solar_eclipse_tt(start, observer)
        }
        .unwrap()
        .unwrap();
        assert_eq!(e.kind, kind, "{name}");
        assert_eq!(
            r[1],
            match kind {
                Partial => 2.0,
                Total => 4.0,
                Annular => 8.0,
                _ => unreachable!(),
            }
        );
        let peak_delta = date_diff(Some(e.maximum), start, r[2]);
        max_diff = max_diff.max(peak_delta);
        assert!(
            peak_delta < 0.002,
            "{name}: maximum difference {peak_delta} s"
        );
        assert!(
            e.contacts.c1 < e.maximum && e.maximum < e.contacts.c4,
            "{name}"
        );
        if e.contacts.c1 < smooth.maximum && smooth.maximum < e.contacts.c4 {
            assert_eq!(e.maximum, smooth.maximum, "{name}");
        }
        let mut inner_shift = 0.0_f64;
        for (i, (t, expected)) in [
            Some(e.contacts.c1),
            e.contacts.c2,
            e.contacts.c3,
            Some(e.contacts.c4),
        ]
        .into_iter()
        .zip(r[3..7].iter().copied())
        .enumerate()
        {
            let dt = date_diff(t, start, expected);
            contact_diff = contact_diff.max(dt);
            assert!(dt < 0.0003, "{name} C{} difference {dt} s", i + 1);
            if i == 1 || i == 2 {
                let smooth_t = if i == 1 {
                    smooth.contacts.c2
                } else {
                    smooth.contacts.c3
                };
                if let (Some(t), Some(smooth_t)) = (t, smooth_t) {
                    inner_shift = inner_shift.max(t.seconds_since(smooth_t).abs());
                }
            }
        }
        if kind == Annular {
            assert!(
                inner_shift > 0.1,
                "annular inner contacts must use the opposite limb"
            );
        }
        if name == "2023 totality edge" {
            let (c2, c3) = e.contacts.c2.zip(e.contacts.c3).unwrap();
            assert!(e.contacts.c1 < c2 && c2 < c3 && c3 < e.contacts.c4);
            assert!(c3.seconds_since(c2) < 2.0);
            let (smooth_c2, smooth_c3) = smooth.contacts.c2.zip(smooth.contacts.c3).unwrap();
            assert!(
                (smooth_c3.seconds_since(smooth_c2) - c3.seconds_since(c2)).abs() > 0.1,
                "the short central phase must use the terrain, not the smooth-disc contacts"
            );
        }
        assert!((e.magnitude - r[7]).abs() < 1e-6, "{name}");
        assert!((e.obscuration - r[8]).abs() < 1e-6, "{name}");
        max_shift = max_shift.max(e.contacts.c1.seconds_since(smooth.contacts.c1).abs());
    }
    assert!(max_shift > 0.1);
    eprintln!("TLL1 local solar maximum difference {max_diff:e} s, contacts {contact_diff:e} s, C1 correction {max_shift:.3} s");
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin global eclipse oracle"]
fn global_solar_topographic_penumbra_matches_taiyin() {
    use SolarEclipseKind::{Annular, Hybrid, Partial, Total};
    let shard = path("DE441_OPM2_SHARD");
    let limb_path = path("TLL1_PATH");
    let model = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let mut eph = eph(&shard);
    let cases = [
        (2_460_409.28, Some(Total)),
        (2_460_232.19, Some(Annular)),
        (2_456_600.03, Some(Hybrid)),
        (2_460_763.95, Some(Partial)),
        (2_460_439.0, None),
    ];
    let mut input = String::new();
    for (seed, _) in cases {
        let (day, fraction) = jd(seed).parts();
        for mode in ['S', 'V'] {
            writeln!(input, "{mode} {day} {fraction:.17e} 0 0").unwrap();
        }
    }
    let mut child = Command::new(path("LUNA_ECLIPSE_ORACLE"))
        .arg(&shard)
        .arg("--solar-opm2-tll1")
        .arg(&limb_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    let mut lines = text.lines();
    let mut exterior_delta = 0.0_f64;
    let mut central_delta = 0.0_f64;
    let mut peak_delta = 0.0_f64;
    let mut largest_shift = 0.0_f64;
    for (seed, kind) in cases {
        let seed = jd(seed);
        for ut1 in [false, true] {
            let header = lines.next().unwrap();
            let event = if ut1 {
                eph.solve_solar_eclipse_at_ut1_with_limb(seed, &model)
            } else {
                eph.solve_solar_eclipse_at_tt_with_limb(seed, &model)
            }
            .unwrap_or_else(|err| panic!("{seed:?} UT1={ut1}: {err} (C++ {header})"));
            if kind.is_none() {
                assert_eq!(header, "0 0");
                assert!(event.is_none());
                continue;
            }
            assert_eq!(header, "0 1");
            let e = event.unwrap();
            assert_eq!(Some(e.kind), kind);
            let raw: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            let smooth = if ut1 {
                eph.solve_solar_eclipse_at_ut1(seed)
            } else {
                eph.solve_solar_eclipse_at_tt(seed)
            }
            .unwrap()
            .unwrap();
            let kind_flag = match e.kind {
                Total => 4,
                Annular => 8,
                Hybrid => 16,
                Partial => 2,
            };
            assert_eq!(raw[0] as u32 & (2 | 4 | 8 | 16), kind_flag);
            // TLL1 only affects P1/P4, not the maximum or the axis contacts.
            assert_eq!(e.maximum, smooth.maximum);
            assert_eq!(e.contacts.c1, smooth.contacts.c1);
            assert_eq!(e.contacts.c4, smooth.contacts.c4);
            peak_delta = peak_delta.max(date_diff(Some(e.maximum), seed, raw[3]));
            exterior_delta = exterior_delta
                .max(date_diff(Some(e.contacts.p1), seed, raw[1]))
                .max(date_diff(Some(e.contacts.p4), seed, raw[5]));
            central_delta = central_delta
                .max(date_diff(e.contacts.c1, seed, raw[2]))
                .max(date_diff(e.contacts.c4, seed, raw[4]));
            largest_shift = largest_shift
                .max(e.contacts.p1.seconds_since(smooth.contacts.p1).abs())
                .max(e.contacts.p4.seconds_since(smooth.contacts.p4).abs());
        }
    }
    assert!(lines.next().is_none());
    assert!(largest_shift > 0.1);
    eprintln!("TLL1 global solar differences: peak {peak_delta:e} s, P1/P4 {exterior_delta:e} s, C1/C4 {central_delta:e} s; maximum penumbral shift {largest_shift:.3} s");
    assert!(peak_delta < 1e-4 && exterior_delta < 0.002 && central_delta < 0.001);
}
