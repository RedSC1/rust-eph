use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    BodyOccultationOptions, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate,
    LunarBodyOccultationKind, LunarOccultationFilter, OccultationCentrality, OccultationDirection,
    OccultationPlace,
};

fn required(var: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(var).unwrap_or_else(|| panic!("set {var}")))
}

#[derive(Clone, Copy, Debug)]
struct Case {
    id: i32,
    swiss_id: i32,
    radius: f64,
    start: f64,
    local: bool,
    lon: f64,
    lat: f64,
    height: f64,
    backward: bool,
    one: bool,
    mode: u8,
    filter: u8,
}

fn site(lon: f64, lat: f64, height: f64) -> GeodeticObserver {
    GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height)
}

#[test]
#[ignore = "requires DE441 OPM2, DE441 COB files, and Taiyin/Swiss 3 oracle"]
fn planetary_occultations_match_cpp_on_opm2_and_cross_check_swiss() {
    let shard = required("DE441_OPM2_SHARD");
    let cob = required("DE441_OPM2_COB");
    let swiss = required("SWISS3_EPHE_PATH");
    let mut eph = Ephemeris::load_opm2_parts(
        [
            "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn",
        ]
        .map(|f| shard.join(format!("{f}.opm2")))
        .into_iter()
        .chain(["jupiter_cob.opm2", "saturn_cob.opm2"].map(|f| cob.join(f))),
        JplRelease::De441,
    )
    .unwrap();
    let mut cases = Vec::new();
    let mut jupiter = None;
    let mut saturn = None;
    // Five local events and search epochs from Taiyin's occultation tests.
    // DE441 exposes system barycenters 1–6 in this shard; add 599/699 below.
    for (id, swiss_id, radius, start, lon, lat) in [
        (
            1,
            2,
            2439.7,
            2_460_900.5,
            -144.104_686_755_054,
            -10.079_501_905_368,
        ),
        (
            2,
            3,
            6051.8,
            2_464_925.5,
            121.228_398_466_012,
            27.170_778_406_424,
        ),
        (
            4,
            4,
            3389.5,
            2_460_310.5,
            101.469_055_769_899,
            8.863_613_056_688,
        ),
        (
            5,
            5,
            69_911.0,
            2_460_310.5,
            -92.862_442_750_153,
            61.073_126_288_858,
        ),
        (
            6,
            6,
            58_232.0,
            2_460_310.5,
            101.040_927_690_585,
            -61.791_365_228_873,
        ),
    ] {
        let base = Case {
            id,
            swiss_id,
            radius,
            start,
            local: false,
            lon,
            lat,
            height: 0.0,
            backward: false,
            one: false,
            mode: 0,
            filter: 0,
        };
        cases.push(base);
        cases.push(Case {
            local: true,
            ..base
        });
        if id == 5 {
            jupiter = Some(base);
        }
        if id == 6 {
            saturn = Some(base);
        }
    }
    let jupiter = jupiter.unwrap();
    let saturn = saturn.unwrap();
    for (id, base) in [(599, jupiter), (699, saturn)] {
        cases.push(Case {
            id,
            swiss_id: -1,
            ..base
        });
        cases.push(Case {
            local: true,
            id,
            swiss_id: -1,
            ..base
        });
    }
    cases.extend([
        Case {
            local: true,
            start: 2_460_407.2,
            backward: true,
            swiss_id: -1,
            ..saturn
        },
        Case {
            local: true,
            start: 2_460_406.929,
            swiss_id: -1,
            ..saturn
        },
        Case {
            local: true,
            start: 2_460_406.68,
            lat: -25.7,
            one: true,
            ..saturn
        },
        Case {
            local: true,
            start: 2_460_406.68,
            lat: 0.0,
            one: true,
            swiss_id: -1,
            ..saturn
        },
        Case {
            local: true,
            height: 1100.0,
            mode: 1,
            swiss_id: -1,
            ..saturn
        },
        Case {
            mode: 2,
            swiss_id: -1,
            ..saturn
        },
        Case {
            radius: 0.0,
            swiss_id: -1,
            ..saturn
        },
    ]);
    let partial_saturn = Case {
        local: true,
        start: 2_460_406.68,
        lat: -25.7,
        one: true,
        swiss_id: -1,
        ..saturn
    };
    cases.extend([
        Case {
            filter: 1,
            ..partial_saturn
        }, // accept a real partial
        Case {
            filter: 2,
            ..partial_saturn
        }, // total alone rejects it
        Case {
            filter: 1 | 2,
            ..partial_saturn
        }, // OR, not AND
        Case {
            filter: 4,
            ..partial_saturn
        }, // not grazing
        Case {
            filter: 8,
            ..partial_saturn
        }, // not central at this epoch
        Case {
            filter: 16,
            ..partial_saturn
        }, // accept noncentral
        Case {
            local: true,
            filter: 1,
            swiss_id: -1,
            ..saturn
        }, // continue past rejected total events
    ]);

    let mut input = String::new();
    let mut rows = Vec::new();
    for case in cases {
        let start = JulianDate::from_jd(case.start).unwrap();
        let (day, frac) = start.parts();
        let options = BodyOccultationOptions {
            direction: if case.backward {
                OccultationDirection::Backward
            } else {
                OccultationDirection::Forward
            },
            one_candidate: case.one,
            place: match case.mode {
                1 => OccultationPlace::Geometric,
                2 => OccultationPlace::Astrometric,
                _ => OccultationPlace::default(),
            },
        };
        let result = if case.filter != 0 {
            eph.search_lunar_body_occultation_ut1(
                case.id,
                case.radius,
                start,
                case.local.then(|| site(case.lon, case.lat, case.height)),
                options,
                LunarOccultationFilter {
                    partial: case.filter & 1 != 0,
                    total: case.filter & 2 != 0,
                    grazing: case.filter & 4 != 0,
                    central: case.filter & 8 != 0,
                    noncentral: case.filter & 16 != 0,
                },
            )
        } else if case.local {
            eph.search_local_lunar_body_occultation_ut1(
                case.id,
                case.radius,
                start,
                site(case.lon, case.lat, case.height),
                options,
            )
        } else {
            eph.search_geocentric_lunar_body_occultation_ut1(case.id, case.radius, start, options)
        }
        .unwrap_or_else(|err| panic!("{case:?}: {err:?}"));
        let delta = eph.delta_t_seconds(result.event.map_or(start, |e| e.maximum_ut1));
        let (peak_day, peak_frac) = result.event.map_or((0, 0.0), |e| e.maximum_ut1.parts());
        writeln!(
            &mut input,
            "{} {} {} {} {} {} {day} {frac:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {delta:.17e} {peak_day} {peak_frac:.17e} {}",
            case.id,
            case.swiss_id,
            u8::from(case.local),
            u8::from(case.backward),
            u8::from(case.one),
            case.mode,
            case.lon,
            case.lat,
            case.height,
            case.radius,
            case.filter,
        )
        .unwrap();
        rows.push((case, start, result));
    }
    let mut child = Command::new(required("LUNA_BODY_OCCULTATION_ORACLE"))
        .args([&shard, &cob, &swiss])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(
        output.status.success(),
        "oracle {:?}: {}",
        output.status,
        String::from_utf8_lossy(&output.stdout)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut lines = text.lines();
    let version = lines.next().unwrap();
    assert!(version.starts_with("3."), "{version}");
    let mut maxima = [[[0.0_f64; 4]; 2]; 3]; // CPP, Swiss matched radius, Swiss native × geo/local × C1–4
    let mut counts = [[[0; 4]; 2]; 3];
    let mut peak_delta = [0.0_f64; 2];
    let mut peak_cosine_delta = [0.0_f64; 2];
    let mut residual_native_radius = 0.0_f64;
    let mut partial = 0;
    let mut misses = 0;
    let mut max_fraction_delta = 0.0_f64;
    for (case, start, result) in rows {
        let row: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 30);
        assert_eq!(result.event.is_some(), row[0] == 1.0, "{case:?}");
        assert_eq!(result.candidate_count, row[2] as u32, "{case:?}");
        if case.filter != 0 {
            if case.one {
                assert_eq!(result.candidate_count, 1);
                assert_eq!(
                    result.event.is_some(),
                    matches!(case.filter, 1 | 3 | 16),
                    "{case:?}"
                );
            } else {
                assert!(
                    result.candidate_count > 1,
                    "{case:?}: should continue after the first rejection"
                );
            }
        }
        let cand = result.last_candidate.unwrap();
        assert!(
            (cand.conjunction_ut1.seconds_since(start) - row[3]).abs() < 1e-3,
            "{case:?}"
        );
        assert!(
            (cand.next_probe_ut1.seconds_since(start) - row[4]).abs() < 1e-3,
            "{case:?}"
        );
        let Some(event) = result.event else {
            misses += 1;
            continue;
        };
        assert_eq!(event.body_id, case.id);
        assert_eq!(
            event.kind == LunarBodyOccultationKind::Total,
            row[1] as u32 & 2 != 0,
            "{case:?}"
        );
        assert_eq!(event.grazing, row[1] as u32 & 8 != 0, "{case:?}");
        let central = match event.centrality {
            OccultationCentrality::Central => 16,
            OccultationCentrality::Noncentral => 32,
            OccultationCentrality::Unavailable => 64,
        };
        assert_eq!(row[1] as u32 & (16 | 32 | 64), central, "{case:?}");
        let ph = event.phenomena();
        // Separate the formula comparison from the known rounding of the
        // two independent closest-approach epochs.
        let mut aligned = event;
        aligned.separation_rad = row[27];
        aligned.moon_radius_rad = row[28];
        aligned.target_radius_rad = row[29];
        let align = aligned.phenomena();
        for (i, (rust, cpp)) in [
            align.diameter_ratio,
            align.magnitude,
            align.obscuration,
            align.occulted_fraction,
        ]
        .into_iter()
        .zip(&row[23..27])
        .enumerate()
        {
            let delta = (rust - cpp).abs();
            assert!(
                delta < 2e-13_f64.max(cpp.abs() * 2e-13),
                "{case:?} phenomena {i}: {rust} vs {cpp}"
            );
        }
        let fraction_delta = (ph.occulted_fraction - row[26]).abs();
        assert!(
            fraction_delta < 5e-6,
            "{case:?}: independent fraction {fraction_delta}"
        );
        max_fraction_delta = max_fraction_delta.max(fraction_delta);
        let c = event.contacts;
        assert!(c.c1.seconds_since(event.maximum_ut1) <= 0.0);
        assert!(c.c4.seconds_since(event.maximum_ut1) >= 0.0);
        assert_eq!(c.c2.is_some(), c.c3.is_some());
        if let (Some(c2), Some(c3)) = (c.c2, c.c3) {
            assert!(c2.seconds_since(c.c1) >= 0.0 && c.c4.seconds_since(c3) >= 0.0);
        }
        if case.radius == 0.0 {
            assert!(c.c2.is_none());
        }
        if event.kind == LunarBodyOccultationKind::Partial && c.c2.is_none() {
            partial += 1;
        }
        let loc = usize::from(case.local);
        let peak = (event.maximum_ut1.seconds_since(start) - row[5]).abs();
        peak_delta[loc] = peak_delta[loc].max(peak);
        peak_cosine_delta[loc] = peak_cosine_delta[loc].max(row[22].abs());
        eprintln!(
            "id={} local={} lat={:.4} inner_contacts={} peak delta={:.4} ms, cosine diff={:.3e}",
            case.id,
            case.local,
            case.lat,
            c.c2.is_some(),
            peak * 1000.0,
            row[22]
        );
        assert!(peak < 0.02, "{case:?}: peak {peak} s");
        for (i, t) in [Some(c.c1), c.c2, c.c3, Some(c.c4)].into_iter().enumerate() {
            if row[18 + i].is_finite() {
                residual_native_radius = residual_native_radius.max(row[18 + i].abs());
            }
            assert_eq!(t.is_some(), row[6 + i].is_finite(), "{case:?}, C{}", i + 1);
            if let Some(t) = t {
                let t = t.seconds_since(start);
                let diff = (t - row[6 + i]).abs();
                assert!(diff < 1e-4, "{case:?}: C{} C++ difference {diff} s", i + 1);
                if case.swiss_id >= 0 {
                    let diff = (t - row[10 + i]).abs();
                    assert!(
                        diff < 0.02,
                        "{case:?}: C{} Swiss matched radius {diff} s",
                        i + 1
                    );
                }
                for (reference, col) in [6, 10, 14].into_iter().enumerate() {
                    if row[col + i].is_finite() {
                        maxima[reference][loc][i] =
                            maxima[reference][loc][i].max((t - row[col + i]).abs());
                        counts[reference][loc][i] += 1;
                    }
                }
            }
        }
    }
    assert!(lines.next().is_none());
    assert!(
        partial >= 1 && misses >= 1,
        "partial={partial}, misses={misses}"
    );
    assert!(
        counts[2][1].into_iter().all(|n| n >= 1),
        "no Swiss native comparison"
    );
    eprintln!("Swiss {version}; comparisons by reference (C++, normalized Swiss, native Swiss), geo/local and C1–4: {counts:?}");
    eprintln!(
        "max contact differences (seconds) {maxima:?}; closest-approach epoch difference (seconds) {peak_delta:?}"
    );
    eprintln!("max absolute C++ objective cosine differences at the two closest-approach epochs: {peak_cosine_delta:?}");
    eprintln!("Independent Swiss native-radius solve vs. Swiss native local search: {residual_native_radius:.6} s");
    eprintln!("max occulted fraction difference vs C++: {max_fraction_delta:.3e}");
    assert!(residual_native_radius < 0.02);

    let epoch = JulianDate::from_jd(saturn.start).unwrap();
    let options = BodyOccultationOptions::default();
    assert!(matches!(
        eph.search_geocentric_lunar_body_occultation_ut1(499, 3389.5, epoch, options),
        Err(Error::MissingTarget(499))
    )); // Mars barycenter exists; no substitution.
    assert!(matches!(
        eph.search_geocentric_lunar_body_occultation_ut1(301, 1.0, epoch, options),
        Err(Error::InvalidOccultationTarget)
    ));
    assert!(matches!(
        eph.search_geocentric_lunar_body_occultation_ut1(6, f64::NAN, epoch, options),
        Err(Error::InvalidOccultationRadius)
    ));
}
