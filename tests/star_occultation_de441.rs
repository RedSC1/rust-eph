use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, LunarOccultationFilter,
    OccultationCentrality, OccultationDirection, OccultationPlace, StarCatalog,
    StarOccultationOptions,
};

fn required(var: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(var).unwrap_or_else(|| panic!("set {var}")))
}

#[derive(Clone, Copy)]
struct Case {
    star: usize,
    local: bool,
    start: f64,
    backward: bool,
    one: bool,
    mode: u8,
    swiss: bool,
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 catalogs, and the Taiyin/Swiss 3 oracle"]
fn stellar_occultations_match_cpp_on_opm2_and_cross_check_swiss() {
    let shard = required("DE441_OPM2_SHARD");
    let lite_path = required("TAIYIN_LITE_TSC1");
    let full_path = required("TAIYIN_FULL_TSC1");
    let swiss_path = required("SWISS3_EPHE_PATH");
    let lite = StarCatalog::load_tsc1(&lite_path).unwrap();
    let full = StarCatalog::load_tsc1(&full_path).unwrap();
    let names = ["antares", "spica", "regulus", "aldebaran", "hip_87937"];
    let astrometry = names.map(|s| {
        if s == "hip_87937" { &full } else { &lite }
            .find(s)
            .unwrap()
            .astrometry
    });
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "emb.opm2", "moon.opm2"].map(|f| shard.join(f)),
        JplRelease::De441,
    )
    .unwrap();
    // Sites from the Taiyin C++ regression set. The local search also includes
    // the eclipsed portion below the horizon (e.g. Spica's egress).
    let sites = [
        (-78.709_289_952_229_f64, 24.897_937_227_562_f64),
        (76.028_162_365_901, 61.248_881_660_487),
        (-0.589_914_666_297, 62.108_000_036_335),
        (107.096_221_490_181, 72.588_443_626_740),
        (18.95, 69.65),
    ];
    let known = [
        2_460_318.136_56,
        2_460_478.301_81,
        2_460_883.393_48,
        2_463_828.035_85,
    ];
    // The Spica event is real but noncentral; the filter's decision must not
    // substitute the next event when one_candidate was requested.
    let (lon, lat) = sites[1];
    let observer = Some(GeodeticObserver::wgs84(
        lon.to_radians(),
        lat.to_radians(),
        0.0,
    ));
    let start = JulianDate::from_jd(2_460_478.1).unwrap();
    let options = StarOccultationOptions {
        one_candidate: true,
        ..Default::default()
    };
    for (filter, found) in [
        (
            LunarOccultationFilter {
                central: true,
                ..Default::default()
            },
            false,
        ),
        (
            LunarOccultationFilter {
                noncentral: true,
                partial: true,
                ..Default::default()
            },
            true,
        ),
    ] {
        let r = eph
            .search_lunar_star_occultation_ut1(astrometry[1], start, observer, options, filter)
            .unwrap();
        assert_eq!(r.candidate_count, 1);
        assert_eq!(r.event.is_some(), found);
        if let Some(event) = r.event {
            assert_eq!(event.phenomena().occulted_fraction, 1.0);
        }
    }
    let base = Case {
        star: 0,
        local: false,
        start: 2_460_310.5,
        backward: false,
        one: false,
        mode: 0,
        swiss: true,
    };
    let mut cases = Vec::new();
    for (star, epoch) in known.into_iter().enumerate() {
        cases.push(Case { star, ..base });
        cases.push(Case {
            star,
            local: true,
            ..base
        });
        cases.push(Case {
            star,
            local: true,
            start: epoch + 1.0,
            backward: true,
            swiss: false,
            ..base
        });
    }
    cases.push(Case {
        star: 1,
        local: true,
        start: 2_460_478.29,
        swiss: false,
        ..base
    });
    cases.push(Case {
        star: 1,
        one: true,
        swiss: false,
        ..base
    });
    cases.push(Case {
        star: 4,
        local: true,
        one: true,
        swiss: false,
        ..base
    });
    for mode in 1..=4 {
        cases.push(Case {
            star: mode as usize % 2,
            local: mode % 2 != 0,
            mode,
            swiss: false,
            ..base
        });
    }
    let mut input = String::new();
    let mut rows = Vec::new();
    for case in cases {
        let start = JulianDate::from_jd(case.start).unwrap();
        let (day, frac) = start.parts();
        let (lon, lat) = sites[case.star];
        let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 0.0);
        let options = StarOccultationOptions {
            direction: if case.backward {
                OccultationDirection::Backward
            } else {
                OccultationDirection::Forward
            },
            one_candidate: case.one,
            place: match case.mode {
                1 => OccultationPlace::Geometric,
                2 => OccultationPlace::Astrometric,
                3 => OccultationPlace::Apparent {
                    aberration: true,
                    solar_deflection: false,
                },
                4 => OccultationPlace::Apparent {
                    aberration: false,
                    solar_deflection: true,
                },
                _ => OccultationPlace::default(),
            },
        };
        let star = astrometry[case.star];
        let label = format!(
            "{} {} start {} backward={} one={} mode={}",
            names[case.star],
            if case.local { "local" } else { "geocentric" },
            case.start,
            case.backward,
            case.one,
            case.mode
        );
        let result = if case.local {
            eph.search_local_lunar_star_occultation_ut1(star, start, observer, options)
        } else {
            eph.search_geocentric_lunar_star_occultation_ut1(star, start, options)
        }
        .unwrap_or_else(|err| panic!("{label}: {err:?}"));
        if case.star == 1 && case.local && case.mode == 0 && case.swiss {
            let event = result.event.unwrap();
            let egress = eph
                .star_horizontal_ut1(star, event.egress_ut1, observer)
                .unwrap();
            assert!(egress.altitude_rad < 0.0, "geometric egress is not clipped");
        }
        let delta = eph.delta_t_seconds(result.event.map_or(start, |e| e.maximum_ut1));
        let (max_day, max_frac) = result.event.map_or((0, 0.0), |e| e.maximum_ut1.parts());
        writeln!(
            &mut input,
            "{} {} {} {} {} {} {day} {frac:.17e} {lon:.17e} {lat:.17e} 0 {delta:.17e} {max_day} {max_frac:.17e}",
            case.star,
            u8::from(case.local),
            u8::from(case.backward),
            u8::from(case.one),
            case.mode,
            u8::from(case.swiss)
        )
        .unwrap();
        rows.push((label, case, start, result));
    }
    let mut child = Command::new(required("LUNA_OCCULTATION_ORACLE"))
        .args([&shard, &lite_path, &full_path, &swiss_path])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "oracle status {:?}, output: {}",
        output.status,
        String::from_utf8_lossy(&output.stdout)
    );
    writer.join().unwrap().unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let mut lines = text.lines();
    let version = lines.next().unwrap();
    assert!(version.starts_with("3."), "{version}");
    let mut cpp = [[0.0_f64; 3]; 2];
    let mut swiss = [[0.0_f64; 2]; 2];
    let mut swiss_native = [0.0_f64; 2];
    let mut swiss_native_radius_check = [0.0_f64; 2];
    let mut cosine_ulps = 0.0_f64;
    let mut native_count = 0;
    for (label, case, start, result) in rows {
        let row: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|word| word.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 20);
        assert_eq!(result.event.is_some(), row[0] == 1.0, "{label}");
        assert_eq!(result.candidate_count, row[2] as u32, "{label}");
        if let Some(c) = result.last_candidate {
            assert!(
                (c.conjunction_ut1.seconds_since(start) - row[5]).abs() < 0.001,
                "{label}: seed"
            );
            assert!(
                (c.next_probe_ut1.seconds_since(start) - row[6]).abs() < 0.001,
                "{label}: next probe"
            );
        } else {
            assert!(row[5].is_nan(), "{label}");
        }
        let Some(e) = result.event else { continue };
        assert!(e.ingress_ut1 <= e.maximum_ut1 && e.maximum_ut1 <= e.egress_ut1);
        let kind = row[1] as u32;
        assert_ne!(kind & 2, 0, "{label}: point-star event is total");
        assert_eq!(e.grazing, kind & 8 != 0, "{label}");
        assert_eq!(
            e.centrality,
            if kind & 16 != 0 {
                OccultationCentrality::Central
            } else if kind & 32 != 0 {
                OccultationCentrality::Noncentral
            } else {
                OccultationCentrality::Unavailable
            },
            "{label}"
        );
        let times = [e.maximum_ut1, e.ingress_ut1, e.egress_ut1].map(|t| t.seconds_since(start));
        let diffs = std::array::from_fn::<_, 3, _>(|i| (times[i] - row[7 + i]).abs());
        let ulps = row[10].abs() / (f64::EPSILON * 0.5);
        cosine_ulps = cosine_ulps.max(ulps);
        let ix = usize::from(case.local);
        println!(
            "{label}: C++ Δ seconds {diffs:?} (eval {} vs {}), acos input Δ {ulps} ulp; 1-s curvature {:.3e}, stable haversine Δ {:.3e}",
            result.evaluation_count, row[4], row[11], row[12]
        );
        assert!(
            ulps <= 6.0,
            "{label}: the minimum lost cosine agreement by {ulps} ulp"
        );
        for i in 0..3 {
            cpp[ix][i] = cpp[ix][i].max(diffs[i]);
        }
        if case.swiss {
            for i in 0..2 {
                let diff = (times[i + 1] - row[13 + i]).abs();
                assert!(
                    diff.is_finite() && diff < 1.0,
                    "{label}: Swiss matched radius {diff}s"
                );
                swiss[ix][i] = swiss[ix][i].max(diff);
                if row[18 + i].is_finite() {
                    swiss_native[i] = swiss_native[i].max((times[i + 1] - row[18 + i]).abs());
                    swiss_native_radius_check[i] =
                        swiss_native_radius_check[i].max((row[15 + i] - row[18 + i]).abs());
                }
            }
            if row[17].is_finite() {
                native_count += 1;
            }
        }
    }
    assert!(lines.next().is_none());
    assert!(native_count >= 3);
    println!("C++ geo/local (maximum, ingress, egress) s: {cpp:?}");
    println!("Swiss {version} matched-radius geo/local (ingress, egress) s: {swiss:?}");
    println!("Swiss {version} native local ({native_count} cases) s: {swiss_native:?}");
    println!("Swiss native minus independently reevaluated native-radius contacts s: {swiss_native_radius_check:?}; max cosine separation {cosine_ulps} ulp");
    assert!(swiss_native_radius_check.into_iter().all(|s| s < 0.05));
    for result in cpp {
        assert!(result[0] < 0.03 && result[1] < 0.0001 && result[2] < 0.0001);
    }

    let outside = JulianDate::from_jd(2_800_000.0).unwrap();
    assert!(matches!(
        eph.search_geocentric_lunar_star_occultation_ut1(
            astrometry[0],
            outside,
            StarOccultationOptions::default()
        ),
        Err(Error::OutOfCoverage(_)),
    ));
}
