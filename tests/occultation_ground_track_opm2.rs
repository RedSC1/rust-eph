use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    BodyOccultationOptions, Ephemeris, Error, JplRelease, JulianDate, LunarOccultationTrackPoint,
    OccultationPlace, StarCatalog, StarOccultationOptions,
};

fn required(var: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(var).unwrap_or_else(|| panic!("set {var}")))
}

fn point_delta(p: LunarOccultationTrackPoint, lon: f64, lat: f64) -> f64 {
    let dx = (p.longitude_deg - lon + 180.0).rem_euclid(360.0) - 180.0;
    dx.abs().max((p.latitude_deg - lat).abs())
}

#[test]
#[ignore = "requires DE441 OPM2 (including COB), TSC1 lite and the Taiyin ground-track oracle"]
fn stellar_and_planetary_ground_tracks_match_taiyin() {
    let shard = required("DE441_OPM2_SHARD");
    let cob = required("DE441_OPM2_COB");
    let lite = required("TAIYIN_LITE_TSC1");
    let stars = StarCatalog::load_tsc1(&lite).unwrap();
    let mut eph = Ephemeris::load_opm2_parts(
        [
            "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn",
        ]
        .map(|name| shard.join(format!("{name}.opm2")))
        .into_iter()
        .chain(["jupiter_cob.opm2", "saturn_cob.opm2"].map(|name| cob.join(name))),
        JplRelease::De441,
    )
    .unwrap();
    let antares = stars.find("antares").unwrap().astrometry;
    let star_max = eph
        .search_geocentric_lunar_star_occultation_ut1(
            antares,
            JulianDate::from_jd(2_460_310.5).unwrap(),
            StarOccultationOptions::default(),
        )
        .unwrap()
        .event
        .unwrap()
        .maximum_ut1;
    let venus_max = eph
        .search_geocentric_lunar_body_occultation_ut1(
            2,
            6051.8,
            JulianDate::from_jd(2_464_925.5).unwrap(),
            BodyOccultationOptions::default(),
        )
        .unwrap()
        .event
        .unwrap()
        .maximum_ut1;
    let jd = |v| JulianDate::from_jd(v).unwrap();
    let mut stdin = String::new();
    let mut results = Vec::new();
    for (key, id, radius, t, mode, expected_central) in [
        ("antares", 0, 0.0, star_max, 0, true),
        ("antares-true", 0, 0.0, star_max, 1, true),
        ("antares", 0, 0.0, star_max, 3, true),
        ("spica", 0, 0.0, jd(2_460_478.301_808_112_8), 0, false),
        ("regulus", 0, 0.0, jd(2_460_883.393_48), 0, false),
        ("mercury", 1, 2439.7, jd(2_461_090.465_110_053), 0, true),
        ("mercury", 1, 2600.0, jd(2_461_090.465_110_053), 2, true),
        ("venus", 2, 6051.8, venus_max, 0, true),
        ("mars", 4, 3389.5, jd(2_460_435.594_311_445_4), 0, true),
        ("jupiter", 5, 69_911.0, jd(2_461_292.280_580_133_6), 0, true),
        (
            "jupiter-cob",
            599,
            69_911.0,
            jd(2_461_292.280_580_133_6),
            0,
            true,
        ),
        ("saturn", 6, 58_232.0, jd(2_460_406.929_659_9), 0, false),
        (
            "saturn-cob",
            699,
            58_232.0,
            jd(2_460_406.929_659_9),
            0,
            false,
        ),
    ] {
        let key_for_catalog = if key == "antares-true" {
            "antares"
        } else {
            key
        };
        let (day, frac) = t.parts();
        writeln!(
            &mut stdin,
            "{key_for_catalog} {id} {mode} {day} {frac:.17e} {radius:.17e}"
        )
        .unwrap();
        let place = match mode {
            1 => OccultationPlace::Geometric,
            2 => OccultationPlace::Astrometric,
            3 => OccultationPlace::Apparent {
                aberration: false,
                solar_deflection: true,
            },
            _ => OccultationPlace::default(),
        };
        let got = if id == 0 {
            eph.lunar_star_occultation_ground_track_ut1(
                stars.find(key_for_catalog).unwrap().astrometry,
                t,
                place,
            )
        } else {
            eph.lunar_body_occultation_ground_track_ut1(id, radius, t, place)
        }
        .unwrap_or_else(|err| panic!("{key} mode={mode}: {err:?}"));
        results.push((key, t, mode, expected_central, got));
    }
    let mut child = Command::new(required("LUNA_OCCULTATION_GROUND_TRACK_ORACLE"))
        .args([&shard, &cob, &lite])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stream = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stream.write_all(stdin.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "C++ oracle {:?}", output.status);
    let bytes = String::from_utf8(output.stdout).unwrap();
    let mut rows = bytes.lines();
    let mut n_points = [0; 2];
    let mut worst_time = 0.0_f64;
    let mut worst_ref = 0.0_f64;
    let mut worst_center = 0.0_f64;
    let mut worst_interior = 0.0_f64;
    let mut worst_limits = 0.0_f64;
    let mut worst_interior_limit = 0.0_f64;
    let mut worst_core_limit = 0.0_f64;
    let mut worst_km = 0.0_f64;
    let mut central_cases = 0;
    let mut noncentral_cases = 0;
    for (key, t, mode, expected_central, got) in results {
        let label = format!("{key} mode={mode}");
        let row: Vec<f64> = rows
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(row[0] == 1.0, got.is_some(), "{label} centrality");
        assert_eq!(got.is_some(), expected_central, "{label} test fixture");
        let Some(track) = got else {
            noncentral_cases += 1;
            continue;
        };
        central_cases += 1;
        let reference = point_delta(track.reference, row[1], row[2]);
        worst_ref = worst_ref.max(reference);
        assert!(reference < 1e-6, "{label}: reference {reference}°");
        let begin_ut1 = track.center_line_begin_ut1.unwrap();
        let end_ut1 = track.center_line_end_ut1.unwrap();
        let checks = [Some(begin_ut1), Some(end_ut1)];
        for (date, expected) in checks.into_iter().zip(&row[3..5]) {
            let diff = (date.unwrap().seconds_since(t) - expected).abs();
            worst_time = worst_time.max(diff);
            assert!(diff < 1e-6, "{label}: edge {diff} s");
        }
        assert!(begin_ut1.seconds_since(t) < -0.9);
        assert!(end_ut1.seconds_since(t) > 0.9);
        assert_eq!(
            track.center_line.len(),
            row[8] as usize,
            "{label}: center line count"
        );
        assert_eq!(
            track.outer_limits.len(),
            row[9] as usize,
            "{label}: limits count"
        );
        assert!(
            track.center_line.len() >= 14 && !track.outer_limits.is_empty(),
            "{label}"
        );
        n_points[0] += track.center_line.len();
        n_points[1] += track.outer_limits.len() * 2;
        for (value, expected) in [
            track.center_line_distance_km,
            track.outer_mean_width_km,
            track.outer_max_width_km,
        ]
        .into_iter()
        .zip(&row[5..8])
        {
            let diff = (value.unwrap() - expected).abs();
            worst_km = worst_km.max(diff);
            assert!(diff < 0.05, "{label}: distance/width {diff} km");
        }
        let mut remaining = row[10..].chunks_exact(3);
        let mut center_max = 0.0_f64;
        let mut limit_max = 0.0_f64;
        let count = track.center_line.len();
        let second_center = track.center_line[1].ut1;
        let penultimate_center = track.center_line[count - 2].ut1;
        for (i, p) in track.center_line.into_iter().enumerate() {
            let r = remaining.next().unwrap();
            assert!(
                (p.ut1.seconds_since(t) - r[0]).abs() < 5e-4,
                "{label}: center timestamp"
            );
            let diff = point_delta(p, r[1], r[2]);
            center_max = center_max.max(diff);
            if i != 0 && i + 1 != count {
                worst_interior = worst_interior.max(diff);
                assert!(diff < 1e-6, "{label}: interior center coordinate {diff}°");
            }
        }
        for pair in track.outer_limits {
            assert_eq!(pair.north.ut1, pair.south.ut1);
            for p in [pair.north, pair.south] {
                let r = remaining.next().unwrap();
                assert!(
                    (p.ut1.seconds_since(t) - r[0]).abs() < 5e-4,
                    "{label}: limit timestamp"
                );
                let delta = point_delta(p, r[1], r[2]);
                limit_max = limit_max.max(delta);
                // Path ends are tangent to the Earth ellipsoid; the nearly
                // double quadratic root is more sensitive to floating-point
                // rounding than the interior.
                if p.ut1.seconds_since(begin_ut1) > 0.001 && end_ut1.seconds_since(p.ut1) > 0.001 {
                    worst_interior_limit = worst_interior_limit.max(delta);
                }
                // Limits next to an endpoint use that endpoint to estimate
                // the cross-track direction. Check the core separately.
                if p.ut1 > second_center && p.ut1 < penultimate_center {
                    worst_core_limit = worst_core_limit.max(delta);
                    assert!(delta < 1e-6, "{label}: core limit coordinate {delta}°");
                }
            }
        }
        assert!(remaining.next().is_none() && remaining.remainder().is_empty());
        eprintln!("{label}: center {center_max:.3e}°, limits {limit_max:.3e}°");
        assert!(
            center_max < 1e-4 && limit_max < 1e-4,
            "{label}: track point mismatch"
        );
        worst_center = worst_center.max(center_max);
        worst_limits = worst_limits.max(limit_max);
    }
    assert!(rows.next().is_none());
    eprintln!("{central_cases} central and {noncentral_cases} noncentral, points {n_points:?}: edge {worst_time:.3e} s, reference {worst_ref:.3e}°, center {worst_center:.3e}° (interior {worst_interior:.3e}°), limits {worst_limits:.3e}° (including endpoint-adjacent {worst_interior_limit:.3e}°, core {worst_core_limit:.3e}°), distance {worst_km:.3e} km");
    assert!(matches!(
        eph.lunar_body_occultation_ground_track_ut1(
            499,
            3389.5,
            star_max,
            OccultationPlace::default()
        ),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.lunar_star_occultation_ground_track_ut1(
            antares,
            jd(2_700_000.0),
            OccultationPlace::default()
        ),
        Err(Error::OutOfCoverage(_))
    ));
}
