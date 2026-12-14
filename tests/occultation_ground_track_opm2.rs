use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    ApparentCorrections, BodyOccultationOptions, Deflector, Ephemeris, Error, JplRelease,
    JulianDate, LunarBodyOccultationKind, LunarOccultationTrackPoint, OccultationCentrality,
    OccultationPlace, Refraction, StarCatalog, StarOccultationOptions,
};

// Use one tolerance for interior and tangent vertices. The endpoint no
// longer comes from either near-double intersection root.
const MAP_COORD_TOL_DEG: f64 = 1e-6;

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
    compare_ground_tracks(None);
}

#[test]
#[ignore = "requires DE441 OPM2 (including COB), TSC1 lite and the Taiyin ground-track oracle"]
fn corrected_ground_tracks_match_taiyin() {
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    compare_ground_tracks(Some(ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    }));
}

fn compare_ground_tracks(corrections: Option<ApparentCorrections<'_>>) {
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
        (
            "antares-dateline",
            0,
            0.0,
            JulianDate::from_parts(2_460_536, 0.720_133_737_307_545_6).unwrap(),
            0,
            true,
        ),
        (
            "spica-dateline",
            0,
            0.0,
            JulianDate::from_parts(2_460_669, 0.347_534_930_376_330_76).unwrap(),
            0,
            true,
        ),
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
        if corrections.is_some() && mode != 0 {
            continue;
        }
        let key_for_catalog = match key {
            "antares-true" | "antares-dateline" => "antares",
            "spica-dateline" => "spica",
            _ => key,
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
        let refraction = if mode == 3 {
            Refraction::Bennett {
                pressure_hpa: 1010.0,
                temperature_c: 10.0,
            }
        } else {
            Refraction::None
        };
        let got = if let Some(corrections) = corrections {
            Ok(if id == 0 {
                let star = stars.find(key_for_catalog).unwrap().astrometry;
                let got = eph
                    .lunar_star_occultation_where_ut1_with_corrections(
                        star,
                        t,
                        refraction,
                        corrections,
                    )
                    .unwrap();
                assert_eq!(
                    eph.lunar_star_occultation_ground_track_ut1_with_corrections(
                        star,
                        t,
                        corrections
                    )
                    .unwrap(),
                    got.ground_track
                );
                got
            } else {
                let got = eph
                    .lunar_body_occultation_where_ut1_with_corrections(
                        id,
                        radius,
                        t,
                        refraction,
                        corrections,
                    )
                    .unwrap();
                assert_eq!(
                    eph.lunar_body_occultation_ground_track_ut1_with_corrections(
                        id,
                        radius,
                        t,
                        corrections
                    )
                    .unwrap(),
                    got.ground_track
                );
                got
            })
        } else if id == 0 {
            eph.lunar_star_occultation_where_ut1(
                stars.find(key_for_catalog).unwrap().astrometry,
                t,
                place,
                refraction,
            )
        } else {
            eph.lunar_body_occultation_where_ut1(id, radius, t, place, refraction)
        }
        .unwrap_or_else(|err| panic!("{key} mode={mode}: {err:?}"));
        results.push((key, t, mode, id == 0, expected_central, got));
    }
    let mut child = Command::new(required("LUNA_OCCULTATION_GROUND_TRACK_ORACLE"))
        .args([&shard, &cob, &lite])
        .args(corrections.is_some().then_some("--corrections"))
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
    let mut polygon_points = 0;
    let mut crossings = [0; 2]; // star, planet
    let mut max_polygon_delta = 0.0_f64;
    let mut max_polygon_bounds_delta = 0.0_f64;
    let mut max_polygon_time_delta = 0.0_f64;
    let mut max_where_coord_delta = 0.0_f64;
    let mut max_where_angle_delta = 0.0_f64;
    let mut max_where_fraction_delta = 0.0_f64;
    for (key, t, mode, stellar, expected_central, got) in results {
        let label = format!("{key} mode={mode}");
        let where_row: Vec<f64> = rows
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let mut flags = match got.kind {
            Some(LunarBodyOccultationKind::Partial) => 1,
            Some(LunarBodyOccultationKind::Total) => 2,
            None => 0,
        };
        if got.grazing {
            flags |= 8;
        }
        flags |= if got.centrality == OccultationCentrality::Central {
            16
        } else {
            32
        };
        assert_eq!(flags, where_row[0] as u32, "{label}: where flags");
        let coord_delta = point_delta(got.point, where_row[1], where_row[2]);
        max_where_coord_delta = max_where_coord_delta.max(coord_delta);
        assert!(coord_delta < 1e-6, "{label}: where point {coord_delta}°");
        let ph = got.phenomena;
        for (i, (a, b)) in [
            got.moon_radius_rad,
            got.target_radius_rad,
            got.margin_rad,
            ph.angular_distance_rad,
            ph.diameter_ratio,
            ph.magnitude,
            ph.obscuration,
            ph.occulted_fraction,
        ]
        .into_iter()
        .zip(&where_row[3..11])
        .enumerate()
        {
            let err = (a - b).abs();
            let tol = if i < 4 {
                3e-8
            } else if i == 5 {
                2e-3
            } else {
                1e-5_f64.max(b.abs() * 1e-9)
            };
            assert!(err < tol, "{label}: where geometry field {i}: {a} vs {b}");
            if i == 7 {
                max_where_fraction_delta = max_where_fraction_delta.max(err);
            }
        }
        let v = got.visibility;
        let vis_flags = u8::from(v.moon.altitude_rad >= 0.0)
            | (u8::from(v.target.altitude_rad >= 0.0) << 1)
            | (u8::from(v.sun.altitude_rad < 0.0) << 2);
        assert_eq!(
            vis_flags, where_row[11] as u8,
            "{label}: where visibility flags"
        );
        for (dir, expected) in [v.moon, v.target, v.sun]
            .into_iter()
            .zip(where_row[12..].chunks_exact(2))
        {
            let az = dir.azimuth_rad.unwrap() - expected[1];
            let delta = (dir.altitude_rad - expected[0])
                .abs()
                .max(az.sin().atan2(az.cos()).abs());
            max_where_angle_delta = max_where_angle_delta.max(delta);
            assert!(delta < 1e-7, "{label}: where horizon direction {delta} rad");
        }
        let got = got.ground_track;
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
            assert_eq!(row, [0.0, 0.0], "{label}: noncentral polygon");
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
        assert_eq!(track.center_line.first().unwrap().ut1, begin_ut1);
        assert_eq!(track.center_line.last().unwrap().ut1, end_ut1);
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
        let path_end = 10 + 3 * track.center_line.len() + 6 * track.outer_limits.len();
        let mut remaining = row[10..path_end].chunks_exact(3);
        let polygon = track.visible_region_polygon().unwrap();
        let cpp_polygon = &row[path_end..];
        let vertex_count = polygon.vertices.len();
        assert_eq!(
            vertex_count, cpp_polygon[0] as usize,
            "{label}: C++ polygon count"
        );
        assert_eq!(
            vertex_count,
            track.outer_limits.len() * 2,
            "{label}: no duplicate closing point"
        );
        assert_eq!(cpp_polygon.len(), 5 + 3 * vertex_count);
        polygon_points += vertex_count;
        let ordered = track
            .outer_limits
            .iter()
            .map(|p| p.north)
            .chain(track.outer_limits.iter().rev().map(|p| p.south));
        let mut raw_last: Option<f64> = None;
        let mut unwrapped_last: Option<f64> = None;
        let mut crosses = false;
        let count = track.center_line.len();
        let second_center = track.center_line[1].ut1;
        let penultimate_center = track.center_line[count - 2].ut1;
        let uses_tangent = |ut1| ut1 <= second_center || ut1 >= penultimate_center;
        for ((vertex, p), cpp) in polygon
            .vertices
            .iter()
            .zip(ordered)
            .zip(cpp_polygon[5..].chunks_exact(3))
        {
            assert_eq!(vertex.ut1, p.ut1, "{label}: stitch order");
            assert_eq!(
                vertex.latitude_deg, p.latitude_deg,
                "{label}: stitch latitude"
            );
            let time = (vertex.ut1.seconds_since(t) - cpp[0]).abs();
            max_polygon_time_delta = max_polygon_time_delta.max(time);
            assert!(time < 1e-6, "{label}: polygon timestamp {time} s");
            // Do not compare modulo 360° here: the branch/winding must match.
            let diff = (vertex.unwrapped_longitude_deg - cpp[1])
                .abs()
                .max((vertex.latitude_deg - cpp[2]).abs());
            max_polygon_delta = max_polygon_delta.max(diff);
            assert!(
                diff < MAP_COORD_TOL_DEG,
                "{label}: polygon coordinate {diff}°"
            );
            if let Some(last) = raw_last {
                crosses |= (p.longitude_deg - last).abs() > 180.0;
            }
            if let Some(last) = unwrapped_last {
                assert!(
                    (vertex.unwrapped_longitude_deg - last).abs() <= 180.0,
                    "{label}: longitude discontinuity"
                );
            }
            raw_last = Some(p.longitude_deg);
            unwrapped_last = Some(vertex.unwrapped_longitude_deg);
        }
        let bounds = polygon.bounds;
        for (a, b) in [
            bounds.min_unwrapped_longitude_deg,
            bounds.max_unwrapped_longitude_deg,
            bounds.min_latitude_deg,
            bounds.max_latitude_deg,
        ]
        .into_iter()
        .zip(&cpp_polygon[1..5])
        {
            let diff = (a - b).abs();
            max_polygon_bounds_delta = max_polygon_bounds_delta.max(diff);
            assert!(
                diff < MAP_COORD_TOL_DEG,
                "{label}: unwrapped polygon bounds {diff}°"
            );
        }
        if key.ends_with("-dateline") || (key == "mercury" && mode == 0) {
            assert!(crosses, "{label}: expected a real antimeridian crossing");
        }
        if crosses {
            crossings[usize::from(!stellar)] += 1;
            eprintln!(
                "{label}: antimeridian polygon {} points, longitude {:.3}° to {:.3}° unwrapped",
                vertex_count,
                bounds.min_unwrapped_longitude_deg,
                bounds.max_unwrapped_longitude_deg
            );
        }
        let mut center_max = 0.0_f64;
        let mut limit_max = 0.0_f64;
        for (i, p) in track.center_line.into_iter().enumerate() {
            let r = remaining.next().unwrap();
            assert!(
                (p.ut1.seconds_since(t) - r[0]).abs() < 1e-6,
                "{label}: center timestamp"
            );
            let diff = point_delta(p, r[1], r[2]);
            center_max = center_max.max(diff);
            if i != 0 && i + 1 != count {
                worst_interior = worst_interior.max(diff);
            }
            assert!(
                diff < MAP_COORD_TOL_DEG,
                "{label}: center coordinate {diff}°"
            );
        }
        for pair in track.outer_limits {
            assert_eq!(pair.north.ut1, pair.south.ut1);
            for p in [pair.north, pair.south] {
                let r = remaining.next().unwrap();
                assert!(
                    (p.ut1.seconds_since(t) - r[0]).abs() < 1e-6,
                    "{label}: limit timestamp"
                );
                let delta = point_delta(p, r[1], r[2]);
                limit_max = limit_max.max(delta);
                if p.ut1.seconds_since(begin_ut1) > 0.001 && end_ut1.seconds_since(p.ut1) > 0.001 {
                    worst_interior_limit = worst_interior_limit.max(delta);
                }
                // Limits next to an endpoint use that endpoint to estimate
                // the cross-track direction. Check the core separately.
                if !uses_tangent(p.ut1) {
                    worst_core_limit = worst_core_limit.max(delta);
                }
                assert!(
                    delta < MAP_COORD_TOL_DEG,
                    "{label}: limit coordinate {delta}°"
                );
            }
        }
        assert!(remaining.next().is_none() && remaining.remainder().is_empty());
        eprintln!("{label}: center {center_max:.3e}°, limits {limit_max:.3e}°");
        worst_center = worst_center.max(center_max);
        worst_limits = worst_limits.max(limit_max);
    }
    assert!(rows.next().is_none());
    eprintln!("where: max location {max_where_coord_delta:.3e}°, horizon {max_where_angle_delta:.3e} rad, occulted fraction {max_where_fraction_delta:.3e}");
    assert!(crossings[0] >= 2 && crossings[1] >= 1);
    eprintln!("{polygon_points} polygon vertices; dateline cases {crossings:?} (star, planet); polygon max {max_polygon_delta:.3e}°, bounds {max_polygon_bounds_delta:.3e}°, timestamps {max_polygon_time_delta:.3e} s");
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
