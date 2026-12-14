use rust_eph::{
    ApparentFrame, EclipseModels, EclipseMoonRadius, Ephemeris, JplRelease, JulianDate,
    LunarApogeeModel, LunarLimbModel, SolarEclipsePathPoint, SolarEclipseRouteRow,
};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn source() -> (PathBuf, Ephemeris) {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|name| shard.join(format!("{name}.opm2")));
    (
        shard,
        Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap(),
    )
}

fn reference(oracle: &str, shard: &Path, limb: Option<&Path>, input: String) -> Vec<Vec<f64>> {
    let mut proc = Command::new(std::env::var_os(oracle).unwrap_or_else(|| panic!("set {oracle}")))
        .arg(shard)
        .args(limb)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    proc.stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = proc.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .map(|row| {
            row.split_whitespace()
                .map(|field| field.parse().unwrap())
                .collect()
        })
        .collect()
}

fn near(a: f64, b: f64, tol: f64, field: &str) {
    assert!(
        (a - b).abs() <= tol,
        "{field}: {a:.15e} vs {b:.15e}, difference {:.8e}",
        a - b
    );
}

fn optional(a: Option<f64>, b: f64, tol: f64, field: &str) {
    if let Some(a) = a {
        near(a, b, tol, field);
    } else {
        assert!(b.is_nan(), "{field}: missing {b}");
    }
}

fn points(points: impl IntoIterator<Item = Option<SolarEclipsePathPoint>>, cpp: &[f64]) {
    for (point, reference) in points.into_iter().zip(cpp.chunks_exact(2)) {
        if let Some(p) = point {
            near(p.latitude_deg, reference[0], 5e-7, "latitude");
            near(
                (p.longitude_deg - reference[1] + 180.0).rem_euclid(360.0),
                180.0,
                5e-7,
                "longitude",
            );
        } else {
            assert!(
                reference.iter().all(|v| v.is_nan()),
                "C++ point {reference:?} absent in Rust"
            );
        }
    }
}

#[derive(Default)]
struct RouteAngleComparison {
    count: usize,
    without_center: usize,
    type_mask: u8,
    max_altitude_deg: f64,
    max_azimuth_deg: f64,
}

fn compare_row(
    row: SolarEclipseRouteRow,
    epoch: JulianDate,
    cpp: &[f64],
    angles: &mut RouteAngleComparison,
) {
    near(row.jd_tt.seconds_since(epoch), cpp[0], 1e-5, "TT");
    near(row.jd_ut1.seconds_since(epoch), cpp[1], 1e-5, "UT1");
    optional(row.path_width_km, cpp[2], 1e-3, "width km");
    optional(row.duration_seconds, cpp[3], 0.002, "duration seconds");
    let route_points = [
        row.center_line,
        row.penumbral_north_limit,
        row.penumbral_south_limit,
        row.north_limit,
        row.south_limit,
        row.half_magnitude_north_limit,
        row.half_magnitude_south_limit,
    ];
    assert_eq!(cpp.len(), 6 + route_points.len() * 4);
    for (i, (point, reference)) in route_points
        .into_iter()
        .zip(cpp[6..].chunks_exact(4))
        .enumerate()
    {
        points([point.map(Into::into)], &reference[..2]);
        if let Some(p) = point {
            near(
                p.sun_altitude_deg,
                reference[2],
                5e-7,
                "route point solar altitude",
            );
            let az = (p.sun_azimuth_deg - reference[3] + 180.0).rem_euclid(360.0) - 180.0;
            near(az, 0.0, 5e-7, "route point solar azimuth");
            angles.count += 1;
            angles.without_center += usize::from(row.center_line.is_none());
            angles.type_mask |= 1 << i;
            angles.max_altitude_deg = angles
                .max_altitude_deg
                .max((p.sun_altitude_deg - reference[2]).abs());
            angles.max_azimuth_deg = angles.max_azimuth_deg.max(az.abs());
        } else {
            assert!(reference[2..].iter().all(|v| v.is_nan()));
        }
    }
    optional(row.sun_altitude_deg, cpp[4], 5e-7, "solar altitude");
    optional(row.sun_azimuth_deg, cpp[5], 5e-7, "solar azimuth");
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin route oracle"]
fn modeled_where_and_route_rows_match_cpp() {
    let (shard, mut eph) = source();
    let limb_path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
    let limb = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let cases = [
        ('W', 3, 2_460_409, 0.262), // Almanac radius and Kaguya at greatest total eclipse.
        ('w', 1, 2_460_054, 0.678), // Hybrid in UT1.
        ('R', 1, 2_460_409, 0.262), // Profiled central duration.
        ('r', 2, 2_460_232, 0.247), // Annular, Almanac radius.
        ('r', 0, 2_460_054, 0.678), // Hybrid, in UT1.
        ('R', 0, 2_460_409, 0.196), // Closed core width at low solar altitude.
        ('R', 0, 2_460_763, 0.95),  // Partial event has no central duration or width.
        ('B', 0, 2_460_409, 0.2),   // An incomplete final step.
        ('b', 0, 2_460_232, 0.246), // UT1 grid preserves the supplied endpoints.
    ];
    let mut request = String::new();
    for (mode, opts, day, f) in cases {
        write!(request, "{mode} {opts} {day} {f:.17}").unwrap();
        if matches!(mode, 'B' | 'b') {
            write!(request, " 1234 11").unwrap();
        }
        request.push('\n');
    }
    let rows = reference(
        "LUNA_ROUTE_APOGEE_ORACLE",
        &shard,
        Some(&limb_path),
        request,
    );
    let mut rows = rows.iter();
    let mut angles = RouteAngleComparison::default();
    for (mode, opts, day, f) in cases {
        let epoch = JulianDate::from_parts(day, f).unwrap();
        let models = (if opts & 1 == 0 {
            EclipseModels::default()
        } else {
            EclipseModels::with_limb(&limb)
        })
        .with_moon_radius(if opts & 2 == 0 {
            EclipseMoonRadius::Mean
        } else {
            EclipseMoonRadius::Almanac
        });
        if matches!(mode, 'W' | 'w') {
            let w = if mode == 'W' {
                eph.solar_eclipse_where_tt_with_models(epoch, models)
            } else {
                eph.solar_eclipse_where_ut1_with_models(epoch, models)
            }
            .unwrap();
            let cpp = rows.next().unwrap();
            near(w.jd_tt.seconds_since(epoch), cpp[0], 1e-5, "where TT");
            near(w.jd_ut1.seconds_since(epoch), cpp[1], 1e-5, "where UT1");
            points(
                [
                    w.center_line,
                    w.penumbral_north_limit,
                    w.penumbral_south_limit,
                    w.north_limit,
                    w.south_limit,
                ],
                &cpp[2..12],
            );
            optional(
                w.center_circumstances.map(|c| c.moon_angular_radius_deg),
                cpp[12],
                2e-9,
                "Moon radius",
            );
        } else if matches!(mode, 'R' | 'r') {
            let r = if mode == 'R' {
                eph.solar_eclipse_route_row_tt(epoch, models)
            } else {
                eph.solar_eclipse_route_row_ut1(epoch, models)
            }
            .unwrap();
            if day == 2_460_409 && f == 0.196 {
                assert!(
                    r.sun_altitude_deg.is_some_and(|alt| alt < 12.0) && r.path_width_km.is_some()
                );
            }
            compare_row(r, epoch, rows.next().unwrap(), &mut angles);
        } else {
            let end = epoch.add_seconds(1234.0).unwrap();
            let result = if mode == 'B' {
                eph.solar_eclipse_route_rows_tt(epoch, end, 11.0, models)
            } else {
                eph.solar_eclipse_route_rows_ut1(epoch, end, 11.0, models)
            }
            .unwrap();
            assert_eq!(result.len(), rows.next().unwrap()[0] as usize);
            assert_eq!(
                if mode == 'B' {
                    result.last().unwrap().jd_tt
                } else {
                    result.last().unwrap().jd_ut1
                },
                end
            );
            for row in result {
                compare_row(row, epoch, rows.next().unwrap(), &mut angles);
            }
        }
    }
    assert!(rows.next().is_none());
    assert_eq!(
        angles.type_mask, 0b111_1111,
        "all route point kinds exercised"
    );
    assert!(angles.without_center > 0, "boundary angles with no center");
    eprintln!(
        "{} route points ({} with no center): max altitude/azimuth differences {:.6e}°/{:.6e}°",
        angles.count, angles.without_center, angles.max_altitude_deg, angles.max_azimuth_deg,
    );
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin lunar apogee oracle"]
fn lunar_apogees_and_rates_match_cpp() {
    let mut cases = Vec::new();
    for (d, f) in [(2_451_545, 0.0), (2_460_409, 0.262), (2_460_232, 0.247)] {
        for model in ['A', 'a', 'F'] {
            for frame in 0..=2 {
                cases.push((model, frame, d, f));
            }
        }
    }
    for (d, f) in [
        (-3_101_016, 0.5),
        (-3_100_016, 0.499),
        (-3_100_016, 0.5),
        (-2_753_028, 0.0),
        (-2_734_766, 0.5),
        (-2_716_503, 0.0),
    ] {
        cases.push(('F', 0, d, f));
    }
    compare_apogees("LUNA_ROUTE_APOGEE_ORACLE", cases);
}

#[test]
#[ignore = "requires the normally compiled Taiyin lunar apogee oracle"]
fn lunar_apogee_future_fit_matches_cpp_with_default_compiler_flags() {
    // Include the worst interior point of the previous fit and the far
    // coverage edge. Do not mask ill-conditioned fits by disabling FMA.
    let mut cases = vec![
        ('F', 0, 7_748_045, 0.773600001),
        ('F', 0, 8_000_016, 0.499),
        ('F', 0, 8_000_016, 0.5),
        ('F', 0, 8_000_016, 0.501),
        ('F', 0, 8_000_116, 0.5),
    ];
    cases.extend((0..120).map(|i| ('F', 0, 7_405_045 + 5000 * i, 0.173)));
    compare_apogees("LUNA_ROUTE_APOGEE_ORACLE", cases);
}

fn compare_apogees(oracle: &str, cases: Vec<(char, usize, i64, f64)>) {
    let (shard, mut eph) = source();
    let mut request = String::new();
    for (mode, frame, day, f) in &cases {
        writeln!(request, "{mode} {frame} {day} {f:.17}").unwrap();
    }
    let rows = reference(oracle, &shard, None, request);
    assert_eq!(cases.len(), rows.len());
    let mut worst = [0.0_f64; 6];
    for ((mode, frame, day, f), cpp) in cases.into_iter().zip(rows) {
        let model = match mode {
            'F' => LunarApogeeModel::FittedDe441,
            'a' => LunarApogeeModel::OsculatingApparent(Default::default()),
            _ => LunarApogeeModel::OsculatingGeometric,
        };
        let frame = match frame {
            0 => ApparentFrame::Icrf,
            1 => ApparentFrame::MeanEclipticOfDate,
            _ => ApparentFrame::TrueEclipticOfDate,
        };
        let tt = JulianDate::from_parts(day, f).unwrap();
        let a = eph.lunar_apogee_tt(tt, frame, model).unwrap();
        if day > 0 && day < 3_000_000 {
            let ut = eph.tt_to_ut1(tt).unwrap();
            let from_ut = eph.lunar_apogee_ut1(ut, frame, model).unwrap();
            near(
                from_ut.longitude_rad,
                a.longitude_rad,
                2e-10,
                "UT1 apogee longitude",
            );
        }
        let lon = (a.longitude_rad - cpp[0] + std::f64::consts::PI)
            .rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        let actual = [
            lon,
            a.latitude_rad - cpp[1],
            a.longitude_rate_rad_per_day - cpp[2],
            a.latitude_rate_rad_per_day - cpp[3],
            a.distance_km - cpp[4],
            a.distance_rate_km_per_day - cpp[5],
        ];
        for (i, diff) in actual.into_iter().enumerate() {
            let tol = [2e-9, 2e-9, 2e-8, 2e-8, 2e-4, 2e-4][i];
            assert!(
                diff.abs() < tol,
                "{mode} {day} {frame:?} field {i}: {diff:e}, Rust {a:?} vs {cpp:?}"
            );
            worst[i] = worst[i].max(diff.abs());
        }
        assert_eq!(a.extrapolated, cpp[6] != 0.0);
    }
    eprintln!(
        "lunar apogee max absolute differences [rad, rad, rad/day, rad/day, km, km/day]: {worst:?}"
    );
}
