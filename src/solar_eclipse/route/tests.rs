use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use super::*;
use crate::SolarEclipseGeometry;

pub(super) fn oracle_geometry(
    [axis, penumbra, core, margin, central, lat, lon]: [f64; 7],
    tt: JulianDate,
    eph: &Ephemeris,
) -> SolarEclipseGeometry {
    SolarEclipseGeometry {
        axis_distance_km: axis,
        penumbra_radius_km: penumbra,
        core_radius_km: core,
        penumbral_margin_km: margin,
        central_margin_km: central,
        axis_location: (lat.is_finite() && lon.is_finite()).then(|| {
            path_point(
                eph,
                tt,
                Geo {
                    lat: lat.to_radians(),
                    lon: lon.to_radians(),
                },
            )
            .unwrap()
        }),
    }
}

pub(super) fn assert_geometry(
    actual: SolarEclipseGeometry,
    expected: SolarEclipseGeometry,
    name: &str,
) {
    for (a, e) in [
        (actual.axis_distance_km, expected.axis_distance_km),
        (actual.penumbra_radius_km, expected.penumbra_radius_km),
        (actual.core_radius_km, expected.core_radius_km),
        (actual.penumbral_margin_km, expected.penumbral_margin_km),
        (actual.central_margin_km, expected.central_margin_km),
    ] {
        assert!(
            (a - e).abs() < 1e-4,
            "{name}: geometry {actual:?} vs {expected:?}"
        );
    }
    match (actual.axis_location, expected.axis_location) {
        (Some(a), Some(e)) => {
            assert!(
                (a.latitude_deg - e.latitude_deg).abs() < 2e-5,
                "{name}: axis {a:?} vs {e:?}"
            );
            let lon = (a.longitude_deg - e.longitude_deg + 180.0).rem_euclid(360.0) - 180.0;
            assert!(lon.abs() < 2e-5, "{name}: axis {a:?} vs {e:?}");
        }
        (None, None) => {}
        _ => panic!("{name}: axis location {actual:?} vs {expected:?}"),
    }
}
use crate::solar_eclipse::geometry::Shadow;
use crate::{JplRelease, SolarEclipseContacts};

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

fn assert_center_grid(
    label: &str,
    seed: JulianDate,
    event: SolarEclipse,
    samples: usize,
    times: impl Iterator<Item = f64>,
) {
    let start = event.contacts.c1.unwrap();
    let end = event.contacts.c4.unwrap();
    let padding = (end.seconds_since(start) / 86_400.0 / samples as f64) * 10.0;
    let left = shift_days(start, -padding).unwrap();
    let right = shift_days(end, padding).unwrap();
    let span = days_from(right, left);
    let steps = samples + 20;
    let times_on_grid: Vec<_> = (0..=steps)
        .map(|i| {
            let phase = PI * i as f64 / steps as f64;
            let epoch = shift_days(left, span * (0.5 - 0.5 * phase.cos())).unwrap();
            epoch.seconds_since(seed)
        })
        .collect();
    let (start, end) = (start.seconds_since(seed), end.seconds_since(seed));
    let mut interior = 0;
    for t in times {
        const TOLERANCE_S: f64 = 1e-7;
        if (t - start).abs() <= TOLERANCE_S || (t - end).abs() <= TOLERANCE_S {
            // The center endpoints are tagged with contact times, not mesh epochs.
            continue;
        }
        let i = times_on_grid.partition_point(|&s| s < t - TOLERANCE_S);
        assert!(
            times_on_grid
                .get(i)
                .is_some_and(|&s| (s - t).abs() <= TOLERANCE_S),
            "{label}: {t} is off the {steps}-step grid"
        );
        interior += 1;
    }
    assert!(
        interior > samples / 2,
        "{label}: too few sampled center points"
    );
}

fn differences(
    point: &SolarEclipsePathPoint,
    seed: JulianDate,
    [tt, ut1, lat, lon]: [f64; 4],
) -> [f64; 3] {
    [
        (point.jd_tt.seconds_since(seed) - tt)
            .abs()
            .max((point.jd_ut1.seconds_since(seed) - ut1).abs()),
        (point.latitude_deg - lat).abs(),
        ((point.longitude_deg - lon + 180.0).rem_euclid(360.0) - 180.0).abs(),
    ]
}

#[test]
#[ignore = "requires DE441 OPM2 and the separate Taiyin route oracle"]
fn geographic_route_curves_match_cpp() {
    use SolarEclipseKind::*;
    let cases = [
        (
            "2024 total (minimum resolution)",
            2_460_409.26,
            false,
            32,
            Some(Total),
        ),
        ("2024 total", 2_460_409.26, false, 400, Some(Total)),
        ("2023 annular", 2_460_232.25, true, 400, Some(Annular)),
        ("2023 hybrid", 2_460_054.68, false, 512, Some(Hybrid)),
        ("2013 short hybrid", 2_456_600.03, true, 4096, Some(Hybrid)),
        (
            "2000 shallow partial",
            2_451_727.314_234_363,
            true,
            400,
            Some(Partial),
        ),
        ("2025 March partial", 2_460_763.95, false, 32, Some(Partial)),
        (
            "2025 September partial",
            2_460_940.32,
            true,
            400,
            Some(Partial),
        ),
        ("ordinary May 2024 new moon", 2_460_439.0, false, 32, None),
    ];
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"));
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut request = String::new();
    for &(_, seed, ut1, samples, _) in &cases {
        let (day, fraction) = jd(seed).parts();
        writeln!(request, "{} {day} {fraction:.17e} {samples}", u8::from(ut1)).unwrap();
    }
    let mut child = Command::new(
        std::env::var_os("LUNA_SOLAR_PATH_ORACLE").expect("set LUNA_SOLAR_PATH_ORACLE"),
    )
    .arg(root)
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(request.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let mut rows = std::str::from_utf8(&output.stdout).unwrap().lines();
    for (name, seed, ut1, samples, expected_kind) in cases {
        let seed = jd(seed);
        let mut header = rows.next().unwrap().split_whitespace();
        let code = header.next().unwrap().parse::<u32>().unwrap();
        let mut read_tt = || {
            let day = header.next().unwrap().parse::<i64>().unwrap();
            let fraction = header.next().unwrap().parse::<f64>().unwrap();
            JulianDate::from_parts(day, fraction).ok()
        };
        let [peak, p1, c1, c4, p4] = std::array::from_fn(|_| read_tt());
        let cpp_geometry: [f64; 7] =
            std::array::from_fn(|_| header.next().unwrap().parse().unwrap());
        let mut cpp: [Vec<[f64; 4]>; 9] = std::array::from_fn(|_| Vec::new());
        for row in rows.by_ref().take_while(|&line| line != "end") {
            let mut fields = row.split_whitespace();
            let index = match fields.next().unwrap() {
                "8" => 0,
                "11" => 1,
                "12" => 2,
                "9" => 3,
                "10" => 4,
                "4" => 5,
                "5" => 6,
                "6" => 7,
                "7" => 8,
                kind => panic!("unexpected kind {kind}"),
            };
            cpp[index].push(std::array::from_fn(|_| {
                fields.next().unwrap().parse().unwrap()
            }));
        }
        let path = if ut1 {
            eph.solar_eclipse_path_ut1(seed, samples)
        } else {
            eph.solar_eclipse_path_tt(seed, samples)
        }
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(path.as_ref().map(|p| p.kind), expected_kind, "{name}");
        let Some(independent_path) = path else {
            assert_eq!(code, 0, "{name}");
            assert!(cpp.iter().all(Vec::is_empty), "{name}");
            continue;
        };
        assert_eq!(
            code,
            match independent_path.kind {
                Total => 4,
                Annular => 8,
                Hybrid => 16,
                Partial => 2,
            },
            "{name}"
        );
        let reference = SolarEclipse {
            kind: independent_path.kind,
            maximum: peak.unwrap(),
            geometry: oracle_geometry(cpp_geometry, peak.unwrap(), &eph),
            contacts: SolarEclipseContacts {
                p1: p1.unwrap(),
                c1,
                c4,
                p4: p4.unwrap(),
            },
        };
        let near_tt = if ut1 {
            eph.ut1_to_tt(seed).unwrap()
        } else {
            seed
        };
        let actual = eph
            .solve_filtered_solar_seed(
                meeus_solar_seed(meeus_index(near_tt)).unwrap(),
                None,
                false,
                Default::default(),
                crate::eclipse_search::EclipseModels::default(),
            )
            .unwrap()
            .unwrap();
        assert_geometry(actual.geometry, reference.geometry, name);
        let actual_epochs = [
            Some(actual.maximum),
            Some(actual.contacts.p1),
            actual.contacts.c1,
            actual.contacts.c4,
            Some(actual.contacts.p4),
        ];
        let event_gaps: [f64; 5] =
            std::array::from_fn(|i| match (actual_epochs[i], [peak, p1, c1, c4, p4][i]) {
                (Some(a), Some(b)) => a.seconds_since(b).abs(),
                (None, None) => 0.0,
                _ => panic!("{name}: event contact {i} missing on one side"),
            });
        assert!(
            event_gaps.iter().all(|&gap| gap < 0.002),
            "{name}: independent event timing {event_gaps:?}"
        );

        // Each public API must use the integer grid from its own independently
        // solved contacts. Check absolute sample epochs as well as point counts:
        // matching each other would not catch both implementations oversampling.
        if independent_path.kind == Partial {
            assert!(independent_path.center_line.is_empty());
            assert!(independent_path.north_limit.is_empty());
            assert!(independent_path.south_limit.is_empty());
        } else {
            assert_center_grid(
                &format!("{name} C++"),
                seed,
                reference,
                samples,
                cpp[0].iter().map(|row| row[0]),
            );
            assert_center_grid(
                &format!("{name} Rust"),
                seed,
                actual,
                samples,
                independent_path
                    .center_line
                    .iter()
                    .map(|point| point.jd_tt.seconds_since(seed)),
            );
        }

        // Separately isolate geometric differences with the same event epochs.
        let path = eph
            .solar_route_curves(reference, samples, EclipseModels::default())
            .unwrap();
        if name == "2023 hybrid" {
            // This route crosses the antimeridian; compare longitudes
            // with a signed angular difference, not raw subtraction.
            assert!(path
                .center_line
                .windows(2)
                .any(|w| (w[0].longitude_deg - w[1].longitude_deg).abs() > 180.0));
        }
        if name == "2013 short hybrid" {
            // Re-evaluate the exact shadow on the dense path's early/late
            // samples. This must cover the short annular segment as well
            // as the total phase in the middle of the track.
            let center = &path.center_line;
            let is_total = |eph: &mut Ephemeris, point: &SolarEclipsePathPoint| {
                let shadow = Shadow::from_pair(exact_pair(eph, point.jd_tt).unwrap()).unwrap();
                (shadow.central().unwrap() >= 0.0).then(|| shadow.central_is_total(false).unwrap())
            };
            assert_eq!(is_total(&mut eph, &center[center.len() / 2]), Some(true));
            assert!(center
                .iter()
                .take(64)
                .chain(center.iter().rev().take(64))
                .any(|p| is_total(&mut eph, p) == Some(false)));
        }
        let point_counts = [
            path.center_line.len(),
            path.north_limit.len(),
            path.south_limit.len(),
            path.penumbral_north_limit.len(),
            path.penumbral_south_limit.len(),
            path.penumbral_horizon.sunrise_a.len(),
            path.penumbral_horizon.sunrise_b.len(),
            path.penumbral_horizon.sunset_a.len(),
            path.penumbral_horizon.sunset_b.len(),
        ];
        if name == "2025 March partial" {
            assert!(path.penumbral_north_limit.is_empty());
            assert!(!path.penumbral_south_limit.is_empty());
        } else if name == "2025 September partial" || name == "2000 shallow partial" {
            assert!(!path.penumbral_north_limit.is_empty());
            assert!(path.penumbral_south_limit.is_empty());
        } else {
            assert!(!path.penumbral_north_limit.is_empty());
            assert!(!path.penumbral_south_limit.is_empty());
        }
        if name == "2024 total" {
            // The projected horizon endpoint can precede the previous
            // mesh epoch in TT. Do not time-sort the penumbral polyline.
            assert!(path
                .penumbral_north_limit
                .windows(2)
                .any(|w| w[1].jd_tt < w[0].jd_tt));
        }
        let horizon = &path.penumbral_horizon;
        if name == "2025 March partial" {
            assert!(horizon
                .sunrise_a
                .windows(2)
                .any(|w| (w[1].longitude_deg - w[0].longitude_deg).abs() > 180.0));
        }
        if name == "2025 September partial" {
            assert!(horizon.sunrise_b.iter().any(|p| p.latitude_deg < -89.0));
            assert!(horizon
                .sunrise_b
                .windows(2)
                .any(|w| (w[1].longitude_deg - w[0].longitude_deg).abs() > 180.0));
        }
        assert!(
            !horizon.sunrise_a.is_empty() || !horizon.sunset_a.is_empty(),
            "{name}"
        );
        assert_eq!(
            horizon.sunrise_a.first(),
            horizon.sunrise_b.first(),
            "{name}: shared sunrise join"
        );
        if let Some(north) = path.penumbral_north_limit.last() {
            assert!(
                horizon.sunset_a.contains(north),
                "{name}: north limit to sunset A"
            );
        }
        if let Some(south) = path.penumbral_south_limit.last() {
            assert!(
                horizon.sunset_b.contains(south),
                "{name}: south limit to sunset B"
            );
        }
        let mut worst: [[f64; 3]; 9] = [[0.0; 3]; 9];
        let mut independent_worst: [[f64; 3]; 9] = [[0.0; 3]; 9];
        for (index, ((rust, independent), cpp)) in [
            path.center_line,
            path.north_limit,
            path.south_limit,
            path.penumbral_north_limit,
            path.penumbral_south_limit,
            path.penumbral_horizon.sunrise_a,
            path.penumbral_horizon.sunrise_b,
            path.penumbral_horizon.sunset_a,
            path.penumbral_horizon.sunset_b,
        ]
        .into_iter()
        .zip([
            independent_path.center_line,
            independent_path.north_limit,
            independent_path.south_limit,
            independent_path.penumbral_north_limit,
            independent_path.penumbral_south_limit,
            independent_path.penumbral_horizon.sunrise_a,
            independent_path.penumbral_horizon.sunrise_b,
            independent_path.penumbral_horizon.sunset_a,
            independent_path.penumbral_horizon.sunset_b,
        ])
        .zip(cpp)
        .enumerate()
        {
            if index < 3 && path.kind != Partial {
                assert!(
                    rust.len() > samples / 2,
                    "{name}: core curve {index} too short"
                );
            }
            assert_eq!(
                independent.len(),
                cpp.len(),
                "{name}: curve {index} independent point count"
            );
            assert_eq!(
                rust.len(),
                cpp.len(),
                "{name}: curve {index} shared point count"
            );
            if index < 3 {
                assert!(rust.windows(2).all(|w| w[0].jd_tt <= w[1].jd_tt));
                assert!(independent.windows(2).all(|w| w[0].jd_tt <= w[1].jd_tt));
            }
            for ((rust, own), cpp) in rust.iter().zip(&independent).zip(cpp) {
                for (point, maxima) in [
                    (rust, &mut worst[index]),
                    (own, &mut independent_worst[index]),
                ] {
                    for (w, g) in maxima.iter_mut().zip(differences(point, seed, cpp)) {
                        *w = w.max(g);
                    }
                }
            }
        }
        println!("{name}: {} steps, {point_counts:?} points; event gaps (s) {event_gaps:?}; independent {independent_worst:?}, shared {worst:?} [s, lat°, lon°]", samples + 20);
        assert!(
            independent_worst[..3]
                .iter()
                .all(|w| w[0] < 0.002 && w[1] < 5e-4 && w[2] < 5e-4),
            "{name}: independent core curves {independent_worst:?}"
        );
        assert!(
            independent_worst[3..5]
                .iter()
                .all(|w| w[0] < 5e-6 && w[1] < 1e-6 && w[2] < 1e-6),
            "{name}: independent penumbral curves {independent_worst:?}"
        );
        assert!(
            independent_worst[5..]
                .iter()
                .all(|w| w[0] < 5e-6 && w[1] < 1e-6 && w[2] < 1e-6),
            "{name}: independent horizon curves {independent_worst:?}"
        );
        assert!(
            worst
                .iter()
                .all(|w| w[0] < 1e-5 && w[1] < 1e-6 && w[2] < 1e-6),
            "{name}: {worst:?}"
        );
    }
    assert!(rows.next().is_none());
    assert!(matches!(
        eph.solar_eclipse_path_tt(jd(2_460_409.26), 31),
        Err(Error::InvalidSolarRouteSampleCount)
    ));
    assert!(matches!(
        eph.solar_eclipse_path_tt(jd(2_460_409.26), 4097),
        Err(Error::InvalidSolarRouteSampleCount)
    ));
    let ancient = (1_400_000..1_400_365)
        .map(|day| jd(f64::from(day)))
        .find(|&tt| meeus_filter(meeus_index(tt)))
        .unwrap();
    assert!(matches!(
        eph.solar_eclipse_path_tt(ancient, 400),
        Err(Error::OutOfCoverage(_))
    ));
}
