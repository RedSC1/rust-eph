use super::tests::{assert_geometry, oracle_geometry};
use super::*;
use crate::{JplRelease, SolarEclipseContacts};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

fn source_code(layer: usize, edge: SolarEclipseMapEdge) -> u32 {
    use SolarEclipseMapEdge::*;
    match (layer, edge) {
        (0, NorthLimit) => 11,
        (0, SouthLimit) => 12,
        (0, BeginHorizon) => 18,
        (0, EndHorizon) => 19,
        (1, NorthLimit) => 9,
        (1, SouthLimit) => 10,
        (1, SunriseA) => 4,
        (1, SunriseB) => 5,
        (1, SunsetA) => 6,
        (1, SunsetB) => 7,
        (2, NorthLimit) => 13,
        (2, SouthLimit) => 14,
        (2, SunriseA) => 20,
        (2, SunriseB) => 21,
        (2, SunsetA) => 22,
        (2, SunsetB) => 23,
        _ => panic!("invalid map edge {edge:?} for layer {layer}"),
    }
}

fn point_code(layer: usize, vertex: &SolarEclipseMapVertex) -> u32 {
    use SolarEclipseMapEdge::*;
    if vertex.is_closing_vertex {
        return 2;
    }
    match (layer, vertex.edge) {
        (0, NorthLimit) => 0,
        (0, SouthLimit) => 1,
        (0, BeginHorizon) => 7,
        (0, EndHorizon) => 8,
        (1, NorthLimit | SunriseA | SunsetA) => 3,
        (1, SouthLimit | SunriseB | SunsetB) => 4,
        (2, NorthLimit | SunriseA | SunsetA) => 5,
        (2, SouthLimit | SunriseB | SunsetB) => 6,
        _ => unreachable!(),
    }
}

fn assert_core_junctions(core: &SolarEclipsePolygon) {
    let vertices = &core.vertices;
    assert_eq!(
        vertices.first().unwrap().point,
        vertices.last().unwrap().point
    );
    for pair in vertices
        .windows(2)
        .filter(|pair| pair[0].edge != pair[1].edge)
    {
        assert_eq!(pair[0].point.latitude_deg, pair[1].point.latitude_deg);
        assert_eq!(pair[0].point.longitude_deg, pair[1].point.longitude_deg);
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the separately built Taiyin path oracle"]
fn map_polygons_match_cpp() {
    compare_map_polygons(EclipseModels::default(), None);
}

#[test]
#[ignore = "requires DE441 OPM2 and the separately built Taiyin path oracle"]
fn corrected_map_polygons_match_cpp() {
    let deflectors = [
        crate::Deflector::SUN,
        crate::Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let models = EclipseModels::with_corrections(ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    })
    .unwrap();
    compare_map_polygons(models, None);
}

#[test]
#[ignore = "requires DE441 OPM2 and the separately built Taiyin path oracle"]
fn almanac_map_polygons_match_cpp() {
    compare_map_polygons(
        EclipseModels::default().with_moon_radius(crate::EclipseMoonRadius::Almanac),
        None,
    );
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the separately built Taiyin path oracle"]
fn profiled_map_polygons_match_cpp() {
    let limb_path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
    let limb = crate::LunarLimbModel::load_tll1(&limb_path).unwrap();
    compare_map_polygons(EclipseModels::with_limb(&limb), Some(limb_path));
}

fn compare_map_polygons(models: EclipseModels<'_>, limb_path: Option<PathBuf>) {
    use SolarEclipseKind::*;
    let all_cases = [
        ("2024 total", 2_460_409.26, false, 400, Some(Total)),
        ("2023 annular", 2_460_232.25, true, 400, Some(Annular)),
        (
            "2023 hybrid across date line",
            2_460_054.68,
            false,
            512,
            Some(Hybrid),
        ),
        ("2013 short hybrid", 2_456_600.03, true, 4096, Some(Hybrid)),
        (
            "2025 March partial at minimum resolution",
            2_460_763.95,
            false,
            32,
            Some(Partial),
        ),
        (
            "2025 September polar partial",
            2_460_940.32,
            true,
            400,
            Some(Partial),
        ),
        (
            "2000 shallow partial (no half-magnitude ring)",
            2_451_727.314234363,
            true,
            400,
            Some(Partial),
        ),
        ("ordinary 2024 new moon", 2_460_439.0, false, 32, None),
    ];
    let cases: Vec<_> = if limb_path.is_some() {
        [0, 1, 2, 4, 5]
            .into_iter()
            .map(|i| all_cases[i])
            .chain([256, 513, 1024, 4096].map(|samples| {
                let (name, jd, ut1, _, expected) = all_cases[2];
                (name, jd, ut1, samples, expected)
            }))
            .collect()
    } else {
        all_cases.into_iter().collect()
    };
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"));
    let names = ["sun", "emb", "moon", "jupiter"];
    let paths = names[..3 + usize::from(models.corrections.is_some())]
        .iter()
        .map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut request = String::new();
    for &(_, seed, ut1, samples, _) in &cases {
        let (day, fraction) = JulianDate::from_jd(seed).unwrap().parts();
        writeln!(request, "{} {day} {fraction:.17e} {samples}", u8::from(ut1)).unwrap();
    }
    let mut command = Command::new(
        std::env::var_os("LUNA_SOLAR_PATH_ORACLE").expect("set LUNA_SOLAR_PATH_ORACLE"),
    );
    command
        .arg(root)
        .arg("--map")
        .args(models.corrections.is_some().then_some("--corrections"))
        .args((models.moon_radius == crate::EclipseMoonRadius::Almanac).then_some("--almanac"));
    if let Some(path) = &limb_path {
        command.arg("--limb").arg(path);
    }
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(request.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    let mut rows = stdout.lines();
    for (name, seed, ut1, samples, mut expected) in cases {
        if models.moon_radius == crate::EclipseMoonRadius::Almanac && name == "2013 short hybrid" {
            expected = Some(Total);
        }
        let seed = JulianDate::from_jd(seed).unwrap();
        let mut header = rows.next().unwrap().split_whitespace();
        let cpp_kind = header.next().unwrap().parse::<u32>().unwrap();
        let [peak, p1, c1, c4, p4] = std::array::from_fn(|_| {
            JulianDate::from_parts(
                header.next().unwrap().parse().unwrap(),
                header.next().unwrap().parse().unwrap(),
            )
            .ok()
        });
        let cpp_geometry = std::array::from_fn(|_| header.next().unwrap().parse::<f64>().unwrap());
        let mut summary = rows.next().unwrap().split_whitespace();
        let flags = summary.next().unwrap().parse::<u32>().unwrap();
        let counts: [usize; 3] = std::array::from_fn(|_| summary.next().unwrap().parse().unwrap());
        let bounds: [f64; 4] = std::array::from_fn(|_| summary.next().unwrap().parse().unwrap());
        let independent = if ut1 {
            eph.solar_eclipse_map_ut1_with_models(seed, samples, models)
        } else {
            eph.solar_eclipse_map_tt_with_models(seed, samples, models)
        }
        .unwrap();
        assert_eq!(
            independent.as_ref().map(|m| m.path.kind),
            expected,
            "{name}"
        );
        let Some(independent) = independent else {
            assert_eq!((cpp_kind, counts), (0, [0; 3]));
            assert_eq!(rows.next(), Some("end"));
            continue;
        };
        assert_eq!(
            cpp_kind,
            match independent.path.kind {
                Total => 4,
                Annular => 8,
                Hybrid => 16,
                Partial => 2,
            }
        );
        let reference = SolarEclipse {
            kind: independent.path.kind,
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
            .solve_solar_eclipse_at_tt_with_models(near_tt, models)
            .unwrap()
            .unwrap();
        assert_geometry(actual.geometry, reference.geometry, name);
        let shared = eph.solar_route_map(reference, samples, models).unwrap();
        if limb_path.is_some() && name == "2023 hybrid across date line" && samples == 512 {
            // Compare at identical contact times to make sure the repaired
            // contour really used the terrain, not a smooth retry.
            let circular = eph
                .solar_route_map(reference, samples, EclipseModels::default())
                .unwrap();
            assert_ne!(shared.path.north_limit, circular.path.north_limit);
        }
        for map in [&shared, &independent] {
            if let Some(core) = &map.core {
                assert_core_junctions(core);
            }
            assert_eq!(map.core.is_none(), map.path.kind == Partial, "{name}");
            assert!(map.penumbral.is_some(), "{name}");
            assert_eq!(
                map.half_magnitude.is_none(),
                name.starts_with("2000"),
                "{name}"
            );
            let crossing = [&map.core, &map.penumbral, &map.half_magnitude]
                .into_iter()
                .flatten()
                .any(|r| r.crosses_antimeridian);
            assert_eq!(crossing, flags & 16 != 0, "{name}: date-line flag");
        }
        let mut worst = [[[0_f64; 3]; 3]; 2];
        for (layer, ((shared, independent), count)) in
            [shared.core, shared.penumbral, shared.half_magnitude]
                .into_iter()
                .zip([
                    independent.core,
                    independent.penumbral,
                    independent.half_magnitude,
                ])
                .zip(counts)
                .enumerate()
        {
            for vertices in [&shared, &independent] {
                assert_eq!(
                    vertices.as_ref().map_or(0, |r| r.vertices.len()),
                    count,
                    "{name}: layer {layer} point count"
                );
            }
            let Some(shared) = shared else {
                continue;
            };
            let independent = independent.unwrap();
            for (a, b) in shared.vertices.into_iter().zip(independent.vertices) {
                let mut row = rows.next().unwrap().split_whitespace();
                let role = row.next().unwrap().parse().unwrap();
                let edge = row.next().unwrap().parse().unwrap();
                let [tt, ut, lat, lon, unwrap]: [f64; 5] =
                    std::array::from_fn(|_| row.next().unwrap().parse().unwrap());
                for (i, vertex) in [a, b].into_iter().enumerate() {
                    assert_eq!(point_code(layer, &vertex), role, "{name}: vertex role");
                    assert_eq!(source_code(layer, vertex.edge), edge, "{name}: source edge");
                    let p = vertex.point;
                    let dt = (p.jd_tt.seconds_since(seed) - tt)
                        .abs()
                        .max((p.jd_ut1.seconds_since(seed) - ut).abs());
                    worst[i][layer][0] = worst[i][layer][0].max(dt);
                    worst[i][layer][1] = worst[i][layer][1].max((p.latitude_deg - lat).abs());
                    worst[i][layer][2] = worst[i][layer][2]
                        .max(map::signed_degrees(p.longitude_deg - lon).abs())
                        .max((vertex.unwrapped_longitude_deg - unwrap).abs());
                }
            }
        }
        assert_eq!(rows.next(), Some("end"));
        let b = independent.bounds.unwrap();
        for (actual, expected) in [
            b.min_latitude_deg,
            b.max_latitude_deg,
            b.min_unwrapped_longitude_deg,
            b.max_unwrapped_longitude_deg,
        ]
        .into_iter()
        .zip(bounds)
        {
            assert!(
                (actual - expected).abs() < 5e-4,
                "{name}: map bounds {b:?} vs {bounds:?}"
            );
        }
        println!("{name}: ring counts {counts:?}; shared/independent worst [seconds, lat°, lon°] {worst:?}");
        assert!(
            worst[0]
                .iter()
                .all(|w| w[0] < 1e-5 && w[1] < 2e-6 && w[2] < 2e-6),
            "{name}: shared event"
        );
        assert!(
            worst[1]
                .iter()
                .all(|w| w[0] < 0.002 && w[1] < 5e-4 && w[2] < 5e-4),
            "{name}: independent event"
        );
    }
    assert!(rows.next().is_none());
    assert!(matches!(
        eph.solar_eclipse_map_tt(JulianDate::from_jd(2_460_409.26).unwrap(), 31),
        Err(Error::InvalidSolarRouteSampleCount)
    ));
    let ancient = (1_400_000..1_400_365)
        .map(|d| JulianDate::from_parts(d, 0.0).unwrap())
        .find(|&tt| meeus_filter(meeus_index(tt)))
        .unwrap();
    assert!(matches!(
        eph.solar_eclipse_map_tt(ancient, 400),
        Err(Error::OutOfCoverage(_))
    ));
}
