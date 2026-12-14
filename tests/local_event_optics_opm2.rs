use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rust_eph::{
    ApparentCorrections, Deflector, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate,
    LocalEclipseVisibility, LocalSolarEclipseSearchMatch, LocalSolarVisibleMaximum,
    LunarOccultationFilter, OccultationCentrality, OccultationPlace, SolarEclipseKind, StarCatalog,
    StarOccultationOptions,
};

const DEFLECTORS: [Deflector; 2] = [
    Deflector::SUN,
    Deflector {
        body_id: 5,
        schwarzschild_radius_km: 2.819e-3,
        deflection_limit: 1e-9,
    },
];

fn path(key: &str) -> PathBuf {
    std::env::var_os(key)
        .unwrap_or_else(|| panic!("set {key}"))
        .into()
}

fn corrections() -> ApparentCorrections<'static> {
    ApparentCorrections {
        deflectors: &DEFLECTORS,
        shapiro_delay: true,
        ..Default::default()
    }
}

fn eph(root: &Path, jupiter: bool) -> Ephemeris {
    let parts = [
        "sun", "emb", "moon", "mercury", "venus", "saturn", "jupiter",
    ];
    Ephemeris::load_opm2_parts(
        parts[..if jupiter { 7 } else { 6 }]
            .iter()
            .map(|name| root.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap()
}

fn oracle(program: &str, root: &Path, catalog: Option<&Path>, input: String) -> Vec<Vec<f64>> {
    let mut child = Command::new(path(program))
        .arg(root)
        .arg("--corrections")
        .args(catalog)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect()
}

fn site(lon: f64, lat: f64, height: f64) -> GeodeticObserver {
    GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height)
}

fn compare_times(at: JulianDate, dates: [Option<JulianDate>; 5], reference: &[f64]) -> [f64; 5] {
    assert_eq!(reference.len(), dates.len());
    std::array::from_fn(|i| match dates[i] {
        Some(t) => {
            assert!(reference[i].is_finite());
            (t.seconds_since(at) - reference[i]).abs()
        }
        None => {
            assert!(reference[i].is_nan());
            0.0
        }
    })
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ local solar oracle"]
fn almanac_angles_and_refracted_local_eclipse_match_cpp() {
    use rust_eph::{
        EclipseModels, EclipseMoonRadius, LocalEclipseVisibilityOptions, Refraction,
        VisibilitySearchMode,
    };
    let root = path("DE441_OPM2_SHARD");
    let mut system = eph(&root, true);
    let models = EclipseModels::with_corrections(corrections())
        .unwrap()
        .with_moon_radius(EclipseMoonRadius::Almanac);
    let mut input = String::new();
    let fixed = JulianDate::from_jd(2460409.263).unwrap();
    let (d, f) = fixed.parts();
    writeln!(input, "18 {d} {f:.17e} -96.797 32.7767 131").unwrap();
    let start = JulianDate::from_jd(2457090.0).unwrap();
    let end = JulianDate::from_jd(2457103.0).unwrap();
    let (d, f) = start.parts();
    for m in [19, 20] {
        writeln!(input, "{m} {d} {f:.17e} -53.67 66.94 20").unwrap();
    }
    let rows = oracle("LUNA_SOLAR_LOCAL_ORACLE", &root, None, input);
    assert_eq!(rows.len(), 4);
    let site_dallas = site(-96.797, 32.7767, 131.0);
    let dallas = system
        .solve_local_solar_eclipse_tt_with_models(fixed, site_dallas, models)
        .unwrap()
        .unwrap();
    let c = dallas.contacts;
    let dt = compare_times(
        fixed,
        [Some(dallas.maximum), Some(c.c1), c.c2, c.c3, Some(c.c4)],
        &rows[0][2..7],
    );
    assert!(dt.into_iter().all(|d| d < 2e-4), "{dt:?}");
    let angles = system
        .local_solar_eclipse_contact_angles_tt(&dallas, site_dallas, models)
        .unwrap();
    for (angles, expect) in angles.into_iter().zip(rows[1].chunks_exact(2)) {
        assert!((angles.position_angle_rad.to_degrees() - expect[0]).abs() < 1e-6);
        assert!((angles.vertex_angle_rad.to_degrees() - expect[1]).abs() < 1e-6);
    }

    let options = LocalEclipseVisibilityOptions {
        visibility: LocalEclipseVisibility::IncludeInvisible,
        search_mode: VisibilitySearchMode::Precise,
    };
    let site_greenland = site(-53.67, 66.94, 20.0);
    let mut visible = Vec::new();
    for (i, rf) in [
        Refraction::Bennett {
            pressure_hpa: 1010.0,
            temperature_c: 10.0,
        },
        Refraction::None,
    ]
    .into_iter()
    .enumerate()
    {
        let result = system
            .search_next_local_solar_eclipse_tt_with_models(
                start,
                end,
                site_greenland,
                options,
                models.with_solar_refraction(rf).unwrap(),
            )
            .unwrap()
            .unwrap();
        let LocalSolarEclipseSearchMatch::Visible(e) = result else {
            panic!("expected sunrise visibility")
        };
        let row = &rows[i + 2];
        eprintln!(
            "Greenland {rf:?}: {:?}, peak {}, C++ visible peak {}",
            e.visible_maximum_kind,
            e.visible_maximum.seconds_since(start),
            row[1]
        );
        let dt = e.visible_maximum.seconds_since(start) - row[1];
        assert!(dt.abs() < 0.001, "refraction={rf:?}: sunrise {dt} s");
        let c = e.geometric.contacts;
        let times = [
            Some(e.geometric.maximum),
            Some(c.c1),
            c.c2,
            c.c3,
            Some(c.c4),
        ];
        let expected = [row[0], row[2], row[3], row[4], row[5]];
        assert!(compare_times(start, times, &expected)
            .into_iter()
            .all(|d| d < 0.0002));
        visible.push(e);
    }
    assert_eq!(visible[0].geometric, visible[1].geometric);
    let advance = visible[1]
        .visible_maximum
        .seconds_since(visible[0].visible_maximum);
    assert_eq!(
        visible[1].visible_maximum_kind,
        LocalSolarVisibleMaximum::AtSunrise
    );
    eprintln!("Greenland visible maximum advanced {advance:.3} s, contacts unchanged");
    assert!(advance > 60.);
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ local solar oracle"]
fn instantaneous_solar_shadow_optics_match_cpp() {
    let root = path("DE441_OPM2_SHARD");
    let mut system = eph(&root, true);
    let mut incomplete = eph(&root, false);
    let cases = [
        (2_460_409.26, false),
        (2_460_232.25, true),
        (2_460_054.68, false),
        (2_460_763.95, true),
    ]
    .map(|(t, ut1)| (JulianDate::from_jd(t).unwrap(), ut1));
    let mut input = String::new();
    for (seed, ut1) in cases {
        let (d, f) = seed.parts();
        for mode in [10, 16] {
            writeln!(
                input,
                "{} {d} {f:.17e} -96.797 32.7767 131",
                mode + u8::from(ut1)
            )
            .unwrap();
        }
    }
    let rows = oracle("LUNA_SOLAR_LOCAL_ORACLE", &root, None, input);
    assert_eq!(rows.len(), 2 * cases.len());
    let mut worst = [0_f64; 3];
    for ((seed, ut1), rows) in cases.into_iter().zip(rows.chunks_exact(2)) {
        let [row, boundary_row] = [&rows[0], &rows[1]];
        let where_at = if ut1 {
            Ephemeris::solar_eclipse_where_ut1_with_corrections
        } else {
            Ephemeris::solar_eclipse_where_tt_with_corrections
        };
        let result = where_at(&mut system, seed, corrections()).unwrap();
        assert!(matches!(
            where_at(&mut incomplete, seed, corrections()),
            Err(Error::MissingTarget(5))
        ));
        assert!((result.jd_tt.seconds_since(seed) - row[0]).abs() < 1e-6);
        assert!((result.jd_ut1.seconds_since(seed) - row[1]).abs() < 1e-6);
        let local_at = if ut1 {
            Ephemeris::local_solar_eclipse_circumstances_ut1_with_corrections
        } else {
            Ephemeris::local_solar_eclipse_circumstances_tt_with_corrections
        };
        let local = local_at(
            &mut system,
            seed,
            site(-96.797, 32.7767, 131.),
            corrections(),
        )
        .unwrap();
        for (rust, cpp) in [
            local.magnitude,
            local.obscuration,
            local.center_separation_deg,
            local.sun_angular_radius_deg,
            local.moon_angular_radius_deg,
            local.sun_altitude_deg,
            local.sun_azimuth_deg,
        ]
        .into_iter()
        .zip(&row[19..26])
        {
            worst[2] = worst[2].max((rust - cpp).abs());
        }
        let boundary_at = if ut1 {
            Ephemeris::local_solar_eclipse_boundary_ut1_with_corrections
        } else {
            Ephemeris::local_solar_eclipse_boundary_tt_with_corrections
        };
        let boundary = boundary_at(&mut system, seed, -96.797, 32.7767, corrections()).unwrap();
        assert_eq!(
            boundary_row[0] as u32,
            match boundary.center_kind {
                Some(SolarEclipseKind::Total) => 4,
                Some(SolarEclipseKind::Annular) => 8,
                None => 0,
                other => panic!("unexpected kind {other:?}"),
            }
        );
        if let Some(width) = boundary.umbral_width_km {
            assert!((width - boundary_row[1]).abs() < 1e-5);
        } else {
            assert!(boundary_row[1].is_nan());
        }
        for (i, (points, reference)) in [
            (
                [
                    result.center_line,
                    result.penumbral_north_limit,
                    result.penumbral_south_limit,
                    result.north_limit,
                    result.south_limit,
                ],
                &row[2..12],
            ),
            (
                [
                    boundary.center_line,
                    boundary.penumbral_north_limit,
                    boundary.penumbral_south_limit,
                    boundary.umbral_north_limit,
                    boundary.umbral_south_limit,
                ],
                &boundary_row[2..12],
            ),
        ]
        .into_iter()
        .enumerate()
        {
            for (point, coords) in points.into_iter().zip(reference.chunks_exact(2)) {
                if let Some(point) = point {
                    assert!(coords[0].is_finite() && coords[1].is_finite());
                    let lon = (point.longitude_deg - coords[0] + 180.).rem_euclid(360.) - 180.;
                    worst[i] = worst[i]
                        .max(lon.abs())
                        .max((point.latitude_deg - coords[1]).abs());
                } else {
                    assert!(coords[0].is_nan() && coords[1].is_nan());
                }
            }
        }
    }
    eprintln!("Instantaneous solar snapshot/boundary/circumstances differences: {worst:?}");
    assert!(worst.into_iter().all(|d| d < 1e-6));
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ local solar oracle"]
fn local_solar_optics_match_cpp() {
    use SolarEclipseKind::*;
    let root = path("DE441_OPM2_SHARD");
    let mut system = eph(&root, true);
    let mut incomplete = eph(&root, false);
    let events = [
        (2460409.263, -96.797, 32.7767, 131.0, Total, 4),
        (2460232.25, -106.65, 35.08, 1619.0, Annular, 8),
        (2460409.263, -74.0, 40.7, 0.0, Partial, 2),
        (2460409.263, -0.1276, 51.5072, 0.0, Partial, 2), // below the horizon
    ];
    let mut input = String::new();
    for (seed, lon, lat, height, _, _) in events {
        let (day, fraction) = JulianDate::from_jd(seed).unwrap().parts();
        writeln!(input, "2 {day} {fraction:.17e} {lon} {lat} {height}").unwrap();
    }
    let reference = oracle("LUNA_SOLAR_LOCAL_ORACLE", &root, None, input);
    assert_eq!(reference.len(), events.len());
    let mut largest = [0.0_f64; 5];
    for ((seed, lon, lat, height, kind, mask), row) in events.into_iter().zip(reference) {
        let seed = JulianDate::from_jd(seed).unwrap();
        let observer = site(lon, lat, height);
        let original = system
            .solve_local_solar_eclipse_tt(seed, observer)
            .unwrap()
            .unwrap();
        let event = system
            .solve_local_solar_eclipse_tt_with_corrections(seed, observer, corrections())
            .unwrap()
            .unwrap();
        assert_eq!(event.kind, kind);
        assert_eq!(row[..2], [0.0, mask as f64]);
        assert_ne!(event, original);
        assert_eq!(
            system.solve_local_solar_eclipse_tt(seed, observer).unwrap(),
            Some(original)
        );
        assert!(matches!(
            incomplete.solve_local_solar_eclipse_tt_with_corrections(seed, observer, corrections()),
            Err(Error::MissingTarget(5))
        ));
        let ut1_seed = system.tt_to_ut1(seed).unwrap();
        let ut1 = system
            .solve_local_solar_eclipse_ut1_with_corrections(ut1_seed, observer, corrections())
            .unwrap()
            .unwrap();
        assert!(
            (system
                .tt_to_ut1(event.maximum)
                .unwrap()
                .seconds_since(ut1.maximum))
            .abs()
                < 1e-6
        );
        assert!(
            (system
                .tt_to_ut1(event.contacts.c4)
                .unwrap()
                .seconds_since(ut1.contacts.c4))
            .abs()
                < 1e-6
        );
        let c = event.contacts;
        for (max, delta) in largest.iter_mut().zip(compare_times(
            seed,
            [Some(event.maximum), Some(c.c1), c.c2, c.c3, Some(c.c4)],
            &row[2..7],
        )) {
            *max = max.max(delta);
        }
        if lon == -0.1276 {
            assert!(event.sun_altitude_rad < 0.0);
        }
    }
    eprintln!("Local solar optics, peak and C1–C4 differences (s): {largest:?}");
    assert!(largest.into_iter().all(|delta| delta < 0.02));
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ local solar oracle"]
fn date_range_corrected_solar_visibility_matches_cpp() {
    use LocalEclipseVisibility::{IncludeInvisible, VisibleOnly};
    use LocalSolarVisibleMaximum::{AtGeometricMaximum, AtSunrise, AtSunset};
    let root = path("DE441_OPM2_SHARD");
    let mut system = eph(&root, true);
    let mut incomplete = eph(&root, false);
    // Both horizon directions, an entirely hidden eclipse, and an annular
    // eclipse with four visible contacts. The Greenland case is high-latitude
    // and straddles the night interval (sunset before sunrise).
    let cases = [
        (
            2457090.0,
            2457103.0,
            -53.67,
            66.94,
            20.0,
            false,
            Some(AtSunrise),
        ),
        (
            2459868.0,
            2459880.0,
            88.36,
            22.57,
            9.0,
            true,
            Some(AtSunset),
        ),
        (2460405.0, 2460412.0, -0.1276, 51.5072, 0.0, false, None),
        (
            2460230.0,
            2460235.0,
            -106.65,
            35.08,
            1619.0,
            true,
            Some(AtGeometricMaximum),
        ),
    ];
    let mut input = String::new();
    for (start, _, lon, lat, height, ut1, _) in cases {
        let (d, f) = JulianDate::from_jd(start).unwrap().parts();
        writeln!(
            input,
            "{} {d} {f:.17e} {lon} {lat} {height}",
            8 + u8::from(ut1)
        )
        .unwrap();
    }
    let rows = oracle("LUNA_SOLAR_LOCAL_ORACLE", &root, None, input);
    assert_eq!(rows.len(), cases.len());
    let mut largest = [0.0_f64; 3];
    for ((start, end, lon, lat, height, ut1, visible), row) in cases.into_iter().zip(rows) {
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        let observer = site(lon, lat, height);
        let search = if ut1 {
            Ephemeris::search_next_local_solar_eclipse_ut1_with_corrections
        } else {
            Ephemeris::search_next_local_solar_eclipse_tt_with_corrections
        };
        let old = system
            .search_next_local_solar_eclipse_tt_with_visibility(
                start,
                end,
                observer,
                IncludeInvisible,
            )
            .unwrap();
        let event = search(
            &mut system,
            start,
            end,
            observer,
            IncludeInvisible,
            corrections(),
        )
        .unwrap()
        .unwrap();
        let (g, max, contacts) = match event {
            LocalSolarEclipseSearchMatch::Visible(v) => {
                assert_eq!(Some(v.visible_maximum_kind), visible);
                let c = v.visible_contacts;
                if visible == Some(AtSunrise) {
                    assert!(c.c1.is_none() && c.c4.is_some() && v.sunrise_magnitude > 0.0);
                }
                if visible == Some(AtSunset) {
                    assert!(c.c1.is_some() && c.c4.is_none() && v.sunset_magnitude > 0.0);
                }
                (
                    v.geometric,
                    Some(v.visible_maximum),
                    [c.c1, c.c2, c.c3, c.c4],
                )
            }
            LocalSolarEclipseSearchMatch::Invisible(g) => {
                assert_eq!(visible, None);
                assert!(search(
                    &mut system,
                    start,
                    end,
                    observer,
                    VisibleOnly,
                    corrections()
                )
                .unwrap()
                .is_none());
                (g, None, [None; 4])
            }
        };
        assert_eq!(
            search(
                &mut system,
                start,
                g.maximum,
                observer,
                IncludeInvisible,
                corrections()
            )
            .unwrap(),
            Some(event)
        );
        assert!(search(
            &mut system,
            g.maximum,
            end,
            observer,
            IncludeInvisible,
            corrections()
        )
        .unwrap()
        .is_none());
        assert!(matches!(
            search(
                &mut incomplete,
                start,
                end,
                observer,
                IncludeInvisible,
                corrections()
            ),
            Err(Error::MissingTarget(5))
        ));
        assert_eq!(
            system
                .search_next_local_solar_eclipse_tt_with_visibility(
                    start,
                    end,
                    observer,
                    IncludeInvisible
                )
                .unwrap(),
            old
        );
        let c = g.contacts;
        let t = compare_times(
            start,
            [Some(g.maximum), Some(c.c1), c.c2, c.c3, Some(c.c4)],
            &[row[0], row[2], row[3], row[4], row[5]],
        );
        let v = compare_times(
            start,
            [max, contacts[0], contacts[1], contacts[2], contacts[3]],
            &[row[1], row[6], row[7], row[8], row[9]],
        );
        largest[0] = largest[0].max(t[0]);
        largest[1] = largest[1].max(v[0]);
        largest[2] = t[1..]
            .iter()
            .chain(&v[1..])
            .fold(largest[2], |m, &x| m.max(x));
    }
    eprintln!("Corrected range search [geometric peak, visible peak, contacts], s: {largest:?}");
    assert!(largest[0] < 0.002 && largest[1] < 0.02 && largest[2] < 0.002);
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite, and the C++ occultation oracle"]
fn occultation_optics_match_cpp() {
    let root = path("DE441_OPM2_SHARD");
    let catalog_path = path("TAIYIN_LITE_TSC1");
    let catalog = StarCatalog::load_tsc1(&catalog_path).unwrap();
    let mut system = eph(&root, true);
    let mut incomplete = eph(&root, false);
    let cases = [
        (
            "antares",
            0,
            0.0,
            2460310.5,
            -78.709289952229,
            24.897937227562,
        ),
        (
            "-",
            1,
            2439.7,
            2460900.5,
            -144.104686755054,
            -10.079501905368,
        ),
    ];
    let mut input = String::new();
    for (key, id, radius, start, lon, lat) in cases {
        let (day, fraction) = JulianDate::from_jd(start).unwrap().parts();
        for local in [0, 1] {
            writeln!(
                input,
                "{key} {id} {radius} {local} {lon} {lat} {day} {fraction:.17e} 0 0 0 0"
            )
            .unwrap();
        }
    }
    let reference = oracle(
        "LUNA_OCCULTATION_LIMB_ORACLE",
        &root,
        Some(&catalog_path),
        input,
    );
    assert_eq!(reference.len(), 4);
    let mut rows = reference.into_iter();
    for (key, id, radius, start, lon, lat) in cases {
        let start = JulianDate::from_jd(start).unwrap();
        let options = StarOccultationOptions::default();
        let filter = LunarOccultationFilter::default();
        for observer in [None, Some(site(lon, lat, 0.0))] {
            let row = rows.next().unwrap();
            assert_eq!(row[0], 0.0, "{key} {observer:?}: {row:?}");
            let (dates, centrality, count) = if id == 0 {
                let star = catalog.find(key).unwrap().astrometry;
                let old = system
                    .search_lunar_star_occultation_ut1(star, start, observer, options, filter)
                    .unwrap();
                let result = system
                    .search_lunar_star_occultation_ut1_with_corrections(
                        star,
                        start,
                        observer,
                        options,
                        filter,
                        corrections(),
                    )
                    .unwrap();
                let event = result.event.unwrap();
                assert_eq!(
                    system
                        .search_lunar_star_occultation_ut1(star, start, observer, options, filter)
                        .unwrap(),
                    old
                );
                assert!(matches!(
                    incomplete.search_lunar_star_occultation_ut1_with_corrections(
                        star,
                        start,
                        observer,
                        options,
                        filter,
                        corrections()
                    ),
                    Err(Error::MissingTarget(5))
                ));
                let incompatible = StarOccultationOptions {
                    place: OccultationPlace::Astrometric,
                    ..options
                };
                assert!(matches!(
                    system.search_lunar_star_occultation_ut1_with_corrections(
                        star,
                        start,
                        observer,
                        incompatible,
                        filter,
                        corrections()
                    ),
                    Err(Error::InvalidApparentCorrections)
                ));
                (
                    [
                        Some(event.maximum_ut1),
                        Some(event.ingress_ut1),
                        None,
                        None,
                        Some(event.egress_ut1),
                    ],
                    event.centrality,
                    result.candidate_count,
                )
            } else {
                let old = system
                    .search_lunar_body_occultation_ut1(id, radius, start, observer, options, filter)
                    .unwrap();
                let result = system
                    .search_lunar_body_occultation_ut1_with_corrections(
                        id,
                        radius,
                        start,
                        observer,
                        options,
                        filter,
                        corrections(),
                    )
                    .unwrap();
                let event = result.event.unwrap();
                assert_eq!(
                    system
                        .search_lunar_body_occultation_ut1(
                            id, radius, start, observer, options, filter
                        )
                        .unwrap(),
                    old
                );
                assert!(matches!(
                    incomplete.search_lunar_body_occultation_ut1_with_corrections(
                        id,
                        radius,
                        start,
                        observer,
                        options,
                        filter,
                        corrections()
                    ),
                    Err(Error::MissingTarget(5))
                ));
                let c = event.contacts;
                (
                    [Some(event.maximum_ut1), Some(c.c1), c.c2, c.c3, Some(c.c4)],
                    event.centrality,
                    result.candidate_count,
                )
            };
            let flag = match centrality {
                OccultationCentrality::Central => 16,
                OccultationCentrality::Noncentral => 32,
                OccultationCentrality::Unavailable => 64,
            };
            assert_ne!(flag, 64);
            assert_eq!((row[2] as u32) & 112, flag);
            assert_eq!(count, row[1] as u32);
            let differences = compare_times(start, dates, &row[3..8]);
            eprintln!(
                "{key} NAIF={id}, local={}: peak and contact differences (s) {differences:?}",
                observer.is_some()
            );
            assert!(differences[0] < 0.02);
            assert!(differences[1..].iter().all(|&delta| delta < 20e-6));
            if id == 1 && observer.is_some() {
                let midpoint = dates[0].unwrap();
                let cpp = start.add_seconds(row[3]).unwrap();
                let mut points = String::new();
                for t in [midpoint, cpp] {
                    for dt in [-86.4, -0.1, 0.0, 0.1, 86.4] {
                        let (day, fraction) = t.add_seconds(dt).unwrap().parts();
                        writeln!(
                            points,
                            "- {id} {radius} 1 {lon} {lat} {day} {fraction:.17e} 0 0 4 0"
                        )
                        .unwrap();
                    }
                }
                let v = oracle(
                    "LUNA_OCCULTATION_LIMB_ORACLE",
                    &root,
                    Some(&catalog_path),
                    points,
                );
                assert_eq!(v.len(), 10);
                eprintln!(
                    "Near-center Mercury: peak cosine difference = {:.1} ULP below 1.0",
                    (v[2][0] - v[7][0]).abs() / (f64::EPSILON / 2.0)
                );
                for (label, x) in ["Rust peak", "C++ peak"].into_iter().zip(v.chunks_exact(5)) {
                    let fine_slope = (x[3][1] - x[1][1]) / 0.2;
                    let coarse_slope = (x[4][1] - x[0][1]) / 172.8;
                    eprintln!("{label}: separation {:.15e} rad; fine/coarse slopes {fine_slope:.4e}/{coarse_slope:.4e} rad/s", x[2][1]);
                }
            }
        }
    }
}
