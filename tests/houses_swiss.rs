use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApparentFrame, Ayanamsha, Ephemeris, HouseChart, HouseGeometry, HouseSystem, HouseSystem::*,
    JplRelease, JulianDate, NutationModel, PrecessionModel,
};

const SYSTEMS: [(HouseSystem, char); 14] = [
    (WholeSign, 'W'),
    (Equal, 'E'),
    (Porphyry, 'O'),
    (Placidus, 'P'),
    (Koch, 'K'),
    (Regiomontanus, 'R'),
    (Campanus, 'C'),
    (Alcabitius, 'B'),
    (PolichPage, 'T'),
    (Morinus, 'M'),
    (EqualMc, 'D'),
    (Vehlow, 'V'),
    (Sripati, 'S'),
    (Meridian, 'X'),
];
const MODERN_SITES: [(i64, f64, f64, f64); 5] = [
    (2_451_545, 0.0, 116.4074, 39.9042),
    (2_460_409, 0.26, -97.0, 32.8),
    (2_458_799, 0.137, 151.2093, -33.8688),
    (2_440_587, 0.5, -0.1276, 51.5072),
    (2_460_310, 0.8, 18.9553, 63.6492),
];

fn arcsec(a: f64, b: f64) -> f64 {
    ((a - b + 180.0).rem_euclid(360.0) - 180.0).abs() * 3600.0
}
fn position_error(a: f64, b: f64) -> f64 {
    ((a - b + 6.0).rem_euclid(12.0) - 6.0).abs()
}

fn chart_error(chart: &HouseChart, expected: &[f64], include_angles: bool) -> f64 {
    let chart_angles = [
        chart.ascendant_rad,
        chart.midheaven_rad,
        chart.vertex_rad,
        chart.east_point_rad,
    ];
    chart
        .cusps_rad
        .into_iter()
        .chain(chart_angles)
        .zip(expected)
        .take(if include_angles { 16 } else { 12 })
        .map(|(x, &y)| arcsec(x.to_degrees(), y))
        .fold(0.0, f64::max)
}

fn run_oracle(input: String) -> String {
    let mut proc = Command::new(std::env::var_os("HOUSE_ORACLE").unwrap())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = proc.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = proc.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    writer.join().unwrap().unwrap();
    String::from_utf8(output.stdout).unwrap()
}

#[test]
#[ignore = "requires DE441 and the test adapter linked against Taiyin and Swiss"]
fn taiyin_and_swiss_house_parity() {
    let mut eph =
        Ephemeris::load_spk(std::env::var_os("DE441_BSP").unwrap(), JplRelease::De441).unwrap();
    let mut input = String::new();
    let mut queries = Vec::new();
    for i in 0..35 {
        let a = (i as f64 * 137.13 + 12.345) % 360.0;
        let p = [-64.5_f64, -33.86, 0.0, 39.9167, 65.0][i % 5];
        let eps = 23.436_f64;
        let lon = (i as f64 * 131.78 + 97.0) % 360.0;
        let beta = [-8.2, 5.0, 12.0, -3.3][i % 4];
        let g = HouseGeometry::from_armc(a.to_radians(), p.to_radians(), eps.to_radians()).unwrap();
        for (system, code) in SYSTEMS {
            writeln!(
                input,
                "G {code} {a:.17e} {p:.17e} {eps:.17e} {lon:.17e} {beta:.17e}"
            )
            .unwrap();
            queries.push((system, g, lon, beta, true, false));
        }
    }
    // Same latitude that admits some geometry but not Placidus/Koch cusps,
    // plus a case in which the Koch MC has no physical horizon crossing.
    for (a, p, lon, beta) in [
        (123.456_f64, 70.0_f64, 102.0_f64, -20.0_f64),
        (90.0, 76.0, 185.0, 0.0),
        (110.0, -72.0, 50.0, 40.0),
    ] {
        let eps: f64 = 23.44;
        let g = HouseGeometry::from_armc(a.to_radians(), p.to_radians(), eps.to_radians()).unwrap();
        for (system, code) in SYSTEMS {
            writeln!(
                input,
                "G {code} {a:.17e} {p:.17e} {eps:.17e} {lon:.17e} {beta:.17e}"
            )
            .unwrap();
            queries.push((system, g, lon, beta, false, false));
        }
    }
    for ((day, f, lon, lat), modern) in MODERN_SITES.into_iter().map(|site| (site, true)).chain([
        ((2_460_310, 0.8, 18.9553, 69.6492), false),
        ((1_400_000, 0.5, 108.94, 34.26), false),
        ((5_373_484, 0.5, 18.0, -33.4), false),
    ]) {
        let ut1 = JulianDate::from_parts(day, f).unwrap();
        let tt = eph.ut1_to_tt(ut1).unwrap();
        let g = eph
            .house_geometry_ut1(ut1, lon.to_radians(), lat.to_radians())
            .unwrap();
        let gt = eph
            .house_geometry_tt(tt, lon.to_radians(), lat.to_radians())
            .unwrap();
        assert!(arcsec(g.armc_rad().to_degrees(), gt.armc_rad().to_degrees()) < 2e-5);
        let moon = eph
            .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEclipticOfDate)
            .unwrap();
        let (tday, tf) = tt.parts();
        let (blon, blat) = (
            moon.longitude_rad.to_degrees(),
            moon.latitude_rad.to_degrees(),
        );
        for (system, code) in SYSTEMS {
            writeln!(input, "U {code} {day} {f:.17e} {tday} {tf:.17e} {lon:.17e} {lat:.17e} {blon:.17e} {blat:.17e}").unwrap();
            queries.push((system, g, blon, blat, lat.abs() < 66.0, modern));
        }
    }

    let data = run_oracle(input);
    let mut lines = data.lines();
    let version = lines.next().unwrap();
    assert_eq!(lines.clone().count(), queries.len());

    let (mut tai_angles, mut tai_position, mut sw_angles, mut sw_position, mut raw_angles) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut shared_cusps, mut sw_geometric, mut sw_arc, mut raw_count, mut rejected) =
        (0, 0, 0, 0, 0);
    for ((system, g, lon, beta, compare_shared, compare_raw), line) in
        queries.iter().copied().zip(lines)
    {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 52);
        assert!(
            arcsec(g.armc_rad().to_degrees(), row[0]) < 2e-5,
            "{g:?} ARMC {}”",
            row[0]
        );
        assert!(arcsec(g.true_obliquity_rad().to_degrees(), row[1]) < 2e-6);
        let chart = g.houses(system);
        assert_eq!(chart.is_ok(), row[2] == 1.0, "{system:?} {g:?}");
        let geometry = system.supports_geometric_position();
        let own_position = if geometry {
            g.geometric_position(system, lon.to_radians(), beta.to_radians())
                .ok()
        } else {
            chart
                .as_ref()
                .ok()
                .and_then(|chart| chart.position_from_longitude(lon.to_radians()).ok())
        };
        assert_eq!(
            own_position.is_some(),
            row[5] > 0.0,
            "{system:?} {g:?} {lon} {beta}"
        );
        if let Some(p) = own_position {
            let error = position_error(p.continuous(), row[5]);
            tai_position = tai_position.max(error);
            assert!(error < 2e-8, "Taiyin {system:?} {g:?} {error:e}");
            if compare_shared && row[7] == 0.0 && row[6] > 0.0 && system != Sripati {
                let error = position_error(p.continuous(), row[6]);
                sw_position = sw_position.max(error);
                if geometry {
                    sw_geometric += 1;
                } else {
                    sw_arc += 1;
                }
                assert!(
                    error < 2e-7,
                    "Swiss {system:?} {g:?} {lon} {beta}: {error:e}"
                );
            }
        }
        if let Ok(chart) = chart {
            let error = chart_error(&chart, &row[8..24], true);
            tai_angles = tai_angles.max(error);
            assert!(error < 1e-5, "Taiyin {system:?} {g:?} {error:e}");
            if compare_shared {
                assert_eq!(row[3], 0.0, "Swiss {system:?} {g:?}");
                let error = chart_error(&chart, &row[24..40], true);
                sw_angles = sw_angles.max(error);
                shared_cusps += 1;
                assert!(error < 0.01, "Swiss {system:?} {g:?} {error:e}");
                if system == Sripati {
                    let mut swiss = chart;
                    swiss.cusps_rad = std::array::from_fn(|i| row[24 + i].to_radians());
                    let p = own_position.unwrap().continuous();
                    let q = swiss
                        .position_from_longitude(lon.to_radians())
                        .unwrap()
                        .continuous();
                    assert!(position_error(p, q) < 2e-8);
                    sw_arc += 1;
                }
            }
            if compare_raw {
                assert_eq!(row[4], 0.0);
                let error = chart_error(&chart, &row[40..52], false);
                raw_angles = raw_angles.max(error);
                raw_count += 1;
                assert!(error < 10.0, "raw Swiss {system:?} {error:e}");
            }
        } else {
            rejected += 1;
            if matches!(system, Placidus | Koch) && g.latitude_rad().abs() > 1.17 {
                assert_ne!(row[3], 0.0);
            }
        }
    }
    assert!(
        shared_cusps > 500
            && sw_geometric > 250
            && sw_arc > 200
            && raw_count == 70
            && rejected >= 8
    );
    println!("Swiss {version}: {shared_cusps} aligned charts, max {sw_angles:.6e} arcsec; {sw_geometric} geometric and {sw_arc} cusp-arc positions, max {sw_position:.6e} house; {raw_count} same time/location charts, max {raw_angles:.6e} arcsec; {rejected} undefined charts rejected");
    println!(
        "Taiyin: {} input cases, max {tai_angles:.6e} arcsec and {tai_position:.6e} house",
        queries.len()
    );
}

#[test]
#[ignore = "requires DE441 and the test adapter linked against Taiyin and Swiss"]
fn iers_house_parity_at_the_same_modern_sites() {
    let mut eph =
        Ephemeris::load_spk(std::env::var_os("DE441_BSP").unwrap(), JplRelease::De441).unwrap();
    let mut input = String::new();
    let mut queries = Vec::new();
    assert_eq!(eph.precession_model(), PrecessionModel::Vondrak2011);
    assert_eq!(eph.nutation_model(), NutationModel::Iau2000B);

    for (day, f, lon, lat) in MODERN_SITES {
        let ut1 = JulianDate::from_parts(day, f).unwrap();
        let tt = eph.ut1_to_tt(ut1).unwrap();
        let old_gast = eph.greenwich_apparent_sidereal_time(ut1, tt);
        let old_icrf = eph.apparent_tt(301, tt).unwrap().right_ascension_rad;
        let old_ecliptic = eph
            .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEclipticOfDate)
            .unwrap();
        eph.set_precession_model(PrecessionModel::Iau2006);
        eph.set_nutation_model(NutationModel::Iau2000A);
        let gast = eph.greenwich_apparent_sidereal_time(ut1, tt);
        let g = eph
            .house_geometry_ut1(ut1, lon.to_radians(), lat.to_radians())
            .unwrap();
        let gt = eph
            .house_geometry_tt(tt, lon.to_radians(), lat.to_radians())
            .unwrap();
        assert!(arcsec(g.armc_rad().to_degrees(), gt.armc_rad().to_degrees()) < 2e-5);
        assert!(arcsec(g.armc_rad().to_degrees(), gast.to_degrees() + lon) < 1e-8);
        assert_eq!(eph.ut1_to_tt(ut1).unwrap(), tt);
        assert_eq!(
            eph.apparent_tt(301, tt).unwrap().right_ascension_rad,
            old_icrf
        );
        let moon = eph
            .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEclipticOfDate)
            .unwrap();
        assert_ne!(moon.longitude_rad, old_ecliptic.longitude_rad);
        let equator = eph
            .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEquatorOfDate)
            .unwrap();
        let (s, c) = g.true_obliquity_rad().sin_cos();
        let [x, y, z] = equator.position_km;
        let expected = [x, c * y + s * z, c * z - s * y];
        for (actual, expected) in moon.position_km.into_iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-8);
        }
        assert_ne!(gast, old_gast);

        let (tday, tf) = tt.parts();
        let (blon, blat) = (
            moon.longitude_rad.to_degrees(),
            moon.latitude_rad.to_degrees(),
        );
        for (system, code) in SYSTEMS {
            writeln!(input, "I {code} {day} {f:.17e} {tday} {tf:.17e} {lon:.17e} {lat:.17e} {blon:.17e} {blat:.17e}").unwrap();
            queries.push((system, g, blon, blat));
        }
        let polar = eph
            .house_geometry_ut1(ut1, lon.to_radians(), 75_f64.to_radians())
            .unwrap();
        for system in [Placidus, Koch] {
            assert!(matches!(
                polar.houses(system),
                Err(luna_ephemeris::Error::UndefinedHouse(s)) if s == system
            ));
        }
        eph.set_precession_model(PrecessionModel::default());
        eph.set_nutation_model(NutationModel::default());
        assert_eq!(eph.greenwich_apparent_sidereal_time(ut1, tt), old_gast);
        assert_eq!(
            eph.apparent_tt_in_frame(301, tt, ApparentFrame::TrueEclipticOfDate)
                .unwrap()
                .longitude_rad,
            old_ecliptic.longitude_rad
        );
    }

    let data = run_oracle(input);
    let mut lines = data.lines();
    let version = lines.next().unwrap();
    assert_eq!(lines.clone().count(), 70);
    let (mut ref_armc, mut raw_armc, mut raw_eps, mut raw_cusps, mut position_max) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut worst = None;
    let mut geometric = 0;
    for ((system, g, lon, lat), line) in queries.into_iter().zip(lines) {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 54);
        let armc = arcsec(g.armc_rad().to_degrees(), row[0]);
        assert!(armc < 1e-6, "{g:?}: C++ ERFA ARMC {armc:e}");
        assert!(arcsec(g.true_obliquity_rad().to_degrees(), row[1]) < 1e-7);
        ref_armc = ref_armc.max(armc);
        assert_eq!(row[4], 0.0, "{system:?} {g:?}");
        raw_armc = raw_armc.max(arcsec(g.armc_rad().to_degrees(), row[52]));
        raw_eps = raw_eps.max(arcsec(g.true_obliquity_rad().to_degrees(), row[53]));
        let error = chart_error(&g.houses(system).unwrap(), &row[40..52], false);
        if error > raw_cusps {
            worst = Some(system);
            raw_cusps = error;
        }
        assert!(error < 0.002, "Swiss {system:?} {g:?} {error:e} arcsec");
        if system.supports_geometric_position() && row[7] == 0.0 && row[6] > 0.0 {
            let position = g
                .geometric_position(system, lon.to_radians(), lat.to_radians())
                .unwrap();
            let error = position_error(position.continuous(), row[6]);
            assert!(error < 2e-7, "Swiss {system:?} {g:?} {error:e} house");
            geometric += 1;
            position_max = position_max.max(error);
        }
    }
    assert_eq!(geometric, 40);
    println!("C++ ERFA: max ARMC difference {ref_armc:.6e} arcsec");
    println!("Swiss {version} (IAU 2006/2000A/IERS; same UT1, TT, location): 70 charts, max cusp {raw_cusps:.6e} arcsec ({worst:?}), ARMC {raw_armc:.6e} arcsec, true obliquity {raw_eps:.6e} arcsec");
    println!("Swiss {version} (shared ARMC and obliquity): {geometric} geometric positions, max {position_max:.6e} house");
}

#[test]
#[ignore = "requires DE441 and the test adapter linked against Taiyin and Swiss"]
fn older_precession_and_independent_nutation_against_swiss() {
    let mut eph =
        Ephemeris::load_spk(std::env::var_os("DE441_BSP").unwrap(), JplRelease::De441).unwrap();
    for (precession, pcode) in [
        (PrecessionModel::Iau1976, 'P'),
        (PrecessionModel::Newcomb1895, 'N'),
    ] {
        for (nutation, ncode) in [
            (NutationModel::Iau2000B, 'B'),
            (NutationModel::Iau2000A, 'A'),
        ] {
            eph.set_precession_model(precession);
            eph.set_nutation_model(nutation);
            let mut input = String::new();
            let mut queries = Vec::new();
            for (day, f, lon, lat) in MODERN_SITES {
                let ut1 = JulianDate::from_parts(day, f).unwrap();
                let tt = eph.ut1_to_tt(ut1).unwrap();
                let (tday, tf) = tt.parts();
                let g = eph
                    .house_geometry_ut1(ut1, lon.to_radians(), lat.to_radians())
                    .unwrap();
                let icrf = eph.apparent_tt(301, tt).unwrap().position_km;
                let equator = eph
                    .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEquatorOfDate)
                    .unwrap();
                let moon = eph
                    .apparent_tt_in_frame(301, tt, ApparentFrame::TrueEclipticOfDate)
                    .unwrap();
                let (mlon, mlat) = (
                    moon.longitude_rad.to_degrees(),
                    moon.latitude_rad.to_degrees(),
                );
                for (system, code) in SYSTEMS {
                    writeln!(input, "L {code} {pcode} {ncode} {day} {f:.17e} {tday} {tf:.17e} {lon:.17e} {lat:.17e} {mlon:.17e} {mlat:.17e}").unwrap();
                    queries.push((system, g, icrf, equator.position_km));
                }
                let polar = eph
                    .house_geometry_ut1(ut1, lon.to_radians(), 75_f64.to_radians())
                    .unwrap();
                for system in [Placidus, Koch] {
                    assert!(
                        matches!(polar.houses(system), Err(luna_ephemeris::Error::UndefinedHouse(s)) if s == system)
                    );
                }
                assert_eq!(eph.precession_model(), precession);
                assert_eq!(eph.nutation_model(), nutation);
            }
            let data = run_oracle(input);
            let mut lines = data.lines();
            let version = lines.next().unwrap();
            assert_eq!(lines.clone().count(), 70);
            let (mut prec_max, mut raw_armc, mut raw_cusps, mut aligned_cusps) =
                (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
            for ((system, geometry, icrf, equator), line) in queries.into_iter().zip(lines) {
                let row: Vec<f64> = line
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(row.len(), 64);
                assert!(arcsec(geometry.armc_rad().to_degrees(), row[0]) < 1e-6);
                assert!(arcsec(geometry.true_obliquity_rad().to_degrees(), row[1]) < 1e-7);
                for (m, actual) in row[55..].chunks_exact(3).zip(equator) {
                    let expected: f64 = m.iter().zip(icrf).map(|(a, b)| a * b).sum();
                    assert!(
                        (actual - expected).abs() < 1e-8,
                        "{precession:?}/{nutation:?} {system:?}: true equator {actual} != {expected}"
                    );
                }
                assert_eq!(row[3], 0.0);
                assert_eq!(row[4], 0.0);
                let chart = geometry.houses(system).unwrap();
                let aligned = chart_error(&chart, &row[24..40], true);
                assert!(
                    aligned < 0.002,
                    "{precession:?}/{nutation:?} {system:?}: aligned {aligned:e} arcsec"
                );
                aligned_cusps = aligned_cusps.max(aligned);
                let raw = chart_error(&chart, &row[40..52], false);
                let raw_limit = match precession {
                    PrecessionModel::Iau1976 => 0.2,
                    _ => 0.7,
                };
                assert!(
                    raw < raw_limit,
                    "{precession:?}/{nutation:?} {system:?}: raw {raw:e} arcsec"
                );
                raw_cusps = raw_cusps.max(raw);
                raw_armc = raw_armc.max(arcsec(geometry.armc_rad().to_degrees(), row[52]));
                prec_max = prec_max.max(row[54]);
                let limit = if precession == PrecessionModel::Iau1976 {
                    1e-7
                } else {
                    1e-4
                };
                assert!(
                    row[54] < limit,
                    "{precession:?}/{nutation:?}: precession {}",
                    row[54]
                );
            }
            println!("Swiss {version} {precession:?}/{nutation:?} (70 charts): precession {prec_max:.6e}, raw ARMC {raw_armc:.6e}, raw cusp {raw_cusps:.6e}, aligned cusps/angles {aligned_cusps:.6e} arcsec");
        }
    }
}

#[test]
#[ignore = "requires DE441 and the house oracle with Swiss .se3 data and sefstars.txt"]
fn sidereal_ayanamshas_and_houses_against_swiss() {
    use Ayanamsha::*;
    let presets = [
        (0, FaganBradley),
        (1, Lahiri),
        (3, Raman),
        (5, Krishnamurti),
        (17, GalacticCenter0Sagittarius),
        (27, TrueChitra),
        (28, TrueRevati),
        (29, TruePushya),
        (35, TrueMula),
        (
            255,
            ReferenceEpoch {
                reference_tt: JulianDate::from_jd(2_451_545.0).unwrap(),
                mean_offset_rad: 23.75_f64.to_radians(),
            },
        ),
        (
            255,
            ReferenceEpoch {
                reference_tt: JulianDate::from_parts(2_446_895, 0.625).unwrap(),
                mean_offset_rad: (-3.5_f64).to_radians(),
            },
        ),
    ];
    let mut eph =
        Ephemeris::load_spk(std::env::var_os("DE441_BSP").unwrap(), JplRelease::De441).unwrap();
    let mut input = String::new();
    let mut queries = Vec::new();
    let mut maxima = [(0.0_f64, 0.0_f64, 0.0_f64); 11];
    for (index, (id, model)) in presets.into_iter().enumerate() {
        let (reference_jd, degrees) = match model {
            ReferenceEpoch {
                reference_tt,
                mean_offset_rad,
            } => {
                let (day, fraction) = reference_tt.parts();
                (day as f64 + fraction, mean_offset_rad.to_degrees())
            }
            _ => (0.0, 0.0),
        };
        for (day, f, lon, lat) in MODERN_SITES {
            let ut = JulianDate::from_parts(day, f).unwrap();
            let tt = eph.ut1_to_tt(ut).unwrap();
            let (tday, tf) = tt.parts();
            let (longitude, latitude) = (lon.to_radians(), lat.to_radians());
            let offset = eph.ayanamsha_tt(tt, model).unwrap();
            assert_eq!(offset, eph.ayanamsha_ut1(ut, model).unwrap());
            for (system, code) in SYSTEMS {
                let tropical = eph.houses_ut1(ut, longitude, latitude, system).unwrap();
                let chart = eph
                    .sidereal_houses_ut1(ut, longitude, latitude, system, model)
                    .unwrap();
                let from_tt = eph
                    .sidereal_houses_tt(tt, longitude, latitude, system, model)
                    .unwrap();
                assert_eq!(chart.ayanamsha, offset);
                assert_eq!(chart.geometry, tropical.geometry);
                assert_eq!(chart.system, system);
                assert_eq!(
                    tropical,
                    eph.houses_ut1(ut, longitude, latitude, system).unwrap()
                );
                assert!(
                    arcsec(
                        chart.ascendant_rad.to_degrees(),
                        from_tt.ascendant_rad.to_degrees()
                    ) < 1e-5
                );
                writeln!(input, "S {code} {id} {day} {f:.17e} {tday} {tf:.17e} {lon:.17e} {lat:.17e} {reference_jd:.17e} {degrees:.17e}").unwrap();
                queries.push((index, chart));
            }
        }
    }
    let data = run_oracle(input);
    let mut lines = data.lines();
    let version = lines.next().unwrap();
    assert_eq!(lines.clone().count(), 770);
    for ((index, chart), line) in queries.into_iter().zip(lines) {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 20);
        assert!(row.iter().all(|v| v.is_finite()));
        assert_eq!(row[2], 0.0);
        let mean = arcsec(chart.ayanamsha.mean_rad.to_degrees(), row[0]);
        let apparent = arcsec(chart.ayanamsha.true_rad.to_degrees(), row[1]);
        let armc = arcsec(chart.geometry.armc_rad().to_degrees(), row[3]);
        assert!(armc < 0.01, "{} arcsec ARMC", armc);
        let angles = [
            chart.ascendant_rad,
            chart.midheaven_rad,
            chart.vertex_rad,
            chart.east_point_rad,
        ];
        let chart_error = chart
            .cusps_rad
            .into_iter()
            .chain(angles)
            .zip(&row[4..])
            .map(|(actual, &expected)| arcsec(actual.to_degrees(), expected))
            .fold(0.0_f64, f64::max);
        let (_, model) = presets[index];
        assert!(
            mean < 0.06 && apparent < 0.06,
            "{model:?} {mean:e} {apparent:e} arcsec"
        );
        assert!(
            chart_error < 0.06,
            "{model:?} {:?}: {chart_error:e} arcsec",
            chart.system
        );
        if chart.system == WholeSign {
            assert!(chart
                .cusps_rad
                .into_iter()
                .zip(&row[4..16])
                .all(|(a, &b)| arcsec(a.to_degrees(), b) < 1e-8));
        }
        let peak = &mut maxima[index];
        *peak = (
            peak.0.max(mean),
            peak.1.max(apparent),
            peak.2.max(chart_error),
        );
    }
    for ((_, model), (mean, apparent, chart_error)) in presets.into_iter().zip(maxima) {
        println!("Swiss {version} {model:?}: mean {mean:.6e}, true {apparent:.6e}, chart {chart_error:.6e} arcsec (70 charts)");
    }
}
