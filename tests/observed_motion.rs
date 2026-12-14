use rust_eph::{
    ApparentCorrections, ApparentFrame, Deflector, EopTable, Ephemeris, Error, GeodeticObserver,
    JplRelease, LeapSeconds, NutationModel, ObservedOptions, PositionOptions, PrecessionModel,
    Refraction, StarCatalog, StarMotionOptions, StarTarget, UtcDateTime, UtcTimeSource,
};
use std::{
    io::Write,
    path::PathBuf,
    process::{Command, Stdio},
    sync::Arc,
};

const ARCSEC: f64 = std::f64::consts::PI / (180.0 * 3600.0);
const LEAPS: &str = "#@ 4102444800\n3644697600 36\n3692217600 37\n";
const BENNETT: Refraction = Refraction::Bennett {
    pressure_hpa: 1010.0,
    temperature_c: 10.0,
};

fn eop_row(
    mjd: i64,
    i: usize,
    b_cip: bool,
    lod_available: bool,
    predicted: bool,
    leap_dut1: Option<f64>,
) -> String {
    let j = i as f64;
    let mut data = [b' '; 185];
    let flag = if predicted { b'P' } else { b'I' };
    for col in [16, 57, 95] {
        data[col] = flag;
    }
    let mut set =
        |start: usize, s: String| data[start..start + s.len()].copy_from_slice(s.as_bytes());
    set(7, format!("{:8.2}", mjd as f64));
    set(18, format!("{:9.6}", 0.103 + j * 0.001));
    set(37, format!("{:9.6}", 0.193 - j * 0.001));
    set(
        58,
        format!("{:10.7}", leap_dut1.unwrap_or(-0.016 - j * 0.001)),
    );
    if lod_available {
        set(79, format!("{:7.4}", 0.8 + j * 0.1));
    }
    let delta = if b_cip { 0.4 } else { 0.0 };
    set(97, format!("{:9.3}", 0.20 + j * 0.10 + delta));
    set(116, format!("{:9.3}", -0.30 + j * 0.10 + delta));
    // B polar motion deliberately differs from both the A pole and the CIP.
    set(134, format!("{:10.6}", 0.752));
    set(144, format!("{:10.6}", 0.891));
    if b_cip {
        set(165, format!("{:10.3}", 0.20 + j * 0.10));
        set(175, format!("{:10.3}", -0.30 + j * 0.10));
    }
    String::from_utf8(data.to_vec()).unwrap()
}

#[test]
fn complete_eop_columns_and_dut1_remain_separate_on_leap_days() {
    let leaps = LeapSeconds::from_iers_list(LEAPS).unwrap();
    let rows = [
        eop_row(57753, 0, true, true, false, Some(-0.407)),
        eop_row(57754, 1, false, true, true, Some(0.592)),
        eop_row(57755, 2, false, false, true, Some(0.591)),
    ];
    let table = EopTable::from_finals2000a(&rows.join("\n")).unwrap();
    let t0 = UtcDateTime::new(2016, 12, 31, 0, 0, 0.0).unwrap();
    let z = table.earth_orientation(t0, &leaps).unwrap();
    assert!((z.xp_rad / ARCSEC - 0.103).abs() < 1e-14);
    assert!((z.yp_rad / ARCSEC - 0.193).abs() < 1e-14);
    assert!((z.dx_rad / ARCSEC * 1000.0 - 0.20).abs() < 1e-14);
    assert!((z.dy_rad / ARCSEC * 1000.0 + 0.30).abs() < 1e-14);
    assert!(!z.predicted);
    let leap = UtcDateTime::new(2016, 12, 31, 23, 59, 60.25).unwrap();
    let a = table.earth_orientation(leap, &leaps).unwrap();
    assert!(a.predicted);
    assert!((a.dx_rad / ARCSEC * 1000.0 - 0.3).abs() < 1e-6);
    assert_eq!(a.dut1, table.dut1(leap, &leaps).unwrap());
    assert!(
        a.dut1.seconds < -0.4079,
        "don't interpolate through the UTC step"
    );
    let missing = UtcDateTime::new(2017, 1, 1, 1, 0, 0.0).unwrap();
    assert!(table.dut1(missing, &leaps).is_ok());
    assert!(matches!(
        table.earth_orientation(missing, &leaps),
        Err(Error::IncompleteEarthOrientation)
    ));
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin observed-motion oracle"]
fn station_state_and_observed_rates_match_taiyin() {
    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mars", "jupiter"].map(|name| data.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let leaps = Arc::new(LeapSeconds::from_iers_list(LEAPS).unwrap());
    let rows: Vec<_> = (0..3)
        .map(|i| eop_row(60407 + i as i64, i, true, true, false, None))
        .collect();
    let eop = Arc::new(EopTable::from_finals2000a(&rows.join("\n")).unwrap());
    eph.set_utc_tables(Some(leaps.clone()), Some(eop.clone()));
    eph.set_allow_utc_out_of_range_estimate(true);
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    assert!(matches!(
        eph.station_motion_utc(UtcDateTime::new(2024, 4, 16, 0, 0, 0.0).unwrap(), site),
        Err(Error::EopOutOfCoverage)
    ));
    assert!(matches!(
        eph.observed_motions_utc(
            &[10],
            UtcDateTime::new(2024, 4, 16, 0, 0, 0.0).unwrap(),
            site,
            ObservedOptions::default(),
        ),
        Err(Error::EopOutOfCoverage)
    ));
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];

    let mut input = Vec::new();
    let mut rust = Vec::new();
    let mut horizon_cases = 0;
    for modern in [false, true] {
        eph.set_precession_model(if modern {
            PrecessionModel::Iau2006
        } else {
            PrecessionModel::Vondrak2011
        });
        eph.set_nutation_model(if modern {
            NutationModel::Iau2000A
        } else {
            NutationModel::Iau2000B
        });
        for (d, h, m, lon, lat, height) in [
            (7, 0, 0, -96.8_f64, 32.78_f64, 150.0),
            (8, 18, 17, -96.8, 32.78, 150.0),
            (8, 18, 17, -4.0, 0.0, 0.0),
            (8, 0, 0, 18.95, 69.65, 20.0),
            (8, 23, 59, 18.95, 69.65, 20.0),
            (9, 0, 0, 105.0, 0.0, 0.0),
        ] {
            let utc = UtcDateTime::new(2024, 4, d, h, m, 0.0).unwrap();
            let tt = leaps.utc_to_tt(utc).unwrap();
            let ut1 = eop.utc_to_ut1(utc, &leaps).unwrap();
            let (ud, uf) = ut1.parts();
            let (td, tf) = tt.parts();
            let frac = 0.5 + f64::from(i32::from(h) * 60 + i32::from(m)) / 1440.0;
            let cd = 2_460_400_i64 + i64::from(d) + frac.floor() as i64;
            let cf = frac.fract();
            let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
            for precise in [false, true] {
                let station = if precise {
                    eph.station_motion_utc(utc, site)
                } else {
                    eph.station_motion_at(ut1, tt, site)
                }
                .unwrap();
                for (body, shapiro) in [(10, false), (301, true), (4, false)] {
                    let obs = ObservedOptions {
                        apparent: if shapiro {
                            ApparentCorrections {
                                deflectors: &deflectors,
                                shapiro_delay: true,
                                ..Default::default()
                            }
                        } else {
                            ApparentCorrections::default()
                        },
                        refraction: BENNETT,
                    };
                    let v = if precise {
                        let batch = eph
                            .observed_motions_utc(&[98_765, body], utc, site, obs)
                            .unwrap();
                        assert!(matches!(batch[0], Err(Error::MissingTarget(98_765))));
                        let batch = *batch[1].as_ref().unwrap();
                        assert_eq!(
                            batch,
                            eph.observed_motion_utc(body, utc, site, obs).unwrap()
                        );
                        Ok(batch)
                    } else {
                        eph.observed_motion_at(body, ut1, tt, site, obs)
                    }
                    .unwrap();
                    assert_eq!(v.earth_orientation.is_some(), precise);
                    if v.horizontal.altitude_rad.abs().to_degrees() < 2.0 {
                        horizon_cases += 1;
                    }
                    let mut result = Vec::new();
                    result.extend(station.icrf.position_km);
                    result.extend(station.icrf.velocity_km_s);
                    result.extend(station.acceleration_km_s2);
                    result.extend(v.apparent_icrf.position_km);
                    result.extend(v.apparent_icrf.velocity_km_s);
                    result.extend([
                        v.horizontal.azimuth_rad.unwrap(),
                        v.horizontal.altitude_rad,
                        v.rates.azimuth_rad_per_day.unwrap(),
                        v.rates.altitude_rad_per_day.unwrap(),
                        v.rates.distance_km_per_s,
                        v.refracted_horizontal.altitude_rad,
                        v.refracted_rates.altitude_rad_per_day.unwrap(),
                    ]);
                    rust.push((body, precise, modern, d, h, result));
                    writeln!(input, "{body} {} {} {} {ud} {uf:.17e} {td} {tf:.17e} {cd} {cf:.17e} {lon} {lat} {height}",
                        u8::from(precise), u8::from(shapiro), u8::from(modern)).unwrap();
                }
            }
        }
    }
    let mut process = Command::new(std::env::var_os("OBSERVED_MOTION_ORACLE").unwrap())
        .arg(data)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = process.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let out = process.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(out.status.success(), "C++ {}", out.status);
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert_eq!(stdout.lines().count(), rust.len());
    let limits = [
        (0..3, 1e-6),
        (3..6, 5e-9),
        (6..9, 1e-9),
        (9..12, 2e-6),
        (12..15, 5e-9),
        (15..17, 1e-11),
        (17..19, 1e-8),
        (19..20, 5e-9),
        (20..21, 1e-11),
        (21..22, 1e-8),
    ];
    let mut max = [0.0_f64; 10];
    for ((body, precise, modern, d, h, local), line) in rust.iter().zip(stdout.lines()) {
        let cpp: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(cpp.len(), local.len());
        for (i, (range, threshold)) in limits.iter().enumerate() {
            for j in range.clone() {
                let err = (cpp[j] - local[j]).abs();
                max[i] = max[i].max(err);
                assert!(err <= *threshold, "body={body} precise={precise} modern={modern} day={d} hour={h} field={j}: {} vs {} ({err})", cpp[j], local[j]);
            }
        }
    }
    assert!(
        horizon_cases > 0,
        "exercise the near-horizon refraction slope"
    );
    println!(
        "{} cases including {horizon_cases} near the horizon; max error by field group: {:?}",
        rust.len(),
        max.map(|x| format!("{x:.3e}"))
    );
}

#[test]
#[ignore = "requires DE441 OPM2 and a TSC1 catalog"]
fn utc_geocentric_batches_share_the_resolved_time_and_report_its_source() {
    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mars"].map(|name| data.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let leap = UtcDateTime::new(2016, 12, 31, 23, 59, 60.25).unwrap();
    let bodies = [10, 98_765, 301];
    let frame = ApparentFrame::TrueEquatorOfDate;
    let optics = PositionOptions::default();
    assert!(matches!(
        eph.positions_utc_with_options(&bodies, leap, frame, optics),
        Err(Error::MissingEopTable | Error::MissingLeapSecondTable)
    ));
    let catalog = StarCatalog::load_tsc1(std::env::var_os("TAIYIN_LITE_TSC1").unwrap()).unwrap();
    let stars = [
        StarTarget::Astrometry(catalog.find("Spica").unwrap().astrometry),
        StarTarget::Name("not-mounted"),
        StarTarget::Astrometry(catalog.find("Sirius").unwrap().astrometry),
    ];
    let star_options = StarMotionOptions::default();
    eph.set_utc_tables(
        Some(Arc::new(LeapSeconds::from_iers_list(LEAPS).unwrap())),
        Some(Arc::new(
            EopTable::from_finals2000a(
                &[
                    eop_row(57753, 0, true, true, false, Some(-0.407)),
                    eop_row(57754, 1, false, true, true, Some(0.592)),
                    eop_row(57755, 2, false, true, true, Some(0.591)),
                ]
                .join("\n"),
            )
            .unwrap(),
        )),
    );
    eph.set_allow_utc_out_of_range_estimate(true);
    for utc in [leap, UtcDateTime::new(2024, 4, 8, 18, 17, 0.0).unwrap()] {
        let time = eph.scales_from_utc(utc).unwrap();
        assert_eq!(
            matches!(time.source, UtcTimeSource::Eop { .. }),
            utc == leap
        );
        let positions = eph
            .positions_utc_with_options(&bodies, utc, frame, optics)
            .unwrap();
        let states = eph
            .states_utc_with_position_options(&bodies, utc, frame, optics)
            .unwrap();
        let sp = eph.star_apparent_positions_utc(&stars, utc, frame).unwrap();
        let ss = eph
            .star_apparent_states_utc(&stars, utc, frame, star_options)
            .unwrap();
        for source in [positions.source, states.source, sp.source, ss.source] {
            assert_eq!(source, time.source);
        }
        assert!(matches!(
            positions.value[1],
            Err(Error::MissingTarget(98_765))
        ));
        assert!(matches!(states.value[1], Err(Error::MissingTarget(98_765))));
        assert!(matches!(sp.value[1], Err(Error::MissingStarCatalog)));
        assert!(matches!(ss.value[1], Err(Error::MissingStarCatalog)));
        let expected_p = eph.positions_tdb_with_options(&bodies, time.tdb, time.tt, frame, optics);
        let expected_s = eph
            .states_tdb_with_position_options(&bodies, time.tdb, time.tt, frame, optics)
            .unwrap();
        let expected_sp = eph.star_apparent_positions_tdb(&stars, time.tdb, time.tt, frame);
        let expected_ss = eph
            .star_apparent_states_tdb(&stars, time.tdb, time.tt, frame, star_options)
            .unwrap();
        for i in [0, 2] {
            assert_eq!(
                positions.value[i].as_ref().unwrap(),
                expected_p[i].as_ref().unwrap()
            );
            assert_eq!(
                states.value[i].as_ref().unwrap(),
                expected_s[i].as_ref().unwrap()
            );
            assert_eq!(
                sp.value[i].as_ref().unwrap(),
                expected_sp[i].as_ref().unwrap()
            );
            assert_eq!(
                ss.value[i].as_ref().unwrap(),
                expected_ss[i].as_ref().unwrap()
            );
        }
    }
}
