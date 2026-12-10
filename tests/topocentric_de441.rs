use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApparentFrame, EarthRotationCorrections, Ephemeris, Error, GeodeticObserver, JplRelease,
    JulianDate, NutationModel, PrecessionModel,
};

const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;
// Longitude and latitude in arcsec, distance in km, azimuth and altitude in arcsec.
const TAIYIN_LIMITS: [f64; 5] = [2e-7, 2e-7, 1e-4, 2e-5, 2e-5];
const SWISS_LIMITS: [f64; 5] = [0.002, 0.001, 25.0, 0.004, 0.002];

fn angle_delta(a: f64, b: f64) -> f64 {
    (a - b + PI).rem_euclid(TAU) - PI
}

#[test]
#[ignore = "requires DE441 and the Taiyin/Swiss topocentric oracle with Swiss .se3 data"]
fn topocentric_and_horizontal_against_taiyin_and_swiss() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let mut input = String::new();
    let mut queries = Vec::new();
    let polar_motion = EarthRotationCorrections {
        xp_rad: 1.9e-6,
        yp_rad: -8.0e-7,
        tio_locator_rad: -7e-11,
        lod_seconds: 0.004,
    };
    for (day, fraction) in [
        (2_440_587, 0.5),
        (2_451_545, 0.0),
        (2_458_799, 0.137),
        (2_460_310, 0.8),
        (2_460_409, 0.26),
        (2_460_409, 0.53),
    ] {
        let ut1 = JulianDate::from_parts(day, fraction).unwrap();
        let tt = eph.ut1_to_tt(ut1).unwrap();
        let (tt_day, tt_fraction) = tt.parts();
        for (lon, lat, height) in [
            (118.5_f64, 37.5_f64, 12.0),
            (-97.0, 32.8, 152.0),
            (-67.75, -22.95, 4650.0),
            (35.5, 31.5, -420.0),
            (179.8, 89.9, 0.0),
        ] {
            for corrected in [false, true] {
                let mut observer =
                    GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
                if corrected {
                    observer.earth_rotation = polar_motion;
                }
                let EarthRotationCorrections {
                    xp_rad,
                    yp_rad,
                    tio_locator_rad,
                    lod_seconds,
                } = observer.earth_rotation;
                for target in [10, 301, 199, 299, 4, 5, 6, 7, 8, 9] {
                    writeln!(input, "{target} {day} {fraction:.17e} {tt_day} {tt_fraction:.17e} {:.17e} {:.17e} {height} {xp_rad:.17e} {yp_rad:.17e} {tio_locator_rad:.17e} {lod_seconds:.17e}", observer.longitude_rad, observer.latitude_rad).unwrap();
                    queries.push((target, ut1, tt, observer, corrected));
                }
            }
        }
    }
    let mut child =
        Command::new(std::env::var_os("TOPOCENTRIC_ORACLE").expect("set TOPOCENTRIC_ORACLE"))
            .arg(&bsp)
            .arg(std::env::var_os("SWISS_EPHE_PATH").expect("set SWISS_EPHE_PATH"))
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(out.stdout).unwrap();
    let mut rows = output.lines();
    let swiss_version = rows.next().unwrap();
    assert_eq!(rows.clone().count(), queries.len());

    let mut maxima = [[0.0_f64; 5]; 2];
    let mut moon_swiss = [0.0_f64; 5];
    let mut swiss_range_target = None;
    let count = queries.len();
    for ((target, ut1, tt, observer, corrected), row) in queries.into_iter().zip(rows) {
        let v: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert_eq!(v.len(), if corrected { 5 } else { 10 });
        assert!(v.iter().all(|x| x.is_finite()));
        let p = eph
            .topocentric_at(target, ut1, tt, observer, ECLIPTIC)
            .unwrap();
        let h = eph.horizontal_at(target, ut1, tt, observer).unwrap();
        let azimuth = h.azimuth_rad.unwrap();
        assert!((0.0..TAU).contains(&azimuth));
        assert_eq!(p.distance_km, h.distance_km);
        assert_eq!(p.light_time_seconds, h.light_time_seconds);
        for (i, r) in v.chunks_exact(5).enumerate() {
            let errors = [
                angle_delta(p.longitude_rad, r[0]).abs().to_degrees() * 3600.0,
                (p.latitude_rad - r[1]).abs().to_degrees() * 3600.0,
                (p.distance_km - r[2]).abs(),
                angle_delta(azimuth, r[3]).abs().to_degrees() * 3600.0,
                (h.altitude_rad - r[4]).abs().to_degrees() * 3600.0,
            ];
            let (reference, limits) = if i == 0 {
                ("Taiyin", TAIYIN_LIMITS)
            } else {
                ("Swiss", SWISS_LIMITS)
            };
            assert!(
                errors
                    .into_iter()
                    .zip(limits)
                    .all(|(error, limit)| error < limit),
                "{reference} target={target} {ut1:?} {observer:?}: {errors:?}, bounds {limits:?}"
            );
            if i == 1 && errors[2] > maxima[i][2] {
                swiss_range_target = Some(target);
            }
            for (m, error) in maxima[i].iter_mut().zip(errors) {
                *m = m.max(error);
            }
            if target == 301 && i == 1 {
                // Bound the Moon separately so a large outer-planet range
                // difference cannot hide a regression in lunar parallax.
                assert!(
                    errors[2] < 0.002,
                    "Swiss lunar range: {ut1:?} {observer:?} {errors:?}"
                );
                for (m, error) in moon_swiss.iter_mut().zip(errors) {
                    *m = m.max(error);
                }
            }
        }
    }
    println!(
        "{count} cases against Taiyin and {} against Swiss {swiss_version}",
        count / 2
    );
    println!("maxima (longitude and latitude arcsec, km, azimuth and altitude arcsec): {maxima:?}");
    println!("Swiss Moon only: {moon_swiss:?}");
    println!("Maximum Swiss range difference: NAIF {swiss_range_target:?}");
}

#[test]
#[ignore = "requires the local DE441 BSP"]
fn observer_settings_are_explicit_and_local_to_the_call() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(bsp, JplRelease::De441).unwrap();
    let ut1 = JulianDate::from_parts(2_460_409, 0.26).unwrap();
    let tt = eph.ut1_to_tt(ut1).unwrap();
    let site = GeodeticObserver::wgs84(-1.7, 0.57, 100.0);
    let higher = GeodeticObserver {
        height_m: 4100.0,
        ..site
    };
    let geocentric = eph.apparent_tt_in_frame(301, tt, ECLIPTIC).unwrap();
    let a = eph.topocentric_ut1(301, ut1, site, ECLIPTIC).unwrap();
    assert!(angle_delta(a.longitude_rad, geocentric.longitude_rad).abs() > 1e-3);
    assert_eq!(a, eph.topocentric_at(301, ut1, tt, site, ECLIPTIC).unwrap());
    let b = eph.topocentric_ut1(301, ut1, higher, ECLIPTIC).unwrap();
    assert!((a.distance_km - b.distance_km).abs() > 1.0);
    let shifted_ut1 = eph
        .topocentric_at(301, ut1.add_seconds(1.0).unwrap(), tt, site, ECLIPTIC)
        .unwrap();
    assert!(angle_delta(a.longitude_rad, shifted_ut1.longitude_rad).abs() > 1e-8);
    let different_pole = GeodeticObserver {
        earth_rotation: EarthRotationCorrections {
            xp_rad: 1e-5,
            ..Default::default()
        },
        ..site
    };
    assert_ne!(
        a,
        eph.topocentric_ut1(301, ut1, different_pole, ECLIPTIC)
            .unwrap()
    );
    let different_spin = GeodeticObserver {
        earth_rotation: EarthRotationCorrections {
            lod_seconds: 1.0,
            ..Default::default()
        },
        ..site
    };
    let from_spin = eph
        .topocentric_ut1(301, ut1, different_spin, ECLIPTIC)
        .unwrap();
    assert_ne!(a.longitude_rad, from_spin.longitude_rad);
    assert_eq!(a.distance_km, from_spin.distance_km);
    assert_eq!(a, eph.topocentric_ut1(301, ut1, site, ECLIPTIC).unwrap());
    let icrf = eph
        .topocentric_ut1(301, ut1, site, ApparentFrame::Icrf)
        .unwrap();
    assert_eq!(a.distance_km, icrf.distance_km);
    assert_eq!(a.light_time_seconds, icrf.light_time_seconds);
    assert_eq!(
        eph.horizontal_ut1(301, ut1, site).unwrap(),
        eph.horizontal_at(301, ut1, tt, site).unwrap()
    );
    assert_eq!(
        geocentric,
        eph.apparent_tt_in_frame(301, tt, ECLIPTIC).unwrap()
    );
    assert!(matches!(
        eph.topocentric_ut1(499, ut1, site, ECLIPTIC),
        Err(Error::MissingTarget(499))
    ));
    let outside = JulianDate::from_jd(-4_000_000.0).unwrap();
    assert!(matches!(
        eph.topocentric_at(301, outside, outside, site, ECLIPTIC),
        Err(Error::OutOfCoverage(_))
    ));
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    assert_ne!(a, eph.topocentric_ut1(301, ut1, site, ECLIPTIC).unwrap());
}
