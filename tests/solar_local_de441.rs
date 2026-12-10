use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, SolarEclipseKind,
};

fn eph(shard: &PathBuf) -> Ephemeris {
    let paths = ["sun", "emb", "moon"].map(|name| shard.join(format!("{name}.opm2")));
    Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap()
}

fn shard() -> PathBuf {
    PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"))
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard and the separately built C++ local eclipse oracle"]
fn local_solar_geometry_matches_taiyin_opm2() {
    use SolarEclipseKind::*;
    // 0 = public TT, 1 = public UT1, 2 = geometric TT without clipping,
    // 3 = geometric TT, no contacts for known non-eclipses.
    let cases = [
        (
            "Dallas",
            1,
            2_460_409.262_231_433,
            -96.797_f64,
            32.7767_f64,
            131.0,
            Some(Total),
        ),
        ("Mazatlan", 0, 2_460_409.263, -106.4, 23.2, 0.0, Some(Total)),
        (
            "New York",
            1,
            2_460_409.262_231_433,
            -74.0,
            40.7,
            0.0,
            Some(Partial),
        ),
        (
            "Albuquerque",
            1,
            2_460_232.25,
            -106.65,
            35.08,
            1619.0,
            Some(Annular),
        ),
        (
            "Exmouth",
            1,
            2_460_054.68,
            114.13,
            -21.94,
            15.0,
            Some(Total),
        ),
        (
            "Southern Africa sunrise",
            2,
            2_459_021.778_65,
            25.0,
            -25.0,
            0.0,
            Some(Partial),
        ),
        (
            "London below horizon",
            2,
            2_460_409.263,
            -0.1276,
            51.5072,
            0.0,
            Some(Partial),
        ),
        ("Cape Town miss", 3, 2_460_409.263, 18.0, -34.0, 0.0, None),
        (
            "Non-eclipse new moon",
            3,
            2_460_438.64,
            -96.797,
            32.7767,
            131.0,
            None,
        ),
    ];
    let root = shard();
    let mut eph = eph(&root);
    let mut request = String::new();
    for &(_, mode, seed, lon, lat, height, _) in &cases {
        let (day, fraction) = JulianDate::from_jd(seed).unwrap().parts();
        writeln!(request, "{mode} {day} {fraction:.17e} {lon} {lat} {height}").unwrap();
    }
    let mut child = Command::new(
        std::env::var_os("LUNA_SOLAR_LOCAL_ORACLE").expect("set LUNA_SOLAR_LOCAL_ORACLE"),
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
    let result = child.wait_with_output().unwrap();
    assert!(result.status.success());
    let rows = std::str::from_utf8(&result.stdout)
        .unwrap()
        .lines()
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), cases.len());
    let mut worst = [0.0_f64; 5];
    for ((name, mode, seed, lon, lat, height, kind), row) in cases.into_iter().zip(rows) {
        let row = row
            .split_whitespace()
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(row[0], 0.0, "{name}: C++ {row:?}");
        let seed = JulianDate::from_jd(seed).unwrap();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let e = if mode == 1 {
            eph.solve_local_solar_eclipse_ut1(seed, site)
        } else {
            eph.solve_local_solar_eclipse_tt(seed, site)
        }
        .unwrap_or_else(|err| panic!("{name}: {err}"));
        let Some(kind) = kind else {
            assert_eq!(row[1], 0.0, "{name}");
            assert_eq!(e, None, "{name}");
            continue;
        };
        let e = e.unwrap_or_else(|| panic!("{name}: missing eclipse"));
        assert_eq!(e.kind, kind, "{name}");
        assert_eq!(
            row[1] as u32,
            match kind {
                Partial => 2,
                Total => 4,
                Annular => 8,
                Hybrid => 16,
            },
            "{name}"
        );
        assert!(
            e.contacts.c1 < e.maximum && e.maximum < e.contacts.c4,
            "{name}"
        );
        assert!((e.sun_altitude_rad < 0.0) == (mode == 2), "{name}");
        let times = [
            Some(e.maximum),
            Some(e.contacts.c1),
            e.contacts.c2,
            e.contacts.c3,
            Some(e.contacts.c4),
        ];
        for (i, (t, expected)) in times.into_iter().zip(&row[2..7]).enumerate() {
            if let Some(t) = t {
                let delta = (t.seconds_since(seed) - expected).abs();
                worst[i] = worst[i].max(delta);
                let tolerance = if i == 0 { 0.0002 } else { 0.00005 };
                assert!(delta < tolerance, "{name}, time {i}: {delta:e} s");
            } else {
                assert!(expected.is_nan(), "{name}, time {i}");
            }
        }
        if let (Some(c2), Some(c3)) = (e.contacts.c2, e.contacts.c3) {
            assert!(
                e.contacts.c1 < c2 && c2 < e.maximum && e.maximum < c3 && c3 < e.contacts.c4,
                "{name}"
            );
        }
        assert!((e.magnitude - row[7]).abs() < 1e-8, "{name}");
        assert!((e.obscuration - row[8]).abs() < 1e-8, "{name}");
        assert!(
            (e.sun_altitude_rad.to_degrees() - row[9]).abs() < 1e-6,
            "{name}"
        );
        assert!(
            (e.central_duration_seconds.unwrap_or(0.0) - row[10]).abs() < 0.0001,
            "{name}"
        );
    }
    println!(
        "{} sites: max difference in seconds [maximum C1 C2 C3 C4] {worst:?}",
        cases.len()
    );
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard"]
fn local_solar_reports_invalid_site_and_missing_coverage() {
    let mut eph = eph(&shard());
    let observer = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    let tt = JulianDate::from_jd(2_460_409.26).unwrap();
    assert!(matches!(
        eph.solve_local_solar_eclipse_tt(tt, GeodeticObserver::wgs84(0.0, 2.0, 0.0)),
        Err(Error::InvalidObserver)
    ));
    let mut eop = observer;
    eop.earth_rotation.xp_rad = 1e-6;
    assert!(matches!(
        eph.solve_local_solar_eclipse_tt(tt, eop),
        Err(Error::InvalidObserver)
    ));
    assert!(matches!(
        eph.solve_local_solar_eclipse_tt(JulianDate::from_jd(1_400_000.0).unwrap(), observer),
        Err(Error::OutOfCoverage(_))
    ));
}
