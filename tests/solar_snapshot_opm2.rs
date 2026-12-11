use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, LocalSolarEclipseCircumstances,
};

fn circumstances(g: LocalSolarEclipseCircumstances) -> [f64; 7] {
    [
        g.magnitude,
        g.obscuration,
        g.center_separation_deg,
        g.sun_angular_radius_deg,
        g.moon_angular_radius_deg,
        g.sun_altitude_deg,
        g.sun_azimuth_deg,
    ]
}

#[test]
#[ignore = "requires DE441 OPM2 and the C++ solar local oracle"]
fn solar_snapshots_match_cpp() {
    let cases: [(&str, f64, f64, f64, f64, bool, bool); 7] = [
        (
            "Dallas total",
            2_460_409.28,
            -96.8,
            32.78,
            135.0,
            false,
            true,
        ),
        (
            "Albuquerque annular",
            2_460_232.19,
            -106.65,
            35.08,
            1619.0,
            true,
            true,
        ),
        ("2013 hybrid", 2_456_600.03, -8.0, 2.0, 0.0, false, true),
        (
            "2023 hybrid, date line",
            2_460_054.68,
            172.0,
            -11.0,
            0.0,
            true,
            true,
        ),
        (
            "2025 partial",
            2_460_763.95,
            -53.67,
            66.94,
            20.0,
            false,
            false,
        ),
        (
            "Dallas eclipse from the night side",
            2_460_409.28,
            83.2,
            -32.78,
            0.0,
            true,
            true,
        ),
        (
            "ordinary 2024 lunation",
            2_460_439.0,
            0.0,
            0.0,
            0.0,
            true,
            false,
        ),
    ];
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut oracle = Command::new(std::env::var_os("LUNA_SOLAR_LOCAL_ORACLE").unwrap())
        .arg(root)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut request = String::new();
    for (_, jd, lon, lat, height, ut1, _) in cases {
        let (day, fraction) = JulianDate::from_jd(jd).unwrap().parts();
        writeln!(
            request,
            "{} {day} {fraction:.17e} {lon} {lat} {height}",
            10 + u8::from(ut1)
        )
        .unwrap();
    }
    oracle
        .stdin
        .take()
        .unwrap()
        .write_all(request.as_bytes())
        .unwrap();
    let output = oracle.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle {}", output.status);
    let mut lines = std::str::from_utf8(&output.stdout).unwrap().lines();
    let mut worst_geo = 0.0_f64;
    let mut worst_fields = [0.0_f64; 7];
    for (name, jd, lon, lat, height, ut1, has_center) in cases {
        let epoch = JulianDate::from_jd(jd).unwrap();
        let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let (shadow, local) = if ut1 {
            (
                eph.solar_eclipse_where_ut1(epoch).unwrap(),
                eph.local_solar_eclipse_circumstances_ut1(epoch, observer)
                    .unwrap(),
            )
        } else {
            (
                eph.solar_eclipse_where_tt(epoch).unwrap(),
                eph.local_solar_eclipse_circumstances_tt(epoch, observer)
                    .unwrap(),
            )
        };
        assert_eq!(shadow.jd_tt, local.jd_tt);
        assert_eq!(shadow.jd_ut1, local.jd_ut1);
        assert_eq!(if ut1 { local.jd_ut1 } else { local.jd_tt }, epoch);
        assert_eq!(shadow.center_line.is_some(), has_center, "{name}");
        assert_eq!(shadow.center_circumstances.is_some(), has_center, "{name}");
        let values: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|token| token.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 26);
        for (actual, expected) in [shadow.jd_tt, shadow.jd_ut1].into_iter().zip(&values[..2]) {
            assert!(
                (actual.seconds_since(epoch) - expected).abs() < 1e-7,
                "{name}"
            );
        }
        let points = [
            shadow.center_line,
            shadow.penumbral_north_limit,
            shadow.penumbral_south_limit,
            shadow.north_limit,
            shadow.south_limit,
        ];
        for (i, (point, pair)) in points
            .into_iter()
            .zip(values[2..12].chunks_exact(2))
            .enumerate()
        {
            if let Some(point) = point {
                let lon_diff = (point.longitude_deg - pair[0] + 180.0).rem_euclid(360.0) - 180.0;
                let lat_diff = point.latitude_deg - pair[1];
                let diff = lon_diff.abs().max(lat_diff.abs());
                assert!(
                    lon_diff.is_finite() && lat_diff.is_finite() && diff < 1e-7,
                    "{name}: point {i}: {point:?} / {pair:?}"
                );
                worst_geo = worst_geo.max(diff);
            } else {
                assert!(
                    pair.iter().all(|v| v.is_nan()),
                    "{name}: point {i}: {pair:?}"
                );
            }
        }
        for (actual, expected) in [
            (
                shadow.center_circumstances.map(circumstances),
                &values[12..19],
            ),
            (Some(circumstances(local)), &values[19..26]),
        ] {
            if let Some(actual) = actual {
                for (i, (a, &b)) in actual.into_iter().zip(expected).enumerate() {
                    let diff = if i == 6 {
                        ((a - b + 180.0).rem_euclid(360.0) - 180.0).abs()
                    } else {
                        (a - b).abs()
                    };
                    // At the shadow axis the discs can have the same direction.
                    // One rounding step in cos(separation) near 1 gives roughly
                    // 8.5e-7 degrees after acos; retain the C++ formula.
                    let tolerance = if i == 2 && a.abs().max(b.abs()) < 1e-5 {
                        1e-6
                    } else {
                        1e-8
                    };
                    assert!(
                        diff < tolerance,
                        "{name}: field {i}: {a} / {b}, difference {diff}"
                    );
                    worst_fields[i] = worst_fields[i].max(diff);
                }
            } else {
                assert!(expected.iter().all(|v| v.is_nan()), "{name}: {expected:?}");
            }
        }
        if name.contains("night side") {
            assert!(local.sun_altitude_deg < 0.0);
            assert_eq!(local.obscuration, 0.0);
            assert!(local.magnitude < 0.0);
        }
        if name.contains("ordinary") {
            assert!(points.into_iter().all(|point| point.is_none()));
        }
    }
    assert!(lines.next().is_none());
    let outside = JulianDate::from_jd(3_000_000.0).unwrap();
    assert!(matches!(
        eph.solar_eclipse_where_tt(outside),
        Err(Error::OutOfCoverage(_))
    ));
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    assert!(matches!(
        eph.local_solar_eclipse_circumstances_tt(outside, site),
        Err(Error::OutOfCoverage(_))
    ));
    println!("Maximum difference in geographic angles: {worst_geo:.3e} deg");
    println!("Maximum differences per circumstances field: {worst_fields:?}");
}
