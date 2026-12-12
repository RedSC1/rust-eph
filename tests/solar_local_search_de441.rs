use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rust_eph::{
    Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, LocalEclipseVisibility,
    LocalSolarEclipseSearchMatch, LocalSolarVisibleMaximum, LunarLimbModel, SolarEclipseKind,
};

#[test]
#[ignore = "requires DE441 OPM2 and the C++ local eclipse oracle"]
fn explicit_solar_visibility_matches_cpp() {
    compare_explicit_solar_visibility(None);
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the C++ local eclipse oracle"]
fn profiled_solar_visibility_matches_cpp() {
    compare_explicit_solar_visibility(Some(Path::new(&std::env::var_os("TLL1_PATH").unwrap())));
}

fn compare_explicit_solar_visibility(limb_path: Option<&Path>) {
    use LocalEclipseVisibility::*;
    use LocalSolarEclipseSearchMatch::*;
    let cases = [
        (
            2_460_405.0,
            2_460_412.0,
            -0.1276_f64,
            51.5072_f64,
            0.0,
            8,
            false,
        ),
        (2_460_405.0, 2_460_412.0, -0.1276, 51.5072, 0.0, 9, false),
        (2_460_405.0, 2_460_780.0, -0.1276, 51.5072, 0.0, 7, true),
        (2_457_090.0, 2_457_103.0, -53.67, 66.94, 20.0, 6, true),
        (2_457_090.0, 2_457_103.0, -53.67, 66.94, 20.0, 9, true),
        (2_460_230.0, 2_460_235.0, -106.65, 35.08, 1619.0, 7, true),
    ];
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let limb = limb_path.map(|p| LunarLimbModel::load_tll1(p).unwrap());
    let mut oracle = Command::new(std::env::var_os("LUNA_SOLAR_LOCAL_ORACLE").unwrap())
        .arg(root)
        .args(limb_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = oracle.stdin.take().unwrap();
    for &(start, _, lon, lat, height, mode, _) in &cases {
        let (day, fraction) = JulianDate::from_jd(start).unwrap().parts();
        writeln!(input, "{mode} {day} {fraction:.17e} {lon} {lat} {height}").unwrap();
    }
    drop(input);
    let output = oracle.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle {}", output.status);
    let mut lines = std::str::from_utf8(&output.stdout).unwrap().lines();
    let mut worst = [0_f64; 3];
    for (start, end, lon, lat, height, mode, visible) in cases {
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        let observer = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let filter = if mode >= 8 {
            IncludeInvisible
        } else {
            VisibleOnly
        };
        let search = if mode % 2 == 1 {
            Ephemeris::search_next_local_solar_eclipse_ut1_with_visibility
        } else {
            Ephemeris::search_next_local_solar_eclipse_tt_with_visibility
        };
        let mut find = |start, end, filter: LocalEclipseVisibility| {
            if let Some(limb) = &limb {
                let profiled = if mode % 2 == 1 {
                    Ephemeris::search_next_local_solar_eclipse_ut1_with_limb
                } else {
                    Ephemeris::search_next_local_solar_eclipse_tt_with_limb
                };
                profiled(&mut eph, start, end, observer, filter.into(), limb)
            } else {
                search(&mut eph, start, end, observer, filter)
            }
        };
        let e = find(start, end, filter).unwrap().unwrap();
        if limb.is_some() {
            let peak = match e {
                Visible(result) => result.geometric.maximum,
                Invisible(geo) => geo.maximum,
            };
            let narrow_end = peak.add_seconds(3600.0).unwrap();
            assert_eq!(find(start, peak, filter).unwrap(), Some(e));
            assert_eq!(find(peak, narrow_end, filter).unwrap(), None);
        }
        let (geo, v, visible_contacts) = match e {
            Visible(result) => {
                if lon == -53.67 {
                    assert!(result.visible_maximum > result.geometric.maximum);
                    assert!(
                        result.visible_contacts.c1.is_none()
                            && result.visible_contacts.c4.is_some()
                    );
                }
                if lon == -106.65 {
                    assert_eq!(result.geometric.kind, SolarEclipseKind::Annular);
                    assert!(
                        result.visible_contacts.c2.is_some()
                            && result.visible_contacts.c3.is_some()
                    );
                }
                let c = result.visible_contacts;
                (
                    result.geometric,
                    Some(result.visible_maximum),
                    [c.c1, c.c2, c.c3, c.c4],
                )
            }
            Invisible(geo) => {
                assert!(find(start, end, VisibleOnly).unwrap().is_none());
                (geo, None, [None; 4])
            }
        };
        assert_eq!(v.is_some(), visible);
        let values: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|t| t.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 10);
        let c = geo.contacts;
        for (i, (actual, expected)) in [Some(geo.maximum), v, Some(c.c1), c.c2, c.c3, Some(c.c4)]
            .into_iter()
            .chain(visible_contacts)
            .zip(values)
            .enumerate()
        {
            if let Some(actual) = actual {
                let diff = (actual.seconds_since(start) - expected).abs();
                let tolerance = if limb.is_some() && i < 2 {
                    0.005
                } else {
                    0.0003
                };
                assert!(
                    diff < tolerance,
                    "mode {mode}, lon {lon}, time {i}: {diff} seconds"
                );
                let group = i.min(2);
                worst[group] = worst[group].max(diff);
            } else {
                assert!(expected.is_nan());
            }
        }
    }
    assert!(lines.next().is_none());
    println!("Explicit local solar (TLL1={}): max C++/Rust time differences [maximum, visible max, all contacts] {worst:?} s", limb.is_some());
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard"]
fn precise_solar_visibility_keeps_geometric_contacts_and_sunrise_event() {
    use rust_eph::{LocalEclipseVisibilityOptions, VisibilitySearchMode};
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let start = JulianDate::from_jd(2_457_090.0).unwrap();
    let end = JulianDate::from_jd(2_457_103.0).unwrap();
    let site = GeodeticObserver::wgs84((-53.67_f64).to_radians(), 66.94_f64.to_radians(), 20.0);
    let mut visible = |search_mode| match eph
        .search_next_local_solar_eclipse_ut1_with_options(
            start,
            end,
            site,
            LocalEclipseVisibilityOptions {
                visibility: LocalEclipseVisibility::VisibleOnly,
                search_mode,
            },
        )
        .unwrap()
        .unwrap()
    {
        LocalSolarEclipseSearchMatch::Visible(result) => result,
        _ => panic!("a phase is visible at sunrise"),
    };
    let fast = visible(VisibilitySearchMode::Fast);
    let precise = visible(VisibilitySearchMode::Precise);
    assert_eq!(fast.geometric, precise.geometric);
    for result in [fast, precise] {
        assert_eq!(
            result.visible_maximum_kind,
            LocalSolarVisibleMaximum::AtSunrise
        );
        assert!(result.geometric.maximum < result.visible_maximum);
        assert!(result.visible_contacts.c1.is_none());
        assert_eq!(
            result.visible_contacts.c4,
            Some(result.geometric.contacts.c4)
        );
    }
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard and the separately built C++ local eclipse oracle"]
fn next_local_event_and_visibility_match_taiyin_opm2() {
    use LocalSolarVisibleMaximum::*;
    let cases = [
        (
            "Dallas",
            5,
            2_460_400.0,
            2_460_410.0,
            -96.797_f64,
            32.7767_f64,
            131.0,
            Some(AtGeometricMaximum),
        ),
        (
            "New York",
            4,
            2_460_400.0,
            2_460_410.0,
            -74.0,
            40.7,
            0.0,
            Some(AtGeometricMaximum),
        ),
        (
            "Albuquerque annular",
            5,
            2_460_225.0,
            2_460_233.0,
            -106.65,
            35.08,
            1619.0,
            Some(AtGeometricMaximum),
        ),
        (
            "San Antonio annular",
            5,
            2_460_225.0,
            2_460_233.0,
            -98.49,
            29.42,
            200.0,
            Some(AtGeometricMaximum),
        ),
        (
            "South Africa sunrise",
            5,
            2_459_015.0,
            2_459_023.0,
            25.0,
            -25.0,
            0.0,
            Some(AtSunrise),
        ),
        (
            "Kolkata sunset",
            5,
            2_459_868.0,
            2_459_880.0,
            88.36,
            22.57,
            9.0,
            Some(AtSunset),
        ),
        (
            "Sisimiut sunrise after sunset",
            4,
            2_457_090.0,
            2_457_103.0,
            -53.67,
            66.94,
            20.0,
            Some(AtSunrise),
        ),
        (
            "Longyearbyen",
            4,
            2_457_090.0,
            2_457_103.0,
            15.6469,
            78.2232,
            30.0,
            Some(AtGeometricMaximum),
        ),
        (
            "Cape Town has no event in window",
            5,
            2_460_405.0,
            2_460_412.0,
            18.0,
            -34.0,
            0.0,
            None,
        ),
        (
            "London's 2024 eclipse is below horizon",
            5,
            2_460_405.0,
            2_460_412.0,
            -0.1276,
            51.5072,
            0.0,
            None,
        ),
    ];
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"));
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let mut request = String::new();
    for &(_, mode, start, _, lon, lat, height, _) in &cases {
        let (day, fraction) = JulianDate::from_jd(start).unwrap().parts();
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
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let rows = std::str::from_utf8(&output.stdout)
        .unwrap()
        .lines()
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), cases.len());
    let mut worst = [0.0_f64; 6];
    for ((name, mode, start, end, lon, lat, height, visibility), row) in cases.into_iter().zip(rows)
    {
        let row = row
            .split_whitespace()
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(row[0], 0.0, "{name}: C++ {row:?}");
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let found = if mode == 5 {
            eph.search_next_local_solar_eclipse_ut1(start, end, site)
        } else {
            eph.search_next_local_solar_eclipse_tt(start, end, site)
        }
        .unwrap_or_else(|err| panic!("{name}: {err}"));
        let Some(visibility) = visibility else {
            assert!(
                row[2] > end.seconds_since(start),
                "{name}: C++ result should be later than the window"
            );
            assert_eq!(found, None, "{name}");
            continue;
        };
        let e = found.unwrap_or_else(|| panic!("{name}: missing eclipse"));
        if name == "San Antonio annular" || name == "Albuquerque annular" {
            assert_eq!(e.geometric.kind, SolarEclipseKind::Annular);
            assert!(e.visible_contacts.c2.unwrap() < e.geometric.maximum);
            assert!(e.geometric.maximum < e.visible_contacts.c3.unwrap());
        }
        if name == "Albuquerque annular" {
            let fixed = eph
                .solve_local_solar_eclipse_ut1(JulianDate::from_jd(2_460_232.25).unwrap(), site)
                .unwrap()
                .unwrap();
            assert!(e.geometric.maximum.seconds_since(fixed.maximum).abs() < 0.001);
        }
        assert_eq!(e.visible_maximum_kind, visibility, "{name}");
        let mask = match e.geometric.kind {
            SolarEclipseKind::Partial => 2,
            SolarEclipseKind::Total => 4,
            SolarEclipseKind::Annular => 8,
            SolarEclipseKind::Hybrid => 16,
        };
        let visible = match visibility {
            AtGeometricMaximum => 128,
            _ => 256,
        };
        assert_eq!(
            row[1] as u32 & (2 | 4 | 8 | 16 | 128 | 256),
            mask | visible,
            "{name}"
        );
        let times = [
            Some(e.geometric.maximum),
            e.visible_contacts.c1,
            e.visible_contacts.c2,
            e.visible_contacts.c3,
            e.visible_contacts.c4,
            Some(e.visible_maximum),
        ];
        for (i, (time, reference)) in times
            .into_iter()
            .zip([row[2], row[3], row[4], row[5], row[6], row[13]])
            .enumerate()
        {
            if let Some(t) = time {
                let delta = (t.seconds_since(start) - reference).abs();
                worst[i] = worst[i].max(delta);
                assert!(delta < 0.0002, "{name}, time {i}: {delta:e} s");
            } else {
                assert!(reference.is_nan(), "{name}, time {i}");
            }
        }
        assert_eq!(
            row[7].is_finite(),
            visibility == AtGeometricMaximum,
            "{name}"
        );
        for (actual, expected) in [
            (e.visible_magnitude, row[8]),
            (e.geometric.obscuration, row[9]),
            (e.sunrise_magnitude, row[11]),
            (e.sunset_magnitude, row[12]),
        ] {
            assert!(
                (actual - expected).abs() < 1e-8,
                "{name}: magnitude/obscuration {actual} != {expected}"
            );
        }
        match visibility {
            AtSunrise => {
                assert!(e.geometric.sun_altitude_rad < 0.0 && e.sunrise_magnitude > 0.0);
                assert!(e.geometric.maximum < e.visible_maximum && e.visible_contacts.c1.is_none());
                assert!(e.visible_contacts.c4.unwrap() > e.visible_maximum);
                // The search uses the geometric maximum, not the sunrise.
                let search = if mode == 5 {
                    Ephemeris::search_next_local_solar_eclipse_ut1
                } else {
                    Ephemeris::search_next_local_solar_eclipse_tt
                };
                assert!(search(&mut eph, start, e.geometric.maximum, site)
                    .unwrap()
                    .is_some());
                assert!(search(&mut eph, e.geometric.maximum, end, site)
                    .unwrap()
                    .is_none());
            }
            AtSunset => {
                assert!(e.geometric.sun_altitude_rad < 0.0 && e.sunset_magnitude > 0.0);
                assert!(e.geometric.maximum > e.visible_maximum && e.visible_contacts.c4.is_none());
                assert!(e.visible_contacts.c1.unwrap() < e.visible_maximum);
            }
            AtGeometricMaximum => assert_eq!(e.geometric.maximum, e.visible_maximum),
        }
    }
    println!(
        "{} windows: max seconds [geometric maximum C1 C2 C3 C4 visible maximum] {worst:?}",
        cases.len()
    );

    let start = JulianDate::from_jd(1_400_000.0).unwrap();
    let end = start.add_seconds(86_400.0).unwrap();
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    assert!(matches!(
        eph.search_next_local_solar_eclipse_ut1(end, start, site),
        Err(Error::InvalidSearchInterval)
    ));
    assert!(matches!(
        eph.search_next_local_solar_eclipse_ut1(start, end, site),
        Err(Error::OutOfCoverage(_)),
    ));
}
