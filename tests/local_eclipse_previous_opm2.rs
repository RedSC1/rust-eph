use rust_eph::{
    EclipseModels, Ephemeris, GeodeticObserver, JplRelease, JulianDate, LocalEclipseVisibility,
    LocalSolarEclipseSearchMatch, Refraction,
};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn source() -> (PathBuf, Ephemeris) {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let files = ["sun", "emb", "moon"].map(|name| shard.join(format!("{name}.opm2")));
    (
        shard,
        Ephemeris::load_opm2_parts(files, JplRelease::De441).unwrap(),
    )
}

fn oracle(key: &str, shard: &Path, input: &str) -> Vec<Vec<f64>> {
    let mut child = Command::new(std::env::var_os(key).unwrap())
        .arg(shard)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "{key}: {}", output.status);
    std::str::from_utf8(&output.stdout)
        .unwrap()
        .lines()
        .map(|row| {
            row.split_whitespace()
                .map(|field| field.parse().unwrap())
                .collect()
        })
        .collect()
}

fn jd(day: i64) -> JulianDate {
    JulianDate::from_parts(day, 0.0).unwrap()
}

fn observer(lon: f64, lat: f64, height: f64) -> GeodeticObserver {
    GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height)
}

fn assert_time(value: Option<JulianDate>, end: JulianDate, cpp: f64) {
    if let Some(value) = value {
        let delta = value.seconds_since(end) - cpp;
        assert!(delta.abs() < 0.002, "{value:?}: delta {delta:e} seconds");
    } else {
        assert!(cpp.is_nan(), "C++ returned a contact at {cpp}");
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and Taiyin solar_local_oracle.cpp"]
fn previous_local_solar_matches_cpp() {
    let (shard, mut eph) = source();
    let cpp = oracle(
        "LUNA_SOLAR_LOCAL_ORACLE",
        &shard,
        "22 2460412 0 -96.797 32.777 130\n25 2460412 0 -96.797 32.777 130\n24 2460412 0 120 32 0\n",
    );
    let (start, end) = (jd(2_460_400), jd(2_460_412));
    let models = EclipseModels::default();
    for (i, (observer, ut1, include_invisible)) in [
        (observer(-96.797, 32.777, 130.0), false, false),
        (observer(-96.797, 32.777, 130.0), true, true),
        (observer(120.0, 32.0, 0.0), false, true),
    ]
    .into_iter()
    .enumerate()
    {
        let options = if include_invisible {
            LocalEclipseVisibility::IncludeInvisible
        } else {
            LocalEclipseVisibility::VisibleOnly
        }
        .into();
        let event = if ut1 {
            eph.search_previous_local_solar_eclipse_ut1(start, end, observer, options, models)
        } else {
            eph.search_previous_local_solar_eclipse_tt(start, end, observer, options, models)
        }
        .unwrap()
        .unwrap();
        let (geometry, visible, contacts) = match event {
            LocalSolarEclipseSearchMatch::Visible(e) => {
                let c = e.visible_contacts;
                (
                    e.geometric,
                    Some(e.visible_maximum),
                    [c.c1, c.c2, c.c3, c.c4],
                )
            }
            LocalSolarEclipseSearchMatch::Invisible(e) => (e, None, [None; 4]),
        };
        let c = geometry.contacts;
        for (a, &b) in [
            Some(geometry.maximum),
            visible,
            Some(c.c1),
            c.c2,
            c.c3,
            Some(c.c4),
        ]
        .into_iter()
        .chain(contacts)
        .zip(&cpp[i])
        {
            assert_time(a, end, b);
        }
        if !ut1 {
            assert_eq!(
                eph.search_previous_local_solar_eclipse_tt(
                    geometry.maximum,
                    end,
                    observer,
                    options,
                    models
                )
                .unwrap(),
                Some(event)
            );
            assert!(eph
                .search_previous_local_solar_eclipse_tt(
                    start,
                    geometry.maximum,
                    observer,
                    options,
                    models
                )
                .unwrap()
                .is_none());
        }
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and Taiyin lunar_local_oracle.cpp"]
fn previous_local_lunar_matches_cpp() {
    let (shard, mut eph) = source();
    let cpp = oracle("LUNA_LUNAR_LOCAL_ORACLE", &shard,
        "0 4 2460750 0 -74.006 40.7128 10 0 0\n1 5 2460750 0 116.4074 39.9042 43 0 0\n0 4 2460927 0 -74.006 40.7128 10 0 0\n0 5 2460927 0 -74.006 40.7128 10 0 0\n");
    let models = EclipseModels::default();
    let start = jd(2_460_200);
    for (i, (end_day, observer, ut1, include_invisible)) in [
        (2_460_750, observer(-74.006, 40.7128, 10.0), false, true),
        (2_460_750, observer(116.4074, 39.9042, 43.0), true, false),
        (2_460_927, observer(-74.006, 40.7128, 10.0), false, true),
        (2_460_927, observer(-74.006, 40.7128, 10.0), false, false),
    ]
    .into_iter()
    .enumerate()
    {
        let end = jd(end_day);
        let options = if include_invisible {
            LocalEclipseVisibility::IncludeInvisible
        } else {
            LocalEclipseVisibility::VisibleOnly
        }
        .into();
        let event = if ut1 {
            eph.search_previous_local_lunar_eclipse_ut1(
                start,
                end,
                observer,
                Refraction::None,
                options,
                models,
            )
        } else {
            eph.search_previous_local_lunar_eclipse_tt(
                start,
                end,
                observer,
                Refraction::None,
                options,
                models,
            )
        }
        .unwrap()
        .unwrap();
        assert_eq!(event.visible, cpp[i][1] != 0.0);
        let c = event.eclipse.contacts;
        for (a, &b) in [
            Some(c.p1),
            c.u1,
            c.u2,
            Some(event.eclipse.maximum),
            c.u3,
            c.u4,
            Some(c.p4),
        ]
        .into_iter()
        .zip(cpp[i][4..].iter().step_by(3))
        {
            assert_time(a, end, b);
        }
        if !ut1 {
            assert_eq!(
                eph.search_previous_local_lunar_eclipse_tt(
                    event.eclipse.maximum,
                    end,
                    observer,
                    Refraction::None,
                    options,
                    models
                )
                .unwrap(),
                Some(event)
            );
        }
    }
}
