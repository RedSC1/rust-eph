use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    Disc, Ephemeris, Error, GeodeticObserver, HorizonOptions, JplRelease, JulianDate, Refraction,
    RiseSet, RiseSetOutcome, StarCatalog, TransitKind,
};

fn env(key: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")))
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite and the Taiyin fixed-star visibility oracle"]
fn star_crossings_and_transits_match_taiyin() {
    let shard = env("DE441_OPM2_SHARD");
    let catalog_path = env("TAIYIN_LITE_TSC1");
    let catalog = StarCatalog::load_tsc1(&catalog_path).unwrap();
    let files = ["sun", "emb", "moon"].map(|name| shard.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De441).unwrap();
    let mut rows = Vec::new();
    let mut input = String::new();
    for (epoch, lon, lat, name, days, expected) in [
        (2_451_545.0, 0.0_f64, 30.0_f64, "spica", 1.0, [1, 1, 1, 1]),
        (2_460_310.5, 118.5, 37.46, "sirius", 1.0, [1, 1, 1, 1]),
        (2_460_481.5, -122.4, -37.8, "spica", 1.0, [1, 1, 1, 1]),
        (2_460_310.5, 15.0, -82.0, "sirius", 1.0, [2, 2, 1, 1]),
        (2_460_310.5, 15.0, 82.0, "sirius", 1.0, [3, 3, 1, 1]),
        (2_460_310.5, 118.5, 37.46, "sirius", 0.001, [3, 3, 0, 0]),
    ] {
        let star = catalog.find(name).unwrap().astrometry;
        let start = JulianDate::from_jd(epoch).unwrap();
        let end = start.add_seconds(days * 86_400.0).unwrap();
        let (sd, sf) = start.parts();
        let (ed, ef) = end.parts();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), 250.0);
        for (index, &expected) in expected.iter().enumerate() {
            let event = index + 1;
            for (horizon, refract) in if event <= 2 && days >= 1.0 {
                &[(0.0, false), (0.0, true), (0.08, false)][..]
            } else {
                &[(0.0, false)][..]
            } {
                writeln!(
                    input,
                    "{name} {event} {sd} {sf:.17} {ed} {ef:.17} {lon} {lat} 250 {horizon} {}",
                    u8::from(*refract)
                )
                .unwrap();
                let label = format!("{name} {event} {epoch} {lat} {horizon} {refract}");
                let (state, seconds) = if event <= 2 {
                    let options = HorizonOptions {
                        horizon_altitude_rad: *horizon,
                        disc: Disc::Center,
                        refraction: if *refract {
                            Refraction::Bennett {
                                pressure_hpa: 990.0,
                                temperature_c: 14.0,
                            }
                        } else {
                            Refraction::None
                        },
                    };
                    let direction = if event == 1 {
                        RiseSet::Rise
                    } else {
                        RiseSet::Set
                    };
                    match eph
                        .search_star_rise_set_ut1(star, start, end, site, direction, options)
                        .unwrap()
                    {
                        RiseSetOutcome::Found(crossing) => {
                            assert!(
                                (crossing.event_altitude_rad - horizon).abs() < 4e-9,
                                "{label}"
                            );
                            (1, Some(crossing.ut1.seconds_since(start)))
                        }
                        RiseSetOutcome::AboveHorizon => (2, None),
                        RiseSetOutcome::BelowHorizon => (3, None),
                        RiseSetOutcome::Grazes(crossing) => {
                            (4, Some(crossing.ut1.seconds_since(start)))
                        }
                        RiseSetOutcome::NoRequestedCrossing => (0, None),
                    }
                } else {
                    let kind = if event == 3 {
                        TransitKind::Upper
                    } else {
                        TransitKind::Lower
                    };
                    match eph
                        .search_star_meridian_transit_ut1(star, start, end, site, kind)
                        .unwrap()
                    {
                        Some(transit) => (1, Some(transit.ut1.seconds_since(start))),
                        None => (0, None),
                    }
                };
                assert_eq!(state, expected, "{label}");
                rows.push((label, state, seconds));
            }
        }
    }

    let mut child = Command::new(env("RUST_EPH_STAR_VISIBILITY_ORACLE"))
        .args([&shard, &catalog_path])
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
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    let output = String::from_utf8(output.stdout).unwrap();
    assert_eq!(output.lines().count(), rows.len());
    let mut max = 0.0_f64;
    let mut events = 0;
    for (line, (label, state, seconds)) in output.lines().zip(&rows) {
        let mut cols = line.split_whitespace();
        assert_eq!(
            cols.next().unwrap().parse::<i32>().unwrap(),
            *state,
            "{label}"
        );
        if let Some(t) = seconds {
            let dt = (cols.next().unwrap().parse::<f64>().unwrap() - t).abs();
            assert!(dt < 0.001, "{label}: {dt} seconds");
            max = max.max(dt);
            events += 1;
        }
        assert!(cols.next().is_none(), "{label}");
    }
    eprintln!(
        "{} searches, {events} timed events, max {:.6} ms",
        rows.len(),
        1e3 * max
    );

    let no_coverage = JulianDate::from_parts(5_000_000, 0.0).unwrap();
    let star = catalog.find("spica").unwrap().astrometry;
    let site = GeodeticObserver::wgs84(0.0, 0.5, 0.0);
    assert!(matches!(
        eph.search_star_meridian_transit_ut1(
            star,
            no_coverage,
            no_coverage.add_seconds(3600.0).unwrap(),
            site,
            TransitKind::Upper
        ),
        Err(Error::OutOfCoverage(_))
    ));
}
