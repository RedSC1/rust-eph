use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Disc, Ephemeris, Error, GeodeticObserver, HorizonOptions, JplRelease, JulianDate,
    NutationModel, PrecessionModel, Refraction, RiseSet, RiseSetOutcome, TransitKind,
    MOON_MEAN_RADIUS_KM, SUN_MEAN_RADIUS_KM,
};

const FLAT_CENTER: HorizonOptions = HorizonOptions {
    horizon_altitude_rad: 0.0,
    disc: Disc::Center,
    refraction: Refraction::None,
};

#[derive(Clone, Copy, Debug)]
enum Event {
    Horizon(RiseSet, HorizonOptions),
    Transit(TransitKind),
}

#[derive(Clone, Copy, Debug)]
struct Case {
    target: i32,
    event: Event,
    start: JulianDate,
    site_deg: [f64; 3],
    window_days: f64,
    polar_state: Option<RiseSetOutcome>,
}

impl Case {
    fn observer(self) -> GeodeticObserver {
        let [lon, lat, height] = self.site_deg;
        GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height)
    }

    fn end(self) -> JulianDate {
        self.start.add_seconds(self.window_days * 86_400.0).unwrap()
    }
}

#[test]
#[ignore = "requires DE441 and the Taiyin/Swiss rise/set oracle and Swiss .se3 files"]
fn horizon_events_on_same_bsp_as_taiyin_and_against_swiss() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let mut queries = Vec::new();
    for (day, fraction) in [(2_451_545, 0.18), (2_460_409, 0.225), (2_460_501, 0.671)] {
        let start = JulianDate::from_parts(day, fraction).unwrap();
        for site_deg in [
            [118.5, 37.5, 20.0],
            [-67.75, -22.95, 4650.0],
            [-0.13, 51.51, 30.0],
        ] {
            let refraction = if site_deg[2] > 4000.0 {
                Refraction::Bennett {
                    pressure_hpa: 570.0,
                    temperature_c: 2.0,
                }
            } else {
                Refraction::Bennett {
                    pressure_hpa: 1010.0,
                    temperature_c: 12.0,
                }
            };
            for target in [10, 301, 199, 299] {
                let mut event_options = vec![
                    FLAT_CENTER,
                    HorizonOptions {
                        horizon_altitude_rad: 4.5_f64.to_radians(),
                        ..FLAT_CENTER
                    },
                    HorizonOptions {
                        refraction,
                        ..FLAT_CENTER
                    },
                ];
                if matches!(target, 10 | 301) {
                    let disc = Disc::UpperLimb {
                        radius_km: if target == 10 {
                            SUN_MEAN_RADIUS_KM
                        } else {
                            MOON_MEAN_RADIUS_KM
                        },
                    };
                    event_options.extend([
                        HorizonOptions {
                            disc,
                            ..FLAT_CENTER
                        },
                        HorizonOptions {
                            disc,
                            refraction,
                            ..FLAT_CENTER
                        },
                    ]);
                }
                if target == 10 {
                    event_options.push(HorizonOptions {
                        horizon_altitude_rad: (-6.0_f64).to_radians(),
                        ..FLAT_CENTER
                    });
                }
                for options in event_options {
                    for direction in [RiseSet::Rise, RiseSet::Set] {
                        queries.push(Case {
                            target,
                            start,
                            site_deg,
                            event: Event::Horizon(direction, options),
                            window_days: 1.0625,
                            polar_state: None,
                        });
                    }
                }
                for kind in [TransitKind::Upper, TransitKind::Lower] {
                    queries.push(Case {
                        target,
                        start,
                        site_deg,
                        event: Event::Transit(kind),
                        window_days: 1.0625,
                        polar_state: None,
                    });
                }
            }
        }
    }

    for (day, state) in [
        (2_460_482, RiseSetOutcome::AboveHorizon),
        (2_460_666, RiseSetOutcome::BelowHorizon),
    ] {
        let start = JulianDate::from_parts(day, 0.0).unwrap();
        for north in [true, false] {
            let state = if north {
                state
            } else if state == RiseSetOutcome::AboveHorizon {
                RiseSetOutcome::BelowHorizon
            } else {
                RiseSetOutcome::AboveHorizon
            };
            let lat = if north { 78.0 } else { -78.0 };
            for direction in [RiseSet::Rise, RiseSet::Set] {
                queries.push(Case {
                    target: 10,
                    start,
                    site_deg: [18.9, lat, 10.0],
                    event: Event::Horizon(direction, FLAT_CENTER),
                    window_days: 1.0,
                    polar_state: Some(state),
                });
            }
            for kind in [TransitKind::Upper, TransitKind::Lower] {
                queries.push(Case {
                    target: 10,
                    start,
                    site_deg: [18.9, lat, 10.0],
                    event: Event::Transit(kind),
                    window_days: 1.0,
                    polar_state: None,
                });
            }
        }
    }

    let mut input = String::new();
    for q in &queries {
        let (day, frac) = q.start.parts();
        let dt = eph.delta_t_seconds(q.start);
        let [lon, lat, height] = q.site_deg;
        let (event, options) = match q.event {
            Event::Horizon(RiseSet::Rise, opts) => (1, opts),
            Event::Horizon(RiseSet::Set, opts) => (2, opts),
            Event::Transit(TransitKind::Upper) => (3, FLAT_CENTER),
            Event::Transit(TransitKind::Lower) => (4, FLAT_CENTER),
        };
        let limb = if options.disc == Disc::Center { 2 } else { 1 };
        let (pressure, temp) = match options.refraction {
            Refraction::None => (0.0, 12.0),
            Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            } => (pressure_hpa, temperature_c),
            _ => unreachable!("this comparison only supplies Bennett or no refraction"),
        };
        writeln!(input, "{} {event} {limb} {day} {frac:.17e} {} {dt:.17e} {lon} {lat} {height} {} {pressure} {temp}",
            q.target, q.window_days, options.horizon_altitude_rad.to_degrees()).unwrap();
    }
    let mut child = Command::new(std::env::var_os("RISE_SET_ORACLE").expect("set RISE_SET_ORACLE"))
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
        "{}: {}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(out.stdout).unwrap();
    let mut rows = output.lines();
    let version = rows.next().unwrap();
    assert_eq!(rows.clone().count(), queries.len());
    let mut count = [0; 4];
    let mut maxima = [[0.0_f64; 2]; 4];
    let mut worst_swiss_refraction = None;
    let mut polar_count = 0;
    for (q, line) in queries.into_iter().zip(rows) {
        let raw: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(raw.len(), 4);
        assert!(raw.iter().all(|x| x.is_finite()));
        let (our_epoch, group) = match q.event {
            Event::Transit(kind) => (
                eph.search_meridian_transit_ut1(q.target, q.start, q.end(), q.observer(), kind)
                    .unwrap()
                    .map(|t| t.ut1),
                3,
            ),
            Event::Horizon(dir, options) => {
                let result = eph
                    .search_rise_set_ut1(q.target, q.start, q.end(), q.observer(), dir, options)
                    .unwrap();
                if let Some(expected) = q.polar_state {
                    assert_eq!(result, expected, "{q:?}");
                    assert_eq!(
                        raw[0],
                        if expected == RiseSetOutcome::AboveHorizon {
                            2.0
                        } else {
                            3.0
                        }
                    );
                    assert_eq!(raw[2], 0.0);
                    polar_count += 1;
                    continue;
                }
                let epoch = if let RiseSetOutcome::Found(e) = result {
                    assert!((e.event_altitude_rad - options.horizon_altitude_rad).abs() < 5e-9);
                    Some(e.ut1)
                } else {
                    None
                };
                let group = if options.refraction != Refraction::None {
                    2
                } else if options.disc != Disc::Center {
                    1
                } else {
                    0
                };
                (epoch, group)
            }
        };
        let Some(t) = our_epoch else {
            assert_ne!(raw[0], 1.0, "Taiyin alone found a crossing: {q:?} {raw:?}");
            assert_eq!(raw[2], 0.0, "Swiss alone found a crossing: {q:?} {raw:?}");
            continue;
        };
        assert_eq!(raw[0], 1.0, "Taiyin missed: {q:?} {raw:?}");
        assert_eq!(raw[2], 1.0, "Swiss missed: {q:?} {raw:?}");
        count[group] += 1;
        let secs = t.seconds_since(q.start);
        let errors = [(secs - raw[1]).abs(), (secs - raw[3]).abs()];
        assert!(
            errors[0] < 0.001,
            "Taiyin timing discrepancy: {q:?} {errors:?}"
        );
        let swiss_limit = [0.015, 0.09, 3.2, 0.005][group];
        assert!(
            errors[1] < swiss_limit,
            "Swiss timing discrepancy: {q:?} {errors:?}"
        );
        if group == 2 && errors[1] > maxima[group][1] {
            worst_swiss_refraction = Some(q);
        }
        for (m, v) in maxima[group].iter_mut().zip(errors) {
            *m = m.max(v);
        }
    }
    assert_eq!(count, [162, 36, 108, 80]);
    assert_eq!(polar_count, 8);
    println!(
        "{} matched times vs Taiyin/Swiss {version}, {polar_count} matched polar no-events",
        count.iter().sum::<i32>()
    );
    println!("matched count {count:?}; times in seconds (Taiyin, Swiss) by unrefracted center, upper limb, refracted, transit: {maxima:?}");
    println!("Largest Swiss refracted-time difference: {worst_swiss_refraction:?}");
}

#[test]
#[ignore = "requires the local DE441 BSP"]
fn bounded_search_uses_user_options_and_does_not_replace_errors() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(bsp, JplRelease::De441).unwrap();
    let start = JulianDate::from_parts(2_460_409, 0.0).unwrap();
    let end = start.add_seconds(90_000.0).unwrap();
    let site = GeodeticObserver::wgs84(-1.69, 0.57, 152.0);
    let mut rise = |options| {
        let RiseSetOutcome::Found(event) = eph
            .search_rise_set_ut1(10, start, end, site, RiseSet::Rise, options)
            .unwrap()
        else {
            panic!("expected sunrise");
        };
        event.ut1
    };
    let center = rise(FLAT_CENTER);
    assert!(
        rise(HorizonOptions {
            horizon_altitude_rad: 1.0_f64.to_radians(),
            ..FLAT_CENTER
        }) > center
    );
    let upper = rise(HorizonOptions {
        disc: Disc::UpperLimb {
            radius_km: SUN_MEAN_RADIUS_KM,
        },
        ..FLAT_CENTER
    });
    assert!(upper < center);
    let larger = rise(HorizonOptions {
        disc: Disc::UpperLimb {
            radius_km: 2.0 * SUN_MEAN_RADIUS_KM,
        },
        ..FLAT_CENTER
    });
    assert!(larger < upper);
    assert!(
        rise(HorizonOptions {
            refraction: Refraction::Bennett {
                pressure_hpa: 1010.0,
                temperature_c: 15.0
            },
            ..FLAT_CENTER
        }) < center
    );
    let a = center.add_seconds(-300.0).unwrap();
    let b = center.add_seconds(300.0).unwrap();
    assert_eq!(
        eph.search_rise_set_ut1(10, a, b, site, RiseSet::Set, FLAT_CENTER)
            .unwrap(),
        RiseSetOutcome::NoRequestedCrossing
    );
    assert_eq!(
        eph.search_rise_set_ut1(10, center, b, site, RiseSet::Rise, FLAT_CENTER)
            .unwrap(),
        RiseSetOutcome::AboveHorizon
    );
    assert!(eph
        .search_meridian_transit_ut1(10, a, b, site, TransitKind::Upper)
        .unwrap()
        .is_none());
    assert!(matches!(
        eph.search_rise_set_ut1(499, start, end, site, RiseSet::Rise, FLAT_CENTER),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.search_meridian_transit_ut1(
            10,
            start,
            end,
            GeodeticObserver::wgs84(0.0, std::f64::consts::FRAC_PI_2, 0.0),
            TransitKind::Upper
        ),
        Err(Error::UndefinedMeridian)
    ));
    let outside = JulianDate::from_jd(-4_000_000.0).unwrap();
    assert!(matches!(
        eph.search_rise_set_ut1(
            10,
            outside,
            outside.add_seconds(300.0).unwrap(),
            site,
            RiseSet::Rise,
            FLAT_CENTER
        ),
        Err(Error::OutOfCoverage(_))
    ));
    assert!(matches!(
        eph.search_rise_set_ut1(10, end, start, site, RiseSet::Rise, FLAT_CENTER),
        Err(Error::InvalidSearchInterval)
    ));
}
