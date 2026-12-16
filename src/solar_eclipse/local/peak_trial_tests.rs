use super::*;
use crate::SolarEclipseKind;
use std::path::PathBuf;
use std::time::Instant;

fn delta(a: Option<JulianDate>, b: Option<JulianDate>) -> f64 {
    match (a, b) {
        (Some(a), Some(b)) => (a.seconds_since(b) * 1e3).abs(),
        (None, None) => 0.0,
        _ => panic!("changed contact presence: {a:?} vs {b:?}"),
    }
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle"]
fn local_solar_station_peak_trial_on_opm2() {
    let path = PathBuf::from(std::env::var_os("LOCAL_SOLAR_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    for (name, lon, lat, h, start, end, precise) in [
        (
            "Dallas",
            -96.797_f64,
            32.7767_f64,
            131.0,
            2460405.0,
            2460413.0,
            false,
        ),
        (
            "Albuquerque",
            -106.65,
            35.08,
            1619.0,
            2460225.0,
            2460236.0,
            false,
        ),
        (
            "Sisimiut-fast",
            -53.67,
            66.94,
            20.0,
            2457090.0,
            2457103.0,
            false,
        ),
        (
            "Sisimiut-precise",
            -53.67,
            66.94,
            20.0,
            2457090.0,
            2457103.0,
            true,
        ),
        ("London", -0.1276, 51.5072, 0.0, 2460405.0, 2460800.0, false),
    ] {
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), h);
        let options = LocalEclipseVisibilityOptions {
            visibility: LocalEclipseVisibility::VisibleOnly,
            search_mode: if precise {
                VisibilitySearchMode::Precise
            } else {
                VisibilitySearchMode::Fast
            },
        };
        const REPS: usize = 80;
        const ROUNDS: usize = 8;
        let modes = [
            StationTrackMode::Exact,
            StationTrackMode::Peak,
            StationTrackMode::PeakAndContacts,
        ];
        let mut times = [[0.0; ROUNDS]; 3];
        let mut outcomes = [None; 3];
        for round in 0..=ROUNDS {
            for offset in 0..modes.len() {
                let mode = (round + offset) % modes.len();
                let before = Instant::now();
                for _ in 0..REPS {
                    outcomes[mode] = eph
                        .search_local_solar_eclipse_direction(
                            start,
                            end,
                            site,
                            false,
                            options,
                            false,
                            EclipseModels::default(),
                            EclipseSearchDirection::Next,
                            modes[mode],
                        )
                        .unwrap();
                }
                if round > 0 {
                    times[mode][round - 1] = before.elapsed().as_secs_f64() * 1e3 / REPS as f64;
                }
            }
        }
        assert_eq!(
            eph.search_next_local_solar_eclipse_tt_with_options(start, end, site, options)
                .unwrap(),
            outcomes[2],
            "{name}"
        );
        let [Some(LocalSolarEclipseSearchMatch::Visible(a)), Some(LocalSolarEclipseSearchMatch::Visible(p)), Some(LocalSolarEclipseSearchMatch::Visible(b))] =
            outcomes
        else {
            panic!("missing visible eclipse: {name}")
        };
        assert_eq!(a.geometric.kind, b.geometric.kind, "{name}");
        assert_eq!(a.visible_maximum_kind, b.visible_maximum_kind, "{name}");
        assert_eq!(
            p.geometric.maximum, b.geometric.maximum,
            "contact pass changed peak: {name}"
        );
        assert_eq!(p.visible_maximum_kind, b.visible_maximum_kind, "{name}");
        if name == "Dallas" {
            let site = Site::new(site).unwrap();
            let maximum = a.geometric.maximum;
            let models = EclipseModels::default();
            let peak = refine_peak(&mut eph, &site, maximum, models, None)
                .unwrap()
                .unwrap();
            let short = crate::solar_eclipse::track::ApparentTrack::fit_with_half_span(
                peak.maximum,
                10.0,
                |tt| {
                    let ut1 = eph.tt_to_ut1(tt)?;
                    Ok(super::super::station_apparent_pair(&mut eph, &site, tt, ut1, None)?.0)
                },
            )
            .unwrap();
            assert!(contacts_from_station_track(&mut eph, &site, &peak, &short, models).is_none());
        }
        let peak = delta(Some(a.geometric.maximum), Some(b.geometric.maximum));
        let visible = delta(Some(a.visible_maximum), Some(b.visible_maximum))
            .max(delta(Some(p.visible_maximum), Some(b.visible_maximum)));
        let contacts_from = |reference: LocalSolarEclipseSearchResult| {
            let (c, d) = (reference.geometric.contacts, b.geometric.contacts);
            let (vc, vd) = (reference.visible_contacts, b.visible_contacts);
            [
                delta(Some(c.c1), Some(d.c1)),
                delta(c.c2, d.c2),
                delta(c.c3, d.c3),
                delta(Some(c.c4), Some(d.c4)),
                delta(vc.c1, vd.c1),
                delta(vc.c2, vd.c2),
                delta(vc.c3, vd.c3),
                delta(vc.c4, vd.c4),
            ]
            .into_iter()
            .fold(0.0_f64, f64::max)
        };
        let contact = contacts_from(a);
        let incremental = contacts_from(p);
        assert!(
            peak < 1.0 && contact < 1.0 && incremental < 1.0 && visible < 1.0,
            "{name}"
        );
        let [t0, t1, t2] = times.each_mut().map(|m| {
            m.sort_by(f64::total_cmp);
            (m[3] + m[4]) * 0.5
        });
        let (day, fraction) = b.geometric.maximum.parts();
        println!("{name} Rust exact/peak/contacts {t0:.6} {t1:.6} {t2:.6} ms; Δ ms peak={peak:.8} contacts={contact:.8} incremental={incremental:.8} visible={visible:.8}; trial TT={day} {fraction:.17}");
    }
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle; optional Taiyin local solar oracle"]
fn local_solar_fixed_event_uses_station_track() {
    let path = PathBuf::from(std::env::var_os("LOCAL_SOLAR_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    let cpp = std::env::var_os("LOCAL_SOLAR_CPP").map(|driver| {
        let out = std::process::Command::new(driver)
            .arg(&path)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    });
    for (name, day, fraction, lon, lat, h, expected) in [
        (
            "Dallas",
            2_460_409,
            0.27,
            -96.797_f64,
            32.7767_f64,
            131.0,
            SolarEclipseKind::Total,
        ),
        (
            "Albuquerque",
            2_460_232,
            0.20,
            -106.65,
            35.08,
            1619.0,
            SolarEclipseKind::Annular,
        ),
        (
            "Sisimiut-fast",
            2_457_101,
            0.90,
            -53.67,
            66.94,
            20.0,
            SolarEclipseKind::Partial,
        ),
        (
            "London",
            2_460_763,
            0.96,
            -0.1276,
            51.5072,
            0.0,
            SolarEclipseKind::Partial,
        ),
    ] {
        let seed = JulianDate::from_parts(day, fraction).unwrap();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), h);
        let mut rows = [None; 2];
        let mut timings = [[0.0; 8]; 2];
        for round in 0..=8 {
            for offset in 0..2 {
                let mode = (round + offset) % 2;
                let start = Instant::now();
                for _ in 0..80 {
                    rows[mode] = if mode == 0 {
                        eph.solve_local_solar_eclipse_using_track(
                            seed,
                            site,
                            EclipseModels::default(),
                            false,
                        )
                    } else {
                        eph.solve_local_solar_eclipse_tt(seed, site)
                    }
                    .unwrap();
                    std::hint::black_box(rows[mode]);
                }
                if round > 0 {
                    timings[mode][round - 1] = start.elapsed().as_secs_f64() * 1e3 / 80.0;
                }
            }
        }
        let [Some(old), Some(new)] = rows else {
            panic!("missing {name}");
        };
        assert_eq!(new.kind, expected, "{name}");
        assert_eq!(old.kind, new.kind, "{name}");
        let times = |event: LocalSolarEclipse| {
            [
                Some(event.maximum),
                Some(event.contacts.c1),
                event.contacts.c2,
                event.contacts.c3,
                Some(event.contacts.c4),
            ]
        };
        let max_ms = |a: [Option<JulianDate>; 5], b: [Option<JulianDate>; 5]| {
            a.into_iter()
                .zip(b)
                .map(|(a, b)| delta(a, b))
                .fold(0.0_f64, f64::max)
        };
        let change = max_ms(times(old), times(new));
        assert!(change < 1.0, "{name} {change:.6} ms");
        assert!((old.magnitude - new.magnitude).abs() < 1e-8, "{name}");
        assert!((old.obscuration - new.obscuration).abs() < 1e-8, "{name}");
        let ut = eph
            .solve_local_solar_eclipse_ut1(eph.tt_to_ut1(seed).unwrap(), site)
            .unwrap()
            .unwrap();
        assert_eq!(ut.kind, new.kind);
        assert!(
            max_ms(
                times(new).map(|tt| tt.map(|t| eph.tt_to_ut1(t).unwrap())),
                times(ut)
            ) < 1.0
        );
        let [t0, t1] = timings.map(|mut ts| {
            ts.sort_by(f64::total_cmp);
            (ts[3] + ts[4]) * 0.5
        });
        println!("Fixed {name}: legacy {t0:.6} -> {t1:.6} ms, delta {change:.6} ms");
        // C++ clips fixed-event contacts to the horizon, Rust leaves them
        // geometric. Compare fully visible total and annular examples.
        if let Some(cpp) = cpp
            .as_ref()
            .filter(|_| name == "Dallas" || name == "Albuquerque")
        {
            let prefix = format!("FIXED {name} ");
            let line = cpp.lines().find(|l| l.starts_with(&prefix)).unwrap();
            let parts: Vec<_> = line.split_whitespace().collect();
            let stamps = std::array::from_fn(|i| {
                let lane = parts.len() - 10 + 2 * i;
                Some(
                    JulianDate::from_parts(
                        parts[lane].parse().unwrap(),
                        parts[lane + 1].parse().unwrap(),
                    )
                    .unwrap(),
                )
            });
            let cross_ms = max_ms(times(new), stamps);
            println!("Fixed {name}: Rust/C++ delta {cross_ms:.6} ms");
            assert!(cross_ms < 1.0);
        }
    }
    let seed = JulianDate::from_parts(2_460_409, 0.27).unwrap();
    let sydney = GeodeticObserver::wgs84(151.21_f64.to_radians(), (-33.87_f64).to_radians(), 0.0);
    let below_horizon = eph
        .solve_local_solar_eclipse_tt(seed, sydney)
        .unwrap()
        .unwrap();
    let old = eph
        .solve_local_solar_eclipse_using_track(seed, sydney, EclipseModels::default(), false)
        .unwrap()
        .unwrap();
    assert!(below_horizon.sun_altitude_rad < 0.0 && old.sun_altitude_rad < 0.0);
    assert_eq!(below_horizon.kind, old.kind);
    assert!(delta(Some(below_horizon.contacts.c1), Some(old.contacts.c1)) < 1.0);
    assert!(delta(Some(below_horizon.contacts.c4), Some(old.contacts.c4)) < 1.0);

    let no_eclipse = JulianDate::from_parts(2_460_411, 0.27).unwrap();
    assert!(eph
        .solve_local_solar_eclipse_tt(no_eclipse, sydney)
        .unwrap()
        .is_none());
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle"]
fn local_solar_station_track_preserves_grazing_totality() {
    let path = PathBuf::from(std::env::var_os("LOCAL_SOLAR_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    let start = JulianDate::from_jd(2_460_405.0).unwrap();
    let end = JulianDate::from_jd(2_460_413.0).unwrap();
    let options = LocalEclipseVisibilityOptions::default();
    let search = |eph: &mut Ephemeris, lat: f64, mode| {
        let site = GeodeticObserver::wgs84((-96.797_f64).to_radians(), lat.to_radians(), 131.0);
        let Some(LocalSolarEclipseSearchMatch::Visible(event)) = eph
            .search_local_solar_eclipse_direction(
                start,
                end,
                site,
                false,
                options,
                false,
                EclipseModels::default(),
                EclipseSearchDirection::Next,
                mode,
            )
            .unwrap()
        else {
            panic!("expected visible eclipse for latitude {lat}");
        };
        event.geometric
    };
    let (mut inside, mut outside) = (32.7767, 34.0);
    assert_eq!(
        search(&mut eph, inside, StationTrackMode::Exact).kind,
        SolarEclipseKind::Total
    );
    assert_eq!(
        search(&mut eph, outside, StationTrackMode::Exact).kind,
        SolarEclipseKind::Partial
    );
    for _ in 0..19 {
        let mid = (inside + outside) * 0.5;
        match search(&mut eph, mid, StationTrackMode::Exact).kind {
            SolarEclipseKind::Total => inside = mid,
            SolarEclipseKind::Partial => outside = mid,
            kind => panic!("unexpected eclipse type {kind:?}"),
        }
    }
    for (lat, kind) in [
        (inside - 0.0001, SolarEclipseKind::Total),
        (outside + 0.0001, SolarEclipseKind::Partial),
    ] {
        let reference = search(&mut eph, lat, StationTrackMode::Exact);
        let fitted = search(&mut eph, lat, StationTrackMode::PeakAndContacts);
        let observer = GeodeticObserver::wgs84((-96.797_f64).to_radians(), lat.to_radians(), 131.0);
        let fixed = eph
            .solve_local_solar_eclipse_tt(
                JulianDate::from_parts(2_460_409, 0.28).unwrap(),
                observer,
            )
            .unwrap()
            .unwrap();
        assert_eq!(reference.kind, kind);
        assert_eq!(fitted.kind, kind);
        assert_eq!(fixed.kind, kind);
        let maximum = delta(Some(reference.maximum), Some(fitted.maximum));
        let site = Site::new(GeodeticObserver::wgs84(
            (-96.797_f64).to_radians(),
            lat.to_radians(),
            131.0,
        ))
        .unwrap();
        let mut residual_seconds = |t: JulianDate, inner| {
            let models = EclipseModels::default();
            let v = geometry_with_models(&mut eph, &site, t, models)
                .unwrap()
                .contact(inner);
            let a = geometry_with_models(&mut eph, &site, t.add_seconds(-0.5).unwrap(), models)
                .unwrap()
                .contact(inner);
            let b = geometry_with_models(&mut eph, &site, t.add_seconds(0.5).unwrap(), models)
                .unwrap()
                .contact(inner);
            (v / (b - a)).abs()
        };
        for (a, b) in [
            (reference.contacts.c2, fitted.contacts.c2),
            (reference.contacts.c3, fitted.contacts.c3),
        ] {
            if kind == SolarEclipseKind::Total {
                let (a, b) = (a.unwrap(), b.unwrap());
                let old_error_ms = residual_seconds(a, true) * 1e3;
                let new_error_ms = residual_seconds(b, true) * 1e3;
                println!("  inner Δ {:.6} ms, exact residual old/new {old_error_ms:.6}/{new_error_ms:.6} ms",
                    delta(Some(a), Some(b)));
                assert!(new_error_ms < 1.0);
            } else {
                assert_eq!((a, b), (None, None));
            }
        }
        for t in [fixed.contacts.c2, fixed.contacts.c3] {
            if kind == SolarEclipseKind::Total {
                assert!(residual_seconds(t.unwrap(), true) < 0.001);
            } else {
                assert!(t.is_none());
            }
        }
        let contacts = [
            delta(Some(reference.contacts.c1), Some(fitted.contacts.c1)),
            delta(reference.contacts.c2, fitted.contacts.c2),
            delta(reference.contacts.c3, fitted.contacts.c3),
            delta(Some(reference.contacts.c4), Some(fitted.contacts.c4)),
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        println!("local grazing latitude {lat:.10} {kind:?}: peak {maximum:.6} ms, contacts {contacts:.6} ms");
        assert!(maximum < 1.0);
        assert!(delta(Some(reference.contacts.c1), Some(fitted.contacts.c1)) < 1.0);
        assert!(delta(Some(reference.contacts.c4), Some(fitted.contacts.c4)) < 1.0);
    }
}
