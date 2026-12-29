use super::*;
use crate::{register_orbit, register_semi_analytic, Ephemeris, Error};

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

#[test]
fn remote_new_moon() {
    let group = "test-remote-new-moon";
    register_semi_analytic(group).unwrap();
    let mut eph = Ephemeris::from_source(group).unwrap();
    let root = eph
        .search_lunar_phase_ut1(jd(5337041.0), jd(5337042.0), crate::LunarPhase::NewMoon)
        .unwrap()
        .unwrap();
    let tt = eph.ut1_to_tt(root).unwrap();
    let frame = crate::ApparentFrame::TrueEclipticOfDate;
    let mut angle = |time| {
        eph.apparent_tt_in_frame(301, time, frame)
            .unwrap()
            .longitude_rad
            - eph
                .apparent_tt_in_frame(SUN, time, frame)
                .unwrap()
                .longitude_rad
    };
    let samples: Vec<_> = (-32..=32)
        .map(|i| {
            angle(
                tt.add_seconds(f64::from(i) * 86400.0 / (1u64 << 30) as f64)
                    .unwrap(),
            )
        })
        .collect();
    let jump = samples
        .windows(2)
        .map(|v| (v[1] - v[0]).abs())
        .fold(0.0, f64::max);
    // Taiyin C++ 3e8e223, semi-analytic, UT1. Also check the range
    // search used by calendar clients, not just the single-root solver.
    let expected = JulianDate::from_parts(5337041, 0.23856712505721).unwrap();
    assert!(root.seconds_since(expected).abs() < 0.001);
    let crossings = eph
        .search_lunar_phase_crossings_ut1(0.0, jd(5337040.0), jd(5337043.0), None)
        .unwrap();
    assert_eq!(crossings.len(), 1);
    assert!(crossings[0].seconds_since(expected).abs() < 0.001);
    assert!(samples[0] < 0.0 && samples[64] > 0.0);
    assert!(samples.windows(2).all(|v| v[1] > v[0]));
    assert!(jump < 5e-10);
}

#[test]
fn explicit_mount_checks_coverage_and_does_not_substitute_other_bodies() {
    let group = "test-semi-analytic-standalone";
    register_semi_analytic(group).unwrap();
    assert!(register_semi_analytic(group).is_err());
    let mut eph = Ephemeris::from_source(group).unwrap();
    assert_eq!(eph.default_source(), Some(group));
    assert_eq!(eph.lunar_tidal_acceleration(), -25.936);

    for target in [1, 2, 3, 4, 5, 6, 7, 8, 9, 399] {
        for t in [jd(-470_455.0), jd(2_451_545.0), jd(5_373_545.0)] {
            let s = eph.state_tdb_jd(target, SUN, t).unwrap();
            let reverse = eph.state_tdb_jd(SUN, target, t).unwrap();
            assert_eq!(s.position_km, reverse.position_km.map(|x| -x));
            assert_eq!(s.velocity_km_s, reverse.velocity_km_s.map(|x| -x));
            let p = eph.position_tdb_jd(target, SUN, t).unwrap();
            for (a, b) in p.into_iter().zip(s.position_km) {
                assert!((a - b).abs() < 1e-5);
            }
        }
        for t in [
            jd(-470_455.0).add_seconds(-0.000_001).unwrap(),
            jd(5_373_545.0).add_seconds(0.000_001).unwrap(),
        ] {
            assert!(matches!(
                eph.state_tdb_jd(target, SUN, t),
                Err(Error::OutOfCoverage(id)) if id == target
            ));
        }
    }
    for target in [199, crate::body_id::TITAN] {
        assert!(matches!(
            eph.state_tdb_jd(target, SUN, jd(2_451_545.0)),
            Err(Error::MissingTarget(id)) if id == target
        ));
    }
    #[cfg(not(feature = "analytic-satellites"))]
    for target in [
        401, 402, 499, 501, 502, 503, 504, 599, 801, 899, 901, 902, 903, 904, 905, 999,
    ] {
        assert!(matches!(
            eph.state_tdb_jd(target, SUN, jd(2_451_545.0)),
            Err(Error::MissingTarget(id)) if id == target
        ));
    }
    for target in [
        SUN,
        crate::body_id::EARTH,
        crate::body_id::EMB,
        crate::body_id::PLUTO_BARYCENTER,
    ] {
        for t in [jd(-470_455.0), jd(5_373_545.0)] {
            let (state, acceleration) = eph
                .state_at_epoch_with_derivatives::<true>(target, 0, crate::Epoch::from_split_jd(t))
                .unwrap();
            assert!(state.position_km.into_iter().all(f64::is_finite));
            assert!(state.velocity_km_s.into_iter().all(f64::is_finite));
            assert!(acceleration.into_iter().all(f64::is_finite));
        }
        for t in [
            jd(-470_455.0).add_seconds(-0.000_001).unwrap(),
            jd(5_373_545.0).add_seconds(0.000_001).unwrap(),
        ] {
            assert!(
                matches!(eph.state_tdb_jd(target, 0, t), Err(Error::OutOfCoverage(id)) if id == target)
            );
        }
    }
    let tt = jd(2_451_545.0);
    assert!(eph.apparent_ecliptic_tt_with_longitude_rate(4, tt).is_ok());
    assert!(eph.apparent_tt(301, tt).is_ok());
    assert!((350_000.0..420_000.0).contains(&eph.apparent_tt(301, tt).unwrap().distance_km));
    let end = jd(5_373_545.0).add_seconds(0.000_001).unwrap();
    assert!(matches!(
        eph.state_tdb_jd(301, 399, end),
        Err(Error::OutOfCoverage(301))
    ));
    // The start state exists, but light time can require an earlier state.
    assert!(matches!(
        eph.apparent_tt(SUN, jd(-470_455.0).add_seconds(5.).unwrap()),
        Err(Error::OutOfCoverage(SUN))
    ));
}

#[test]
fn supplementing_a_source_keeps_snapshot_and_ambiguity_rules() {
    let group = "test-semi-analytic-mixed";
    register_semi_analytic(group).unwrap();
    let mut eph = Ephemeris::from_source(group).unwrap();
    let t = jd(2_451_545.5);
    let heliocentric = eph.state_tdb_jd(4, SUN, t).unwrap();
    register_orbit(
        group,
        900_401,
        SUN,
        (jd(2_451_545.0), jd(2_451_546.0)),
        |_| Ok([100_000_000.0, 0.0, 0.0]),
        |_| Ok([0.0, 30.0, 0.0]),
    )
    .unwrap();
    assert!(matches!(
        eph.state_tdb_jd(4, 900_401, t),
        Err(Error::MissingTarget(_))
    ));
    eph.set_default(group).unwrap();
    let relative = eph.state_tdb_jd(4, 900_401, t).unwrap();
    assert_eq!(
        relative.position_km[0],
        heliocentric.position_km[0] - 100_000_000.0
    );
    assert_eq!(
        relative.velocity_km_s[1],
        heliocentric.velocity_km_s[1] - 30.0
    );

    register_orbit(group, 4, SUN, (t, t), |_| Ok([0.0; 3]), |_| Ok([0.0; 3])).unwrap();
    eph.set_default(group).unwrap();
    assert!(matches!(
        eph.state_tdb_jd(4, SUN, t),
        Err(Error::AmbiguousTarget(4))
    ));
    let next = t.add_seconds(1.0).unwrap();
    assert!(eph.state_tdb_jd(4, SUN, next).is_ok());
}

#[test]
fn cached_builtin_sun_does_not_hide_source_switches_or_ambiguity() {
    let builtin = "test-sun-cache-builtin";
    let other = "test-sun-cache-explicit-orbit";
    register_semi_analytic(builtin).unwrap();
    let t = jd(2_451_545.0);
    let add_sun = |id| {
        register_orbit(
            id,
            SUN,
            0,
            (t, t),
            |_| Ok([42.0, 0.0, 0.0]),
            |_| Ok([0.0; 3]),
        )
        .unwrap();
    };
    add_sun(other);
    let mut eph = Ephemeris::from_source(builtin).unwrap();
    let frozen = eph.state_tdb_jd(SUN, 0, t).unwrap();
    assert_ne!(frozen.position_km, [42.0, 0.0, 0.0]);
    assert_eq!(
        eph.state_from(other, SUN, 0, t).unwrap().position_km,
        [42.0, 0.0, 0.0]
    );
    eph.set_default(other).unwrap();
    assert_eq!(
        eph.state_tdb_jd(SUN, 0, t).unwrap().position_km,
        [42.0, 0.0, 0.0]
    );
    assert_eq!(eph.state_from(builtin, SUN, 0, t).unwrap(), frozen);
    add_sun(builtin);
    eph.set_default(builtin).unwrap();
    assert!(matches!(
        eph.state_tdb_jd(SUN, 0, t),
        Err(Error::AmbiguousTarget(SUN))
    ));
}

#[test]
fn parallel_instances_keep_separate_sun_caches() {
    let group = "test-sun-cache-parallel";
    register_semi_analytic(group).unwrap();
    let mut reference = Ephemeris::from_source(group).unwrap();
    let epochs = [jd(2_451_545.0), jd(250_000.125), jd(4_500_000.625)];
    let expected = epochs.map(|t| reference.state_tdb_jd(SUN, 0, t).unwrap());
    std::thread::scope(|scope| {
        for first in 0..3 {
            scope.spawn(move || {
                let mut eph = Ephemeris::from_source(group).unwrap();
                for i in 0..9 {
                    let slot = (first + i) % epochs.len();
                    assert_eq!(
                        eph.state_tdb_jd(SUN, 0, epochs[slot]).unwrap(),
                        expected[slot]
                    );
                }
            });
        }
    });
}

#[test]
fn analytic_derivatives_agree_with_local_finite_differences() {
    for model in coefficients::MODELS {
        let model = Route::Planet(model);
        for epoch in [1_000_001.25, 2_451_545.0, 5_000_002.75] {
            let t = jd(epoch);
            let (state, acceleration) = model.evaluate::<true>(t, true);
            let (left, _) = model.evaluate::<false>(t.add_seconds(-32.0).unwrap(), true);
            let (right, _) = model.evaluate::<false>(t.add_seconds(32.0).unwrap(), true);
            for i in 0..3 {
                let v = (right.position_km[i] - left.position_km[i]) / 64.0;
                let a = (right.velocity_km_s[i] - left.velocity_km_s[i]) / 64.0;
                assert!((v - state.velocity_km_s[i]).abs() < 2e-4);
                assert!((a - acceleration[i]).abs() < 2e-10);
            }
        }
    }
}

#[test]
#[ignore = "needs the original Taiyin test oracle and full DE441 BSP"]
fn matches_taiyin_and_measures_against_de441() {
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let oracle =
        std::env::var_os("RUSTEPH_SEMI_ANALYTIC_ORACLE").expect("set RUSTEPH_SEMI_ANALYTIC_ORACLE");
    let mut reference = Ephemeris::load_spk(bsp, crate::JplRelease::De441).unwrap();
    let group = "test-semi-analytic-taiyin-oracle";
    register_semi_analytic(group).unwrap();
    let mut eph = Ephemeris::from_source(group).unwrap();
    let modern = (0..401).map(|i| jd(2_451_545.0 + 365.25 * (-400.0 + 600.0 * i as f64 / 400.0)));
    let long = (0..1201).map(|i| jd(-470_455.0 + 5_844_000.0 * i as f64 / 1200.0));
    let seams = [
        625_295.0,
        628_947.5,
        2_813_142.5,
        2_816_795.0,
        2_451_545.0 - 410.0 * 365.25,
        2_451_545.0 - 400.0 * 365.25,
        2_451_545.0 + 200.0 * 365.25,
        2_451_545.0 + 210.0 * 365.25,
    ]
    .into_iter()
    .flat_map(|j| [-0.1, 0.0, 0.1].map(|dt| jd(j).add_seconds(dt).unwrap()));
    let epochs: Vec<_> = modern.chain(long).chain(seams).collect();
    let targets = coefficients::MODELS.iter().map(|m| m.target).chain([
        crate::body_id::EMB,
        crate::body_id::PLUTO_BARYCENTER,
        10,
        301,
    ]);
    let mut input = String::new();
    for target in targets.clone() {
        for &epoch in &epochs {
            let (day, fraction) = epoch.parts();
            writeln!(input, "{target} {day} {fraction:.17e}").unwrap();
        }
    }
    let mut child = Command::new(oracle)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = child.wait_with_output().unwrap();
    assert!(result.status.success());
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(result.stdout).unwrap();
    let mut lines = output.lines();
    let mut max_port = [0.0_f64; 3];

    let norm = |d: [f64; 3]| d.into_iter().map(|x| x * x).sum::<f64>().sqrt();
    for target in targets {
        let mut errors = [[0.0; 3]; 2];
        let mut target_max = [0.0_f64; 3];
        let center = match target {
            10 => 0,
            301 => 399,
            _ => SUN,
        };
        for (i, &epoch) in epochs.iter().enumerate() {
            let expected: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|part| part.parse().unwrap())
                .collect();
            assert_eq!(expected.len(), 9);
            let (state, acceleration) = eph
                .state_at_epoch_with_derivatives::<true>(
                    target,
                    center,
                    crate::Epoch::from_split_jd(epoch),
                )
                .unwrap();
            for (component, actual) in [state.position_km, state.velocity_km_s, acceleration]
                .into_iter()
                .enumerate()
            {
                let difference = norm(std::array::from_fn(|j| {
                    actual[j] - expected[3 * component + j]
                }));
                max_port[component] = max_port[component].max(difference);
                target_max[component] = target_max[component].max(difference);
                assert!(
                    difference <= [1e-4, 1e-9, 1e-13][component],
                    "{target} {epoch:?} component {component}: {difference:e}",
                );
            }

            if i >= 1602 {
                continue;
            } // seam probes are not part of the RMS grids
            let jpl = reference.state_tdb_jd(target, center, epoch).unwrap();
            let p = state.position_km;
            let q = jpl.position_km;
            let pos = norm(std::array::from_fn(|j| p[j] - q[j]));
            let vel = norm(std::array::from_fn(|j| {
                state.velocity_km_s[j] - jpl.velocity_km_s[j]
            }));
            let angle = norm(crate::frames::cross(p, q))
                .atan2(crate::frames::dot(p, q))
                .to_degrees()
                * 3600.0;
            let sum = &mut errors[usize::from(i >= 401)];
            for (total, v) in sum.iter_mut().zip([pos, vel, angle]) {
                *total += v * v;
            }
        }
        let modern = errors[0].map(|sum| (sum / 401.0).sqrt());
        let long = errors[1].map(|sum| (sum / 1201.0).sqrt());
        println!("{target} DE441 RMS [km, km/s, arcsec]: modern {modern:?}, long {long:?}",);
        println!(
            "{target} Taiyin max [km, km/s, km/s²] over {} epochs: {target_max:?}",
            epochs.len(),
        );
    }
    assert!(lines.next().is_none());
    println!("Taiyin max differences [km, km/s, km/s²]: {max_port:?}");
}
