use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rust_eph::{
    register_orbit, ApparentCorrections, ApparentFrame, DeflectionModel, Deflector, Ephemeris,
    Error, JplRelease, JulianDate, NutationModel, PrecessionModel,
};

const DEFLECTORS: [Deflector; 2] = [
    Deflector::SUN,
    Deflector {
        body_id: 5,
        schwarzschild_radius_km: 2.819e-3,
        deflection_limit: 1e-9,
    },
];

fn de441(shard: &Path) -> Ephemeris {
    Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mercury", "venus", "mars", "jupiter"]
            .map(|name| shard.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap()
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin apparent observer oracle"]
fn multi_deflection_and_shapiro_match_taiyin() {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = de441(&shard);
    let mut oracle = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg(shard)
        .arg("--relativity")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let mut results = Vec::new();
    let mut delay_gain = 0.0_f64;
    for jd in [2451545.0, 2460409.263, 2460399.5, 2390000.25] {
        let tt = JulianDate::from_jd(jd).unwrap();
        let (day, fraction) = tt.parts();
        for (target, observer) in [(301, 399), (2, 399), (5, 399), (4, 2), (10, 399)] {
            let default = eph
                .apparent_from_body_tt(target, observer, tt, ApparentFrame::Icrf)
                .unwrap();
            let solar = eph
                .apparent_from_body_tt_with_corrections(
                    target,
                    observer,
                    tt,
                    ApparentFrame::Icrf,
                    ApparentCorrections::default(),
                )
                .unwrap();
            assert_eq!(solar, default);
            let mut delays = [0.0; 2];
            for shapiro in [false, true] {
                let options = ApparentCorrections {
                    deflectors: &DEFLECTORS,
                    shapiro_delay: shapiro,
                    ..Default::default()
                };
                let result = eph
                    .apparent_from_body_tt_with_corrections(
                        target,
                        observer,
                        tt,
                        ApparentFrame::Icrf,
                        options,
                    )
                    .unwrap();
                let mode = usize::from(shapiro);
                delays[mode] = result.light_time_seconds;
                writeln!(stdin, "{target} {observer} 0 {day} {fraction:.17} {mode}").unwrap();
                results.push(result.position_km);
            }
            delay_gain = delay_gain.max(delays[1] - delays[0]);
            assert!(delays[1] >= delays[0]);
        }
    }
    drop(stdin);
    let out = oracle.wait_with_output().unwrap();
    assert!(out.status.success(), "Taiyin status {}", out.status);
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(text.lines().count(), results.len());
    let mut maximum = 0.0_f64;
    for (line, rust) in text.lines().zip(&results) {
        let cpp: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(cpp.len(), 3);
        let error = rust
            .iter()
            .zip(cpp)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(error < 0.0003, "{error} km");
        maximum = maximum.max(error);
    }
    assert!(
        delay_gain > 1e-6,
        "Shapiro actually changes the travel time"
    );
    println!(
        "{} apparent places, max position error {:.3e} km; max Shapiro gain {:.3e} s",
        results.len(),
        maximum,
        delay_gain
    );
    let bad = [Deflector::SUN, Deflector::SUN];
    assert!(matches!(
        eph.apparent_tt_with_corrections(
            2,
            JulianDate::from_jd(2451545.0).unwrap(),
            ApparentFrame::Icrf,
            ApparentCorrections {
                deflectors: &bad,
                ..Default::default()
            }
        ),
        Err(Error::InvalidApparentCorrections)
    ));
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin apparent observer oracle"]
fn analytic_velocity_with_deflection_and_shapiro_matches_taiyin() {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = de441(&shard);
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let mut oracle = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg(shard)
        .arg("--relativity-speed")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut request = Vec::new();
    let mut results = Vec::new();
    let mut shapiro_velocity_change = 0.0_f64;
    let mut mars_station = Vec::new();
    let mut sun_wrap = Vec::new();
    for jd in [
        2_390_000.25,
        2_451_545.0,
        2_459_880.5,
        2_459_885.5,
        2_460_388.5,
        2_460_391.5,
        2_460_409.263,
    ] {
        let tt = JulianDate::from_jd(jd).unwrap();
        let (day, fraction) = tt.parts();
        for (target, observer) in [(301, 399), (2, 399), (5, 399), (4, 2), (4, 399), (10, 399)] {
            let (_, default_rate) = eph
                .apparent_ecliptic_from_body_tt_with_longitude_rate(target, observer, tt)
                .unwrap();
            let (_, configured_rate) = eph
                .apparent_ecliptic_from_body_tt_with_longitude_rate_and_corrections(
                    target,
                    observer,
                    tt,
                    ApparentCorrections::default(),
                )
                .unwrap();
            assert!((default_rate - configured_rate).abs() < 1e-14);
            let mut uncorrected = [0.0; 3];
            for shapiro in [false, true] {
                let options = ApparentCorrections {
                    deflectors: &DEFLECTORS,
                    shapiro_delay: shapiro,
                    ..Default::default()
                };
                let state = eph
                    .apparent_state_from_body_tt_with_corrections(target, observer, tt, options)
                    .unwrap();
                if shapiro {
                    shapiro_velocity_change =
                        shapiro_velocity_change.max(separation(&state.velocity_km_s, &uncorrected));
                } else {
                    uncorrected = state.velocity_km_s;
                }
                let pos_only = eph
                    .apparent_from_body_tt_with_corrections(
                        target,
                        observer,
                        tt,
                        ApparentFrame::Icrf,
                        options,
                    )
                    .unwrap();
                assert!(separation(&state.position_km, &pos_only.position_km) < 1e-6);
                let (place, rate) = eph
                    .apparent_ecliptic_from_body_tt_with_longitude_rate_and_corrections(
                        target, observer, tt, options,
                    )
                    .unwrap();
                if shapiro
                    && target == 4
                    && observer == 399
                    && (2_459_880.5..=2_459_885.5).contains(&jd)
                {
                    mars_station.push(rate);
                }
                if shapiro && target == 10 && (2_460_388.5..=2_460_391.5).contains(&jd) {
                    sun_wrap.push(place.longitude_rad.to_degrees());
                }
                let mode = usize::from(shapiro);
                writeln!(request, "{target} {observer} 0 {day} {fraction:.17} {mode}").unwrap();
                writeln!(request, "{target} {observer} 2 {day} {fraction:.17} {mode}").unwrap();
                results.push((target, observer, jd, mode, state, place.position_km, rate));
            }
        }
    }
    assert!(mars_station[0] * mars_station[1] < 0.0, "{mars_station:?}");
    assert!(sun_wrap[0] > 358.0 && sun_wrap[1] < 3.0, "{sun_wrap:?}");
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&request));
    let out = oracle.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(out.status.success(), "Taiyin status {}", out.status);
    let data = String::from_utf8(out.stdout).unwrap();
    let mut lines = data.lines();
    let mut max_position = 0.0_f64;
    let mut max_speed = 0.0_f64;
    let mut max_rate = 0.0_f64;
    for (target, observer, jd, mode, state, ecliptic, rate) in &results {
        let read = |line: &str| -> Vec<f64> {
            line.split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect()
        };
        let cpp_icrf = read(lines.next().unwrap());
        let cpp_ecliptic = read(lines.next().unwrap());
        assert_eq!(cpp_icrf.len(), 6);
        assert_eq!(cpp_ecliptic.len(), 7);
        let position_error = separation(&state.position_km, &cpp_icrf[..3])
            .max(separation(ecliptic, &cpp_ecliptic[..3]));
        let speed_error = separation(&state.velocity_km_s, &cpp_icrf[3..]);
        let rate_error = (rate - cpp_ecliptic[6]).abs();
        let label = (target, observer, jd, mode);
        assert!(
            position_error < 3e-4,
            "{label:?}: position {position_error} km"
        );
        assert!(speed_error < 1e-8, "{label:?}: velocity {speed_error} km/s");
        assert!(rate_error < 2e-10, "{label:?}: rate {rate_error} rad/day");
        max_position = max_position.max(position_error);
        max_speed = max_speed.max(speed_error);
        max_rate = max_rate.max(rate_error);
    }
    assert!(lines.next().is_none());
    assert!(
        shapiro_velocity_change > max_speed,
        "comparison must resolve the Shapiro speed contribution"
    );
    println!(
        "{} cases, max {:.3e} km / {:.3e} km/s / {:.3e} rad/day; largest Shapiro speed contribution {:.3e} km/s",
        results.len(), max_position, max_speed, max_rate, shapiro_velocity_change,
    );
}

fn separation(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin apparent observer oracle"]
fn solar_disk_positions_and_speeds_match_taiyin_on_de441() {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = de441(&shard);
    let mut input = Vec::new();
    let mut expected = Vec::new();
    let mut max_effect = 0.0_f64;
    let mut max_speed_effect = 0.0_f64;
    let mut changed = 0;
    // Sample behind the Sun (Venus superior conjunction and its shoulders),
    // in front (Mercury transit), a non-Earth observer, and the Sun itself.
    for (jd, target, observer) in [
        (2_460_465.1458, 2, 399),
        (2_460_466.015, 2, 399),
        (2_460_466.1458, 2, 399),
        (2_460_466.29, 2, 399),
        (2_460_467.1458, 2, 399),
        (2_457_546.4167, 2, 399),
        (2_458_799.1389, 1, 399),
        (2_460_409.263, 301, 399),
        (2_460_466.1458, 2, 4),
        (2_460_466.1458, 10, 399),
    ] {
        let tt = JulianDate::from_jd(jd).unwrap();
        let (day, fraction) = tt.parts();
        for shapiro in [false, true] {
            let mut point_mass: Option<([f64; 3], [f64; 3], f64)> = None;
            for model in [DeflectionModel::Erfa, DeflectionModel::SolarDisk] {
                let corrections = ApparentCorrections {
                    deflectors: &DEFLECTORS,
                    shapiro_delay: shapiro,
                    deflection_model: model,
                };
                let place = eph
                    .apparent_from_body_tt_with_corrections(
                        target,
                        observer,
                        tt,
                        ApparentFrame::Icrf,
                        corrections,
                    )
                    .unwrap();
                let state = eph
                    .apparent_state_from_body_tt_with_corrections(target, observer, tt, corrections)
                    .unwrap();
                assert!(separation(&place.position_km, &state.position_km) < 1e-6);
                if let Some((p, v, delay)) = point_mass {
                    assert_eq!(delay, place.light_time_seconds);
                    let effect = separation(&p, &state.position_km);
                    let speed_effect = separation(&v, &state.velocity_km_s);
                    max_effect = max_effect.max(effect);
                    max_speed_effect = max_speed_effect.max(speed_effect);
                    changed += usize::from(effect > 0.001);
                    if target == 10 || target == 1 {
                        assert_eq!(effect, 0.0, "no self-deflection or lensing through the disc for a foreground transit");
                        assert_eq!(speed_effect, 0.0);
                    }
                } else {
                    point_mass = Some((
                        state.position_km,
                        state.velocity_km_s,
                        place.light_time_seconds,
                    ));
                }
                let mode = usize::from(shapiro);
                writeln!(
                    input,
                    "{target} {observer} 0 {day} {fraction:.17e} {mode} {}",
                    model.taiyin_id()
                )
                .unwrap();
                expected.push(((jd, target, observer, mode, model), state));
            }
        }
    }
    let mut oracle = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg(shard)
        .arg("--solar-disk")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let out = oracle.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(out.status.success(), "Taiyin status {}", out.status);
    let output = String::from_utf8(out.stdout).unwrap();
    assert_eq!(output.lines().count(), expected.len());
    let (mut max_position, mut max_velocity) = (0.0_f64, 0.0_f64);
    for ((label, state), cpp) in expected.iter().zip(output.lines()) {
        let cpp: Vec<f64> = cpp.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(cpp.len(), 6);
        let dp = separation(&state.position_km, &cpp[..3]);
        let dv = separation(&state.velocity_km_s, &cpp[3..]);
        assert!(dp < 3e-4, "{label:?}: {dp:e} km");
        assert!(dv < 1e-8, "{label:?}: {dv:e} km/s");
        max_position = max_position.max(dp);
        max_velocity = max_velocity.max(dv);
    }
    assert!(changed >= 2 && max_effect > 1.0 && max_speed_effect > 1e-7,
        "test must exercise the disc rather than just the point-mass path: {changed} {max_effect} {max_speed_effect}");
    println!(
        "{} DE441 states, {changed} changed: max {max_position:.3e} km / {max_velocity:.3e} km/s",
        expected.len()
    );
}

#[test]
fn corrected_velocity_propagates_moving_deflectors_without_acceleration_fallback() {
    const GROUP: &str = "analytic_relativity_mock_orbits";
    let tt = JulianDate::from_jd(2_451_545.0).unwrap();
    let coverage = (
        tt.add_seconds(-10_000.0).unwrap(),
        tt.add_seconds(10_000.0).unwrap(),
    );
    for (id, position, velocity) in [
        (10, [1.0e8, 1.0e7, 1.0e7], [-18.0, 23.0, 9.0]),
        (5, [2.0e8, -1.0e7, 2.0e7], [12.0, -16.0, -4.0]),
        (4, [3.0e8, 1.5e7, 2.0e7], [-1.0, 30.0, 2.0]),
    ] {
        register_orbit(
            GROUP,
            id,
            0,
            coverage,
            move |tdb| {
                Ok(std::array::from_fn(|i| {
                    position[i] + velocity[i] * tdb.seconds_since(tt)
                }))
            },
            move |_| Ok(velocity),
        )
        .unwrap();
    }
    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    // Amplify the delay in the synthetic geometry so this test distinguishes
    // the analytic Shapiro contribution from the independent differencing check.
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 100_000.0,
            deflection_limit: 1e-6,
        },
    ];
    let mut velocities = Vec::new();
    for shapiro_delay in [false, true] {
        let opts = ApparentCorrections {
            deflectors: &deflectors,
            shapiro_delay,
            ..Default::default()
        };
        let state = eph
            .apparent_state_from_body_tt_with_corrections(4, 0, tt, opts)
            .unwrap();
        let h = 4.0;
        let before = eph
            .apparent_from_body_tt_with_corrections(
                4,
                0,
                tt.add_seconds(-h).unwrap(),
                ApparentFrame::Icrf,
                opts,
            )
            .unwrap();
        let after = eph
            .apparent_from_body_tt_with_corrections(
                4,
                0,
                tt.add_seconds(h).unwrap(),
                ApparentFrame::Icrf,
                opts,
            )
            .unwrap();
        let reference: [_; 3] =
            std::array::from_fn(|i| (after.position_km[i] - before.position_km[i]) / (2.0 * h));
        assert!(separation(&reference, &state.velocity_km_s) < 1e-7);
        velocities.push(state.velocity_km_s);
    }
    let speed_change = separation(&velocities[0], &velocities[1]);
    assert!(
        speed_change > 1e-6,
        "synthetic Shapiro effect: {speed_change} km/s"
    );
    assert!(matches!(
        eph.apparent_state_from_body_tt_with_corrections(4, 5, tt, ApparentCorrections::default()),
        Err(Error::CustomOrbitNeedsAcceleration(5))
    ));
    let missing = [Deflector {
        body_id: 12345,
        ..Deflector::SUN
    }];
    assert!(matches!(
        eph.apparent_state_from_body_tt_with_corrections(
            4,
            0,
            tt,
            ApparentCorrections {
                deflectors: &missing,
                shapiro_delay: true,
                ..Default::default()
            }
        ),
        Err(Error::MissingTarget(12345))
    ));
}
