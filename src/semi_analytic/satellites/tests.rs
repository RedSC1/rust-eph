use super::*;
use crate::{body_id, register_semi_analytic, Ephemeris, Epoch, Error};

const SYSTEMS: [&System; 4] = [
    &mars::SYSTEM,
    &jupiter::SYSTEM,
    &neptune::SYSTEM,
    &pluto::SYSTEM,
];

// Independent expected NAIF leg IDs, including both physical centers and
// satellites. A mistaken mapping won't just agree with itself in the test.
const LEGS: [(i32, i32); 16] = [
    (401, 499),
    (402, 499),
    (499, 4),
    (501, 599),
    (502, 599),
    (503, 599),
    (504, 599),
    (599, 5),
    (801, 899),
    (899, 8),
    (901, 999),
    (902, 999),
    (903, 999),
    (904, 999),
    (905, 999),
    (999, 9),
];

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

#[test]
fn covers_all_legs_without_extending_models_or_aliasing_primary_centers() {
    let group = "test-semi-analytic-satellite-routes";
    register_semi_analytic(group).unwrap();
    let mut eph = Ephemeris::from_source(group).unwrap();
    for (target, center) in LEGS {
        let model = route(target).unwrap();
        assert_eq!(model.center(), center);
        let (start, end) = model.bounds();
        for tdb in [jd(start), jd(2_451_545.0), jd(end)] {
            let (state, acc) = eph
                .state_at_epoch_with_derivatives::<true>(target, center, Epoch::from_split_jd(tdb))
                .unwrap();
            assert!(state.position_km.iter().any(|p| p.abs() > 0.0));
            assert!(acc.iter().any(|a| a.abs() > 0.0));
            let fast = eph.position_tdb_jd(target, center, tdb).unwrap();
            let ordinary = eph.state_tdb_jd(target, center, tdb).unwrap();
            for i in 0..3 {
                assert!((fast[i] - state.position_km[i]).abs() < 1e-7);
                assert!((ordinary.position_km[i] - state.position_km[i]).abs() < 1e-7);
                assert!((ordinary.velocity_km_s[i] - state.velocity_km_s[i]).abs() < 1e-10);
            }
        }
        for outside in [
            jd(start).add_seconds(-1e-6).unwrap(),
            jd(end).add_seconds(1e-6).unwrap(),
        ] {
            assert!(matches!(eph.state_tdb_jd(target, center, outside),
                             Err(Error::OutOfCoverage(id)) if target == id));
        }
    }
    for system in SYSTEMS {
        let t = jd(2_451_545.0);
        let anchor = eph
            .state_tdb_jd(system.barycenter, body_id::SUN, t)
            .unwrap();
        let correction = eph
            .state_tdb_jd(system.primary, system.barycenter, t)
            .unwrap();
        let primary = eph.state_tdb_jd(system.primary, body_id::SUN, t).unwrap();
        for moon in system.moons {
            let satellite = eph.state_tdb_jd(moon.target, body_id::SUN, t).unwrap();
            let relative = eph.state_tdb_jd(moon.target, system.primary, t).unwrap();
            for i in 0..3 {
                assert!(
                    (primary.position_km[i] - (anchor.position_km[i] + correction.position_km[i]))
                        .abs()
                        < 1e-6
                );
                assert!(
                    (satellite.position_km[i] - (primary.position_km[i] + relative.position_km[i]))
                        .abs()
                        < 2e-6
                );
                assert!(
                    (satellite.velocity_km_s[i]
                        - (primary.velocity_km_s[i] + relative.velocity_km_s[i]))
                        .abs()
                        < 1e-12
                );
            }
        }
        let outside = jd(2_900_000.0);
        assert!(eph
            .state_tdb_jd(system.barycenter, body_id::SUN, outside)
            .is_ok());
        assert!(
            matches!(eph.state_tdb_jd(system.primary, body_id::SUN, outside),
                         Err(Error::OutOfCoverage(id)) if system.primary == id)
        );
    }
}

fn probes(route: Route) -> Vec<JulianDate> {
    let (start, end) = route.bounds();
    let mut epochs = vec![
        jd(start).add_seconds(-1e-6).unwrap(),
        jd(end).add_seconds(1e-6).unwrap(),
    ];
    epochs.extend((0..=256).map(|i| jd(start + (end - start) * f64::from(i) / 256.0)));
    let moons = route.moon.map_or(route.system.moons, std::slice::from_ref);
    for moon in moons {
        let Model::Residual(model) = moon.model else {
            continue;
        };
        for i in 1..model.segments {
            let seam = model.start + i as f64 * model.segment_days;
            let half = model.blend_days / 2.0;
            for edge in [seam - half, seam, seam + half] {
                for dt in [-0.1, 0.0, 0.1] {
                    let t = jd(edge).add_seconds(dt).unwrap();
                    if route.covers(t) {
                        epochs.push(t);
                    }
                }
            }
        }
    }
    epochs.sort_unstable_by(|a, b| {
        let (ad, af) = a.parts();
        let (bd, bf) = b.parts();
        ad.cmp(&bd).then_with(|| af.total_cmp(&bf))
    });
    epochs.dedup();
    epochs
}

#[test]
#[ignore = "requires a local Taiyin satellite oracle"]
fn same_taiyin_satellites_and_primary_corrections() {
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let group = "test-semi-analytic-satellite-oracle";
    register_semi_analytic(group).unwrap();
    let mut eph = Ephemeris::from_source(group).unwrap();
    let oracle = std::env::var_os("RUSTEPH_SATELLITE_ANALYTIC_ORACLE")
        .expect("set RUSTEPH_SATELLITE_ANALYTIC_ORACLE");
    let mut input = String::new();
    let samples = LEGS.map(|(target, center)| {
        let epochs = probes(route(target).unwrap());
        writeln!(input, "{target} {center} {}", epochs.len()).unwrap();
        for &tdb in &epochs {
            let (day, fraction) = tdb.parts();
            writeln!(input, "{day} {fraction:.17e}").unwrap();
        }
        (target, center, epochs)
    });
    let mut child = Command::new(oracle)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "Taiyin oracle exited {}",
        result.status
    );
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(result.stdout).unwrap();
    let mut lines = output.lines();
    let mut validated = 0;
    for (target, center, epochs) in samples {
        let bounds = numbers(lines.next().unwrap());
        let route = route(target).unwrap();
        assert_eq!((bounds[0], bounds[1]), route.bounds());
        let mut worst = [0.0_f64; 3];
        for tdb in epochs {
            let reference = lines.next().unwrap();
            let actual = eph.state_at_epoch_with_derivatives::<true>(
                target,
                center,
                Epoch::from_split_jd(tdb),
            );
            if reference == "out" {
                assert!(matches!(actual, Err(Error::OutOfCoverage(id)) if target == id));
                continue;
            }
            let (state, acc) = actual.unwrap();
            let expected = numbers(reference);
            assert_eq!(expected.len(), 9);
            for (i, xyz) in [state.position_km, state.velocity_km_s, acc]
                .into_iter()
                .enumerate()
            {
                let norm = xyz
                    .into_iter()
                    .zip(&expected[3 * i..3 * i + 3])
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>()
                    .sqrt();
                worst[i] = worst[i].max(norm);
                assert!(
                    norm <= [1e-5, 1e-8, 1e-11][i],
                    "{target}/{center} {tdb:?} derivative order {i}: {norm:e}"
                );
            }
            validated += 1;
        }
        println!("{target}/{center}: {bounds:?}; max [km, km/s, km/s²]: {worst:?}");
    }
    assert!(lines.next().is_none());
    println!("Satellite and center corrections: {validated} states");
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}
