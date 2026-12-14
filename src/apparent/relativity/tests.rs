use super::*;
use std::{
    io::Write,
    process::{Command, Stdio},
};

fn fixture(impact: f64, distance_to_sun_au: f64, source_distance_au: f64) -> (State, State) {
    let x = distance_to_sun_au * AU_KM;
    let l = (source_distance_au + distance_to_sun_au) * AU_KM;
    let s = impact * DEFLECTION_SOLAR_RADIUS_KM / x;
    // The input ray's angular distance has sin(theta)=s. The geometric
    // source is at a finite distance, so q need not equal the raw ray.
    (
        State {
            position_km: [-l, l * s / (1.0 - s * s).sqrt(), 0.0],
            velocity_km_s: [3.0, 31.0, -5.0],
        },
        State {
            position_km: [x, 0.0, 0.0],
            velocity_km_s: [-7.0, 25.0, 2.0],
        },
    )
}

fn deflect_trial(
    incoming: State,
    source: State,
    from_body: State,
    deflector: Deflector,
    model: DeflectionModel,
) -> Result<(Vector, Vector, Vector), Error> {
    let (p, dp, _, _) = unit_rate(incoming.position_km, incoming.velocity_km_s)?;
    let (result, rate) = deflect_from_body(p, dp, source, from_body, deflector, model)?;
    Ok((p, result, rate))
}

fn norm(v: Vector) -> f64 {
    dot(v, v).sqrt()
}

#[test]
fn solar_disk_damps_center_and_retains_the_point_mass_law_outside_the_limb() {
    assert_eq!(
        ApparentCorrections::default().deflection_model,
        DeflectionModel::Erfa
    );
    let shift = |impact| {
        let (p, o) = fixture(impact, 1.0, 1000.0);
        let (raw, bent, _) =
            deflect_trial(p, p, o, Deflector::SUN, DeflectionModel::SolarDisk).unwrap();
        norm(sub(bent, raw)) / crate::frames::ARCSEC
    };
    assert_eq!(shift(0.0), 0.0);
    assert!(shift(0.01) < 0.1);
    assert!(shift(0.5) > shift(0.01));
    assert!(shift(0.5) < shift(1.0));
    assert!((1.5..2.1).contains(&shift(1.0)));
    assert!(shift(1.2) < shift(1.0));
    let (p, o) = fixture(1.2, 1.0, 1000.0);
    assert_eq!(
        deflect_trial(p, p, o, Deflector::SUN, DeflectionModel::SolarDisk).unwrap(),
        deflect_trial(p, p, o, Deflector::SUN, DeflectionModel::Erfa).unwrap(),
    );
    let (p, o) = fixture(0.5, 1.0, 1000.0);
    let jupiter = Deflector {
        body_id: 5,
        schwarzschild_radius_km: 2.819e-3,
        deflection_limit: 1e-9,
    };
    assert_eq!(
        deflect_trial(p, p, o, jupiter, DeflectionModel::SolarDisk).unwrap(),
        deflect_trial(p, p, o, jupiter, DeflectionModel::Erfa).unwrap(),
    );
}

#[test]
fn solar_disk_velocity_contains_the_limb_and_mass_slopes() {
    let h = 0.5;
    let move_state = |state: State, dt: f64| State {
        position_km: add(state.position_km, scale(state.velocity_km_s, dt)),
        ..state
    };
    for impact in [0.1, 0.5, 0.95, 1.01, 1.2] {
        let (s, o) = fixture(impact, 0.78, 1000.0);
        let calc = |dt| {
            deflect_trial(
                move_state(s, dt),
                move_state(s, dt),
                move_state(o, dt),
                Deflector::SUN,
                DeflectionModel::SolarDisk,
            )
            .unwrap()
        };
        let (_, _, derivative) = calc(0.0);
        let centered = scale(sub(calc(h).1, calc(-h).1), 0.5 / h);
        assert!(
            norm(sub(derivative, centered)) < 6e-15,
            "impact {impact}: {derivative:?} vs {centered:?}"
        );
    }
}

#[test]
#[ignore = "requires the separate Taiyin apparent observer oracle"]
fn solar_disk_kernel_matches_taiyin_across_the_limb() {
    let mut cases = Vec::new();
    let mut input = Vec::new();
    for (distance, depth) in [(1.0, 1000.0), (0.78, 2.5), (1.52, 0.3)] {
        for impact in [0.0, 0.01, 0.1, 0.5, 0.95, 0.9999, 1.0001, 1.2, 2.4] {
            let (s, o) = fixture(impact, distance, depth);
            for deflector in [
                Deflector::SUN,
                Deflector {
                    deflection_limit: 4e-5,
                    ..Deflector::SUN
                },
                Deflector {
                    body_id: 5,
                    schwarzschild_radius_km: 2.819e-3,
                    deflection_limit: 1e-9,
                },
            ] {
                for model in [DeflectionModel::Erfa, DeflectionModel::SolarDisk] {
                    let (_, position, rate) = deflect_trial(s, s, o, deflector, model).unwrap();
                    write!(
                        &mut input,
                        "{} {:.17e} {:.17e}",
                        model.taiyin_id(),
                        deflector.schwarzschild_radius_km,
                        deflector.deflection_limit
                    )
                    .unwrap();
                    for state in [s, o, s] {
                        for x in state.position_km.into_iter().chain(state.velocity_km_s) {
                            write!(&mut input, " {x:.17e}").unwrap();
                        }
                    }
                    writeln!(&mut input).unwrap();
                    cases.push(((distance, depth, impact, deflector, model), position, rate));
                }
            }
        }
    }
    let mut oracle = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg("--solar-disk-kernel")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&input));
    let result = oracle.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(result.status.success(), "C++ {}", result.status);
    let output = String::from_utf8(result.stdout).unwrap();
    assert_eq!(output.lines().count(), cases.len());
    let mut max_pos = 0.0_f64;
    let mut max_rate = 0.0_f64;
    for ((label, position, rate), line) in cases.iter().zip(output.lines()) {
        let x = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect::<Vec<f64>>();
        assert_eq!(x.len(), 6);
        let (p, dp, _, _) =
            unit_rate(x[..3].try_into().unwrap(), x[3..].try_into().unwrap()).unwrap();
        let pos_err = norm(sub(p, *position));
        let rate_err = norm(sub(dp, *rate));
        // Near the axis both 1+q·e (point mass) and 1-(p·e)^2 (disc)
        // amplify a one-ULP normalization difference between AU and km.
        let position_floor = if label.2 <= 0.01 { 1.5e-13 } else { 5e-15 };
        assert!(pos_err < position_floor, "{label:?} position: {pos_err}");
        // At exact alignment, AU and km normalization can put p·e one
        // ULP apart from ±1. sqrt(1-(p·e)^2) then changes by ~1.5e-8.
        let rate_floor = if label.2 == 0.0 { 1e-13 } else { 2e-15 };
        assert!(rate_err < rate_floor, "{label:?} rate: {rate_err}");
        max_pos = max_pos.max(pos_err);
        max_rate = max_rate.max(rate_err);
    }
    println!(
        "{} synthetic cases: max {max_pos:.3e} rad / {max_rate:.3e} rad/s",
        cases.len()
    );
}
