use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use rust_eph::{load_with_options, Ephemeris, Error, FileType, JplRelease, LoadOptions};

#[test]
#[ignore = "needs the full DE441 BSP and a locally built Taiyin oracle"]
fn same_bsp_as_taiyin() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let oracle = std::env::var_os("TAIYIN_ORACLE").expect("set TAIYIN_ORACLE");
    let mut luna = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let group = "de441_bsp_oracle";
    load_with_options(&bsp, FileType::Spk, LoadOptions { id: Some(group) }).unwrap();
    let mut named = Ephemeris::from_source(group).unwrap();
    const START: f64 = -479_654_827_200.0;
    const SEAM: f64 = -960_120_000.0;
    const END: f64 = 479_387_937_600.0;
    let mut epochs = vec![
        START,
        START + 0.125,
        SEAM - 0.125,
        SEAM,
        SEAM + 0.125,
        -0.125,
        0.0,
        0.125,
        END - 0.125,
        END,
    ];
    for i in 0..256 {
        // Broad coverage plus non-grid offsets; same exact ET for both solvers.
        let fraction = (i as f64 + 0.736) / 256.0;
        epochs.push(START + ((END - START) * fraction * 8.0).round() / 8.0);
    }
    for days in [4., 8., 16., 32., 64.] {
        let seam = SEAM + days * 86400.0 * 17000.0;
        epochs.extend([seam - 0.125, seam, seam + 0.125]);
    }
    let pairs = [
        (1, 0),
        (2, 0),
        (3, 0),
        (4, 0),
        (5, 0),
        (6, 0),
        (7, 0),
        (8, 0),
        (9, 0),
        (10, 0),
        (199, 0),
        (299, 10),
        (301, 3),
        (399, 3),
        (301, 399),
        (399, 301),
        (4, 399),
        (9, 399),
    ];
    let queries: Vec<_> = epochs
        .iter()
        .flat_map(|&et| pairs.map(|(t, c)| (t, c, et)))
        .collect();
    let mut input = String::new();
    for &(t, c, et) in &queries {
        writeln!(input, "{t} {c} {et:.17e}").unwrap();
    }
    let mut child = Command::new(oracle)
        .arg(&bsp)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    let result = String::from_utf8(result.stdout).unwrap();
    assert_eq!(result.lines().count(), queries.len());

    let mut max_position = 0.0_f64;
    let mut max_velocity = 0.0_f64;
    for (&(target, center, et), line) in queries.iter().zip(result.lines()) {
        let expected: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(expected.len(), 6);
        assert!(expected.iter().all(|x| x.is_finite()));
        let state = luna
            .state(target, center, et)
            .unwrap_or_else(|e| panic!("{target} relative to {center} at {et}: {e}"));
        let named_state = named
            .state(target, center, et)
            .unwrap_or_else(|e| panic!("named {target} relative to {center} at {et}: {e}"));
        assert_eq!(
            named_state.position_km, state.position_km,
            "{target} relative to {center} at {et}"
        );
        assert_eq!(
            named_state.velocity_km_s, state.velocity_km_s,
            "{target} relative to {center} at {et}"
        );
        let norm = |values: [f64; 3], offset: usize| {
            (0..3)
                .map(|i| (values[i] - expected[offset + i]).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        let p = norm(state.position_km, 0);
        let v = norm(state.velocity_km_s, 3);
        max_position = max_position.max(p);
        max_velocity = max_velocity.max(v);
        assert!(
            p <= 5e-6 && v <= 5e-10,
            "{target} relative to {center} at {et}: {p:e} km, {v:e} km/s"
        );
    }
    println!(
        "{} states: max position {max_position:.6e} km, max velocity {max_velocity:.6e} km/s",
        queries.len()
    );
    assert!(matches!(
        luna.state(499, 0, 0.0),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        luna.state(4, 0, START - 1.0),
        Err(Error::OutOfCoverage(4))
    ));
    assert!(matches!(
        luna.state(4, 0, END + 1.0),
        Err(Error::OutOfCoverage(4))
    ));
}
