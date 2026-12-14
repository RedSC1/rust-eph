use super::*;
use std::fmt::Write;
use std::io::Write as _;
use std::process::{Command, Stdio};
use std::time::Instant;

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

#[test]
fn narrow_contacts_do_not_get_swallowed_by_the_initial_bracket() {
    let peak = jd(2_451_545.0);
    let half = 0.07_f64;
    for dir in [-1.0, 1.0] {
        let t = contact(peak, half.powi(2), dir, |tt| {
            Ok(half.powi(2) - tt.seconds_since(peak).powi(2))
        })
        .unwrap()
        .unwrap();
        assert!((t.seconds_since(peak) - dir * half).abs() <= 0.5 * CONTACT_BRACKET_DAYS * DAY);
    }
    assert!(contact(peak, -f64::EPSILON, 1.0, |_| unreachable!())
        .unwrap()
        .is_none());
}

#[test]
#[ignore = "requires DE441 and the separately built C++ same-seed oracle"]
fn global_solar_same_seed_matches_cpp() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, crate::JplRelease::De441).unwrap();
    let mut seeds = Vec::new();
    // Include modern and historical samples, both remote portions of
    // the same BSP, and ordinary conjunctions.
    for (start, end) in [
        (2_451_544.5, 2_462_502.5),
        (1_400_000.5, 1_401_095.5),
        (-3_090_000.5, -3_089_270.5),
        (7_990_000.5, 7_990_730.5),
    ] {
        let (start, end) = (jd(start), jd(end));
        for k in (meeus_index(start) - 1)..=(meeus_index(end) + 1) {
            if meeus_filter(k) {
                let seed = meeus_solar_seed(k).unwrap();
                if start <= seed && seed <= end {
                    seeds.push(seed);
                }
            }
        }
    }
    let mut input = String::new();
    for t in &seeds {
        let (a, b) = t.parts();
        writeln!(input, "{a} {b:.17e}").unwrap();
    }
    let mut oracle = Command::new(
        std::env::var_os("LUNA_SOLAR_SEED_ORACLE").expect("set LUNA_SOLAR_SEED_ORACLE"),
    )
    .arg(&bsp)
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .stderr(Stdio::piped())
    .spawn()
    .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = oracle.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    let output = std::str::from_utf8(&result.stdout).unwrap();
    assert_eq!(output.lines().count(), seeds.len());
    let mut counts = [0; 5];
    let (mut cpp_s, mut rust_s) = (0.0, 0.0);
    let mut max = [0_f64; 5];
    let mut refined_max = [0_f64; 4];
    let mut worst = (None, 0, 0.0, 0.0, 0.0);
    for (seed, row) in seeds.iter().copied().zip(output.lines()) {
        let r = row
            .split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert!(r.len() == 7 || r.len() == 11);
        cpp_s += r[6];
        let clock = Instant::now();
        let actual = eph
            .solve_filtered_solar_seed(
                seed,
                None,
                false,
                Default::default(),
                EclipseModels::default(),
            )
            .unwrap();
        rust_s += clock.elapsed().as_secs_f64();
        let Some(e) = actual else {
            assert_eq!(r.len(), 7);
            assert_eq!(r[0], 0.0, "{seed:?}");
            counts[4] += 1;
            continue;
        };
        assert_eq!(r.len(), 11);
        let kind = match e.kind {
            SolarEclipseKind::Partial => 0,
            SolarEclipseKind::Total => 1,
            SolarEclipseKind::Annular => 2,
            SolarEclipseKind::Hybrid => 3,
        };
        counts[kind] += 1;
        let c = e.contacts;
        let centrality = if c.c1.is_some() { 1 << 5 } else { 1 << 6 };
        assert_eq!(r[0] as u32, (1 << (kind + 1)) | centrality, "{seed:?}");
        let mut diagnostics = CorrectionSeries::new(&mut eph, seed).unwrap();
        greatest(seed, |t| axis_distance2(diagnostics.at(t)?)).unwrap();
        for (i, time) in [Some(c.p1), c.c1, Some(e.maximum), c.c4, Some(c.p4)]
            .into_iter()
            .enumerate()
        {
            if let Some(t) = time {
                let diff = (t.seconds_since(seed) - r[1 + i]).abs();
                max[i] = max[i].max(diff);
                let tol = if i == 2 { 0.00025 } else { 0.001 };
                assert!(diff < tol, "{seed:?} contact {i}: {diff:e} s");
                if i != 2 {
                    let j = if i < 2 { i } else { i - 1 };
                    let mut a = t.add_seconds(-0.25).unwrap();
                    let mut b = t.add_seconds(0.25).unwrap();
                    let central = i == 1 || i == 3;
                    let mut fa = diagnostics.discriminant(a, central).unwrap();
                    assert!(fa * diagnostics.discriminant(b, central).unwrap() <= 0.0);
                    for _ in 0..25 {
                        let mid = a.add_seconds(b.seconds_since(a) * 0.5).unwrap();
                        let fm = diagnostics.discriminant(mid, central).unwrap();
                        if fa * fm <= 0.0 {
                            b = mid;
                        } else {
                            a = mid;
                            fa = fm;
                        }
                    }
                    let zero = a.seconds_since(seed) + 0.5 * b.seconds_since(a);
                    let exact = (zero - r[7 + j]).abs();
                    assert!(
                        exact < 2e-6,
                        "{seed:?} tightly bracketed contact {i}: {exact:e} s"
                    );
                    refined_max[j] = refined_max[j].max(exact);
                    if diff > worst.2 {
                        worst = (
                            Some(seed),
                            i,
                            diff,
                            t.seconds_since(seed) - zero,
                            r[1 + i] - r[7 + j],
                        );
                    }
                }
            } else {
                assert!(r[1 + i].is_nan(), "{seed:?}");
            }
        }
    }
    assert!(counts.iter().all(|n| *n > 0));
    println!("{} same-seed cases {counts:?} [partial total annular hybrid none]; max seconds [P1 C1 greatest C4 P4] {max:?}; candidate solve, without I/O/seed search: C++ {:.1} µs, Rust {:.1} µs (mean)", seeds.len(), cpp_s * 1e6 / seeds.len() as f64, rust_s * 1e6 / seeds.len() as f64);
    println!("same tightly bracketed interpolated contacts, max seconds {refined_max:?}; worst production contact (seed, index, difference, Rust midpoint error, C++ midpoint error): {worst:?}");
}

#[test]
#[ignore = "requires the separately built C++ same-seed oracle"]
fn meeus_predicate_and_seed_match_cpp() {
    let mut oracle = Command::new(
        std::env::var_os("LUNA_SOLAR_SEED_ORACLE").expect("set LUNA_SOLAR_SEED_ORACLE"),
    )
    .arg("--meeus")
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let lunations: Vec<_> = [
        -187_600..=-187_400,
        -35_700..=-35_500,
        -200..=400,
        187_400..=187_600,
    ]
    .into_iter()
    .flatten()
    .collect();
    let mut input = String::new();
    for k in &lunations {
        writeln!(input, "{k}").unwrap();
    }
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = oracle.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(result.status.success());
    let output = std::str::from_utf8(&result.stdout).unwrap();
    assert_eq!(output.lines().count(), lunations.len());
    let mut maximum: f64 = 0.0;
    for (k, row) in lunations.into_iter().zip(output.lines()) {
        let mut fields = row.split_whitespace();
        assert_eq!(
            fields.next().unwrap(),
            if meeus_filter(k) { "1" } else { "0" }
        );
        let day = fields.next().unwrap().parse().unwrap();
        let fraction = fields.next().unwrap().parse().unwrap();
        assert!(fields.next().is_none());
        let expected = JulianDate::from_parts(day, fraction).unwrap();
        let actual = meeus_solar_seed(k).unwrap();
        let diff = actual.seconds_since(expected).abs();
        maximum = maximum.max(diff);
        // Compilers may fuse multiply/add in the C++ seed polynomial.
        // At large |k|, one ULP in these multi-million-day offsets is
        // tens of microseconds, even with the later split-JD normalization.
        let tolerance = if k.abs() <= 400 { 1e-6 } else { 2e-4 };
        assert!(diff < tolerance, "k={k}: {diff:e} s");
    }
    println!("Meeus seed maximum difference: {maximum:e} s");
}
