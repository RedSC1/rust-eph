use super::*;
use std::fmt::Write;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

// Include the first and last computable events in the published DE442
// bundle. EMB coverage ends before the next event in March 2649.
const SOLAR_TRACK_RANGE: (f64, f64) = (2_287_250.0, 2_688_560.0);
const EVALUATIONS: [GlobalSolarEvaluation; 3] = [
    GlobalSolarEvaluation::Legacy,
    GlobalSolarEvaluation::Exact,
    GlobalSolarEvaluation::NinePoint,
];

fn track_events(
    eph: &mut Ephemeris,
    window: EclipseWindow,
    mode: GlobalSolarEvaluation,
    first_only: bool,
) -> Vec<SolarEclipse> {
    let mut results = Vec::new();
    eph.visit_global_solar_eclipses(
        window,
        false,
        EclipseSearchDirection::Next,
        Default::default(),
        EclipseModels::default(),
        mode,
        |event| {
            results.push(event);
            if first_only {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        },
    )
    .unwrap();
    results
}

fn eclipse_times(e: &SolarEclipse) -> [Option<JulianDate>; 5] {
    [
        Some(e.maximum),
        Some(e.contacts.p1),
        e.contacts.c1,
        e.contacts.c4,
        Some(e.contacts.p4),
    ]
}

fn track_compare(
    label: &str,
    exact: &[SolarEclipse],
    trial: &[SolarEclipse],
    peak_limit_ms: f64,
    contact_limit_ms: f64,
) -> [f64; 5] {
    assert_eq!(exact.len(), trial.len());
    let mut errors = [0.0_f64; 5];
    for (a, b) in exact.iter().zip(trial) {
        assert_eq!(a.kind, b.kind, "{:?}", a.maximum);
        for (i, (ta, tb)) in eclipse_times(a)
            .into_iter()
            .zip(eclipse_times(b))
            .enumerate()
        {
            assert_eq!(ta.is_some(), tb.is_some());
            if let (Some(x), Some(y)) = (ta, tb) {
                errors[i] = errors[i].max(1000.0 * x.seconds_since(y).abs());
            }
        }
    }
    assert!(
        errors[0] < peak_limit_ms && errors[1..].iter().all(|e| *e < contact_limit_ms),
        "{label} {errors:?}"
    );
    println!(
        "{label}: {} events, max ms [peak P1 C1 C4 P4] {errors:?}",
        exact.len()
    );
    errors
}

fn compare_track_with_cpp(oracle: &Path, backend: &str, path: &Path, rust: &[SolarEclipse]) {
    let output = Command::new(oracle)
        .arg(backend)
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    if !output.stderr.is_empty() {
        eprint!("{}", String::from_utf8_lossy(&output.stderr));
    }
    let rows = String::from_utf8(output.stdout).unwrap();
    assert_eq!(rust.len(), rows.lines().count());
    let mut errors = [0.0_f64; 5];
    for (e, row) in rust.iter().zip(rows.lines()) {
        let mut fields = row.split_whitespace();
        let kind: u32 = fields.next().unwrap().parse().unwrap();
        let typ = match e.kind {
            SolarEclipseKind::Partial => 2,
            SolarEclipseKind::Total => 4,
            SolarEclipseKind::Annular => 8,
            SolarEclipseKind::Hybrid => 16,
        };
        assert_eq!(kind, typ | if e.contacts.c1.is_some() { 32 } else { 64 });
        for (i, time) in eclipse_times(e).into_iter().enumerate() {
            let whole: i64 = fields.next().unwrap().parse().unwrap();
            let frac: f64 = fields.next().unwrap().parse().unwrap();
            assert_eq!(time.is_some(), frac.is_finite());
            if let Some(t) = time {
                let cpp = JulianDate::from_parts(whole, frac).unwrap();
                errors[i] = errors[i].max(1000.0 * t.seconds_since(cpp).abs());
            }
        }
        assert!(fields.next().is_none());
    }
    assert!(
        errors[0] < 1.0 && errors[1..].iter().all(|e| *e < 2.0),
        "{backend} C++ {errors:?}"
    );
    println!("{backend} Rust nine-point vs C++ nine-point: max ms {errors:?}");
}

#[test]
#[ignore = "requires external DE442 OPM2 or DE441 BSP; optional C++ nine-point oracle"]
fn nine_point_solar_search_parity_and_speed() {
    let mut ran = false;
    for (backend, variable) in [("opm2", "LUNA_SOLAR_TRACK_OPM2"), ("spk", "DE441_BSP")] {
        let Some(path) = std::env::var_os(variable).map(PathBuf::from) else {
            continue;
        };
        ran = true;
        let mut eph = if backend == "spk" {
            Ephemeris::load_spk(&path, crate::JplRelease::De441).unwrap()
        } else {
            Ephemeris::load_opm2_parts(
                ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
                crate::JplRelease::De442,
            )
            .unwrap()
        };

        let window = EclipseWindow::for_direction(
            jd(2_460_408.5),
            jd(2_460_410.5),
            EclipseSearchDirection::Next,
        );
        let mut single_samples = [Vec::new(), Vec::new(), Vec::new()];
        let mut chain_samples = [Vec::new(), Vec::new(), Vec::new()];
        let mut rows = [Vec::new(), Vec::new(), Vec::new()];
        for round in 0..7 {
            for i in 0..3 {
                let mode = (round + i) % 3;
                let start = Instant::now();
                for _ in 0..80 {
                    std::hint::black_box(track_events(&mut eph, window, EVALUATIONS[mode], true));
                }
                if round > 0 {
                    single_samples[mode].push(start.elapsed().as_secs_f64() * 1e6 / 80.0);
                }
                let mut cursor = jd(2_451_544.5);
                let start = Instant::now();
                let mut result = Vec::new();
                for _ in 0..68 {
                    let window = EclipseWindow::for_direction(
                        cursor,
                        cursor.add_seconds(370.0 * DAY).unwrap(),
                        EclipseSearchDirection::Next,
                    );
                    let event = track_events(&mut eph, window, EVALUATIONS[mode], true)[0];
                    assert!(event.maximum > cursor);
                    cursor = event.maximum.add_seconds(1.0).unwrap();
                    result.push(event);
                }
                if round > 0 {
                    chain_samples[mode].push(start.elapsed().as_secs_f64() * 1e3);
                }
                rows[mode] = result;
            }
        }
        let median = |a: &mut Vec<f64>| {
            a.sort_by(f64::total_cmp);
            (a[2] + a[3]) * 0.5
        };
        println!(
            "{backend} single us (legacy exact nine-point): {:?}",
            single_samples.each_mut().map(median)
        );
        println!(
            "{backend} chain ms (legacy exact nine-point): {:?}",
            chain_samples.each_mut().map(median)
        );
        track_compare(
            &format!("{backend} 68-event chain"),
            &rows[1],
            &rows[2],
            1.0,
            2.0,
        );

        let window = EclipseWindow::inclusive(jd(SOLAR_TRACK_RANGE.0), jd(SOLAR_TRACK_RANGE.1));
        let legacy = track_events(&mut eph, window, GlobalSolarEvaluation::Legacy, false);
        let exact = track_events(&mut eph, window, GlobalSolarEvaluation::Exact, false);
        let trial = track_events(&mut eph, window, GlobalSolarEvaluation::NinePoint, false);
        assert_eq!(exact.len(), 2609);
        assert_eq!(
            eph.search_solar_eclipses_tt(jd(SOLAR_TRACK_RANGE.0), jd(SOLAR_TRACK_RANGE.1))
                .unwrap(),
            trial
        );
        track_compare(
            &format!("{backend} wide range vs exact"),
            &exact,
            &trial,
            1.0,
            2.0,
        );
        // The legacy path interpolates corrections, so this comparison
        // includes the change of position evaluator as well as the XYZ fit.
        track_compare(
            &format!("{backend} wide range vs legacy"),
            &legacy,
            &trial,
            20.0,
            20.0,
        );

        // Despite using the fit for classification, the known grazing and
        // hybrid cases must agree with the same full-position evaluator.
        for tt in [
            2_319_695.705775463,
            2_456_600.0330555555,
            2_460_054.6791203702,
        ] {
            let w = EclipseWindow::inclusive(jd(tt - 0.7), jd(tt + 0.7));
            let a = track_events(&mut eph, w, GlobalSolarEvaluation::Exact, false);
            let b = track_events(&mut eph, w, GlobalSolarEvaluation::NinePoint, false);
            assert_eq!(a.len(), 1);
            track_compare(&format!("{backend} boundary case {tt}"), &a, &b, 1.0, 2.0);
        }
        if let Some(oracle) = std::env::var_os("LUNA_SOLAR_TRACK_CPP") {
            compare_track_with_cpp(Path::new(&oracle), backend, &path, &trial);
        }
    }
    assert!(ran, "set LUNA_SOLAR_TRACK_OPM2 or DE441_BSP");
}

#[test]
#[ignore = "requires the two-file OPM2 fixture in Taiyin's private bench"]
fn nine_point_solar_search_crosses_opm2_files() {
    let path = PathBuf::from(std::env::var_os("LUNA_SOLAR_TRACK_SPLIT_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["emb.opm2", "sun.opm2", "moon-left.opm2", "moon-right.opm2"].map(|n| path.join(n)),
        crate::JplRelease::De442,
    )
    .unwrap();
    let seed = meeus_solar_seed(meeus_index(jd(2_460_409.26284))).unwrap();
    track::ApparentTrack::fit(seed, |tt| track::full_pair(&mut eph, tt)).unwrap();
    let window = EclipseWindow::inclusive(jd(2_460_408.5), jd(2_460_410.5));
    let exact = track_events(&mut eph, window, GlobalSolarEvaluation::Exact, true);
    let trial = track_events(&mut eph, window, GlobalSolarEvaluation::NinePoint, true);
    assert_eq!(exact.len(), 1);
    track_compare("Rust split-file event", &exact, &trial, 1.0, 2.0);
}

#[test]
#[ignore = "requires the DE441 OPM2 shards 031 and 032"]
fn nine_point_solar_search_crosses_de441_sun_shards() {
    let root = PathBuf::from(std::env::var_os("LUNA_SOLAR_TRACK_DE441_SHARDS").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["shard-031-jd-3697195", "shard-032-jd-3916345"]
            .into_iter()
            .flat_map(|part| {
                ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| root.join(part).join(name))
            }),
        crate::JplRelease::De441,
    )
    .unwrap();
    let cut = jd(3_916_385.0); // Sun coverage boundary in TDB, far inside the fit's TT window.
    let seed = meeus_solar_seed(49_604).unwrap();
    assert!((seed.seconds_since(cut)).abs() < 0.49 * DAY);
    track::ApparentTrack::fit(seed, |tt| track::full_pair(&mut eph, tt)).unwrap();
    let range = (jd(3_916_384.5), jd(3_916_386.5));
    let window = EclipseWindow::inclusive(range.0, range.1);
    let exact = track_events(&mut eph, window, GlobalSolarEvaluation::Exact, false);
    let automatic = eph.search_solar_eclipses_tt(range.0, range.1).unwrap();
    assert_eq!(exact.len(), 1);
    track_compare("DE441 real Sun file switch", &exact, &automatic, 1.0, 2.0);
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle; optional C++ prefix oracle"]
fn global_solar_prefix_matches_repeated_next_on_opm2() {
    const COUNT: usize = 68;
    let path = PathBuf::from(std::env::var_os("LUNA_SOLAR_TRACK_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    let start = jd(2_451_544.5);
    let end = jd(2_463_350.5);
    let mut timings = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut rows = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for round in 0..9 {
        for offset in 0..4 {
            let i = (round + offset) % 4;
            let begin = Instant::now();
            let events = match i {
                3 => eph
                    .search_first_solar_eclipses_tt(start, end, COUNT)
                    .unwrap(),
                2 => eph
                    .collect_first_solar_eclipses_tt(
                        start,
                        end,
                        COUNT,
                        GlobalSolarEvaluation::Legacy,
                    )
                    .unwrap(),
                _ => {
                    let mut cursor = start;
                    let mut result = Vec::with_capacity(COUNT);
                    for _ in 0..COUNT {
                        let horizon = cursor.add_seconds(370.0 * DAY).unwrap();
                        let event = if i == 1 {
                            eph.search_solar_eclipse_tt(cursor, horizon)
                                .unwrap()
                                .unwrap()
                        } else {
                            let window = EclipseWindow::for_direction(
                                cursor,
                                horizon,
                                EclipseSearchDirection::Next,
                            );
                            track_events(&mut eph, window, GlobalSolarEvaluation::Legacy, true)[0]
                        };
                        cursor = event.maximum.add_seconds(1.0).unwrap();
                        result.push(event);
                    }
                    result
                }
            };
            if round > 0 {
                timings[i].push(begin.elapsed().as_secs_f64() * 1e3);
            }
            rows[i] = events;
        }
    }
    assert!(rows.iter().all(|r| r.len() == COUNT));
    assert_eq!(rows[0], rows[2], "legacy positions, contacts and geometry");
    assert_eq!(
        rows[1], rows[3],
        "automatic nine-point positions, contacts and geometry"
    );

    let a = rows[3][0];
    let b = rows[3][1];
    assert_eq!(
        eph.search_first_solar_eclipses_tt(a.maximum, b.maximum, COUNT)
            .unwrap(),
        [b],
    );
    assert_eq!(
        eph.search_first_solar_eclipses_tt(start, end, 1).unwrap(),
        [a]
    );
    assert!(eph
        .search_first_solar_eclipses_tt(start, end, 0)
        .unwrap()
        .is_empty());
    assert!(matches!(
        eph.search_first_solar_eclipses_tt(end, start, 0),
        Err(Error::InvalidSearchInterval)
    ));

    println!("68 eclipses, repeated legacy / repeated automatic / prefix legacy / prefix automatic (ms): {:?}",
        timings.each_mut().map(|values| {
            values.sort_by(f64::total_cmp);
            (values[3] + values[4]) * 0.5
        }),
    );
    if let Some(oracle) = std::env::var_os("LUNA_SOLAR_TRACK_CPP_PREFIX") {
        compare_track_with_cpp(Path::new(&oracle), "opm2", &path, &rows[3]);
    }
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
