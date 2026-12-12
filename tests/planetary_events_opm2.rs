use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApparentFrame, ElongationDirection, Ephemeris, Error, InnerPlanet, JplRelease, JulianDate,
    NutationModel, PrecessionModel,
};

struct Query {
    op: char,
    ut: bool,
    a: i32,
    b: i32,
    start: JulianDate,
    end: JulianDate,
    step: Option<f64>,
    targets: Vec<f64>,
}

impl Query {
    fn encode(&self, out: &mut String) {
        let (a, af) = self.start.parts();
        let (b, bf) = self.end.parts();
        let scale = if self.ut { 'U' } else { 'T' };
        write!(
            out,
            "{} {scale} {} {} {a} {af:.17e} {b} {bf:.17e} {} {}",
            self.op,
            self.a,
            self.b,
            self.step.unwrap_or(0.0),
            self.targets.len()
        )
        .unwrap();
        for target in &self.targets {
            write!(out, " {target:.17e}").unwrap();
        }
        writeln!(out).unwrap();
    }

    fn rust(&self, eph: &mut Ephemeris) -> Vec<(JulianDate, f64)> {
        let (a, b, s, e, step) = (self.a, self.b, self.start, self.end, self.step);
        match (self.op, self.ut) {
            ('L', false) => eph.search_body_longitude_crossings_tt(a, self.targets[0], s, e, step),
            ('L', true) => eph.search_body_longitude_crossings_ut1(a, self.targets[0], s, e, step),
            ('A', false) => eph.search_body_aspect_crossings_tt(a, b, self.targets[0], s, e, step),
            ('A', true) => eph.search_body_aspect_crossings_ut1(a, b, self.targets[0], s, e, step),
            ('S', _) => {
                return (if self.ut {
                    eph.search_body_longitude_stations_ut1(a, s, e, step)
                } else {
                    eph.search_body_longitude_stations_tt(a, s, e, step)
                })
                .unwrap()
                .into_iter()
                .map(|x| (x.time, x.longitude_rad))
                .collect()
            }
            ('E', _) => {
                return (if self.ut {
                    eph.search_body_exact_aspects_ut1(a, b, &self.targets, s, e, step)
                } else {
                    eph.search_body_exact_aspects_tt(a, b, &self.targets, s, e, step)
                })
                .unwrap()
                .into_iter()
                .map(|x| (x.time, x.target_aspect_rad))
                .collect()
            }
            _ => unreachable!(),
        }
        .unwrap()
        .into_iter()
        .map(|t| (t, 0.0))
        .collect()
    }
}

fn query(
    op: char,
    ut: bool,
    a: i32,
    b: i32,
    window: (f64, f64),
    step: Option<f64>,
    targets: &[f64],
) -> Query {
    Query {
        op,
        ut,
        a,
        b,
        start: JulianDate::from_jd(window.0).unwrap(),
        end: JulianDate::from_jd(window.1).unwrap(),
        step,
        targets: targets.iter().map(|x| x.to_radians()).collect(),
    }
}

fn oracle(exe: &Path, data: &[PathBuf], queries: &[Query]) -> Vec<Vec<f64>> {
    let mut input = String::new();
    for q in queries {
        q.encode(&mut input);
    }
    let mut child = Command::new(exe)
        .args(data)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = std::str::from_utf8(&out.stdout).unwrap();
    assert_eq!(stdout.lines().count(), queries.len());
    stdout
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect()
}

fn signed(x: f64) -> f64 {
    (x + PI).rem_euclid(TAU) - PI
}

#[test]
#[ignore = "requires Taiyin's DE442 OPM2 bundle and a separately built C++ oracle"]
fn bounded_planetary_events_match_cpp_on_the_same_files() {
    let bundle =
        PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
    let exe = PathBuf::from(
        std::env::var_os("LUNA_PLANETARY_EVENT_ORACLE").expect("set LUNA_PLANETARY_EVENT_ORACLE"),
    );
    let files = ["sun", "emb", "moon", "mercury", "mars", "jupiter", "saturn"]
        .map(|name| bundle.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let spring = (2_460_375.5, 2_460_460.5);
    let years = (2_458_000.5, 2_461_300.5);
    let queries = [
        query('L', false, 1, 0, spring, Some(0.37), &[20.0]),
        query('L', true, 1, 0, spring, None, &[20.0]),
        query('L', false, 10, 0, spring, None, &[0.0]),
        query('L', true, 10, 0, spring, Some(1.5), &[180.0]),
        query('S', false, 1, 0, spring, None, &[]),
        query('S', true, 4, 0, years, Some(0.8), &[]),
        query('A', false, 1, 10, spring, Some(0.45), &[20.0]),
        query('A', true, 1, 10, spring, Some(0.45), &[-20.0]),
        query(
            'E',
            false,
            301,
            10,
            spring,
            Some(0.22),
            &[0.0, 90.0, 180.0, -90.0],
        ),
        query(
            'E',
            true,
            5,
            6,
            years,
            None,
            &[0.0, 60.0, 90.0, 120.0, 180.0],
        ),
    ];
    let expected = oracle(&exe, &files, &queries);
    let mut max_times = [0_f64; 3];
    let mut max_label = 0_f64;
    let mut all = 0;
    let mut worst_station = None;
    for (i, (q, row)) in queries.iter().zip(expected).enumerate() {
        let events = q.rust(&mut eph);
        assert_eq!(row[0], 0.0, "C++ status; row {i}: {row:?}");
        assert_eq!(events.len(), row[1] as usize, "event count for query {i}");
        assert!(events.windows(2).all(|p| p[0].0 < p[1].0));
        if i < 2 {
            assert_eq!(
                events.len(),
                3,
                "Mercury should pass longitude 20° three times"
            );
            let signs: Vec<_> = events
                .iter()
                .map(|&(t, _)| {
                    let tt = if q.ut { eph.ut1_to_tt(t).unwrap() } else { t };
                    eph.apparent_longitude_rate_tt(1, tt)
                        .unwrap()
                        .is_sign_positive()
                })
                .collect();
            assert_eq!(signs, [true, false, true]);
        }
        if i == 2 {
            assert_eq!(events.len(), 1);
        }
        if i == 3 {
            assert!(events.is_empty(), "antipodal wrap is not a crossing");
        }
        all += events.len();
        for ((t, label), pair) in events.into_iter().zip(row[2..].chunks_exact(2)) {
            assert!((q.start..=q.end).contains(&t));
            let dt = (t.seconds_since(q.start) - pair[0]).abs();
            let which = if q.op == 'S' {
                1
            } else if q.op == 'E' {
                2
            } else {
                0
            };
            if q.op == 'S' && dt >= max_times[which] {
                let cpp_root = q.start.add_seconds(pair[0]).unwrap();
                let (rust_tt, cpp_tt) = if q.ut {
                    (eph.ut1_to_tt(t).unwrap(), eph.ut1_to_tt(cpp_root).unwrap())
                } else {
                    (t, cpp_root)
                };
                worst_station = Some((q.a, rust_tt, cpp_tt));
            }
            max_times[which] = max_times[which].max(dt);
            max_label = max_label.max(signed(label - pair[1]).abs());
            if q.op != 'S' {
                let tt = if q.ut { eph.ut1_to_tt(t).unwrap() } else { t };
                let lon = |eph: &mut Ephemeris, id| {
                    eph.apparent_tt_in_frame(id, tt, ApparentFrame::TrueEclipticOfDate)
                        .unwrap()
                        .longitude_rad
                };
                let relative = lon(&mut eph, q.a) - if q.b == 0 { 0.0 } else { lon(&mut eph, q.b) };
                let target = if q.op == 'E' { label } else { q.targets[0] };
                assert!(signed(relative - target).abs() < 1e-8);
            }
        }
    }
    let (body, rr, cr) = worst_station.expect("at least one station");
    let probes = [
        rr,
        cr,
        cr.add_seconds(-86.4).unwrap(),
        cr.add_seconds(86.4).unwrap(),
    ]
    .map(|start| Query {
        op: 'V',
        ut: false,
        a: body,
        b: 0,
        start,
        end: start,
        step: None,
        targets: Vec::new(),
    });
    let rates = oracle(&exe, &files, &probes);
    let slope = (rates[3][1] - rates[2][1]) / 0.002;
    let rust_rate = eph.apparent_longitude_rate_tt(body, rr).unwrap();
    let rust_fd = eph
        .apparent_longitude_rate_differential_tt(body, rr)
        .unwrap();
    println!(
        "worst station body {body}, Rust TT {rr:?}: Rust native {rust_rate:e}, Rust stencil {rust_fd:e}, C++ native {:e}, C++ stencil {:e} rad/day; native rate at C++ root {:e}, slope {slope:e} rad/day²",
        rates[0][1], rates[0][2], rates[1][1],
    );
    assert!(rust_rate.abs() <= 1.1e-12 && rates[1][1].abs() <= 1.1e-12);
    println!("{all} events vs C++: max seconds {max_times:?} (crossings, stations, exact aspects); max label {max_label:e} rad");
    assert!(
        max_times[0] < 0.001 && max_times[2] < 0.001 && max_times[1] < 0.02 && max_label < 1e-8
    );

    assert!(matches!(
        eph.search_body_longitude_crossings_tt(
            1,
            0.0,
            JulianDate::from_jd(2_100_000.0).unwrap(),
            JulianDate::from_jd(2_100_001.0).unwrap(),
            None
        ),
        Err(Error::OutOfCoverage(_))
    ));
}

fn fast_tdb_offset(tt: JulianDate) -> f64 {
    // Mirror the short TT/TDB model to place a reception sample on the TDB
    // file seam, instead of mistaking its numerical JD for TT.
    let t =
        tt.seconds_since(JulianDate::from_parts(2_451_545, 0.0).unwrap()) / (36_525.0 * 86_400.0);
    0.001657 * (628.3076 * t + 6.2401).sin()
        + 0.000022 * (575.3385 * t + 4.2970).sin()
        + 0.000014 * (1256.6152 * t + 6.1969).sin()
        + 0.000005 * (606.9777 * t + 4.0212).sin()
        + 0.000005 * (52.9691 * t + 0.4444).sin()
        + 0.000002 * (21.3299 * t + 5.5431).sin()
        + 0.000010 * t * (628.3076 * t + 4.2490).sin()
}

#[test]
#[ignore = "requires Taiyin's DE442 OPM2 bundle and a separately built C++ oracle"]
fn greatest_elongation_and_minimum_separation_match_cpp() {
    let bundle =
        PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
    let exe = PathBuf::from(
        std::env::var_os("LUNA_PLANETARY_EVENT_ORACLE").expect("set LUNA_PLANETARY_EVENT_ORACLE"),
    );
    let files = [
        "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn",
    ]
    .map(|name| bundle.join(format!("{name}.opm2")));
    let queries = [
        query('G', true, 1, 0, (2_460_378.5, 2_460_406.5), None, &[]),
        query('G', true, 1, 0, (2_460_423.5, 2_460_451.5), None, &[]),
        query('G', true, 2, 0, (2_460_662.5, 2_460_703.5), None, &[]),
        query('G', true, 2, 0, (2_460_802.5, 2_460_842.5), None, &[]),
        query('G', true, 1, 0, (2_460_375.5, 2_460_460.5), None, &[]),
        query('G', true, 1, 0, (2_460_375.5, 2_460_376.5), None, &[]),
        query('M', false, 4, 5, (2_460_525.5, 2_460_548.5), Some(0.5), &[]),
        query('M', true, 5, 6, (2_459_170.5, 2_459_230.5), Some(1.7), &[]),
        query(
            'M',
            true,
            301,
            5,
            (2_460_400.5, 2_460_482.5),
            Some(0.25),
            &[],
        ),
        // A short window after closest approach: the start endpoint wins.
        query('M', false, 4, 5, (2_460_543.5, 2_460_548.5), Some(0.4), &[]),
    ];
    let expected = oracle(&exe, &files, &queries);
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let mut maxima = Vec::new();
    let mut max_time = [0_f64; 2];
    let mut max_angle = [0_f64; 2];
    for (i, (q, row)) in queries.iter().zip(expected).enumerate() {
        assert_eq!(row[0], 0.0, "C++ status for {i}: {row:?}");
        if q.op == 'G' {
            let planet = if q.a == 1 {
                InnerPlanet::Mercury
            } else {
                InnerPlanet::Venus
            };
            let found = eph
                .search_greatest_elongation_ut1(planet, q.start, q.end)
                .unwrap();
            assert_eq!(found.is_some(), row[1] != 0.0);
            if i == 5 {
                assert!(found.is_none());
            }
            if let Some(event) = found {
                let direction = if row[5] == 1.0 {
                    ElongationDirection::Eastern
                } else {
                    ElongationDirection::Western
                };
                assert_eq!(event.direction, direction);
                if i < 4 {
                    assert_eq!(
                        event.direction,
                        if i % 2 == 0 {
                            ElongationDirection::Eastern
                        } else {
                            ElongationDirection::Western
                        }
                    );
                }
                let dt = (event.time.seconds_since(q.start) - row[2]).abs();
                let da = (event.elongation_rad - row[3]).abs();
                max_time[0] = max_time[0].max(dt);
                max_angle[0] = max_angle[0].max(da);
                assert!((event.relative_longitude_rad - row[4]).abs() < 1e-8);
                assert!((event.phenomena.phase_angle_rad - row[6]).abs() < 1e-8);
                assert!((event.phenomena.apparent_diameter_rad - row[7]).abs() < 1e-10);
                assert_eq!(event.phenomena.solar_elongation_rad, event.elongation_rad);
                if i < 2 {
                    maxima.push(event);
                } else if i == 4 {
                    let best = maxima
                        .iter()
                        .map(|s| s.elongation_rad)
                        .reduce(f64::max)
                        .unwrap();
                    assert!((event.elongation_rad - best).abs() < 1e-9);
                }
                println!(
                    "greatest elongation query {i}: {:?} time diff {dt:e} s, angle diff {da:e} rad",
                    event.direction
                );
            }
        } else {
            let step = q.step.unwrap();
            let found = if q.ut {
                eph.search_minimum_angular_separation_ut1(q.a, q.b, q.start, q.end, step)
            } else {
                eph.search_minimum_angular_separation_tt(q.a, q.b, q.start, q.end, step)
            }
            .unwrap();
            let dt = (found.time.seconds_since(q.start) - row[1]).abs();
            let da = (found.separation_rad - row[2]).abs();
            max_time[1] = max_time[1].max(dt);
            max_angle[1] = max_angle[1].max(da);
            assert!((found.separation_rate_rad_per_day - row[3]).abs() < 1e-8);
            if i == 9 {
                assert_eq!(found.time, q.start);
            } else {
                assert!(q.start < found.time && found.time < q.end);
            }
            println!("closest approach query {i}: time diff {dt:e} s, angle diff {da:e} rad");
        }
    }
    println!("max time {max_time:?} s and angle {max_angle:?} rad, elongation/closest approach");
    assert!(max_time.iter().all(|&d| d < 0.05) && max_angle.iter().all(|&d| d < 1e-8));
    assert!(matches!(
        eph.search_minimum_angular_separation_tt(
            1,
            5,
            JulianDate::from_jd(2_100_000.0).unwrap(),
            JulianDate::from_jd(2_100_001.0).unwrap(),
            0.25
        ),
        Err(Error::OutOfCoverage(_))
    ));
}

#[test]
#[ignore = "requires DE441 v2 shards 025 and 026 and the planetary event C++ oracle"]
fn native_longitude_rates_at_wrap_and_opm2_shard_seam() {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARDS").expect("set DE441_OPM2_SHARDS"));
    let exe = PathBuf::from(
        std::env::var_os("LUNA_PLANETARY_EVENT_ORACLE").expect("set LUNA_PLANETARY_EVENT_ORACLE"),
    );
    let bodies = [
        ("sun", 10),
        ("moon", 301),
        ("emb", 3),
        ("mercury", 1),
        ("mars", 4),
    ];
    let files: Vec<_> = ["shard-025-jd-2382295", "shard-026-jd-2601445"]
        .into_iter()
        .flat_map(|shard| bodies.map(|(name, _)| root.join(shard).join(format!("{name}.opm2"))))
        .collect();
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De441).unwrap();
    let sun = 10;
    let around = JulianDate::from_jd(2_460_389.0).unwrap();
    let zero = eph
        .search_body_longitude_crossings_tt(
            sun,
            0.0,
            around.add_seconds(-86_400.0).unwrap(),
            around.add_seconds(86_400.0).unwrap(),
            None,
        )
        .unwrap()[0];
    let left = zero.add_seconds(-20.0).unwrap();
    let right = zero.add_seconds(20.0).unwrap();
    let (p, _) = eph
        .apparent_ecliptic_tt_with_longitude_rate(sun, left)
        .unwrap();
    let (q, _) = eph
        .apparent_ecliptic_tt_with_longitude_rate(sun, right)
        .unwrap();
    assert!(p.longitude_rad.to_degrees() > 359.99 && q.longitude_rad.to_degrees() < 0.01);

    let cut_tdb = JulianDate::from_jd(2_601_312.79400067).unwrap(); // EMB 025 → 026
    let mut cut_tt = cut_tdb;
    for _ in 0..3 {
        cut_tt = cut_tdb.add_seconds(-fast_tdb_offset(cut_tt)).unwrap();
    }
    assert!(
        cut_tt
            .add_seconds(fast_tdb_offset(cut_tt))
            .unwrap()
            .seconds_since(cut_tdb)
            .abs()
            < 1e-9
    );
    let probe = |id, start| Query {
        op: 'V',
        ut: false,
        a: id,
        b: 0,
        start,
        end: start,
        step: None,
        targets: Vec::new(),
    };
    let mut queries = vec![probe(sun, left), probe(sun, zero), probe(sun, right)];
    for id in [10, 301, 1, 4] {
        for offset in [-0.002, 0.0, 0.002] {
            queries.push(probe(id, cut_tt.add_seconds(offset).unwrap()));
        }
    }
    let mut max_native = 0_f64;
    let mut max_stencil = 0_f64;
    for (i, (q, row)) in queries
        .iter()
        .zip(oracle(&exe, &files, &queries))
        .enumerate()
    {
        let (place, rate) = eph
            .apparent_ecliptic_tt_with_longitude_rate(q.a, q.start)
            .unwrap();
        let pos_only = eph
            .apparent_tt_in_frame(q.a, q.start, ApparentFrame::TrueEclipticOfDate)
            .unwrap();
        assert!(signed(place.longitude_rad - pos_only.longitude_rad).abs() <= 5e-14);
        assert!(signed(place.longitude_rad - row[0]).abs() < 1e-9);
        let native = (rate - row[1]).abs();
        let stencil = eph
            .apparent_longitude_rate_differential_tt(q.a, q.start)
            .unwrap();
        max_native = max_native.max(native);
        max_stencil = max_stencil.max((stencil - row[1]).abs());
        assert!(
            native < 1e-10,
            "id {} at {:?}: {native:e} rad/day",
            q.a,
            q.start
        );
        if i < 3 {
            assert!(rate > 0.0 && (rate - stencil).abs() < 1e-10);
        }
    }
    println!("{} wrap/shard rates, max against C++ native: native {max_native:e}, full-place stencil {max_stencil:e} rad/day", queries.len());

    let original = eph.apparent_longitude_rate_tt(sun, zero).unwrap();
    for (precession, nutation) in [
        (PrecessionModel::Iau2006, NutationModel::Iau2000A),
        (PrecessionModel::Newcomb1895, NutationModel::Iau1980),
        (PrecessionModel::Vondrak2011, NutationModel::Iau2000B),
    ] {
        // Reuse the same TT so retaining a derivative from another model
        // would be observable in the native-vs-stencil comparison.
        eph.set_precession_model(precession);
        eph.set_nutation_model(nutation);
        let rate = eph.apparent_longitude_rate_tt(sun, zero).unwrap();
        let stencil = eph
            .apparent_longitude_rate_differential_tt(sun, zero)
            .unwrap();
        assert!((rate - stencil).abs() < 1e-10);
    }
    assert_eq!(eph.apparent_longitude_rate_tt(sun, zero).unwrap(), original);
}
