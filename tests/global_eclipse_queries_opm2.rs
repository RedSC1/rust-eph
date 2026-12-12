use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    EclipseSearchDirection, Ephemeris, Error, JplRelease, JulianDate, LunarEclipse,
    LunarEclipseKind, SolarEclipse, SolarEclipseCentrality, SolarEclipseFilter, SolarEclipseKind,
};

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

#[derive(Clone, Copy, Debug)]
enum Query {
    Range(JulianDate, JulianDate),
    Lunation(JulianDate),
}

impl Query {
    fn input(self, ut1: bool) -> (char, JulianDate, JulianDate) {
        match (self, ut1) {
            (Self::Range(start, end), false) => ('T', start, end),
            (Self::Range(start, end), true) => ('U', start, end),
            (Self::Lunation(near), false) => ('S', near, near),
            (Self::Lunation(near), true) => ('V', near, near),
        }
    }
}

fn oracle(root: &PathBuf, mode: &str, input: String) -> String {
    let mut process = Command::new(std::env::var_os("LUNA_ECLIPSE_ORACLE").unwrap())
        .arg(root)
        .arg(mode)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = process.stdin.take().unwrap();
    let write = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = process.wait_with_output().unwrap();
    write.join().unwrap().unwrap();
    assert!(
        output.status.success(),
        "{mode}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn date_differences(
    start: JulianDate,
    times: impl IntoIterator<Item = Option<JulianDate>>,
    expected: &[f64],
    max: &mut f64,
    tolerance: f64,
) {
    for (date, &expected) in times.into_iter().zip(expected) {
        if let Some(date) = date {
            let diff = (date.seconds_since(start) - expected).abs();
            assert!(
                diff < tolerance,
                "{date:?}: {diff:e} s, tolerance {tolerance:e} s"
            );
            *max = max.max(diff);
        } else {
            assert!(expected.is_nan());
        }
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin global eclipse oracle"]
fn full_ranges_and_fixed_lunations_match_taiyin() {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    for solar in [true, false] {
        let fixed = if solar {
            // Total, annular, hybrid, partial, ordinary new Moon.
            [
                2_460_409.28,
                2_460_232.19,
                2_456_600.03,
                2_460_763.95,
                2_460_439.0,
            ]
        } else {
            // Total, partial, penumbral, two ordinary full Moons.
            [
                2_460_926.26,
                2_460_572.62,
                2_460_394.8,
                2_460_423.5,
                2_460_453.0,
            ]
        };
        let mut queries = vec![
            Query::Range(jd(2_451_544.5), jd(2_462_502.5)),
            Query::Range(jd(2_460_419.0), jd(2_460_421.0)),
        ];
        queries.extend(fixed.map(|value| Query::Lunation(jd(value))));
        let mut input = String::new();
        for &query in &queries {
            for ut1 in [false, true] {
                let (mode, start, end) = query.input(ut1);
                let (a, af) = start.parts();
                let (b, bf) = end.parts();
                writeln!(input, "{mode} {a} {af:.17e} {b} {bf:.17e}").unwrap();
            }
        }
        let mode = if solar {
            "--solar-opm2"
        } else {
            "--lunar-opm2-public"
        };
        let output = oracle(&root, mode, input);
        let mut lines = output.lines();
        let (mut total, mut maximum, mut contacts) = (0_usize, 0.0_f64, 0.0_f64);
        let mut worst_solar = None;
        for (index, &query) in queries.iter().enumerate() {
            for ut1 in [false, true] {
                let (_, start, end) = query.input(ut1);
                let (status, count) = lines.next().unwrap().split_once(' ').unwrap();
                assert_eq!(status, "0", "{mode} {query:?}");
                let count: usize = count.parse().unwrap();
                if index == 0 {
                    assert!(count > 60);
                }
                if index == 1 {
                    assert_eq!(count, 0);
                }
                if index > 1 {
                    assert_eq!(count, usize::from(index < if solar { 6 } else { 5 }));
                }
                total += count;
                let mut rows = (&mut lines).take(count).map(|line| {
                    line.split_whitespace()
                        .map(|x| x.parse::<f64>().unwrap())
                        .collect::<Vec<_>>()
                });
                if solar {
                    let events = match (query, ut1) {
                        (Query::Range(..), false) => eph.search_solar_eclipses_tt(start, end),
                        (Query::Range(..), true) => eph.search_solar_eclipses_ut1(start, end),
                        (Query::Lunation(_), false) => eph
                            .solve_solar_eclipse_at_tt(start)
                            .map(|v| v.into_iter().collect()),
                        (Query::Lunation(_), true) => eph
                            .solve_solar_eclipse_at_ut1(start)
                            .map(|v| v.into_iter().collect()),
                    }
                    .unwrap();
                    assert_eq!(events.len(), count, "{mode} {query:?}");
                    assert!(events.windows(2).all(|w| w[0].maximum < w[1].maximum));
                    for (event, row) in events.into_iter().zip(&mut rows) {
                        let kind = match event.kind {
                            SolarEclipseKind::Partial => 2,
                            SolarEclipseKind::Total => 4,
                            SolarEclipseKind::Annular => 8,
                            SolarEclipseKind::Hybrid => 16,
                        };
                        assert_eq!((row[0] as u32) & 30, kind);
                        let c = event.contacts;
                        date_differences(
                            start,
                            [Some(event.maximum)],
                            &row[3..4],
                            &mut maximum,
                            50e-6,
                        );
                        for (label, date, reference) in [
                            ("P1", Some(c.p1), row[1]),
                            ("C1", c.c1, row[2]),
                            ("C4", c.c4, row[4]),
                            ("P4", Some(c.p4), row[5]),
                        ] {
                            let previous = contacts;
                            date_differences(start, [date], &[reference], &mut contacts, 1e-3);
                            if contacts > previous {
                                worst_solar = Some((event, ut1, label));
                            }
                        }
                    }
                } else {
                    let events = match (query, ut1) {
                        (Query::Range(..), false) => eph.search_lunar_eclipses_tt(start, end),
                        (Query::Range(..), true) => eph.search_lunar_eclipses_ut1(start, end),
                        (Query::Lunation(_), false) => eph
                            .solve_lunar_eclipse_at_tt(start)
                            .map(|v| v.into_iter().collect()),
                        (Query::Lunation(_), true) => eph
                            .solve_lunar_eclipse_at_ut1(start)
                            .map(|v| v.into_iter().collect()),
                    }
                    .unwrap();
                    assert_eq!(events.len(), count, "{mode} {query:?}");
                    assert!(events.windows(2).all(|w| w[0].maximum < w[1].maximum));
                    for (event, row) in events.into_iter().zip(&mut rows) {
                        let kind = match event.kind {
                            LunarEclipseKind::Penumbral => 1,
                            LunarEclipseKind::Partial => 2,
                            LunarEclipseKind::Total => 4,
                        };
                        assert_eq!(row[0], f64::from(kind));
                        assert!((event.penumbral_magnitude - row[2]).abs() < 1e-8);
                        assert!((event.umbral_magnitude - row[3]).abs() < 1e-8);
                        let c = event.contacts;
                        date_differences(
                            start,
                            [Some(event.maximum)],
                            &row[1..2],
                            &mut maximum,
                            50e-6,
                        );
                        date_differences(
                            start,
                            [Some(c.p1), c.u1, c.u2],
                            &row[4..7],
                            &mut contacts,
                            10e-6,
                        );
                        date_differences(
                            start,
                            [c.u3, c.u4, Some(c.p4)],
                            &row[8..11],
                            &mut contacts,
                            10e-6,
                        );
                    }
                }
                assert!(rows.next().is_none());
            }
        }
        assert!(lines.next().is_none());
        eprintln!("{mode}: {total} events, max differences {maximum:e} s for peak, {contacts:e} s for contacts");
        if let Some((event, ut1, contact)) = worst_solar {
            let start = event.maximum.add_seconds(-86_400.0).unwrap();
            let end = event.maximum.add_seconds(86_400.0).unwrap();
            let first = if ut1 {
                eph.search_solar_eclipse_ut1(start, end)
            } else {
                eph.search_solar_eclipse_tt(start, end)
            };
            assert_eq!(first.unwrap(), Some(event));
            eprintln!("worst solar contact: {contact} at eclipse {:?}, UT1={ut1}; matches the first-event Rust API exactly", event.maximum.parts());
        }
    }

    // Closed ranges accept either exact maximum; single-result ranges retain
    // their open start so callers can advance from the last result safely.
    macro_rules! endpoints {
        ($near:expr, $first:ident, $range:ident) => {{
            let a = jd($near - 1.0);
            let b = jd($near + 1.0);
            let event = eph.$first(a, b).unwrap().unwrap();
            assert_eq!(eph.$range(event.maximum, b).unwrap(), vec![event]);
            assert_eq!(eph.$range(a, event.maximum).unwrap(), vec![event]);
            assert_eq!(eph.$first(event.maximum, b).unwrap(), None);
            assert!(matches!(
                eph.$range(b, a),
                Err(Error::InvalidSearchInterval)
            ));
            assert!(matches!(
                eph.$range(jd(2_300_000.0), jd(2_300_365.0)),
                Err(Error::OutOfCoverage(_))
            ));
        }};
    }
    endpoints!(
        2_460_409.28,
        search_solar_eclipse_tt,
        search_solar_eclipses_tt
    );
    endpoints!(
        2_460_409.28,
        search_solar_eclipse_ut1,
        search_solar_eclipses_ut1
    );
    endpoints!(
        2_460_926.26,
        search_lunar_eclipse_tt,
        search_lunar_eclipses_tt
    );
    endpoints!(
        2_460_926.26,
        search_lunar_eclipse_ut1,
        search_lunar_eclipses_ut1
    );
}

fn solar_kind_mask(e: SolarEclipse) -> u32 {
    let kind = match e.kind {
        SolarEclipseKind::Partial => 2,
        SolarEclipseKind::Total => 4,
        SolarEclipseKind::Annular => 8,
        SolarEclipseKind::Hybrid => 16,
    };
    kind | match e.centrality() {
        SolarEclipseCentrality::Central => 32,
        SolarEclipseCentrality::Noncentral => 64,
    }
}

fn lunar_kind_mask(e: LunarEclipse) -> u32 {
    match e.kind {
        LunarEclipseKind::Penumbral => 1,
        LunarEclipseKind::Partial => 2,
        LunarEclipseKind::Total => 4,
    }
}

struct FilterResult {
    mask: u32,
    times: Vec<Option<JulianDate>>,
}

fn from_solar(event: SolarEclipse) -> FilterResult {
    let c = event.contacts;
    FilterResult {
        mask: solar_kind_mask(event),
        times: vec![Some(c.p1), c.c1, Some(event.maximum), c.c4, Some(c.p4)],
    }
}

fn from_lunar(event: LunarEclipse) -> FilterResult {
    let c = event.contacts;
    FilterResult {
        mask: lunar_kind_mask(event),
        times: vec![
            Some(c.p1),
            c.u1,
            c.u2,
            Some(event.maximum),
            c.u3,
            c.u4,
            Some(c.p4),
        ],
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin global eclipse oracle"]
fn filtered_windows_and_direction_match_taiyin() {
    use EclipseSearchDirection::{Next, Previous};
    use LunarEclipseKind::{Partial as LunarPartial, Penumbral, Total as LunarTotal};
    use SolarEclipseCentrality::{Central, Noncentral};
    use SolarEclipseKind::{Annular, Hybrid, Partial, Total};

    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let paths = ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let (start, end) = (jd(2_451_544.5), jd(2_462_502.5));
    let (mut queries, mut total) = (0_usize, 0_usize);
    let mut maxima = [0.0_f64; 2];
    let mut contacts = [0.0_f64; 2];

    for solar in [true, false] {
        let mode = if solar {
            "--solar-opm2"
        } else {
            "--lunar-opm2-public"
        };
        let mut input = String::new();
        let mut expected = Vec::new();
        for ut1 in [false, true] {
            let batch_solar = if ut1 {
                Ephemeris::search_solar_eclipses_ut1_with_filter
            } else {
                Ephemeris::search_solar_eclipses_tt_with_filter
            };
            let first_solar = if ut1 {
                Ephemeris::search_solar_eclipse_ut1_with_filter
            } else {
                Ephemeris::search_solar_eclipse_tt_with_filter
            };
            let batch_lunar = if ut1 {
                Ephemeris::search_lunar_eclipses_ut1_with_filter
            } else {
                Ephemeris::search_lunar_eclipses_tt_with_filter
            };
            let first_lunar = if ut1 {
                Ephemeris::search_lunar_eclipse_ut1_with_filter
            } else {
                Ephemeris::search_lunar_eclipse_tt_with_filter
            };
            let (a, af) = start.parts();
            let (b, bf) = end.parts();
            let batch_code = if ut1 { 'u' } else { 't' };
            let directions = [
                (Next, if ut1 { 'g' } else { 'f' }),
                (Previous, if ut1 { 'c' } else { 'b' }),
            ];

            if solar {
                let all = batch_solar(&mut eph, start, end, SolarEclipseFilter::default()).unwrap();
                for (mask, kinds, centrality) in [
                    (0, &[][..], None),
                    (2, &[Partial][..], None),
                    (4, &[Total][..], None),
                    (8, &[Annular][..], None),
                    (16, &[Hybrid][..], None),
                    (32, &[][..], Some(Central)),
                    (64, &[][..], Some(Noncentral)),
                    (32 | 4 | 16, &[Total, Hybrid][..], Some(Central)),
                    (64 | 8, &[Annular][..], Some(Noncentral)),
                    (64 | 16, &[Hybrid][..], Some(Noncentral)),
                ] {
                    let filter = SolarEclipseFilter { kinds, centrality };
                    let result = batch_solar(&mut eph, start, end, filter).unwrap();
                    let from_all: Vec<_> = all
                        .iter()
                        .copied()
                        .filter(|event| {
                            (kinds.is_empty() || kinds.contains(&event.kind))
                                && centrality.is_none_or(|c| event.centrality() == c)
                        })
                        .collect();
                    assert_eq!(result, from_all, "solar mask {mask} batch UT1={ut1}");
                    if mask == (64 | 8) {
                        assert!(
                            !result.is_empty(),
                            "no noncentral annular eclipse exercised"
                        );
                    }
                    writeln!(input, "{batch_code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                    expected.push(result.iter().copied().map(from_solar).collect::<Vec<_>>());
                    for (direction, code) in directions {
                        let e = first_solar(&mut eph, start, end, direction, filter).unwrap();
                        let sample = if direction == Next {
                            result.first()
                        } else {
                            result.last()
                        }
                        .copied();
                        assert_eq!(e, sample, "solar mask {mask} {direction:?} UT1={ut1}");
                        // The native single-event API searches outside our window;
                        // compare empty batches without sending an unbounded request.
                        if e.is_some() {
                            writeln!(input, "{code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                            expected.push(e.into_iter().map(from_solar).collect());
                        }
                    }
                }
                let sample = all.last().unwrap();
                let before = sample.maximum.add_seconds(-3600.0).unwrap();
                let after = sample.maximum.add_seconds(3600.0).unwrap();
                let any = SolarEclipseFilter::default();
                assert_eq!(
                    first_solar(&mut eph, before, sample.maximum, Previous, any).unwrap(),
                    None
                );
                assert_eq!(
                    first_solar(&mut eph, sample.maximum, after, Previous, any).unwrap(),
                    Some(*sample)
                );
                assert!(matches!(
                    first_solar(&mut eph, after, before, Previous, any),
                    Err(Error::InvalidSearchInterval)
                ));
                assert!(matches!(
                    first_solar(&mut eph, jd(2_300_000.0), jd(2_300_365.0), Previous, any),
                    Err(Error::OutOfCoverage(_))
                ));
            } else {
                let all = batch_lunar(&mut eph, start, end, &[]).unwrap();
                for (mask, kinds) in [
                    (0, &[][..]),
                    (1, &[Penumbral][..]),
                    (2, &[LunarPartial][..]),
                    (4, &[LunarTotal][..]),
                    (6, &[LunarPartial, LunarTotal][..]),
                ] {
                    let result = batch_lunar(&mut eph, start, end, kinds).unwrap();
                    let from_all: Vec<_> = all
                        .iter()
                        .copied()
                        .filter(|e| kinds.is_empty() || kinds.contains(&e.kind))
                        .collect();
                    assert_eq!(result, from_all, "lunar mask {mask} batch UT1={ut1}");
                    writeln!(input, "{batch_code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                    expected.push(result.iter().copied().map(from_lunar).collect());
                    for (direction, code) in directions {
                        let e = first_lunar(&mut eph, start, end, direction, kinds).unwrap();
                        let sample = if direction == Next {
                            result.first()
                        } else {
                            result.last()
                        }
                        .copied();
                        assert_eq!(e, sample, "lunar mask {mask} {direction:?} UT1={ut1}");
                        assert!(e.is_some());
                        writeln!(input, "{code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                        expected.push(e.into_iter().map(from_lunar).collect());
                    }
                }
                let sample = all.last().unwrap();
                let before = sample.maximum.add_seconds(-3600.0).unwrap();
                let after = sample.maximum.add_seconds(3600.0).unwrap();
                assert_eq!(
                    first_lunar(&mut eph, before, sample.maximum, Previous, &[]).unwrap(),
                    None
                );
                assert_eq!(
                    first_lunar(&mut eph, sample.maximum, after, Previous, &[]).unwrap(),
                    Some(*sample)
                );
                assert!(matches!(
                    first_lunar(&mut eph, after, before, Previous, &[]),
                    Err(Error::InvalidSearchInterval)
                ));
                assert!(matches!(
                    first_lunar(&mut eph, jd(2_300_000.0), jd(2_300_365.0), Previous, &[]),
                    Err(Error::OutOfCoverage(_))
                ));
            }
        }
        let output = oracle(&root, mode, input);
        let mut lines = output.lines();
        for (index, expected) in expected.into_iter().enumerate() {
            queries += 1;
            let (status, count) = lines.next().unwrap().split_once(' ').unwrap();
            assert_eq!(status, "0", "{mode} query {index}");
            assert_eq!(
                count.parse::<usize>().unwrap(),
                expected.len(),
                "{mode} query {index}"
            );
            for event in expected {
                total += 1;
                let row: Vec<f64> = lines
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect();
                assert_eq!(event.mask, row[0] as u32, "{mode} query {index}");
                let (t, peak, i, tol) = if solar {
                    (&row[1..], 2, 0, 1e-3)
                } else {
                    (&row[4..], 3, 1, 10e-6)
                };
                assert_eq!(event.times.len(), t.len());
                for (j, (date, &reference)) in event.times.into_iter().zip(t).enumerate() {
                    if j == peak {
                        date_differences(start, [date], &[reference], &mut maxima[i], 50e-6);
                    } else {
                        date_differences(start, [date], &[reference], &mut contacts[i], tol);
                    }
                }
            }
        }
        assert!(lines.next().is_none());
    }
    eprintln!("{queries} filtered TT/UT1 queries, {total} matched events; max differences in seconds [Sun, Moon]: peaks {maxima:?}, contacts {contacts:?}");
}
