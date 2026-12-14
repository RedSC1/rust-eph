use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rust_eph::{
    ApparentCorrections, Deflector, EclipseSearchDirection, Ephemeris, Error, JplRelease,
    JulianDate, LunarEclipse, LunarEclipseKind, LunarLimbModel, SolarEclipse,
    SolarEclipseCentrality, SolarEclipseFilter, SolarEclipseKind,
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
    eclipse_oracle(root, mode, input, None)
}

fn eclipse_oracle(root: &Path, mode: &str, input: String, limb: Option<&Path>) -> String {
    let mut process = Command::new(std::env::var_os("LUNA_ECLIPSE_ORACLE").unwrap())
        .arg(root)
        .arg(mode)
        .args(limb)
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
                        let g = event.geometry;
                        for (a, b) in [
                            g.axis_distance_rad,
                            g.umbra_radius_rad,
                            g.penumbra_radius_rad,
                            g.moon_radius_rad,
                        ]
                        .into_iter()
                        .zip(&row[11..15])
                        {
                            assert!((a - b).abs() < 1e-10, "angular geometry {a} vs {b}");
                        }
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

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin global eclipse oracle"]
fn eclipse_shadow_and_radius_models_match_taiyin() {
    use rust_eph::{
        EclipseModels,
        EclipseMoonRadius::{Almanac, Mean},
        LunarEclipseShadowModel::*,
    };
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let mut worst = [0_f64; 2];
    for (id, shadow) in [NasaDanjon, Chauvenet, Geometric, RawDanjon]
        .into_iter()
        .enumerate()
    {
        for (radius_id, radius) in [(0, Almanac), (1, Mean)] {
            let selection = format!("{id}{radius_id}");
            let models = EclipseModels::default()
                .with_lunar_shadow(shadow)
                .with_moon_radius(radius);
            let mut input = String::new();
            let events = [jd(2460926.26), jd(2460572.62), jd(2460394.8)];
            for t in events {
                let (d, f) = t.parts();
                writeln!(input, "S {d} {f:.17e} {d} {f:.17e}").unwrap();
            }
            let stdout = eclipse_oracle(
                &root,
                "--lunar-opm2-models",
                input,
                Some(Path::new(&selection)),
            );
            let mut rows = stdout.lines();
            for t in events {
                let local = eph
                    .solve_lunar_eclipse_at_tt_with_models(t, models)
                    .unwrap()
                    .unwrap();
                assert_eq!(rows.next(), Some("0 1"));
                let vals: Vec<f64> = rows
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|x| x.parse().unwrap())
                    .collect();
                let result = from_lunar(local);
                assert_eq!(result.mask, vals[0] as u32);
                date_differences(t, result.times, &vals[4..11], &mut worst[0], 5e-5);
                assert!((local.penumbral_magnitude - vals[2]).abs() < 1e-9);
                assert!((local.umbral_magnitude - vals[3]).abs() < 1e-9);
            }
        }
    }
    for radius in [Almanac, Mean] {
        let selection = if radius == Almanac { "00" } else { "01" };
        let models = EclipseModels::default().with_moon_radius(radius);
        let mut input = String::new();
        let events = [
            jd(2460409.28),
            jd(2460232.19),
            jd(2456600.03),
            jd(2460763.95),
        ];
        for t in events {
            let (d, f) = t.parts();
            writeln!(input, "S {d} {f:.17e} {d} {f:.17e}").unwrap();
        }
        let stdout = eclipse_oracle(
            &root,
            "--solar-opm2-models",
            input,
            Some(Path::new(selection)),
        );
        let mut rows = stdout.lines();
        for t in events {
            let local = eph
                .solve_solar_eclipse_at_tt_with_models(t, models)
                .unwrap()
                .unwrap();
            assert_eq!(rows.next(), Some("0 1"));
            let vals: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            let result = from_solar(local);
            assert_eq!(result.mask, vals[0] as u32);
            date_differences(t, result.times, &vals[1..6], &mut worst[1], 1e-3);
        }
    }
    eprintln!("Eclipse model selections: worst lunar/solar contacts {worst:?} s");
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin global eclipse oracle"]
fn explicit_global_eclipse_optics() {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let parts = ["sun", "emb", "moon", "jupiter"].map(|n| root.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&parts, JplRelease::De441).unwrap();
    let mut no_jupiter = Ephemeris::load_opm2_parts(&parts[..3], JplRelease::De441).unwrap();
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let corrections = ApparentCorrections {
        deflectors: &deflectors,
        shapiro_delay: true,
        ..Default::default()
    };
    let invalid = ApparentCorrections {
        deflectors: &[],
        ..corrections
    };
    let no_delay = ApparentCorrections {
        shapiro_delay: false,
        ..corrections
    };
    let mut compared = [0; 2];
    for solar in [true, false] {
        let cases: &[(f64, u32)] = if solar {
            &[
                (2460409.28, 4),
                (2460232.19, 8),
                (2456600.03, 16),
                (2460763.95, 2),
            ]
        } else {
            &[(2460926.26, 4), (2460572.62, 2), (2460394.8, 1)]
        };
        let mut input = String::new();
        let mut max_peak = 0.0;
        let mut max_contacts = 0.0;
        let mut direct_peak = 0.0;
        let mut direct_contacts = 0.0;
        let mut shapiro_changes_peak = false;
        for &(near, _) in cases {
            let (day, fraction) = jd(near).parts();
            writeln!(input, "S {day} {fraction:.17e} {day} {fraction:.17e}").unwrap();
        }
        let mode = if solar {
            "--solar-opm2-shapiro"
        } else {
            "--lunar-opm2-shapiro"
        };
        let output = oracle(&root, mode, input);
        let mut rows = output.lines();
        for &(near, expected_kind) in cases {
            let near = jd(near);
            let lo = near.add_seconds(-2.0 * 86_400.0).unwrap();
            let hi = near.add_seconds(2.0 * 86_400.0).unwrap();
            let lo_ut1 = eph.tt_to_ut1(lo).unwrap();
            let hi_ut1 = eph.tt_to_ut1(hi).unwrap();
            let near_ut1 = eph.tt_to_ut1(near).unwrap();
            let (peak, contacts) = if solar {
                let old = eph.solve_solar_eclipse_at_tt(near).unwrap();
                let e = eph
                    .solve_solar_eclipse_at_tt_with_corrections(near, corrections)
                    .unwrap()
                    .unwrap();
                assert_eq!(solar_kind_mask(e) & 30, expected_kind);
                assert_ne!(Some(e), old);
                shapiro_changes_peak |= e.maximum
                    != eph
                        .solve_solar_eclipse_at_tt_with_corrections(near, no_delay)
                        .unwrap()
                        .unwrap()
                        .maximum;
                assert_eq!(
                    eph.search_solar_eclipse_tt_with_corrections(
                        lo,
                        hi,
                        EclipseSearchDirection::Next,
                        Default::default(),
                        corrections
                    )
                    .unwrap(),
                    Some(e)
                );
                let ut = eph
                    .solve_solar_eclipse_at_ut1_with_corrections(near_ut1, corrections)
                    .unwrap()
                    .unwrap();
                assert_eq!(
                    eph.search_solar_eclipse_ut1_with_corrections(
                        lo_ut1,
                        hi_ut1,
                        EclipseSearchDirection::Previous,
                        Default::default(),
                        corrections
                    )
                    .unwrap(),
                    Some(ut)
                );
                assert_eq!(eph.tt_to_ut1(e.maximum).unwrap(), ut.maximum);
                assert_eq!(eph.tt_to_ut1(e.contacts.p4).unwrap(), ut.contacts.p4);
                assert_eq!(eph.solve_solar_eclipse_at_tt(near).unwrap(), old);
                assert!(matches!(
                    no_jupiter.solve_solar_eclipse_at_tt_with_corrections(near, corrections),
                    Err(Error::MissingTarget(5))
                ));
                assert!(matches!(
                    eph.solve_solar_eclipse_at_tt_with_corrections(near, invalid),
                    Err(Error::InvalidApparentCorrections)
                ));
                (
                    e.maximum,
                    vec![
                        Some(e.contacts.p1),
                        e.contacts.c1,
                        e.contacts.c4,
                        Some(e.contacts.p4),
                    ],
                )
            } else {
                let old = eph.solve_lunar_eclipse_at_tt(near).unwrap();
                let e = eph
                    .solve_lunar_eclipse_at_tt_with_corrections(near, corrections)
                    .unwrap()
                    .unwrap();
                assert_eq!(lunar_kind_mask(e), expected_kind);
                assert_ne!(Some(e), old);
                shapiro_changes_peak |= e.maximum
                    != eph
                        .solve_lunar_eclipse_at_tt_with_corrections(near, no_delay)
                        .unwrap()
                        .unwrap()
                        .maximum;
                assert_eq!(
                    eph.search_lunar_eclipse_tt_with_corrections(
                        lo,
                        hi,
                        EclipseSearchDirection::Next,
                        &[e.kind],
                        corrections
                    )
                    .unwrap(),
                    Some(e)
                );
                let ut = eph
                    .solve_lunar_eclipse_at_ut1_with_corrections(near_ut1, corrections)
                    .unwrap()
                    .unwrap();
                assert_eq!(
                    eph.search_lunar_eclipse_ut1_with_corrections(
                        lo_ut1,
                        hi_ut1,
                        EclipseSearchDirection::Previous,
                        &[e.kind],
                        corrections
                    )
                    .unwrap(),
                    Some(ut)
                );
                assert_eq!(eph.tt_to_ut1(e.maximum).unwrap(), ut.maximum);
                assert_eq!(eph.tt_to_ut1(e.contacts.p4).unwrap(), ut.contacts.p4);
                assert_eq!(eph.solve_lunar_eclipse_at_tt(near).unwrap(), old);
                assert!(matches!(
                    no_jupiter.solve_lunar_eclipse_at_tt_with_corrections(near, corrections),
                    Err(Error::MissingTarget(5))
                ));
                assert!(matches!(
                    eph.solve_lunar_eclipse_at_tt_with_corrections(near, invalid),
                    Err(Error::InvalidApparentCorrections)
                ));
                (
                    e.maximum,
                    vec![
                        Some(e.contacts.p1),
                        e.contacts.u1,
                        e.contacts.u2,
                        e.contacts.u3,
                        e.contacts.u4,
                        Some(e.contacts.p4),
                    ],
                )
            };
            assert!(contacts.iter().flatten().copied().is_sorted());
            assert_eq!(rows.next(), Some("0 1"), "{mode} {near:?}: {output}");
            let row: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            let (peak_ref, contact_refs) = if solar {
                assert_eq!(row[0] as u32 & 30, expected_kind);
                (row[3], vec![row[1], row[2], row[4], row[5]])
            } else {
                assert_eq!(row[0] as u32, expected_kind);
                (
                    row[1],
                    vec![row[4], row[5], row[6], row[8], row[9], row[10]],
                )
            };
            // The two public solar solvers interpolate the same optical
            // deltas. Keep the C++ direct roots as an independent bound
            // on that shared approximation, not a cross-language tolerance.
            let public_tolerance = if solar { 0.001 } else { 50e-6 };
            date_differences(
                near,
                [Some(peak)],
                &[peak_ref],
                &mut max_peak,
                public_tolerance,
            );
            date_differences(
                near,
                contacts.iter().copied(),
                &contact_refs,
                &mut max_contacts,
                public_tolerance,
            );
            if solar {
                date_differences(near, [Some(peak)], &row[8..9], &mut direct_peak, 0.02);
                date_differences(
                    near,
                    contacts,
                    &[row[6], row[7], row[9], row[10]],
                    &mut direct_contacts,
                    0.02,
                );
            }
            compared[usize::from(solar)] += 1;
        }
        assert!(rows.next().is_none());
        assert!(shapiro_changes_peak, "{mode}: Shapiro flag had no effect");
        eprintln!("{mode}: peak maximum {max_peak:e} s, contacts maximum {max_contacts:e} s");
        if solar {
            eprintln!("C++ solar direct re-evaluation: peak {direct_peak:e} s, contacts {direct_contacts:e} s");
        }
    }
    assert_eq!(compared, [3, 4]);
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
                    (&row[4..11], 3, 1, 10e-6)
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

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin global eclipse oracle"]
fn profiled_ranges_and_direction_match_taiyin() {
    compare_profiled_ranges(false);
}

#[test]
#[ignore = "requires DE441 OPM2, Kaguya TLL1 and the Taiyin global eclipse oracle"]
fn profiled_ranges_with_explicit_optics_match_taiyin() {
    compare_profiled_ranges(true);
}

fn compare_profiled_ranges(corrected: bool) {
    use EclipseSearchDirection::{Next, Previous};
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let limb_path = PathBuf::from(std::env::var_os("TLL1_PATH").unwrap());
    let limb = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let models = if corrected {
        rust_eph::EclipseModels::with_limb_and_corrections(
            &limb,
            ApparentCorrections {
                deflectors: &deflectors,
                shapiro_delay: true,
                ..Default::default()
            },
        )
        .unwrap()
    } else {
        rust_eph::EclipseModels::with_limb(&limb)
    };
    let parts = ["sun", "emb", "moon", "jupiter"];
    let mut eph = Ephemeris::load_opm2_parts(
        parts[..3 + usize::from(corrected)]
            .iter()
            .map(|n| root.join(format!("{n}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let mut worst = [0.0_f64; 2];
    let mut count = [0; 2];
    let mut worst_solar_penumbra = 0.0_f64;
    let mut queries = 0;
    for solar in [true, false] {
        let mode = match (solar, corrected) {
            (true, true) => "--solar-opm2-tll1-shapiro",
            (false, true) => "--lunar-opm2-tll1-shapiro",
            (true, false) => "--solar-opm2-tll1",
            (false, false) => "--lunar-opm2-tll1",
        };
        let start = jd(if solar { 2_456_200.5 } else { 2_460_000.5 });
        let end = jd(2_461_080.5);
        let mut input = String::new();
        let mut expected = Vec::new();
        let (a, af) = start.parts();
        let (b, bf) = end.parts();
        for ut1 in [false, true] {
            let batch_code = if ut1 { 'u' } else { 't' };
            let directions = [
                (Next, if ut1 { 'g' } else { 'f' }),
                (Previous, if ut1 { 'c' } else { 'b' }),
            ];
            if solar {
                let batch = if ut1 {
                    Ephemeris::search_solar_eclipses_ut1_with_models
                } else {
                    Ephemeris::search_solar_eclipses_tt_with_models
                };
                let single = if ut1 {
                    Ephemeris::search_solar_eclipse_ut1_with_models
                } else {
                    Ephemeris::search_solar_eclipse_tt_with_models
                };
                for (mask, filter) in [
                    (0, SolarEclipseFilter::default()),
                    (
                        32 | 8 | 16,
                        SolarEclipseFilter {
                            kinds: &[SolarEclipseKind::Annular, SolarEclipseKind::Hybrid],
                            centrality: Some(SolarEclipseCentrality::Central),
                        },
                    ),
                ] {
                    let events = batch(&mut eph, start, end, filter, models).unwrap();
                    assert!(events.len() > 1);
                    writeln!(input, "{batch_code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                    expected.push(events.iter().copied().map(from_solar).collect::<Vec<_>>());
                    for (dir, code) in directions {
                        let pick = single(&mut eph, start, end, dir, filter, models).unwrap();
                        assert_eq!(
                            pick,
                            if dir == Next {
                                events.first()
                            } else {
                                events.last()
                            }
                            .copied()
                        );
                        writeln!(input, "{code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                        expected.push(pick.into_iter().map(from_solar).collect());
                    }
                    let &last = events.last().unwrap();
                    let before = last.maximum.add_seconds(-3600.0).unwrap();
                    let after = last.maximum.add_seconds(3600.0).unwrap();
                    assert_eq!(
                        single(&mut eph, before, last.maximum, Next, filter, models).unwrap(),
                        Some(last)
                    );
                    assert_eq!(
                        single(&mut eph, last.maximum, after, Next, filter, models).unwrap(),
                        None
                    );
                    assert_eq!(
                        single(&mut eph, before, last.maximum, Previous, filter, models).unwrap(),
                        None
                    );
                    assert_eq!(
                        batch(&mut eph, last.maximum, after, filter, models).unwrap(),
                        [last]
                    );
                }
            } else {
                let batch = if ut1 {
                    Ephemeris::search_lunar_eclipses_ut1_with_models
                } else {
                    Ephemeris::search_lunar_eclipses_tt_with_models
                };
                let single = if ut1 {
                    Ephemeris::search_lunar_eclipse_ut1_with_models
                } else {
                    Ephemeris::search_lunar_eclipse_tt_with_models
                };
                for (mask, kinds) in [(0, &[][..]), (4, &[LunarEclipseKind::Total][..])] {
                    let events = batch(&mut eph, start, end, kinds, models).unwrap();
                    assert!(events.len() > 1);
                    writeln!(input, "{batch_code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                    expected.push(events.iter().copied().map(from_lunar).collect::<Vec<_>>());
                    for (dir, code) in directions {
                        let pick = single(&mut eph, start, end, dir, kinds, models).unwrap();
                        assert_eq!(
                            pick,
                            if dir == Next {
                                events.first()
                            } else {
                                events.last()
                            }
                            .copied()
                        );
                        writeln!(input, "{code} {a} {af:.17e} {b} {bf:.17e} {mask}").unwrap();
                        expected.push(pick.into_iter().map(from_lunar).collect());
                    }
                    let &last = events.last().unwrap();
                    let before = last.maximum.add_seconds(-3600.0).unwrap();
                    let after = last.maximum.add_seconds(3600.0).unwrap();
                    assert_eq!(
                        single(&mut eph, before, last.maximum, Next, kinds, models).unwrap(),
                        Some(last)
                    );
                    assert_eq!(
                        single(&mut eph, last.maximum, after, Next, kinds, models).unwrap(),
                        None
                    );
                    assert_eq!(
                        single(&mut eph, before, last.maximum, Previous, kinds, models).unwrap(),
                        None
                    );
                    assert_eq!(
                        batch(&mut eph, last.maximum, after, kinds, models).unwrap(),
                        [last]
                    );
                }
            }
        }
        let output = eclipse_oracle(&root, mode, input, Some(&limb_path));
        let mut lines = output.lines();
        let i = usize::from(!solar);
        for (q, events) in expected.into_iter().enumerate() {
            queries += 1;
            let header = lines.next().unwrap();
            assert_eq!(header, format!("0 {}", events.len()), "{mode} {q}");
            for event in events {
                count[i] += 1;
                let row: Vec<f64> = lines
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(event.mask, row[0] as u32);
                let times = if solar { &row[1..] } else { &row[4..] };
                assert_eq!(event.times.len(), times.len());
                if solar {
                    date_differences(
                        start,
                        [event.times[0], event.times[4]],
                        &[times[0], times[4]],
                        &mut worst_solar_penumbra,
                        1e-3,
                    );
                }
                date_differences(
                    start,
                    event.times,
                    times,
                    &mut worst[i],
                    if solar { 1e-3 } else { 1e-5 },
                );
            }
        }
        assert!(lines.next().is_none());
    }
    // This shallow 2013 event is rejected by Taiyin's 30-second TLL1 guard.
    let (start, end) = (jd(2_456_437.0), jd(2_456_439.0));
    assert!(matches!(
        eph.search_lunar_eclipses_tt_with_limb(start, end, &[], &limb),
        Err(Error::LunarLimbContactDidNotConverge)
    ));
    assert_eq!(eph.search_lunar_eclipses_tt(start, end).unwrap().len(), 1);
    assert_eq!(
        eclipse_oracle(
            &root,
            "--lunar-opm2-tll1",
            "T 2456437 0 2456439 0\n".into(),
            Some(&limb_path)
        )
        .trim(),
        "-4 0"
    );
    eprintln!("{queries} profiled TT/UT1 queries, {count:?} matched Sun/Moon events, worst time difference {worst:?} s (solar P1/P4 {worst_solar_penumbra:e} s)");
}
