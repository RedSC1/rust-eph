use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{Ephemeris, Error, JplRelease, JulianDate, LunarEclipse, LunarEclipseKind};

fn jd(x: f64) -> JulianDate {
    JulianDate::from_jd(x).unwrap()
}

fn file_path() -> std::ffi::OsString {
    std::env::var_os("DE441_BSP").expect("set DE441_BSP")
}

#[derive(Clone, Copy)]
struct Window {
    start: JulianDate,
    end: JulianDate,
    ut1: bool,
}

fn window(start: f64, end: f64, ut1: bool) -> Window {
    Window {
        start: jd(start),
        end: jd(end),
        ut1,
    }
}

fn oracle(windows: &[Window]) -> Vec<Vec<[f64; 18]>> {
    let mut input = String::new();
    for w in windows {
        let (a, af) = w.start.parts();
        let (b, bf) = w.end.parts();
        let scale = if w.ut1 { 'U' } else { 'T' };
        writeln!(input, "{scale} {a} {af:.17e} {b} {bf:.17e}").unwrap();
    }
    let mut process =
        Command::new(std::env::var_os("LUNA_ECLIPSE_ORACLE").expect("set LUNA_ECLIPSE_ORACLE"))
            .arg(file_path())
            .arg("--lunar-direct")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
    let mut stdin = process.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = process.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}: {}",
        result.status,
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    let mut rows = std::str::from_utf8(&result.stdout).unwrap().lines();
    let hits = windows
        .iter()
        .map(|w| {
            let mut header = rows.next().unwrap().split_whitespace();
            assert_eq!(
                header.next(),
                Some("0"),
                "C++ eclipse oracle failed at {:?}",
                w.start
            );
            let count: usize = header.next().unwrap().parse().unwrap();
            (0..count)
                .map(|_| {
                    let row: Vec<f64> = rows
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|s| s.parse().unwrap())
                        .collect();
                    <[f64; 18]>::try_from(row).unwrap()
                })
                .collect()
        })
        .collect();
    assert!(rows.next().is_none());
    hits
}

fn times(event: LunarEclipse) -> [Option<JulianDate>; 7] {
    let c = event.contacts;
    [
        Some(c.p1),
        c.u1,
        c.u2,
        Some(event.maximum),
        c.u3,
        c.u4,
        Some(c.p4),
    ]
}

fn assert_contacts(event: LunarEclipse) {
    let t = times(event);
    let present = match event.kind {
        LunarEclipseKind::Penumbral => [true, false, false, true, false, false, true],
        LunarEclipseKind::Partial => [true, true, false, true, false, true, true],
        LunarEclipseKind::Total => [true; 7],
    };
    assert_eq!(t.map(|v| v.is_some()), present);
    let mut previous = None;
    for t in t.into_iter().flatten() {
        assert!(previous.is_none_or(|p| p <= t));
        previous = Some(t);
    }
    assert!(event.penumbral_magnitude >= 0.0);
    match event.kind {
        LunarEclipseKind::Penumbral => assert!(event.umbral_magnitude < 0.0),
        LunarEclipseKind::Partial => assert!((0.0..1.0).contains(&event.umbral_magnitude)),
        LunarEclipseKind::Total => assert!(event.umbral_magnitude >= 1.0),
    }
}

fn collect(eph: &mut Ephemeris, w: Window) -> Vec<LunarEclipse> {
    let mut cursor = w.start;
    let mut out = Vec::new();
    while cursor < w.end {
        let event = if w.ut1 {
            eph.search_lunar_eclipse_ut1(cursor, w.end)
        } else {
            eph.search_lunar_eclipse_tt(cursor, w.end)
        }
        .unwrap();
        let Some(event) = event else { break };
        assert!(event.maximum > cursor && event.maximum <= w.end);
        assert_contacts(event);
        out.push(event);
        cursor = event.maximum;
    }
    out
}

#[test]
#[ignore = "requires the full DE441 BSP and the separately built C++ lunar eclipse oracle"]
fn same_de441_matches_taiyin_for_all_three_kinds_and_contacts() {
    let mut eph = Ephemeris::load_spk(file_path(), JplRelease::De441).unwrap();
    let windows = [
        window(2_451_544.5, 2_462_502.5, false), // 2000–2029
        window(2_460_392.5, 2_460_397.5, true),  // 2024-03-25 penumbral
        window(2_460_569.5, 2_460_575.5, true),  // 2024-09-18 partial
        window(2_460_924.5, 2_460_928.5, true),  // 2025-09-07 total
        window(2_460_413.5, 2_460_442.5, false), // ordinary full moon
        window(1_400_000.5, 1_401_095.5, true),  // historical UT1
    ];
    let mut kind_counts = [0; 3];
    let (mut max_time, mut max_contacts, mut max_mag) = (0_f64, [0_f64; 7], 0_f64);
    let mut max_direct = [0_f64; 7];
    let mut max_fit = [0_f64; 7];
    let mut worst = None;
    for (idx, (w, reference)) in windows.into_iter().zip(oracle(&windows)).enumerate() {
        let actual = collect(&mut eph, w);
        assert_eq!(actual.len(), reference.len(), "window {idx}");
        if (1..=3).contains(&idx) {
            assert_eq!(actual.len(), 1);
            assert_eq!(
                actual[0].kind,
                [
                    LunarEclipseKind::Penumbral,
                    LunarEclipseKind::Partial,
                    LunarEclipseKind::Total
                ][idx - 1]
            );
        } else if idx == 4 {
            assert!(actual.is_empty());
        }
        for (e, r) in actual.into_iter().zip(reference) {
            let k = match e.kind {
                LunarEclipseKind::Penumbral => 0,
                LunarEclipseKind::Partial => 1,
                LunarEclipseKind::Total => 2,
            };
            kind_counts[k] += 1;
            assert_eq!((1 << k) as f64, r[0], "{e:?}");
            let diff = (e.maximum.seconds_since(w.start) - r[1]).abs();
            max_time = max_time.max(diff);
            assert!(diff < 0.005, "{:?} {:e} s; window {idx}", e.maximum, diff);
            for (a, b) in [e.penumbral_magnitude, e.umbral_magnitude]
                .into_iter()
                .zip([r[2], r[3]])
            {
                max_mag = max_mag.max((a - b).abs());
                assert!((a - b).abs() < 1e-8, "{:?} magnitudes {a} {b}", e.maximum);
            }
            for (j, a) in times(e).into_iter().enumerate() {
                let (b, exact) = (r[4 + j], r[11 + j]);
                if let Some(t) = a {
                    assert!(b.is_finite(), "{:?} contact {j}", e.maximum);
                    let dt = (t.seconds_since(w.start) - b).abs();
                    let direct_dt = (t.seconds_since(w.start) - exact).abs();
                    let fit_dt = (b - exact).abs();
                    if dt >= max_contacts.into_iter().fold(0.0, f64::max) {
                        worst = Some((e.maximum.parts(), j, dt, fit_dt, direct_dt));
                    }
                    max_contacts[j] = max_contacts[j].max(dt);
                    max_fit[j] = max_fit[j].max(fit_dt);
                    max_direct[j] = max_direct[j].max(direct_dt);
                    assert!(
                        direct_dt < 0.00012,
                        "{:?} contact {j}: {direct_dt:e} s vs direct C++",
                        e.maximum
                    );
                    assert!(
                        dt < 0.1,
                        "{:?} contact {j}: {dt:e} s; window {idx}",
                        e.maximum
                    );
                } else {
                    assert!(
                        b.is_nan() && exact.is_nan(),
                        "{:?} inapplicable contact {j}",
                        e.maximum
                    );
                }
            }
        }
    }
    assert!(kind_counts.into_iter().all(|n| n > 0));
    println!("Global lunar eclipses by kind: {kind_counts:?}; max TT/UT1 delta {max_time:.6} s; max contact deltas [P1 U1 U2 max U3 U4 P4] {max_contacts:?} s; max magnitude delta {max_mag:.3e}");
    println!("C++ fitted vs direct {max_fit:?} s; Luna vs C++ direct {max_direct:?} s; worst (maximum, index, public diff, fit contribution, direct diff) {worst:?}");
}

#[test]
#[ignore = "requires the full DE441 BSP"]
fn bounds_use_maximum_and_require_real_coverage() {
    let mut eph = Ephemeris::load_spk(file_path(), JplRelease::De441).unwrap();
    for ut1 in [false, true] {
        let (start, end) = (jd(2_460_924.5), jd(2_460_928.5));
        let search = |e: &mut Ephemeris, a, b| {
            if ut1 {
                e.search_lunar_eclipse_ut1(a, b)
            } else {
                e.search_lunar_eclipse_tt(a, b)
            }
        };
        let peak = search(&mut eph, start, end).unwrap().unwrap();
        let just_before = peak.maximum.add_seconds(-1.0).unwrap();
        let just_after = peak.maximum.add_seconds(1.0).unwrap();
        let tight = search(&mut eph, just_before, peak.maximum)
            .unwrap()
            .unwrap();
        assert_eq!(tight, peak);
        assert!(tight.contacts.p1 < just_before && tight.contacts.p4 > just_after);
        assert!(search(&mut eph, peak.maximum, just_after)
            .unwrap()
            .is_none());
        assert!(matches!(
            search(&mut eph, peak.maximum, peak.maximum),
            Err(Error::InvalidSearchInterval)
        ));
    }
    let bsp_start = jd(2_451_545.0).add_seconds(-479_654_827_200.0).unwrap();
    assert!(matches!(
        eph.search_lunar_eclipse_tt(bsp_start, bsp_start.add_seconds(86_400.0).unwrap()),
        Err(Error::OutOfCoverage(_))
    ));
}
