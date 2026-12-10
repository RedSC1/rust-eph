use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{Ephemeris, Error, JplRelease, JulianDate, SolarEclipse, SolarEclipseKind};

fn jd(x: f64) -> JulianDate {
    JulianDate::from_jd(x).unwrap()
}

fn bsp() -> std::ffi::OsString {
    std::env::var_os("DE441_BSP").expect("set DE441_BSP")
}

fn search(
    eph: &mut Ephemeris,
    start: JulianDate,
    end: JulianDate,
    ut1: bool,
) -> Result<Option<SolarEclipse>, Error> {
    if ut1 {
        eph.search_solar_eclipse_ut1(start, end)
    } else {
        eph.search_solar_eclipse_tt(start, end)
    }
}

#[test]
#[ignore = "requires DE441 and the separately built C++ eclipse oracle"]
fn global_solar_eclipses_match_taiyin() {
    use SolarEclipseKind::*;
    let windows = [
        (2_451_544.5, 2_462_502.5, false, None),         // 2000–2029
        (2_460_762.5, 2_460_764.5, true, Some(Partial)), // 2025-03-29
        (2_460_408.5, 2_460_410.5, true, Some(Total)),   // 2024-04-08
        (2_460_230.5, 2_460_232.5, true, Some(Annular)), // 2023-10-14
        (2_460_053.5, 2_460_056.5, false, Some(Hybrid)), // 2023-04-20
        (2_456_599.5, 2_456_601.5, false, Some(Hybrid)), // 2013-11-03
        (2_460_427.5, 2_460_442.5, false, None),         // ordinary May 2024 new moon
        (1_400_000.5, 1_401_095.5, true, None),          // ancient UT1
    ];
    compare_solar_windows(&windows, true);
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard"]
fn short_hybrid_is_not_missed_on_opm2() {
    let root = std::path::PathBuf::from(
        std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"),
    );
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let e = eph
        .search_solar_eclipse_tt(jd(2_456_599.5), jd(2_456_601.5))
        .unwrap()
        .unwrap();
    assert_eq!(e.kind, SolarEclipseKind::Hybrid);
    assert!(e.contacts.c1.unwrap() < e.maximum && e.maximum < e.contacts.c4.unwrap());
}

#[test]
#[ignore = "requires the J2000 DE441 OPM2 shard"]
fn solar_search_preserves_peak_window_in_tt_and_ut1() {
    let root = std::path::PathBuf::from(
        std::env::var_os("DE441_OPM2_SHARD").expect("set DE441_OPM2_SHARD"),
    );
    let paths = ["sun", "emb", "moon"].map(|name| root.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    for ut1 in [false, true] {
        let start = jd(2_456_599.5);
        let end = jd(2_456_601.5);
        let e = search(&mut eph, start, end, ut1).unwrap().unwrap();
        let before = e.maximum.add_seconds(-0.001).unwrap();
        assert_eq!(search(&mut eph, start, before, ut1).unwrap(), None);
        assert_eq!(search(&mut eph, e.maximum, end, ut1).unwrap(), None);
        // The same contacts are returned even when both fall outside the window.
        assert!(e.contacts.p1 < before && e.maximum < e.contacts.p4);
        assert_eq!(search(&mut eph, before, e.maximum, ut1).unwrap(), Some(e));
    }
}

#[test]
#[ignore = "requires DE441 and the separately built C++ eclipse oracle"]
fn remote_global_solar_eclipses_match_taiyin() {
    // The non-interpolated oracle brackets within ±1 s of the C++ public
    // result, so compare just the public interpolated paths at these epochs.
    compare_solar_windows(
        &[
            (-3_090_000.5, -3_089_270.5, false, None), // remote past TT
            (7_990_000.5, 7_990_730.5, false, None),   // remote future TT
        ],
        false,
    );
}

fn compare_solar_windows(
    windows: &[(f64, f64, bool, Option<SolarEclipseKind>)],
    direct_check: bool,
) {
    use SolarEclipseKind::*;
    let mut inputs = String::new();
    for &(a, b, ut1, _) in windows {
        let (day0, frac0) = jd(a).parts();
        let (day1, frac1) = jd(b).parts();
        let scale = if ut1 { 'U' } else { 'T' };
        writeln!(inputs, "{scale} {day0} {frac0:.17e} {day1} {frac1:.17e}").unwrap();
    }
    let mut oracle =
        Command::new(std::env::var_os("LUNA_ECLIPSE_ORACLE").expect("set LUNA_ECLIPSE_ORACLE"))
            .arg(bsp())
            .arg(if direct_check {
                "--solar"
            } else {
                "--solar-public"
            })
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(inputs.as_bytes()));
    let output = oracle.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    writer.join().unwrap().unwrap();
    let mut rows = std::str::from_utf8(&output.stdout).unwrap().lines();
    let mut eph = Ephemeris::load_spk(bsp(), JplRelease::De441).unwrap();
    let (mut counts, mut public, mut direct, mut oracle_delta) =
        ([0; 4], [0_f64; 5], [0_f64; 5], [0_f64; 5]);
    let mut worst_direct = [None; 5];
    for &(a, b, ut1, expected) in windows {
        let (start, end) = (jd(a), jd(b));
        let mut header = rows.next().unwrap().split_whitespace();
        assert_eq!(header.next(), Some("0"), "C++ failed in {a}–{b}");
        let count: usize = header.next().unwrap().parse().unwrap();
        if expected.is_some() {
            assert_eq!(count, 1);
        }
        if a == 2_460_427.5 {
            assert_eq!(count, 0);
        }
        let mut cursor = start;
        for _ in 0..count {
            let e = search(&mut eph, cursor, end, ut1)
                .unwrap()
                .unwrap_or_else(|| panic!("Rust missed a C++ event after {cursor:?} in {a}–{b}"));
            assert!(cursor < e.maximum && e.maximum <= end);
            cursor = e.maximum;
            if let Some(kind) = expected {
                assert_eq!(e.kind, kind);
            }
            let values = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(values.len(), if direct_check { 11 } else { 6 });
            let k = match e.kind {
                Partial => 0,
                Total => 1,
                Annular => 2,
                Hybrid => 3,
            };
            counts[k] += 1;
            let c = e.contacts;
            let kind_flag = 1 << (k + 1);
            let centrality_flag = if c.c1.is_some() { 1 << 5 } else { 1 << 6 };
            assert_eq!(values[0] as u32, kind_flag | centrality_flag, "{e:?}");
            let t = [Some(c.p1), c.c1, Some(e.maximum), c.c4, Some(c.p4)];
            assert_eq!(c.c1.is_some(), c.c4.is_some());
            let mut previous = None;
            for (i, contact) in t.into_iter().enumerate() {
                if let Some(t) = contact {
                    assert!(previous.is_none_or(|prev| prev <= t), "{e:?}");
                    previous = Some(t);
                    let seconds = t.seconds_since(start);
                    let p = values[1 + i];
                    assert!(p.is_finite(), "{e:?}");
                    let public_difference = (seconds - p).abs();
                    public[i] = public[i].max(public_difference);
                    let tolerance = if i == 2 { 0.00025 } else { 0.0015 };
                    assert!(
                        public_difference < tolerance,
                        "public C++ contact {i}: {public_difference:e} s, {e:?}"
                    );
                    if direct_check {
                        let d = values[6 + i];
                        assert!(d.is_finite(), "{e:?}");
                        let dt = (seconds - d).abs();
                        if dt > direct[i] {
                            direct[i] = dt;
                            worst_direct[i] = Some(e.maximum.parts());
                        }
                        oracle_delta[i] = oracle_delta[i].max((p - d).abs());
                        assert!(dt < 0.020, "direct C++ contact {i}: {dt} s, {e:?}");
                    }
                } else {
                    assert!(values[1 + i].is_nan(), "{e:?}");
                    if direct_check {
                        assert!(values[6 + i].is_nan(), "{e:?}");
                    }
                }
            }
        }
        assert!(
            search(&mut eph, cursor, end, ut1).unwrap().is_none(),
            "extra event in {a}–{b}"
        );
    }
    assert!(rows.next().is_none());
    if direct_check {
        assert!(counts.into_iter().all(|count| count > 0));
        println!("Solar eclipses [partial total annular hybrid]: {counts:?}; maxima [P1 C1 greatest C4 P4] in seconds: public C++ {public:?}; direct C++ {direct:?}; public/direct C++ {oracle_delta:?}; direct worst JD {worst_direct:?}");
    } else {
        assert!(counts.into_iter().sum::<usize>() > 0);
        println!("Remote solar eclipses [partial total annular hybrid]: {counts:?}; public differences in seconds [P1 C1 greatest C4 P4] {public:?}");
    }
}

#[test]
#[ignore = "requires DE441"]
fn global_solar_bounds_and_error_contract() {
    let mut eph = Ephemeris::load_spk(bsp(), JplRelease::De441).unwrap();
    let (start, end) = (jd(2_460_408.5), jd(2_460_410.5));
    for ut1 in [false, true] {
        let e = search(&mut eph, start, end, ut1).unwrap().unwrap();
        let before = e.maximum.add_seconds(-1.0).unwrap();
        let after = e.maximum.add_seconds(1.0).unwrap();
        assert_eq!(search(&mut eph, before, e.maximum, ut1).unwrap(), Some(e));
        assert!(search(&mut eph, e.maximum, after, ut1).unwrap().is_none());
        assert!(e.contacts.p1 < before && e.contacts.p4 > after);
        assert!(matches!(
            search(&mut eph, e.maximum, e.maximum, ut1),
            Err(Error::InvalidSearchInterval)
        ));
    }
    let bsp_start = jd(2_451_545.0).add_seconds(-479_654_827_200.0).unwrap();
    assert!(matches!(
        eph.search_solar_eclipse_tt(bsp_start, bsp_start.add_seconds(86_400.0).unwrap()),
        Err(Error::OutOfCoverage(_))
    ));
    let bsp_end = jd(2_451_545.0).add_seconds(479_387_937_600.0).unwrap();
    assert!(matches!(
        eph.search_solar_eclipse_tt(
            bsp_end.add_seconds(60.0).unwrap(),
            bsp_end.add_seconds(120.0).unwrap()
        ),
        Err(Error::OutOfCoverage(_))
    ));
}
