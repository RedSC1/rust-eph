use super::*;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

type Epochs = [Option<JulianDate>; 7];
type Row = (LunarEclipseKind, Epochs);

fn jd(value: f64) -> JulianDate {
    JulianDate::from_jd(value).unwrap()
}

fn timed_rows(
    eph: &mut Ephemeris,
    window: EclipseWindow,
    use_track: bool,
    output: &mut Vec<LunarEclipse>,
) {
    output.clear();
    eph.visit_global_lunar_eclipses(
        window,
        Scale::Tt,
        EclipseSearchDirection::Next,
        &[],
        EclipseModels::default(),
        use_track,
        |event| {
            output.push(event);
            ControlFlow::<()>::Continue(())
        },
    )
    .unwrap();
}

fn row(e: &LunarEclipse) -> Row {
    let c = e.contacts;
    (
        e.kind,
        [
            Some(e.maximum),
            Some(c.p1),
            c.u1,
            c.u2,
            c.u3,
            c.u4,
            Some(c.p4),
        ],
    )
}

fn compare(label: &str, baseline: &[Row], trial: &[Row]) {
    assert_eq!(baseline.len(), trial.len(), "{label}");
    let mut kind_counts = [0; 3];
    let mut peaks = Vec::new();
    let mut contacts = Vec::new();
    let mut worst_contact = (0.0, None, 0);
    for ((a, dates_a), (b, dates_b)) in baseline.iter().zip(trial) {
        assert_eq!(a, b, "{label} {:?}", dates_a[0]);
        kind_counts[match a {
            LunarEclipseKind::Penumbral => 0,
            LunarEclipseKind::Partial => 1,
            LunarEclipseKind::Total => 2,
        }] += 1;
        for (i, (ta, tb)) in dates_a.iter().zip(dates_b).enumerate() {
            assert_eq!(ta.is_some(), tb.is_some(), "{label} {:?} {i}", dates_a[0]);
            if let (Some(ta), Some(tb)) = (ta, tb) {
                let error_ms = 1e3 * ta.seconds_since(*tb).abs();
                if i == 0 {
                    peaks.push(error_ms);
                } else {
                    contacts.push(error_ms);
                    if error_ms > worst_contact.0 {
                        worst_contact = (error_ms, dates_a[0], i);
                    }
                }
            }
        }
    }
    peaks.sort_by(f64::total_cmp);
    contacts.sort_by(f64::total_cmp);
    let peak = peaks.last().copied().unwrap();
    let p95 = contacts[(contacts.len() - 1) * 95 / 100];
    println!("{label}: kinds {kind_counts:?}, peak max {peak:.6} ms; {} contacts, p95 {p95:.6} ms, worst {worst_contact:?}", contacts.len());
    assert!(peak < 0.5 && worst_contact.0 < 4.0, "{label}");
}

fn cpp_rows(oracle: &Path, path: &Path) -> [Vec<Row>; 2] {
    let output = Command::new(oracle).arg(path).output().unwrap();
    let log = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{log}");
    eprint!("{log}");
    let mut rows = [Vec::new(), Vec::new()];
    for line in String::from_utf8(output.stdout).unwrap().lines() {
        let mut fields = line.split_whitespace();
        let mode: usize = fields.next().unwrap().parse().unwrap();
        let kind = match fields.next().unwrap() {
            "1" => LunarEclipseKind::Penumbral,
            "2" => LunarEclipseKind::Partial,
            "4" => LunarEclipseKind::Total,
            k => panic!("unknown C++ lunar eclipse kind {k}"),
        };
        let dates = std::array::from_fn(|_| {
            let day = fields.next().unwrap().parse().unwrap();
            let fraction: f64 = fields.next().unwrap().parse().unwrap();
            fraction
                .is_finite()
                .then(|| JulianDate::from_parts(day, fraction).unwrap())
        });
        assert!(fields.next().is_none());
        rows[mode].push((kind, dates));
    }
    rows
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle and optionally the C++ lunar nine-point oracle"]
fn lunar_nine_point_contacts_on_opm2() {
    let path = PathBuf::from(std::env::var_os("LUNA_LUNAR_TRACK_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    let near = EclipseWindow::inclusive(jd(2_460_747.5), jd(2_460_750.5));
    let wide = EclipseWindow::inclusive(jd(2_287_184.5), jd(2_688_495.5));
    let mut single_us = [Vec::new(), Vec::new()];
    let mut wide_ms = [Vec::new(), Vec::new()];
    let mut events = [Vec::new(), Vec::new()];
    let mut single = Vec::new();
    for round in 0..9 {
        for offset in 0..2 {
            let i = (offset + round) % 2;
            let begin = Instant::now();
            for _ in 0..300 {
                timed_rows(&mut eph, near, i != 0, &mut single);
                assert_eq!(single.len(), 1);
            }
            if round > 0 {
                single_us[i].push(begin.elapsed().as_secs_f64() * 1e6 / 300.0);
            }
            let begin = Instant::now();
            timed_rows(&mut eph, wide, i != 0, &mut events[i]);
            if round > 0 {
                wide_ms[i].push(begin.elapsed().as_secs_f64() * 1e3);
            }
        }
    }
    let median = |a: &mut Vec<f64>| {
        a.sort_by(f64::total_cmp);
        (a[3] + a[4]) * 0.5
    };
    println!(
        "Rust exact/nine-point single us {:?}; sweep ms {:?}",
        single_us.each_mut().map(median),
        wide_ms.each_mut().map(median)
    );
    assert_eq!(events[0].len(), 2648);
    assert_eq!(
        eph.search_lunar_eclipses_tt(jd(2_287_184.5), jd(2_688_495.5))
            .unwrap(),
        events[1],
    );
    let rows = events.map(|e| e.iter().map(row).collect::<Vec<_>>());
    compare("Rust exact vs nine-point", &rows[0], &rows[1]);

    if let Some(oracle) = std::env::var_os("LUNA_LUNAR_TRACK_CPP") {
        let cpp = cpp_rows(Path::new(&oracle), &path);
        compare("C++ vs Rust exact", &cpp[0], &rows[0]);
        compare("C++ vs Rust nine-point", &cpp[1], &rows[1]);
    }
}
