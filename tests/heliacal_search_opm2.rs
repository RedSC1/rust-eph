use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    Ephemeris, Error, GeodeticObserver, HeliacalEventKind, HeliacalExtinction, HeliacalModel,
    HeliacalOptions, HeliacalTarget, JplRelease, JulianDate, StarCatalog,
};

fn env(key: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")))
}

#[derive(Clone, Copy)]
struct Query {
    star: bool,
    kind: HeliacalEventKind,
    jd_ut1: f64,
    days: f64,
    lon: f64,
    lat: f64,
    expected: Option<bool>,
}

impl Query {
    fn kind_number(self) -> u32 {
        match self.kind {
            HeliacalEventKind::MorningFirst => 1,
            HeliacalEventKind::MorningLast => 2,
            HeliacalEventKind::EveningFirst => 3,
            HeliacalEventKind::EveningLast => 4,
        }
    }
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite and the Taiyin heliacal oracle"]
fn heliacal_daily_transitions_match_taiyin() {
    use HeliacalEventKind::*;
    let shard = env("DE441_OPM2_SHARD");
    let catalog_path = env("TAIYIN_LITE_TSC1");
    let catalog = StarCatalog::load_tsc1(&catalog_path).unwrap();
    let sirius = HeliacalTarget::catalog_star(catalog.find("sirius").unwrap()).unwrap();
    let venus = HeliacalTarget::Body {
        id: 2,
        magnitude: None,
    };
    let files = ["sun", "emb", "moon", "venus"].map(|name| shard.join(format!("{name}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De441).unwrap();
    let schaefer = HeliacalOptions {
        model: HeliacalModel::Schaefer1993,
        extinction: HeliacalExtinction::Measured(0.25),
        ..HeliacalOptions::default()
    };
    // Four transitions from the existing C++ Venus event regression. Search
    // a five-day window around each epoch, not a hard-coded event day.
    let mut queries = vec![];
    for (kind, epoch) in [
        (MorningFirst, 2_460_760.739_318),
        (MorningLast, 2_460_430.731_064),
        (EveningFirst, 2_460_497.270_655),
        (EveningLast, 2_460_749.272_281),
    ] {
        queries.push(Query {
            star: false,
            kind,
            jd_ut1: epoch - 2.0,
            days: 5.0,
            lon: 0.0,
            lat: 0.0,
            expected: Some(true),
        });
    }
    for kind in [MorningFirst, MorningLast, EveningFirst, EveningLast] {
        queries.push(Query {
            star: true,
            kind,
            jd_ut1: 2_460_310.5,
            days: 370.0,
            lon: 0.0,
            lat: 30.0,
            expected: None,
        });
    }
    // Polar summer: no complete window. Test a fractional bound that
    // excludes the ordinary Venus event, too.
    queries.push(Query {
        star: true,
        kind: MorningFirst,
        jd_ut1: 2_460_481.5,
        days: 3.0,
        lon: 15.0,
        lat: 80.0,
        expected: Some(false),
    });
    queries.push(Query {
        days: 0.01,
        expected: Some(false),
        ..queries[0]
    });

    let mut input = String::new();
    let mut results = Vec::new();
    for q in &queries {
        let start = JulianDate::from_jd(q.jd_ut1).unwrap();
        let (day, frac) = start.parts();
        let (name, mode, target, options) = if q.star {
            ("sirius", 0, sirius, HeliacalOptions::default())
        } else {
            ("venus", 6, venus, schaefer)
        };
        let site = GeodeticObserver::wgs84(q.lon.to_radians(), q.lat.to_radians(), 0.0);
        let kind = q.kind_number();
        let (lon, lat, days) = (q.lon, q.lat, q.days);
        writeln!(
            input,
            "{name} {mode} {day} {frac:.17} {lon} {lat} 0 {kind} {days}"
        )
        .unwrap();
        let result = eph
            .search_next_heliacal_visibility_ut1(target, start, q.kind, days, site, options)
            .unwrap_or_else(|err| panic!("{name} {kind} {start:?}: {err}"));
        results.push((start, result));
    }
    let mut child = Command::new(env("RUST_EPH_HELIACAL_ORACLE"))
        .args([&shard, &catalog_path, std::path::Path::new("search")])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(output.stdout).unwrap();
    let mut rows = output.lines();
    let mut maximum = [0.0_f64; 4];
    let mut star_events = 0;
    for ((start, result), q) in results.iter().zip(&queries) {
        let values: Vec<f64> = rows
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let label = format!(
            "star={} kind={:?} from {} for {}",
            q.star, q.kind, q.jd_ut1, q.days
        );
        if let Some(expected) = q.expected {
            assert_eq!(result.event.is_some(), expected, "{label}");
        }
        assert_eq!(result.event.is_some(), values.len() == 9, "{label}");
        assert_eq!(result.scanned_day_count, values[0] as u32, "{label}");
        assert_eq!(result.sampled_window_count, values[1] as u32, "{label}");
        assert!(
            result.visibility_evaluation_count >= 13 * result.sampled_window_count,
            "{label}"
        );
        eprintln!(
            "{label}: windows {}, evaluations Rust/C++ {}/{}",
            values[1], result.visibility_evaluation_count, values[2]
        );
        if let Some(event) = result.event {
            star_events += usize::from(q.star);
            assert_eq!(event.kind, q.kind);
            assert_eq!(values[3], f64::from(q.kind_number()));
            assert!(
                event.best_ut1 >= *start
                    && event.best_ut1 <= start.add_seconds(q.days * 86400.0).unwrap()
            );
            assert!(
                event.best_ut1 >= event.window_start_ut1 && event.best_ut1 <= event.window_end_ut1
            );
            assert_eq!(event.visibility.visible, values[8] == 1.0, "{label}");
            assert!(event.visibility.visible, "{label}");
            for (i, (got, expected)) in [
                event.best_ut1.seconds_since(*start),
                event.window_start_ut1.seconds_since(*start),
                event.window_end_ut1.seconds_since(*start),
                event.visibility.limiting_magnitude,
            ]
            .into_iter()
            .zip(&values[4..8])
            .enumerate()
            {
                let diff = (got - expected).abs();
                maximum[i] = maximum[i].max(diff);
                let tol = [0.01, 0.001, 0.001, 2e-6][i];
                assert!(
                    diff < tol,
                    "{label} field {i}: {got} vs {expected}, delta {diff}"
                );
            }
        }
    }
    assert!(rows.next().is_none());
    assert!(star_events > 0);
    assert_eq!(results[8].1.sampled_window_count, 0);
    assert_eq!(results[8].1.visibility_evaluation_count, 0);
    let (start, first) = results[0];
    let time = first.event.unwrap().best_ut1;
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    let boundary = eph
        .search_next_heliacal_visibility_ut1(venus, time, MorningFirst, 1.0, site, schaefer)
        .unwrap()
        .event
        .unwrap();
    assert_eq!(boundary.best_ut1, time);
    assert!(matches!(
        eph.search_next_heliacal_visibility_ut1(venus, start, MorningFirst, 0.0, site, schaefer),
        Err(Error::InvalidSearchInterval)
    ));
    let mut absent = Ephemeris::load_opm2_parts(&files[..3], JplRelease::De441).unwrap();
    assert!(matches!(
        absent.search_next_heliacal_visibility_ut1(venus, start, MorningFirst, 5.0, site, schaefer),
        Err(Error::MissingTarget(2))
    ));
    eprintln!("max [best seconds, window start seconds, window end seconds, limiting magnitude]: {maximum:?}");
}
