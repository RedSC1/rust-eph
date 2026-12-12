use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use luna_ephemeris::{ApparentFrame, Ephemeris, Error, JplRelease, JulianDate, StarCatalog};

fn required(name: &str) -> PathBuf {
    std::env::var_os(name)
        .unwrap_or_else(|| panic!("set {name}"))
        .into()
}

fn angular_distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let norm = |v: [f64; 3]| v[0].hypot(v[1]).hypot(v[2]);
    let (da, db) = (norm(a), norm(b));
    let a = a.map(|x| x / da);
    let b = b.map(|x| x / db);
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let dot: f64 = a.into_iter().zip(b).map(|(x, y)| x * y).sum();
    norm(cross).atan2(dot)
}

#[test]
#[ignore = "requires DE442 OPM2, the TSC1 lite catalog and a Taiyin oracle"]
fn body_star_minimum_matches_taiyin_on_the_same_opm2() {
    let bundle = required("DE442_OPM2_BUNDLE");
    let tsc1 = required("TAIYIN_LITE_TSC1");
    let catalog = StarCatalog::load_tsc1(&tsc1).unwrap();
    let files = ["sun", "emb", "moon", "venus"].map(|body| bundle.join(format!("{body}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    let cases = [
        (301, "Spica", 2_460_310.5, 2_460_370.5, 0.45, true),
        (301, "角宿一", 2_460_310.5, 2_460_370.5, 0.45, true),
        (301, "Regulus", 2_451_540.25, 2_451_570.5, 0.3, true),
        (10, "Regulus", 2_460_520.5, 2_460_575.5, 1.6, true),
        (2, "Sirius", 2_460_360.5, 2_460_560.5, 1.4, true),
        (301, "Spica", 2_460_310.5, 2_460_310.55, 0.1, false),
        (10, "Regulus", 2_460_520.5, 2_460_520.55, 0.1, false),
    ];
    let mut input = String::new();
    let mut queries = Vec::new();
    for (body, key, start, end, step, interior) in cases {
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        for scale in ['T', 'U'] {
            let (a, af) = start.parts();
            let (b, bf) = end.parts();
            writeln!(
                input,
                "{scale} {body} {key} {a} {af:.17e} {b} {bf:.17e} {step:.17e}"
            )
            .unwrap();
            queries.push((scale, body, key, start, end, step, interior));
        }
    }
    let mut child = Command::new(required("LUNA_BODY_STAR_ORACLE"))
        .arg(&bundle)
        .arg(&tsc1)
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
    let stdout = std::str::from_utf8(&result.stdout).unwrap();
    assert_eq!(stdout.lines().count(), queries.len());

    let (mut dt_max, mut da_max, mut dr_max) = (0_f64, 0_f64, 0_f64);
    for ((scale, body, key, start, end, step, interior), row) in
        queries.into_iter().zip(stdout.lines())
    {
        let expected: Vec<f64> = row
            .split_whitespace()
            .map(|part| part.parse().unwrap())
            .collect();
        assert_eq!(expected[0], 0.0, "{scale} {body} {key}: {row}");
        let star = catalog.find(key).unwrap().astrometry;
        let r = if scale == 'U' {
            eph.search_minimum_body_star_angular_separation_ut1(body, star, start, end, step)
        } else {
            eph.search_minimum_body_star_angular_separation_tt(body, star, start, end, step)
        }
        .unwrap();
        assert_eq!(
            start < r.time && r.time < end,
            interior,
            "{body} {key} {scale}: {r:?}"
        );
        let dt = (r.time.seconds_since(start) - expected[1]).abs();
        let da = (r.separation_rad - expected[2]).abs();
        let dr = (r.separation_rate_rad_per_day - expected[3]).abs();
        (dt_max, da_max, dr_max) = (dt_max.max(dt), da_max.max(da), dr_max.max(dr));
        assert!(
            dt < 0.02 && da < 2e-9 && dr < 2e-8,
            "{scale} {body} {key}: {dt:e} s, {da:e} rad, {dr:e} rad/day"
        );
        let tt = if scale == 'U' {
            eph.ut1_to_tt(r.time).unwrap()
        } else {
            r.time
        };
        let p = eph.apparent_tt(body, tt).unwrap();
        let s = eph.star_apparent_tt(star, tt, ApparentFrame::Icrf).unwrap();
        assert!((angular_distance(p.position_km, s.position_km) - r.separation_rad).abs() < 5e-11);
    }
    println!("14 minima: max time {dt_max:e} s, angle {da_max:e} rad, rate {dr_max:e} rad/day");
    let star = catalog.find("Spica").unwrap().astrometry;
    let start = JulianDate::from_jd(2_460_310.5).unwrap();
    let end = start.add_seconds(86400.0).unwrap();
    assert!(matches!(
        eph.search_minimum_body_star_angular_separation_tt(299, star, start, end, 0.4),
        Err(Error::MissingTarget(299))
    ));
}
