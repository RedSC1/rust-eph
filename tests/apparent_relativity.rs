use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    ApparentCorrections, ApparentFrame, Deflector, Ephemeris, Error, JplRelease, JulianDate,
};

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin apparent observer oracle"]
fn multi_deflection_and_shapiro_match_taiyin() {
    let shard = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "venus", "mars", "jupiter"]
            .map(|name| shard.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let deflectors = [
        Deflector::SUN,
        Deflector {
            body_id: 5,
            schwarzschild_radius_km: 2.819e-3,
            deflection_limit: 1e-9,
        },
    ];
    let mut oracle = Command::new(std::env::var_os("APPARENT_OBSERVER_ORACLE").unwrap())
        .arg(shard)
        .arg("--relativity")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let mut results = Vec::new();
    let mut delay_gain = 0.0_f64;
    for jd in [2451545.0, 2460409.263, 2460399.5, 2390000.25] {
        let tt = JulianDate::from_jd(jd).unwrap();
        let (day, fraction) = tt.parts();
        for (target, observer) in [(301, 399), (2, 399), (5, 399), (4, 2), (10, 399)] {
            let default = eph
                .apparent_from_body_tt(target, observer, tt, ApparentFrame::Icrf)
                .unwrap();
            let solar = eph
                .apparent_from_body_tt_with_corrections(
                    target,
                    observer,
                    tt,
                    ApparentFrame::Icrf,
                    ApparentCorrections::default(),
                )
                .unwrap();
            assert_eq!(solar, default);
            let mut delays = [0.0; 2];
            for shapiro in [false, true] {
                let options = ApparentCorrections {
                    deflectors: &deflectors,
                    shapiro_delay: shapiro,
                };
                let result = eph
                    .apparent_from_body_tt_with_corrections(
                        target,
                        observer,
                        tt,
                        ApparentFrame::Icrf,
                        options,
                    )
                    .unwrap();
                let mode = usize::from(shapiro);
                delays[mode] = result.light_time_seconds;
                writeln!(stdin, "{target} {observer} 0 {day} {fraction:.17} {mode}").unwrap();
                results.push(result.position_km);
            }
            delay_gain = delay_gain.max(delays[1] - delays[0]);
            assert!(delays[1] >= delays[0]);
        }
    }
    drop(stdin);
    let out = oracle.wait_with_output().unwrap();
    assert!(out.status.success(), "Taiyin status {}", out.status);
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(text.lines().count(), results.len());
    let mut maximum = 0.0_f64;
    for (line, rust) in text.lines().zip(&results) {
        let cpp: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(cpp.len(), 3);
        let error = rust
            .iter()
            .zip(cpp)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(error < 0.0003, "{error} km");
        maximum = maximum.max(error);
    }
    assert!(
        delay_gain > 1e-6,
        "Shapiro actually changes the travel time"
    );
    println!(
        "{} apparent places, max position error {:.3e} km; max Shapiro gain {:.3e} s",
        results.len(),
        maximum,
        delay_gain
    );
    let bad = [Deflector::SUN, Deflector::SUN];
    assert!(matches!(
        eph.apparent_tt_with_corrections(
            2,
            JulianDate::from_jd(2451545.0).unwrap(),
            ApparentFrame::Icrf,
            ApparentCorrections {
                deflectors: &bad,
                shapiro_delay: false
            }
        ),
        Err(Error::InvalidApparentCorrections)
    ));
}
