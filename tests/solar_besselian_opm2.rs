use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    EclipseModels, EclipseMoonRadius, Ephemeris, Error, JplRelease, JulianDate,
    SolarBesselianElements, SolarBesselianFitOptions, SolarEclipseKind,
};

fn env(key: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")))
}

fn expected_values(e: SolarBesselianElements) -> [f64; 13] {
    [
        e.t_hours, e.x, e.y, e.zeta, e.d_deg, e.mu_deg, e.l1, e.l2, e.f1_deg, e.f2_deg, e.tan_f1,
        e.tan_f2, e.gamma,
    ]
}

fn angle_diff(a: f64, b: f64) -> f64 {
    (a - b + 180.0).rem_euclid(360.0) - 180.0
}

fn run_oracle(shard: PathBuf, input: String) -> String {
    let mut proc = Command::new(env("RUST_EPH_BESSELIAN_ORACLE"))
        .arg(shard)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = proc.stdin.take().unwrap();
    let send = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = proc.wait_with_output().unwrap();
    send.join().unwrap().unwrap();
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    String::from_utf8(output.stdout).unwrap()
}

fn elements(
    expected: SolarBesselianElements,
    oracle: &mut impl Iterator<Item = f64>,
    peak: &mut [f64; 13],
    label: &str,
) {
    for (i, p) in expected_values(expected).into_iter().enumerate() {
        let q = oracle.next().unwrap();
        let delta = if i == 5 { angle_diff(p, q) } else { p - q }.abs();
        assert!(
            delta < 2e-8,
            "{label} field {i}: {p} vs {q}, diff={delta:e}"
        );
        peak[i] = peak[i].max(delta);
    }
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin Besselian oracle"]
fn solar_besselian_elements_and_fits_match_taiyin() {
    compare_elements_and_fits(false);
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin Besselian oracle"]
fn almanac_besselian_elements_and_fits_match_taiyin() {
    compare_elements_and_fits(true);
}

fn compare_elements_and_fits(almanac: bool) {
    let models = EclipseModels::default().with_moon_radius(if almanac {
        EclipseMoonRadius::Almanac
    } else {
        EclipseMoonRadius::Mean
    });
    let shard = env("DE441_OPM2_SHARD");
    let paths = ["sun", "emb", "moon"].map(|key| shard.join(format!("{key}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let cases = [
        ("total", 2_460_409.28),
        ("annular", 2_460_232.19),
        ("hybrid", 2_456_600.03),
        ("hybrid 2023", 2_460_054.68),
        ("annular at the date line", 2_456_068.50125),
        ("partial", 2_460_763.95),
        ("no eclipse", 2_460_439.0),
    ];
    let fits: [_; 3] = [(8.0, 1.0, 1), (12.0, 1.0, 4), (10.25, 0.5, 7)];
    let mut input = String::new();
    for &(_, jd) in &cases {
        let center = JulianDate::from_jd(jd).unwrap();
        for h in [-4.125, 0.0, 4.125] {
            let (d, f) = center.add_seconds(h * 3600.0).unwrap().parts();
            writeln!(input, "{} {d} {f:.17}", if almanac { 'A' } else { 'E' }).unwrap();
        }
        let (d, f) = center.parts();
        for (span, step, degree) in fits {
            writeln!(
                input,
                "{} {d} {f:.17} {span} {step} {degree}",
                if almanac { 'Q' } else { 'P' }
            )
            .unwrap();
        }
    }
    let out = run_oracle(shard, input);
    let mut rows = out
        .lines()
        .map(|row| row.split_whitespace().map(|f| f.parse::<f64>().unwrap()));
    let (mut max_elements, mut max_coeff, mut max_fit_residual) = ([0.0_f64; 13], 0.0_f64, 0.0_f64);
    let mut tested_wrap = false;
    for (name, jd) in cases {
        let center = JulianDate::from_jd(jd).unwrap();
        let mut previous = None;
        for h in [-4.125, 0.0, 4.125] {
            let t = center.add_seconds(h * 3600.0).unwrap();
            let e = eph
                .solar_besselian_elements_tt_with_models(t, models)
                .unwrap();
            elements(e, &mut rows.next().unwrap(), &mut max_elements, name);
            let ut1 = eph.tt_to_ut1(t).unwrap();
            assert_eq!(
                e,
                eph.solar_besselian_elements_at_with_models(ut1, t, models)
                    .unwrap()
            );
            let shifted = eph
                .solar_besselian_elements_at_with_models(ut1.add_seconds(1.0).unwrap(), t, models)
                .unwrap();
            assert_eq!(e.x, shifted.x);
            assert!(
                (angle_diff(shifted.mu_deg, e.mu_deg) - 360.0 * 1.002_737_811_9 / 86_400.0).abs()
                    < 1e-9
            );
            tested_wrap |= previous.is_some_and(|mu: f64| mu - e.mu_deg > 180.0);
            previous = Some(e.mu_deg);
        }
        for (span, step, degree) in fits {
            let label = format!("{name} span {span} step {step} degree {degree}");
            let options = SolarBesselianFitOptions {
                span_hours: span,
                sample_step_hours: step,
                degree,
            };
            let p = eph
                .solar_besselian_polynomial_tt_with_models(center, options, models)
                .unwrap();
            assert_eq!(p.center_tt(), center);
            assert_eq!(p.options(), options);
            assert_eq!(
                p.center(),
                eph.solar_besselian_elements_tt_with_models(center, models)
                    .unwrap()
            );
            let mut row = rows.next().unwrap();
            elements(p.center(), &mut row, &mut max_elements, &label);
            let r = p.max_residual();
            for value in [r.x, r.y, r.zeta, r.d_deg, r.mu_deg, r.l1, r.l2] {
                let diff = (value - row.next().unwrap()).abs();
                assert!(diff < 2e-8, "{label}: residual difference {diff:e}");
                max_fit_residual = max_fit_residual.max(diff);
            }
            let c = p.coefficients();
            for (field, coefficients) in [c.x, c.y, c.zeta, c.d_deg, c.mu_deg, c.l1, c.l2]
                .into_iter()
                .enumerate()
            {
                for (i, value) in coefficients.into_iter().enumerate() {
                    let oracle = row.next().unwrap();
                    let diff = if field == 4 && i == 0 {
                        angle_diff(value, oracle)
                    } else {
                        value - oracle
                    }
                    .abs();
                    assert!(
                        diff < 2e-8,
                        "{label}: coefficient {field}/{i} difference {diff:e}"
                    );
                    assert!(i <= degree || value == 0.0);
                    max_coeff = max_coeff.max(diff);
                }
            }
            for h in [-0.4 * span, 0.0, 0.36 * span] {
                elements(p.evaluate(h).unwrap(), &mut row, &mut max_elements, &label);
            }
            assert!(row.next().is_none());
            assert!(matches!(p.evaluate(f64::NAN), Err(Error::InvalidEpoch)));
        }
    }
    assert!(rows.next().is_none());
    assert!(tested_wrap, "no reference grid crossed the 360° branch");
    let outside = JulianDate::from_jd(4_000_000.0).unwrap();
    assert!(matches!(
        eph.solar_besselian_elements_tt(outside),
        Err(Error::OutOfCoverage(_))
    ));
    eprintln!("21 instantaneous samples, 21 fits, 63 evaluations; max element differences {max_elements:?}; coefficients/residuals {max_coeff:e}/{max_fit_residual:e}");
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin Besselian oracle"]
fn solar_boundaries_match_taiyin_including_antimeridian_width() {
    let shard = env("DE441_OPM2_SHARD");
    let paths = ["sun", "emb", "moon"].map(|key| shard.join(format!("{key}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let date_line = JulianDate::from_parts(2_456_068, 0.50125).unwrap();
    let cases = [
        (
            "total",
            JulianDate::from_jd(2_460_409.28).unwrap(),
            -96.8,
            32.8,
        ),
        (
            "annular",
            JulianDate::from_jd(2_460_232.19).unwrap(),
            -106.7,
            35.1,
        ),
        (
            "hybrid",
            JulianDate::from_jd(2_456_600.03).unwrap(),
            11.5,
            0.4,
        ),
        (
            "partial",
            JulianDate::from_jd(2_460_763.95).unwrap(),
            -21.9,
            64.1,
        ),
        (
            "no eclipse",
            JulianDate::from_jd(2_460_439.0).unwrap(),
            0.0,
            0.0,
        ),
        (
            "date line -60s",
            date_line.add_seconds(-60.0).unwrap(),
            178.0,
            43.0,
        ),
        ("date line", date_line, 178.0, 43.0),
        (
            "date line +60s",
            date_line.add_seconds(60.0).unwrap(),
            178.0,
            43.0,
        ),
    ];
    let mut input = String::new();
    for (_, tt, lon, lat) in cases {
        let (d, f) = tt.parts();
        writeln!(input, "B {d} {f:.17} {lon} {lat}").unwrap();
        let (d, f) = eph.tt_to_ut1(tt).unwrap().parts();
        writeln!(input, "U {d} {f:.17} {lon} {lat}").unwrap();
    }
    let output = run_oracle(shard, input);
    let mut rows = output.lines();
    let (mut coordinates, mut width) = (0.0_f64, 0.0_f64);
    for (name, tt, lon, lat) in cases {
        let ut1 = eph.tt_to_ut1(tt).unwrap();
        for use_ut1 in [false, true] {
            let b = if use_ut1 {
                eph.local_solar_eclipse_boundary_ut1(ut1, lon, lat)
            } else {
                eph.local_solar_eclipse_boundary_tt(tt, lon, lat)
            }
            .unwrap();
            let row: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(row.len(), 12);
            assert_eq!(
                b.center_kind,
                match row[0] as i32 {
                    0 => None,
                    4 => Some(SolarEclipseKind::Total),
                    8 => Some(SolarEclipseKind::Annular),
                    unexpected => panic!("unexpected center kind {unexpected}"),
                },
                "{name}"
            );
            for (point, i) in [
                (b.center_line, 1),
                (b.umbral_north_limit, 3),
                (b.umbral_south_limit, 5),
                (b.penumbral_north_limit, 8),
                (b.penumbral_south_limit, 10),
            ] {
                if let Some(p) = point {
                    assert_eq!(p.jd_ut1, ut1);
                    if !use_ut1 {
                        assert_eq!(p.jd_tt, tt);
                    }
                    let delta = angle_diff(p.longitude_deg, row[i])
                        .abs()
                        .max((p.latitude_deg - row[i + 1]).abs());
                    assert!(
                        row[i].is_finite() && row[i + 1].is_finite() && delta < 1e-7,
                        "{name} UT1={use_ut1} column {i}: {p:?} vs {:?}, diff={delta:e}",
                        &row[i..i + 2]
                    );
                    coordinates = coordinates.max(delta);
                } else {
                    assert!(row[i].is_nan() && row[i + 1].is_nan(), "{name} column {i}");
                }
            }
            if let Some(w) = b.umbral_width_km {
                let delta = (w - row[7]).abs();
                assert!(
                    delta < 1e-5,
                    "{name} UT1={use_ut1} width: {w} vs {}, diff={delta:e}",
                    row[7]
                );
                width = width.max(delta);
            } else {
                assert!(row[7].is_nan(), "{name} missing width");
            }
            if name.starts_with("date line") {
                assert!((237.0..237.2).contains(&b.umbral_width_km.unwrap()));
            }
            if name == "date line" {
                let n = b.umbral_north_limit.unwrap();
                let s = b.umbral_south_limit.unwrap();
                assert!((n.longitude_deg - s.longitude_deg).abs() > 180.0);
            }
        }
    }
    assert!(rows.next().is_none());
    assert!(matches!(
        eph.local_solar_eclipse_boundary_tt(date_line, 0.0, 91.0),
        Err(Error::InvalidObserver)
    ));
    assert!(matches!(
        eph.local_solar_eclipse_boundary_tt(JulianDate::from_jd(4_000_000.0).unwrap(), 0.0, 0.0),
        Err(Error::OutOfCoverage(_))
    ));
    eprintln!("16 TT/UT1 boundaries; max position difference {coordinates:e} deg; max width difference {width:e} km");
}
