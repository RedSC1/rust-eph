use rust_eph::{
    register_orbit, ApparentCorrections, ApparentFrame, ApparentKinematics, DeflectionModel,
    Deflector, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, NutationModel,
    PrecessionModel,
};
use std::{
    io::Write,
    path::PathBuf,
    process::{Command, Stdio},
};

const DEFLECTORS: [Deflector; 2] = [
    Deflector::SUN,
    Deflector {
        body_id: 5,
        schwarzschild_radius_km: 2.819e-3,
        deflection_limit: 1e-9,
    },
];

#[test]
fn acceleration_never_approximates_a_custom_ephemeris_state() {
    let tt = JulianDate::from_parts(2_451_545, 0.0).unwrap();
    let coverage = (
        tt.add_seconds(-5000.0).unwrap(),
        tt.add_seconds(5000.0).unwrap(),
    );
    for (id, position) in [(10, [1.0e8, 1.0e7, 0.0]), (4, [0.0, 2.0e8, 1.0e7])] {
        register_orbit(
            "apparent_acc_without_fallback",
            id,
            0,
            coverage,
            move |_| Ok(position),
            |_| Ok([0.0; 3]),
        )
        .unwrap();
    }
    let mut eph = Ephemeris::from_source("apparent_acc_without_fallback").unwrap();
    let opts = ApparentCorrections::default();
    assert!(eph
        .apparent_state_from_body_tt_with_corrections(4, 0, tt, opts)
        .is_ok());
    assert!(matches!(
        eph.apparent_kinematics_from_body_tt(4, 0, tt, ApparentFrame::Icrf, opts),
        Err(Error::CustomOrbitNeedsAcceleration(10))
    ));
}

fn separation(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin apparent acceleration oracle"]
fn multiple_deflectors_shapiro_and_solar_disk_acceleration_match_taiyin() {
    let data = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "venus", "mars", "jupiter"].map(|s| data.join(format!("{s}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let mut request = Vec::new();
    let mut results = Vec::new();
    let mut shapiro_effect = 0.0_f64;
    let mut disk_effect = 0.0_f64;
    for (jd, target, observer, site) in [
        (2_451_545.0, 2, 399, None),
        (2_459_885.5, 4, 399, None),
        (2_460_409.263, 301, 399, None),
        (2_460_409.263, 301, 399, Some([-96.8, 32.78, 150.0])),
        (2_460_466.1458, 2, 399, None),
        (2_460_466.29, 2, 399, Some([18.95, 69.65, 20.0])),
        (2_460_466.1458, 2, 4, None),
        (2_460_466.1458, 5, 399, None),
        (2_460_466.1458, 10, 399, None),
        (2_597_639.5, 301, 399, None),
    ] {
        let tt = JulianDate::from_jd(jd).unwrap();
        let ut1 = eph.tt_to_ut1(tt).unwrap();
        let (td, tf) = tt.parts();
        let (ud, uf) = ut1.parts();
        let [lon, lat, height]: [f64; 3] = site.unwrap_or_default();
        for frame in [
            ApparentFrame::Icrf,
            ApparentFrame::MeanEclipticOfDate,
            ApparentFrame::TrueEclipticOfDate,
            ApparentFrame::J2000MeanEquator,
            ApparentFrame::Cirs,
        ] {
            let mut baseline = [[[0.0; 3]; 2]; 2];
            for model in [DeflectionModel::Erfa, DeflectionModel::SolarDisk] {
                for shapiro in [false, true] {
                    let opts = ApparentCorrections {
                        deflectors: &DEFLECTORS,
                        shapiro_delay: shapiro,
                        deflection_model: model,
                    };
                    let motion = if site.is_some() {
                        let site =
                            GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
                        eph.topocentric_kinematics_at(target, ut1, tt, site, frame, opts)
                            .unwrap()
                    } else {
                        let motion = eph
                            .apparent_kinematics_from_body_tt(target, observer, tt, frame, opts)
                            .unwrap();
                        let pv = eph
                            .apparent_state_from_body_tt_in_frame_with_corrections(
                                target, observer, tt, frame, opts,
                            )
                            .unwrap();
                        assert!(separation(&motion.position_km, &pv.position_km) < 1e-6);
                        assert!(separation(&motion.velocity_km_s, &pv.velocity_km_s) < 1e-11);
                        motion
                    };
                    baseline[model.taiyin_id() as usize][usize::from(shapiro)] =
                        motion.acceleration_km_s2;
                    let model = model.taiyin_id();
                    writeln!(request, "{target} {observer} {} {model} {} {} {td} {tf:.17e} {ud} {uf:.17e} {lon} {lat} {height}",
                        frame.taiyin_id(), u8::from(shapiro), u8::from(site.is_some())).unwrap();
                    results.push((
                        (jd, target, observer, frame, model, shapiro, site.is_some()),
                        motion,
                    ));
                }
            }
            if frame == ApparentFrame::Icrf {
                shapiro_effect = shapiro_effect.max(separation(&baseline[0][0], &baseline[0][1]));
                disk_effect = disk_effect.max(separation(&baseline[0][0], &baseline[1][0]));
            }
        }
    }
    let mut oracle = Command::new(std::env::var_os("APPARENT_ACCELERATION_ORACLE").unwrap())
        .arg(data)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = oracle.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(&request));
    let out = oracle.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(out.status.success(), "Taiyin status {}", out.status);
    let output = String::from_utf8(out.stdout).unwrap();
    assert_eq!(output.lines().count(), results.len());
    let mut maxima = [0.0_f64; 4];
    let mut icrf_acc_error = 0.0_f64;
    let mut effect_residual = [0.0_f64; 2];
    let mut reference = [[0.0; 3]; 4];
    let mut observed = [[0.0; 3]; 4];
    for (i, ((label, motion), values)) in results.iter().zip(output.lines()).enumerate() {
        let cpp: Vec<f64> = values
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(cpp.len(), 10);
        let ApparentKinematics {
            position_km,
            velocity_km_s,
            acceleration_km_s2,
            light_time_seconds,
            ..
        } = motion;
        let errors = [
            separation(position_km, &cpp[..3]),
            separation(velocity_km_s, &cpp[3..6]),
            separation(acceleration_km_s2, &cpp[6..9]),
            (light_time_seconds - cpp[9]).abs(),
        ];
        for (i, tolerance) in [3e-4, 1e-8, 1e-10, 1e-8].into_iter().enumerate() {
            assert!(
                errors[i] < tolerance,
                "{label:?}, quantity {i}: {:.3e}",
                errors[i]
            );
            maxima[i] = maxima[i].max(errors[i]);
        }
        if motion.frame == ApparentFrame::Icrf {
            icrf_acc_error = icrf_acc_error.max(errors[2]);
            let lane = i % 4;
            reference[lane].copy_from_slice(&cpp[6..9]);
            observed[lane] = *acceleration_km_s2;
            if lane == 3 {
                // Pairwise check of correction-only acceleration, retaining
                // Shapiro and confined-disc effects independently.
                for (k, switched) in [1, 2].into_iter().enumerate() {
                    let delta = |v: [[f64; 3]; 4]| -> [f64; 3] {
                        std::array::from_fn(|j| v[switched][j] - v[0][j])
                    };
                    effect_residual[k] =
                        effect_residual[k].max(separation(&delta(reference), &delta(observed)));
                }
            }
        }
    }
    assert!(shapiro_effect > icrf_acc_error && disk_effect > icrf_acc_error,
        "ICRF residual should distinguish both effects: Shapiro={shapiro_effect:e}, disk={disk_effect:e}, error={icrf_acc_error:e}");
    assert!(
        effect_residual[0] < shapiro_effect && effect_residual[1] < disk_effect,
        "correction-only mismatches: {effect_residual:?}"
    );
    println!("{} cases; max errors: {:?}; ICRF accel {icrf_acc_error:.3e}; Shapiro {shapiro_effect:.3e}; disk {disk_effect:.3e}",
        results.len(), maxima.map(|e| format!("{e:.3e}")));
    println!("correction-only residuals (Shapiro, disc): {effect_residual:?}");
}
