use std::f64::consts::PI;
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    BodyPhenomena, Ephemeris, Error, JplRelease, JulianDate, MOON_MEAN_RADIUS_KM,
};

// Use the published Taiyin/Swiss apparent-disc radii for the built-in
// comparison. Luna itself never looks up a radius from this list.
const BODIES: [(i32, f64); 10] = [
    (10, 696_000.0),
    (301, 1_737.5),
    (199, 2_439.4),
    (299, 6_051.8),
    (4, 3_389.5),
    (5, 69_911.0),
    (6, 58_232.0),
    (7, 25_362.0),
    (8, 24_622.0),
    (9, 1_188.3),
];
// Units: arcsec, fraction, arcsec, arcsec. Native Swiss uses a different
// phase triangle, so it has a separate bound from the matched comparison.
const LIMITS: [[f64; 4]; 3] = [
    [2e-7, 1e-11, 2e-7, 1e-8],
    [28.0, 6.5e-5, 0.002, 2e-5],
    [0.002, 5e-9, 0.002, 2e-5],
];

fn vector(p: BodyPhenomena) -> [f64; 4] {
    [
        p.phase_angle_rad,
        p.illuminated_fraction,
        p.solar_elongation_rad,
        p.apparent_diameter_rad,
    ]
}

#[test]
#[ignore = "requires local DE441, Taiyin and Swiss .se3 reference files"]
fn phenomena_against_taiyin_and_swiss() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let epochs = [
        (2_451_545, 0.0),
        (2_440_587, 0.5),
        (2_453_164, 0.83), // Venus near inferior conjunction / 2004 transit.
        (2_458_799, 0.137),
        (2_460_394, 0.8),  // March 2024 full Moon.
        (2_460_409, 0.26), // April 2024 solar eclipse / new Moon.
        (2_460_503, 0.013),
        (2_460_826, 0.352),
    ]
    .into_iter()
    .chain((0..36).map(|i| (2_460_310 + 11 * i, 0.137 + i as f64 * 0.013)));
    let mut input = String::new();
    let mut queries = Vec::new();
    for (day, fraction) in epochs {
        let tt = JulianDate::from_parts(day, fraction).unwrap();
        for (target, radius) in BODIES {
            writeln!(input, "{target} {day} {fraction:.17e} {radius:.17e}").unwrap();
            queries.push((tt, target, radius, true));
        }
    }
    let tt = JulianDate::from_parts(2_460_409, 0.26).unwrap();
    for (target, radius) in [
        (10, 695_700.0),
        (301, MOON_MEAN_RADIUS_KM),
        (299, 5000.0),
        (8, 25_000.0),
    ] {
        let (day, fraction) = tt.parts();
        writeln!(input, "{target} {day} {fraction:.17e} {radius:.17e}").unwrap();
        queries.push((tt, target, radius, false));
    }

    let mut child =
        Command::new(std::env::var_os("PHENOMENA_ORACLE").expect("set PHENOMENA_ORACLE"))
            .arg(&bsp)
            .arg(std::env::var_os("SWISS_EPHE_PATH").expect("set SWISS_EPHE_PATH"))
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{}: {}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(out.stdout).unwrap();
    let mut rows = output.lines();
    let version = rows.next().unwrap();
    assert_eq!(rows.clone().count(), queries.len());
    let count = queries.len();
    let mut maximum = [[0.0_f64; 4]; 3];
    let mut worst_target = [[0; 4]; 3];
    for ((tt, target, radius, canonical_radius), row) in queries.into_iter().zip(rows) {
        let raw: Vec<f64> = row.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(raw.len(), 12);
        assert!(raw.iter().all(|x| x.is_finite()));
        let p = eph.phenomena_tt(target, tt, radius).unwrap();
        assert!((0.0..=PI).contains(&p.phase_angle_rad));
        assert!((0.0..=PI).contains(&p.solar_elongation_rad));
        assert!((0.0..=1.0).contains(&p.illuminated_fraction));
        assert!((0.0..PI).contains(&p.apparent_diameter_rad));
        let actual = vector(p);
        for (i, reference) in raw.chunks_exact(4).enumerate() {
            for j in 0..4 {
                if i == 1 && j == 1 && target == 10 {
                    assert_eq!(reference[1], 0.0);
                    assert_eq!(p.illuminated_fraction, 1.0);
                    continue; // Different convention for the light source itself.
                }
                if i == 1 && j == 3 && !canonical_radius {
                    continue; // Native Swiss diameter always uses its built-in radius.
                }
                let error = (actual[j] - reference[j]).abs();
                let error = if j == 1 {
                    error
                } else {
                    error.to_degrees() * 3600.0
                };
                assert!(
                    error < LIMITS[i][j],
                    "reference {i}, field {j}, target {target}, {tt:?}, radius {radius}: {error}"
                );
                if error > maximum[i][j] {
                    maximum[i][j] = error;
                    worst_target[i][j] = target;
                }
            }
        }
    }
    println!(
        "{count} cases: phase arcsec, illumination fraction, elongation arcsec, diameter arcsec"
    );
    println!("Taiyin {:?}; targets {:?}", maximum[0], worst_target[0]);
    println!(
        "Swiss {version} native {:?}; targets {:?}",
        maximum[1], worst_target[1]
    );
    println!(
        "Swiss {version} matched triangle/radius {:?}; targets {:?}",
        maximum[2], worst_target[2]
    );
}

#[test]
#[ignore = "requires the local DE441 BSP"]
fn phenomena_radius_timescale_and_missing_target_contract() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(bsp, JplRelease::De441).unwrap();
    let ut1 = JulianDate::from_parts(2_460_409, 0.26).unwrap();
    let tt = eph.ut1_to_tt(ut1).unwrap();
    let moon = eph.phenomena_ut1(301, ut1, MOON_MEAN_RADIUS_KM).unwrap();
    assert_eq!(
        moon,
        eph.phenomena_tt(301, tt, MOON_MEAN_RADIUS_KM).unwrap()
    );
    assert!(moon.phase_angle_rad.to_degrees() > 179.0 && moon.illuminated_fraction < 0.0001);
    let full_tt = JulianDate::from_parts(2_460_394, 0.8).unwrap();
    let full = eph.phenomena_tt(301, full_tt, MOON_MEAN_RADIUS_KM).unwrap();
    assert!(full.phase_angle_rad.to_degrees() < 2.0 && full.illuminated_fraction > 0.999);
    let larger = eph
        .phenomena_ut1(301, ut1, 2.0 * MOON_MEAN_RADIUS_KM)
        .unwrap();
    assert_eq!(larger.phase_angle_rad, moon.phase_angle_rad);
    assert_eq!(larger.illuminated_fraction, moon.illuminated_fraction);
    assert_eq!(larger.solar_elongation_rad, moon.solar_elongation_rad);
    assert!((0.5 * larger.apparent_diameter_rad).sin() > (0.5 * moon.apparent_diameter_rad).sin());
    let range = eph.apparent_tt(301, tt).unwrap().distance_km;
    assert!(
        (larger.apparent_diameter_rad - 2.0 * (2.0 * MOON_MEAN_RADIUS_KM / range).asin()).abs()
            < 1e-15
    );
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            eph.phenomena_tt(301, tt, bad),
            Err(Error::InvalidBodyRadius)
        ));
    }
    assert!(matches!(
        eph.phenomena_tt(301, tt, range),
        Err(Error::ObserverOnOrInsideDisc)
    ));
    assert!(matches!(
        eph.phenomena_tt(499, tt, 3389.5),
        Err(Error::MissingTarget(499))
    ));
    assert!(eph.phenomena_tt(4, tt, 3389.5).is_ok());
    for unavailable in [0, 399] {
        assert!(matches!(
            eph.phenomena_tt(unavailable, tt, range),
            Err(Error::UndefinedDirection)
        ));
    }
    let outside = JulianDate::from_jd(-4_000_000.0).unwrap();
    assert!(matches!(
        eph.phenomena_tt(301, outside, MOON_MEAN_RADIUS_KM),
        Err(Error::OutOfCoverage(_))
    ));
}
