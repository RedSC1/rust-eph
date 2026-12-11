use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApparentFrame, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, NutationModel,
    PrecessionModel, StarAstrometry, StarCatalog,
};

const AU_KM: f64 = 149_597_870.7;
const ARCSEC_PER_RAD: f64 = 3600.0 * 180.0 / std::f64::consts::PI;
const FRAMES: [ApparentFrame; 3] = [
    ApparentFrame::Icrf,
    ApparentFrame::TrueEquatorOfDate,
    ApparentFrame::TrueEclipticOfDate,
];

fn required(name: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(name).unwrap_or_else(|| panic!("set {name}")))
}

// Read only the two ICRS records from the installed Swiss test catalog.
// The numeric astrometry is not vendored in the Rust package.
fn swiss_astrometry(dir: &Path, key: &str) -> StarAstrometry {
    let file = std::fs::read(dir.join("sefstars.txt")).unwrap();
    let text = String::from_utf8_lossy(&file);
    let cols = text
        .lines()
        .filter(|line| !line.trim_start().starts_with('#'))
        .map(|line| line.split(',').map(str::trim).collect::<Vec<_>>())
        .find(|cols| cols.len() >= 14 && cols[1] == key && cols[2] == "ICRS")
        .unwrap_or_else(|| panic!("no matching Swiss ICRS astrometry for {key}"));
    let f = |i: usize| cols[i].parse::<f64>().unwrap();
    let ra = (f(5) / 3600.0 + f(4) / 60.0 + f(3)) * 15.0;
    let dec = if cols[6].starts_with('-') {
        f(6) - f(7) / 60.0 - f(8) / 3600.0
    } else {
        f(6) + f(7) / 60.0 + f(8) / 3600.0
    };
    StarAstrometry {
        right_ascension_rad: ra.to_radians(),
        declination_rad: dec.to_radians(),
        pm_ra_cos_dec_mas_per_year: f(9),
        pm_dec_mas_per_year: f(10),
        radial_velocity_km_s: f(11),
        parallax_mas: f(12),
        reference_tdb: JulianDate::from_jd(2_451_545.0).unwrap(),
    }
}

fn separation(lon: f64, lat: f64, ref_lon: f64, ref_lat: f64) -> f64 {
    let h = (0.5 * (lat - ref_lat)).sin().powi(2)
        + lat.cos() * ref_lat.cos() * (0.5 * (lon - ref_lon)).sin().powi(2);
    2.0 * h.clamp(0.0, 1.0).sqrt().asin() * ARCSEC_PER_RAD
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 catalogs, and external Taiyin/Swiss 3 oracle"]
fn fixed_stars_match_taiyin_and_cross_check_swiss_3() {
    let shard = required("DE441_OPM2_SHARD");
    let lite_path = required("TAIYIN_LITE_TSC1");
    let full_path = required("TAIYIN_FULL_TSC1");
    let swiss_path = required("SWISS3_EPHE_PATH");
    let lite = StarCatalog::load_tsc1(&lite_path).unwrap();
    let full = StarCatalog::load_tsc1(&full_path).unwrap();
    let spica = lite.find("Spica").unwrap();
    assert_eq!(spica, lite.find("角宿一").unwrap());
    assert!(spica.magnitude.is_some());
    assert!(matches!(lite.find("hip_87937"), Err(Error::StarNotFound)));
    let barnard = full.find("hip_87937").unwrap();
    assert!(barnard.astrometry.pm_dec_mas_per_year > 10_000.0);

    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "emb.opm2", "moon.opm2"].map(|f| shard.join(f)),
        JplRelease::De441,
    )
    .unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let name = ["Spica", "Barnard"];
    let from_tsc1 = [spica.astrometry, barnard.astrometry];
    let from_swiss = [
        swiss_astrometry(&swiss_path, "alVir"),
        swiss_astrometry(&swiss_path, "V2500 Oph"),
    ];
    let sites = [
        GeodeticObserver::wgs84(118.58_f64.to_radians(), 37.45_f64.to_radians(), 10.0),
        GeodeticObserver::wgs84(18.95_f64.to_radians(), 69.65_f64.to_radians(), 280.0),
    ];
    let mut rows = Vec::new();
    let mut input = String::new();
    for target in 0..2 {
        for year in [
            1850.0, 1900.0, 1991.25, 2000.0, 2016.0, 2026.75, 2100.0, 2350.0,
        ] {
            let tt_jd = 2_451_545.0 + (year - 2000.0) * 365.25;
            let tt = JulianDate::from_jd(tt_jd).unwrap();
            let ut1 = eph.tt_to_ut1(tt).unwrap();
            let (td, tf) = tt.parts();
            let (ud, uf) = ut1.parts();
            for (source, star) in [(0, from_tsc1[target]), (1, from_swiss[target])] {
                for observer in sites {
                    let (ref_day, ref_fraction) = star.reference_tdb.parts();
                    writeln!(
                        input,
                        "{target} {} {td} {tf:.17e} {ud} {uf:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
                        i32::from(source == 0),
                        observer.longitude_rad, observer.latitude_rad, observer.height_m,
                        star.right_ascension_rad, star.declination_rad, star.pm_ra_cos_dec_mas_per_year,
                        star.pm_dec_mas_per_year, star.parallax_mas, star.radial_velocity_km_s,
                        ref_day as f64 + ref_fraction
                    ).unwrap();
                    rows.push((target, source, year, tt, ut1, star, observer));
                }
            }
        }
    }
    let mut child = Command::new(required("LUNA_FIXED_STAR_ORACLE"))
        .args([&shard, &lite_path, &full_path, &swiss_path])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "{:?}", output.status);
    writer.join().unwrap().unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let mut lines = text.lines();
    let version = lines.next().unwrap();
    assert!(version.starts_with("3."), "expected Swiss 3, got {version}");
    let mut cpp_max = [[0_f64; 5]; 2];
    let mut swiss_max = [[0_f64; 2]; 2];
    let mut bary_max = [0_f64; 2];
    for (target, source, year, tt, ut1, star, observer) in rows {
        let v: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        assert_eq!(v.len(), 20);
        for (i, frame) in FRAMES.into_iter().enumerate() {
            let p = eph.star_apparent_tt(star, tt, frame).unwrap();
            assert_eq!(p.light_time_seconds, 0.0);
            let angle = separation(p.longitude_rad, p.latitude_rad, v[3 * i], v[3 * i + 1]);
            cpp_max[target][i] = cpp_max[target][i].max(angle);
            assert!(
                angle < 3e-5,
                "{} {year}, source {source}, {frame:?}: {angle} arcsec",
                name[target]
            );
            assert!((p.distance_km / AU_KM / v[3 * i + 2] - 1.0).abs() < 1e-13);
            if frame == ApparentFrame::Icrf {
                let angle = separation(p.longitude_rad, p.latitude_rad, v[14], v[15]);
                swiss_max[target][source] = swiss_max[target][source].max(angle);
            }
        }
        let p = eph
            .star_topocentric_at(star, ut1, tt, observer, ApparentFrame::TrueEclipticOfDate)
            .unwrap();
        let topo = separation(p.longitude_rad, p.latitude_rad, v[9], v[10]);
        cpp_max[target][3] = cpp_max[target][3].max(topo);
        assert!(
            topo < 3e-5,
            "{} {year}: topocentric {topo} arcsec",
            name[target]
        );
        assert!((p.distance_km / AU_KM / v[11] - 1.0).abs() < 1e-13);
        let h = eph.star_horizontal_at(star, ut1, tt, observer).unwrap();
        let hor = separation(h.azimuth_rad.unwrap(), h.altitude_rad, v[12], v[13]);
        cpp_max[target][4] = cpp_max[target][4].max(hor);
        assert!(
            hor < 3e-5,
            "{} {year}: horizontal {hor} arcsec",
            name[target]
        );

        if source == 1 {
            let geometric = star.barycentric_state_tdb(tt).unwrap().position_km;
            let [x, y, z] = geometric;
            let angle = separation(y.atan2(x), z.atan2(x.hypot(y)), v[17], v[18]);
            bary_max[target] = bary_max[target].max(angle);
            // Swiss 3.00.01 rounds km/s → AU/century to 21.095. Isolate
            // its effect in the test; don't change Taiyin's exact unit factor.
            let mut diagnostic = star;
            diagnostic.radial_velocity_km_s *= 21.095 / (36_525.0 * 86_400.0 / AU_KM);
            let [x, y, z] = diagnostic.barycentric_state_tdb(tt).unwrap().position_km;
            let remaining = separation(y.atan2(x), z.atan2(x.hypot(y)), v[17], v[18]);
            assert!(
                remaining.min(angle) < 1e-6,
                "{} {year}: Swiss geometric residual after matching only the unit factor {remaining} arcsec",
                name[target]
            );
        }
    }
    assert!(lines.next().is_none());
    for i in 0..2 {
        println!(
            "{}: C++ maxima (ICRF/equator/ecliptic/topo/horizon) {:?} arcsec; Swiss {version} same astrometry {:.9} arcsec geometric, {:.9} arcsec apparent; different catalogs {:.9} arcsec apparent",
            name[i], cpp_max[i], bary_max[i], swiss_max[i][1], swiss_max[i][0]
        );
        assert!(swiss_max[i][1] < 0.02, "Swiss apparent, same astrometry");
    }

    let mut missing = Ephemeris::load_opm2(shard.join("sun.opm2"), JplRelease::De441).unwrap();
    let epoch = JulianDate::from_jd(2_451_545.0).unwrap();
    assert!(matches!(
        missing.star_apparent_tt(from_tsc1[0], epoch, ApparentFrame::Icrf),
        Err(Error::MissingTarget(_)) | Err(Error::OutOfCoverage(_))
    ));
}
