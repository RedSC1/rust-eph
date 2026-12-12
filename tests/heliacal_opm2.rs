use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    Ephemeris, Error, GeodeticObserver, HeliacalExtinction, HeliacalModel, HeliacalOptions,
    HeliacalTarget, HeliacalWeather, JplRelease, JulianDate, StarCatalog,
};

fn env(key: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")))
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 lite and the Taiyin heliacal oracle"]
fn same_opm2_heliacal_profiles_match_taiyin() {
    let shard = env("DE441_OPM2_SHARD");
    let catalog_path = env("TAIYIN_LITE_TSC1");
    let catalog = StarCatalog::load_tsc1(&catalog_path).unwrap();
    let sirius = HeliacalTarget::catalog_star(catalog.find("sirius").unwrap()).unwrap();
    // Mercury and Venus have no satellite offsets. Use the explicit
    // Venus barycenter ID offered by the bare OPM2 reader.
    let venus = HeliacalTarget::Body {
        id: 2,
        magnitude: None,
    };
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "venus"].map(|name| shard.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    let weather = HeliacalWeather {
        pressure_mbar: 990.0,
        temperature_celsius: 14.0,
        relative_humidity_percent: 55.0,
        meteorological_range_km: None,
    };
    let reference = HeliacalOptions::default();
    let measured = HeliacalOptions {
        extinction: HeliacalExtinction::Measured(0.21),
        ..reference
    };
    let schaefer = HeliacalOptions {
        model: HeliacalModel::Schaefer1993,
        ..measured
    };
    let cases = [
        reference,
        measured,
        schaefer,
        HeliacalOptions {
            extinction: HeliacalExtinction::Weather(HeliacalWeather {
                meteorological_range_km: Some(40.0),
                ..weather
            }),
            include_moonlight: true,
            night_sky_brightness_nanolambert: Some(240.0),
            ..schaefer
        },
        HeliacalOptions {
            sky_brightness_nanolambert: Some(950.0),
            include_moonlight: true,
            ..schaefer
        },
        HeliacalOptions {
            extinction: HeliacalExtinction::Weather(weather),
            ..schaefer
        },
    ];
    let mut inputs = String::new();
    let mut results = Vec::new();
    for (lon, lat, height) in [(0.0_f64, 35.0_f64, 12.0), (151.21, -33.87, 140.0)] {
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        for day in [2_460_409, 2_460_562] {
            for step in 0..12 {
                let frac = (f64::from(step) + 0.29) / 12.0;
                let ut1 = JulianDate::from_parts(day, frac).unwrap();
                for (name, target) in [("venus", venus), ("sirius", sirius)] {
                    for (mode, options) in cases.into_iter().enumerate() {
                        writeln!(
                            inputs,
                            "{name} {mode} {day} {frac:.17} {lon} {lat} {height}"
                        )
                        .unwrap();
                        let label = format!("{name} {mode} {day}+{frac} {lon}/{lat}");
                        let found = eph
                            .heliacal_visibility_ut1(target, ut1, site, options)
                            .unwrap_or_else(|e| panic!("{label}: {e}"));
                        results.push((label, mode, found));
                    }
                }
            }
        }
    }
    let mut child = Command::new(env("RUST_EPH_HELIACAL_ORACLE"))
        .args([&shard, &catalog_path])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let send = std::thread::spawn(move || stdin.write_all(inputs.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    send.join().unwrap().unwrap();

    let output = String::from_utf8(output.stdout).unwrap();
    let rows: Vec<_> = output.lines().collect();
    assert_eq!(rows.len(), results.len());
    let mut worst_limit = 0.0_f64;
    let mut worst_alt = 0.0_f64;
    let mut worst_sky_rel = 0.0_f64;
    let mut visible = 0;
    let mut moonlit = 0;
    for ((label, mode, found), row) in results.into_iter().zip(&rows) {
        let expected: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert_eq!(expected.len(), 16);
        assert_eq!(found.visible, expected[0] == 1.0, "{label}");
        visible += usize::from(found.visible);
        moonlit += usize::from(found.moonlight_brightness_nanolambert.unwrap_or(0.0) > 0.0);
        let got = [
            found.target_magnitude,
            found.limiting_magnitude,
            found.visibility_margin_magnitude,
            found.target_altitude_rad,
            found.sun_altitude_rad,
            found.target_sun_separation_rad,
            found.airmass,
            found.extinction_mag_per_airmass,
            found.extinction_mag,
            found.required_sun_altitude_rad.unwrap_or(f64::NAN),
            found.solar_depression_margin_rad.unwrap_or(f64::NAN),
            found.sky_brightness_nanolambert.unwrap_or(f64::NAN),
            found.moonlight_brightness_nanolambert.unwrap_or(f64::NAN),
            found.threshold_illuminance_footcandles.unwrap_or(f64::NAN),
            found.target_illuminance_footcandles.unwrap_or(f64::NAN),
        ];
        for (i, (a, b)) in got.into_iter().zip(&expected[1..]).enumerate() {
            if a.is_nan() && b.is_nan() {
                continue;
            }
            let error = (a - b).abs();
            let limit = if i >= 13 {
                2e-6 * b.abs().max(1e-20)
            } else if i >= 11 {
                2e-6 * b.abs().max(1.0)
            } else if (3..=5).contains(&i) {
                5e-8
            } else {
                2e-6
            };
            assert!(
                error < limit,
                "{label} field {i}: Rust {a} vs C++ {b}: {error}"
            );
            if i == 1 {
                worst_limit = worst_limit.max(error);
            }
            if i == 3 || i == 4 {
                worst_alt = worst_alt.max(error);
            }
            if i == 11 {
                worst_sky_rel = worst_sky_rel.max(error / b.abs());
            }
        }
        if mode == 4 {
            assert_eq!(found.sky_brightness_nanolambert, Some(950.0));
            assert_eq!(found.moonlight_brightness_nanolambert, Some(0.0));
        }
    }
    assert!(visible > 0 && visible < rows.len() && moonlit > 0);

    let ut1 = JulianDate::from_jd(2_460_409.0).unwrap();
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    let unsupported = HeliacalOptions {
        include_moonlight: true,
        ..reference
    };
    assert!(matches!(
        eph.heliacal_visibility_ut1(venus, ut1, site, unsupported),
        Err(Error::UnsupportedHeliacalMoonlight)
    ));
    assert!(matches!(
        eph.heliacal_visibility_ut1(
            venus,
            ut1,
            site,
            HeliacalOptions {
                model: HeliacalModel::Schaefer1993,
                ..reference
            }
        ),
        Err(Error::InvalidHeliacalOptions)
    ));
    let missing = HeliacalTarget::Body {
        id: 499,
        magnitude: Some(0.0),
    };
    assert!(matches!(
        eph.heliacal_visibility_ut1(missing, ut1, site, reference),
        Err(Error::MissingTarget(499))
    ));
    let mut moonless = Ephemeris::load_opm2_parts(
        ["sun", "emb", "venus"].map(|name| shard.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap();
    // A measured sky skips the extra Moon sample, not the lunar coefficients
    // needed to reconstruct Earth's barycentric position from the EMB.
    assert!(matches!(
        moonless.heliacal_visibility_ut1(venus, ut1, site, cases[4]),
        Err(Error::MissingTarget(399))
    ));
    eprintln!("{} cases, {visible} visible, {moonlit} moonlit: max limiting magnitude {worst_limit:.3e} mag, altitude {worst_alt:.3e} rad, relative sky brightness {worst_sky_rel:.3e}", rows.len());
}
