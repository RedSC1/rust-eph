use rust_eph::{
    Ayanamsha, CalendarDateTime, EclipseModels, Ephemeris, GeodeticObserver, HouseRates,
    HouseSystem, JplRelease, JulianDate, SiderealProjection, SolarEclipseKind, StarCatalog,
};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

const TSF1: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/manual-stars.tsf1"
);

fn jd(day: i64, fraction: f64) -> JulianDate {
    JulianDate::from_parts(day, fraction).unwrap()
}

fn reference(input: &str) -> Vec<Vec<f64>> {
    let mut child = Command::new(std::env::var_os("LUNA_REMAINING_PARITY_ORACLE").unwrap())
        .arg(std::env::var_os("DE441_OPM2_SHARD").unwrap())
        .arg(TSF1)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "C++ oracle: {} on {input}",
        out.status
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|field| field.parse().unwrap())
                .collect()
        })
        .collect()
}

fn source() -> Ephemeris {
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon"].map(|b| dir.join(format!("{b}.opm2"))),
        JplRelease::De441,
    )
    .unwrap()
}

fn check(diff: f64, tolerance: f64, label: &str) -> f64 {
    assert!(
        diff.abs() <= tolerance,
        "{label}: Δ={diff:.12e}, limit={tolerance:.12e}"
    );
    diff.abs()
}

fn wrapped(diff: f64, period: f64) -> f64 {
    (diff + period / 2.).rem_euclid(period) - period / 2.
}

fn date(year: i32, month: u8, day: u8) -> CalendarDateTime {
    CalendarDateTime {
        year,
        month,
        day,
        hour: 0,
        minute: 0,
        second: 0.,
    }
}

#[test]
fn civil_reform_and_text_catalog_usable_without_ephemeris() {
    let a = JulianDate::from_calendar(date(1582, 10, 4)).unwrap();
    let b = JulianDate::from_calendar(date(1582, 10, 15)).unwrap();
    assert_eq!(b.seconds_since(a), 86400.);
    assert_eq!(a.to_calendar(), date(1582, 10, 4));
    assert_eq!(b.to_calendar(), date(1582, 10, 15));
    assert!(JulianDate::from_calendar(date(1582, 10, 10)).is_err());
    assert!(JulianDate::from_calendar(date(1500, 2, 29)).is_ok());
    assert!(JulianDate::from_calendar(date(1700, 2, 29)).is_err());
    assert_eq!(
        jd(0, 0.).to_calendar(),
        CalendarDateTime {
            hour: 12,
            ..date(-4712, 1, 1)
        }
    );
    let stars = StarCatalog::load_tsf1(TSF1).unwrap();
    assert_eq!(
        stars.find("HIP 87937").unwrap().display_name,
        "Barnard's Star"
    );
    assert_eq!(stars.find("测试星").unwrap().magnitude, None);
    rust_eph::load(TSF1, rust_eph::FileType::Tsf1).unwrap();
    let mounted = Ephemeris::from_source("tsf1").unwrap();
    assert_eq!(
        mounted.star("HIP 87937").unwrap(),
        stars.find("Barnard").unwrap().astrometry
    );
    assert!(StarCatalog::from_tsf1("TSF1\nversion=1\nstar_count=1\nstar.0.ra_deg=4").is_err());
}

#[test]
#[ignore = "requires Taiyin C++ oracle and DE441 OPM2"]
fn calendar_and_catalog_match_cpp() {
    let mut max_secs: f64 = 0.;
    for (y, m, d, h, min, s) in [
        (-9000, 11, 27, 23, 58, 12.125),
        (-4712, 1, 1, 12, 0, 0.),
        (0, 2, 29, 0, 5, 0.0001),
        (1582, 10, 4, 23, 59, 59.875),
        (1582, 10, 15, 0, 0, 0.),
        (1900, 3, 1, 7, 53, 15.25),
        (2000, 2, 29, 4, 6, 8.375),
        (16000, 12, 31, 23, 59, 59.99),
    ] {
        let cpp = &reference(&format!("D {y} {m} {d} {h} {min} {s}\n"))[0];
        let value = JulianDate::from_calendar(CalendarDateTime {
            year: y,
            month: m,
            day: d,
            hour: h,
            minute: min,
            second: s,
        })
        .unwrap();
        assert_eq!(value.parts().0, cpp[0] as i64);
        max_secs = max_secs.max(check(
            (value.parts().1 - cpp[1]) * 86400.,
            1e-8,
            "Julian fraction seconds",
        ));
        let back = value.to_calendar();
        assert_eq!(
            [
                back.year as f64,
                back.month as f64,
                back.day as f64,
                back.hour as f64,
                back.minute as f64
            ],
            cpp[2..7]
        );
        max_secs = max_secs.max(check(back.second - cpp[7], 1e-8, "civil second"));
    }
    let cat = StarCatalog::load_tsf1(TSF1).unwrap();
    for (key, cpp) in ["Barnard", "测试星"]
        .into_iter()
        .zip(reference("S Barnard\nS 测试星\n"))
    {
        let record = cat.find(key).unwrap();
        let star = record.astrometry;
        let values = [
            star.right_ascension_rad.to_degrees(),
            star.declination_rad.to_degrees(),
            star.pm_ra_cos_dec_mas_per_year,
            star.pm_dec_mas_per_year,
            star.parallax_mas,
            star.radial_velocity_km_s,
            2000. + star.reference_tdb.seconds_since(jd(2451545, 0.)) / (365.25 * 86400.),
            record.magnitude.map_or(f64::NAN, f64::from),
        ];
        for (a, b) in values.into_iter().zip(cpp) {
            if a.is_nan() {
                assert!(b.is_nan());
            } else {
                check(a - b, 1e-12, key);
            }
        }
    }
    eprintln!("mixed calendar: max {max_secs:.3e} s; TSF1: two records and aliases match");
}

fn rates(rates: HouseRates) -> impl Iterator<Item = f64> {
    [
        rates.armc_rad_per_day,
        rates.ascendant_rad_per_day,
        rates.midheaven_rad_per_day,
        rates.vertex_rad_per_day,
        rates.east_point_rad_per_day,
    ]
    .into_iter()
    .chain(rates.cusps_rad_per_day)
}

#[test]
#[ignore = "requires Taiyin C++ oracle and DE441 OPM2"]
fn house_rates_match_cpp() {
    let mut eph = source();
    let mut max: f64 = 0.;
    let t = jd(2460409, 0.25);
    let tropical = [
        HouseSystem::WholeSign,
        HouseSystem::Equal,
        HouseSystem::Porphyry,
        HouseSystem::Placidus,
        HouseSystem::Koch,
        HouseSystem::Regiomontanus,
        HouseSystem::Campanus,
        HouseSystem::Alcabitius,
        HouseSystem::PolichPage,
        HouseSystem::Morinus,
        HouseSystem::EqualMc,
        HouseSystem::Vehlow,
        HouseSystem::Sripati,
        HouseSystem::Meridian,
    ]
    .into_iter()
    .enumerate()
    .map(|(id, system)| ('H', system, id, 0, -96.8_f64, 32.8_f64));
    for (mode, system, id, zodiac, lon, lat) in tropical.chain([
        ('h', HouseSystem::Regiomontanus, 5, 0, 151.2, -33.8),
        ('h', HouseSystem::WholeSign, 0, 1, 105.8, 20.0),
        ('H', HouseSystem::Morinus, 9, 1, -179.8, 8.0),
        ('H', HouseSystem::WholeSign, 0, 2, -179.8, 8.0),
    ]) {
        let cpp = &reference(&format!("{mode} 2460409 0.25 {id} {zodiac} {lon} {lat}\n"))[0];
        let (lon, lat) = (lon.to_radians(), lat.to_radians());
        let model = if zodiac == 1 {
            Ayanamsha::Lahiri
        } else {
            Ayanamsha::ProjectedReferenceEpoch {
                reference_tt: jd(2451545, 0.),
                mean_offset_rad: 0.4,
                projection: SiderealProjection::ReferenceEcliptic,
            }
        };
        let actual = match (mode, zodiac) {
            ('H', 0) => eph.houses_tt_with_rates(t, lon, lat, system).unwrap().1,
            ('h', 0) => eph.houses_ut1_with_rates(t, lon, lat, system).unwrap().1,
            ('H', _) => {
                eph.sidereal_houses_tt_with_rates(t, lon, lat, system, model)
                    .unwrap()
                    .1
            }
            _ => {
                eph.sidereal_houses_ut1_with_rates(t, lon, lat, system, model)
                    .unwrap()
                    .1
            }
        };
        assert_eq!(cpp.len(), 17);
        for (i, (a, &b)) in rates(actual.unwrap()).zip(cpp).enumerate() {
            max = max.max(check(
                a - b,
                2e-7,
                &format!("{system:?}, {zodiac}, rate {i}"),
            ));
        }
    }
    let tt = eph.ut1_to_tt(t).unwrap();
    let lon = -eph.greenwich_apparent_sidereal_time(t, tt);
    assert!(eph
        .houses_ut1_with_rates(t, lon, 0., HouseSystem::WholeSign)
        .unwrap()
        .1
        .is_none());
    assert!(
        reference(&format!("h 2460409 0.25 0 0 {:.17} 0\n", lon.to_degrees()))[0]
            .iter()
            .all(|r| r.is_nan())
    );
    eprintln!("house rates: max {max:.3e} rad/day; both omit Whole Sign jump rates");
}

#[test]
#[ignore = "requires Taiyin C++ oracle and DE441 OPM2"]
fn lunar_phases_and_fast_solar_transits_match_cpp() {
    let mut eph = source();
    let mut phase_max: f64 = 0.;
    let mut phase_count = 0;
    let start = jd(2460390, 0.25);
    let end = start.add_seconds(120. * 86400.).unwrap();
    for (mode, radians, step) in [
        ('P', 0., None),
        ('P', 359_f64.to_radians(), None),
        ('P', 0.75, None),
        ('p', -0.65, Some(0.45)),
        ('p', std::f64::consts::PI, None),
    ] {
        let cpp = &reference(&format!(
            "{mode} 2460390 0.25 120 {radians} {}\n",
            step.unwrap_or(1.)
        ))[0];
        let actual = if mode == 'P' {
            eph.search_lunar_phase_crossings_tt(radians, start, end, step)
        } else {
            eph.search_lunar_phase_crossings_ut1(radians, start, end, step)
        }
        .unwrap();
        assert_eq!(actual.len(), cpp[0] as usize);
        assert!(actual.len() >= 4);
        for (r, &c) in actual.into_iter().zip(&cpp[1..]) {
            phase_count += 1;
            phase_max = phase_max.max(check(r.seconds_since(start) - c, 1e-3, "phase time (s)"));
        }
    }
    let mut tmax: f64 = 0.;
    let mut altmax: f64 = 0.;
    let mut azmax: f64 = 0.;
    let t = jd(2460409, 0.25);
    for (lon, lat, height) in [
        (-96.8_f64, 32.8_f64, 100.),
        (151.2, -33.8, 25.),
        (179.9, 69.65, 0.),
        (-179.9, -63., 315.),
    ] {
        let cpp = &reference(&format!("T 2460409 0.25 {lon} {lat} {height}\n"))[0];
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), height);
        let r = eph
            .solar_meridian_transit_fast_tt(t, site)
            .unwrap()
            .unwrap();
        let center_ut1 = eph.tt_to_ut1(t).unwrap();
        let u = eph
            .solar_meridian_transit_fast_ut1(center_ut1, site)
            .unwrap()
            .unwrap();
        check(r.tt.seconds_since(u.tt), 1e-7, "TT/UT1 entry points");
        tmax = tmax.max(check(
            r.tt.seconds_since(t) - cpp[0],
            1e-3,
            "transit time (s)",
        ));
        altmax = altmax.max(check(
            r.altitude_rad - cpp[1],
            1e-8,
            "transit altitude (rad)",
        ));
        azmax = azmax.max(check(
            wrapped(r.azimuth_rad.unwrap() - cpp[2], std::f64::consts::TAU),
            1e-7,
            "transit azimuth (rad)",
        ));
        assert_eq!(
            [r.sample_count, r.refine_count],
            [cpp[3] as u32, cpp[4] as u32]
        );
    }
    eprintln!("{phase_count} lunar phases: max {phase_max:.3e} s; four transits: max {tmax:.3e} s, {altmax:.3e} rad altitude, {azmax:.3e} rad azimuth");
}

#[test]
#[ignore = "requires Taiyin C++ oracle and DE441 OPM2"]
fn solar_partial_contact_curves_match_cpp() {
    let mut eph = source();
    let mut points = 0;
    let mut tmax: f64 = 0.;
    let mut pmax: f64 = 0.;
    for (mode, day, f, kind) in [
        ('C', 2460409, 0.262, SolarEclipseKind::Total),
        ('c', 2460232, 0.247, SolarEclipseKind::Annular),
        ('C', 2460054, 0.678, SolarEclipseKind::Hybrid),
        ('C', 2460763, 0.95, SolarEclipseKind::Partial),
    ] {
        let t = jd(day, f);
        let samples = 128;
        assert_eq!(
            eph.solve_solar_eclipse_at_tt_with_models(t, EclipseModels::default())
                .unwrap()
                .unwrap()
                .kind,
            kind
        );
        let cpp = reference(&format!("{mode} {day} {f} {samples}\n"));
        let r = if mode == 'C' {
            eph.solar_eclipse_partial_contacts_tt(t, samples, EclipseModels::default())
        } else {
            eph.solar_eclipse_partial_contacts_ut1(t, samples, EclipseModels::default())
        }
        .unwrap()
        .unwrap();
        for (kind, curve) in [r.begin_a, r.begin_b, r.end_a, r.end_b]
            .into_iter()
            .enumerate()
        {
            let expected: Vec<_> = cpp[1..].iter().filter(|v| v[0] == kind as f64).collect();
            assert_eq!(curve.len(), expected.len(), "{day}, curve {kind}");
            // A continuous partial-only overlap stays in the two begin curves.
            assert_eq!(
                curve.is_empty(),
                day == 2460763 && kind >= 2,
                "{day}, curve {kind}"
            );
            points += curve.len();
            for (a, b) in curve.into_iter().zip(expected) {
                tmax = tmax.max(check(
                    a.jd_tt.seconds_since(t) - b[1],
                    1e-5,
                    "curve sample (s)",
                ));
                pmax = pmax.max(check(a.latitude_deg - b[2], 5e-7, "latitude (deg)"));
                pmax = pmax.max(check(
                    wrapped(a.longitude_deg - b[3], 360.),
                    5e-7,
                    "longitude (deg)",
                ));
            }
        }
    }
    eprintln!("{points} partial contact curve points: max {tmax:.3e} s, {pmax:.3e} deg");
}
