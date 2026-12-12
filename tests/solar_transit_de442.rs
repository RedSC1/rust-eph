use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Ephemeris, Error, InnerPlanet, JplRelease, JulianDate, SolarTransitDirection, SolarTransitKind,
    SolarTransitOptions, SolarTransitRadiusTarget,
};

fn required(key: &str) -> PathBuf {
    std::env::var_os(key)
        .unwrap_or_else(|| panic!("set {key}"))
        .into()
}

fn parse(jd: f64) -> JulianDate {
    JulianDate::from_jd(jd).unwrap()
}

fn compare(
    path: &Path,
    file_type: &str,
    eph: &mut Ephemeris,
    radius_target: SolarTransitRadiusTarget,
) {
    use InnerPlanet::{Mercury, Venus};
    use SolarTransitDirection::{Backward, Forward};
    use SolarTransitKind::{FullDisc, Grazing};

    let mut input = String::new();
    let cases = [
        (Mercury, Forward, 2_428_654.5, 2_428_664.875, Grazing), // 1937 May.
        (Mercury, Forward, 2_451_485.5, 2_451_498.4, FullDisc),  // 1999 November.
        (Mercury, Forward, 2_454_040.5, 2_454_048.4, FullDisc),  // 2006 November.
        (Mercury, Forward, 2_457_510.5, 2_457_518.1, FullDisc),  // 2016 May.
        (Mercury, Forward, 2_458_790.5, 2_458_799.14, FullDisc), // 2019 November.
        (Mercury, Backward, 2_458_800.0, 2_458_799.14, FullDisc),
        (Venus, Forward, 2_453_158.5, 2_453_164.85, FullDisc), // 2004 June.
        (Venus, Forward, 2_456_080.5, 2_456_084.56, FullDisc), // 2012 June.
        (Venus, Backward, 2_456_086.5, 2_456_084.56, FullDisc),
    ];
    for (planet, direction, t, ..) in cases {
        let body = if planet == Mercury { 199 } else { 299 };
        let rev = u8::from(direction == Backward);
        let (day, f) = parse(t).parts();
        writeln!(input, "{body} {rev} {day} {f:.17e}").unwrap();
    }
    let mut child = Command::new(required("LUNA_SOLAR_TRANSIT_ORACLE"))
        .arg(file_type)
        .arg(path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    writer.join().unwrap().unwrap();
    let stdout = std::str::from_utf8(&output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), cases.len());
    let (mut greatest_max, mut contact_max, mut separation_max) = (0_f64, 0_f64, 0_f64);
    for ((planet, direction, t, expected_date, expected_kind), line) in
        cases.into_iter().zip(stdout.lines())
    {
        let start = parse(t);
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(row[0], 0.0, "{file_type}, {planet:?}, {start:?}");
        let r = eph
            .search_solar_transit_ut1(
                planet,
                start,
                SolarTransitOptions {
                    direction,
                    radius_target,
                },
            )
            .unwrap()
            .unwrap();
        assert_eq!(r.planet, planet);
        assert_eq!(r.kind, expected_kind, "{file_type}: {r:?}, C++ {row:?}");
        assert_eq!(r.kind == FullDisc, row[1] == 1.0);
        assert!(
            r.greatest_ut1.seconds_since(parse(expected_date)).abs() < 0.25 * 86_400.0,
            "{file_type} {planet:?} at {t}: {r:?}"
        );
        let dt = (r.greatest_ut1.seconds_since(start) - row[2]).abs();
        let ds = (r.minimum_separation_rad - row[3]).abs();
        greatest_max = greatest_max.max(dt);
        separation_max = separation_max.max(ds);
        assert!(
            dt < 0.03 && ds < 1e-10,
            "{file_type} {planet:?} at {t}: {dt:e} s, {ds:e} rad"
        );
        assert!((r.sun_radius_rad - row[4]).abs() < 1e-11);
        assert!((r.planet_radius_rad - row[5]).abs() < 1e-11);
        let c = r.contacts;
        let times = [Some(c.t1_ut1), c.t2_ut1, c.t3_ut1, Some(c.t4_ut1)];
        for (contact, c_ref) in times.into_iter().zip(&row[6..]) {
            if let Some(contact) = contact {
                let diff = (contact.seconds_since(start) - c_ref).abs();
                contact_max = contact_max.max(diff);
                assert!(
                    diff < 0.03,
                    "{file_type} {planet:?} at {t}: contact {diff:e} s"
                );
            } else {
                assert!(c_ref.is_nan());
            }
        }
        assert!(c.t1_ut1 < r.greatest_ut1 && r.greatest_ut1 < c.t4_ut1);
        if r.kind == FullDisc {
            assert!(
                c.t1_ut1 < c.t2_ut1.unwrap()
                    && c.t2_ut1.unwrap() < r.greatest_ut1
                    && r.greatest_ut1 < c.t3_ut1.unwrap()
                    && c.t3_ut1.unwrap() < c.t4_ut1
            );
        }
    }
    println!("{file_type}: {} transits, max greatest {greatest_max:e} s, contact {contact_max:e} s, separation {separation_max:e} rad", cases.len());
}

#[test]
#[ignore = "requires the original DE442 BSP and Taiyin solar-transit oracle"]
fn solar_transits_match_taiyin_on_the_original_de442() {
    let file = required("DE442_BSP");
    let mut eph = Ephemeris::load_spk(&file, JplRelease::De442).unwrap();
    compare(
        &file,
        "spk",
        &mut eph,
        SolarTransitRadiusTarget::PhysicalCenter,
    );
}

#[test]
#[ignore = "requires bundled DE442 OPM2 and Taiyin solar-transit oracle"]
fn solar_transits_match_taiyin_with_explicit_opm2_barycenters() {
    let bundle = required("DE442_OPM2_BUNDLE");
    let files =
        ["sun", "emb", "moon", "mercury", "venus"].map(|body| bundle.join(format!("{body}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(&files, JplRelease::De442).unwrap();
    compare(
        &bundle,
        "opm2",
        &mut eph,
        SolarTransitRadiusTarget::Barycenter,
    );
    let start = parse(2_458_790.5);
    let mercury = InnerPlanet::Mercury;
    assert!(matches!(
        eph.search_solar_transit_ut1(mercury, start, SolarTransitOptions::default()),
        Err(Error::MissingTarget(199))
    ));
    let options = SolarTransitOptions {
        radius_target: SolarTransitRadiusTarget::Barycenter,
        ..SolarTransitOptions::default()
    };
    let first = eph
        .search_solar_transit_ut1(mercury, start, options)
        .unwrap()
        .unwrap();
    let next = eph
        .search_solar_transit_ut1(mercury, first.greatest_ut1, options)
        .unwrap()
        .unwrap();
    assert!(next.greatest_ut1.seconds_since(first.greatest_ut1) > 365.0 * 86_400.0);
    assert!(matches!(
        eph.search_solar_transit_ut1(mercury, parse(2_100_000.5), options),
        Err(Error::OutOfCoverage(_))
    ));
}
