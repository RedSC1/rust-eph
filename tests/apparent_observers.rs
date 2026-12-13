use std::f64::consts::PI;
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    body_id, register_orbit, ApparentFrame, Ephemeris, Error, JplRelease, JulianDate,
    NutationModel, PrecessionModel,
};

const FRAMES: [ApparentFrame; 3] = [
    ApparentFrame::Icrf,
    ApparentFrame::TrueEquatorOfDate,
    ApparentFrame::TrueEclipticOfDate,
];
const LIGHT_S_PER_KM: f64 = 0.00577551833109 * 86_400.0 / 149_597_870.7;
const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;

fn norm([x, y, z]: [f64; 3]) -> f64 {
    x.hypot(y).hypot(z)
}

#[test]
fn non_earth_observer_needs_no_earth_data_and_does_not_substitute_a_barycenter() {
    const GROUP: &str = "apparent_observer_fixture";
    let tt = JulianDate::from_jd(2_451_545.0).unwrap();
    let coverage = (
        tt.add_seconds(-86_400.).unwrap(),
        tt.add_seconds(86_400.).unwrap(),
    );
    for (id, origin, velocity) in [
        (10, [1.0e6, -3.0e6, 1.5e5], [0.01, -0.1, 0.0]),
        (4, [2.0e8, 1.0e8, 1.0e7], [-15.0, 22.0, 2.0]),
        (5, [-2.1e8, 6.0e8, 3.0e7], [3.0, -11.0, -0.5]),
    ] {
        register_orbit(
            GROUP,
            id,
            0,
            coverage,
            move |t| {
                Ok(std::array::from_fn(|i| {
                    origin[i] + velocity[i] * t.seconds_since(tt)
                }))
            },
            move |_| Ok(velocity),
        )
        .unwrap();
    }

    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    let mars = eph
        .apparent_from_body_tt(5, 4, tt, ApparentFrame::Icrf)
        .unwrap();
    assert!(mars.distance_km > 5e8);
    assert!((mars.light_time_seconds - mars.distance_km * LIGHT_S_PER_KM).abs() < 1e-10);
    assert!(matches!(
        eph.apparent_from_body_tt(5, 399, tt, ApparentFrame::Icrf),
        Err(Error::MissingTarget(399))
    ));
    assert!(matches!(
        eph.apparent_from_body_tt(5, 499, tt, ApparentFrame::Icrf),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.apparent_from_body_tt(5, 5, tt, ApparentFrame::Icrf),
        Err(Error::UndefinedDirection)
    ));
    assert!(matches!(
        eph.apparent_from_body_tt(5, 10, tt, ApparentFrame::Icrf),
        Err(Error::UnsupportedApparentObserver(10))
    ));
    let later = tt.add_seconds(90_000.).unwrap();
    assert!(matches!(
        eph.apparent_from_body_tt(5, 4, later, ApparentFrame::Icrf),
        Err(Error::OutOfCoverage(4))
    ));
    assert!(matches!(
        eph.apparent_longitude_rate_from_body_tt(5, 4, tt),
        Err(Error::CustomOrbitNeedsAcceleration(4))
    ));
    assert!(matches!(
        eph.apparent_longitude_rate_from_body_tt(5, 499, tt),
        Err(Error::MissingTarget(499))
    ));
    assert!(matches!(
        eph.apparent_longitude_rate_from_body_tt(5, 5, tt),
        Err(Error::UndefinedDirection)
    ));
    assert!(matches!(
        eph.apparent_longitude_rate_from_body_tt(5, 10, tt),
        Err(Error::UnsupportedApparentObserver(10))
    ));

    register_orbit(
        GROUP,
        399,
        0,
        coverage,
        |_| Ok([1.5e8, 2.0e7, 0.0]),
        |_| Ok([-1.2, 28.0, 0.0]),
    )
    .unwrap();
    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    let ut1 = eph.tt_to_ut1(tt).unwrap();
    for target in [4, 5, 10] {
        for frame in FRAMES {
            assert_eq!(
                eph.apparent_from_body_tt(target, 399, tt, frame).unwrap(),
                eph.apparent_tt_in_frame(target, tt, frame).unwrap()
            );
            assert_eq!(
                eph.apparent_from_body_ut1(target, 399, ut1, frame).unwrap(),
                eph.apparent_ut1_in_frame(target, ut1, frame).unwrap()
            );
            if target != 4 {
                let converted_tt = eph.ut1_to_tt(ut1).unwrap();
                assert_eq!(
                    eph.apparent_from_body_ut1(target, 4, ut1, frame).unwrap(),
                    eph.apparent_from_body_tt(target, 4, converted_tt, frame)
                        .unwrap()
                );
            }
        }
    }
}

fn venus_from_mars_boundaries(eph: &mut Ephemeris) -> [JulianDate; 3] {
    const TARGET: i32 = body_id::VENUS_BARYCENTER;
    const OBSERVER: i32 = body_id::MARS_BARYCENTER;
    let place_and_rate = |eph: &mut Ephemeris, t| {
        let (place, rate) = eph
            .apparent_ecliptic_from_body_tt_with_longitude_rate(TARGET, OBSERVER, t)
            .unwrap();
        (place.longitude_rad, rate)
    };
    let start = JulianDate::from_parts(2_460_000, 0.25).unwrap();
    let mut prev = start;
    let (mut prev_lon, mut prev_rate) = place_and_rate(eph, prev);
    let mut station = None;
    let mut wrap = None;
    for day in (3..=900).step_by(3) {
        let tt = start.add_seconds(f64::from(day) * 86_400.0).unwrap();
        let (lon, rate) = place_and_rate(eph, tt);
        if station.is_none() && prev_rate * rate < 0.0 {
            station = Some([prev, tt]);
        }
        if wrap.is_none() && (prev_lon - lon).abs() > PI {
            let (mut lo, mut hi) = (prev, tt);
            // Locate the wrap to within one second so the test's ±30 second
            // independent derivative stencil actually straddles it.
            while hi.seconds_since(lo) > 1.0 {
                let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
                let side = eph
                    .apparent_from_body_tt(TARGET, OBSERVER, mid, ECLIPTIC)
                    .unwrap()
                    .longitude_rad;
                if (side < PI) == (prev_lon < PI) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
            let center = eph
                .apparent_from_body_tt(TARGET, OBSERVER, mid, ECLIPTIC)
                .unwrap()
                .longitude_rad;
            let difference = |eph: &mut Ephemeris, seconds| {
                let lon = eph
                    .apparent_from_body_tt(
                        TARGET,
                        OBSERVER,
                        mid.add_seconds(seconds).unwrap(),
                        ECLIPTIC,
                    )
                    .unwrap()
                    .longitude_rad;
                let delta = lon - center;
                (lon, delta.sin().atan2(delta.cos()))
            };
            let (before, dl) = difference(eph, -30.0);
            let (after, dr) = difference(eph, 30.0);
            assert!((after - before).abs() > PI);
            let (_, far_left) = difference(eph, -60.0);
            let (_, far_right) = difference(eph, 60.0);
            let reference = (8.0 * (dr - dl) - (far_right - far_left)) * 240.0;
            let native = eph
                .apparent_longitude_rate_from_body_tt(TARGET, OBSERVER, mid)
                .unwrap();
            assert!(
                (native - reference).abs() < 2e-10,
                "360° wrap: {native} vs {reference} rad/day"
            );
            wrap = Some(mid);
        }
        if let (Some([left, right]), Some(wrap)) = (station, wrap) {
            return [left, right, wrap];
        }
        (prev, prev_lon, prev_rate) = (tt, lon, rate);
    }
    panic!("no Venus station / wrap pair in the Mars-observer regression interval");
}

#[test]
#[ignore = "requires DE442 OPM2 and a separately built Taiyin apparent observer oracle"]
fn planetocentric_apparent_places_match_taiyin_on_de442() {
    let bundle =
        PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
    let oracle =
        std::env::var_os("APPARENT_OBSERVER_ORACLE").expect("set APPARENT_OBSERVER_ORACLE");
    let mut eph = Ephemeris::load_opm2_parts(
        ["emb", "moon", "sun", "venus", "mars", "jupiter", "saturn"]
            .map(|s| bundle.join(format!("{s}.opm2"))),
        JplRelease::De442,
    )
    .unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    let mut requests = String::new();
    let mut cases = Vec::new();
    for (day, fraction) in [
        (2_400_000, 0.125),
        (2_451_545, 0.0),
        (2_460_409, 0.2732),
        (2_500_000, 0.375),
    ] {
        let tt = JulianDate::from_parts(day, fraction).unwrap();
        for observer in [399, 4, 5] {
            for target in [2, 4, 5, 6, 10, 301, 399] {
                if target == observer {
                    continue;
                }
                for (i, frame) in FRAMES.into_iter().enumerate() {
                    writeln!(requests, "{target} {observer} {i} {day} {fraction:.17e}").unwrap();
                    cases.push((target, observer, tt, frame));
                }
            }
        }
    }
    for tt in venus_from_mars_boundaries(&mut eph) {
        let (day, fraction) = tt.parts();
        writeln!(
            requests,
            "{} {} 2 {day} {fraction:.17e}",
            body_id::VENUS_BARYCENTER,
            body_id::MARS_BARYCENTER
        )
        .unwrap();
        cases.push((
            body_id::VENUS_BARYCENTER,
            body_id::MARS_BARYCENTER,
            tt,
            ECLIPTIC,
        ));
    }
    let mut process = Command::new(oracle)
        .arg(&bundle)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    process
        .stdin
        .take()
        .unwrap()
        .write_all(requests.as_bytes())
        .unwrap();
    let output = process.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "Taiyin reference: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let transcript = String::from_utf8(output.stdout).unwrap();
    assert_eq!(transcript.lines().count(), cases.len());
    let mut maxima = [0_f64; 3];
    let mut count_rates = 0;
    let mut max_rate = 0_f64;
    let count = cases.len();
    for ((target, observer, tt, frame), line) in cases.into_iter().zip(transcript.lines()) {
        let xyz: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(xyz.len(), if frame == ECLIPTIC { 4 } else { 3 });
        let reference: [f64; 3] = xyz[..3].try_into().unwrap();
        let actual = eph
            .apparent_from_body_tt(target, observer, tt, frame)
            .unwrap();
        if observer == 399 {
            assert_eq!(actual, eph.apparent_tt_in_frame(target, tt, frame).unwrap());
        }
        if frame == ECLIPTIC {
            let (place, rate) = eph
                .apparent_ecliptic_from_body_tt_with_longitude_rate(target, observer, tt)
                .unwrap();
            assert!((place.light_time_seconds - actual.light_time_seconds).abs() < 1e-10);
            assert!(
                norm(std::array::from_fn(
                    |i| place.position_km[i] - actual.position_km[i]
                )) < 1e-5
            );
            assert_eq!(
                rate,
                eph.apparent_longitude_rate_from_body_tt(target, observer, tt)
                    .unwrap()
            );
            let ut1 = eph.tt_to_ut1(tt).unwrap();
            let converted_tt = eph.ut1_to_tt(ut1).unwrap();
            assert_eq!(
                eph.apparent_longitude_rate_from_body_ut1(target, observer, ut1)
                    .unwrap(),
                eph.apparent_longitude_rate_from_body_tt(target, observer, converted_tt)
                    .unwrap()
            );
            if observer == body_id::EARTH {
                assert_eq!(
                    (place, rate),
                    eph.apparent_ecliptic_tt_with_longitude_rate(target, tt)
                        .unwrap()
                );
                assert_eq!(
                    eph.apparent_longitude_rate_from_body_ut1(target, observer, ut1)
                        .unwrap(),
                    eph.apparent_longitude_rate_ut1(target, ut1).unwrap()
                );
            }
            let d = (rate - xyz[3]).abs();
            max_rate = max_rate.max(d);
            count_rates += 1;
            assert!(
                d < 1e-10,
                "{target} from {observer} {tt:?}: {rate} vs {} ({d:e} rad/day)",
                xyz[3]
            );
        }
        let ref_dist = norm(reference);
        let position_km = norm(std::array::from_fn(|i| {
            actual.position_km[i] - reference[i]
        }));
        let chord = norm(std::array::from_fn(|i| {
            actual.position_km[i] / norm(actual.position_km) - reference[i] / ref_dist
        }));
        let angle_mas = (2.0 * (chord * 0.5).asin()).to_degrees() * 3_600_000.0;
        let light_time = (actual.light_time_seconds - ref_dist * LIGHT_S_PER_KM).abs();
        for (max, error) in maxima.iter_mut().zip([position_km, angle_mas, light_time]) {
            *max = max.max(error);
        }
        assert!(position_km < 1e-5 && angle_mas < 1e-3 && light_time < 1e-9,
            "{target} from {observer} {tt:?} {frame:?}: {position_km:e} km, {angle_mas:e} mas, {light_time:e} s");
    }
    println!(
        "{count} apparent places; max differences: {:.3e} km, {:.3e} mas, {:.3e} s",
        maxima[0], maxima[1], maxima[2]
    );
    println!("{count_rates} apparent longitude rates; max difference {max_rate:.3e} rad/day");
}
