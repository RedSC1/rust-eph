use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    Ayanamsha, Ephemeris, Error, JplRelease, JulianDate, LunarPoint, LunarPointFrame,
};

use LunarPoint::*;
use LunarPointFrame::*;

const POINTS: [(char, LunarPoint, usize); 5] = [
    ('M', MeanAscendingNode, 0),
    ('m', MeanDescendingNode, 0),
    ('T', TrueAscendingNode, 1),
    ('t', TrueDescendingNode, 1),
    ('A', MeanApogee, 2),
];
const FRAMES: [(char, LunarPointFrame); 3] = [
    ('M', MeanEclipticOfDate),
    ('T', TrueEclipticOfDate),
    ('S', Sidereal(Ayanamsha::Lahiri)),
];
// Per-kind bounds for longitude (arcsec), latitude (arcsec), and rate
// (deg/day). Swiss's independent models are not the port's golden values.
const TAIYIN_LIMITS: [[f64; 3]; 3] = [[1e-8, 1e-11, 2e-9], [1e-8, 1e-11, 2e-9], [5e-7, 1e-7, 1e-7]];
const SWISS_LIMITS: [[f64; 3]; 3] = [[0.08, 1e-8, 1e-7], [0.03, 1e-8, 4e-5], [0.09, 0.002, 2e-7]];

fn angle_delta(a: f64, b: f64) -> f64 {
    (a - b + PI).rem_euclid(TAU) - PI
}

#[test]
#[ignore = "requires DE441 and the Taiyin/Swiss lunar-points oracle with Swiss .se3 data"]
fn lunar_points_against_taiyin_and_swiss() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(&bsp, JplRelease::De441).unwrap();
    let mut epochs: Vec<_> = [
        (2_451_545, 0.0),
        (2_460_409, 0.26),
        (2_458_799, 0.137),
        (2_440_587, 0.5),
        (2_460_310, 0.8),
    ]
    .into_iter()
    .chain((2_460_401..2_460_431).map(|day| (day, 0.137)))
    .map(|(day, fraction)| JulianDate::from_parts(day, fraction).unwrap())
    .collect();

    // The mean ascending node moves backwards across 0°. The derivative
    // stencil must see a short negative arc, not a jump of almost one turn.
    let mut lo = JulianDate::from_jd(2_453_890.0).unwrap();
    let mut hi = JulianDate::from_jd(2_453_925.0).unwrap();
    let longitude = |eph: &mut Ephemeris, tt| {
        eph.lunar_point_tt(MeanAscendingNode, tt, MeanEclipticOfDate)
            .unwrap()
            .longitude_rad
    };
    assert!(angle_delta(longitude(&mut eph, lo), 0.0) > 0.0);
    assert!(angle_delta(longitude(&mut eph, hi), 0.0) < 0.0);
    while hi.seconds_since(lo) > 0.05 {
        let mid = lo.add_seconds(hi.seconds_since(lo) * 0.5).unwrap();
        if angle_delta(longitude(&mut eph, mid), 0.0) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let before = lo.add_seconds(-15.0).unwrap();
    let after = hi.add_seconds(15.0).unwrap();
    assert!(longitude(&mut eph, before).to_degrees() < 0.01);
    assert!(longitude(&mut eph, after).to_degrees() > 359.99);
    for tt in [before, lo, after] {
        let rate = eph
            .lunar_point_tt(MeanAscendingNode, tt, MeanEclipticOfDate)
            .unwrap()
            .longitude_rate_rad_per_day
            .to_degrees();
        assert!((-0.054..-0.052).contains(&rate));
        epochs.push(tt);
    }

    let mut queries = Vec::new();
    let mut input = String::new();
    for tt in epochs {
        let (day, fraction) = tt.parts();
        for (symbol, point, group) in POINTS {
            for (key, frame) in FRAMES {
                writeln!(input, "{symbol} {key} {day} {fraction:.17e}").unwrap();
                queries.push((point, frame, group, tt));
            }
        }
    }
    let mut child =
        Command::new(std::env::var_os("LUNAR_POINTS_ORACLE").expect("set LUNAR_POINTS_ORACLE"))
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
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    writer.join().unwrap().unwrap();
    let output = String::from_utf8(out.stdout).unwrap();
    let mut rows = output.lines();
    let swiss_version = rows.next().unwrap();
    assert_eq!(rows.clone().count(), queries.len());

    let mut maxima = [[[0.0_f64; 3]; 2]; 3];
    let mut swiss_mean_frame_maxima = [[0.0_f64; 3]; 3];
    let arcsec = |rad: f64| rad.abs().to_degrees() * 3600.0;
    let comparison_count = queries.len();
    for ((point, frame, group, tt), row) in queries.into_iter().zip(rows) {
        let raw: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert_eq!(raw.len(), 6);
        assert!(raw.iter().all(|x| x.is_finite()));
        let p = eph.lunar_point_tt(point, tt, frame).unwrap();
        assert_eq!(p.frame, frame);
        assert!((0.0..TAU).contains(&p.longitude_rad));
        assert!(p.longitude_rate_rad_per_day.is_finite());
        if point != MeanApogee {
            assert_eq!(p.latitude_rad, 0.0);
        } else {
            assert!(p.latitude_rad.to_degrees().abs() <= 5.145396);
        }
        if matches!(point, TrueDescendingNode | MeanDescendingNode) {
            let ascending = if point == TrueDescendingNode {
                TrueAscendingNode
            } else {
                MeanAscendingNode
            };
            let a = eph.lunar_point_tt(ascending, tt, frame).unwrap();
            assert!(angle_delta(p.longitude_rad, a.longitude_rad + PI).abs() < 2e-15);
            assert!((p.longitude_rate_rad_per_day - a.longitude_rate_rad_per_day).abs() < 5e-12);
        }
        for (ref_index, values) in raw.chunks_exact(3).enumerate() {
            let errors = [
                arcsec(angle_delta(p.longitude_rad, values[0])),
                arcsec(p.latitude_rad - values[1]),
                (p.longitude_rate_rad_per_day - values[2])
                    .abs()
                    .to_degrees(),
            ];
            let (name, limits) = if ref_index == 0 {
                ("Taiyin", TAIYIN_LIMITS[group])
            } else {
                ("Swiss", SWISS_LIMITS[group])
            };
            assert!(
                errors
                    .into_iter()
                    .zip(limits)
                    .all(|(error, limit)| error < limit),
                "{name} {point:?} {frame:?} {tt:?}: {errors:?}, bounds {limits:?}"
            );
            for (max, error) in maxima[group][ref_index].iter_mut().zip(errors) {
                *max = max.max(error);
            }
            if ref_index == 1 && frame == MeanEclipticOfDate {
                for (max, error) in swiss_mean_frame_maxima[group].iter_mut().zip(errors) {
                    *max = max.max(error);
                }
            }
        }
    }
    println!("{comparison_count} lunar points with rates (arcsec, arcsec, deg/day)");
    for (name, [taiyin, swiss]) in ["Mean node", "True node", "Mean apogee"]
        .into_iter()
        .zip(maxima)
    {
        println!("{name}: Taiyin {taiyin:?}; Swiss {swiss_version} {swiss:?}");
    }
    println!("Swiss mean frame only: {swiss_mean_frame_maxima:?}");
}

#[test]
#[ignore = "requires the local DE441 BSP"]
fn lunar_points_time_and_coverage_contract() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut eph = Ephemeris::load_spk(bsp, JplRelease::De441).unwrap();
    let j2000 = JulianDate::from_jd(2_451_545.0).unwrap();
    let tt = eph.ut1_to_tt(j2000).unwrap();
    for (_, point, _) in POINTS {
        for (_, frame) in FRAMES {
            assert_eq!(
                eph.lunar_point_ut1(point, j2000, frame).unwrap(),
                eph.lunar_point_tt(point, tt, frame).unwrap()
            );
        }
    }
    let start = j2000.add_seconds(-479_654_827_200.0).unwrap();
    // A valid central orbit, but the rate stencil requires positions before coverage.
    assert!(eph.state(301, 399, -479_654_827_170.0).is_ok());
    assert!(matches!(
        eph.lunar_point_tt(
            TrueAscendingNode,
            start.add_seconds(30.0).unwrap(),
            MeanEclipticOfDate
        ),
        Err(Error::OutOfCoverage(_))
    ));
    assert!(eph
        .lunar_point_tt(
            TrueAscendingNode,
            start.add_seconds(70.0).unwrap(),
            MeanEclipticOfDate
        )
        .is_ok());
    assert!(eph
        .lunar_point_tt(
            MeanApogee,
            start.add_seconds(-3600.0).unwrap(),
            MeanEclipticOfDate
        )
        .is_ok());
}
