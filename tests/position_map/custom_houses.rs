use super::*;
use rust_eph::{register_house_system, CustomHouseInput, CustomHouseSystem, Error};
use std::{f64::consts::FRAC_PI_6, fmt::Write as _};

fn example_house(input: CustomHouseInput) -> Option<[f64; 12]> {
    if input.geometry.latitude_rad().abs() > 1.3 {
        return None;
    }
    // Same non-uniform test rule as the C++ callback, deliberately unwrapped.
    Some(std::array::from_fn(|i| {
        input.ascendant_rad
            + 0.1
            + i as f64 * FRAC_PI_6
            + if i % 2 != 0 {
                0.03 * input.midheaven_rad.sin()
            } else {
                0.0
            }
    }))
}

fn check_houses(eph: &mut Ephemeris, dir: &std::path::Path, release: JplRelease) {
    let name = "same-callback-as-taiyin";
    static INIT: std::sync::OnceLock<CustomHouseSystem> = std::sync::OnceLock::new();
    let model = INIT.get_or_init(|| register_house_system(name, example_house).unwrap());
    let mut input = String::new();
    let mut results = Vec::new();
    for (day, frac, longitude, latitude, body_lon) in [
        (2_289_500, 0.7, 2.9, 0.55, 6.27),
        (2_451_545, 0.0, -1.2, 0.0, 0.02),
        (2_460_409, 0.25, -1.6, 0.57, 2.1),
        (2_500_000, 0.9, 1.7, -1.25, 4.2),
        (2_687_600, 0.01, 2.3, -0.07, 0.13),
        (2_460_409, 0.25, 0.2, 1.31, 4.0),
    ] {
        let t = jd(day, frac);
        for (tt, op) in [(true, 'c'), (false, 'C')] {
            writeln!(
                input,
                "{op} {day} {frac:.17e} {longitude} {latitude} {body_lon}"
            )
            .unwrap();
            let chart = if tt {
                eph.custom_houses_tt(t, longitude, latitude, name)
            } else {
                eph.custom_houses_ut1(t, longitude, latitude, name)
            };
            if let Ok(chart) = &chart {
                assert_eq!(*chart, model.houses(chart.geometry).unwrap());
            }
            results.push((chart, body_lon, latitude.abs() > 1.3));
        }
    }
    let cpp = reference_at_source(&input, None, dir, release);
    let mut max_cusp: f64 = 0.0;
    let mut max_place: f64 = 0.0;
    assert_eq!(cpp.len(), results.len());
    for ((chart, longitude, outside), row) in results.into_iter().zip(cpp) {
        match chart {
            Ok(chart) => {
                assert!(!outside);
                assert_eq!(row[0], 0.0);
                assert_eq!(row[6], 0.0); // C++ callback didn't fall back either.
                let angles = [
                    chart.geometry.armc_rad(),
                    chart.ascendant_rad,
                    chart.midheaven_rad,
                    chart.vertex_rad,
                    chart.east_point_rad,
                ];
                for (a, b) in angles.into_iter().zip(&row[1..6]) {
                    diff(a, *b, 2e-9, "custom house axis");
                }
                for (a, b) in chart.cusps_rad.into_iter().zip(&row[7..19]) {
                    max_cusp = max_cusp.max(diff(a, *b, 2e-9, "custom cusp"));
                }
                assert_eq!(row[19], 0.0);
                max_place = max_place.max(diff(
                    chart
                        .position_from_longitude(longitude)
                        .unwrap()
                        .continuous(),
                    row[20],
                    4e-9,
                    "custom fractional house",
                ));
            }
            Err(Error::UndefinedCustomHouse(_)) => {
                assert!(outside);
                assert!(row[0] < 0.0);
                assert_eq!(row.len(), 1);
            }
            other => panic!("unexpected result: {other:?}"),
        }
    }
    println!(
        "{release:?} custom charts: max cusp {max_cusp:e} rad, placement {max_place:e} houses"
    );
}

#[test]
#[ignore = "requires DE441 OPM2 and the Taiyin position-map oracle"]
fn custom_tropical_houses_match_taiyin_on_de441() {
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    check_houses(&mut source(), &dir, JplRelease::De441);
}

#[test]
#[ignore = "requires DE442 OPM2 and the Taiyin position-map oracle"]
fn de442_custom_houses_and_position_state_smoke_match_taiyin() {
    let dir = PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").unwrap());
    let release = JplRelease::De442;
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mercury", "mars"].map(|body| dir.join(format!("{body}.opm2"))),
        release,
    )
    .unwrap();
    check_houses(&mut eph, &dir, release);
    let mut input = String::new();
    let mut rust = Vec::new();
    for day in [2_289_500, 2_451_545, 2_460_409, 2_687_600] {
        for target in [10, 301, 1, 4] {
            for (mode, flags) in [OPTICS[0], OPTICS[5]] {
                writeln!(input, "B {day} 0.25 {target} 0 {flags} 0 0").unwrap();
                rust.push(
                    eph.state_tt_with_position_options(
                        target,
                        jd(day, 0.25),
                        ApparentFrame::Icrf,
                        PositionOptions {
                            mode,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                );
            }
        }
    }
    let cpp = reference_at_source(&input, None, &dir, release);
    let mut max = [0.0_f64; 2];
    assert_eq!(cpp.len(), rust.len());
    for (state, row) in rust.into_iter().zip(cpp) {
        let error = vector_diff(state, &row, 5e-13, 3e-11, "DE442 bundle");
        max = [max[0].max(error[0]), max[1].max(error[1])];
    }
    println!(
        "DE442 apparent/geometric states: max {:e} AU and {:e} AU/day",
        max[0], max[1]
    );
}
