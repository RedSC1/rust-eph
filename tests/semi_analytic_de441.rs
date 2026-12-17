use rust_eph::{
    body_id, register_semi_analytic, ApparentCorrections, ApparentFrame, Ephemeris, JplRelease,
    JulianDate,
};

fn norm(v: [f64; 3]) -> f64 {
    v.into_iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn difference(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(std::array::from_fn(|i| a[i] - b[i]))
}

fn direction_difference_arcsec(a: [f64; 3], b: [f64; 3]) -> f64 {
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let dot = a.into_iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    norm(cross).atan2(dot).to_degrees() * 3600.0
}

struct Stats<const N: usize> {
    count: usize,
    square_total: [f64; N],
    maximum: [f64; N],
}

impl<const N: usize> Default for Stats<N> {
    fn default() -> Self {
        Self {
            count: 0,
            square_total: [0.0; N],
            maximum: [0.0; N],
        }
    }
}

impl<const N: usize> Stats<N> {
    fn add(&mut self, row: [f64; N]) {
        self.count += 1;
        for (i, x) in row.into_iter().enumerate() {
            assert!(x.is_finite());
            self.square_total[i] += x * x;
            self.maximum[i] = self.maximum[i].max(x);
        }
    }

    fn rms(&self) -> [f64; N] {
        self.square_total
            .map(|sum| (sum / self.count as f64).sqrt())
    }
}

#[test]
#[ignore = "needs the original full DE441 BSP"]
fn geocentric_apparent_and_barycentric_states_against_de441() {
    let bsp = std::env::var_os("DE441_BSP").expect("set DE441_BSP");
    let mut jpl = Ephemeris::load_spk(bsp, JplRelease::De441).unwrap();
    let id = "semi-analytic-vs-de441";
    register_semi_analytic(id).unwrap();
    let mut model = Ephemeris::from_source(id).unwrap();
    const MODERN_START: f64 = 2_305_445.0;
    const MODERN_END: f64 = 2_524_595.0;
    const START: f64 = -470_455.0;
    const END: f64 = 5_373_545.0;
    let frame = ApparentFrame::TrueEclipticOfDate;
    let mut barycentric = [Stats::<2>::default(), Stats::<2>::default()];
    let targets = [10, 1, 2, 4, 5, 6, 7, 8, 301];
    for (lo, hi, n, label) in [
        (MODERN_START, MODERN_END, 401, "1600–2200"),
        (START, END, 2401, "full"),
    ] {
        let mut stats: [Stats<4>; 9] = std::array::from_fn(|_| Stats::default());
        for i in 0..n {
            // Non-fitted, deterministic stratified epochs. Leave room for
            // retarded emission at both ends of the hard source coverage.
            let jitter = ((i as u64 * 1_664_525 + 1_013_904_223) % 104_729) as f64 / 104_729.0;
            let td =
                JulianDate::from_jd(lo + (hi - lo) * (i as f64 + 0.1 + 0.8 * jitter) / n as f64)
                    .unwrap();
            for (slot, target) in [body_id::SUN, body_id::EARTH].into_iter().enumerate() {
                let expected = jpl.state_tdb_jd(target, 0, td).unwrap();
                let actual = model.state_tdb_jd(target, 0, td).unwrap();
                barycentric[slot].add([
                    difference(expected.position_km, actual.position_km),
                    1000.0 * difference(expected.velocity_km_s, actual.velocity_km_s),
                ]);
            }
            for (slot, target) in targets.into_iter().enumerate() {
                let expected = jpl
                    .apparent_kinematics_tt(target, td, frame, ApparentCorrections::default())
                    .unwrap();
                let actual = model
                    .apparent_kinematics_tt(target, td, frame, ApparentCorrections::default())
                    .unwrap();
                let ref_rate = jpl.apparent_longitude_rate_tt(target, td).unwrap();
                let got_rate = model.apparent_longitude_rate_tt(target, td).unwrap();
                stats[slot].add([
                    direction_difference_arcsec(expected.position_km, actual.position_km),
                    difference(expected.position_km, actual.position_km),
                    1000.0 * difference(expected.velocity_km_s, actual.velocity_km_s),
                    (got_rate - ref_rate).abs().to_degrees() * 3600.0,
                ]);
            }
        }
        for (slot, target) in targets.into_iter().enumerate() {
            let entry = &stats[slot];
            let rms = entry.rms();
            println!(
                "{label} {target:2}: RMS {rms:?}, max {:?} [arcsec, km, m/s, arcsec/day]",
                entry.maximum
            );
            // Guard against a bad frame, center, or rate scale. These are
            // sampled regression budgets, not all-time accuracy promises.
            let limit = if target == 10 && label == "full" {
                [0.3, 160.0, 0.3, 0.12]
            } else if target == 10 {
                [0.04, 35.0, 0.1, 0.04]
            } else if target == 301 && label == "full" {
                [1.6, 4.0, 0.2, 0.7]
            } else if target == 301 {
                [0.25, 0.6, 0.05, 0.15]
            } else if label == "full" {
                [1.5, 20000.0, 0.35, 0.15]
            } else {
                [0.1, 1000.0, 0.2, 0.06]
            };
            for i in 0..4 {
                assert!(
                    rms[i] <= limit[i],
                    "{label} {target}: {rms:?} exceeds {limit:?}"
                );
            }
        }
    }
    for (slot, target) in [body_id::SUN, body_id::EARTH].into_iter().enumerate() {
        let entry = &barycentric[slot];
        println!(
            "{target} / SSB: RMS {:?}, max {:?} [km, m/s]",
            entry.rms(),
            entry.maximum
        );
        let limits = if target == body_id::SUN {
            [200.0, 0.01]
        } else {
            [650.0, 0.55]
        };
        assert!(entry.maximum[0] < limits[0]);
        assert!(entry.maximum[1] < limits[1]);
    }
}
