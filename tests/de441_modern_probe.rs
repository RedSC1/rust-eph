use rust_eph::{
    register_semi_analytic, ApparentCorrections, ApparentFrame, Ephemeris, JplRelease, JulianDate,
};

const GEO: [i32; 10] = [1, 2, 399, 4, 5, 6, 7, 8, 9, 301];
const APP: [i32; 10] = [10, 1, 2, 4, 5, 6, 7, 8, 9, 301];

fn year(n: f64) -> f64 {
    2_451_545.0 + (n - 2000.0) * 365.25
}
fn epoch(jd: f64) -> JulianDate {
    JulianDate::from_jd(jd).unwrap()
}
fn norm(x: [f64; 3]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}
fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(std::array::from_fn(|i| a[i] - b[i]))
}

#[derive(Default)]
struct Stats(Vec<(f64, [f64; 5])>);

impl Stats {
    fn add(&mut self, t: f64, p: [f64; 3], q: [f64; 3], v: [f64; 3], w: [f64; 3]) {
        let cross = [
            p[1] * q[2] - p[2] * q[1],
            p[2] * q[0] - p[0] * q[2],
            p[0] * q[1] - p[1] * q[0],
        ];
        let angle = norm(cross).atan2(p.into_iter().zip(q).map(|(a, b)| a * b).sum::<f64>());
        let lon = p[1].atan2(p[0]) - q[1].atan2(q[0]);
        let lon = lon.sin().atan2(lon.cos()).abs();
        self.0.push((
            t,
            [
                angle.to_degrees() * 3600.0,
                distance(p, q),
                distance(v, w) * 1000.0,
                (norm(p) - norm(q)).abs(),
                lon.to_degrees() * 3600.0,
            ],
        ));
    }

    fn print(&self, label: &str, target: i32) {
        const NAMES: [&str; 5] = [
            "angle_arcsec",
            "position_km",
            "velocity_m_s",
            "distance_km",
            "lon_arcsec",
        ];
        print!("{label}|{target}|{}", self.0.len());
        for (i, name) in NAMES.into_iter().enumerate() {
            let mut e = self.0.iter().map(|(t, x)| (x[i], *t)).collect::<Vec<_>>();
            e.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            let count = e.len();
            let rms = (e.iter().map(|(x, _)| x * x).sum::<f64>() / count as f64).sqrt();
            let (max, date) = e[count - 1];
            let p99 = e[(count * 99).div_ceil(100) - 1].0;
            print!(
                "|{name}={rms:.8}/{p99:.8}/{max:.8}@{:.6}",
                2000.0 + (date - 2_451_545.0) / 365.25
            );
        }
        println!();
    }
}

fn stratified(start: f64, end: f64, count: usize, seed: u64) -> Vec<f64> {
    let mut rng = seed;
    let mut jd = vec![start];
    for i in 0..count {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        let jitter = ((rng >> 11) as f64) * (1.0 / (1_u64 << 53) as f64);
        jd.push(start + (end - start) * ((i as f64 + 0.05 + 0.90 * jitter) / count as f64));
    }
    jd.push(end);
    jd
}

fn model_pair(name: &str) -> (Ephemeris, Ephemeris) {
    register_semi_analytic(name).unwrap();
    let model = Ephemeris::from_source(name).unwrap();
    let reference =
        Ephemeris::load_spk(std::env::var_os("DE441_BSP").unwrap(), JplRelease::De441).unwrap();
    (model, reference)
}

fn add_geometric(model: &mut Ephemeris, jpl: &mut Ephemeris, t: f64, body: i32, stats: &mut Stats) {
    let center = if body == 301 { 399 } else { 10 };
    let a = model.state_tdb_jd(body, center, epoch(t)).unwrap();
    let b = jpl.state_tdb_jd(body, center, epoch(t)).unwrap();
    stats.add(
        t,
        a.position_km,
        b.position_km,
        a.velocity_km_s,
        b.velocity_km_s,
    );
}

fn add_apparent(model: &mut Ephemeris, jpl: &mut Ephemeris, t: f64, body: i32, stats: &mut Stats) {
    let tt = epoch(t);
    let frame = ApparentFrame::TrueEclipticOfDate;
    let a = model
        .apparent_kinematics_tt(body, tt, frame, ApparentCorrections::default())
        .unwrap();
    let b = jpl
        .apparent_kinematics_tt(body, tt, frame, ApparentCorrections::default())
        .unwrap();
    stats.add(
        t,
        a.position_km,
        b.position_km,
        a.velocity_km_s,
        b.velocity_km_s,
    );
}

#[test]
#[ignore = "requires the full DE441 BSP and a dense sampling run"]
fn modern_accuracy_probe() {
    let (mut model, mut jpl) = model_pair("modern-accuracy");
    let mut geo: [Stats; 10] = std::array::from_fn(|_| Stats::default());
    for t in stratified(year(1550.0), year(2650.0), 65536, 0xa9ccaf99125d2ccd) {
        for (i, body) in GEO.into_iter().enumerate() {
            add_geometric(&mut model, &mut jpl, t, body, &mut geo[i]);
        }
    }
    for (i, body) in GEO.into_iter().enumerate() {
        geo[i].print("geo", body);
    }
    let mut app: [Stats; 10] = std::array::from_fn(|_| Stats::default());
    for t in stratified(year(1550.0), year(2650.0), 16384, 0x564d56ef2ba8ba03) {
        for (i, body) in APP.into_iter().enumerate() {
            add_apparent(&mut model, &mut jpl, t, body, &mut app[i]);
        }
    }
    for (i, body) in APP.into_iter().enumerate() {
        app[i].print("app", body);
    }
}

#[test]
#[ignore = "requires the full DE441 BSP"]
fn pluto_accuracy_probe() {
    let (mut model, mut jpl) = model_pair("pluto-accuracy");
    for (start, end) in [
        (1550, 1590),
        (1590, 1600),
        (1600, 2200),
        (2200, 2210),
        (2210, 2650),
    ] {
        let lo = year(f64::from(start));
        let hi = year(f64::from(end));
        let mut geo = Stats::default();
        let mut app = Stats::default();
        // Daily at the joins; four-day cadence across the longer windows.
        let step = if end - start == 10 { 1.0 } else { 4.0 };
        let mut t = lo;
        while t <= hi {
            add_geometric(&mut model, &mut jpl, t, 9, &mut geo);
            add_apparent(&mut model, &mut jpl, t, 9, &mut app);
            t += step;
        }
        add_geometric(&mut model, &mut jpl, hi, 9, &mut geo);
        add_apparent(&mut model, &mut jpl, hi, 9, &mut app);
        geo.print(&format!("pluto-geo-{start}-{end}"), 9);
        app.print(&format!("pluto-app-{start}-{end}"), 9);
    }
    for boundary in [1590., 1600., 2200., 2210.] {
        let t = epoch(year(boundary));
        // Remove physical motion using the local derivative; check residual jump.
        let a = model
            .state_tdb_jd(9, 10, t.add_seconds(-0.25).unwrap())
            .unwrap();
        let b = model
            .state_tdb_jd(9, 10, t.add_seconds(0.25).unwrap())
            .unwrap();
        let predicted = std::array::from_fn(|i| {
            a.position_km[i] + (a.velocity_km_s[i] + b.velocity_km_s[i]) * 0.25
        });
        println!(
            "pluto-seam|{boundary}|residual_position_km={:.9}|velocity_delta_km_s={:.12}",
            distance(predicted, b.position_km),
            distance(a.velocity_km_s, b.velocity_km_s)
        );
    }
}

#[test]
#[ignore = "requires the full DE441 BSP"]
fn conjunction_velocity_probe() {
    let (mut model, mut jpl) = model_pair("conjunction-probe");
    let frame = ApparentFrame::TrueEclipticOfDate;
    for (body, when) in [
        (6, 2432.029768),
        (7, 2321.947417),
        (8, 2084.588240),
        (9, 2266.027379),
    ] {
        let tt = epoch(year(when));
        let sun = jpl.apparent_tt(10, tt).unwrap().position_km;
        let target = jpl.apparent_tt(body, tt).unwrap().position_km;
        let elong = sun.into_iter().zip(target).map(|(a, b)| a * b).sum::<f64>()
            / (norm(sun) * norm(target));
        print!(
            "outlier {body} {when} separation {:.6} deg",
            elong.clamp(-1.0, 1.0).acos().to_degrees()
        );
        for cfg in [
            ApparentCorrections::default(),
            ApparentCorrections {
                deflectors: &[],
                ..ApparentCorrections::default()
            },
        ] {
            let a = model.apparent_kinematics_tt(body, tt, frame, cfg).unwrap();
            let b = jpl.apparent_kinematics_tt(body, tt, frame, cfg).unwrap();
            print!(
                " | {:.6} m/s",
                1000.0 * distance(a.velocity_km_s, b.velocity_km_s)
            );
        }
        println!();
    }
}
