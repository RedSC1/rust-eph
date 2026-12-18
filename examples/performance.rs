//! Warm native throughput on the same epochs for the three source types.
//! cargo run --release --example performance -- de442.bsp /path/to/de442-full
use rust_eph::{
    register_semi_analytic, ApparentCorrections, ApparentFrame, Ephemeris, JplRelease, JulianDate,
};
use std::{hint::black_box, path::PathBuf, time::Instant};

fn measure(mut f: impl FnMut(), count: usize) -> f64 {
    f(); // Warm the source and caches before timing.
    let mut rounds = [0.0; 7];
    for elapsed in &mut rounds {
        let start = Instant::now();
        f();
        *elapsed = start.elapsed().as_secs_f64() * 1e6 / count as f64;
    }
    rounds.sort_by(f64::total_cmp);
    rounds[3]
}

fn bench(label: &str, eph: &mut Ephemeris, epochs: &[JulianDate]) {
    for (name, body, center) in [("Sun/SSB", 10, 0), ("Moon/Earth", 301, 399)] {
        let us = measure(
            || {
                for &t in epochs {
                    black_box(eph.state_tdb_jd(body, center, black_box(t)).unwrap());
                }
            },
            epochs.len(),
        );
        println!("{label}|geometric {name}|{us:.3}");
    }
    for (name, body) in [("Sun", 10), ("Moon", 301), ("Mars", 4)] {
        let us = measure(
            || {
                for &t in epochs {
                    black_box(
                        eph.apparent_kinematics_tt(
                            body,
                            black_box(t),
                            ApparentFrame::TrueEclipticOfDate,
                            ApparentCorrections::default(),
                        )
                        .unwrap(),
                    );
                }
            },
            epochs.len(),
        );
        println!("{label}|apparent {name}|{us:.3}");
    }
}

fn bench_eclipses(label: &str, eph: &mut Ephemeris) {
    // Thirty years of consecutive searches with contacts, no maps or observer.
    let start = JulianDate::from_jd(2_451_545.0).unwrap();
    let end = JulianDate::from_jd(2_451_545.0 + 30.0 * 365.25).unwrap();
    let solar_count = eph.search_solar_eclipses_tt(start, end).unwrap().len();
    let lunar_count = eph.search_lunar_eclipses_tt(start, end).unwrap().len();
    let solar_us = measure(
        || {
            black_box(eph.search_solar_eclipses_tt(start, end).unwrap());
        },
        solar_count,
    );
    let lunar_us = measure(
        || {
            black_box(eph.search_lunar_eclipses_tt(start, end).unwrap());
        },
        lunar_count,
    );
    println!("{label}|global solar eclipse ({solar_count} events)|{solar_us:.3}");
    println!("{label}|global lunar eclipse ({lunar_count} events)|{lunar_us:.3}");
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: performance <de442.bsp> <de442-opm2-directory>".into());
    }
    let mut files: Vec<PathBuf> = std::fs::read_dir(&args[1])?
        .map(|entry| entry.map(|e| e.path()))
        .collect::<Result<_, _>>()?;
    files.retain(|p| p.extension().is_some_and(|ext| ext == "opm2"));
    files.sort();
    let epochs: Vec<_> = (0..2048)
        .map(|i| JulianDate::from_parts(2_451_545 + i / 96, (i % 96) as f64 / 96.0).unwrap())
        .collect();
    let mut spk = Ephemeris::load_spk(&args[0], JplRelease::De442)?;
    let mut opm = Ephemeris::load_opm2_parts(files, JplRelease::De442)?;
    register_semi_analytic("performance-builtin")?;
    let mut builtin = Ephemeris::from_source("performance-builtin")?;
    bench("BSP", &mut spk, &epochs);
    bench("OPM2", &mut opm, &epochs);
    bench("Built-in", &mut builtin, &epochs);
    bench_eclipses("BSP", &mut spk);
    bench_eclipses("OPM2", &mut opm);
    Ok(())
}
