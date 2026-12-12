use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    Ephemeris, Error, GeodeticObserver, HeliacalOptions, HeliacalTarget, JplRelease, JulianDate,
    NutationModel, PrecessionModel,
};

fn required(key: &str) -> PathBuf {
    PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")))
}

#[test]
#[ignore = "requires DE442, physical-center SPKs and the Taiyin magnitude oracle"]
fn apparent_magnitudes_match_taiyin_on_same_bsp() {
    let satellites = required("MAGNITUDE_SATELLITE_BSP_DIR");
    let de442 = required("DE442_BSP");
    // Same segment priority, with the planetary kernel last so its Sun and
    // Earth states take precedence over those carried in satellite kernels.
    let mut paths: Vec<_> = [
        "mar099.bsp",
        "jup365.bsp",
        "sat441.bsp",
        "ura111xl-799.bsp",
        "nep097.bsp",
        "plu060.bsp",
    ]
    .map(|file| satellites.join(file))
    .into_iter()
    .collect();
    paths.push(de442);
    let mut eph = Ephemeris::load_spk_parts(&paths, JplRelease::De442).unwrap();
    let ids = [10, 301, 199, 299, 499, 599, 699, 799, 899, 999];
    let epochs = [
        2_440_960.25, // Neptune's pre-1980 curve
        2_446_920.25,
        2_448_008.5,
        2_451_545.0,
        2_460_409.25,
        2_460_416.29,
        2_460_424.46,
        2_460_436.31, // Moon's crescent, first/full/last phases
        2_460_651.5,
        2_460_757.5,
        2_461_046.5, // Jupiter opposition, Saturn ring-plane, Venus branches
        2_462_034.198_17,
    ];
    let models = [
        (PrecessionModel::Vondrak2011, NutationModel::Iau2000B),
        (PrecessionModel::Iau2006, NutationModel::Iau2000A),
        (PrecessionModel::Iau1976, NutationModel::Iau1980),
    ];
    let mut queries = String::new();
    let mut expected = Vec::new();
    for (model, (p, n)) in models.into_iter().enumerate() {
        eph.set_precession_model(p);
        eph.set_nutation_model(n);
        for jd in epochs {
            let t = JulianDate::from_jd(jd).unwrap();
            let (day, fraction) = t.parts();
            for (i, id) in ids.into_iter().enumerate() {
                for scale in ['T', 'U'] {
                    let result = if scale == 'T' {
                        eph.apparent_magnitude_tt(id, t)
                    } else {
                        eph.apparent_magnitude_ut1(id, t)
                    };
                    let magnitude =
                        result.unwrap_or_else(|err| panic!("{id} {scale} {jd} {p:?}: {err}"));
                    writeln!(queries, "{scale} {model} {id} {day} {fraction:.17}").unwrap();
                    expected.push((i, id, scale, jd, model, magnitude));
                }
            }
        }
    }
    let mut child = Command::new(required("RUST_EPH_MAGNITUDE_ORACLE"))
        .args(&paths)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(queries.as_bytes()));
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "C++ oracle exited with {}",
        output.status
    );
    writer.join().unwrap().unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    let mut lines = text.lines();
    let mut worst = [0.0_f64; 10];
    for (i, id, scale, jd, model, magnitude) in &expected {
        let mut cols = lines.next().unwrap().split_whitespace();
        let reference: f64 = cols.next().unwrap().parse().unwrap();
        let phase: f64 = cols.next().unwrap().parse().unwrap();
        assert!(cols.next().is_none());
        let diff = (reference - magnitude).abs();
        worst[*i] = worst[*i].max(diff);
        assert!(diff < 2e-7, "{id} {scale} {jd} model {model}: Rust {magnitude}, C++ {reference}, diff {diff}, phase {phase}");
    }
    assert!(lines.next().is_none());
    eprintln!(
        "{} magnitudes, worst by NAIF ID {:?}: {worst:?} mag",
        expected.len(),
        ids
    );

    let t = JulianDate::from_jd(2_460_409.25).unwrap();
    let site = GeodeticObserver::wgs84(0.0, 0.0, 0.0);
    for id in [499, 699, 799, 899, 999] {
        let magnitude = eph.apparent_magnitude_ut1(id, t).unwrap();
        let inferred = eph
            .heliacal_visibility_ut1(
                HeliacalTarget::Body {
                    id,
                    magnitude: None,
                },
                t,
                site,
                HeliacalOptions::default(),
            )
            .unwrap();
        assert_eq!(inferred.target_magnitude, magnitude);
        let measured = eph
            .heliacal_visibility_ut1(
                HeliacalTarget::Body {
                    id,
                    magnitude: Some(3.0),
                },
                t,
                site,
                HeliacalOptions::default(),
            )
            .unwrap();
        assert_eq!(measured.target_magnitude, 3.0);
    }
    assert!(matches!(
        eph.apparent_magnitude_tt(399, t),
        Err(Error::UnsupportedMagnitudeTarget(399))
    ));
    let mut no_centers = Ephemeris::load_spk(paths.last().unwrap(), JplRelease::De442).unwrap();
    assert!(no_centers.apparent_magnitude_tt(4, t).unwrap().is_finite());
    assert!(matches!(
        no_centers.apparent_magnitude_tt(499, t),
        Err(Error::MissingTarget(499))
    ));
}
