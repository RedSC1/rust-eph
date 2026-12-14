use rust_eph::{
    ApparentCorrections, ApparentFrame, Ayanamsha, DeflectionModel, EclipseModels, Ephemeris,
    GeodeticObserver, HouseSystem, JplRelease, JulianDate, PositionMode, PositionOptions,
    Refraction, SiderealAxes, SiderealDefinition, SiderealEpoch, SiderealFrame, SiderealPlane,
    SiderealPrecessionPolicy, SiderealProjection, SolarEclipseKind, SolarEclipseMapProduct,
    SolarEclipsePathPoint, StarCatalog, StarMotionOptions, State,
};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

#[path = "position_map/batch_parallax_houses.rs"]
mod batch_parallax_houses;
#[path = "position_map/compatibility.rs"]
mod compatibility;
#[path = "position_map/custom_houses.rs"]
mod custom_houses;

const AU: f64 = 149_597_870.7;
const DAY: f64 = 86400.0;
const MANUAL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/manual-stars.tsf1"
);

fn jd(day: i64, frac: f64) -> JulianDate {
    JulianDate::from_parts(day, frac).unwrap()
}

fn catalog_path() -> PathBuf {
    PathBuf::from(std::env::var_os("TAIYIN_LITE_TSC1").unwrap())
}

fn source() -> Ephemeris {
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    Ephemeris::load_opm2_parts(
        ["sun", "emb", "moon", "mercury", "mars"].map(|name| dir.join(format!("{name}.opm2"))),
        JplRelease::De441,
    )
    .unwrap()
}

fn reference(input: &str) -> Vec<Vec<f64>> {
    reference_with_limb(input, None)
}

fn reference_with_limb(input: &str, limb: Option<&std::path::Path>) -> Vec<Vec<f64>> {
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    reference_at_source(input, limb, &dir, JplRelease::De441)
}

fn reference_at_source(
    input: &str,
    limb: Option<&std::path::Path>,
    dir: &std::path::Path,
    release: JplRelease,
) -> Vec<Vec<f64>> {
    let mut command = Command::new(std::env::var_os("RUSTEPH_POSITION_MAP_ORACLE").unwrap());
    match release {
        JplRelease::De441 => { command.env_remove("RUSTEPH_ORACLE_DE442"); }
        JplRelease::De442 => { command.env("RUSTEPH_ORACLE_DE442", "1"); }
    }
    let mut child = command
        .arg(dir)
        .arg(catalog_path())
        .arg(MANUAL)
        .args(limb)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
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
        "{input}: {} {}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|row| row.split_whitespace().map(|v| v.parse().unwrap()).collect())
        .collect()
}

fn diff(a: f64, b: f64, tol: f64, field: &str) -> f64 {
    let e = (a - b).abs();
    assert!(
        e <= tol,
        "{field}: {a:.14e} vs {b:.14e}; diff {e:.9e}, tolerance {tol:.9e}"
    );
    e
}

fn wrap(x: f64, period: f64) -> f64 {
    (x + period / 2.0).rem_euclid(period) - period / 2.0
}

fn vector_diff(
    a: State,
    cpp: &[f64],
    position_tol: f64,
    velocity_tol: f64,
    label: &str,
) -> [f64; 2] {
    let mut max: [f64; 2] = [0.; 2];
    for i in 0..3 {
        max[0] = max[0].max(diff(
            a.position_km[i] / AU,
            cpp[i],
            position_tol,
            &format!("{label} cartesian position axis {i}"),
        ));
        max[1] = max[1].max(diff(
            a.velocity_km_s[i] / AU * DAY,
            cpp[3 + i],
            velocity_tol,
            &format!("{label} cartesian velocity axis {i}"),
        ));
    }
    max
}

const OPTICS: [(PositionMode, u32); 6] = [
    (
        PositionMode::Apparent {
            aberration: true,
            deflection: true,
        },
        0,
    ),
    (
        PositionMode::Apparent {
            aberration: false,
            deflection: true,
        },
        1 << 5,
    ),
    (
        PositionMode::Apparent {
            aberration: true,
            deflection: false,
        },
        1 << 6,
    ),
    (
        PositionMode::Apparent {
            aberration: false,
            deflection: false,
        },
        (1 << 5) | (1 << 6),
    ),
    (PositionMode::Astrometric, 1 << 7),
    (PositionMode::Geometric, 1 << 4),
];

#[test]
fn state_spherical_uses_the_moving_coordinate_velocity() {
    let s = State {
        position_km: [30., 40., 0.],
        velocity_km_s: [0., 0.01, 0.02],
    }
    .spherical()
    .unwrap();
    diff(s.longitude_rad_per_day, 10.368, 1e-12, "longitude rate");
    diff(s.latitude_rad_per_day, 34.56, 1e-12, "latitude rate");
    diff(s.distance_km_per_s, 0.008, 1e-12, "radial velocity");
    assert!(State {
        position_km: [0., 0., 1.],
        velocity_km_s: [0.; 3]
    }
    .spherical()
    .is_err());
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn body_position_switches_match_taiyin() {
    let mut eph = source();
    let mut mx = [0.0_f64; 2];
    for (op, day, frac, target, frame, frame_id) in [
        ('B', 2460409, 0.27, 301, ApparentFrame::Icrf, 0),
        ('b', 2460409, 0.27, 1, ApparentFrame::TrueEclipticOfDate, 2),
        ('B', 2415200, 0.48, 4, ApparentFrame::MeanEquatorOfDate, 5),
    ] {
        let t = jd(day, frac);
        for (mode, flags) in OPTICS {
            for shapiro in [false, true] {
                let options = PositionOptions {
                    mode,
                    corrections: ApparentCorrections {
                        shapiro_delay: shapiro,
                        ..ApparentCorrections::default()
                    },
                };
                let input = format!(
                    "{op} {day} {frac} {target} {frame_id} {flags} {} 0\n",
                    u8::from(shapiro)
                );
                let cpp = &reference(&input)[0];
                let (state, p) = if op == 'B' {
                    (
                        eph.state_tt_with_position_options(target, t, frame, options),
                        eph.position_tt_with_options(target, t, frame, options),
                    )
                } else {
                    (
                        eph.state_ut1_with_position_options(target, t, frame, options),
                        eph.position_ut1_with_options(target, t, frame, options),
                    )
                };
                let d = vector_diff(state.unwrap(), cpp, 2e-12, 4e-11, &input);
                let p = p.unwrap();
                assert_eq!(p.light_time_seconds == 0.0, mode == PositionMode::Geometric);
                for i in 0..3 {
                    mx[0] = mx[0].max(diff(p.position_km[i] / AU, cpp[i], 2e-12, &input));
                }
                mx[1] = mx[1].max(d[1]);
            }
        }
    }
    let ut1 = jd(2460409, 0.27);
    let tt = eph.ut1_to_tt(ut1).unwrap();
    let site = GeodeticObserver::wgs84((-96.8_f64).to_radians(), 32.8_f64.to_radians(), 180.0);
    for (mode, flags) in OPTICS {
        let options = PositionOptions {
            mode,
            ..PositionOptions::default()
        };
        let input = format!("X 2460409 0.27 301 1 {flags} 0 0\n");
        let cpp = &reference(&input)[0];
        let frame = ApparentFrame::TrueEquatorOfDate;
        let r = eph
            .topocentric_state_at_with_position_options(301, ut1, tt, site, frame, options)
            .unwrap();
        let d = vector_diff(r, cpp, 2e-12, 4e-11, &input);
        let p = eph
            .topocentric_position_at_with_options(301, ut1, tt, site, frame, options)
            .unwrap();
        for i in 0..3 {
            mx[0] = mx[0].max(diff(p.position_km[i] / AU, cpp[i], 2e-12, &input));
        }
        mx[1] = mx[1].max(d[1]);
    }
    eprintln!(
        "body: max position {:.3e} AU, velocity {:.3e} AU/day",
        mx[0], mx[1]
    );
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn stellar_motion_matches_taiyin() {
    let lite = StarCatalog::load_tsc1(catalog_path()).unwrap();
    let manual = StarCatalog::load_tsf1(MANUAL).unwrap();
    let mut eph = source();
    let mut mx = [0.0_f64; 4];
    for (key, cat) in [("Spica", &lite), ("Barnard", &manual), ("DIR", &manual)] {
        let star = cat.find(key).unwrap().astrometry;
        for (day, frac, frame, frame_id) in [
            (2460409, 0.27, ApparentFrame::Icrf, 0),
            (2390000, 0.31, ApparentFrame::TrueEclipticOfDate, 2),
        ] {
            for (mode, flags) in OPTICS {
                let input = format!("S {day} {frac} {key} {frame_id} {flags} 0 0\n");
                let cpp = &reference(&input)[0];
                let r = eph
                    .star_apparent_state_tt(
                        star,
                        jd(day, frac),
                        frame,
                        StarMotionOptions {
                            mode,
                            deflection_model: DeflectionModel::Erfa,
                        },
                    )
                    .unwrap();
                let scale = cpp[..3].iter().map(|x| x.abs()).fold(0., f64::max);
                let err = vector_diff(r, cpp, scale * 8e-14, scale * 2e-11, &input);
                mx[0] = mx[0].max(err[0] / scale);
                mx[1] = mx[1].max(err[1] / scale);
            }
        }
        for (fraction, refraction) in [(0.23, false), (0.72, true)] {
            let ut1 = jd(2460409, fraction);
            let site =
                GeodeticObserver::wgs84((-96.8_f64).to_radians(), 32.8_f64.to_radians(), 180.0);
            let tt = eph.ut1_to_tt(ut1).unwrap();
            let input = format!(
                "O 2460409 {fraction} {key} -96.8 32.8 180 0 {}\n",
                u8::from(refraction)
            );
            let cpp = &reference(&input)[0];
            let r = eph
                .star_topocentric_state_at(
                    star,
                    ut1,
                    tt,
                    site,
                    ApparentFrame::TrueEquatorOfDate,
                    StarMotionOptions::default(),
                )
                .unwrap();
            let scale = cpp[..3].iter().map(|x| x.abs()).fold(0., f64::max);
            let err = vector_diff(r, cpp, scale * 8e-14, scale * 2e-11, &input);
            mx[0] = mx[0].max(err[0] / scale);
            mx[1] = mx[1].max(err[1] / scale);
            let r = eph
                .star_observed_motion_ut1(
                    star,
                    ut1,
                    site,
                    StarMotionOptions::default(),
                    if refraction {
                        Refraction::Bennett {
                            pressure_hpa: 1010.,
                            temperature_c: 12.,
                        }
                    } else {
                        Refraction::None
                    },
                )
                .unwrap();
            for (i, value) in [
                r.horizontal.azimuth_rad.unwrap(),
                r.horizontal.altitude_rad,
                r.rates.azimuth_rad_per_day.unwrap(),
                r.rates.altitude_rad_per_day.unwrap(),
                r.refracted_horizontal.altitude_rad,
                r.refracted_rates.altitude_rad_per_day.unwrap(),
            ]
            .into_iter()
            .enumerate()
            {
                let is_rate = matches!(i, 2 | 3 | 5);
                let bucket = if is_rate { 3 } else { 2 };
                mx[bucket] = mx[bucket].max(diff(
                    value,
                    cpp[6 + i],
                    if is_rate { 2e-8 } else { 3e-11 },
                    &format!("{input} horizon field {i}"),
                ));
            }
        }
    }
    eprintln!(
        "stellar: position and rate per range {:?}; horizontal max {:.3e} rad, {:.3e} rad/day",
        &mx[..2],
        mx[2],
        mx[3]
    );
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn advanced_sidereal_fields_match_taiyin() {
    let mut eph = source();
    let mut mx = [0.0_f64; 3];
    let anchor = jd(2435553, 0.735);
    let user = Ayanamsha::ReferenceEpoch {
        reference_tt: jd(2451545, 0.),
        mean_offset_rad: 0.4,
    };
    let ecl_date = Ayanamsha::ProjectedReferenceEpoch {
        reference_tt: jd(2451545, 0.),
        mean_offset_rad: 0.4,
        projection: SiderealProjection::EclipticOfDate,
    };
    let planes = [
        SiderealPlane::FromAyanamsha,
        SiderealPlane::J2000Ecliptic,
        SiderealPlane::ReferenceEcliptic(SiderealEpoch::Ut1(anchor)),
        SiderealPlane::SolarSystemPlane(SiderealEpoch::Tt(anchor)),
        SiderealPlane::FromAyanamsha,
    ];
    let policies = [
        SiderealPrecessionPolicy::Compensated,
        SiderealPrecessionPolicy::RawReferenceOffset,
        SiderealPrecessionPolicy::ReferencePrecession,
    ];
    let axes_variants = [
        SiderealAxes::Zodiac,
        SiderealAxes::TrueEquator,
        SiderealAxes::MeanEquator,
    ];
    let t = jd(2460409, 0.27);
    for (op, body, a, id, plane, policy, axes, idx) in [
        ('Z', 301, Ayanamsha::Lahiri, 1, 0, 0, 0, 0),
        ('Z', 1, Ayanamsha::Lahiri, 1, 0, 1, 0, 1),
        ('z', 301, Ayanamsha::Lahiri, 1, 0, 2, 0, 2),
        ('Z', 4, Ayanamsha::FaganBradley, 0, 1, 2, 0, 0),
        ('z', 301, user, -1, 2, 0, 0, 5),
        ('Z', 4, Ayanamsha::Raman, 3, 3, 0, 0, 0),
        ('Z', 301, ecl_date, -1, 4, 0, 0, 0),
        ('Z', 301, Ayanamsha::TrueChitra, 27, 0, 0, 0, 4),
        ('Z', 301, Ayanamsha::TrueChitra, 27, 1, 0, 0, 0),
        ('Z', 301, Ayanamsha::Lahiri, 1, 1, 2, 1, 0),
        ('z', 301, Ayanamsha::Lahiri, 1, 2, 2, 2, 1),
    ] {
        let definition = SiderealDefinition {
            ayanamsha: a,
            plane: planes[plane],
            precession: policies[policy],
        };
        let (mode, flags) = OPTICS[idx];
        let input = format!(
            "{op} 2460409 0.27 {body} {id} {plane} {policy} {axes} {} {flags}\n",
            u8::from(plane == 2)
        );
        let cpp = reference(&input);
        let opts = PositionOptions {
            mode,
            ..PositionOptions::default()
        };
        let r = if op == 'Z' {
            eph.sidereal_coordinates_tt(body, t, definition, axes_variants[axes], opts)
        } else {
            eph.sidereal_coordinates_ut1(body, t, definition, axes_variants[axes], opts)
        }
        .unwrap();
        let frame_id = match r.frame {
            SiderealFrame::MeanEclipticOfDate => 0,
            SiderealFrame::MeanEquatorOfDate => 1,
            SiderealFrame::TrueEquatorOfDate => 2,
            SiderealFrame::ReferenceEcliptic => 3,
            SiderealFrame::SolarSystemPlane => 4,
            SiderealFrame::J2000Ecliptic => 5,
        };
        assert_eq!(frame_id, cpp[0][0] as i32);
        let d = vector_diff(r.state, &cpp[0][1..], 3e-12, 4e-11, &input);
        mx[0] = mx[0].max(d[0]);
        mx[1] = mx[1].max(d[1]);
        let s = r.spherical().unwrap();
        let components = [
            s.longitude_rad,
            s.latitude_rad,
            s.distance_km / AU,
            s.longitude_rad_per_day,
            s.latitude_rad_per_day,
            s.distance_km_per_s * DAY / AU,
        ];
        for (i, a) in components.into_iter().enumerate() {
            let mut local = a - cpp[1][i + 1];
            if i == 0 {
                local = wrap(local, std::f64::consts::TAU);
            }
            diff(local, 0., 5e-10, &format!("{input} spherical field {i}"));
            if i < 2 {
                mx[2] = mx[2].max(local.abs());
            }
        }
        assert_eq!(
            eph.precession_model(),
            rust_eph::PrecessionModel::Vondrak2011
        );
    }
    for (plane, policy) in [(0, 1), (0, 2), (1, 2), (2, 0), (3, 0)] {
        let input = format!(
            "H 2460409 0.27 301 1 {plane} {policy} 0 {} 0\n",
            u8::from(plane == 2)
        );
        let cpp = &reference(&input)[0];
        let chart = eph
            .sidereal_houses_ut1_with_definition(
                t,
                105.8_f64.to_radians(),
                23.6_f64.to_radians(),
                HouseSystem::Placidus,
                SiderealDefinition {
                    ayanamsha: Ayanamsha::Lahiri,
                    plane: planes[plane],
                    precession: policies[policy],
                },
            )
            .unwrap();
        for (i, (a, b)) in [
            chart.ascendant_rad,
            chart.midheaven_rad,
            chart.vertex_rad,
            chart.east_point_rad,
        ]
        .into_iter()
        .chain(chart.cusps_rad)
        .zip(cpp)
        .enumerate()
        {
            let gap = wrap(a - b, std::f64::consts::TAU);
            mx[2] = mx[2].max(diff(gap, 0., 2e-10, &format!("{input} house field {i}")));
        }
    }
    eprintln!(
        "sidereal: position {:.3e} AU, velocity {:.3e} AU/day, max angle {:.3e} rad",
        mx[0], mx[1], mx[2]
    );
}

fn open_layers(p: &SolarEclipseMapProduct) -> [(usize, &[SolarEclipsePathPoint]); 21] {
    let path = &p.map.path;
    let partial = &p.partial_contacts;
    let h = &path.penumbral_horizon;
    let half = &p.half_magnitude;
    [
        (0, &partial.begin_a),
        (1, &partial.begin_b),
        (2, &partial.end_a),
        (3, &partial.end_b),
        (4, &h.sunrise_a),
        (5, &h.sunrise_b),
        (6, &h.sunset_a),
        (7, &h.sunset_b),
        (8, &path.center_line),
        (9, &path.penumbral_north_limit),
        (10, &path.penumbral_south_limit),
        (11, &path.north_limit),
        (12, &path.south_limit),
        (13, &half.north_limit),
        (14, &half.south_limit),
        (18, &p.core_begin_horizon),
        (19, &p.core_end_horizon),
        (20, &half.horizon.sunrise_a),
        (21, &half.horizon.sunrise_b),
        (22, &half.horizon.sunset_a),
        (23, &half.horizon.sunset_b),
    ]
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn full_map_raw_layers_and_polygons_match_taiyin() {
    let mut eph = source();
    let (mut points, mut vertices, mut max_t, mut max_p) = (0, 0, 0.0_f64, 0.0_f64);
    let mut cases = vec![
        (2460409, 0.262, SolarEclipseKind::Total, None),
        (2460232, 0.247, SolarEclipseKind::Annular, None),
        (2460054, 0.678, SolarEclipseKind::Hybrid, None),
        (2460763, 0.95, SolarEclipseKind::Partial, None),
    ];
    let limb_path = std::env::var_os("TLL1_PATH").map(PathBuf::from);
    if let Some(path) = &limb_path {
        cases.push((
            2460054,
            0.678,
            SolarEclipseKind::Hybrid,
            Some(path.as_path()),
        ));
    }
    for (day, frac, kind, profile) in cases {
        let t = jd(day, frac);
        let limb = profile.map(|p| rust_eph::LunarLimbModel::load_tll1(p).unwrap());
        let options = limb
            .as_ref()
            .map_or_else(EclipseModels::default, EclipseModels::with_limb);
        let samples = 128;
        let p = eph
            .solar_eclipse_map_product_tt(t, samples, options)
            .unwrap()
            .unwrap();
        assert_eq!(p.map.path.kind, kind);
        assert_eq!(
            p.map,
            eph.solar_eclipse_map_tt_with_models(t, samples, options)
                .unwrap()
                .unwrap()
        );
        assert_eq!(
            p.partial_contacts,
            eph.solar_eclipse_partial_contacts_tt(t, samples, options)
                .unwrap()
                .unwrap()
        );
        let cpp = reference_with_limb(&format!("M {day} {frac} {samples}\n"), profile);
        let n = cpp[0][0] as usize;
        assert_eq!(
            open_layers(&p).iter().map(|(_, a)| a.len()).sum::<usize>(),
            n
        );
        // The existing 1 ms C1 bracket can shift 2023 annular central points.
        let limits = |core| {
            if core && kind == SolarEclipseKind::Annular {
                (1e-3, 5e-4)
            } else {
                (2e-5, 8e-7)
            }
        };
        for (k, layer) in open_layers(&p) {
            let (time_tol, degree_tol) = limits(matches!(k, 8 | 11 | 12 | 18 | 19));
            let ref_layer: Vec<_> = cpp[1..=n].iter().filter(|v| v[0] == k as f64).collect();
            assert_eq!(layer.len(), ref_layer.len(), "{day} layer {k}");
            for (a, b) in layer.iter().zip(ref_layer) {
                let label = format!("{day} layer {k}");
                max_t = max_t.max(diff(a.jd_tt.seconds_since(t), b[1], time_tol, &label));
                max_p = max_p
                    .max(diff(a.latitude_deg, b[2], degree_tol, &label))
                    .max(diff(
                        wrap(a.longitude_deg - b[3], 360.),
                        0.,
                        degree_tol,
                        &label,
                    ));
                points += 1;
            }
        }
        let counts = &cpp[n + 1];
        let mut expected = cpp[n + 2..].iter();
        for (i, ring) in [&p.map.core, &p.map.penumbral, &p.map.half_magnitude]
            .into_iter()
            .enumerate()
        {
            let (time_tol, degree_tol) = limits(i == 0);
            if let Some(ring) = ring {
                assert_eq!(ring.vertices.len(), counts[i] as usize);
                for q in &ring.vertices {
                    let b = expected.next().unwrap();
                    assert_eq!(q.is_closing_vertex, b[5] == 2.);
                    let label = format!("{day} ring {i}");
                    max_t = max_t.max(diff(q.point.jd_tt.seconds_since(t), b[1], time_tol, &label));
                    max_p = max_p
                        .max(diff(q.point.latitude_deg, b[2], degree_tol, &label))
                        .max(diff(
                            wrap(q.point.longitude_deg - b[3], 360.),
                            0.,
                            degree_tol,
                            &label,
                        ));
                    diff(
                        wrap(q.unwrapped_longitude_deg - b[4], 360.),
                        0.,
                        degree_tol,
                        &label,
                    );
                    vertices += 1;
                }
            } else {
                assert_eq!(counts[i], 0.);
            }
        }
        assert!(expected.next().is_none());
    }
    eprintln!("map: {points} raw points and {vertices} ring vertices, max {max_t:.3e} s and {max_p:.3e} deg including the existing C1 bracket");
}
