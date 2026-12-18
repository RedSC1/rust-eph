use super::*;
use rust_eph::{load_with_options, FileType, LoadOptions, StarTarget};

#[test]
fn geometric_batch_and_parallax_work_without_a_solar_source() {
    let id = "synthetic-position-batch";
    let t = jd(2451545, 0.0);
    let interval = (t.add_seconds(-60.0).unwrap(), t.add_seconds(60.0).unwrap());
    rust_eph::register_orbit(id, 399, 0, interval, |_| Ok([0.0; 3]), |_| Ok([0.0; 3])).unwrap();
    rust_eph::register_orbit(
        id,
        301,
        399,
        interval,
        |_| Ok([400_000.0, 0.0, 0.0]),
        |_| Ok([0.0, 1.0, 0.0]),
    )
    .unwrap();
    let mut eph = Ephemeris::from_source(id).unwrap();
    let p = eph.lunar_horizontal_parallax_tt(t).unwrap();
    assert_eq!(p, (6378.137_f64 / 400_000.0).asin());
    let targets = [301, 999_999, 301];
    let opts = PositionOptions {
        mode: PositionMode::Geometric,
        ..Default::default()
    };
    let states = eph
        .states_tt_with_position_options(&targets, t, ApparentFrame::Icrf, opts)
        .unwrap();
    assert!(matches!(
        states[1],
        Err(rust_eph::Error::MissingTarget(999_999))
    ));
    let expected = State {
        position_km: [400_000.0, 0.0, 0.0],
        velocity_km_s: [0.0, 1.0, 0.0],
    };
    assert_eq!(*states[0].as_ref().unwrap(), expected);
    assert_eq!(*states[2].as_ref().unwrap(), expected);
    assert!(eph.positions_tt_with_options(
        &[301],
        t,
        ApparentFrame::Icrf,
        PositionOptions::default()
    )[0]
    .is_err());
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn horizontal_parallax_matches_taiyin() {
    let mut eph = source();
    let mut worst: f64 = 0.0;
    let mut retarded_offset: f64 = 0.0;
    for (op, day, fraction) in [
        ('P', 2390000, 0.31),
        ('p', 2460409, 0.27),
        ('P', 2460418, 0.721),
        ('p', 2460456, 0.49),
    ] {
        let t = jd(day, fraction);
        let tt = if op == 'P' {
            t
        } else {
            eph.ut1_to_tt(t).unwrap()
        };
        let parallax = if op == 'P' {
            eph.lunar_horizontal_parallax_tt(t)
        } else {
            eph.lunar_horizontal_parallax_ut1(t)
        }
        .unwrap();
        let cpp = reference(&format!("{op} {day} {fraction} 301\n"))[0][0];
        worst = worst.max(diff(parallax, cpp, 5e-14, "lunar parallax"));
        let observed = eph.apparent_tt(301, tt).unwrap();
        retarded_offset =
            retarded_offset.max((parallax - (6378.137 / observed.distance_km).asin()).abs());
        let moon = eph.phenomena_tt(301, tt, 1737.4).unwrap();
        assert_eq!(moon.horizontal_parallax_rad, Some(parallax));
        let sun = eph.phenomena_tt(10, tt, 695700.0).unwrap();
        assert_eq!(sun.horizontal_parallax_rad, None);
    }
    assert!(
        retarded_offset > 1e-10,
        "fixtures must distinguish geometric from apparent range"
    );
    assert!(reference("P 2460409 0.27 10\n")[0][0].is_nan());
    // Parallax alone does not require a solar state, unlike apparent phenomena.
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let mut no_sun = Ephemeris::load_opm2_parts(
        [dir.join("emb.opm2"), dir.join("moon.opm2")],
        JplRelease::De441,
    )
    .unwrap();
    assert!(no_sun
        .lunar_horizontal_parallax_tt(jd(2460409, 0.27))
        .is_ok());
    eprintln!("lunar parallax max Δ {worst:.3e} rad; apparent-range substitution would differ by up to {retarded_offset:.3e} rad");
}

fn assert_first_error(rows: &[Vec<f64>]) {
    let first = rows[1..]
        .iter()
        .map(|row| row[0])
        .find(|&st| st != 0.0)
        .unwrap_or(0.0);
    assert_eq!(rows[0], [first]);
}

#[test]
#[ignore = "requires DE441 OPM2"]
fn shared_reception_matches_individual_positions_and_states() {
    let mut batch = source();
    let mut singles = source();
    let targets = [10, 301, 999999, 1, 301, 4, 10];
    for t in [jd(2415021, 0.0), jd(2451545, 0.0), jd(2460409, 0.27)] {
        for frame in [ApparentFrame::Icrf, ApparentFrame::TrueEclipticOfDate] {
            for mode in [
                PositionMode::Geometric,
                PositionMode::Astrometric,
                PositionMode::default(),
            ] {
                let options = PositionOptions {
                    mode,
                    ..Default::default()
                };
                let positions = batch.positions_tt_with_options(&targets, t, frame, options);
                let states = batch
                    .states_tt_with_position_options(&targets, t, frame, options)
                    .unwrap();
                for ((target, p), s) in targets.into_iter().zip(positions).zip(states) {
                    let expected_p = singles.position_tt_with_options(target, t, frame, options);
                    let expected_s =
                        singles.state_tt_with_position_options(target, t, frame, options);
                    assert_eq!(p.is_err(), expected_p.is_err());
                    assert_eq!(s.is_err(), expected_s.is_err());
                    if let (Ok(p), Ok(expected)) = (p, expected_p) {
                        assert_eq!(p, expected);
                    }
                    if let (Ok(s), Ok(expected)) = (s, expected_s) {
                        assert_eq!(s, expected);
                    }
                }
            }
        }
    }
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn same_epoch_batches_match_taiyin_and_keep_failed_rows() {
    let mut eph = source();
    let t = jd(2460409, 0.27);
    let tdb = jd(2460409, 0.272);
    let frame = ApparentFrame::TrueEclipticOfDate;
    let targets = [10, 301, 999_999, 1, 301, 4];
    let mut body_max = [0.0_f64; 2];
    for (op, mode, flags) in [
        ('N', OPTICS[0].0, OPTICS[0].1),
        ('n', PositionMode::Astrometric, 1 << 7),
        ('D', PositionMode::Geometric, 1 << 4),
    ] {
        let options = PositionOptions {
            mode,
            ..Default::default()
        };
        let explicit = if op == 'D' { "2460409 0.272 " } else { "" };
        let input = |speed| {
            format!(
                "{op} 2460409 0.27 2 {} 6 {explicit}10 301 999999 1 301 4\n",
                flags | speed
            )
        };
        let cpp_states = reference(&input(1));
        let cpp_positions = reference(&input(0));
        assert_first_error(&cpp_states);
        assert_first_error(&cpp_positions);
        let states = match op {
            'N' => eph.states_tt_with_position_options(&targets, t, frame, options),
            'n' => eph.states_ut1_with_position_options(&targets, t, frame, options),
            _ => eph.states_tdb_with_position_options(&targets, tdb, t, frame, options),
        }
        .unwrap();
        let positions = match op {
            'N' => eph.positions_tt_with_options(&targets, t, frame, options),
            'n' => eph
                .positions_ut1_with_options(&targets, t, frame, options)
                .unwrap(),
            _ => eph.positions_tdb_with_options(&targets, tdb, t, frame, options),
        };
        assert_eq!(
            [
                states.len(),
                positions.len(),
                cpp_states.len() - 1,
                cpp_positions.len() - 1
            ],
            [targets.len(); 4]
        );
        for (i, (state, position)) in states.into_iter().zip(positions).enumerate() {
            let (s, p) = (&cpp_states[i + 1], &cpp_positions[i + 1]);
            assert_eq!(state.is_err(), s[0] != 0.0);
            assert_eq!(position.is_err(), p[0] != 0.0);
            assert_eq!(state.is_err(), i == 2);
            if let (Ok(state), Ok(position)) = (state, position) {
                let maxima = vector_diff(state, &s[1..], 3e-12, 4e-11, "body batch state");
                for k in 0..2 {
                    body_max[k] = body_max[k].max(maxima[k]);
                }
                for k in 0..3 {
                    body_max[0] = body_max[0].max(diff(
                        position.position_km[k] / AU,
                        p[k + 1],
                        3e-12,
                        "body batch position",
                    ));
                }
            }
        }
    }
    assert!(eph
        .states_tt_with_position_options(&[], t, frame, PositionOptions::default())
        .unwrap()
        .is_empty());

    let id = "position-map-same-epoch-fixture";
    let mounts = LoadOptions { id: Some(id) };
    let dir = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    for name in ["sun", "emb", "moon"] {
        load_with_options(dir.join(format!("{name}.opm2")), FileType::Opm2, mounts).unwrap();
    }
    load_with_options(catalog_path(), FileType::Tsc1, mounts).unwrap();
    let mut stellar = Ephemeris::from_source(id).unwrap();
    let manual = StarCatalog::load_tsf1(MANUAL).unwrap();
    let stars = [
        StarTarget::Name("Spica"),
        StarTarget::Name("Missing-not-a-star"),
        StarTarget::Astrometry(manual.find("Barnard").unwrap().astrometry),
        StarTarget::Name("Spica"),
        StarTarget::Astrometry(manual.find("DIR").unwrap().astrometry),
    ];
    let mut star_max = [0.0_f64; 2];
    for op in ['K', 'k', 'J'] {
        let options = StarMotionOptions::default();
        let explicit = if op == 'J' { "2460409 0.272 " } else { "" };
        let input = |speed| {
            format!("{op} 2460409 0.27 2 {speed} 5 {explicit}Spica Missing-not-a-star Barnard Spica DIR\n")
        };
        let cpp_states = reference(&input(1));
        let cpp_positions = reference(&input(0));
        assert_first_error(&cpp_states);
        assert_first_error(&cpp_positions);
        let states = match op {
            'K' => stellar.star_apparent_states_tt(&stars, t, frame, options),
            'k' => stellar.star_apparent_states_ut1(&stars, t, frame, options),
            _ => stellar.star_apparent_states_tdb(&stars, tdb, t, frame, options),
        }
        .unwrap();
        let positions = match op {
            'K' => stellar.star_apparent_positions_tt(&stars, t, frame),
            'k' => stellar
                .star_apparent_positions_ut1(&stars, t, frame)
                .unwrap(),
            _ => stellar.star_apparent_positions_tdb(&stars, tdb, t, frame),
        };
        assert_eq!(
            [
                states.len(),
                positions.len(),
                cpp_states.len() - 1,
                cpp_positions.len() - 1
            ],
            [stars.len(); 4]
        );
        for (i, (state, position)) in states.into_iter().zip(positions).enumerate() {
            let (s, p) = (&cpp_states[i + 1], &cpp_positions[i + 1]);
            assert_eq!(state.is_err(), s[0] != 0.0);
            assert_eq!(position.is_err(), p[0] != 0.0);
            assert_eq!(state.is_err(), i == 1);
            if let (Ok(state), Ok(position)) = (state, position) {
                let scale = s[1..4].iter().map(|v| v.abs()).fold(0., f64::max);
                let maxima = vector_diff(
                    state,
                    &s[1..],
                    scale * 8e-14,
                    scale * 2e-11,
                    "star batch state",
                );
                for k in 0..2 {
                    star_max[k] = star_max[k].max(maxima[k] / scale);
                }
                for k in 0..3 {
                    star_max[0] = star_max[0].max(
                        diff(
                            position.position_km[k] / AU,
                            p[k + 1],
                            scale * 8e-14,
                            "star batch position",
                        ) / scale,
                    );
                }
            }
        }
    }
    eprintln!(
        "body batch max {:?} AU and AU/day; stellar batch normalized maxima {:?}",
        body_max, star_max
    );
}

#[test]
#[ignore = "requires DE441 OPM2, TSC1 and the C++ oracle"]
fn advanced_house_rates_match_taiyin_including_whole_sign_jumps() {
    let mut eph = source();
    let t = jd(2460409, 0.27);
    let epoch = jd(2435553, 0.735);
    let planes = [
        SiderealPlane::FromAyanamsha,
        SiderealPlane::J2000Ecliptic,
        SiderealPlane::ReferenceEcliptic(SiderealEpoch::Ut1(epoch)),
        SiderealPlane::SolarSystemPlane(SiderealEpoch::Tt(epoch)),
    ];
    let policies = [
        SiderealPrecessionPolicy::Compensated,
        SiderealPrecessionPolicy::RawReferenceOffset,
        SiderealPrecessionPolicy::ReferencePrecession,
    ];
    let mut worst: f64 = 0.0;
    for (op, id, ayanamsha, plane, policy, sys, system) in [
        ('R', 1, Ayanamsha::Lahiri, 0, 1, 3, HouseSystem::Placidus),
        ('r', 1, Ayanamsha::Lahiri, 0, 2, 3, HouseSystem::Placidus),
        ('R', 1, Ayanamsha::Lahiri, 1, 2, 0, HouseSystem::WholeSign),
        ('r', 1, Ayanamsha::Lahiri, 2, 0, 3, HouseSystem::Placidus),
        ('R', 3, Ayanamsha::Raman, 3, 1, 0, HouseSystem::WholeSign),
        (
            'r',
            27,
            Ayanamsha::TrueChitra,
            1,
            0,
            3,
            HouseSystem::Placidus,
        ),
    ] {
        let definition = SiderealDefinition {
            ayanamsha,
            plane: planes[plane],
            precession: policies[policy],
        };
        let query = if op == 'R' {
            Ephemeris::sidereal_houses_tt_with_definition_and_rates
        } else {
            Ephemeris::sidereal_houses_ut1_with_definition_and_rates
        };
        let input = format!(
            "{op} 2460409 0.27 301 {id} {plane} {policy} 0 {} 0 {sys} 105.8 23.6\n",
            u8::from(plane == 2)
        );
        let cpp = reference(&input);
        let (_, rates) = query(
            &mut eph,
            t,
            105.8_f64.to_radians(),
            23.6_f64.to_radians(),
            system,
            definition,
        )
        .unwrap();
        assert_eq!(cpp[1][0], 0.0);
        let r = rates.unwrap();
        let axes = [
            r.armc_rad_per_day,
            r.ascendant_rad_per_day,
            r.midheaven_rad_per_day,
            r.vertex_rad_per_day,
            r.east_point_rad_per_day,
        ];
        for (a, &b) in axes
            .into_iter()
            .chain(r.cusps_rad_per_day)
            .zip(&cpp[1][1..])
        {
            worst = worst.max(diff(a, b, 7e-9, &input));
        }
    }
    for plane in [0, 1] {
        let definition = SiderealDefinition {
            plane: planes[plane],
            ..SiderealDefinition::new(Ayanamsha::Lahiri)
        };
        let mut sector = |lon: f64| {
            let chart = eph
                .sidereal_houses_ut1_with_definition(
                    t,
                    lon.to_radians(),
                    0.,
                    HouseSystem::WholeSign,
                    definition,
                )
                .unwrap();
            // The chart's auxiliary chart is the one whose cusps snap in fixed planes.
            (
                chart
                    .geometry
                    .houses(HouseSystem::WholeSign)
                    .unwrap()
                    .cusps_rad[0],
                chart.cusps_rad[0],
            )
        };
        let at = |s: (f64, f64)| if plane == 0 { s.1 } else { s.0 };
        let mut a = 0.;
        let mut b = 50.;
        let before = at(sector(a));
        assert_ne!(before, at(sector(b)));
        for _ in 0..39 {
            let mid = 0.5 * (a + b);
            if at(sector(mid)) == before {
                a = mid;
            } else {
                b = mid;
            }
        }
        let lon = 0.5 * (a + b);
        assert!(eph
            .sidereal_houses_ut1_with_definition_and_rates(
                t,
                lon.to_radians(),
                0.,
                HouseSystem::WholeSign,
                definition
            )
            .unwrap()
            .1
            .is_none());
        let cpp = reference(&format!(
            "r 2460409 0.27 301 1 {plane} 0 0 0 0 0 {lon:.16} 0\n"
        ));
        assert_ne!((cpp[1][0] as u32) & 4, 0);
        assert!(cpp[1][1..].iter().all(|r| r.is_nan()));
    }
    eprintln!("advanced cusp and axis rate max Δ {worst:.3e} rad/day; Whole Sign jump suppressed in both frames");
}
