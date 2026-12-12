use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    iau2009_moon_j2000_to_mean_earth_matrix, lunar_limb_view_body_fixed, lunar_limb_view_j2000,
    Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate, LunarEclipseKind, LunarLimbModel,
    LunarLimbView, Refraction,
};

fn fixture() -> Vec<u8> {
    let mut b = vec![0; 192 + 2 * 2 * 4 * 2];
    b[0..4].copy_from_slice(b"TLL1");
    for (i, x) in [(4, 1_u16), (6, 192)] {
        b[i..i + 2].copy_from_slice(&x.to_le_bytes());
    }
    for (i, x) in [(8, 3_u32), (12, 2), (16, 2), (20, 4)] {
        b[i..i + 4].copy_from_slice(&x.to_le_bytes());
    }
    for (i, x) in [(32, 192_u64), (40, 32)] {
        b[i..i + 8].copy_from_slice(&x.to_le_bytes());
    }
    for (i, x) in [
        (48, -1.0_f64),
        (56, 2.0),
        (64, -1.0),
        (72, 2.0),
        (80, 15.0),
        (88, 90.0),
        (96, 1_737_400.0),
        (104, 384_400_000.0),
        (112, 0.5),
    ] {
        b[i..i + 8].copy_from_slice(&x.to_le_bytes());
    }
    for y in 0..2 {
        for x in 0..2 {
            for p in 0..4 {
                let i = 192 + ((y * 2 + x) * 4 + p) * 2;
                let offset = (100 * y + 20 * x + 2 * p) as i16 - 20;
                b[i..i + 2].copy_from_slice(&offset.to_le_bytes());
            }
        }
    }
    b
}

#[test]
fn tll1_grid_validates_and_interpolates_including_angle_wrap() {
    let model = LunarLimbModel::from_tll1_bytes(fixture()).unwrap();
    let view = |lon, lat, pa| LunarLimbView {
        libration_longitude_deg: lon,
        libration_latitude_deg: lat,
        position_angle_deg: pa,
    };
    assert_eq!(model.offset_m(view(-1.0, -1.0, 15.0)).unwrap(), -10.0);
    assert_eq!(model.offset_m(view(1.0, 1.0, 285.0)).unwrap(), 53.0);
    // Halfway in all three axes; angle interpolates from last sample to first.
    for angle in [-30.0, 330.0, 690.0] {
        assert_eq!(model.offset_m(view(0.0, 0.0, angle)).unwrap(), 21.5);
        assert_eq!(model.radius_m(view(0.0, 0.0, angle)).unwrap(), 1_737_421.5);
    }
    assert_eq!(
        model.offset_m(view(-1.0 - 1e-12, -1.0, 15.0)).unwrap(),
        -10.0
    );
    assert!(matches!(
        model.offset_m(view(1.1, 0.0, 45.0)),
        Err(Error::LunarLimbOutOfCoverage)
    ));
    assert!(matches!(
        model.offset_m(view(0.0, 0.0, f64::NAN)),
        Err(Error::InvalidLunarLimbView)
    ));

    for (i, byte) in [(0, 0), (4, 2), (8, 1), (32, 191), (40, 31), (91, 1)] {
        let mut invalid = fixture();
        invalid[i] = byte;
        assert!(matches!(
            LunarLimbModel::from_tll1_bytes(invalid),
            Err(Error::InvalidTll1(_))
        ));
    }
    let mut invalid = fixture();
    invalid[12..24].fill(0xff);
    assert!(matches!(
        LunarLimbModel::from_tll1_bytes(invalid),
        Err(Error::InvalidTll1(_))
    ));
    let mut truncated = fixture();
    truncated.pop();
    assert!(matches!(
        LunarLimbModel::from_tll1_bytes(truncated),
        Err(Error::InvalidTll1(_))
    ));
}

#[test]
fn position_angle_increases_toward_lunar_east() {
    let toward_observer = [2.0, 0.0, 0.0];
    for (direction, expected) in [
        ([0.0, 0.0, 1.0], 0.0),
        ([0.0, 1.0, 0.0], 90.0),
        ([0.0, 0.0, -1.0], 180.0),
        ([0.0, -1.0, 0.0], 270.0),
    ] {
        let view = lunar_limb_view_body_fixed(toward_observer, direction).unwrap();
        assert_eq!(view.libration_longitude_deg, 0.0);
        assert_eq!(view.libration_latitude_deg, 0.0);
        assert_eq!(view.position_angle_deg, expected);
    }
    for (observer, ray) in [
        ([0.0; 3], [0.0, 1.0, 0.0]),
        (toward_observer, toward_observer),
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ] {
        assert!(matches!(
            lunar_limb_view_body_fixed(observer, ray),
            Err(Error::InvalidLunarLimbView)
        ));
    }
}

#[test]
#[ignore = "requires DE441 OPM2, the Kaguya TLL1 grid and the Taiyin global eclipse oracle"]
fn tll1_orientation_and_global_lunar_contacts_match_taiyin() {
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARD").unwrap());
    let limb_path = std::env::var_os("TLL1_PATH").unwrap();
    let tll1 = LunarLimbModel::load_tll1(&limb_path).unwrap();
    let paths = ["sun", "emb", "moon"].map(|n| root.join(format!("{n}.opm2")));
    let mut eph = Ephemeris::load_opm2_parts(paths, JplRelease::De441).unwrap();
    let date = |jd| JulianDate::from_jd(jd).unwrap();
    let geometry = [
        (1_200_000, 0.7, -0.1),
        (2_451_545, 0.0, 359.9),
        (2_460_926, 0.25, 360.1),
        (3_200_000, 0.75, 95.13),
    ];
    let mut input = String::new();
    for (a, af, pa) in geometry {
        writeln!(input, "G {a} {af:.17e} 0 {pa:.17e}").unwrap();
    }
    let circular = eph
        .search_lunar_eclipses_tt(date(2_451_544.5), date(2_462_502.5))
        .unwrap();
    let control = eph
        .solve_lunar_eclipse_at_tt(date(2_460_926.25))
        .unwrap()
        .unwrap();
    let mut queries = Vec::new();
    for event in circular {
        let tt = event.maximum;
        let ut1 = eph.tt_to_ut1(tt).unwrap();
        queries.extend([('S', tt, Some(event)), ('V', ut1, None)]);
    }
    // A normal full Moon still returns None; merely supplying TLL1 does not make an eclipse.
    queries.extend([
        ('S', date(2_460_423.5), None),
        ('V', date(2_460_423.5), None),
    ]);
    for &(mode, start, _) in &queries {
        let (a, af) = start.parts();
        writeln!(input, "{mode} {a} {af:.17e} 0 0").unwrap();
    }
    let mut process = Command::new(std::env::var_os("LUNA_ECLIPSE_ORACLE").unwrap())
        .arg(root)
        .arg("--lunar-opm2-tll1")
        .arg(limb_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = process.stdin.take().unwrap();
    let write = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = process.wait_with_output().unwrap();
    write.join().unwrap().unwrap();
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    let mut lines = text.lines();
    let parse = |line: &str| {
        line.split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };

    let mut max_matrix_error = 0.0_f64;
    let mut max_angle_error = 0.0_f64;
    let mut max_grid_error = 0.0_f64;
    for (day, fraction, pa) in geometry {
        let expected = parse(lines.next().unwrap());
        let tdb = JulianDate::from_parts(day, fraction).unwrap();
        let matrix = iau2009_moon_j2000_to_mean_earth_matrix(tdb);
        for (x, r) in matrix.into_iter().flatten().zip(&expected[0..9]) {
            max_matrix_error = max_matrix_error.max((x - r).abs());
        }
        let view = lunar_limb_view_j2000(tdb, [1.0, 0.1, -0.08], [0.02, -0.6, 1.0]).unwrap();
        for (x, r) in [
            view.libration_longitude_deg,
            view.libration_latitude_deg,
            view.position_angle_deg,
        ]
        .into_iter()
        .zip(&expected[9..12])
        {
            max_angle_error = max_angle_error.max((x - r).abs());
        }
        let offset = tll1
            .offset_m(LunarLimbView {
                libration_longitude_deg: -1.37,
                libration_latitude_deg: 3.51,
                position_angle_deg: pa,
            })
            .unwrap();
        max_grid_error = max_grid_error.max((offset - expected[12]).abs());
    }
    assert!(max_matrix_error < 3e-14 && max_angle_error < 3e-12 && max_grid_error < 1e-10);

    let mut counts = [0; 3];
    let mut max_peak_delta = 0.0_f64;
    let mut max_contact_delta = 0.0_f64;
    let mut max_correction = 0.0_f64;
    let mut rejected = Vec::new();
    for (mode, start, uncorrected) in queries {
        let header = lines.next().unwrap();
        let event = if mode == 'S' {
            eph.solve_lunar_eclipse_at_tt_with_limb(start, &tll1)
        } else {
            eph.solve_lunar_eclipse_at_ut1_with_limb(start, &tll1)
        };
        if header == "-4 0" {
            assert!(
                matches!(event, Err(Error::LunarLimbContactDidNotConverge)),
                "Taiyin rejected TLL1 contact refinement at {mode} {start:?}: {event:?}"
            );
            rejected.push((mode, start.parts().0));
            continue;
        }
        let event = event.unwrap_or_else(|e| panic!("{mode} {start:?} ({header}): {e}"));
        let Some(event) = event else {
            assert_eq!(header, "0 0", "{mode} {start:?}");
            continue;
        };
        assert_eq!(header, "0 1", "{mode} {start:?}");
        let expected = parse(lines.next().unwrap());
        let kind = match event.kind {
            LunarEclipseKind::Penumbral => 0,
            LunarEclipseKind::Partial => 1,
            LunarEclipseKind::Total => 2,
        };
        counts[kind] += 1;
        assert_eq!(expected[0], (1 << kind) as f64);
        max_peak_delta =
            max_peak_delta.max((event.maximum.seconds_since(start) - expected[1]).abs());
        assert!((event.penumbral_magnitude - expected[2]).abs() < 1e-8);
        assert!((event.umbral_magnitude - expected[3]).abs() < 1e-8);
        let c = event.contacts;
        for (index, (time, &reference)) in [
            Some(c.p1),
            c.u1,
            c.u2,
            Some(event.maximum),
            c.u3,
            c.u4,
            Some(c.p4),
        ]
        .into_iter()
        .zip(&expected[4..])
        .enumerate()
        {
            if let Some(time) = time {
                let dt = (time.seconds_since(start) - reference).abs();
                assert!(dt < 1e-3, "{mode} {start:?}: {dt:e} s");
                if index != 3 {
                    max_contact_delta = max_contact_delta.max(dt);
                }
            } else {
                assert!(reference.is_nan());
            }
        }
        if let Some(uncorrected) = uncorrected {
            assert_eq!(event.maximum, uncorrected.maximum);
            assert_eq!(event.umbral_magnitude, uncorrected.umbral_magnitude);
            assert_eq!(event.penumbral_magnitude, uncorrected.penumbral_magnitude);
            max_correction = max_correction
                .max(c.p1.seconds_since(uncorrected.contacts.p1).abs())
                .max(c.p4.seconds_since(uncorrected.contacts.p4).abs());
        }
    }
    assert!(lines.next().is_none());
    assert!(counts.iter().all(|&n| n > 0));
    assert!(max_peak_delta < 50e-6);
    assert!(max_correction > 0.1);
    assert_eq!(
        rejected,
        [
            ('S', 2_456_437),
            ('V', 2_456_437),
            ('S', 2_461_605),
            ('V', 2_461_605),
        ]
    );
    eprintln!("TLL1 matrix {max_matrix_error:e}, angle {max_angle_error:e} deg, grid {max_grid_error:e} m");
    eprintln!("TLL1 lunar eclipses (TT+UT1) {counts:?}, peak {max_peak_delta:e} s, contacts {max_contact_delta:e} s, largest P1/P4 shift {max_correction:.3} s; rejected {rejected:?}");

    let undersized_grid = LunarLimbModel::from_tll1_bytes(fixture()).unwrap();
    assert!(matches!(
        eph.solve_lunar_eclipse_at_tt_with_limb(date(2_460_926.25), &undersized_grid),
        Err(Error::LunarLimbOutOfCoverage)
    ));
    assert_eq!(
        eph.solve_lunar_eclipse_at_tt(date(2_460_926.25)).unwrap(),
        Some(control)
    );
    let corrected = eph
        .solve_lunar_eclipse_at_tt_with_limb(date(2_460_926.25), &tll1)
        .unwrap()
        .unwrap();
    let at_site = eph
        .local_lunar_eclipse_visibility_tt(
            &corrected,
            GeodeticObserver::wgs84(116.4_f64.to_radians(), 39.9_f64.to_radians(), 0.0),
            Refraction::None,
        )
        .unwrap();
    assert_eq!(at_site.eclipse, corrected);
    assert_eq!(at_site.contacts.p1.time, corrected.contacts.p1);
    assert_ne!(at_site.contacts.p1.time, control.contacts.p1);
}
