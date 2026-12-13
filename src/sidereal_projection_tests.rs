use super::*;
use crate::{JplRelease, LunarPoint, LunarPointFrame};
use std::f64::consts::{PI, TAU};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

fn model(reference_tt: JulianDate, offset_deg: f64, projection: SiderealProjection) -> Ayanamsha {
    Ayanamsha::ProjectedReferenceEpoch {
        reference_tt,
        mean_offset_rad: offset_deg.to_radians(),
        projection,
    }
}

fn signed(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

fn jd(day: f64) -> JulianDate {
    JulianDate::from_jd(day).unwrap()
}

fn jd_double(date: JulianDate) -> f64 {
    let (day, fraction) = date.parts();
    day as f64 + fraction
}

#[test]
fn projected_anchors_use_the_requested_plane() {
    use SiderealProjection::*;
    let mut eph = Ephemeris::from_backend(crate::Source::Spk(Vec::new()), JplRelease::De441);
    let reference = jd(2_451_545.25);
    let before = reference.add_seconds(-0.25).unwrap();
    let after = reference.add_seconds(0.25).unwrap();
    let date = jd(1_807_000.0);
    let precession = eph.precession_model();
    let conventional = Ayanamsha::ReferenceEpoch {
        reference_tt: reference,
        mean_offset_rad: 25_f64.to_radians(),
    };
    let date_model = model(reference, 25.0, EclipticOfDate);
    assert_eq!(
        eph.ayanamsha_tt(reference, date_model).unwrap(),
        eph.ayanamsha_tt(reference, conventional).unwrap()
    );
    let new_offset = eph.ayanamsha_tt(date, date_model).unwrap().mean_rad;
    let legacy_offset = eph.ayanamsha_tt(date, conventional).unwrap().mean_rad;
    assert!((new_offset - legacy_offset).abs() > 1e-7);
    let ref_ecl = mean_ecliptic(reference, precession);
    let (s, c) = 25_f64.to_radians().sin_cos();
    let zero = std::array::from_fn(|i| c * ref_ecl[0][i] + s * ref_ecl[1][i]);
    let date_ecl = mean_ecliptic(date, precession);
    assert!(
        signed(new_offset - dot(date_ecl[1], zero).atan2(dot(date_ecl[0], zero))).abs() < 1e-14
    );

    for p in [ReferenceEcliptic, SolarSystemPlane] {
        let zodiac = model(reference, -3.5, p);
        let frame = zodiac.fixed_frame(precession).unwrap().unwrap();
        let orthogonal = cross(frame[0], frame[1]);
        for i in 0..3 {
            assert!((orthogonal[i] - frame[2][i]).abs() < 3e-15);
        }
        let node = eph
            .lunar_point_tt(
                LunarPoint::MeanAscendingNode,
                date,
                LunarPointFrame::Sidereal(zodiac),
            )
            .unwrap();
        assert!(node.latitude_rad.abs() > 1e-5);
        let opposite = eph
            .lunar_point_tt(
                LunarPoint::MeanDescendingNode,
                date,
                LunarPointFrame::Sidereal(zodiac),
            )
            .unwrap();
        assert!(signed(node.longitude_rad - opposite.longitude_rad - PI).abs() < 1e-12);
        assert!((node.latitude_rad + opposite.latitude_rad).abs() < 1e-12);

        // The rising point really lies on the horizon and the new plane, and
        // the change of reference date's side does not flip an angular sign.
        let mut asc = Vec::new();
        for tt in [before, reference, after] {
            let geo = eph
                .house_geometry_tt(tt, 30_f64.to_radians(), 47.4_f64.to_radians())
                .unwrap();
            let chart = eph
                .sidereal_houses_tt(
                    tt,
                    30_f64.to_radians(),
                    47.4_f64.to_radians(),
                    HouseSystem::Placidus,
                    zodiac,
                )
                .unwrap();
            let (sin_lon, cos_lon) = chart.ascendant_rad.sin_cos();
            let (sin_lat, cos_lat) = geo.latitude_rad().sin_cos();
            let (sin_armc, cos_armc) = geo.armc_rad().sin_cos();
            let equ = eph
                .of_date_rotations(tt)
                .rotation_matrix(ApparentFrame::TrueEquatorOfDate);
            let icrf: Vector =
                std::array::from_fn(|i| cos_lon * frame[0][i] + sin_lon * frame[1][i]);
            let direction = equ.map(|row| dot(row, icrf));
            assert!(
                dot(direction, [cos_lat * cos_armc, cos_lat * sin_armc, sin_lat]).abs() < 2e-14
            );
            assert!(dot(direction, [-sin_armc, cos_armc, 0.0]) > 0.0);
            asc.push(chart.ascendant_rad);
        }
        assert!(asc.windows(2).all(|t| signed(t[1] - t[0]).abs() < 1e-4));
        assert!(matches!(
            eph.sidereal_houses_tt(
                date,
                0.0,
                75_f64.to_radians(),
                HouseSystem::Placidus,
                zodiac
            ),
            Err(Error::UndefinedHouse(HouseSystem::Placidus))
        ));
    }
    for projection in [EclipticOfDate, ReferenceEcliptic, SolarSystemPlane] {
        let invalid = model(reference, f64::NAN, projection);
        assert!(matches!(
            eph.ayanamsha_tt(date, invalid),
            Err(Error::InvalidAyanamsha)
        ));
    }
}

#[test]
#[ignore = "requires the Swiss 3 oracle, Swiss .se3 data and full DE441 OPM2 shards"]
fn projected_ayanamsha_against_swiss3() {
    use SiderealProjection::*;
    let root = PathBuf::from(std::env::var_os("DE441_OPM2_SHARDS").expect("set DE441_OPM2_SHARDS"));
    let oracle =
        std::env::var_os("SIDEREAL_PROJECTION_ORACLE").expect("set SIDEREAL_PROJECTION_ORACLE");
    let mut child = Command::new(oracle)
        .arg(std::env::var_os("SWISS_EPHE_PATH").expect("set SWISS_EPHE_PATH"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let reference = jd(2_451_545.25);
    let mut queries = Vec::new();
    let mut requests = Vec::new();
    for (shard, tt) in [
        ("shard-022-jd-1724845", jd(1_807_000.125)),
        ("shard-024-jd-2163145", jd(2_255_100.25)),
        (
            "shard-025-jd-2382295",
            reference.add_seconds(-0.25).unwrap(),
        ),
        ("shard-025-jd-2382295", reference),
        ("shard-025-jd-2382295", reference.add_seconds(0.25).unwrap()),
        ("shard-025-jd-2382295", jd(2_460_409.26)),
    ] {
        let mut eph = Ephemeris::load_opm2_parts(
            ["sun", "emb", "moon", "mercury"]
                .map(|name| root.join(shard).join(format!("{name}.opm2"))),
            JplRelease::De441,
        )
        .unwrap();
        let ut1 = eph.tt_to_ut1(tt).unwrap();
        if tt == reference {
            for p in [EclipticOfDate, ReferenceEcliptic, SolarSystemPlane] {
                let zero = model(reference, 0.0, p);
                let offset = eph
                    .sidereal_position_tt(301, tt, zero)
                    .unwrap()
                    .longitude_rad;
                let wrap = model(reference, offset.to_degrees(), p);
                let sample = |eph: &mut Ephemeris, delta| {
                    eph.sidereal_position_tt(301, tt.add_seconds(delta).unwrap(), wrap)
                        .unwrap()
                        .longitude_rad
                };
                let (before, after) = (sample(&mut eph, -30.0), sample(&mut eph, 30.0));
                assert!(before > TAU - 0.01 && after < 0.01);
                let central = signed(after - before) * (86_400.0 / 60.0);
                let native = eph.sidereal_longitude_rate_tt(301, tt, wrap).unwrap();
                assert!((central - native).abs() < 4e-8, "rate across zero in {p:?}");
            }
        }
        for (flag, projection) in [
            None,
            Some(EclipticOfDate),
            Some(ReferenceEcliptic),
            Some(SolarSystemPlane),
        ]
        .into_iter()
        .enumerate()
        {
            let zodiac = projection.map_or(
                Ayanamsha::ReferenceEpoch {
                    reference_tt: reference,
                    mean_offset_rad: 23.75_f64.to_radians(),
                },
                |p| model(reference, 23.75, p),
            );
            for ((swiss_body, body), (system, system_code, lon, lat)) in [
                ((0, 10), (HouseSystem::Placidus, 'P', 11.6_f64, 47.4_f64)),
                ((1, 301), (HouseSystem::Campanus, 'C', 18.9, 69.6)),
                ((2, 1), (HouseSystem::WholeSign, 'W', 116.4, 39.9)),
                ((2, 1), (HouseSystem::Koch, 'K', 18.9, 69.6)),
            ] {
                writeln!(
                    &mut requests,
                    "{} {} {} 23.75 {flag} {swiss_body} {lon} {lat} {system_code}",
                    jd_double(tt),
                    jd_double(ut1),
                    jd_double(reference)
                )
                .unwrap();
                let position = eph.sidereal_position_tt(body, tt, zodiac).unwrap();
                let longitude_rate = eph.sidereal_longitude_rate_tt(body, tt, zodiac).unwrap();
                let house =
                    eph.sidereal_houses_tt(tt, lon.to_radians(), lat.to_radians(), system, zodiac);
                let frame = zodiac.fixed_frame(eph.precession_model()).unwrap();
                queries.push((flag, tt, system, position, longitude_rate, house, frame));
            }
        }
    }
    let mut stdin = child.stdin.take().unwrap();
    let output = std::thread::scope(|scope| {
        let writer = scope.spawn(move || stdin.write_all(&requests));
        let output = child.wait_with_output().unwrap();
        writer.join().unwrap().unwrap();
        output
    });
    assert!(output.status.success(), "Swiss projection oracle failed");
    let csv = std::str::from_utf8(&output.stdout).unwrap();
    let mut rows = csv.lines();
    let version = rows.next().unwrap();
    assert!(version.starts_with("3."), "expected Swiss 3, got {version}");
    assert_eq!(rows.clone().count(), queries.len());
    let arcsec = 3600.0 * 180.0 / PI;
    let mut max = [[0.0_f64; 6]; 4];
    let mut worst_house = [None; 4];
    let mut reference_boundary_cusps = 0.0_f64;
    for ((flag, tt, system, position, rate, house, frame), row) in queries.into_iter().zip(rows) {
        let v: Vec<f64> = row.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(v.len(), 24);
        let m = &mut max[flag];
        m[0] = m[0].max(signed(position.longitude_rad - v[0]).abs() * arcsec);
        m[1] = m[1].max((position.latitude_rad - v[1]).abs() * arcsec);
        m[2] = m[2].max((rate - v[2]).abs().to_degrees());
        if let Some(matrix) = frame {
            let raw = [v[18], v[19], v[20]];
            let raw_velocity = [v[21], v[22], v[23]];
            let projected = matrix.map(|row| dot(row, raw));
            let velocity = matrix.map(|row| dot(row, raw_velocity));
            let (lon, lat) = ecliptic_angles(projected).unwrap();
            let [x, y, _] = projected;
            let raw_rate = (x * velocity[1] - y * velocity[0]) / (x * x + y * y);
            m[4] = m[4].max(signed(lon - v[0]).abs().max((lat - v[1]).abs()) * arcsec);
            m[5] = m[5].max((raw_rate - v[2]).abs().to_degrees());
        }
        if v[3] < 0.0 {
            assert!(matches!(house, Err(Error::UndefinedHouse(s)) if s == system));
        } else {
            let house = house.unwrap();
            let err = [house.ascendant_rad, house.midheaven_rad]
                .into_iter()
                .chain(house.cusps_rad)
                .zip(&v[4..18])
                .map(|(a, b)| signed(a - b).abs() * arcsec)
                .fold(0.0_f64, f64::max);
            if flag == 2 && ((jd_double(tt) - jd_double(reference)).abs() < 0.01) {
                reference_boundary_cusps = reference_boundary_cusps.max(err);
            } else if err > m[3] {
                m[3] = err;
                worst_house[flag] = Some((tt, system));
            }
        }
    }
    println!("Swiss {version}: [longitude arcsec, latitude arcsec, deg/day, house arcsec, shared-state arcsec, shared-state deg/day] = {max:?}");
    println!(
        "Reference-ecliptic cusps at the reference boundary: {reference_boundary_cusps:.6} arcsec"
    );
    println!("Largest house differences at {worst_house:?}");
    for (m, worst) in max.into_iter().zip(worst_house) {
        assert!(m[0] < 0.15 && m[1] < 0.10 && m[2] < 3e-6, "places: {m:?}");
        assert!(
            m[3] < 0.30 && m[4] < 1e-4 && m[5] < 1e-9,
            "geometry: {m:?}, worst house {worst:?}"
        );
    }
    // The signed auxiliary-node angle remains continuous in Rust. Swiss's
    // ECL_T0 house calculation uses the date to pick the sign near the anchor.
    assert!(reference_boundary_cusps < 40.0);
}
