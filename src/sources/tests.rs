use super::*;
use crate::file_store::Backing;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

struct Temp(PathBuf);
impl Temp {
    fn new() -> Self {
        let directory = std::env::temp_dir().join(format!(
            "rusteph-sources-{}-{}",
            std::process::id(),
            crate::file_store::next_file_id()
        ));
        fs::create_dir(&directory).unwrap();
        Self(directory)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn jd(t: f64) -> JulianDate {
    JulianDate::from_jd(t).unwrap()
}

fn orbit_bytes(origin: f64, segment: i64, target: i32, center: i32, x: [u8; 2]) -> Vec<u8> {
    let mut data = opm2::tests::raw_file_with_grid(77, origin, 1.0, segment, x);
    let ephe = u64::from_le_bytes(data[36..44].try_into().unwrap()) as usize;
    data[ephe..ephe + 4].copy_from_slice(&target.to_le_bytes());
    data[ephe + 4..ephe + 8].copy_from_slice(&center.to_le_bytes());
    data
}

fn spk_bytes(target: i32, center: i32) -> Vec<u8> {
    // One Type 2 constant + linear record, with its DAF summary and directory.
    let mut data = vec![0; 4096];
    data[..8].copy_from_slice(b"DAF/SPK ");
    data[88..96].copy_from_slice(b"LTL-IEEE");
    for (at, value) in [
        (8, 2_i32),
        (12, 6),
        (76, 2),
        (80, 2),
        (84, 397),
        (1064, target),
        (1068, center),
        (1072, 1),
        (1076, 2),
        (1080, 385),
        (1084, 396),
    ] {
        data[at..at + 4].copy_from_slice(&value.to_le_bytes());
    }
    for (at, value) in [(1040, 1.0_f64), (1048, -30.0), (1056, 30.0)] {
        data[at..at + 8].copy_from_slice(&value.to_le_bytes());
    }
    for (i, value) in [0.0_f64, 30., 100., 30., 0., 0., 0., 0., -30., 60., 8., 1.]
        .into_iter()
        .enumerate()
    {
        data[3072 + i * 8..3080 + i * 8].copy_from_slice(&value.to_le_bytes());
    }
    data
}

#[test]
fn named_spk_shared_center_keeps_tail_errors() {
    const GROUP: &str = "shared_spk_center";
    let temp = Temp::new();
    let mount = |name: &str, data| {
        let path = temp.0.join(name);
        fs::write(&path, data).unwrap();
        load_with_options(path, FileType::Spk, LoadOptions { id: Some(GROUP) }).unwrap();
    };
    let earth = spk_bytes(399, 3);
    let mut moon = spk_bytes(301, 3);
    moon[3088..3096].copy_from_slice(&200.0_f64.to_le_bytes());
    moon[3096..3104].copy_from_slice(&90.0_f64.to_le_bytes());
    mount("earth.bsp", earth);
    mount("moon.bsp", moon);
    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    let t = jd(2_451_545.).add_seconds(10.).unwrap();
    for (target, center, sign) in [(301, 399, 1.), (399, 301, -1.)] {
        let s = eph.state_tdb_jd(target, center, t).unwrap();
        assert_eq!(s.position_km, [120. * sign, 0., 0.]);
        assert_eq!(s.velocity_km_s, [2. * sign, 0., 0.]);
        assert_eq!(
            eph.position_tdb_jd(target, center, t).unwrap(),
            s.position_km
        );
    }

    // A missing common parent is fine; an invalid continuation is not.
    mount("emb.bsp", spk_bytes(3, 2));
    mount("cycle.bsp", spk_bytes(2, 3));
    eph.set_default(GROUP).unwrap();
    assert!(matches!(
        eph.state_tdb_jd(301, 399, t),
        Err(Error::InvalidSource("center-of-motion cycle"))
    ));
    mount("ambiguous-emb.bsp", spk_bytes(3, 0));
    eph.set_default(GROUP).unwrap();
    assert!(matches!(
        eph.state_tdb_jd(301, 399, t),
        Err(Error::AmbiguousTarget(3))
    ));
}

#[test]
fn native_apparent_rate_works_without_an_earth_orbit_or_target_acceleration() {
    use crate::{body_id, ApparentFrame};

    const GROUP: &str = "rate_without_earth";
    const OBSERVER: i32 = body_id::MARS_BARYCENTER;
    const TARGET: i32 = 900_044;
    let temp = Temp::new();
    let file = temp.0.join("observer.bsp");
    fs::write(&file, spk_bytes(OBSERVER, body_id::SSB)).unwrap();
    load_with_options(file, FileType::Spk, LoadOptions { id: Some(GROUP) }).unwrap();
    let tt = jd(2_451_545.0);
    let coverage = (
        tt.add_seconds(-3_600.0).unwrap(),
        tt.add_seconds(3_600.0).unwrap(),
    );
    register_orbit(
        GROUP,
        body_id::SUN,
        body_id::SSB,
        coverage,
        |_| Ok([1.5e8, -1.0e8, 1.0e7]),
        |_| Ok([0.0; 3]),
    )
    .unwrap();
    register_orbit(
        GROUP,
        TARGET,
        body_id::SSB,
        coverage,
        move |t| Ok([2.0e8, 2.0e8 + 23.0 * t.seconds_since(tt), 2.0e7]),
        |_| Ok([0.0, 23.0, 0.0]),
    )
    .unwrap();

    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    let rate = eph
        .apparent_longitude_rate_from_body_tt(TARGET, OBSERVER, tt)
        .unwrap();
    let mut longitude = |seconds| {
        eph.apparent_from_body_tt(
            TARGET,
            OBSERVER,
            tt.add_seconds(seconds).unwrap(),
            ApparentFrame::TrueEclipticOfDate,
        )
        .unwrap()
        .longitude_rad
    };
    let delta = longitude(1.0) - longitude(-1.0);
    let reference = delta.sin().atan2(delta.cos()) * 43_200.0;
    assert!(
        rate > 1e-3 && (reference - rate).abs() < 1e-9,
        "{rate} vs {reference} rad/day"
    );
    assert!(matches!(
        eph.apparent_longitude_rate_tt(TARGET, tt),
        Err(Error::MissingTarget(body_id::EARTH))
    ));
}

#[test]
fn light_time_requests_target_velocity_only_at_the_final_emission_epoch() {
    use crate::{body_id, ApparentFrame, PositionMode, PositionOptions};
    const GROUP: &str = "light_time_position_only";
    const TARGET: i32 = 900_045;
    let tt = jd(2_451_545.0);
    let coverage = (
        tt.add_seconds(-3600.).unwrap(),
        tt.add_seconds(3600.).unwrap(),
    );
    let velocities = Arc::new(AtomicUsize::new(0));
    let positions = Arc::new(AtomicUsize::new(0));
    register_orbit(
        GROUP,
        body_id::EARTH,
        0,
        coverage,
        |_| Ok([1.0e8, 0., 0.]),
        |_| Ok([0.; 3]),
    )
    .unwrap();
    let vc = velocities.clone();
    let pc = positions.clone();
    register_orbit(
        GROUP,
        TARGET,
        0,
        coverage,
        move |t| {
            pc.fetch_add(1, Ordering::Relaxed);
            Ok([2.0e8, 1.0e8 + 23.0 * t.seconds_since(tt), 2.0e7])
        },
        move |_| {
            vc.fetch_add(1, Ordering::Relaxed);
            Ok([0., 23., 0.])
        },
    )
    .unwrap();
    let mut eph = Ephemeris::from_source(GROUP).unwrap();
    let options = PositionOptions {
        mode: PositionMode::Astrometric,
        ..Default::default()
    };
    let p = eph
        .position_tt_with_options(TARGET, tt, ApparentFrame::Icrf, options)
        .unwrap();
    assert_eq!(velocities.load(Ordering::Relaxed), 0);
    assert!(positions.load(Ordering::Relaxed) > 2);
    positions.store(0, Ordering::Relaxed);
    let s = eph
        .state_tt_with_position_options(TARGET, tt, ApparentFrame::Icrf, options)
        .unwrap();
    assert_eq!(velocities.load(Ordering::Relaxed), 1);
    assert!(positions.load(Ordering::Relaxed) > 2);
    for (x, y) in p.position_km.into_iter().zip(s.position_km) {
        assert!((x - y).abs() < 1e-6);
    }
}

#[test]
fn named_group_combines_mapped_opm2_and_spk_without_switching_tidal_policy() {
    let temp = Temp::new();
    fs::write(
        temp.0.join("sun.opm2"),
        orbit_bytes(2_451_545., 0, 10, 0, [40, 60]),
    )
    .unwrap();
    fs::write(temp.0.join("eros.bsp"), spk_bytes(2_000_433, 10)).unwrap();
    let options = LoadOptions {
        id: Some("test_mix"),
    };
    // These test fixtures are never modified after either mapping.
    unsafe { load_mapped(&temp.0, FileType::Opm2, options).unwrap() };
    unsafe { load_mapped(temp.0.join("eros.bsp"), FileType::Spk, options).unwrap() };
    set_source_tidal_acceleration("test_mix", "de441").unwrap();
    let mut a = Ephemeris::from_source("test_mix").unwrap();
    let mut b = Ephemeris::from_source("test_mix").unwrap();
    for eph in [&mut a, &mut b] {
        let s = eph.state_tdb_jd(2_000_433, 0, jd(2_451_545.0)).unwrap();
        assert_eq!(s.position_km, [120., 0., 0.]);
        assert_eq!(s.velocity_km_s, [1., 0., 0.]);
        assert_eq!(
            eph.delta_t_seconds(jd(2_000_000.0)),
            Ephemeris::from_backend(Source::Spk(Vec::new()), JplRelease::De441)
                .delta_t_seconds(jd(2_000_000.0))
        );
    }
    let file_a = Backing::open(&temp.0.join("eros.bsp"), Access::Mapped).unwrap();
    let file_b = Backing::open(&temp.0.join("eros.bsp"), Access::Mapped).unwrap();
    assert!(Arc::ptr_eq(&file_a, &file_b));
    assert!(file_a.mapping().is_some());
    set_source_tidal_acceleration("test_mix", "de442").unwrap();
    let unadjusted = Ephemeris::from_source("test_mix").unwrap();
    let past = jd(2_000_000.0);
    assert_eq!(
        unadjusted.delta_t_seconds(past),
        Ephemeris::from_backend(Source::Spk(Vec::new()), JplRelease::De442).delta_t_seconds(past)
    );
    assert_ne!(a.delta_t_seconds(past), unadjusted.delta_t_seconds(past));
}

#[test]
fn directory_resolution_uses_real_coverage_at_a_nominal_bucket_cut() {
    let temp = Temp::new();
    let dir = temp.0.join("sun");
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join("-1.opm2"), orbit_bytes(0.25, -2, 10, 0, [20, 40])).unwrap();
    fs::write(dir.join("0.opm2"), orbit_bytes(0.25, 0, 10, 0, [60, 80])).unwrap();
    let options = LoadOptions {
        id: Some("test_seam"),
    };
    load_with_options(&temp.0, FileType::Opm2, options).unwrap();
    let mut eph = Ephemeris::from_source("test_seam").unwrap();
    let cut = jd(0.25);
    for (t, x) in [
        (jd(0.), 20.),
        (cut.add_seconds(-0.000001).unwrap(), 20.),
        (cut, 30.),
        (cut.add_seconds(0.000001).unwrap(), 30.),
    ] {
        assert_eq!(eph.position_tdb_jd(10, 0, t).unwrap()[0], x);
    }
}

#[test]
fn installed_opc_index_resolves_paths_and_prefers_the_new_file_at_a_cut() {
    check_indexed_cut("test_indexed_cut", "next-part.opm2", false, |data| data);
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn installed_opc_index_accepts_gzip_next_to_a_mapped_plain_file() {
    check_indexed_cut(
        "test_indexed_gzip_cut",
        "next-part.opm2.gz",
        true,
        |data| opm2::gzip::tests::encode(&data),
    );
}

fn check_indexed_cut(
    name: &str,
    second_path: &str,
    mapped: bool,
    wrap: impl FnOnce(Vec<u8>) -> Vec<u8>,
) {
    let temp = Temp::new();
    let origin = 2_451_545.0;
    let names = ["original-name.opm2", second_path];
    fs::write(
        temp.0.join(names[0]),
        orbit_bytes(origin, 0, 10, 0, [20, 40]),
    )
    .unwrap();
    fs::write(
        temp.0.join(names[1]),
        wrap(orbit_bytes(origin, 2, 10, 0, [60, 80])),
    )
    .unwrap();

    // Packed Taiyin OPC1 v3 header and descriptor records.
    let mut index = vec![0; 128 + names.len() * 136];
    let strings = index.len() as u64;
    index[..4].copy_from_slice(b"OPC1");
    index[4..8].copy_from_slice(&3u32.to_le_bytes());
    index[12..16].copy_from_slice(&(names.len() as u32).to_le_bytes());
    index[16..24].copy_from_slice(&128u64.to_le_bytes());
    index[24..32].copy_from_slice(&strings.to_le_bytes());
    for (i, name) in names.iter().enumerate() {
        let offset = (index.len() as u64 - strings) as u32;
        let at = 128 + i * 136;
        index[at..at + 4].copy_from_slice(&10i32.to_le_bytes());
        index[at + 12..at + 16].copy_from_slice(&1u32.to_le_bytes());
        index[at + 16..at + 24].copy_from_slice(&(origin + 2. * i as f64).to_le_bytes());
        index[at + 24..at + 32].copy_from_slice(&(origin + 2. * (i + 1) as f64).to_le_bytes());
        index[at + 60..at + 64].copy_from_slice(&1u32.to_le_bytes());
        index[at + 64..at + 68].copy_from_slice(&offset.to_le_bytes());
        index.extend_from_slice(name.as_bytes());
        index.push(0);
    }
    let length = index.len() as u64 - strings;
    index[32..40].copy_from_slice(&length.to_le_bytes());
    fs::write(temp.0.join("index.opc"), index).unwrap();
    let options = LoadOptions { id: Some(name) };
    if mapped {
        // Both test inputs remain immutable until the ephemeris is dropped.
        unsafe { load_mapped(&temp.0, FileType::Opm2, options) }.unwrap();
    } else {
        load_with_options(&temp.0, FileType::Opm2, options).unwrap();
    }
    let mut eph = Ephemeris::from_source(name).unwrap();
    let cut = jd(origin + 2.);
    for (time, x) in [
        (cut.add_seconds(-0.000001).unwrap(), 20.),
        (cut, 30.),
        (cut.add_seconds(0.000001).unwrap(), 30.),
    ] {
        assert_eq!(eph.position_tdb_jd(10, 0, time).unwrap()[0], x);
    }
}

#[test]
fn spk_directory_looks_up_numeric_targets_without_scanning() {
    let temp = Temp::new();
    fs::write(temp.0.join("2000433.bsp"), spk_bytes(2_000_433, 10)).unwrap();
    fs::write(temp.0.join("2000434.bsp"), spk_bytes(2_000_433, 10)).unwrap();
    fs::write(temp.0.join("unrelated.bsp"), b"not a BSP").unwrap();
    load(&temp.0, FileType::Spk).unwrap();
    let mut eph = Ephemeris::from_source("spk").unwrap();
    let tdb = jd(2_451_545.);
    assert_eq!(eph.position_tdb_jd(2_000_433, 10, tdb).unwrap()[0], 100.);
    assert!(matches!(
        eph.position_tdb_jd(2_000_434, 10, tdb),
        Err(Error::InvalidSource(_))
    ));
    assert!(matches!(
        eph.position_tdb_jd(2_000_435, 10, tdb),
        Err(Error::MissingTarget(2_000_435))
    ));
}

#[test]
fn custom_position_and_velocity_are_explicit_and_ids_do_not_mix() {
    let epoch = jd(-2_800_000.125);
    let coverage = (
        epoch.add_seconds(-10.).unwrap(),
        epoch.add_seconds(10.).unwrap(),
    );
    let velocities = Arc::new(AtomicUsize::new(0));
    let counter = velocities.clone();
    let xyz = move |t: JulianDate| Ok([t.seconds_since(epoch) * 3., 0., 0.]);
    register_orbit("test_a", 900001, 0, coverage, xyz, move |t| {
        counter.fetch_add(1, Ordering::Relaxed);
        central_difference(t, 0.125, xyz)
    })
    .unwrap();
    register_orbit(
        "test_b",
        900001,
        0,
        coverage,
        |_| Ok([42., 0., 0.]),
        |_| Ok([0.; 3]),
    )
    .unwrap();
    let mut eph = Ephemeris::from_source("test_a").unwrap();
    assert_eq!(eph.position_tdb_jd(900001, 0, epoch).unwrap(), [0.; 3]);
    assert_eq!(velocities.load(Ordering::Relaxed), 0);
    assert!((eph.state_tdb_jd(900001, 0, epoch).unwrap().velocity_km_s[0] - 3.).abs() < 1e-10);
    assert_eq!(velocities.load(Ordering::Relaxed), 1);
    assert!(matches!(
        eph.state_at_epoch_with_derivatives::<true>(900001, 0, Epoch::from_split_jd(epoch)),
        Err(Error::CustomOrbitNeedsAcceleration(900001))
    ));
    assert!(matches!(
        eph.position_tdb_jd(900001, 0, epoch.add_seconds(20.).unwrap()),
        Err(Error::OutOfCoverage(900001))
    ));
    eph.select_source("test_b").unwrap();
    assert_eq!(
        eph.position_tdb_jd(900001, 0, epoch).unwrap(),
        [42., 0., 0.]
    );
    assert_eq!(velocities.load(Ordering::Relaxed), 1);
}

#[test]
fn overlapping_mounts_do_not_mutate_existing_snapshots_or_win_by_registration_order() {
    let t = jd(2_451_545.);
    register_orbit(
        "test_snapshot",
        900002,
        0,
        (t, t),
        |_| Ok([4., 0., 0.]),
        |_| Ok([0.; 3]),
    )
    .unwrap();
    let mut previous = Ephemeris::from_source("test_snapshot").unwrap();
    register_orbit(
        "test_snapshot",
        900002,
        0,
        (t, t),
        |_| Err(Error::InvalidEpoch),
        |_| Ok([0.; 3]),
    )
    .unwrap();
    let mut current = Ephemeris::from_source("test_snapshot").unwrap();
    assert_eq!(previous.position_tdb_jd(900002, 0, t).unwrap()[0], 4.);
    assert!(matches!(
        current.position_tdb_jd(900002, 0, t),
        Err(Error::AmbiguousTarget(900002))
    ));
    register_orbit(
        "test_invalid_orbit",
        900002,
        0,
        (t, t),
        |_| Err(Error::InvalidEpoch),
        |_| Ok([0.; 3]),
    )
    .unwrap();
    assert!(matches!(
        previous.state_from("test_invalid_orbit", 900002, 0, t),
        Err(Error::InvalidEpoch)
    ));
}

#[test]
fn options_and_tides_are_independent_and_switching_does_not_alias_file_caches() {
    let temp = Temp::new();
    let start = 2_451_545.;
    let t = jd(start);
    let a = temp.0.join("a.opm2");
    let b = temp.0.join("b.opm2");
    fs::write(&a, orbit_bytes(start, 0, 10, 0, [40, 60])).unwrap();
    fs::write(&b, orbit_bytes(start, 0, 10, 0, [60, 80])).unwrap();
    load_with_options(
        &a,
        FileType::Opm2,
        LoadOptions {
            id: Some("test_options_a"),
        },
    )
    .unwrap();
    load_with_options(
        &b,
        FileType::Opm2,
        LoadOptions {
            id: Some("test_options_b"),
        },
    )
    .unwrap();
    let mut eph = Ephemeris::new(
        "test_options_a",
        EphemerisOptions {
            precession_model: PrecessionModel::Iau1976,
            nutation_model: NutationModel::Iau2000A,
            allow_utc_out_of_range_estimate: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(eph.state_tdb_jd(10, 0, t).unwrap().position_km[0], 20.);
    assert_eq!(
        eph.state_from("test_options_b", 10, 0, t)
            .unwrap()
            .position_km[0],
        30.
    );
    assert_eq!(eph.default_source(), Some("test_options_a"));

    assert!(matches!(
        register_tidal_acceleration("invalid", f64::NAN),
        Err(Error::InvalidSource(_))
    ));
    register_tidal_acceleration("test_tide", -25.8).unwrap();
    assert!(register_tidal_acceleration("test_tide", -23.).is_err());
    assert!(matches!(
        set_source_tidal_acceleration("test_options_a", "missing_tide"),
        Err(Error::UnknownTidalAcceleration(_))
    ));
    set_source_tidal_acceleration("test_options_a", "test_tide").unwrap();
    set_source_tidal_acceleration("test_options_b", "test_tide").unwrap();
    assert_eq!(
        eph.lunar_tidal_acceleration(),
        JplRelease::De442.lunar_tidal_acceleration()
    );
    assert!(matches!(
        eph.set_default("no_such_source"),
        Err(Error::UnknownSource(_))
    ));
    assert_eq!(eph.default_source(), Some("test_options_a"));
    eph.set_default("test_options_b").unwrap();
    assert_eq!(eph.lunar_tidal_acceleration(), -25.8);
    assert_eq!(eph.state_tdb_jd(10, 0, t).unwrap().position_km[0], 30.);
    eph.set_default("test_options_a").unwrap();
    assert_eq!(eph.lunar_tidal_acceleration(), -25.8);
    assert_eq!(eph.state_tdb_jd(10, 0, t).unwrap().position_km[0], 20.);
    assert_eq!(eph.precession_model(), PrecessionModel::Iau1976);
    assert_eq!(eph.nutation_model(), NutationModel::Iau2000A);
    assert!(eph.allow_utc_out_of_range_estimate());
    assert!(matches!(eph.star("角宿一"), Err(Error::MissingStarCatalog)));
}

#[test]
fn historical_tidal_presets_are_reserved_and_do_not_change_file_release() {
    let mut eph = Ephemeris::from_backend(Source::Spk(Vec::new()), JplRelease::De442);
    for (name, expected) in [
        ("de200", -23.8946),
        ("de245", -25.625),
        ("de403", -25.580),
        ("de404", -25.580),
        ("de405", -25.826),
        ("de406", -25.826),
        ("de421", -25.85),
        ("de422", -25.85),
        ("de430", -25.82),
        ("de431", -25.80),
        ("de441", -25.936),
    ] {
        assert!(register_tidal_acceleration(name, 0.0).is_err(), "{name}");
        eph.set_tidal_acceleration(name).unwrap();
        assert_eq!(eph.lunar_tidal_acceleration(), expected, "{name}");
        assert_eq!(eph.release(), JplRelease::De442);
    }
    let mut legacy = Ephemeris::from_backend(Source::Spk(Vec::new()), JplRelease::De441);
    let date = jd(2_000_000.0);
    let adjusted = legacy.delta_t_seconds(date);
    let unadjusted =
        Ephemeris::from_backend(Source::Spk(Vec::new()), JplRelease::De442).delta_t_seconds(date);
    assert_ne!(adjusted, unadjusted);
    for alias in ["unadjusted", "de442"] {
        assert!(register_tidal_acceleration(alias, 0.0).is_err());
        legacy.set_tidal_acceleration(alias).unwrap();
        assert_eq!(legacy.delta_t_seconds(date), unadjusted);
        assert_eq!(legacy.release(), JplRelease::De441);
    }
    legacy.reset_tidal_acceleration();
    assert_eq!(legacy.delta_t_seconds(date), adjusted);
}

#[test]
fn selecting_a_tide_is_per_instance_and_survives_source_switches() {
    let temp = Temp::new();
    let start = 2_451_545.0;
    let t = jd(start);
    let file = temp.0.join("a.opm2");
    fs::write(&file, orbit_bytes(start, 0, 10, 0, [40, 60])).unwrap();
    let a = "test_instance_tide_a";
    let b = "test_instance_tide_b";
    for id in [a, b] {
        load_with_options(&file, FileType::Opm2, LoadOptions { id: Some(id) }).unwrap();
    }
    set_source_tidal_acceleration(a, "de431").unwrap();
    set_source_tidal_acceleration(b, "de441").unwrap();
    register_tidal_acceleration("test_instance_tide_custom", -25.88).unwrap();
    let mut first = Ephemeris::from_source(a).unwrap();
    let mut second = Ephemeris::from_source(a).unwrap();
    assert_eq!(first.lunar_tidal_acceleration(), -25.80);
    first
        .set_tidal_acceleration("test_instance_tide_custom")
        .unwrap();
    let date = jd(2_000_000.0);
    let overridden = first.delta_t_seconds(date);
    assert_ne!(overridden, second.delta_t_seconds(date));
    assert_eq!(second.lunar_tidal_acceleration(), -25.80);
    first.set_default(b).unwrap();
    assert_eq!(first.delta_t_seconds(date), overridden);
    assert_eq!(
        first.state_tdb_jd(10, 0, t).unwrap().position_km,
        second.state_tdb_jd(10, 0, t).unwrap().position_km,
    );
    assert!(matches!(
        first.set_tidal_acceleration("test_instance_tide_missing"),
        Err(Error::UnknownTidalAcceleration(_))
    ));
    assert_eq!(first.delta_t_seconds(date), overridden);
    // Reset follows the active snapshot, not a later registry update.
    set_source_tidal_acceleration(b, "de200").unwrap();
    first.reset_tidal_acceleration();
    assert_eq!(first.lunar_tidal_acceleration(), -25.936);
    first.set_default(b).unwrap();
    assert_eq!(first.lunar_tidal_acceleration(), -23.8946);
}

#[test]
fn a_mapped_tsc1_mount_works_without_orbits_and_never_searches_other_catalogs() {
    let temp = Temp::new();
    let path = temp.0.join("bright.tsc1");
    let bytes = crate::stars::sample_catalog();
    fs::write(&path, &bytes).unwrap();
    let expected = StarCatalog::from_tsc1_bytes(bytes)
        .unwrap()
        .find("Spica")
        .unwrap()
        .astrometry;
    let options = LoadOptions {
        id: Some("test_stars_only"),
    };
    // The catalog is never modified after mapping.
    unsafe { load_mapped(&path, FileType::Tsc1, options).unwrap() };
    assert!(matches!(
        load_with_options(&path, FileType::Tsc1, options),
        Err(Error::InvalidSource(_))
    ));
    let mut eph = Ephemeris::from_source("test_stars_only").unwrap();
    let t = jd(2_451_545.);
    let star = eph.star("角宿一").unwrap();
    assert_eq!(star, expected);
    assert!(star.barycentric_state_tdb(t).is_ok());
    assert!(matches!(eph.star("Barnard"), Err(Error::StarNotFound)));
    assert!(matches!(
        eph.star_apparent_tt(star, t, crate::ApparentFrame::Icrf),
        Err(Error::MissingTarget(399))
    ));
}
