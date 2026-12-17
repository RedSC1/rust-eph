use std::fmt::Write as _;
use std::io::Write as _;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use rust_eph::{
    register_orbit, ApparentFrame, Ephemeris, Error, GeodeticObserver, JplRelease, JulianDate,
    NutationModel, PrecessionModel, SmallBodyCatalog,
};

const JD0: f64 = 2_451_545.0;
const ID: i32 = 2_000_001;
const AU: f64 = 149_597_870.7;
const DAY: f64 = 86_400.0;
const OBJECT: usize = 196;
const ELEMENTS: usize = OBJECT + 64;

fn jd(offset: f64) -> JulianDate {
    JulianDate::from_jd(JD0)
        .unwrap()
        .add_seconds(offset * DAY)
        .unwrap()
}

fn fixture(records: &[(f64, f64, f64)]) -> Vec<u8> {
    let alias = ELEMENTS + 80 * records.len();
    let strings = alias + 16;
    let text = b"\0ceres\0Ceres\01_ceres\0";
    let mut bytes = vec![0; strings + text.len()];
    bytes[..4].copy_from_slice(b"TKC1");
    let fields = [
        (4, 1),
        (12, 1),
        (16, records.len() as u32),
        (20, 1),
        (OBJECT, ID as u32),
        (OBJECT + 4, 10),
        (OBJECT + 8, 3003),
        (OBJECT + 12, 1),
        (OBJECT + 36, records.len() as u32),
        (OBJECT + 40, 1),
        (OBJECT + 44, 7),
        (OBJECT + 56, 1),
        (alias, 13),
    ];
    for (pos, value) in fields {
        bytes[pos..pos + 4].copy_from_slice(&value.to_le_bytes());
    }
    let alias_hash = b"1_ceres".iter().fold(14695981039346656037u64, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(1099511628211)
    });
    for (pos, value) in [
        (28, OBJECT as u64),
        (36, ELEMENTS as u64),
        (44, alias as u64),
        (52, strings as u64),
        (60, text.len() as u64),
        (68, JD0.to_bits()),
        (76, (JD0 + 30.0).to_bits()),
        (OBJECT + 16, JD0.to_bits()),
        (OBJECT + 24, (JD0 + 30.0).to_bits()),
        (OBJECT + 48, 20_000_001),
        (alias + 8, alias_hash),
    ] {
        bytes[pos..pos + 8].copy_from_slice(&value.to_le_bytes());
    }
    for (i, &(start, end, a)) in records.iter().enumerate() {
        // Start/end, fixed epoch, mu, a, eccentricity, i, node, periapsis, M.
        let values = [
            JD0 + start,
            JD0 + end,
            JD0 + 10.0,
            0.0003,
            a,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ];
        for (j, x) in values.into_iter().enumerate() {
            let at = ELEMENTS + i * 80 + 8 * j;
            bytes[at..at + 8].copy_from_slice(&x.to_le_bytes());
        }
    }
    bytes[strings..].copy_from_slice(text);
    bytes
}

#[test]
fn tdb_coverage_can_be_open_on_either_side() {
    for (start, end) in [
        (f64::NEG_INFINITY, JD0 + 30.0),
        (JD0, f64::INFINITY),
        (f64::NEG_INFINITY, f64::INFINITY),
    ] {
        let mut bytes = fixture(&[(JD0, JD0 + 30.0, 2.0)]);
        for (at, value) in [
            (68, start),
            (76, end),
            (OBJECT + 16, start),
            (OBJECT + 24, end),
            (ELEMENTS, start),
            (ELEMENTS + 8, end),
        ] {
            bytes[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
        let catalog = SmallBodyCatalog::from_tkc1_bytes(bytes).unwrap();
        let body = catalog.get(ID).unwrap();
        assert_eq!(
            body.coverage_tdb(),
            (
                start.is_finite().then(|| jd(0.0)),
                end.is_finite().then(|| jd(30.0))
            )
        );
        assert_eq!(body.state_tdb_jd(jd(-1000.0)).is_ok(), start.is_infinite());
        assert_eq!(body.state_tdb_jd(jd(1000.0)).is_ok(), end.is_infinite());
        assert!(body.state_tdb_jd(jd(10.0)).is_ok());
    }

    for invalid in [f64::NAN, f64::INFINITY] {
        let mut bytes = fixture(&[(JD0, JD0 + 30.0, 2.0)]);
        bytes[68..76].copy_from_slice(&invalid.to_le_bytes());
        assert!(matches!(
            SmallBodyCatalog::from_tkc1_bytes(bytes),
            Err(Error::InvalidTkc1(_))
        ));
    }
}

#[test]
fn explicit_aliases_and_elliptic_state() {
    let input = fixture(&[(0.0, 30.0, 2.0)]);
    let catalog = SmallBodyCatalog::from_tkc1_bytes(input).unwrap();
    assert_eq!(catalog.len(), 1);
    let body = catalog.find("  (1)  CeReS ").unwrap();
    assert_eq!(body.target_id(), ID);
    assert_eq!(body.center_id(), 10);
    assert_eq!(body.canonical_name(), "ceres");
    assert_eq!(body.display_name(), "Ceres");
    assert_eq!(body.sbdb_spkid(), 20_000_001);
    assert_eq!(body.number(), Some(1));
    assert_eq!(body.coverage_tdb(), (Some(jd(0.0)), Some(jd(30.0))));
    let (state, acceleration) = body.state_with_acceleration_tdb_jd(jd(10.0)).unwrap();
    assert_eq!(
        state,
        catalog.get(ID).unwrap().state_tdb_jd(jd(10.0)).unwrap()
    );
    assert_eq!(state.position_km, [2.0 * AU, 0.0, 0.0]);
    assert!((state.velocity_km_s[1] - (0.0003_f64 / 2.0).sqrt() * (AU / DAY)).abs() < 1e-12);
    assert!((acceleration[0] - (-0.0003 / 4.0) * (AU / (DAY * DAY))).abs() < 1e-14);
    assert!(matches!(
        catalog.find("unknown"),
        Err(Error::SmallBodyNotFound)
    ));
    assert!(matches!(
        catalog.get(20_000_001),
        Err(Error::MissingTarget(20_000_001))
    ));
}

#[test]
fn repeated_tkc1_opens_share_one_mapping_and_lookup_borrows_the_record() {
    struct TestFile(PathBuf);
    impl Drop for TestFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let file = TestFile(
        std::env::temp_dir().join(format!("rust-eph-{}-{stamp}.tkc1", std::process::id())),
    );
    std::fs::write(&file.0, fixture(&[(0.0, 30.0, 2.0)])).unwrap();
    // The fixture is immutable from here until both mappings are gone.
    let a = unsafe { SmallBodyCatalog::load_tkc1_mapped(&file.0).unwrap() };
    let b = unsafe { SmallBodyCatalog::load_tkc1_mapped(&file.0).unwrap() };
    let owned = SmallBodyCatalog::load_tkc1(&file.0).unwrap();
    let a_ceres = a.find("(1) Ceres").unwrap();
    let b_ceres = b.get(ID).unwrap();
    let owned_ceres = owned.get(ID).unwrap();
    assert!(std::ptr::eq(
        a_ceres.canonical_name(),
        b_ceres.canonical_name()
    ));
    assert!(!std::ptr::eq(
        a_ceres.canonical_name(),
        owned_ceres.canonical_name()
    ));
    let t = jd(11.0);
    assert_eq!(
        a_ceres.state_tdb_jd(t).unwrap(),
        owned_ceres.state_tdb_jd(t).unwrap()
    );
    drop(a);
    assert_eq!(
        b_ceres.state_tdb_jd(t).unwrap(),
        owned_ceres.state_tdb_jd(t).unwrap()
    );
}

#[test]
fn segment_order_split_boundary_and_gaps_match_the_contract() {
    let catalog = SmallBodyCatalog::from_tkc1_bytes(fixture(&[
        (12.0, 17.0, 3.0),
        (0.0, 12.0, 4.0),
        (19.0, 30.0, 5.0),
        (0.0, 10.0, 2.0), // Same start: the earlier end takes precedence.
    ]))
    .unwrap();
    let body = catalog.get(ID).unwrap();
    let a = |tdb| {
        let [x, y, z] = body.state_tdb_jd(tdb).unwrap().position_km;
        (x * x + y * y + z * z).sqrt() / AU
    };
    assert!((a(jd(10.0)) - 2.0).abs() < 1e-14);
    assert!((a(jd(12.0).add_seconds(-1e-6).unwrap()) - 4.0).abs() < 1e-14);
    assert!((a(jd(12.0)) - 4.0).abs() < 1e-14);
    assert!((a(jd(12.0).add_seconds(1e-6).unwrap()) - 3.0).abs() < 1e-14);
    for offset in [-0.1, 18.0, 30.000001] {
        assert!(matches!(
            body.state_tdb_jd(jd(offset)),
            Err(Error::OutOfCoverage(ID))
        ));
    }
    assert!((a(jd(30.0)) - 5.0).abs() < 1e-14);
}

#[test]
fn rejects_invalid_catalogs() {
    let good = fixture(&[(0.0, 30.0, 2.0)]);
    for size in [0, 195, good.len() - 1] {
        assert!(matches!(
            SmallBodyCatalog::from_tkc1_bytes(good[..size].to_vec()),
            Err(Error::InvalidTkc1(_))
        ));
    }
    for (at, width, value) in [
        (4, 4, 2),
        (36, 8, OBJECT as u64),
        (52, 8, u64::MAX),
        (OBJECT + 12, 4, 17),
        (OBJECT + 36, 4, 2),
        (OBJECT + 40, 4, 0xffff),
        (ELEMENTS + 40, 8, 1.0_f64.to_bits()),
        (ELEMENTS + 24, 8, f64::NAN.to_bits()),
        (ELEMENTS + 84, 4, 1),
        (ELEMENTS + 88, 8, 0),
    ] {
        let mut bytes = good.clone();
        bytes[at..at + width].copy_from_slice(&value.to_le_bytes()[..width]);
        assert!(
            matches!(
                SmallBodyCatalog::from_tkc1_bytes(bytes),
                Err(Error::InvalidTkc1(_))
            ),
            "field {at}"
        );
    }
}

#[test]
fn explicit_small_body_matches_the_normal_light_time_and_observer_pipeline() {
    const GROUP: &str = "tkc1_apparent_fixture";
    let span = (jd(-1.0), jd(31.0));
    let epoch = jd(10.0);
    for (target, offset, speed) in [
        (10, [1.0e6, -2.0e6, 1.0e5], [0.012, -0.01, 0.003]),
        (399, [1.4e8, 3.0e7, -1.0e7], [-8.0, 29.0, 4.0]),
    ] {
        register_orbit(
            GROUP,
            target,
            0,
            span,
            move |t| {
                let dt = t.seconds_since(epoch);
                Ok(std::array::from_fn(|i| offset[i] + speed[i] * dt))
            },
            move |_| Ok(speed),
        )
        .unwrap();
    }
    let catalog = std::sync::Arc::new(
        SmallBodyCatalog::from_tkc1_bytes(fixture(&[(0.0, 30.0, 2.0)])).unwrap(),
    );
    let body = catalog.get(ID).unwrap();
    let mut explicit = Ephemeris::from_source(GROUP).unwrap();
    assert!(matches!(
        explicit.apparent_tt(ID, epoch),
        Err(Error::MissingTarget(ID))
    ));
    // Register the very same orbit in a different snapshot for comparison.
    // The explicit TKC1 API must also work in the snapshot without that ID.
    let orbit = catalog.clone();
    let orbit_speed = catalog.clone();
    register_orbit(
        GROUP,
        ID,
        10,
        span,
        move |tdb| Ok(orbit.get(ID)?.state_tdb_jd(tdb)?.position_km),
        move |tdb| Ok(orbit_speed.get(ID)?.state_tdb_jd(tdb)?.velocity_km_s),
    )
    .unwrap();
    let mut standard = Ephemeris::from_source(GROUP).unwrap();
    let site = GeodeticObserver::wgs84(1.4, 0.52, 500.0);
    for tt in [jd(1.0), epoch, jd(29.5)] {
        let ut1 = explicit.tt_to_ut1(tt).unwrap();
        for frame in [
            ApparentFrame::Icrf,
            ApparentFrame::TrueEquatorOfDate,
            ApparentFrame::TrueEclipticOfDate,
        ] {
            let actual = explicit.small_body_apparent_tt(body, tt, frame).unwrap();
            assert_eq!(
                actual,
                standard.apparent_tt_in_frame(ID, tt, frame).unwrap()
            );
            assert!(actual.light_time_seconds > 100.0);
            assert_eq!(
                explicit.small_body_apparent_ut1(body, ut1, frame).unwrap(),
                standard.apparent_ut1_in_frame(ID, ut1, frame).unwrap()
            );
            assert_eq!(
                explicit
                    .small_body_topocentric_at(body, ut1, tt, site, frame)
                    .unwrap(),
                standard.topocentric_at(ID, ut1, tt, site, frame).unwrap()
            );
        }
        assert_eq!(
            explicit
                .small_body_horizontal_at(body, ut1, tt, site)
                .unwrap(),
            standard.horizontal_at(ID, ut1, tt, site).unwrap()
        );
    }
    // Reception is within this catalog interval, but emission is not. A
    // valid orbit for the same ID is available in `standard` and must not
    // be substituted for the explicitly named TKC1 record.
    let short = SmallBodyCatalog::from_tkc1_bytes(fixture(&[(10.0, 30.0, 2.0)])).unwrap();
    let near_start = epoch.add_seconds(10.0).unwrap();
    assert!(standard.apparent_tt(ID, near_start).is_ok());
    assert!(matches!(
        standard.small_body_apparent_tt(short.get(ID).unwrap(), near_start, ApparentFrame::Icrf),
        Err(Error::OutOfCoverage(ID))
    ));

    let mut needs_center = fixture(&[(0.0, 30.0, 2.0)]);
    needs_center[OBJECT + 4..OBJECT + 8].copy_from_slice(&699_i32.to_le_bytes());
    let needs_center = SmallBodyCatalog::from_tkc1_bytes(needs_center).unwrap();
    assert!(matches!(
        explicit.small_body_apparent_tt(needs_center.get(ID).unwrap(), epoch, ApparentFrame::Icrf),
        Err(Error::MissingTarget(699))
    ));
}

#[test]
#[ignore = "requires the Taiyin apparent TKC1 oracle, DE442 OPM2 and the bundled catalog"]
fn tkc1_apparent_places_match_taiyin_on_the_same_de442() {
    let bundle =
        PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
    let catalog_path =
        PathBuf::from(std::env::var_os("TKC1_CATALOG_DIR").expect("set TKC1_CATALOG_DIR"))
            .join("sbdb-tier0-core.tkc1");
    let oracle = std::env::var_os("TKC1_APPARENT_ORACLE").expect("set TKC1_APPARENT_ORACLE");
    let mut eph = Ephemeris::load_opm2_parts(
        ["emb", "moon", "sun"].map(|s| bundle.join(format!("{s}.opm2"))),
        JplRelease::De442,
    )
    .unwrap();
    eph.set_precession_model(PrecessionModel::Iau2006);
    eph.set_nutation_model(NutationModel::Iau2000A);
    // The same read-only catalog is used by both implementations.
    let catalog = unsafe { SmallBodyCatalog::load_tkc1_mapped(&catalog_path).unwrap() };
    let mut cases = Vec::new();
    let mut requests = String::new();
    for target in [2_000_001, 2_000_002, 2_000_003, 2_000_004] {
        for (day, fraction) in [
            (2_457_450, 0.125),
            (2_458_999, 0.37),
            (2_460_400, 0.5),
            (2_464_500, 0.375),
        ] {
            let tt = JulianDate::from_parts(day, fraction).unwrap();
            for (index, frame) in [
                ApparentFrame::Icrf,
                ApparentFrame::TrueEquatorOfDate,
                ApparentFrame::TrueEclipticOfDate,
            ]
            .into_iter()
            .enumerate()
            {
                writeln!(requests, "{target} {index} {day} {fraction:.17e}").unwrap();
                cases.push((target, tt, frame));
            }
        }
    }
    let mut child = Command::new(oracle)
        .arg(&bundle)
        .arg(&catalog_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(requests.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "Taiyin reference: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let transcript = String::from_utf8(output.stdout).unwrap();
    assert_eq!(transcript.lines().count(), cases.len());
    let norm = |[x, y, z]: [f64; 3]| x.hypot(y).hypot(z);
    let mut maxima = [0_f64; 3];
    for ((target, tt, frame), line) in cases.into_iter().zip(transcript.lines()) {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(row.len(), 4);
        let reference = [row[0], row[1], row[2]];
        let actual = eph
            .small_body_apparent_tt(catalog.get(target).unwrap(), tt, frame)
            .unwrap();
        let position_km = norm(std::array::from_fn(|i| {
            actual.position_km[i] - reference[i]
        }));
        let chord = norm(std::array::from_fn(|i| {
            actual.position_km[i] / norm(actual.position_km) - reference[i] / norm(reference)
        }));
        let angle_mas = (2.0 * (chord * 0.5).asin()).to_degrees() * 3_600_000.0;
        let light_seconds = (actual.light_time_seconds - row[3]).abs();
        for (max, error) in maxima
            .iter_mut()
            .zip([position_km, angle_mas, light_seconds])
        {
            *max = max.max(error);
        }
        assert!(
            position_km < 1e-5 && angle_mas < 1e-3 && light_seconds < 1e-8,
            "{target} {tt:?} {frame:?}: {position_km:e} km, {angle_mas:e} mas, {light_seconds:e} s"
        );
    }
    println!(
        "maximum TKC1 apparent errors: {:.3e} km, {:.3e} mas, {:.3e} s",
        maxima[0], maxima[1], maxima[2]
    );
}

#[test]
#[ignore = "requires the Taiyin TKC1 oracle and bundled catalog fixtures"]
fn bundled_tkc1_catalogs_match_taiyin() {
    let root = PathBuf::from(std::env::var_os("TKC1_CATALOG_DIR").expect("set TKC1_CATALOG_DIR"));
    let oracle = std::env::var_os("TKC1_TAIYIN_ORACLE").expect("set TKC1_TAIYIN_ORACLE");
    for name in [
        "sbdb-tier0-core.tkc1",
        "sbdb-tier1-first1000-numbered.tkc1",
        "sbdb-tier2-pha.tkc1",
    ] {
        let path = root.join(name);
        let catalog = SmallBodyCatalog::load_tkc1(&path).unwrap();
        if name == "sbdb-tier0-core.tkc1" {
            assert_eq!(catalog.find("(1) Ceres").unwrap().target_id(), ID);
        }
        let output = Command::new(&oracle).arg(&path).output().unwrap();
        assert!(
            output.status.success(),
            "{name}: {} {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
        let text = String::from_utf8(output.stdout).unwrap();
        let mut rows = text.lines();
        assert_eq!(
            rows.next().unwrap().parse::<usize>().unwrap(),
            catalog.len()
        );
        let (mut states, mut aliases) = (0, 0);
        let mut worst = [0.0_f64; 3];
        for row in rows {
            let mut fields = row.split_whitespace();
            match fields.next().unwrap() {
                "A" => {
                    let alias = fields.next().unwrap();
                    let target: i32 = fields.next().unwrap().parse().unwrap();
                    assert_eq!(
                        catalog.find(alias).unwrap().target_id(),
                        target,
                        "{name} alias {alias}"
                    );
                    aliases += 1;
                }
                "S" => {
                    let target = fields.next().unwrap().parse().unwrap();
                    let center: i32 = fields.next().unwrap().parse().unwrap();
                    let day = fields.next().unwrap().parse().unwrap();
                    let fraction = fields.next().unwrap().parse().unwrap();
                    let tdb = JulianDate::from_parts(day, fraction).unwrap();
                    let object = catalog.get(target).unwrap();
                    assert_eq!(object.center_id(), center);
                    let (state, acceleration) = object.state_with_acceleration_tdb_jd(tdb).unwrap();
                    for (i, actual) in state
                        .position_km
                        .into_iter()
                        .chain(state.velocity_km_s)
                        .chain(acceleration)
                        .enumerate()
                    {
                        let expected: f64 = fields.next().unwrap().parse().unwrap();
                        let delta = (actual - expected).abs();
                        assert!(
                            delta < [1e-4, 1e-10, 1e-13][i / 3],
                            "{name} {target} {tdb:?} component {i}: {actual} vs {expected}"
                        );
                        worst[i / 3] = worst[i / 3].max(delta);
                    }
                    states += 1;
                }
                kind => panic!("unknown oracle row {kind}"),
            }
            assert!(fields.next().is_none());
        }
        assert_eq!(states, catalog.len() * 6);
        assert!(aliases > 0);
        eprintln!("{name}: {states} states, {aliases} aliases; max differences [km, km/s, km/s²] {worst:?}");
    }
}
