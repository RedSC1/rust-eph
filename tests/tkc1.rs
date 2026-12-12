use std::path::PathBuf;
use std::process::Command;

use rust_eph::{Error, JulianDate, SmallBodyCatalog};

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
    assert_eq!(body.coverage_tdb(), (jd(0.0), jd(30.0)));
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
