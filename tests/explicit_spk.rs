use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use luna_ephemeris::{Ephemeris, Error, JplRelease, State};

struct FixtureDir(PathBuf);

impl FixtureDir {
    fn new() -> Self {
        static SERIAL: AtomicU64 = AtomicU64::new(0);
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let serial = SERIAL.fetch_add(1, Ordering::Relaxed);
        let dir =
            std::env::temp_dir().join(format!("luna-spk-{}-{stamp}-{serial}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn file(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for FixtureDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn spk(path: &Path, big_endian: bool, start: f64, base: f64, frame: i32) {
    let mut data = vec![0; 4 * 1024];
    fn put_i32(data: &mut [u8], at: usize, value: i32, big: bool) {
        let encoded = if big {
            value.to_be_bytes()
        } else {
            value.to_le_bytes()
        };
        data[at..at + 4].copy_from_slice(&encoded);
    }
    fn put_f64(data: &mut [u8], at: usize, value: f64, big: bool) {
        let encoded = if big {
            value.to_be_bytes()
        } else {
            value.to_le_bytes()
        };
        data[at..at + 8].copy_from_slice(&encoded);
    }
    data[..8].copy_from_slice(b"DAF/SPK ");
    data[88..96].copy_from_slice(if big_endian { b"BIG-IEEE" } else { b"LTL-IEEE" });
    for (at, value) in [(8, 2), (12, 6), (76, 2), (80, 2), (84, 405)] {
        put_i32(&mut data, at, value, big_endian);
    }
    let summary = 1024;
    for (at, value) in [(16, 1.0), (24, start), (32, start + 20.0)] {
        put_f64(&mut data, summary + at, value, big_endian);
    }
    for (at, value) in [(40, 4), (44, 0), (48, frame), (52, 2), (56, 385), (60, 404)] {
        put_i32(&mut data, summary + at, value, big_endian);
    }
    let words = [
        start + 5.0,
        5.0,
        base,
        2.0,
        0.0,
        0.0,
        0.0,
        0.0,
        start + 15.0,
        5.0,
        base + 10.0,
        2.0,
        0.0,
        0.0,
        0.0,
        0.0,
        start,
        10.0,
        8.0,
        2.0,
    ];
    for (i, word) in words.into_iter().enumerate() {
        put_f64(&mut data, 3072 + i * 8, word, big_endian);
    }
    fs::write(path, data).unwrap();
}

#[test]
fn type2_boundaries_and_endianness() {
    let tmp = FixtureDir::new();
    for (file, big_endian) in [("little.bsp", false), ("big.bsp", true)] {
        let path = tmp.file(file);
        spk(&path, big_endian, 0.0, 100.0, 1);
        let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
        assert_eq!(eph.release(), JplRelease::De441);
        for (et, x) in [(0.0, 98.0), (5.0, 100.0), (10.0, 108.0), (20.0, 112.0)] {
            assert_eq!(
                eph.state(4, 0, et).unwrap(),
                State {
                    position_km: [x, 0.0, 0.0],
                    velocity_km_s: [0.4, 0.0, 0.0]
                }
            );
        }
        assert_eq!(eph.state(0, 4, 5.0).unwrap().position_km[0], -100.0);
        assert!(matches!(
            eph.state(4, 0, -0.1),
            Err(Error::OutOfCoverage(4))
        ));
        assert!(matches!(
            eph.state(499, 0, 5.0),
            Err(Error::MissingTarget(499))
        ));
        assert!(matches!(
            eph.state(4, 0, f64::NAN),
            Err(Error::InvalidEpoch)
        ));
    }
}

#[test]
fn explicit_parts_do_not_retry_a_failed_selected_record() {
    let tmp = FixtureDir::new();
    let older = tmp.file("first.bsp");
    let newer = tmp.file("second.bsp");
    spk(&older, false, 0.0, 100.0, 1);
    spk(&newer, false, 10.0, 200.0, 1);
    let mut eph = Ephemeris::load_spk_parts([&older, &newer], JplRelease::De441).unwrap();
    assert_eq!(eph.state(4, 0, 5.0).unwrap().position_km[0], 100.0);
    assert_eq!(eph.state(4, 0, 15.0).unwrap().position_km[0], 200.0);
    assert_eq!(eph.state(4, 0, 25.0).unwrap().position_km[0], 210.0);
    assert_eq!(eph.state(4, 0, 5.0).unwrap().position_km[0], 100.0);
    // Handle an unreadable selected record on a cache miss. Replacing or
    // truncating a live kernel is otherwise outside the loader's contract.
    let mut uncached = Ephemeris::load_spk_parts([&older, &newer], JplRelease::De441).unwrap();
    OpenOptions::new()
        .write(true)
        .open(&newer)
        .unwrap()
        .set_len(3072)
        .unwrap();
    assert!(matches!(uncached.state(4, 0, 15.0), Err(Error::Io(_))));
    assert!(matches!(
        Ephemeris::load_spk(newer, JplRelease::De441),
        Err(Error::InvalidSpk(_))
    ));
    assert!(matches!(
        Ephemeris::load_spk_parts([] as [&Path; 0], JplRelease::De441),
        Err(Error::NoFiles)
    ));
}

#[test]
fn rejects_unsupported_frames() {
    let tmp = FixtureDir::new();
    let path = tmp.file("unsupported.bsp");
    spk(&path, false, 0.0, 100.0, 17);
    assert!(matches!(
        Ephemeris::load_spk(path, JplRelease::De441),
        Err(Error::UnsupportedSegment {
            target: 4,
            kind: 2,
            frame: 17
        })
    ));
}
