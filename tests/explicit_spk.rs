use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use rust_eph::{Ephemeris, Error, JplRelease, JulianDate, State};

fn check_position_at(eph: &mut Ephemeris, target: i32, center: i32, t: JulianDate) -> State {
    let state = eph.state_tdb_jd(target, center, t).unwrap();
    assert_eq!(
        eph.position_tdb_jd(target, center, t).unwrap(),
        state.position_km
    );
    state
}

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
    write_segment(path, big_endian, start, start + 20.0, frame, 2, &words);
}

fn spk_pair(path: &Path, start: f64, base: f64, target: i32, center: i32) {
    spk(path, false, start, base, 1);
    let mut data = fs::read(path).unwrap();
    data[1064..1068].copy_from_slice(&target.to_le_bytes());
    data[1068..1072].copy_from_slice(&center.to_le_bytes());
    fs::write(path, data).unwrap();
}

#[test]
fn direct_spk_uses_the_winning_segment_even_when_its_center_changes() {
    let dir = FixtureDir::new();
    let direct = dir.file("direct.bsp");
    let parent = dir.file("parent.bsp");
    let overlay = dir.file("overlay.bsp");
    spk_pair(&direct, 0.0, 100.0, 4, 0);
    spk_pair(&parent, 0.0, 800.0, 3, 0);
    spk_pair(&overlay, 10.0, 200.0, 4, 3);
    let mut eph =
        Ephemeris::load_spk_parts([&direct, &parent, &overlay], JplRelease::De441).unwrap();
    let before = eph.state(4, 0, 9.5).unwrap();
    assert_eq!(before.position_km[0], 101.8);
    assert_eq!(before.velocity_km_s[0], 0.4);
    let direct_to_parent = eph.state(4, 3, 10.0).unwrap();
    assert_eq!(direct_to_parent.position_km[0], 198.0);
    assert_eq!(direct_to_parent.velocity_km_s[0], 0.4);
    let reversed = eph.state(3, 4, 10.0).unwrap();
    assert_eq!(reversed.position_km[0], -198.0);
    assert_eq!(reversed.velocity_km_s[0], -0.4);
    let to_root = eph.state(4, 0, 10.0).unwrap();
    assert_eq!(to_root.position_km[0], 1006.0);
    assert_eq!(to_root.velocity_km_s[0], 0.8);
    for seconds in [9.5, 10.0, 10.5] {
        let t = JulianDate::from_parts(2451545, 0.0)
            .unwrap()
            .add_seconds(seconds)
            .unwrap();
        check_position_at(&mut eph, 4, 0, t);
        check_position_at(&mut eph, 0, 4, t);
    }
}

#[test]
fn direct_spk_does_not_hide_a_cycle_above_the_requested_center() {
    let dir = FixtureDir::new();
    let direct = dir.file("direct.bsp");
    let parent = dir.file("parent.bsp");
    let tail = dir.file("tail.bsp");
    spk_pair(&direct, 0.0, 100.0, 4, 3);
    spk_pair(&parent, 0.0, 200.0, 3, 2);
    spk_pair(&tail, 0.0, 300.0, 2, 3);
    let mut eph = Ephemeris::load_spk_parts([direct, parent, tail], JplRelease::De441).unwrap();
    for (t, c) in [(4, 3), (3, 4)] {
        assert!(matches!(
            eph.state(t, c, 5.0),
            Err(Error::InvalidSpk("center-of-motion cycle"))
        ));
    }
}

#[test]
fn shared_center_spk_evaluates_both_winning_legs_and_checks_the_tail() {
    let dir = FixtureDir::new();
    let target = dir.file("target.bsp");
    let observer = dir.file("observer.bsp");
    let newer = dir.file("newer.bsp");
    let tail = dir.file("tail.bsp");
    let cycle = dir.file("cycle.bsp");
    spk_pair(&target, 0.0, 100.0, 4, 3);
    spk_pair(&observer, 0.0, 800.0, 399, 3);
    spk_pair(&newer, 10.0, 200.0, 4, 3);
    spk_pair(&tail, 15.0, 300.0, 3, 2);
    spk_pair(&cycle, 15.0, 400.0, 2, 3);
    let mut eph =
        Ephemeris::load_spk_parts([target, observer, newer, tail, cycle], JplRelease::De441)
            .unwrap();
    for (et, expected) in [(5.0, -700.0), (10.0, -610.0)] {
        let forward = eph.state(4, 399, et).unwrap();
        let reverse = eph.state(399, 4, et).unwrap();
        assert_eq!(forward.position_km[0], expected);
        assert_eq!(reverse.position_km[0], -expected);
        assert_eq!(forward.velocity_km_s, [0.0; 3]);
        assert_eq!(reverse.velocity_km_s, [0.0; 3]);
        let t = JulianDate::from_parts(2451545, 0.0)
            .unwrap()
            .add_seconds(et)
            .unwrap();
        check_position_at(&mut eph, 4, 399, t);
        check_position_at(&mut eph, 399, 4, t);
    }
    for (t, c) in [(4, 399), (399, 4)] {
        assert!(matches!(
            eph.state(t, c, 15.0),
            Err(Error::InvalidSpk("center-of-motion cycle"))
        ));
    }
}

fn write_segment(
    path: &Path,
    big_endian: bool,
    start: f64,
    end: f64,
    frame: i32,
    kind: i32,
    words: &[f64],
) {
    let mut data = vec![0; (3072 + words.len() * 8).div_ceil(1024) * 1024];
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
    let first_word = 385;
    let free_word = first_word + i32::try_from(words.len()).unwrap();
    for (at, value) in [(8, 2), (12, 6), (76, 2), (80, 2), (84, free_word)] {
        put_i32(&mut data, at, value, big_endian);
    }
    let summary = 1024;
    for (at, value) in [(16, 1.0), (24, start), (32, end)] {
        put_f64(&mut data, summary + at, value, big_endian);
    }
    for (at, value) in [
        (40, 4),
        (44, 0),
        (48, frame),
        (52, kind),
        (56, first_word),
        (60, free_word - 1),
    ] {
        put_i32(&mut data, summary + at, value, big_endian);
    }
    for (i, &word) in words.iter().enumerate() {
        put_f64(&mut data, 3072 + i * 8, word, big_endian);
    }
    fs::write(path, data).unwrap();
}

#[test]
fn type3_uses_stored_velocity_on_both_sides_of_the_record_boundary() {
    let tmp = FixtureDir::new();
    for big in [false, true] {
        let path = tmp.file(if big {
            "type3-big.bsp"
        } else {
            "type3-little.bsp"
        });
        let mut words = Vec::new();
        for (mid, p) in [(5.0, 100.0), (15.0, 200.0)] {
            words.extend([
                mid, 5.0, p, 10.0, 0.0, 0.0, 0.0, 0.0, 13.0, 20.0, 0.0, 0.0, 0.0, 0.0,
            ]);
        }
        words.extend([0.0, 10.0, 14.0, 2.0]);
        write_segment(&path, big, 0.0, 20.0, 1, 3, &words);
        let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
        for (et, pos, speed) in [
            (0.0, 90.0, -7.0),
            (5.0, 100.0, 13.0),
            (9.5, 109.0, 31.0),
            (10.0, 190.0, -7.0),
            (10.5, 191.0, -5.0),
            (20.0, 210.0, 33.0),
        ] {
            let state = eph.state(4, 0, et).unwrap();
            assert_eq!(state.position_km[0], pos);
            assert_eq!(state.velocity_km_s[0], speed);
            let t = JulianDate::from_parts(2451545, 0.0)
                .unwrap()
                .add_seconds(et)
                .unwrap();
            check_position_at(&mut eph, 4, 0, t);
        }
    }
}

#[test]
fn type20_reads_axis_midpoints_and_scales_with_a_split_start() {
    let tmp = FixtureDir::new();
    let start = rust_eph::JulianDate::from_parts(3_000_000, 0.123456789).unwrap();
    let start_et = (3_000_000.0 - 2_451_545.0) * 86_400.0 + 0.123456789 * 86_400.0;
    let span = 86_400.0;
    for big in [false, true] {
        let path = tmp.file(if big {
            "type20-big.bsp"
        } else {
            "type20-little.bsp"
        });
        let mut words = Vec::new();
        for p in [100.0, 200.0] {
            // Each axis: T0, T1, T2, position at the midpoint.
            words.extend([
                1.0, 2.0, 3.0, p, -2.0, -3.0, 4.0, 20.0, 0.5, 0.0, 0.0, 300.0,
            ]);
        }
        words.extend([1_000.0, 86_400.0, 3_000_000.0, 0.123456789, 1.0, 12.0, 2.0]);
        write_segment(
            &path,
            big,
            start_et - 1e-5,
            start_et + 2.0 * span + 1e-5,
            1,
            20,
            &words,
        );
        let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
        let midpoint = start.add_seconds(0.5 * span).unwrap();
        let state = check_position_at(&mut eph, 4, 0, midpoint);
        assert!((state.position_km[0] - 100_000.0).abs() < 1e-9);
        assert!((state.position_km[1] - 20_000.0).abs() < 1e-9);
        assert!((state.position_km[2] - 300_000.0).abs() < 1e-9);
        for (v, expected) in state.velocity_km_s.into_iter().zip([-2.0, -6.0, 0.5]) {
            assert!((v - expected * 1000.0 / span).abs() < 1e-14);
        }
        let sample = |eph: &mut Ephemeris, seconds| {
            check_position_at(eph, 4, 0, start.add_seconds(seconds).unwrap())
        };
        assert!(sample(&mut eph, span - 1e-6).position_km[0] < 120_000.0);
        assert!(sample(&mut eph, span).position_km[0] > 180_000.0);
        assert!(sample(&mut eph, span + 1e-6).position_km[0] > 180_000.0);
        // Integral at x=0.5: T0 -> 1/2, T1 -> 1/8, T2 -> -5/12.
        let state = sample(&mut eph, 0.75 * span);
        assert!((state.position_km[0] - (100_000.0 - 250.0)).abs() < 1e-9);
    }
}

fn type21_words(count: usize, start: f64, step: f64) -> Vec<f64> {
    let maxdim = 15;
    let size = 4 * maxdim + 11;
    let mut words = vec![0.0; size * count];
    for (i, record) in words.chunks_exact_mut(size).enumerate() {
        record[0] = start + step * (i + 1) as f64;
        record[maxdim + 1] = 1000.0 * (i + 1) as f64;
        record[maxdim + 2] = 2.0;
        record[maxdim + 7] = 0.5; // constant acceleration in X
        record[4 * maxdim + 7] = 2.0;
        record[4 * maxdim + 8..].fill(1.0);
    }
    words.extend((1..=count).map(|i| start + step * i as f64));
    words.extend((100..=count).step_by(100).map(|i| start + step * i as f64));
    words.extend([maxdim as f64, count as f64]);
    words
}

#[test]
fn type21_epoch_tags_are_inclusive_and_do_not_overrun_the_last_directory_block() {
    let tmp = FixtureDir::new();
    for (count, big) in [(100, true), (105, false)] {
        let path = tmp.file(&format!("type21-{count}.bsp"));
        let word = type21_words(count, 0.0, 10.0);
        write_segment(&path, big, 0.0, count as f64 * 10.0, 1, 21, &word);
        let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
        for (et, pos, speed) in [
            (5.0, 996.25, -0.5),
            (10.0, 1000.0, 2.0),
            (15.0, 1996.25, -0.5),
            (995.0, 99996.25, -0.5),
            (1000.0, 100000.0, 2.0),
        ] {
            let state = eph.state(4, 0, et).unwrap();
            assert_eq!(state.position_km[0], pos);
            assert_eq!(state.velocity_km_s[0], speed);
            let t = JulianDate::from_parts(2451545, 0.0)
                .unwrap()
                .add_seconds(et)
                .unwrap();
            check_position_at(&mut eph, 4, 0, t);
        }
        let end = count as f64 * 10.0;
        assert_eq!(
            eph.state(4, 0, end).unwrap().position_km[0],
            count as f64 * 1000.0
        );
        assert!(matches!(
            eph.state(4, 0, end + 1e-5),
            Err(Error::OutOfCoverage(4))
        ));
        if count == 105 {
            assert!(eph.state(4, 0, 1000.000_001).unwrap().position_km[0] > 100_500.0);
        }
    }
}

#[test]
fn type21_split_epoch_distinguishes_both_sides_of_a_remote_tag() {
    let tmp = FixtureDir::new();
    let path = tmp.file("type21-remote.bsp");
    let start = (7_000_000.0 - 2_451_545.0) * 86_400.0;
    let step = 864.0;
    let words = type21_words(101, start, step);
    write_segment(&path, false, start, start + 101.0 * step, 1, 21, &words);
    let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
    let tag = rust_eph::JulianDate::from_parts(7_000_001, 0.0).unwrap();
    let et = start + 100.0 * step;
    assert_eq!(et - 1e-6, et + 1e-6); // scalar ET cannot distinguish these times
    let point = |eph: &mut Ephemeris, seconds| {
        check_position_at(eph, 4, 0, tag.add_seconds(seconds).unwrap()).position_km[0]
    };
    assert!((point(&mut eph, -1e-6) - 100_000.0).abs() < 1e-5);
    assert_eq!(point(&mut eph, 0.0), 100_000.0);
    assert!(point(&mut eph, 1e-6) > 100_500.0);
}

#[test]
fn rejects_bad_type20_directories_and_type21_arrays() {
    let tmp = FixtureDir::new();
    let path = tmp.file("bad20.bsp");
    let words = [
        0.0, 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 1.0, 2451545.0, 0.0, 1.0, 6.0, 1.0,
    ];
    write_segment(&path, false, 0.0, 10.0, 1, 20, &words);
    assert!(matches!(
        Ephemeris::load_spk(path, JplRelease::De441),
        Err(Error::InvalidSpk(_))
    ));
    let path = tmp.file("bad21-epochs.bsp");
    let mut words = type21_words(2, 0.0, 10.0);
    words[2 * 71] = 20.0;
    write_segment(&path, false, 0.0, 20.0, 1, 21, &words);
    assert!(matches!(
        Ephemeris::load_spk(path, JplRelease::De441),
        Err(Error::InvalidSpk(_))
    ));
    let path = tmp.file("bad21-order.bsp");
    let mut words = type21_words(1, 0.0, 10.0);
    words[4 * 15 + 7] = 999.0;
    write_segment(&path, false, 0.0, 10.0, 1, 21, &words);
    let mut eph = Ephemeris::load_spk(path, JplRelease::De441).unwrap();
    assert!(matches!(eph.state(4, 0, 5.0), Err(Error::InvalidSpk(_))));
}

#[test]
#[ignore = "requires Python SpiceyPy and a Horizons Chiron Type 21 kernel"]
fn spk_types_3_20_21_match_cspice() {
    let tmp = FixtureDir::new();
    let chiron = PathBuf::from(std::env::var_os("SPK_TYPE21_BSP").expect("set SPK_TYPE21_BSP"));
    let output = std::process::Command::new(
        std::env::var_os("SPK_ORACLE_PYTHON").unwrap_or_else(|| "python3".into()),
    )
    .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/spk_types_oracle.py"))
    .arg(&tmp.0)
    .arg(&chiron)
    .output()
    .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let paths = [tmp.file("type3.bsp"), tmp.file("type20.bsp"), chiron];
    let mut eph = paths
        .each_ref()
        .map(|path| Ephemeris::load_spk(path, JplRelease::De441).unwrap());
    let mut worst = [[0.0_f64; 2]; 3];
    let mut counts = [0; 3];
    for line in std::str::from_utf8(&output.stdout).unwrap().lines() {
        let mut f = line.split_whitespace();
        let i: usize = f.next().unwrap().parse().unwrap();
        let body = f.next().unwrap().parse().unwrap();
        let center = f.next().unwrap().parse().unwrap();
        let et: f64 = f.next().unwrap().parse().unwrap();
        let state = eph[i].state(body, center, et).unwrap();
        let tdb = rust_eph::JulianDate::from_parts(2_451_545, 0.0)
            .unwrap()
            .add_seconds(et)
            .unwrap();
        let split = eph[i].state_tdb_jd(body, center, tdb).unwrap();
        counts[i] += 1;
        let split_values = split.position_km.into_iter().chain(split.velocity_km_s);
        for (j, (actual, split_actual)) in state
            .position_km
            .into_iter()
            .chain(state.velocity_km_s)
            .zip(split_values)
            .enumerate()
        {
            let reference: f64 = f.next().unwrap().parse().unwrap();
            let diff = (actual - reference).abs();
            let tolerance = if j < 3 { 2e-6 } else { 1e-10 };
            assert!(
                diff < tolerance,
                "file {i}, ET {et}, component {j}: {actual} vs {reference}"
            );
            assert!(
                (split_actual - reference).abs() < tolerance,
                "file {i}, split ET {et}, component {j}: {split_actual} vs {reference}"
            );
            worst[i][j / 3] = worst[i][j / 3]
                .max(diff)
                .max((split_actual - reference).abs());
        }
        assert!(f.next().is_none());
    }
    assert!(counts.into_iter().all(|n| n >= 7));
    eprintln!("Type 3/20/21 counts {counts:?}; max differences [km, km/s]: {worst:?}");

    if let Some(oracle) = std::env::var_os("SPK_TYPES_TAIYIN_ORACLE") {
        use std::io::Write as _;
        use std::process::{Command, Stdio};

        let mut child = Command::new(oracle)
            .args(&paths)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stdin = child.stdin.take().unwrap();
        let send = std::thread::spawn(move || stdin.write_all(&output.stdout));
        let check = child.wait_with_output().unwrap();
        let sent = send.join().unwrap();
        assert!(
            check.status.success(),
            "Taiyin oracle: {}\n{}",
            check.status,
            String::from_utf8_lossy(&check.stderr)
        );
        sent.unwrap();
        eprint!("{}", String::from_utf8_lossy(&check.stdout));
    }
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
