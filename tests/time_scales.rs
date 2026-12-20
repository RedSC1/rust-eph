use rust_eph::{tai_to_tt, tt_to_tai, EopTable, Error, JulianDate, LeapSeconds, UtcDateTime};

const LEAPS: &str = "#@ 3723753600\n3644697600 36 # 2015-07-01\n3692217600 37 # 2017-01-01\n";

fn utc(y: i32, m: u8, d: u8, h: u8, min: u8, s: f64) -> UtcDateTime {
    UtcDateTime::new(y, m, d, h, min, s).unwrap()
}

fn row(mjd: i32, flag: char, dut1: f64) -> String {
    // Empty other columns, including LOD: none is needed for a time conversion.
    format!("       {mjd:5}.00{:42}{flag}{dut1:10.7}\n", "")
}

fn eop() -> EopTable {
    let mut text = row(57752, 'I', -0.406);
    text += &row(57753, 'I', -0.407);
    text += &row(57754, 'I', 0.592);
    text += &row(57755, 'P', 0.591);
    text += "       57756.00\n";
    text += &row(57757, 'P', 0.589);
    EopTable::from_finals2000a(&text).unwrap()
}

fn same_label(a: UtcDateTime, b: UtcDateTime) {
    let (y, m, d, h, min, s) = a.calendar_parts();
    let (yy, mm, dd, hh, mins, ss) = b.calendar_parts();
    assert_eq!((y, m, d, h, min), (yy, mm, dd, hh, mins), "{a:?} vs {b:?}");
    assert!((s - ss).abs() < 8e-11, "{s} vs {ss}");
}

#[test]
fn tai_tt_round_trip_preserves_leap_second_and_exact_midnight() {
    let leaps = LeapSeconds::from_iers_list(LEAPS).unwrap();
    let day = |s| utc(2016, 12, 31, 23, 59, s);
    let next = utc(2017, 1, 1, 0, 0, 0.0);
    let cases = [
        day(59.0),
        day(60.0),
        day(60.375),
        day(60.999_999_999),
        next,
        utc(2017, 1, 1, 0, 0, 0.000_000_001),
    ];
    for u in cases {
        let tai = leaps.utc_to_tai(u).unwrap();
        let tt = leaps.utc_to_tt(u).unwrap();
        same_label(leaps.tai_to_utc(tai).unwrap(), u);
        same_label(leaps.tt_to_utc(tt).unwrap(), u);
        assert!((tt.seconds_since(tai) - 32.184).abs() < 2e-11);
        assert!(
            tt_to_tai(tai_to_tt(tai).unwrap())
                .unwrap()
                .seconds_since(tai)
                .abs()
                < 2e-11
        );
    }
    let before = leaps.utc_to_tai(day(59.0)).unwrap();
    let leap = leaps.utc_to_tai(day(60.0)).unwrap();
    let after = leaps.utc_to_tai(next).unwrap();
    assert!((leap.seconds_since(before) - 1.0).abs() < 8e-11);
    assert!((after.seconds_since(leap) - 1.0).abs() < 8e-11);
    assert_eq!(leaps.tai_minus_utc_seconds(day(60.0)).unwrap(), 36);
    assert_eq!(leaps.tai_minus_utc_seconds(next).unwrap(), 37);
    assert_eq!(leaps.coverage().0, utc(2015, 7, 1, 0, 0, 0.0));
}

#[test]
fn first_supported_utc_epoch_is_inverted_by_tai_boundary() {
    let leaps = LeapSeconds::from_iers_list(
        "#@ 2303683200\n2272060800 10 # 1972-01-01\n2287785600 11 # 1972-07-01\n",
    )
    .unwrap();
    for seconds in [0.0, 1e-9, 1.0, 10.0, 35.0, 36.0, 59.0] {
        let label = utc(1972, 1, 1, 0, 0, seconds);
        same_label(
            leaps.tt_to_utc(leaps.utc_to_tt(label).unwrap()).unwrap(),
            label,
        );
    }
    let first = leaps.utc_to_tt(utc(1972, 1, 1, 0, 0, 0.0)).unwrap();
    assert!(matches!(
        leaps.tt_to_utc(first.add_seconds(-1e-6).unwrap()),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
    // Rubber-second UTC before 1972 is deliberately unsupported, not
    // silently interpreted using the first (or latest) leap-second offset.
    assert!(matches!(
        leaps.utc_to_tt(utc(1960, 1, 1, 0, 0, 0.0)),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
}

#[test]
fn ordinary_days_negative_leap_and_expiration_are_not_guessed() {
    let leaps =
        LeapSeconds::from_iers_list(&LEAPS.replace("3692217600 37", "3692217600 35")).unwrap();
    assert!(matches!(
        leaps.utc_to_tai(utc(2016, 12, 31, 23, 59, 59.0)),
        Err(Error::InvalidUtcDateTime)
    ));
    let last = utc(2016, 12, 31, 23, 59, 58.999_999_999);
    let midnight = utc(2017, 1, 1, 0, 0, 0.0);
    let a = leaps.utc_to_tai(last).unwrap();
    let b = leaps.utc_to_tai(midnight).unwrap();
    assert!((b.seconds_since(a) - 1e-9).abs() < 8e-11);
    same_label(leaps.tai_to_utc(a).unwrap(), last);
    same_label(leaps.tai_to_utc(b).unwrap(), midnight);
    assert!(matches!(
        leaps.utc_to_tai(utc(2016, 12, 30, 23, 59, 60.0)),
        Err(Error::InvalidUtcDateTime)
    ));
    let (_, expire) = leaps.coverage();
    assert!(matches!(
        leaps.utc_to_tai(expire),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
    assert!(matches!(
        leaps.tai_to_utc(JulianDate::from_parts(2_460_000, 0.0).unwrap()),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
    assert!(matches!(
        leaps.utc_to_tai(utc(1969, 12, 31, 23, 59, 59.0)),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
    assert!(UtcDateTime::new(1900, 2, 29, 12, 0, 0.0).is_err());
    assert!(UtcDateTime::new(2000, 2, 29, 12, 59, 60.0).is_err());
    assert_eq!(
        utc(2000, 2, 29, 12, 0, 0.0).calendar_parts(),
        (2000, 2, 29, 12, 0, 0.0)
    );
    assert!(LeapSeconds::from_iers_list("3644697600 36").is_err());
    assert!(LeapSeconds::from_iers_list(&LEAPS.replace("3692217600 37", "3692217600 38")).is_err());
}

#[test]
fn eop_interpolates_continuous_ut1_tai_and_inverts_on_both_sides() {
    let leaps = LeapSeconds::from_iers_list(LEAPS).unwrap();
    let table = eop();
    let (first, last) = table.coverage();
    assert_eq!(first, utc(2016, 12, 30, 0, 0, 0.0));
    assert_eq!(last, utc(2017, 1, 4, 0, 0, 0.0));
    let leap_day = utc(2016, 12, 31, 0, 0, 0.0);
    let base = table.utc_to_ut1(leap_day, &leaps).unwrap();
    for (label, elapsed) in [
        (utc(2016, 12, 31, 12, 0, 0.0), 43_200.0),
        (utc(2016, 12, 31, 23, 59, 59.25), 86_399.25),
        (utc(2016, 12, 31, 23, 59, 60.0), 86_400.0),
        (utc(2016, 12, 31, 23, 59, 60.375), 86_400.375),
        (
            utc(2016, 12, 31, 23, 59, 60.999_999_999),
            86_400.999_999_999,
        ),
        (utc(2017, 1, 1, 0, 0, 0.0), 86_401.0),
    ] {
        let ut1 = table.utc_to_ut1(label, &leaps).unwrap();
        let expected = elapsed * (86_400.999 / 86_401.0);
        let d = ut1.seconds_since(base) - expected;
        assert!(d.abs() < 4e-11, "{label:?} UT1 error {d}");
        same_label(label, table.ut1_to_utc(ut1, &leaps).unwrap());
        let tt = leaps.utc_to_tt(label).unwrap();
        assert!(
            table
                .tt_to_ut1(tt, &leaps)
                .unwrap()
                .seconds_since(ut1)
                .abs()
                < 4e-11
        );
        assert!(
            table
                .ut1_to_tt(ut1, &leaps)
                .unwrap()
                .seconds_since(tt)
                .abs()
                < 4e-11
        );
    }
    let d = table.dut1(utc(2016, 12, 31, 12, 0, 0.0), &leaps).unwrap();
    assert!((d.seconds + 0.4075).abs() < 1e-8);
    assert!(!d.predicted);
    let d = table.dut1(utc(2017, 1, 1, 12, 0, 0.0), &leaps).unwrap();
    assert!((d.seconds - 0.5915).abs() < 1e-12);
    assert!(d.predicted);
    assert!(table.utc_to_ut1(last, &leaps).is_ok());
    assert!(matches!(
        table.utc_to_ut1(utc(2017, 1, 4, 0, 0, 1.0), &leaps),
        Err(Error::EopOutOfCoverage)
    ));
    assert!(matches!(
        table.utc_to_ut1(utc(2017, 1, 2, 12, 0, 0.0), &leaps),
        Err(Error::EopOutOfCoverage)
    ));
    let after_missing = table.utc_to_ut1(last, &leaps).unwrap();
    assert!(matches!(
        table.ut1_to_utc(after_missing.add_seconds(-1.0).unwrap(), &leaps),
        Err(Error::EopOutOfCoverage)
    ));
    assert!(matches!(
        table.ut1_to_utc(after_missing.add_seconds(1.0).unwrap(), &leaps),
        Err(Error::EopOutOfCoverage)
    ));
}

#[test]
fn continuous_tt_ut1_conversion_does_not_round_trip_through_utc_labels() {
    let leaps = LeapSeconds::from_iers_list(LEAPS).unwrap();
    let table = eop();
    let tt = leaps.utc_to_tt(utc(2017, 1, 1, 12, 0, 0.0)).unwrap();
    let ut1 = table.tt_to_ut1(tt, &leaps).unwrap();
    let shifted_tt = tt.add_seconds(0.25e-9).unwrap();
    let shifted_ut1 = table.tt_to_ut1(shifted_tt, &leaps).unwrap();
    assert!((shifted_ut1.seconds_since(ut1) - 0.25e-9).abs() < 4e-11);
    assert!(
        table
            .ut1_to_tt(shifted_ut1, &leaps)
            .unwrap()
            .seconds_since(shifted_tt)
            .abs()
            < 4e-11
    );
}

#[test]
fn malformed_files_do_not_silently_produce_partial_time_tables() {
    assert!(EopTable::from_finals2000a("bad file").is_err());
    assert!(EopTable::from_finals2000a(&row(57755, 'X', 0.591)).is_err());
    assert!(EopTable::from_finals2000a(&row(57755, 'I', f64::NAN)).is_err());
    assert!(
        EopTable::from_finals2000a(&(row(57755, 'I', 0.591) + &row(57755, 'I', 0.59))).is_err()
    );
    assert!(EopTable::from_finals2000a("       57756.00\n").is_err());
}

#[test]
#[ignore = "requires an IERS leap-second list, finals2000A and the Taiyin time-scales oracle"]
fn real_iers_tables_against_taiyin() {
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let arg = |name| std::env::var_os(name).unwrap_or_else(|| panic!("set {name}"));
    let leaps = LeapSeconds::load(arg("IERS_LEAP_SECONDS")).unwrap();
    let eop_path = arg("IERS_FINALS2000A");
    let eop = EopTable::load_finals2000a(&eop_path).unwrap();
    let mut child = Command::new(arg("RUST_EPH_TIME_SCALES_ORACLE"))
        .arg(eop_path)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut queries = Vec::new();
    let mut input = String::new();
    for year in 1973..=2025 {
        for (m, d) in [(2, 1), (5, 15), (10, 3)] {
            for (h, min, s) in [(0, 0, 0.0), (5, 10, 1.25), (12, 0, 0.0), (23, 59, 59.5)] {
                writeln!(input, "{year} {m} {d} {h} {min} {s}").unwrap();
                queries.push(utc(year, m, d, h, min, s));
            }
        }
    }
    let leap_day_noon = utc(2016, 12, 31, 12, 0, 0.0);
    writeln!(input, "2016 12 31 12 0 0").unwrap();
    queries.push(leap_day_noon);
    let mut stdin = child.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap().unwrap();
    assert!(output.status.success(), "C++ oracle: {}", output.status);
    let out = String::from_utf8(output.stdout).unwrap();
    assert_eq!(out.lines().count(), queries.len());
    let mut peak = [0.0_f64; 3];
    let mut leap_difference = 0.0;
    for (&clock, line) in queries.iter().zip(out.lines()) {
        let fields: Vec<_> = line.split_whitespace().collect();
        let julian = |i: usize| {
            JulianDate::from_parts(fields[i].parse().unwrap(), fields[i + 1].parse().unwrap())
                .unwrap()
        };
        let tai = leaps.utc_to_tai(clock).unwrap();
        let tt = leaps.utc_to_tt(clock).unwrap();
        let ut1 = eop.utc_to_ut1(clock, &leaps).unwrap();
        let dut1 = eop.dut1(clock, &leaps).unwrap().seconds;
        let dt = [
            tai.seconds_since(julian(0)),
            tt.seconds_since(julian(2)),
            ut1.seconds_since(julian(4)),
        ];
        if clock == leap_day_noon {
            // C++ interpolates across a +1 second DUT1 jump. At noon it
            // is ahead by about 0.5 s; TAI and TT themselves still agree.
            leap_difference = dt[2].abs();
            assert!((dt[2] + 0.5).abs() < 3e-8);
            assert!(dt[0].abs() < 1e-9 && dt[1].abs() < 1e-9);
        } else {
            for (max, error) in peak.iter_mut().zip(dt) {
                *max = max.max(error.abs());
            }
            assert!(dt.iter().all(|d| d.abs() < 1e-9), "{clock:?}: {dt:?}");
            assert!((dut1 - fields[6].parse::<f64>().unwrap()).abs() < 1e-11);
        }
        same_label(eop.ut1_to_utc(ut1, &leaps).unwrap(), clock);
    }
    // The leap second on the real Bulletin A table stays on 2016-12-31.
    let inserted = utc(2016, 12, 31, 23, 59, 60.25);
    same_label(
        eop.ut1_to_utc(eop.utc_to_ut1(inserted, &leaps).unwrap(), &leaps)
            .unwrap(),
        inserted,
    );
    println!("{} ordinary conversions, max TAI/TT/UT1 difference {peak:?} s; leap day noon legacy UT1 difference {leap_difference:.9} s", queries.len() - 1);
}
