use super::*;
use crate::{JplRelease, Source};

const LEAPS: &str = "#@ 3723753600\n3644697600 36\n3692217600 37\n";

fn eph(release: JplRelease) -> Ephemeris {
    Ephemeris::from_backend(Source::Spk(Vec::new()), release)
}

fn utc(y: i32, m: u8, d: u8, h: u8, min: u8, s: f64) -> UtcDateTime {
    UtcDateTime::new(y, m, d, h, min, s).unwrap()
}

fn tables() -> (Arc<LeapSeconds>, Arc<EopTable>) {
    let leaps = Arc::new(LeapSeconds::from_iers_list(LEAPS).unwrap());
    let mut text = String::new();
    for (mjd, flag, dut1) in [
        (57753, 'I', -0.407),
        (57754, 'I', 0.592),
        (57755, 'P', 0.591),
    ] {
        text.push_str(&format!("       {mjd:5}.00{:42}{flag}{dut1:10.7}\n", ""));
    }
    (leaps, Arc::new(EopTable::from_finals2000a(&text).unwrap()))
}

#[test]
fn opt_in_is_per_instance_and_does_not_change_direct_ut1_conversions() {
    let strict = eph(JplRelease::De441);
    let mut opted_in = eph(JplRelease::De441);
    let mut unadjusted = eph(JplRelease::De442);
    let input = utc(1800, 1, 1, 12, 0, 0.0);
    let explicit_ut1 = JulianDate::from_jd(2_378_497.0).unwrap();
    let reference = strict.ut1_to_tt(explicit_ut1).unwrap();
    assert!(!strict.allow_utc_out_of_range_estimate());
    assert!(matches!(
        strict.scales_from_utc(input),
        Err(Error::MissingEopTable)
    ));
    assert!(matches!(
        strict.ut1_to_utc(explicit_ut1),
        Err(Error::MissingEopTable)
    ));

    opted_in.set_allow_utc_out_of_range_estimate(true);
    unadjusted.set_allow_utc_out_of_range_estimate(true);
    let value = opted_in.scales_from_utc(input).unwrap();
    assert_eq!(value.utc, input);
    assert_eq!(value.ut1, explicit_ut1);
    assert_eq!(value.tt, reference);
    assert_eq!(value.tai, None);
    assert_eq!(
        value.source,
        UtcTimeSource::EstimatedDeltaT(UtcEstimateReason::MissingEopTable)
    );
    assert!((value.tt.seconds_since(value.ut1) - value.delta_t_seconds).abs() < 2e-11);
    assert!(value.tdb.seconds_since(value.tt).abs() < 0.002);
    assert_eq!(
        opted_in.ut1_to_utc(value.ut1).unwrap(),
        UtcConversion {
            value: input,
            source: value.source
        }
    );
    assert_eq!(opted_in.ut1_to_tt(explicit_ut1).unwrap(), reference);
    assert_ne!(
        unadjusted.scales_from_utc(input).unwrap().delta_t_seconds,
        value.delta_t_seconds
    );
    assert!(matches!(
        strict.scales_from_utc(input),
        Err(Error::MissingEopTable)
    ));

    opted_in.set_allow_utc_out_of_range_estimate(false);
    assert!(matches!(
        opted_in.scales_from_utc(input),
        Err(Error::MissingEopTable)
    ));
}

#[test]
fn precise_eop_and_predicted_samples_keep_their_provenance_when_opted_in() {
    let (leaps, eop) = tables();
    let mut eph = eph(JplRelease::De441);
    eph.set_utc_tables(Some(Arc::clone(&leaps)), Some(Arc::clone(&eop)));
    eph.set_allow_utc_out_of_range_estimate(true);
    for (input, predicted) in [
        (utc(2016, 12, 31, 23, 59, 60.25), false),
        (utc(2017, 1, 1, 12, 0, 0.0), true),
    ] {
        let scales = eph.scales_from_utc(input).unwrap();
        assert!(
            matches!(scales.source, UtcTimeSource::Eop { dut1, .. } if dut1.predicted == predicted)
        );
        assert_eq!(scales.tai, Some(leaps.utc_to_tai(input).unwrap()));
        assert_eq!(scales.tt, leaps.utc_to_tt(input).unwrap());
        assert_eq!(scales.ut1, eop.utc_to_ut1(input, &leaps).unwrap());
        assert!((scales.tt.seconds_since(scales.ut1) - scales.delta_t_seconds).abs() < 3e-11);
        assert_eq!(eph.ut1_to_utc(scales.ut1).unwrap().value, input);
    }
    let outside = utc(2017, 1, 2, 12, 0, 0.0);
    assert_eq!(
        eph.utc_to_ut1(outside).unwrap().source,
        UtcTimeSource::EstimatedDeltaT(UtcEstimateReason::EopOutOfCoverage)
    );
    assert!(matches!(
        eop.utc_to_ut1(outside, &leaps),
        Err(Error::EopOutOfCoverage)
    ));

    eph.set_utc_tables(None, Some(eop));
    let covered = utc(2017, 1, 1, 12, 0, 0.0);
    assert_eq!(
        eph.scales_from_utc(covered).unwrap().source,
        UtcTimeSource::EstimatedDeltaT(UtcEstimateReason::MissingLeapSecondTable)
    );
    assert!(matches!(
        eph.scales_from_utc(utc(2016, 12, 31, 23, 59, 60.25)),
        Err(Error::UtcLeapSecondCannotEstimate)
    ));

    eph.set_utc_tables(Some(leaps), None);
    assert!(matches!(
        eph.scales_from_utc(utc(2016, 12, 30, 23, 59, 60.25)),
        Err(Error::InvalidUtcDateTime)
    ));
    // Even a valid leap-second label cannot be mapped to nominal UT1
    // without EOP, because the 86400-second estimate cannot preserve it.
    assert!(matches!(
        eph.scales_from_utc(utc(2016, 12, 31, 23, 59, 60.25)),
        Err(Error::UtcLeapSecondCannotEstimate)
    ));
}

#[test]
fn leap_table_coverage_and_deleted_labels_are_not_guessed() {
    let (leaps, eop) = tables();
    let mut eph = eph(JplRelease::De441);
    let expired = leaps.coverage().1;
    eph.set_utc_tables(Some(leaps), Some(eop));
    assert!(matches!(
        eph.scales_from_utc(expired),
        Err(Error::LeapSecondsOutOfCoverage)
    ));
    eph.set_allow_utc_out_of_range_estimate(true);
    let value = eph.scales_from_utc(expired).unwrap();
    assert_eq!(
        value.source,
        UtcTimeSource::EstimatedDeltaT(UtcEstimateReason::LeapSecondsOutOfCoverage)
    );
    assert_eq!(value.tai, None);

    let negative =
        LeapSeconds::from_iers_list(&LEAPS.replace("3692217600 37", "3692217600 35")).unwrap();
    eph.set_utc_tables(Some(Arc::new(negative)), None);
    let deleted = utc(2016, 12, 31, 23, 59, 59.0);
    assert!(matches!(
        eph.utc_to_ut1(deleted),
        Err(Error::InvalidUtcDateTime)
    ));
    assert!(matches!(
        eph.ut1_to_utc(deleted.estimated_ut1().unwrap()),
        Err(Error::InvalidUtcDateTime)
    ));
}

#[test]
#[ignore = "requires the separately compiled Taiyin time-scales oracle"]
fn utc_estimate_matches_taiyin_delta_t_path() {
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let mut de441 = eph(JplRelease::De441);
    let mut de442 = eph(JplRelease::De442);
    de441.set_allow_utc_out_of_range_estimate(true);
    de442.set_allow_utc_out_of_range_estimate(true);
    let mut cases = Vec::new();
    let mut input = String::new();
    // Both libraries use Gregorian civil labels after the 1582 reform.
    for year in [
        1600, 1800, 1949, 1950, 1952, 1953, 1969, 1972, 2000, 2050, 2051,
    ] {
        for (m, d, h, min, s) in [
            (1, 1, 0, 0, 0.0),
            (6, 18, 12, 24, 2.75),
            (12, 31, 23, 59, 59.5),
        ] {
            for (family, eph) in [(441, &de441), (0, &de442)] {
                writeln!(input, "{family} {year} {m} {d} {h} {min} {s}").unwrap();
                cases.push(eph.scales_from_utc(utc(year, m, d, h, min, s)).unwrap());
            }
        }
    }
    let mut child = Command::new(
        std::env::var_os("RUST_EPH_TIME_SCALES_ORACLE").expect("set RUST_EPH_TIME_SCALES_ORACLE"),
    )
    .arg("--estimate")
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let send = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    send.join().unwrap().unwrap();
    assert!(output.status.success(), "{}", output.status);
    let out = String::from_utf8(output.stdout).unwrap();
    assert_eq!(out.lines().count(), cases.len());
    let mut max = 0.0_f64;
    for (case, row) in cases.iter().zip(out.lines()) {
        let fields: Vec<_> = row.split_whitespace().collect();
        assert_eq!(fields.len(), 7);
        for (i, value) in [case.ut1, case.tt, case.tdb].iter().enumerate() {
            let expected = JulianDate::from_parts(
                fields[i * 2].parse().unwrap(),
                fields[i * 2 + 1].parse().unwrap(),
            )
            .unwrap();
            let difference = value.seconds_since(expected).abs();
            assert!(difference < 1e-8, "{case:?} vs {expected:?}");
            max = max.max(difference);
        }
        assert!((case.delta_t_seconds - fields[6].parse::<f64>().unwrap()).abs() < 1e-9);
        assert_eq!(case.tai, None);
        assert_eq!(
            case.source,
            UtcTimeSource::EstimatedDeltaT(UtcEstimateReason::MissingEopTable)
        );
    }
    println!(
        "{} estimates, max UT1/TT/TDB difference {max:.3e} s",
        cases.len()
    );
}

#[test]
#[ignore = "requires the separately built Taiyin time-scales oracle"]
fn historical_delta_t_matches_taiyin_for_split_ut1() {
    use crate::time::january_first;
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let mut profiles = vec![(441, eph(JplRelease::De441)), (442, eph(JplRelease::De442))];
    for (family, name) in [
        (200, "de200"),
        (245, "de245"),
        (403, "de403"),
        (404, "de404"),
        (405, "de405"),
        (406, "de406"),
        (421, "de421"),
        (422, "de422"),
        (430, "de430"),
        (431, "de431"),
        (441, "de441"),
        (442, "de442"),
        (0, "unadjusted"),
    ] {
        // Start from DE441 to also exercise explicit unadjusted selection.
        let mut instance = eph(JplRelease::De441);
        instance.set_tidal_acceleration(name).unwrap();
        profiles.push((family, instance));
    }
    let mut input = String::new();
    let mut cases = Vec::new();
    let years = [
        -13000, -4000, -1000, -821, -820, -800, -770, -721, -720, -719, 0, 400, 1000, 1582, 1700,
        1800, 1900, 1949, 1950, 1951, 1952, 1953, 1954, 1962, 2000, 2050, 2051, 2200,
    ];
    for year in years {
        let jan1 = JulianDate::from_parts(january_first(year) - 1, 0.5).unwrap();
        for seconds in [-86400.0, -1.0, 0.0, 1.0, 60.0 * 86400.0, 180.0 * 86400.0] {
            let ut1 = jan1.add_seconds(seconds).unwrap();
            let (day, fraction) = ut1.parts();
            for (family, eph) in &profiles {
                writeln!(input, "{family} {day} {fraction:.17}").unwrap();
                cases.push((ut1, *family, eph.delta_t_seconds(ut1)));
            }
        }
    }
    let mut child = Command::new(
        std::env::var_os("RUST_EPH_TIME_SCALES_ORACLE").expect("set RUST_EPH_TIME_SCALES_ORACLE"),
    )
    .arg("--delta-t-ut1")
    .stdin(Stdio::piped())
    .stdout(Stdio::piped())
    .spawn()
    .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let send = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    send.join().unwrap().unwrap();
    assert!(output.status.success(), "{}", output.status);
    let out = String::from_utf8(output.stdout).unwrap();
    assert_eq!(out.lines().count(), cases.len());
    let mut max = 0.0_f64;
    for ((ut1, family, rust), row) in cases.iter().zip(out.lines()) {
        let cpp: f64 = row.parse().unwrap();
        let difference = (cpp - rust).abs();
        assert!(difference < 1e-8, "{ut1:?}, {family}: {cpp} vs {rust}");
        max = max.max(difference);
    }
    println!("{} estimates, max ΔT difference {max:.3e} s", cases.len());
}

#[test]
#[ignore = "requires the separately built Taiyin time-scales oracle"]
fn tdb_models_match_taiyin_at_split_epochs() {
    use crate::{tdb_to_tt, tt_to_tdb, TdbModel};
    use std::fmt::Write as _;
    use std::io::Write as _;
    use std::process::{Command, Stdio};

    let mut input = String::new();
    let mut cases = Vec::new();
    // Remote epochs here check parity, not the physical accuracy of the series.
    for i in 0..=512 {
        let tt = JulianDate::from_parts(-3_000_000 + i * 21_000, 0.37123).unwrap();
        let (day, fraction) = tt.parts();
        for (id, model) in [(0, TdbModel::FastPeriodic), (1, TdbModel::SofaFull)] {
            writeln!(input, "{id} {day} {fraction:.17}").unwrap();
            cases.push((tt, model));
        }
    }
    let mut child = Command::new(std::env::var_os("RUST_EPH_TIME_SCALES_ORACLE").unwrap())
        .arg("--tdb")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let send = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let output = child.wait_with_output().unwrap();
    send.join().unwrap().unwrap();
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    assert_eq!(text.lines().count(), cases.len());
    let mut maximum = 0.0_f64;
    for ((tt, model), line) in cases.iter().zip(text.lines()) {
        let row: Vec<_> = line.split_whitespace().collect();
        let date = |i: usize| {
            JulianDate::from_parts(row[i].parse().unwrap(), row[i + 1].parse().unwrap()).unwrap()
        };
        let rust = tt_to_tdb(*tt, *model).unwrap();
        let difference = rust.seconds_since(date(1)).abs();
        maximum = maximum.max(difference);
        let inverse = tdb_to_tt(rust, *model).unwrap();
        assert!(difference < 1e-9 && inverse.seconds_since(date(3)).abs() < 1e-9);
        assert!(inverse.seconds_since(*tt).abs() < 1e-9);
    }
    println!(
        "{} TT/TDB pairs, max difference {maximum:.3e} s",
        cases.len()
    );
}
