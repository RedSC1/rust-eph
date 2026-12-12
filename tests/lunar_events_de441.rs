use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::process::{Command, Stdio};

use luna_ephemeris::{
    ApparentFrame, Ephemeris, Error, JplRelease, JulianDate, LunarNode, LunarPhase, NutationModel,
    PrecessionModel,
};

const ECLIPTIC: ApparentFrame = ApparentFrame::TrueEclipticOfDate;
const ARCSEC_PER_RAD: f64 = 180.0 * 3600.0 / PI;

#[derive(Clone, Copy, Debug)]
enum Event {
    Sun(f64),
    Moon(f64),
    Phase(LunarPhase),
    Node(LunarNode),
}

impl Event {
    fn code(self) -> (char, f64) {
        match self {
            Self::Sun(x) => ('S', x),
            Self::Moon(x) => ('M', x),
            Self::Phase(phase) => (
                'P',
                match phase {
                    LunarPhase::NewMoon => 0.0,
                    LunarPhase::FirstQuarter => FRAC_PI_2,
                    LunarPhase::FullMoon => PI,
                    LunarPhase::LastQuarter => 3.0 * FRAC_PI_2,
                },
            ),
            Self::Node(node) => (
                'N',
                if node == LunarNode::Ascending {
                    1.0
                } else {
                    -1.0
                },
            ),
        }
    }

    fn search(
        self,
        eph: &mut Ephemeris,
        start: JulianDate,
        end: JulianDate,
        ut: bool,
    ) -> Result<Option<JulianDate>, Error> {
        match (self, ut) {
            (Self::Sun(x), false) => eph.search_solar_longitude_tt(start, end, x),
            (Self::Sun(x), true) => eph.search_solar_longitude_ut1(start, end, x),
            (Self::Moon(x), false) => eph.search_moon_longitude_tt(start, end, x),
            (Self::Moon(x), true) => eph.search_moon_longitude_ut1(start, end, x),
            (Self::Phase(p), false) => eph.search_lunar_phase_tt(start, end, p),
            (Self::Phase(p), true) => eph.search_lunar_phase_ut1(start, end, p),
            (Self::Node(n), false) => eph.search_lunar_node_tt(start, end, n),
            (Self::Node(n), true) => eph.search_lunar_node_ut1(start, end, n),
        }
    }

    fn residual(self, eph: &mut Ephemeris, t: JulianDate, ut: bool) -> f64 {
        let tt = if ut { eph.ut1_to_tt(t).unwrap() } else { t };
        let sun = |eph: &mut Ephemeris| {
            eph.apparent_tt_in_frame(10, tt, ECLIPTIC)
                .unwrap()
                .longitude_rad
        };
        let moon = |eph: &mut Ephemeris| eph.apparent_tt_in_frame(301, tt, ECLIPTIC).unwrap();
        match self {
            Self::Sun(x) => signed(sun(eph) - x),
            Self::Moon(x) => signed(moon(eph).longitude_rad - x),
            Self::Phase(_) => signed(moon(eph).longitude_rad - sun(eph) - self.code().1),
            Self::Node(_) => self.code().1 * moon(eph).latitude_rad,
        }
    }
}

fn signed(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

fn at(day: i64, fraction: f64) -> JulianDate {
    JulianDate::from_parts(day, fraction).unwrap()
}

fn shift_days(t: JulianDate, days: f64) -> JulianDate {
    t.add_seconds(days * 86_400.0).unwrap()
}

fn data_path() -> std::ffi::OsString {
    std::env::var_os("DE441_BSP").expect("set DE441_BSP")
}

#[derive(Clone, Copy)]
struct Query {
    orientation: usize,
    ut: bool,
    start: JulianDate,
    end: JulianDate,
    event: Event,
}

impl Query {
    fn line(&self, out: &mut String, coverage_probe: bool) {
        let (a, af) = self.start.parts();
        let (b, bf) = self.end.parts();
        let (event, target) = self.event.code();
        let event = if coverage_probe { 'C' } else { event };
        let scale = if self.ut { 'U' } else { 'T' };
        writeln!(
            out,
            "{event} {scale} {} {a} {af:.17e} {b} {bf:.17e} {target:.17e}",
            self.orientation
        )
        .unwrap();
    }
}

fn oracle(queries: &[Query], coverage_probe: bool) -> Vec<[f64; 4]> {
    let mut input = String::new();
    for q in queries {
        q.line(&mut input, coverage_probe);
    }
    let mut proc =
        Command::new(std::env::var_os("LUNA_EVENT_ORACLE").expect("set LUNA_EVENT_ORACLE"))
            .arg(data_path())
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
    let mut stdin = proc.stdin.take().unwrap();
    let writer = std::thread::spawn(move || stdin.write_all(input.as_bytes()));
    let result = proc.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}: {}",
        result.status,
        String::from_utf8_lossy(&result.stderr)
    );
    writer.join().unwrap().unwrap();
    let rows: Vec<_> = std::str::from_utf8(&result.stdout)
        .unwrap()
        .lines()
        .map(|r| {
            let v: Vec<f64> = r.split_whitespace().map(|s| s.parse().unwrap()).collect();
            <[f64; 4]>::try_from(v).unwrap()
        })
        .collect();
    assert_eq!(rows.len(), queries.len());
    rows
}

#[test]
#[ignore = "requires the full DE441 BSP and the separately built C++ event oracle"]
fn same_de441_matches_taiyin_for_crossings_phases_and_nodes() {
    let mut eph = Ephemeris::load_spk(data_path(), JplRelease::De441).unwrap();
    let date = [
        (0, at(-3_025_000, 0.95)),
        (0, at(1_400_000, 0.5)),
        (0, at(2_451_545, 0.0)),
        (0, at(2_460_388, 0.5)),
        (0, at(7_900_000, 0.1)),
        (1, at(2_460_388, 0.5)),
    ];
    let events = [
        Event::Sun(0.0),
        Event::Sun(FRAC_PI_2),
        Event::Sun(359.999_f64.to_radians()),
        Event::Moon(0.0),
        Event::Moon(117.23_f64.to_radians()),
        Event::Moon(359.999_f64.to_radians()),
        Event::Phase(LunarPhase::NewMoon),
        Event::Phase(LunarPhase::FirstQuarter),
        Event::Phase(LunarPhase::FullMoon),
        Event::Phase(LunarPhase::LastQuarter),
        Event::Node(LunarNode::Ascending),
        Event::Node(LunarNode::Descending),
    ];
    let mut queries = Vec::new();
    for (orientation, start) in date {
        for ut in [false, true] {
            for event in events {
                let days = if matches!(event, Event::Sun(_)) {
                    370.0
                } else {
                    35.0
                };
                queries.push(Query {
                    orientation,
                    ut,
                    start,
                    end: shift_days(start, days),
                    event,
                });
            }
        }
    }
    // A valid short window without the Sun covering the requested longitude.
    let none_at = at(2_460_388, 0.5);
    queries.push(Query {
        orientation: 0,
        ut: false,
        start: none_at,
        end: shift_days(none_at, 1.0),
        event: Event::Sun(PI),
    });
    let (mut worst, mut rust_residual, mut cpp_residual) = ([0.0_f64; 4], 0.0_f64, 0.0_f64);
    for (q, row) in queries.iter().zip(oracle(&queries, false)) {
        if q.orientation == 1 {
            eph.set_precession_model(PrecessionModel::Iau2006);
            eph.set_nutation_model(NutationModel::Iau2000A);
        } else {
            eph.set_precession_model(PrecessionModel::Vondrak2011);
            eph.set_nutation_model(NutationModel::Iau2000B);
        }
        let actual = q
            .event
            .search(&mut eph, q.start, q.end, q.ut)
            .unwrap_or_else(|e| panic!("{:?} {} {:?}: {e}", q.event, q.ut, q.start));
        assert_eq!(
            row[0], 0.0,
            "{:?} {} {:?}: reference {row:?}",
            q.event, q.ut, q.start
        );
        assert_eq!(actual.is_some(), row[1] > 0.0);
        if let Some(t) = actual {
            assert!(t > q.start && t <= q.end);
            if t < q.end {
                let after = t.add_seconds(60.0).unwrap();
                let later = if after < q.end { after } else { q.end };
                assert!(
                    q.event.search(&mut eph, t, later, q.ut).unwrap().is_none(),
                    "{:?} repeated the root at {t:?}",
                    q.event,
                );
            }
            let diff = (t.seconds_since(q.start) - row[2]).abs();
            let i = match q.event {
                Event::Sun(_) => 0,
                Event::Moon(_) => 1,
                Event::Phase(_) => 2,
                Event::Node(_) => 3,
            };
            worst[i] = worst[i].max(diff);
            let residual = q.event.residual(&mut eph, t, q.ut).abs() * ARCSEC_PER_RAD;
            rust_residual = rust_residual.max(residual);
            cpp_residual = cpp_residual.max(row[3].abs() * ARCSEC_PER_RAD);
            assert!(
                diff < 0.002,
                "{:?} {} {:?}: {diff:.6} s; {row:?}",
                q.event,
                q.ut,
                q.start
            );
            assert!(
                residual < 0.001,
                "{:?} {:?}: {residual:.6} arcsec",
                q.event,
                t
            );
        }
    }
    let [s, m, p, n] = worst;
    println!("{} queries, max time difference in seconds: solar={s:.9}, lunar={m:.9}, phase={p:.9}, node={n:.9}; max residual Luna={rust_residual:.9} and C++={cpp_residual:.9} arcsec", queries.len());
}

#[test]
#[ignore = "requires the full DE441 BSP"]
fn wraps_and_exact_window_endpoints_on_de441() {
    let mut eph = Ephemeris::load_spk(data_path(), JplRelease::De441).unwrap();
    let start = at(2_460_388, 0.5);
    for (body, event, days) in [(10, Event::Sun(0.0), 7.0), (301, Event::Moon(0.0), 32.0)] {
        let end = shift_days(start, days);
        let crossing = event.search(&mut eph, start, end, false).unwrap().unwrap();
        let lon = |eph: &mut Ephemeris, t| {
            eph.apparent_tt_in_frame(body, t, ECLIPTIC)
                .unwrap()
                .longitude_rad
        };
        assert!(lon(&mut eph, crossing.add_seconds(-1.0).unwrap()).to_degrees() > 359.99);
        assert!(lon(&mut eph, crossing.add_seconds(1.0).unwrap()).to_degrees() < 0.01);
        assert!(event
            .search(
                &mut eph,
                crossing,
                crossing.add_seconds(60.0).unwrap(),
                false
            )
            .unwrap()
            .is_none());
        let long = lon(&mut eph, crossing);
        let exact = if body == 10 {
            Event::Sun(long)
        } else {
            Event::Moon(long)
        };
        assert_eq!(
            exact
                .search(
                    &mut eph,
                    crossing.add_seconds(-60.0).unwrap(),
                    crossing,
                    false
                )
                .unwrap(),
            Some(crossing)
        );
        assert_eq!(
            exact
                .search(
                    &mut eph,
                    crossing,
                    crossing.add_seconds(60.0).unwrap(),
                    false
                )
                .unwrap(),
            None
        );
        let ut = eph.tt_to_ut1(crossing).unwrap();
        let long_ut = eph
            .apparent_ut1_in_frame(body, ut, ECLIPTIC)
            .unwrap()
            .longitude_rad;
        let exact_ut = if body == 10 {
            Event::Sun(long_ut)
        } else {
            Event::Moon(long_ut)
        };
        assert_eq!(
            exact_ut
                .search(&mut eph, ut.add_seconds(-60.0).unwrap(), ut, true)
                .unwrap(),
            Some(ut)
        );
        assert_eq!(
            exact_ut
                .search(&mut eph, ut, ut.add_seconds(60.0).unwrap(), true)
                .unwrap(),
            None
        );
    }
    assert!(matches!(
        eph.search_moon_longitude_tt(start, start, 0.0),
        Err(Error::InvalidSearchInterval)
    ));
    assert!(matches!(
        eph.search_solar_longitude_ut1(start, shift_days(start, 1.0), f64::NAN),
        Err(Error::InvalidEventLongitude)
    ));
}

#[test]
#[ignore = "requires the full DE441 BSP and the separately built C++ event oracle"]
fn de441_coverage_errors_are_not_no_event_and_in_bounds_endpoints_work() {
    let mut eph = Ephemeris::load_spk(data_path(), JplRelease::De441).unwrap();
    let j2000 = at(2_451_545, 0.0);
    // BSP header start, expressed as seconds relative to J2000. The solar
    // emission time is not covered for the first few minutes of reception.
    let bsp_start = j2000.add_seconds(-479_654_827_200.0).unwrap();
    let mut invalid = bsp_start.add_seconds(100.0).unwrap();
    let mut valid = bsp_start.add_seconds(900.0).unwrap();
    let longitude = |eph: &mut Ephemeris, t| {
        eph.apparent_tt_in_frame(10, t, ECLIPTIC)
            .map(|p| p.longitude_rad)
    };
    assert!(matches!(
        longitude(&mut eph, invalid),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(longitude(&mut eph, valid).is_ok());
    while valid.seconds_since(invalid) > 0.25 {
        let mid = invalid
            .add_seconds(0.5 * valid.seconds_since(invalid))
            .unwrap();
        match longitude(&mut eph, mid) {
            Ok(_) => valid = mid,
            Err(Error::OutOfCoverage(10)) => invalid = mid,
            other => panic!("unexpected coverage behavior: {other:?}"),
        }
    }
    let start = valid;
    let end = valid.add_seconds(1.0).unwrap();
    let target = longitude(&mut eph, end).unwrap();
    assert_eq!(
        eph.search_solar_longitude_tt(start, end, target).unwrap(),
        Some(end)
    );
    assert!(eph.apparent_longitude_rate_tt(10, start).is_ok());
    assert!(matches!(
        eph.apparent_longitude_rate_differential_tt(10, start),
        Err(Error::OutOfCoverage(10))
    ));
    assert!(matches!(
        eph.search_solar_longitude_tt(invalid, end, target),
        Err(Error::OutOfCoverage(10))
    ));
    let before = Query {
        orientation: 0,
        ut: false,
        start: invalid,
        end,
        event: Event::Sun(target),
    };

    // Find the upper bound of the usable apparent coverage, without assuming
    // the emitted and received states share an identical endpoint.
    let mut lo = at(7_900_000, 0.0);
    let mut hi = at(9_000_000, 0.0);
    assert!(longitude(&mut eph, lo).is_ok());
    assert!(matches!(
        longitude(&mut eph, hi),
        Err(Error::OutOfCoverage(_))
    ));
    while hi.seconds_since(lo) > 0.25 {
        let t = lo.add_seconds(0.5 * hi.seconds_since(lo)).unwrap();
        match longitude(&mut eph, t) {
            Ok(_) => lo = t,
            Err(Error::OutOfCoverage(_)) => hi = t,
            other => panic!("unexpected coverage behavior at upper end: {other:?}"),
        }
    }
    let late = longitude(&mut eph, lo).unwrap();
    let from = lo.add_seconds(-1.0).unwrap();
    assert_eq!(
        eph.search_solar_longitude_tt(from, lo, late).unwrap(),
        Some(lo)
    );
    assert!(matches!(
        eph.search_solar_longitude_tt(from, hi, late + 0.01),
        Err(Error::OutOfCoverage(_))
    ));
    let after = Query {
        orientation: 0,
        ut: false,
        start: from,
        end: hi,
        event: Event::Sun(late + 0.01),
    };
    let rows = oracle(&[before, after], true);
    assert!(
        rows.iter().all(|r| r[0] < 0.0 && r[1] == 0.0),
        "raw C++ positions should also reject these endpoints: {rows:?}"
    );
}
