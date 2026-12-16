use super::*;
use std::path::PathBuf;
use std::time::Instant;

fn delta(a: Option<JulianDate>, b: Option<JulianDate>) -> f64 {
    match (a, b) {
        (Some(a), Some(b)) => (a.seconds_since(b) * 1e3).abs(),
        (None, None) => 0.0,
        _ => panic!("changed contact presence: {a:?} vs {b:?}"),
    }
}

#[test]
#[ignore = "requires the DE442 OPM2 bundle"]
fn local_solar_station_peak_trial_on_opm2() {
    let path = PathBuf::from(std::env::var_os("LOCAL_SOLAR_OPM2").unwrap());
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "moon.opm2", "emb.opm2"].map(|name| path.join(name)),
        crate::JplRelease::De442,
    )
    .unwrap();
    for (name, lon, lat, h, start, end, precise) in [
        (
            "Dallas",
            -96.797_f64,
            32.7767_f64,
            131.0,
            2460405.0,
            2460413.0,
            false,
        ),
        (
            "Albuquerque",
            -106.65,
            35.08,
            1619.0,
            2460225.0,
            2460236.0,
            false,
        ),
        (
            "Sisimiut-fast",
            -53.67,
            66.94,
            20.0,
            2457090.0,
            2457103.0,
            false,
        ),
        (
            "Sisimiut-precise",
            -53.67,
            66.94,
            20.0,
            2457090.0,
            2457103.0,
            true,
        ),
        ("London", -0.1276, 51.5072, 0.0, 2460405.0, 2460800.0, false),
    ] {
        let start = JulianDate::from_jd(start).unwrap();
        let end = JulianDate::from_jd(end).unwrap();
        let site = GeodeticObserver::wgs84(lon.to_radians(), lat.to_radians(), h);
        let options = LocalEclipseVisibilityOptions {
            visibility: LocalEclipseVisibility::VisibleOnly,
            search_mode: if precise {
                VisibilitySearchMode::Precise
            } else {
                VisibilitySearchMode::Fast
            },
        };
        const REPS: usize = 80;
        const ROUNDS: usize = 8;
        let modes = [
            StationTrackMode::Exact,
            StationTrackMode::Peak,
            StationTrackMode::PeakAndContacts,
        ];
        let mut times = [[0.0; ROUNDS]; 3];
        let mut outcomes = [None; 3];
        for round in 0..=ROUNDS {
            for offset in 0..modes.len() {
                let mode = (round + offset) % modes.len();
                let before = Instant::now();
                for _ in 0..REPS {
                    outcomes[mode] = eph
                        .search_local_solar_eclipse_direction(
                            start,
                            end,
                            site,
                            false,
                            options,
                            false,
                            EclipseModels::default(),
                            EclipseSearchDirection::Next,
                            modes[mode],
                        )
                        .unwrap();
                }
                if round > 0 {
                    times[mode][round - 1] = before.elapsed().as_secs_f64() * 1e3 / REPS as f64;
                }
            }
        }
        let [Some(LocalSolarEclipseSearchMatch::Visible(a)), Some(LocalSolarEclipseSearchMatch::Visible(p)), Some(LocalSolarEclipseSearchMatch::Visible(b))] =
            outcomes
        else {
            panic!("missing visible eclipse: {name}")
        };
        assert_eq!(a.geometric.kind, b.geometric.kind, "{name}");
        assert_eq!(a.visible_maximum_kind, b.visible_maximum_kind, "{name}");
        assert_eq!(
            p.geometric.maximum, b.geometric.maximum,
            "contact pass changed peak: {name}"
        );
        assert_eq!(p.visible_maximum_kind, b.visible_maximum_kind, "{name}");
        if name == "Dallas" {
            let site = Site::new(site).unwrap();
            let maximum = a.geometric.maximum;
            let models = EclipseModels::default();
            let peak = refine_peak(&mut eph, &site, maximum, models, None)
                .unwrap()
                .unwrap();
            let short = crate::solar_eclipse::track::ApparentTrack::fit_with_half_span(
                peak.maximum,
                10.0,
                |tt| {
                    let ut1 = eph.tt_to_ut1(tt)?;
                    Ok(super::super::station_apparent_pair(&mut eph, &site, tt, ut1, None)?.0)
                },
            )
            .unwrap();
            assert!(contacts_from_station_track(&mut eph, &site, &peak, &short, models).is_none());
        }
        let peak = delta(Some(a.geometric.maximum), Some(b.geometric.maximum));
        let visible = delta(Some(a.visible_maximum), Some(b.visible_maximum))
            .max(delta(Some(p.visible_maximum), Some(b.visible_maximum)));
        let contacts_from = |reference: LocalSolarEclipseSearchResult| {
            let (c, d) = (reference.geometric.contacts, b.geometric.contacts);
            let (vc, vd) = (reference.visible_contacts, b.visible_contacts);
            [
                delta(Some(c.c1), Some(d.c1)),
                delta(c.c2, d.c2),
                delta(c.c3, d.c3),
                delta(Some(c.c4), Some(d.c4)),
                delta(vc.c1, vd.c1),
                delta(vc.c2, vd.c2),
                delta(vc.c3, vd.c3),
                delta(vc.c4, vd.c4),
            ]
            .into_iter()
            .fold(0.0_f64, f64::max)
        };
        let contact = contacts_from(a);
        let incremental = contacts_from(p);
        assert!(
            peak < 1.0 && contact < 1.0 && incremental < 1.0 && visible < 1.0,
            "{name}"
        );
        let [t0, t1, t2] = times.each_mut().map(|m| {
            m.sort_by(f64::total_cmp);
            (m[3] + m[4]) * 0.5
        });
        let (day, fraction) = b.geometric.maximum.parts();
        println!("{name} Rust exact/peak/contacts {t0:.6} {t1:.6} {t2:.6} ms; Δ ms peak={peak:.8} contacts={contact:.8} incremental={incremental:.8} visible={visible:.8}; trial TT={day} {fraction:.17}");
    }
}
