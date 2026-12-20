use rust_eph::{register_semi_analytic, EclipseModels, Ephemeris, JulianDate, SolarEclipseMapEdge};

#[test]
fn one_sided_polar_core_paths_have_finite_width_and_closed_horizon() {
    let id = "one-sided-solar-core-regression";
    register_semi_analytic(id).unwrap();
    let mut eph = Ephemeris::from_source(id).unwrap();
    let models = EclipseModels::default();
    // C++ continuous circular-core width and polygon counts, using the
    // same builtin ephemeris and mean lunar radius. The solar altitude at
    // greatest eclipse ranges from 1.46 to 10.79 degrees.
    let cases = [
        (2519322.4432441462, 934.82521926, 1108),
        (2488492.5947409789, 929.94382876, 1254),
        (2452790.6731767179, 1223.41119646, 1594),
        (2467674.3504570718, 999.30715238, 1314),
        (2395057.9229222159, 1188.26742314, 1537),
        (2495580.1111313635, 1303.24862819, 1695),
        (2512412.1760995192, 1265.83992082, 1616),
        (2516222.4378488041, 1547.92965890, 1945),
        (2405806.9677418577, 1570.63757983, 2019),
        (2522984.4312818532, 1527.27968218, 1667),
        (2522807.7739245317, 1771.44060566, 2206),
    ];
    for (jd, expected, polygon_count) in cases {
        let eclipse = eph
            .solve_solar_eclipse_at_tt_with_models(JulianDate::from_jd(jd).unwrap(), models)
            .unwrap()
            .unwrap();
        let peak = eclipse.maximum;
        let row = eph.solar_eclipse_route_row_tt(peak, models).unwrap();
        let width = row.path_width_km.unwrap();
        assert!(
            (width - expected).abs() < 0.005,
            "{jd}: {width} vs {expected}"
        );
        assert_ne!(row.north_limit.is_some(), row.south_limit.is_some());
        let batch = eph
            .solar_eclipse_route_rows_tt(
                peak.add_seconds(-30.0).unwrap(),
                peak.add_seconds(30.0).unwrap(),
                0.5,
                models,
            )
            .unwrap();
        assert_eq!(batch.len(), 3);
        assert!((batch[1].path_width_km.unwrap() - width).abs() < 0.002);
        assert!(batch
            .iter()
            .all(|r| r.path_width_km.is_some_and(f64::is_finite)));

        let product = eph
            .solar_eclipse_map_product_tt(peak, 256, models)
            .unwrap()
            .unwrap();
        let path = &product.map.path;
        assert_ne!(path.north_limit.is_empty(), path.south_limit.is_empty());
        let core = product.map.core.as_ref().unwrap();
        assert_eq!(core.vertices.len(), polygon_count);
        let first = core.vertices.first().unwrap().point;
        let last = core.vertices.last().unwrap();
        assert!(last.is_closing_vertex);
        assert_eq!(first.latitude_deg, last.point.latitude_deg);
        assert_eq!(first.longitude_deg, last.point.longitude_deg);
        if path.north_limit.is_empty() {
            assert!(product.core_end_horizon.is_empty());
            assert!(product.core_begin_horizon.len() >= 2);
        } else {
            assert!(product.core_begin_horizon.is_empty());
            assert!(product.core_end_horizon.len() >= 2);
        }
        // Guard against the spurious >1000 km connector created by
        // closing the old, truncated C1–C4 limit.
        for pair in core.vertices.windows(2) {
            let cap = |edge| {
                matches!(
                    edge,
                    SolarEclipseMapEdge::BeginHorizon | SolarEclipseMapEdge::EndHorizon
                )
            };
            if !cap(pair[0].edge) && !cap(pair[1].edge) {
                continue;
            }
            let (a, b) = (pair[0].point, pair[1].point);
            let dy = ((b.latitude_deg - a.latitude_deg).to_radians() / 2.0).sin();
            let dx = ((b.longitude_deg - a.longitude_deg).to_radians() / 2.0).sin();
            let hav = dy * dy
                + a.latitude_deg.to_radians().cos() * b.latitude_deg.to_radians().cos() * dx * dx;
            assert!(
                hav < (0.25_f64.to_radians().sin()).powi(2),
                "discontinuous horizon at {jd}"
            );
        }
    }
}
