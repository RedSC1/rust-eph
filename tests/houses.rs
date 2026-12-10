use luna_ephemeris::{Error, HouseGeometry, HouseSystem::*};

fn d(x: f64) -> f64 {
    x.to_radians()
}

#[test]
fn exact_cusps_round_trip_and_seam_belongs_to_house_one() {
    let g = HouseGeometry::from_armc(d(50.0), d(35.0), d(23.4)).unwrap();
    for s in [
        WholeSign,
        Equal,
        Porphyry,
        Placidus,
        Koch,
        Regiomontanus,
        Campanus,
        Alcabitius,
        PolichPage,
        Morinus,
        EqualMc,
        Vehlow,
        Sripati,
        Meridian,
    ] {
        let chart = g.houses(s).unwrap();
        for (i, lon) in chart.cusps_rad.into_iter().enumerate() {
            let arc = chart.position_from_longitude(lon).unwrap();
            assert_eq!((arc.house, arc.fraction), (i as u8 + 1, 0.0), "{s:?}");
            if s.supports_geometric_position() {
                let geometrical = g.geometric_position(s, lon, 0.0).unwrap();
                if s == Placidus {
                    // Its cusp is itself an iterative solution. Keep the
                    // geometric boundary strict rather than snapping nearby points.
                    let error =
                        (geometrical.continuous() - (i + 1) as f64 + 6.0).rem_euclid(12.0) - 6.0;
                    assert!(error.abs() < 1e-8, "{s:?}: {geometrical:?}");
                } else {
                    assert_eq!(geometrical.house, i as u8 + 1, "{s:?}, cusp {}", i + 1);
                    assert!(geometrical.fraction < 1e-8, "{s:?}: {geometrical:?}");
                }
            }
        }
        let cusp_1 = chart.cusps_rad[0];
        assert_eq!(
            chart.position_from_longitude(cusp_1 - 1e-8).unwrap().house,
            12
        );
        assert_eq!(
            chart.position_from_longitude(cusp_1 + 1e-8).unwrap().house,
            1
        );
    }
}

#[test]
fn polar_circle_is_not_a_request_for_porphyry() {
    let g = HouseGeometry::from_armc(d(90.0), d(76.0), d(23.44)).unwrap();
    for s in [Placidus, Koch] {
        assert!(matches!(g.houses(s), Err(Error::UndefinedHouse(system)) if system == s));
    }
    assert!(matches!(
        g.geometric_position(Koch, d(185.0), 0.0),
        Err(Error::UndefinedHouse(Koch))
    ));
    assert_eq!(g.houses(Porphyry).unwrap().system, Porphyry);
    assert_eq!(g.houses(Morinus).unwrap().system, Morinus);
    assert!(matches!(
        g.geometric_position(Equal, d(185.0), 0.0),
        Err(Error::UnsupportedGeometricHouse(Equal))
    ));
    assert!(matches!(
        HouseGeometry::from_armc(0.0, d(90.0), d(23.44)),
        Err(Error::InvalidHouseInput)
    ));
    // At this latitude/ARMC the Regiomontanus house-2 circle coincides with
    // the ecliptic: its cusp longitude is genuinely underdetermined.
    let eps = d(23.44);
    let lat = (1.0 / (eps.tan() * d(30.0).cos())).atan();
    let coincident = HouseGeometry::from_armc(d(240.0), lat, eps).unwrap();
    assert!(matches!(
        coincident.houses(Regiomontanus),
        Err(Error::UndefinedHouse(Regiomontanus))
    ));
}

#[test]
fn geometric_placement_is_not_cusp_arc_interpolation() {
    let g = HouseGeometry::from_armc(d(50.0), d(35.0), d(23.4)).unwrap();
    let lon = d(147.019089355885);
    assert_eq!(
        g.geometric_position(Placidus, lon, d(5.0)).unwrap().house,
        12
    );
    assert_eq!(
        g.houses(Placidus)
            .unwrap()
            .position_from_longitude(lon)
            .unwrap()
            .house,
        1
    );

    let morinus = HouseGeometry::from_armc(0.0, d(35.0), d(23.44)).unwrap();
    let first = morinus
        .geometric_position(Morinus, d(15.0), d(30.0))
        .unwrap();
    let second = morinus
        .geometric_position(Morinus, d(15.0), d(-30.0))
        .unwrap();
    assert_eq!(first, second);
    assert!((first.continuous() - 10.542681).abs() < 1e-6);
}
