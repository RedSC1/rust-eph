use rust_eph::{
    body_id, ApparentFrame, Ayanamsha, HeliacalExtinction, HeliacalModel, HouseSystem, JplRelease,
    JulianDate, NutationModel, PrecessionModel, Refraction,
};

#[test]
fn body_ids_distinguish_centers_barycenters_and_catalog_ids() {
    const EARTH: i32 = body_id::EARTH;
    assert_eq!(body_id::SSB, 0);
    assert_eq!(body_id::EMB, body_id::EARTH_MOON_BARYCENTER);
    assert_eq!((body_id::EMB, EARTH, body_id::MOON), (3, 399, 301));
    assert_eq!((body_id::MARS_BARYCENTER, body_id::MARS), (4, 499));
    assert_eq!(
        (body_id::JUPITER_BARYCENTER, body_id::JUPITER, body_id::IO),
        (5, 599, 501)
    );
    assert_eq!((body_id::CERES, body_id::CHIRON), (2_000_001, 20_002_060));
}

#[test]
fn shared_model_ids_round_trip_without_a_default_on_a_miss() {
    macro_rules! check {
        ($model:ident { $($id:literal => $variant:ident),+ $(,)? }) => {
            $(assert_eq!($model::$variant.taiyin_id(), $id);
              assert_eq!($model::from_taiyin_id($id), Some($model::$variant));)+
            for id in [-1, 999, 1000, 10_000] {
                assert_eq!($model::from_taiyin_id(id), None);
            }
        };
    }
    check!(PrecessionModel { 0 => Vondrak2011, 1 => Iau2006, 2 => Iau1976, 3 => Newcomb1895, 4 => Iau2000 });
    check!(NutationModel { 0 => Iau2000B, 1 => Iau2000A, 2 => Iau1980 });
    check!(ApparentFrame { 0 => Icrf, 1 => TrueEquatorOfDate, 2 => TrueEclipticOfDate });
    check!(HouseSystem { 0 => WholeSign, 1 => Equal, 2 => Porphyry, 3 => Placidus,
        4 => Koch, 5 => Regiomontanus, 6 => Campanus, 7 => Alcabitius, 8 => PolichPage,
        9 => Morinus, 10 => EqualMc, 11 => Vehlow, 12 => Sripati, 13 => Meridian });
    check!(HeliacalModel { 0 => Belokrylov2011, 1 => Schaefer1993 });

    for (id, variant) in [
        (0, Ayanamsha::FaganBradley),
        (1, Ayanamsha::Lahiri),
        (3, Ayanamsha::Raman),
        (5, Ayanamsha::Krishnamurti),
        (17, Ayanamsha::GalacticCenter0Sagittarius),
        (27, Ayanamsha::TrueChitra),
        (28, Ayanamsha::TrueRevati),
        (29, Ayanamsha::TruePushya),
        (35, Ayanamsha::TrueMula),
    ] {
        assert_eq!(variant.taiyin_id(), Some(id));
        assert_eq!(Ayanamsha::from_taiyin_id(id), Some(variant));
    }
    assert_eq!(Ayanamsha::from_taiyin_id(2), None);
    assert_eq!(
        Ayanamsha::ReferenceEpoch {
            reference_tt: JulianDate::from_jd(2_451_545.0).unwrap(),
            mean_offset_rad: 0.4,
        }
        .taiyin_id(),
        None
    );

    let pressure_hpa = 1013.0;
    let temperature_c = 15.0;
    let models = [
        Refraction::Bennett {
            pressure_hpa,
            temperature_c,
        },
        Refraction::Skyfield {
            pressure_hpa,
            temperature_c,
        },
        Refraction::Hybrid {
            pressure_hpa,
            temperature_c,
        },
        Refraction::AuerStandish {
            pressure_hpa,
            temperature_c,
        },
        Refraction::Sofa {
            pressure_hpa,
            temperature_c,
            relative_humidity_percent: 50.0,
            wavelength_micrometer: 0.55,
        },
    ];
    for (id, model) in (0..).zip(models) {
        assert_eq!(model.taiyin_id(), Some(id));
    }
    assert_eq!(Refraction::None.taiyin_id(), None);
    assert_eq!(HeliacalExtinction::Reference.taiyin_id(), Some(0));
    assert_eq!(HeliacalExtinction::Measured(0.25).taiyin_id(), None);
}

#[test]
fn de_release_numbers_are_not_container_ids() {
    assert_eq!(JplRelease::De441.de_number(), 441);
    assert_eq!(JplRelease::De442.de_number(), 442);
    assert_eq!(JplRelease::from_de_number(441), Some(JplRelease::De441));
    assert_eq!(JplRelease::from_de_number(442), Some(JplRelease::De442));
    assert_eq!(JplRelease::from_de_number(2), None);
}
