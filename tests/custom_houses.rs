use rust_eph::{
    register_house_system, CustomHouseInput, CustomHouseSystem, Error, HouseGeometry, HouseSystem,
};
use std::f64::consts::{FRAC_PI_6, TAU};
use std::sync::{Arc, Barrier};
use std::time::Duration;

fn shifted_equal(input: CustomHouseInput) -> Option<[f64; 12]> {
    Some(std::array::from_fn(|i| {
        (input.ascendant_rad + 0.1 + i as f64 * FRAC_PI_6).rem_euclid(TAU)
    }))
}

fn geometry() -> HouseGeometry {
    HouseGeometry::from_armc(2.0, 0.5, 0.4).unwrap()
}

#[test]
fn registry_lookup_retained_handle_and_longitude_placement() {
    let name = "shifted-equal-test";
    let model = register_house_system(name, shifted_equal).unwrap();
    assert_eq!(model.name(), name);
    assert!(matches!(
        register_house_system(name, |_| None),
        Err(Error::HouseSystemAlreadyRegistered(n)) if n == name
    ));
    let geometry = geometry();
    let chart = geometry.custom_houses(name).unwrap();
    assert_eq!(chart, model.houses(geometry).unwrap());
    assert_eq!(
        chart,
        CustomHouseSystem::from_name(name)
            .unwrap()
            .houses(geometry)
            .unwrap()
    );
    let builtin = geometry.houses(HouseSystem::Equal).unwrap();
    assert_eq!(chart.ascendant_rad, builtin.ascendant_rad);
    assert_eq!(chart.midheaven_rad, builtin.midheaven_rad);
    assert_eq!(chart.vertex_rad, builtin.vertex_rad);
    assert_eq!(chart.east_point_rad, builtin.east_point_rad);
    assert_eq!(chart.system_name.as_ref(), name);
    for (i, cusp) in chart.cusps_rad.into_iter().enumerate() {
        let start = chart.position_from_longitude(cusp).unwrap();
        assert_eq!(usize::from(start.house), i + 1);
        assert_eq!(start.fraction, 0.0);
        let middle = chart
            .position_from_longitude(cusp + FRAC_PI_6 * 0.5)
            .unwrap();
        assert_eq!(middle.house, start.house);
        assert!((middle.fraction - 0.5).abs() < 1e-13);
    }
}

#[test]
fn invalid_names_cusps_and_domain_do_not_fall_back() {
    let geometry = geometry();
    for name in ["", " ", " leading", "trailing\t"] {
        assert!(matches!(
            register_house_system(name, shifted_equal),
            Err(Error::InvalidHouseSystemName)
        ));
    }
    assert!(matches!(
        geometry.custom_houses("not-registered"),
        Err(Error::UnknownHouseSystem(_))
    ));
    register_house_system("no-solution-test", |_| None).unwrap();
    assert!(matches!(
        geometry.custom_houses("no-solution-test"),
        Err(Error::UndefinedCustomHouse(_))
    ));
    register_house_system("nonfinite-test", |_| Some([f64::NAN; 12])).unwrap();
    assert!(matches!(
        geometry.custom_houses("nonfinite-test"),
        Err(Error::InvalidCustomHouseCusps(_))
    ));
    // Like C++, the cusp query enforces finiteness; the distinct interpolation
    // operation also requires an ordered circuit.
    let repeated = register_house_system("repeated-cusps-test", |_| Some([1.0; 12]))
        .unwrap()
        .houses(geometry)
        .unwrap();
    assert!(matches!(
        repeated.position_from_longitude(1.0),
        Err(Error::InvalidCustomHouseCusps(_))
    ));
    assert!(matches!(
        repeated.position_from_longitude(f64::NAN),
        Err(Error::InvalidHouseInput)
    ));
    let polar = HouseGeometry::from_armc(2.0, 75_f64.to_radians(), 0.4).unwrap();
    assert!(matches!(
        polar.houses(HouseSystem::Placidus),
        Err(Error::UndefinedHouse(HouseSystem::Placidus))
    ));
}

#[test]
fn callbacks_may_reenter_registration_and_evaluate_concurrently() {
    let geometry = geometry();
    let barrier = Arc::new(Barrier::new(2));
    let (tx, rx) = std::sync::mpsc::channel();
    register_house_system("parallel-house-test", {
        let barrier = Arc::clone(&barrier);
        move |input| {
            tx.send(()).unwrap();
            barrier.wait();
            // Taking a write lock inside the callback would deadlock if a
            // caller kept even a read lock during evaluation.
            let _ = register_house_system("registration-inside-callback-test", shifted_equal);
            shifted_equal(input)
        }
    })
    .unwrap();
    let (done_tx, done_rx) = std::sync::mpsc::channel();
    let workers = std::array::from_fn::<_, 2, _>(|_| {
        let done_tx = done_tx.clone();
        std::thread::spawn(move || {
            let chart = geometry.custom_houses("parallel-house-test").unwrap();
            done_tx.send(()).unwrap();
            chart
        })
    });
    for _ in 0..2 {
        rx.recv_timeout(Duration::from_secs(5))
            .expect("both callbacks must enter concurrently");
    }
    // Verify completion without joining indefinitely if a lock regression
    // leaves both worker threads blocked inside registration.
    for _ in 0..2 {
        done_rx
            .recv_timeout(Duration::from_secs(5))
            .expect("callback reentry could not register a system");
    }
    let [a, b] = workers.map(|worker| worker.join().unwrap());
    assert_eq!(a, b);
    assert!(CustomHouseSystem::from_name("registration-inside-callback-test").is_ok());
}
