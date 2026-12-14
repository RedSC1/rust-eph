use rust_eph::{register_house_system, CustomHouseInput, HouseGeometry};

// Illustrative cusp rule, not a named astrological house system.
fn my_house(input: CustomHouseInput) -> Option<[f64; 12]> {
    let first = input.ascendant_rad + 5_f64.to_radians();
    Some(std::array::from_fn(|i| {
        (first + (30.0 * i as f64).to_radians()).rem_euclid(std::f64::consts::TAU)
    }))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let system = register_house_system("my_house", my_house)?;
    let geometry = HouseGeometry::from_armc(
        120_f64.to_radians(),
        32_f64.to_radians(),
        23.44_f64.to_radians(),
    )?;
    let chart = system.houses(geometry)?;
    let place = chart.position_from_longitude(180_f64.to_radians())?;
    println!("{}: house {:.6}", system.name(), place.continuous());
    Ok(())
}
