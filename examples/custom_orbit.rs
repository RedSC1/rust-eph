use rust_eph::{register_orbit, Ephemeris, Error, JulianDate};

const BODY: i32 = 900_001;
const CENTER: i32 = 0; // Solar-system barycenter.

fn position(tdb: JulianDate) -> Result<[f64; 3], Error> {
    let start = JulianDate::from_jd(2_451_545.0)?;
    let seconds = tdb.seconds_since(start);
    Ok([1000.0 + 2.0 * seconds, 0.0, 0.0])
}

fn velocity(_tdb: JulianDate) -> Result<[f64; 3], Error> {
    Ok([2.0, 0.0, 0.0])
}

fn main() -> Result<(), Error> {
    let start = JulianDate::from_jd(2_451_545.0)?;
    let end = start.add_seconds(86_400.0)?;
    register_orbit("demo", BODY, CENTER, (start, end), position, velocity)?;

    let mut eph = Ephemeris::from_source("demo")?;
    let tdb = start.add_seconds(60.0)?;
    let state = eph.state_tdb_jd(BODY, CENTER, tdb)?;
    println!("position: {:?} km", state.position_km);
    println!("velocity: {:?} km/s", state.velocity_km_s);
    Ok(())
}
