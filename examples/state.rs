use std::error::Error;

use luna_ephemeris::{Ephemeris, JplRelease};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: state DE441.bsp TARGET_ID CENTER_ID TDB_SECONDS_PAST_J2000".into());
    }
    let mut eph = Ephemeris::load_spk(&args[0], JplRelease::De441)?;
    let state = eph.state(
        args[1].to_str().ok_or("invalid target")?.parse()?,
        args[2].to_str().ok_or("invalid center")?.parse()?,
        args[3].to_str().ok_or("invalid epoch")?.parse()?,
    )?;
    println!("position (km): {:?}", state.position_km);
    println!("velocity (km/s): {:?}", state.velocity_km_s);
    Ok(())
}
