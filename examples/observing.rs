use rust_eph::{
    body_id, load_with_options, ApparentFrame, Ephemeris, FileType, JulianDate, LoadOptions,
    SmallBodyCatalog,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let usage = "usage: cargo run --release --example observing -- DE442_OPM2 STARS.tsc1 [SMALL_BODIES.tkc1]";
    let orbits = args.next().ok_or(usage)?;
    let stars = args.next().ok_or(usage)?;
    let small_bodies = args.next();
    if args.next().is_some() {
        return Err(usage.into());
    }

    let files = LoadOptions { id: Some("de442") };
    load_with_options(orbits, FileType::Opm2, files)?;
    load_with_options(stars, FileType::Tsc1, files)?;
    let mut eph = Ephemeris::from_source("de442")?;

    // A fixed TT date, so results do not depend on the system clock or EOP.
    let tt = JulianDate::from_parts(2_460_400, 0.5)?;
    let frame = ApparentFrame::TrueEquatorOfDate;
    let mars = eph.apparent_tt_in_frame(body_id::MARS_BARYCENTER, tt, frame)?;
    let spica = eph.star("角宿一")?;
    let spica = eph.star_apparent_tt(spica, tt, frame)?;
    for (name, place) in [("Mars system barycenter", mars), ("Spica", spica)] {
        println!(
            "{name}: RA = {:.8}°, Dec = {:.8}°",
            place.longitude_rad.to_degrees(),
            place.latitude_rad.to_degrees()
        );
    }

    let end = tt.add_seconds(30.0 * 86_400.0)?;
    if let Some(solar) = eph.search_solar_eclipse_tt(tt, end)? {
        let (day, fraction) = solar.maximum.parts();
        println!(
            "Next global solar eclipse: {:?}, maximum at TT JD {day}+{fraction:.10}",
            solar.kind
        );
    } else {
        println!("No global solar eclipse in the search window");
    }

    if let Some(path) = small_bodies {
        let catalog = SmallBodyCatalog::load_tkc1(path)?;
        let ceres = catalog.find("(1) Ceres")?;
        let place = eph.small_body_apparent_tt(ceres, tt, frame)?;
        println!(
            "Ceres (TKC1): RA = {:.8}°, Dec = {:.8}°",
            place.longitude_rad.to_degrees(),
            place.latitude_rad.to_degrees()
        );
    }
    Ok(())
}
