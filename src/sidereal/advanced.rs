//! Explicit Taiyin sidereal frame, precession policy and six-coordinate output.

use super::*;
use crate::apparent::{annual_aberration, rotate_state, Deflector};
use crate::frames::OfDateRotations;
use crate::{HouseRates, PositionOptions, SphericalState, State};

const ZERO: Matrix = [[0.0; 3]; 3];
const RATE_STEP_DAYS: f64 = 0.001;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SiderealEpoch {
    Tt(JulianDate),
    Ut1(JulianDate),
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum SiderealPlane {
    /// Traditional ecliptic of date, or the projection carried by `Ayanamsha`.
    #[default]
    FromAyanamsha,
    /// Fixed mean ecliptic of J2000, with the selected ayanamsha at J2000.
    J2000Ecliptic,
    /// Fixed mean ecliptic and ayanamsha at the supplied epoch (ECL_T0).
    ReferenceEcliptic(SiderealEpoch),
    /// Invariable plane with its longitude origin tied to the supplied epoch.
    SolarSystemPlane(SiderealEpoch),
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum SiderealPrecessionPolicy {
    /// Use the instance's frame and compensate the historical anchor to it.
    #[default]
    Compensated,
    /// Use the instance's frame and the unadjusted tabulated anchor offset.
    RawReferenceOffset,
    /// Use the ayanamsha's own historical model where that model is defined.
    ReferencePrecession,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiderealDefinition {
    pub ayanamsha: Ayanamsha,
    pub plane: SiderealPlane,
    pub precession: SiderealPrecessionPolicy,
}

impl SiderealDefinition {
    pub fn new(ayanamsha: Ayanamsha) -> Self {
        Self {
            ayanamsha,
            plane: SiderealPlane::default(),
            precession: SiderealPrecessionPolicy::default(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum SiderealAxes {
    #[default]
    Zodiac,
    /// As with Taiyin's EQUATORIAL flag, this is tropical, without a zodiac shift.
    TrueEquator,
    /// Tropical mean equator and equinox of the observation date.
    MeanEquator,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SiderealFrame {
    MeanEclipticOfDate,
    ReferenceEcliptic,
    SolarSystemPlane,
    J2000Ecliptic,
    TrueEquatorOfDate,
    MeanEquatorOfDate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiderealCoordinates {
    pub frame: SiderealFrame,
    /// Cartesian position and velocity in km and km/s, including the motion of the output axes.
    pub state: State,
    pub light_time_seconds: f64,
}

impl SiderealCoordinates {
    pub fn spherical(self) -> Result<SphericalState, Error> {
        self.state.spherical()
    }
}

#[derive(Clone, Copy)]
struct Zodiac {
    ayanamsha: Ayanamsha,
    frame: SiderealFrame,
    fixed_epoch: Option<JulianDate>,
    model: PrecessionModel,
    policy: SiderealPrecessionPolicy,
}

impl Zodiac {
    fn new(eph: &Ephemeris, definition: SiderealDefinition) -> Result<Self, Error> {
        let tt = |epoch| match epoch {
            SiderealEpoch::Tt(t) => Ok(t),
            SiderealEpoch::Ut1(t) => eph.ut1_to_tt(t),
        };
        let model = match (definition.precession, definition.ayanamsha.anchor()) {
            (SiderealPrecessionPolicy::ReferencePrecession, Anchor::Epoch(anchor)) => {
                anchor.historical_model.unwrap_or(eph.precession_model())
            }
            _ => eph.precession_model(),
        };
        let (frame, fixed_epoch) = match definition.plane {
            SiderealPlane::J2000Ecliptic => (
                SiderealFrame::J2000Ecliptic,
                Some(JulianDate::from_parts(2451545, 0.0)?),
            ),
            SiderealPlane::ReferenceEcliptic(epoch) => {
                (SiderealFrame::ReferenceEcliptic, Some(tt(epoch)?))
            }
            SiderealPlane::SolarSystemPlane(epoch) => {
                (SiderealFrame::SolarSystemPlane, Some(tt(epoch)?))
            }
            SiderealPlane::FromAyanamsha => match definition.ayanamsha {
                Ayanamsha::ProjectedReferenceEpoch {
                    reference_tt,
                    projection: SiderealProjection::ReferenceEcliptic,
                    ..
                } => (SiderealFrame::ReferenceEcliptic, Some(reference_tt)),
                Ayanamsha::ProjectedReferenceEpoch {
                    reference_tt,
                    projection: SiderealProjection::SolarSystemPlane,
                    ..
                } => (SiderealFrame::SolarSystemPlane, Some(reference_tt)),
                _ => (SiderealFrame::MeanEclipticOfDate, None),
            },
        };
        if fixed_epoch.is_some()
            && matches!(
                definition.ayanamsha,
                Ayanamsha::ProjectedReferenceEpoch {
                    projection: SiderealProjection::EclipticOfDate,
                    ..
                }
            )
        {
            // C++ does not combine ECL_DATE with any fixed-plane flag.
            return Err(Error::InvalidAyanamsha);
        }
        Ok(Self {
            ayanamsha: definition.ayanamsha,
            frame,
            fixed_epoch,
            model,
            policy: definition.precession,
        })
    }

    fn mean_offset(
        self,
        eph: &mut Ephemeris,
        tt: JulianDate,
        options: PositionOptions<'_>,
    ) -> Result<f64, Error> {
        let raw = match self.ayanamsha.anchor() {
            Anchor::Epoch(a) => match self.ayanamsha {
                Ayanamsha::ProjectedReferenceEpoch {
                    projection: SiderealProjection::EclipticOfDate,
                    ..
                } => a.offset_on_date_ecliptic(tt, self.model),
                _ => a.mean_offset_with_policy(
                    tt,
                    self.model,
                    self.policy == SiderealPrecessionPolicy::Compensated,
                ),
            },
            Anchor::Star(a) => self.stellar_offset(eph, tt, a, options)?,
        };
        if raw.is_finite() {
            Ok(unsigned(raw))
        } else {
            Err(Error::InvalidAyanamsha)
        }
    }

    fn stellar_offset(
        self,
        eph: &mut Ephemeris,
        tt: JulianDate,
        a: StellarAnchor,
        options: PositionOptions<'_>,
    ) -> Result<f64, Error> {
        let epoch = tdb_from_tt(tt, eph.tdb_model);
        let earth = eph.state_at_epoch(399, 0, epoch)?;
        let elapsed = epoch.seconds_from((a.reference_jd_tdb - 2451545.0) * 86_400.0);
        let pos = a.barycentric_km(elapsed);
        let source = std::array::from_fn(|i| pos[i] - earth.position_km[i]);
        let (mut ray, _) = direction(source)?;
        if options.mode.deflection() {
            // Taiyin does not use the planet's list of deflectors for the anchor star.
            ray = eph.deflect_by_bodies(
                None,
                &[Deflector::SUN],
                epoch,
                earth.position_km,
                source,
                ray,
                options.corrections.deflection_model,
            )?;
        }
        if options.mode.aberration() {
            let sun = eph.state_at_epoch(10, 0, epoch)?;
            let (_, distance) = direction(std::array::from_fn(|i| {
                earth.position_km[i] - sun.position_km[i]
            }))?;
            ray = annual_aberration(ray, earth.velocity_km_s, distance)?;
        }
        Ok(longitude_in_frame(ray, mean_ecliptic(tt, self.model))
            - a.fixed_longitude_deg.to_radians())
    }

    fn rotation(
        self,
        eph: &mut Ephemeris,
        tt: JulianDate,
        options: PositionOptions<'_>,
    ) -> Result<(Matrix, f64), Error> {
        let epoch = self.fixed_epoch.unwrap_or(tt);
        let mut plane = mean_ecliptic(epoch, self.model);
        let offset = self.mean_offset(eph, epoch, options)?;
        if self.frame == SiderealFrame::SolarSystemPlane {
            let j2000 = JulianDate::from_parts(2_451_545, 0.0)?;
            let invariable = multiply(
                rx(1.578701_f64.to_radians()),
                multiply(
                    rz(107.582569_f64.to_radians()),
                    mean_ecliptic(j2000, self.model),
                ),
            );
            let origin = longitude_in_frame(plane[0], invariable);
            plane = multiply(rz(origin), invariable);
        }
        Ok((multiply(rz(offset), plane), offset))
    }
}

impl Ephemeris {
    /// Advanced counterpart of Taiyin `calc_sidereal_coordinates_tt`, returning
    /// all Cartesian components. Call `spherical()` for the six spherical fields.
    pub fn sidereal_coordinates_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        definition: SiderealDefinition,
        axes: SiderealAxes,
        options: PositionOptions<'_>,
    ) -> Result<SiderealCoordinates, Error> {
        let zodiac = Zodiac::new(self, definition)?;
        let (matrix, rate, frame) = match axes {
            SiderealAxes::Zodiac => {
                let (at, _) = zodiac.rotation(self, tt, options)?;
                let rate = if zodiac.fixed_epoch.is_some() {
                    ZERO
                } else {
                    let h = RATE_STEP_DAYS * 86_400.0;
                    let (a, _) = zodiac.rotation(self, tt.add_seconds(-h)?, options)?;
                    let (b, _) = zodiac.rotation(self, tt.add_seconds(h)?, options)?;
                    std::array::from_fn(|i| {
                        std::array::from_fn(|j| (b[i][j] - a[i][j]) / (2.0 * RATE_STEP_DAYS))
                    })
                };
                (at, rate, zodiac.frame)
            }
            SiderealAxes::TrueEquator => {
                let (m, dr) =
                    self.apparent_frame_rotation_with_rate(tt, ApparentFrame::TrueEquatorOfDate)?;
                (m, dr, SiderealFrame::TrueEquatorOfDate)
            }
            SiderealAxes::MeanEquator => {
                let (m, dr) =
                    self.apparent_frame_rotation_with_rate(tt, ApparentFrame::MeanEquatorOfDate)?;
                (m, dr, SiderealFrame::MeanEquatorOfDate)
            }
        };
        let (state, light_time_seconds) =
            self.body_motion_with_options(target, 399, tt, options)?;
        Ok(SiderealCoordinates {
            frame,
            state: rotate_state(state, matrix, rate),
            light_time_seconds,
        })
    }

    pub fn sidereal_coordinates_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        definition: SiderealDefinition,
        axes: SiderealAxes,
        options: PositionOptions<'_>,
    ) -> Result<SiderealCoordinates, Error> {
        self.sidereal_coordinates_tt(target, self.ut1_to_tt(ut1)?, definition, axes, options)
    }

    /// Houses in the same explicitly selected sidereal plane and precession model.
    pub fn sidereal_houses_at_with_definition(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        lon: f64,
        lat: f64,
        system: HouseSystem,
        definition: SiderealDefinition,
    ) -> Result<SiderealHouseChart, Error> {
        let zodiac = Zodiac::new(self, definition)?;
        let fixed = self.fixed_house_rotation(zodiac)?;
        self.sidereal_house_sample((ut1, tt), (lon, lat), system, zodiac, fixed)
    }

    fn fixed_house_rotation(&mut self, zodiac: Zodiac) -> Result<Option<(Matrix, f64)>, Error> {
        zodiac
            .fixed_epoch
            .map(|epoch| zodiac.rotation(self, epoch, PositionOptions::default()))
            .transpose()
    }

    fn sidereal_house_sample(
        &mut self,
        (ut1, tt): (JulianDate, JulianDate),
        (lon, lat): (f64, f64),
        system: HouseSystem,
        zodiac: Zodiac,
        fixed: Option<(Matrix, f64)>,
    ) -> Result<SiderealHouseChart, Error> {
        let orientation = OfDateRotations::at_cached(
            tt,
            zodiac.model,
            self.nutation_model(),
            &mut self.origin_cache,
        );
        let (gast, eps) = orientation.house_angles(ut1);
        let geometry = HouseGeometry::from_armc(gast + lon, lat, eps)?;
        let (geometry, shift, offset, true_rad) = if let Some((rotation, offset)) = fixed {
            let true_equator = orientation.rotation_matrix(ApparentFrame::TrueEquatorOfDate);
            let (geometry, shift) = fixed_plane_house_geometry(geometry, true_equator, rotation)?;
            (geometry, shift, offset, offset)
        } else {
            let offset = zodiac.mean_offset(self, tt, PositionOptions::default())?;
            let true_rad = unsigned(offset + orientation.longitude_nutation_rad);
            (geometry, -true_rad, offset, true_rad)
        };
        Ok(SiderealHouseChart::from_geometry(
            geometry.houses(system)?,
            AyanamshaOffset {
                mean_rad: offset,
                true_rad,
            },
            shift,
            zodiac.fixed_epoch.is_none(),
        ))
    }

    /// Advanced sidereal chart and centered ±1 s rates in radians per TT day.
    /// At a Whole Sign jump or an unavailable neighboring sample, only the
    /// chart is returned. The fixed-reference plane is evaluated once.
    pub fn sidereal_houses_tt_with_definition_and_rates(
        &mut self,
        tt: JulianDate,
        lon: f64,
        lat: f64,
        system: HouseSystem,
        definition: SiderealDefinition,
    ) -> Result<(SiderealHouseChart, Option<HouseRates>), Error> {
        self.sidereal_house_rates(tt, (lon, lat), system, definition, false)
    }

    /// Same chart and rates, sampling in UT1 rather than TT.
    pub fn sidereal_houses_ut1_with_definition_and_rates(
        &mut self,
        ut1: JulianDate,
        lon: f64,
        lat: f64,
        system: HouseSystem,
        definition: SiderealDefinition,
    ) -> Result<(SiderealHouseChart, Option<HouseRates>), Error> {
        self.sidereal_house_rates(ut1, (lon, lat), system, definition, true)
    }

    fn sidereal_house_rates(
        &mut self,
        instant: JulianDate,
        location: (f64, f64),
        system: HouseSystem,
        definition: SiderealDefinition,
        is_ut1: bool,
    ) -> Result<(SiderealHouseChart, Option<HouseRates>), Error> {
        let zodiac = Zodiac::new(self, definition)?;
        let fixed = self.fixed_house_rotation(zodiac)?;
        let mut sample = |time| {
            let epochs = if is_ut1 {
                (time, self.ut1_to_tt(time)?)
            } else {
                (self.tt_to_ut1(time)?, time)
            };
            self.sidereal_house_sample(epochs, location, system, zodiac, fixed)
        };
        let chart = sample(instant)?;
        let rates = crate::houses::house_rates(instant, system, fixed.is_some(), |time| {
            sample(time).map(SiderealHouseChart::rate_sample)
        });
        Ok((chart, rates))
    }

    pub fn sidereal_houses_ut1_with_definition(
        &mut self,
        ut1: JulianDate,
        lon: f64,
        lat: f64,
        system: HouseSystem,
        definition: SiderealDefinition,
    ) -> Result<SiderealHouseChart, Error> {
        self.sidereal_houses_at_with_definition(
            ut1,
            self.ut1_to_tt(ut1)?,
            lon,
            lat,
            system,
            definition,
        )
    }
}
