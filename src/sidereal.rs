//! Ecliptic-of-date ayanamshas, apparent positions and traditional sidereal cusps.

use std::f64::consts::FRAC_PI_6;

use crate::apparent::{correct_apparent_direction, direction, longitude_direction, AU_KM};
use crate::frames::{dot, mean_ecliptic, multiply, rz, Matrix};
use crate::houses::unsigned;
use crate::time::tdb_from_tt;
use crate::{
    ApparentFrame, Ephemeris, Error, FramedApparentPosition, HouseChart, HouseGeometry,
    HouseSystem, JulianDate, PrecessionModel,
};

/// An explicit sidereal zero point. Selecting one for a call does not change
/// the instance's Earth orientation or its tropical results.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Ayanamsha {
    FaganBradley,
    Lahiri,
    Raman,
    Krishnamurti,
    GalacticCenter0Sagittarius,
    TrueChitra,
    TrueRevati,
    TruePushya,
    TrueMula,
    /// At the supplied TT epoch, the mean tropical longitude minus the
    /// sidereal longitude is exactly this offset (normalized to one turn).
    ReferenceEpoch {
        reference_tt: JulianDate,
        mean_offset_rad: f64,
    },
}

/// Ecliptic-of-date offsets, in radians. The true offset includes longitude
/// nutation; the mean offset does not. Stellar modes are apparent in both.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AyanamshaOffset {
    pub mean_rad: f64,
    pub true_rad: f64,
}

/// Geocentric apparent position in the traditional sidereal ecliptic of date.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiderealPosition {
    pub longitude_rad: f64,
    pub latitude_rad: f64,
    pub distance_km: f64,
    pub light_time_seconds: f64,
    /// The same offset that would be used for sidereal houses at this instant.
    pub ayanamsha: AyanamshaOffset,
}

/// Traditional sidereal cusps and ecliptic angles, all in radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiderealHouseChart {
    pub system: HouseSystem,
    pub cusps_rad: [f64; 12],
    pub ascendant_rad: f64,
    pub midheaven_rad: f64,
    pub vertex_rad: f64,
    pub east_point_rad: f64,
    pub ayanamsha: AyanamshaOffset,
    /// Unshifted geometry: ARMC is equatorial, not a zodiac longitude.
    pub geometry: HouseGeometry,
}

struct EpochAnchor {
    tt: JulianDate,
    offset: f64,
    historical_model: Option<PrecessionModel>,
}

struct StellarAnchor {
    ra_deg: f64,
    dec_deg: f64,
    pm_ra_mas_year: f64,
    pm_dec_mas_year: f64,
    parallax_mas: f64,
    radial_km_s: f64,
    reference_jd_tdb: f64,
    fixed_longitude_deg: f64,
}

enum Anchor {
    Epoch(EpochAnchor),
    Star(StellarAnchor),
}

impl Ayanamsha {
    fn anchor(self) -> Anchor {
        let epoch = |jd, degrees: f64, model| {
            Anchor::Epoch(EpochAnchor {
                tt: JulianDate::from_jd(jd).expect("built-in anchor TT within JulianDate domain"),
                offset: degrees.to_radians(),
                historical_model: Some(model),
            })
        };
        let star = |[ra_deg, dec_deg, pm_ra_mas_year, pm_dec_mas_year, parallax_mas, radial_km_s]: [f64; 6],
                    reference_jd_tdb,
                    fixed_longitude_deg| {
            Anchor::Star(StellarAnchor {
                ra_deg,
                dec_deg,
                pm_ra_mas_year,
                pm_dec_mas_year,
                parallax_mas,
                radial_km_s,
                reference_jd_tdb,
                fixed_longitude_deg,
            })
        };
        use PrecessionModel::{Iau1976, Newcomb1895};
        match self {
            Self::FaganBradley => epoch(
                2_433_282.423_46,
                24.0 + 2.0 / 60.0 + 31.36 / 3600.0,
                Newcomb1895,
            ),
            Self::Lahiri => epoch(2_435_553.5, 23.245_524_742_777_78, Iau1976),
            Self::Raman => epoch(2_415_020.0, 360.0 - 338.98556, Newcomb1895),
            Self::Krishnamurti => epoch(2_415_020.0, 360.0 - 337.636111, Newcomb1895),
            Self::GalacticCenter0Sagittarius => star(
                [
                    266.416816625,
                    -29.007_824_972_222_22,
                    -2.755718425,
                    -5.547,
                    0.125,
                    0.0,
                ],
                2_451_545.0,
                240.0,
            ),
            Self::TrueChitra => star(
                [
                    201.298247375,
                    -11.161319472222222,
                    -42.35,
                    -30.67,
                    13.06,
                    -10.0,
                ],
                2_451_545.0,
                180.0,
            ),
            // ζ Piscium A and δ Cancri, Gaia DR3 epoch J2016.0.
            Self::TrueRevati => star(
                [
                    18.433498115965318,
                    7.575124155405294,
                    142.69253661320377,
                    -53.05106618089854,
                    24.459463797530493,
                    0.0,
                ],
                2_451_545.0 + 16.0 * 365.25,
                359.0 + 50.0 / 60.0,
            ),
            Self::TruePushya => star(
                [
                    131.17116036160883,
                    18.153295569011824,
                    -18.435108978431952,
                    -227.81251386276287,
                    23.827111033669258,
                    0.0,
                ],
                2_451_545.0 + 16.0 * 365.25,
                106.0,
            ),
            // λ Scorpii, Hipparcos epoch J1991.25.
            Self::TrueMula => star(
                [263.40219373, -37.10374835, -8.9, -29.95, 4.64, 0.0],
                2_451_545.0 - 8.75 * 365.25,
                240.0,
            ),
            Self::ReferenceEpoch {
                reference_tt,
                mean_offset_rad,
            } => Anchor::Epoch(EpochAnchor {
                tt: reference_tt,
                offset: mean_offset_rad,
                historical_model: None,
            }),
        }
    }
}

fn longitude_in_frame(vector: [f64; 3], frame: [[f64; 3]; 3]) -> f64 {
    dot(frame[1], vector).atan2(dot(frame[0], vector))
}

impl EpochAnchor {
    fn mean_offset(&self, tt: JulianDate, model: PrecessionModel) -> f64 {
        // Row 0 is the date's mean equinox in ICRF. Project it onto the
        // reference ecliptic for the traditional reference-epoch convention.
        let reference = mean_ecliptic(self.tt, model);
        let precession = if tt == self.tt {
            0.0
        } else {
            longitude_in_frame(mean_ecliptic(tt, model)[0], reference)
        };
        // Retain the historical convention's zero point when computing in
        // a different precession frame; never switch the caller's model.
        let compensation = self
            .historical_model
            .filter(|&other| other != model)
            .map_or(0.0, |other| {
                -longitude_in_frame(reference[0], mean_ecliptic(self.tt, other))
            });
        unsigned(self.offset) - precession + compensation
    }
}

impl StellarAnchor {
    fn barycentric_km(&self, elapsed_seconds: f64) -> [f64; 3] {
        let (sa, ca) = self.ra_deg.to_radians().sin_cos();
        let (sd, cd) = self.dec_deg.to_radians().sin_cos();
        let radial = [ca * cd, sa * cd, sd];
        let alpha = [-sa, ca, 0.0];
        let delta = [-ca * sd, -sa * sd, cd];
        let distance_km = AU_KM / (self.parallax_mas / 3_600_000.0).to_radians();
        let pm_scale = AU_KM / (self.parallax_mas * 365.25 * 86_400.0);
        std::array::from_fn(|i| {
            let velocity = self.radial_km_s * radial[i]
                + pm_scale * (self.pm_ra_mas_year * alpha[i] + self.pm_dec_mas_year * delta[i]);
            distance_km * radial[i] + velocity * elapsed_seconds
        })
    }
}

impl SiderealHouseChart {
    fn from_tropical(chart: HouseChart, ayanamsha: AyanamshaOffset) -> Self {
        let shift = |tropical| unsigned(tropical - ayanamsha.true_rad);
        let ascendant_rad = shift(chart.ascendant_rad);
        let cusps_rad = if chart.system == HouseSystem::WholeSign {
            let sign = (ascendant_rad.to_degrees() / 30.0).floor();
            std::array::from_fn(|i| ((sign + i as f64) % 12.0) * FRAC_PI_6)
        } else {
            chart.cusps_rad.map(shift)
        };
        Self {
            system: chart.system,
            cusps_rad,
            ascendant_rad,
            midheaven_rad: shift(chart.midheaven_rad),
            vertex_rad: shift(chart.vertex_rad),
            east_point_rad: shift(chart.east_point_rad),
            ayanamsha,
            geometry: chart.geometry,
        }
    }
}

impl Ephemeris {
    /// Computes the mean and true offset in the selected of-date frame.
    /// Stellar anchors require Earth and Sun states from the loaded ephemeris.
    pub fn ayanamsha_tt(
        &mut self,
        tt: JulianDate,
        model: Ayanamsha,
    ) -> Result<AyanamshaOffset, Error> {
        let mean = self.mean_ayanamsha(tt, model)?;
        let dpsi = self.of_date_rotations(tt).longitude_nutation_rad;
        Ok(AyanamshaOffset {
            mean_rad: unsigned(mean),
            true_rad: unsigned(mean + dpsi),
        })
    }

    fn mean_ayanamsha(&mut self, tt: JulianDate, model: Ayanamsha) -> Result<f64, Error> {
        let precession = self.precession_model();
        let mean = match model.anchor() {
            Anchor::Epoch(anchor) => anchor.mean_offset(tt, precession),
            Anchor::Star(anchor) => self.stellar_ayanamsha(tt, precession, anchor)?,
        };
        if !mean.is_finite() {
            return Err(Error::InvalidAyanamsha);
        }
        Ok(mean)
    }

    /// Computes the same ayanamsha at an instant supplied in UT1.
    pub fn ayanamsha_ut1(
        &mut self,
        ut1: JulianDate,
        model: Ayanamsha,
    ) -> Result<AyanamshaOffset, Error> {
        self.ayanamsha_tt(self.ut1_to_tt(ut1)?, model)
    }

    /// Geocentric apparent position in the sidereal ecliptic of date.
    /// Applies the normal apparent-position corrections and subtracts the
    /// same true ayanamsha as the house API. Does not set an instance-wide zodiac.
    pub fn sidereal_position_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        model: Ayanamsha,
    ) -> Result<SiderealPosition, Error> {
        let (tropical, ayanamsha) = self.sidereal_place(target, tt, model)?;
        longitude_direction(tropical.position_km)?;
        Ok(SiderealPosition {
            longitude_rad: unsigned(tropical.longitude_rad - ayanamsha.true_rad),
            latitude_rad: tropical.latitude_rad,
            distance_km: tropical.distance_km,
            light_time_seconds: tropical.light_time_seconds,
            ayanamsha,
        })
    }

    /// Same position, with the input instant expressed in UT1.
    pub fn sidereal_position_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        model: Ayanamsha,
    ) -> Result<SiderealPosition, Error> {
        self.sidereal_position_tt(target, self.ut1_to_tt(ut1)?, model)
    }

    /// Native longitude rate in radians per TT day, including the change in
    /// ayanamsha. As in Taiyin, the apparent velocity is evaluated at TT;
    /// only the sidereal frame matrix uses a centered derivative at TT ±0.001
    /// day. A stellar anchor also needs Earth/Sun coverage at those samples.
    pub fn sidereal_longitude_rate_tt(
        &mut self,
        target: i32,
        tt: JulianDate,
        model: Ayanamsha,
    ) -> Result<f64, Error> {
        const STEP_DAYS: f64 = 0.001;
        let step = STEP_DAYS * 86_400.0;
        let matrix = self.sidereal_frame(tt, model)?;
        let before = self.sidereal_frame(tt.add_seconds(-step)?, model)?;
        let after = self.sidereal_frame(tt.add_seconds(step)?, model)?;
        let rate = std::array::from_fn(|i| {
            std::array::from_fn(|j| (after[i][j] - before[i][j]) / (2.0 * STEP_DAYS))
        });
        self.apparent_longitude_rate_in_frame_tt(target, tt, matrix, rate)
    }

    fn sidereal_frame(&mut self, tt: JulianDate, model: Ayanamsha) -> Result<Matrix, Error> {
        // Same passive frame as Taiyin's eval_sidereal_output_frame: use the
        // mean ecliptic and mean offset together; no second nutation rotation.
        let mean = self.mean_ayanamsha(tt, model)?;
        Ok(multiply(
            rz(unsigned(mean)),
            mean_ecliptic(tt, self.precession_model()),
        ))
    }

    /// Same rate, at the instant specified in UT1. The unit remains radians
    /// per TT day.
    pub fn sidereal_longitude_rate_ut1(
        &mut self,
        target: i32,
        ut1: JulianDate,
        model: Ayanamsha,
    ) -> Result<f64, Error> {
        self.sidereal_longitude_rate_tt(target, self.ut1_to_tt(ut1)?, model)
    }

    fn sidereal_place(
        &mut self,
        target: i32,
        tt: JulianDate,
        model: Ayanamsha,
    ) -> Result<(FramedApparentPosition, AyanamshaOffset), Error> {
        let tropical = self.apparent_tt_in_frame(target, tt, ApparentFrame::TrueEclipticOfDate)?;
        let ayanamsha = self.ayanamsha_tt(tt, model)?;
        Ok((tropical, ayanamsha))
    }

    fn stellar_ayanamsha(
        &mut self,
        tt: JulianDate,
        model: PrecessionModel,
        anchor: StellarAnchor,
    ) -> Result<f64, Error> {
        let reception = tdb_from_tt(tt);
        let earth = self.state_at_epoch(399, 0, reception)?;
        let sun = self.state_at_epoch(10, 0, reception)?;
        let elapsed_seconds =
            reception.seconds_from((anchor.reference_jd_tdb - 2_451_545.0) * 86_400.0);
        // Catalog astrometry is propagated to reception time. Do not apply
        // a second light-time correction for the catalog star's distance.
        let barycentric = anchor.barycentric_km(elapsed_seconds);
        let source = std::array::from_fn(|i| barycentric[i] - earth.position_km[i]);
        let earth_from_sun = std::array::from_fn(|i| earth.position_km[i] - sun.position_km[i]);
        let (p, _) = direction(source)?;
        let apparent =
            correct_apparent_direction(p, source, earth_from_sun, earth.velocity_km_s, true)?;
        Ok(longitude_in_frame(apparent, mean_ecliptic(tt, model))
            - anchor.fixed_longitude_deg.to_radians())
    }

    /// Traditional sidereal house cusps, with the instant supplied in UT1.
    /// Longitude is east-positive. Geographic and zodiac angles are radians.
    pub fn sidereal_houses_ut1(
        &mut self,
        ut1: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
        model: Ayanamsha,
    ) -> Result<SiderealHouseChart, Error> {
        let tt = self.ut1_to_tt(ut1)?;
        self.sidereal_houses_at(ut1, tt, longitude_rad, latitude_rad, system, model)
    }

    /// Same cusps with TT input; UT1 comes from this instance's ΔT preset.
    pub fn sidereal_houses_tt(
        &mut self,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
        model: Ayanamsha,
    ) -> Result<SiderealHouseChart, Error> {
        let ut1 = self.tt_to_ut1(tt)?;
        self.sidereal_houses_at(ut1, tt, longitude_rad, latitude_rad, system, model)
    }

    fn sidereal_houses_at(
        &mut self,
        ut1: JulianDate,
        tt: JulianDate,
        longitude_rad: f64,
        latitude_rad: f64,
        system: HouseSystem,
        model: Ayanamsha,
    ) -> Result<SiderealHouseChart, Error> {
        let chart = self
            .house_geometry_at(ut1, tt, longitude_rad, latitude_rad)?
            .houses(system)?;
        let offset = self.ayanamsha_tt(tt, model)?;
        Ok(SiderealHouseChart::from_tropical(chart, offset))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{JplRelease, NutationModel};

    fn without_spk() -> Ephemeris {
        Ephemeris {
            release: JplRelease::De441,
            source: crate::Source::Spk(Vec::new()),
            precession_model: PrecessionModel::default(),
            nutation_model: NutationModel::default(),
            of_date_cache: None,
            origin_cache: Default::default(),
        }
    }

    #[test]
    fn custom_anchor_is_exact_and_stars_do_not_fall_back_when_spk_is_missing() {
        let mut eph = without_spk();
        let tt = JulianDate::from_parts(2_446_895, 0.625).unwrap();
        let custom = Ayanamsha::ReferenceEpoch {
            reference_tt: tt,
            mean_offset_rad: (-3.5_f64).to_radians(),
        };
        for (precession, nutation) in [
            (PrecessionModel::Vondrak2011, NutationModel::Iau2000B),
            (PrecessionModel::Iau2006, NutationModel::Iau2000A),
        ] {
            eph.set_precession_model(precession);
            eph.set_nutation_model(nutation);
            let offset = eph.ayanamsha_tt(tt, custom).unwrap();
            assert_eq!(offset.mean_rad, unsigned((-3.5_f64).to_radians()));
            let dpsi = eph.of_date_rotations(tt).longitude_nutation_rad;
            assert_eq!(offset.true_rad, unsigned(offset.mean_rad + dpsi));
        }
        let invalid = Ayanamsha::ReferenceEpoch {
            reference_tt: tt,
            mean_offset_rad: f64::INFINITY,
        };
        assert!(matches!(
            eph.ayanamsha_tt(tt, invalid),
            Err(Error::InvalidAyanamsha)
        ));
        for star in [
            Ayanamsha::GalacticCenter0Sagittarius,
            Ayanamsha::TrueChitra,
            Ayanamsha::TrueRevati,
            Ayanamsha::TruePushya,
            Ayanamsha::TrueMula,
        ] {
            assert!(matches!(
                eph.ayanamsha_tt(tt, star),
                Err(Error::MissingTarget(399))
            ));
        }
    }

    #[test]
    fn whole_sign_resnaps_and_polar_houses_keep_the_requested_system() {
        let mut eph = without_spk();
        let ut = JulianDate::from_parts(2_460_409, 0.26).unwrap();
        let tt = eph.ut1_to_tt(ut).unwrap();
        let (lon, lat) = (116.4_f64.to_radians(), 39.9_f64.to_radians());
        let tropical = eph
            .houses_ut1(ut, lon, lat, HouseSystem::WholeSign)
            .unwrap();
        let dpsi = eph.of_date_rotations(tt).longitude_nutation_rad;
        for (desired, first_cusp) in [(-0.001_f64, 330.0_f64), (0.001, 0.0)] {
            let custom = Ayanamsha::ReferenceEpoch {
                reference_tt: tt,
                mean_offset_rad: tropical.ascendant_rad - desired.to_radians() - dpsi,
            };
            let sidereal = eph
                .sidereal_houses_ut1(ut, lon, lat, HouseSystem::WholeSign, custom)
                .unwrap();
            assert!((sidereal.cusps_rad[0].to_degrees() - first_cusp).abs() < 1e-12);
            assert_eq!(sidereal.geometry, tropical.geometry);
            assert_eq!(
                eph.houses_ut1(ut, lon, lat, HouseSystem::WholeSign)
                    .unwrap(),
                tropical
            );
            for system in [HouseSystem::Placidus, HouseSystem::Koch] {
                let result = eph.sidereal_houses_ut1(ut, lon, 75_f64.to_radians(), system, custom);
                assert!(
                    matches!(result, Err(Error::UndefinedHouse(returned)) if returned == system)
                );
            }
        }
    }
}
