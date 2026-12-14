use super::*;

fn make_position(sectors: f64) -> HousePosition {
    let mut index = wrap(sectors, 12.0);
    // Only absorb roundoff in the angle arithmetic, including the 12/1 seam.
    let boundary = index.round();
    if (index - boundary).abs() <= 1e-12 {
        index = wrap(boundary, 12.0);
    }
    let whole = index.floor();
    HousePosition {
        house: whole as u8 + 1,
        fraction: index - whole,
    }
}

impl HouseChart {
    /// Linearly interpolates ecliptic longitude between successive cusps.
    /// This is not the latitude-aware geometric position for projection-based systems.
    pub fn position_from_longitude(&self, longitude_rad: f64) -> Result<HousePosition, Error> {
        if !longitude_rad.is_finite() {
            return Err(Error::InvalidHouseInput);
        }
        position_from_cusps(&self.cusps_rad, longitude_rad)
            .ok_or(Error::UndefinedHouse(self.system))
    }
}

pub(super) fn position_from_cusps(cusps: &[f64; 12], longitude_rad: f64) -> Option<HousePosition> {
    let lon = unsigned(longitude_rad);
    let span: [f64; 12] = std::array::from_fn(|i| unsigned(cusps[(i + 1) % 12] - cusps[i]));
    if !span.iter().all(|&v| v.is_finite() && v > SMALL)
        || (span.iter().sum::<f64>() - TAU).abs() > 1e-10
    {
        return None;
    }
    for (i, width) in span.into_iter().enumerate() {
        let offset = unsigned(lon - cusps[i]);
        if (offset - width).abs() <= SMALL {
            return Some(HousePosition {
                house: ((i + 1) % 12 + 1) as u8,
                fraction: 0.0,
            });
        }
        if offset < width {
            return Some(HousePosition {
                house: i as u8 + 1,
                fraction: offset / width,
            });
        }
    }
    None
}

fn semi_arc_sectors(east_angle: f64, upper_arc: f64) -> f64 {
    let angle = east_angle.abs();
    let offset = if angle <= upper_arc {
        3.0 * angle / upper_arc
    } else {
        3.0 + 3.0 * (angle - upper_arc) / (PI - upper_arc)
    };
    9.0 + offset.copysign(east_angle)
}

fn polich_page(x: f64, y: f64, z: f64, cos_phi: f64, sin_phi: f64) -> f64 {
    // Fold the lower half onto its antipode and reflect west to east. Then
    // bisect the angle of the position circle whose pole height scales by quadrant.
    let below = cos_phi * x + sin_phi * z < 0.0;
    let sign = if below { -1.0 } else { 1.0 };
    let east = cos_phi * y.abs();
    let meridian = cos_phi * x * sign;
    let pole = sin_phi * z * sign;
    let (mut lo, mut hi) = (0.0, FRAC_PI_2);
    for _ in 0..52 {
        let theta = (lo + hi) / 2.0;
        let residual = east * theta.cos() - meridian * theta.sin() - pole * (theta / FRAC_PI_2);
        if residual > 0.0 {
            lo = theta;
        } else {
            hi = theta;
        }
    }
    let quadrant = 3.0 * ((lo + hi) / 2.0) / FRAC_PI_2;
    9.0 + quadrant.copysign(y * sign) + if below { 6.0 } else { 0.0 }
}

pub(super) fn geometric(
    g: HouseGeometry,
    system: HouseSystem,
    longitude: f64,
    beta: f64,
    options: HousePositionOptions,
) -> Option<GeometricHousePosition> {
    use HouseSystem::*;
    let (sl, cl) = unsigned(longitude).sin_cos();
    let (se, ce) = g.eps.sin_cos();
    if system == Morinus {
        let grid_ra = sl.atan2(ce * cl);
        return Some(GeometricHousePosition {
            position: make_position(9.0 + signed(grid_ra - g.armc) / FRAC_PI_6),
            used_koch_approximation: false,
        });
    }

    let (sb, cb) = beta.sin_cos();
    let (sa, ca) = g.armc.sin_cos();
    let (sf, cf) = g.phi.sin_cos();
    // Local equator: x is the upper meridian, y east, z the celestial pole.
    let (ex, ey, z) = (cb * cl, ce * (cb * sl) - se * sb, se * (cb * sl) + ce * sb);
    let (x, y) = (ex * ca + ey * sa, ey * ca - ex * sa);
    let rho = x.hypot(y);
    let east = y.atan2(x);
    let mut used_koch_approximation = false;
    let sectors = match system {
        Campanus | Regiomontanus => {
            let up = cf * x + sf * z;
            if up.hypot(y) <= SMALL {
                return None;
            }
            let east_proj = if system == Campanus { y } else { cf * y };
            (-up).atan2(east_proj) / FRAC_PI_6
        }
        Meridian | Alcabitius | PolichPage | Placidus | Koch => {
            if rho <= SMALL {
                return None;
            }
            match system {
                Meridian => 9.0 + east / FRAC_PI_6,
                Alcabitius => {
                    let (asc, _) = g.axes()?;
                    let arc = ascendant_arc(asc, g.eps, g.phi)?;
                    semi_arc_sectors(east, if east >= 0.0 { arc } else { PI - arc })
                }
                PolichPage => polich_page(x, y, z, cf, sf),
                Placidus => semi_arc_sectors(east, semidiurnal(-(sf * z) / (cf * rho))?),
                Koch => {
                    let target_cosine = -(sf * z) / (cf * rho);
                    let mc_cosine = -sf * sa * se / (cf * ce);
                    let (target_arc, mc_arc) =
                        match (semidiurnal(target_cosine), semidiurnal(mc_cosine)) {
                            (Some(target), Some(mc)) => (target, mc),
                            (target, mc)
                                if options.allow_koch_approximation
                                    && target_cosine.is_finite()
                                    && mc_cosine.is_finite() =>
                            {
                                used_koch_approximation = true;
                                (
                                    target.unwrap_or_else(|| target_cosine.clamp(-1.0, 1.0).acos()),
                                    mc.unwrap_or_else(|| mc_cosine.clamp(-1.0, 1.0).acos()),
                                )
                            }
                            _ => return None,
                        };
                    let hour = if y.abs() > SMALL * rho {
                        east
                    } else if x >= 0.0 {
                        0.0
                    } else {
                        -PI
                    };
                    let horizon = if hour >= 0.0 {
                        hour - target_arc
                    } else {
                        hour + target_arc
                    };
                    if mc_arc <= SMALL || horizon.abs() > mc_arc + SMALL {
                        return None;
                    }
                    (if hour >= 0.0 { 0.0 } else { 6.0 }) + 3.0 * horizon / mc_arc
                }
                _ => unreachable!(),
            }
        }
        _ => return None,
    };
    sectors.is_finite().then(|| GeometricHousePosition {
        position: make_position(sectors),
        used_koch_approximation,
    })
}
