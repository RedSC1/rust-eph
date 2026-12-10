use super::*;

fn equal(first: f64) -> [f64; 12] {
    std::array::from_fn(|i| unsigned(first + i as f64 * FRAC_PI_6))
}

fn quadrants(asc: f64, mc: f64, c2: f64, c3: f64, c11: f64, c12: f64) -> [f64; 12] {
    [
        asc,
        c2,
        c3,
        unsigned(mc + PI),
        unsigned(c11 + PI),
        unsigned(c12 + PI),
        unsigned(asc + PI),
        unsigned(c2 + PI),
        unsigned(c3 + PI),
        mc,
        c11,
        c12,
    ]
}

fn porphyry(asc: f64, mc: f64) -> [f64; 12] {
    let a = unsigned(mc + PI - asc) / 3.0;
    let b = unsigned(asc - mc) / 3.0;
    quadrants(
        asc,
        mc,
        unsigned(asc + a),
        unsigned(asc + 2.0 * a),
        unsigned(mc + b),
        unsigned(mc + 2.0 * b),
    )
}

fn from_poles(g: HouseGeometry, asc: f64, mc: f64, p11: f64, p12: f64) -> [f64; 12] {
    let cross = |offset, pole| intersection(g.armc + offset, pole, g.eps);
    quadrants(
        asc,
        mc,
        cross(2.0 * PI / 3.0, p12),
        cross(5.0 * FRAC_PI_6, p11),
        cross(FRAC_PI_6, p11),
        cross(PI / 3.0, p12),
    )
}

fn asin(x: f64) -> Option<f64> {
    ((-1.0..=1.0).contains(&x)).then(|| x.asin())
}

fn placidus_cusp(ra: f64, pole: f64, phi: f64, eps: f64, divisor: f64) -> Option<f64> {
    let mut cusp = intersection(ra, pole, eps);
    let tolerance = (0.001_f64 / 3600.0).to_radians();
    for iteration in 0..100 {
        let dec_tan = asin(eps.sin() * cusp.sin())?.tan();
        if dec_tan.abs() < SMALL {
            return Some(unsigned(ra));
        }
        let next_pole = ((asin(phi.tan() * dec_tan)? / divisor).sin() / dec_tan).atan();
        let next = intersection(ra, next_pole, eps);
        if iteration > 0 && signed(next - cusp).abs() < tolerance {
            return Some(next);
        }
        cusp = next;
    }
    None
}

pub(super) fn calculate(
    g: HouseGeometry,
    system: HouseSystem,
    asc: f64,
    mc: f64,
) -> Option<[f64; 12]> {
    use HouseSystem::*;
    let cross = |angle, pole| intersection(g.armc + angle, pole, g.eps);
    let tan_phi = g.phi.tan();
    let cos_phi = g.phi.cos();
    let chart = match system {
        WholeSign => equal((asc.to_degrees() / 30.0).floor() * FRAC_PI_6),
        Equal => equal(asc),
        EqualMc => equal(mc + FRAC_PI_2),
        Vehlow => equal(asc - PI / 12.0),
        Porphyry => porphyry(asc, mc),
        Sripati => {
            let p = porphyry(asc, mc);
            std::array::from_fn(|i| {
                let previous = p[(i + 11) % 12];
                unsigned(previous + unsigned(p[i] - previous) * 0.5)
            })
        }
        Placidus => {
            if g.above_polar_circle() {
                return None;
            }
            let tan_eps = g.eps.tan();
            let a = asin(tan_phi * tan_eps)?;
            let p11 = ((a / 3.0).sin() / tan_eps).atan();
            let p12 = ((2.0 * a / 3.0).sin() / tan_eps).atan();
            let c = |offset, pole, div| placidus_cusp(g.armc + offset, pole, g.phi, g.eps, div);
            quadrants(
                asc,
                mc,
                c(2.0 * PI / 3.0, p12, 1.5)?,
                c(5.0 * FRAC_PI_6, p11, 3.0)?,
                c(FRAC_PI_6, p11, 3.0)?,
                c(PI / 3.0, p12, 1.5)?,
            )
        }
        Koch => {
            if g.above_polar_circle() || cos_phi.abs() < SMALL {
                return None;
            }
            let sa = (mc.sin() * g.eps.sin() / cos_phi).clamp(-1.0, 1.0);
            let c = tan_phi.atan2((1.0 - sa * sa).max(0.0).sqrt());
            let a = (c.sin() * sa).clamp(-1.0, 1.0).asin() / 3.0;
            quadrants(
                asc,
                mc,
                cross(2.0 * PI / 3.0 + a, g.phi),
                cross(5.0 * FRAC_PI_6 + 2.0 * a, g.phi),
                cross(FRAC_PI_6 - 2.0 * a, g.phi),
                cross(PI / 3.0 - a, g.phi),
            )
        }
        Regiomontanus | PolichPage => {
            if cos_phi.abs() < SMALL {
                return None;
            }
            let (a, b) = if system == Regiomontanus {
                (0.5, FRAC_PI_6.cos())
            } else {
                (1.0 / 3.0, 2.0 / 3.0)
            };
            from_poles(g, asc, mc, (tan_phi * a).atan(), (tan_phi * b).atan())
        }
        Campanus => {
            let sin_phi = g.phi.sin();
            let p11 = asin(0.5 * sin_phi)?;
            let p12 = asin(FRAC_PI_6.cos() * sin_phi)?;
            let offset11 = 3.0_f64.sqrt().atan2(cos_phi);
            let offset12 = (1.0 / 3.0_f64.sqrt()).atan2(cos_phi);
            quadrants(
                asc,
                mc,
                cross(FRAC_PI_2 + offset12, p12),
                cross(FRAC_PI_2 + offset11, p11),
                cross(FRAC_PI_2 - offset11, p11),
                cross(FRAC_PI_2 - offset12, p12),
            )
        }
        Alcabitius => {
            let diurnal = ascendant_arc(asc, g.eps, g.phi)?;
            let nocturnal = PI - diurnal;
            quadrants(
                asc,
                mc,
                cross(PI - 2.0 * nocturnal / 3.0, 0.0),
                cross(PI - nocturnal / 3.0, 0.0),
                cross(diurnal / 3.0, 0.0),
                cross(2.0 * diurnal / 3.0, 0.0),
            )
        }
        Morinus | Meridian => std::array::from_fn(|i| {
            let ra = g.armc + ((i + 3) % 12) as f64 * FRAC_PI_6;
            if system == Meridian {
                midheaven(ra, g.eps)
            } else {
                unsigned((g.eps.cos() * ra.sin()).atan2(ra.cos()))
            }
        }),
    };
    chart.iter().all(|x| x.is_finite()).then_some(chart)
}
