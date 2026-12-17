//! The common MAR099, PLU060 (Charon) and NEP098 segmented residual evaluator.

use super::{
    centuries, chebyshev, j2000_days, plane_to_ecliptic, polynomial, unit_coordinate, Harmonic,
    Jet, JulianDate, J2000,
};

pub(super) struct Residual {
    pub(super) start: f64,
    pub(super) end: f64,
    pub(super) segment_days: f64,
    pub(super) blend_days: f64,
    pub(super) segments: usize,
    pub(super) plane: &'static [[f64; 3]; 3],
    pub(super) carrier: &'static [f64],
    pub(super) base: &'static [f64],
    pub(super) base_count: usize,
    pub(super) base_harmonics: usize,
    pub(super) base_degree: usize,
    pub(super) residual: &'static [f64],
    pub(super) residual_count: usize,
    pub(super) residual_degree: usize,
    pub(super) residual_harmonics: usize,
    pub(super) amplitude_degree: usize,
}

impl Residual {
    fn base_channel<const ORDER: u8>(
        &self,
        channel: usize,
        u: Jet<ORDER>,
        carrier: Jet<ORDER>,
    ) -> Jet<ORDER> {
        let basis = chebyshev(u, self.base_degree);
        let mut coefficients = self.base[channel * self.base_count..].iter().copied();
        let mut value = Jet::default();
        for term in &basis[..=self.base_degree] {
            value = value + *term * coefficients.next().unwrap();
        }
        let fundamental = Harmonic::phase(carrier);
        let mut harmonic = fundamental;
        for i in 0..self.base_harmonics {
            let cosine = coefficients.next().unwrap();
            let sine = coefficients.next().unwrap();
            value = value + (harmonic.cos * cosine + harmonic.sin * sine);
            if i + 1 < self.base_harmonics {
                harmonic = harmonic.mul(fundamental);
            }
        }
        value
    }

    fn segment_channel<const ORDER: u8>(
        &self,
        index: usize,
        channel: usize,
        tdb: JulianDate,
        carrier: Jet<ORDER>,
    ) -> Jet<ORDER> {
        let start = self.start + index as f64 * self.segment_days;
        let end = if index + 1 < self.segments {
            start + self.segment_days
        } else {
            self.end
        };
        let coordinate = unit_coordinate(tdb, start, end);
        let polynomial = chebyshev(coordinate, self.residual_degree);
        let amplitude = chebyshev(coordinate, self.amplitude_degree);
        let mut coefficients = self.residual[(index * 3 + channel) * self.residual_count..]
            .iter()
            .copied();
        let mut value = Jet::default();
        for term in &polynomial[..=self.residual_degree] {
            value = value + *term * coefficients.next().unwrap();
        }
        let fundamental = Harmonic::phase(carrier);
        let mut harmonic = fundamental;
        for i in 0..self.residual_harmonics {
            let mut cosine = Jet::default();
            let mut sine = Jet::default();
            for term in &amplitude[..=self.amplitude_degree] {
                cosine = cosine + *term * coefficients.next().unwrap();
            }
            for term in &amplitude[..=self.amplitude_degree] {
                sine = sine + *term * coefficients.next().unwrap();
            }
            value = value + (cosine * harmonic.cos + sine * harmonic.sin);
            if i + 1 < self.residual_harmonics {
                harmonic = harmonic.mul(fundamental);
            }
        }
        value
    }

    fn channel<const ORDER: u8>(
        &self,
        channel: usize,
        tdb: JulianDate,
        carrier: Jet<ORDER>,
    ) -> Jet<ORDER> {
        let elapsed = j2000_days(tdb) - (self.start - J2000);
        let index = ((elapsed / self.segment_days).floor() as usize).min(self.segments - 1);
        let start = self.start + index as f64 * self.segment_days;
        let local = elapsed - index as f64 * self.segment_days;
        let half = self.blend_days / 2.0;
        let blend = if self.blend_days > 0.0 && index > 0 && local < half {
            Some((index - 1, index, start))
        } else if self.blend_days > 0.0
            && index + 1 < self.segments
            && local > self.segment_days - half
        {
            Some((index, index + 1, start + self.segment_days))
        } else {
            None
        };
        if let Some((left, right, boundary)) = blend {
            let left = self.segment_channel(left, channel, tdb, carrier);
            let right = self.segment_channel(right, channel, tdb, carrier);
            let x = Jet::new(j2000_days(tdb) - ((boundary - half) - J2000), 1.0, 0.0);
            let unit = x / self.blend_days;
            let weight = unit * unit * (Jet::constant(3.0) - unit * 2.0);
            return left * (Jet::constant(1.0) - weight) + right * weight;
        }
        self.segment_channel(index, channel, tdb, carrier)
    }

    pub(super) fn ecliptic<const ORDER: u8>(&self, tdb: JulianDate) -> [Jet<ORDER>; 3] {
        let u = unit_coordinate(tdb, self.start, self.end);
        let carrier = polynomial(self.carrier, centuries(tdb));
        let radius = self.base_channel(0, u, carrier) + self.channel(0, tdb, carrier);
        let phase = carrier + self.base_channel(1, u, carrier) + self.channel(1, tdb, carrier);
        let height = self.base_channel(2, u, carrier) + self.channel(2, tdb, carrier);
        plane_to_ecliptic(self.plane, radius, phase, height)
    }
}
