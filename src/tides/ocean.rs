//! Ocean tides: a sum of waves, each with its own frequency and pattern on the Earth.
use super::waves::Waves;
use super::{pole_wobble, ARC_SECOND};
use crate::frames::poisson::Arguments;
use crate::frames::{Conventions, EopValues};
use crate::math::fast::sin_cos;
use crate::propagation::Gravity;
use crate::time::Epoch;

/// Changes of the gravity field for a list of waves.
#[derive(Clone, Debug)]
pub struct OceanTides { pub(crate) field: Gravity, waves: Vec<Wave>, pole: Option<usize>, pub(super) conventions: Conventions }

#[derive(Clone, Debug)]
struct Wave {
    /// Multipliers of GMST+pi, l, l', F, D and Omega.
    multipliers: [f64; 6],
    /// Where runs of `terms` go: first coefficient and length.
    runs: Vec<(usize, usize)>,
    /// What multiplies the cosine and then the sine of the phase, for C and S.
    terms: Vec<[f64; 4]>,
}

impl Wave {
    fn new(doodson: i32, field: &Gravity, pattern: impl Fn(usize, usize) -> Option<[f64; 4]>) -> Self {
        let digit = |k: u32| doodson / 10i32.pow(k) % 10 - 5;
        let (ps, n, p, h, s, tau) = (digit(0), digit(1), digit(2), digit(3), digit(4), digit(5) + 5);
        let f = -tau + s + h + p + ps;
        let mut wave = Self { multipliers: [tau, -p, -ps, f, -h - ps, f - n].map(f64::from), runs: Vec::new(), terms: Vec::new() };
        for (i, (n, m)) in field.terms().enumerate() {
            let Some([c_plus, s_plus, c_minus, s_minus]) = pattern(n, m) else { continue };
            wave.terms.push([c_plus + c_minus, s_plus - s_minus, s_plus + s_minus, -(c_plus - c_minus)]);
            match wave.runs.last_mut() {
                Some((start, len)) if *start + *len == i => *len += 1,
                _ => wave.runs.push((i, 1)),
            }
        }
        wave
    }

    /// Adds this wave to the coefficients (equation 6.15).
    #[inline(always)]
    fn add(&self, a: &Arguments, cs: &mut [[f64; 2]]) {
        let phase = self.multipliers.iter().zip(&a.angle).fold(0.0, |s, (m, a)| s + m * a);
        let (sin, cos) = sin_cos(phase);
        let mut terms = &self.terms[..];
        for &(start, len) in &self.runs {
            let (now, rest) = terms.split_at(len);
            terms = rest;
            for (o, t) in cs[start..start + len].iter_mut().zip(now) {
                o[0] += t[0] * cos + t[2] * sin;
                o[1] += t[1] * cos + t[3] * sin;
            }
        }
    }
}

impl OceanTides {
    /// The same tides with another central attraction.
    pub(crate) fn attracting(&self, mu: f64) -> Self {
        let mut new = self.clone();
        new.field.mu = mu;
        new
    }
    pub(crate) fn mu(&self) -> f64 { self.field.mu }

    /// `ae` and `mu` are those of the main gravity field. `pole` adds the ocean pole tide.
    pub fn new(ae: f64, mu: f64, waves: &Waves, pole: bool) -> Self { Self::iers(ae, mu, waves, pole, Conventions::Iers2010) }

    /// The same by other conventions, of which only those of 2010 have an ocean pole tide.
    pub fn iers(ae: f64, mu: f64, waves: &Waves, pole: bool, conventions: Conventions) -> Self {
        let field = Gravity::without_coefficients(waves.degree, waves.order, ae, mu);
        let pole = field.terms().position(|t| t == (2, 1)).filter(|_| pole && conventions == Conventions::Iers2010);
        let waves = waves.iter().map(|(doodson, pattern)| Wave::new(doodson, &field, pattern)).collect();
        Self { field, waves, pole, conventions }
    }

    /// Degree and order of the coefficients, in the order of [`super::TideWork::ocean`].
    pub fn terms(&self) -> impl Iterator<Item = (usize, usize)> + use<> { self.field.terms() }

    pub(super) fn coefficients(&self, a: &Arguments, date: Epoch, e: &EopValues, cs: &mut Vec<[f64; 2]>) {
        cs.clear();
        cs.resize(self.field.terms().count(), [0.0; 2]);
        self.add_waves(a, cs);
        if let Some(i) = self.pole {
            // equation 6.24
            let [m1, m2] = pole_wobble(date, e);
            cs[i][0] += -2.1778e-10 * (m1 - 0.01724 * m2) / ARC_SECOND;
            cs[i][1] += -1.7232e-10 * (m2 - 0.03365 * m1) / ARC_SECOND;
        }
    }

    fn add_waves(&self, a: &Arguments, cs: &mut [[f64; 2]]) {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.add_waves_avx2(a, cs) };
        }
        self.add_waves_impl(a, cs)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn add_waves_avx2(&self, a: &Arguments, cs: &mut [[f64; 2]]) { self.add_waves_impl(a, cs) }

    #[inline(always)]
    fn add_waves_impl(&self, a: &Arguments, cs: &mut [[f64; 2]]) { for wave in &self.waves { wave.add(a, cs); } }
}
