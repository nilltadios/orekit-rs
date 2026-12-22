//! Sums of periodic terms with secular amplitudes (Poisson series), as used for nutation and tides.
use super::dual::Dual;
use super::series::{ARGUMENTS, GMST_MINUS_ERA};
use super::{era_from_ut1, ERA_RATE};
use crate::math::lanes::Lanes;
use crate::time::{Epoch, JULIAN_CENTURY};
use std::f64::consts::PI;

const W: usize = 8;
/// Largest number of terms in any series, for the on-stack work space.
const MAX: usize = 2048;
/// The same for the short series, which need much less of it.
const SHORT: usize = 128;

pub struct Series<const K: usize> {
    /// The first `near` terms involve only the Moon and the Sun.
    pub near: usize,
    /// Integer multipliers of the 15 arguments, for groups of eight terms.
    pub multipliers: &'static [[[i8; W]; 15]],
    pub sums: [Sum; K],
}

/// One output: a polynomial plus terms (argument index, sine and cosine amplitudes).
pub struct Sum {
    pub polynomial: &'static [f64],
    pub terms: &'static [(u16, f64, f64)],
    /// Terms whose amplitudes vary with time: position in `terms`, then sine and cosine polynomials.
    pub high: &'static [(u16, &'static [f64], &'static [f64])],
}

#[inline]
pub fn polynomial(c: &[f64], t: f64) -> f64 { c.iter().rev().fold(0.0, |p, &a| p * t + a) }

/// Derivative with respect to seconds of a polynomial in Julian centuries.
fn polynomial_rate(c: &[f64], t: f64) -> f64 {
    c.iter().enumerate().skip(1).rev().fold(0.0, |p, (i, &a)| p * t + i as f64 * a) / JULIAN_CENTURY
}

/// Fundamental arguments at one date: GMST+pi, then `ARGUMENTS` in order.
pub struct Arguments { pub tc: f64, pub angle: [f64; 15], pub rate: [f64; 15] }

impl Arguments {
    pub fn new(date: Epoch) -> Self {
        let tc = date.since(Epoch::J2000) / JULIAN_CENTURY;
        let mut a = Self { tc, angle: [0.0; 15], rate: [0.0; 15] };
        for (o, c) in a.angle[1..].iter_mut().zip(&ARGUMENTS) { *o = polynomial(c, tc); }
        a
    }
    /// Adds GMST+pi, given UT1-TAI in seconds.
    pub fn with_sidereal_time(mut self, date: Epoch, ut1_tai: f64) -> Self {
        self.angle[0] = era_from_ut1(date, ut1_tai) + polynomial(GMST_MINUS_ERA, self.tc) + PI;
        self
    }
    /// Adds what the ocean tide terms of the Earth orientation need: sidereal time (from TT in place of UT1) and all rates.
    pub fn with_tides(self, date: Epoch) -> Self { self.with_sidereal_time(date, 32.184).with_rates() }
    /// Adds all rates.
    pub fn with_rates(mut self) -> Self {
        self.rate[0] = ERA_RATE + polynomial_rate(GMST_MINUS_ERA, self.tc);
        for (o, c) in self.rate[1..].iter_mut().zip(&ARGUMENTS) { *o = polynomial_rate(c, self.tc); }
        self
    }
}

/// Phase of each term (`angle` or `rate`), eight at a time.
#[inline(always)]
fn phase(m: &[[i8; W]; 15], a: &[f64; 15], planets: bool) -> Lanes<W> {
    let col = |k: usize| Lanes(m[k].map(|v| v as f64));
    // a zero first product changes nothing, so every kind of term can share this order
    let mut s = col(0) * a[0];
    for k in 1..if planets { 15 } else { 6 } { s = s + col(k) * a[k]; }
    s
}

impl<const K: usize> Series<K> {
    pub fn value(&self, a: &Arguments) -> [f64; K] { self.values(a).0 }

    /// The values, and what they are if the sums are not compensated, which is Orekit's way for differentiated numbers.
    pub fn values(&self, a: &Arguments) -> ([f64; K], [f64; K]) {
        if self.multipliers.len() * W <= SHORT { self.sized_value::<SHORT>(a) } else { self.sized_value::<MAX>(a) }
    }

    fn sized_value<const N: usize>(&self, a: &Arguments) -> ([f64; K], [f64; K]) {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.value_avx2::<N>(a) };
        }
        self.value_impl::<N>(a)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn value_avx2<const N: usize>(&self, a: &Arguments) -> ([f64; K], [f64; K]) { self.value_impl::<N>(a) }

    #[inline(always)]
    fn sin_cos<const N: usize>(&self, a: &Arguments, sin: &mut [f64; N], cos: &mut [f64; N]) {
        for (g, m) in self.multipliers.iter().enumerate() {
            let (s, c) = phase(m, &a.angle, (g + 1) * W > self.near).sin_cos();
            sin[g * W..(g + 1) * W].copy_from_slice(&s.0);
            cos[g * W..(g + 1) * W].copy_from_slice(&c.0);
        }
    }

    #[inline(always)]
    fn value_impl<const N: usize>(&self, a: &Arguments) -> ([f64; K], [f64; K]) {
        let (mut sin, mut cos) = ([0.0; N], [0.0; N]);
        self.sin_cos(a, &mut sin, &mut cos);
        // one row per position in the sums; shorter sums end in zeros, which change nothing
        let mut v = [[0.0; K]; N];
        for (k, sum) in self.sums.iter().enumerate() {
            for (v, &(j, s, c)) in v.iter_mut().zip(sum.terms) {
                v[k] = s * sin[j as usize % N] + c * cos[j as usize % N];
            }
            for &(i, s, c) in sum.high {
                let j = sum.terms[i as usize].0 as usize;
                v[i as usize][k] = polynomial(s, a.tc) * sin[j] + polynomial(c, a.tc) * cos[j];
            }
        }
        // compensated summation, in Orekit's term order
        let (mut high, mut low) = ([0.0; K], [0.0; K]);
        let longest = self.sums.iter().map(|s| s.terms.len()).max().unwrap_or(0);
        for x in &v[..longest] {
            for k in 0..K {
                let s = high[k] + x[k];
                let x1 = s - high[k];
                let h1 = s - x1;
                low[k] += (high[k] - h1) + (x[k] - x1);
                high[k] = s;
            }
        }
        let rest: [f64; K] = std::array::from_fn(|k| polynomial(self.sums[k].polynomial, a.tc));
        (std::array::from_fn(|k| high[k] + (low[k] + rest[k])), std::array::from_fn(|k| high[k] + rest[k]))
    }

    /// Values with their time derivatives, for date `tc` and arguments `a`. The sums are not compensated,
    /// as in Orekit's version for differentiated numbers, so values may differ from [`Series::value`] in the last bits.
    pub fn dual(&self, tc: Dual, a: &[Dual; 14]) -> [Dual; K] {
        let mut x = Arguments { tc: tc.v, angle: [0.0; 15], rate: [0.0; 15] };
        for (i, a) in a.iter().enumerate() { (x.angle[i + 1], x.rate[i + 1]) = (a.v, a.d); }
        let (mut sin, mut cos, mut rate) = ([0.0; MAX], [0.0; MAX], [0.0; MAX]);
        self.sin_cos(&x, &mut sin, &mut cos);
        for (g, m) in self.multipliers.iter().enumerate() {
            rate[g * W..(g + 1) * W].copy_from_slice(&phase(m, &x.rate, (g + 1) * W > self.near).0);
        }
        std::array::from_fn(|k| {
            let sum = &self.sums[k];
            let mut high = sum.high.iter().peekable();
            let mut total = Dual::constant(0.0);
            for (i, &(j, s, c)) in sum.terms.iter().enumerate() {
                let j = j as usize;
                let (sin, cos) = (Dual { v: sin[j], d: cos[j] * rate[j] }, Dual { v: cos[j], d: -sin[j] * rate[j] });
                total = total + match high.next_if(|h| h.0 as usize == i) {
                    Some(&(_, s, c)) => Dual::polynomial(s, tc) * sin + Dual::polynomial(c, tc) * cos,
                    None => sin * s + cos * c,
                };
            }
            total + Dual::polynomial(sum.polynomial, tc)
        })
    }

    /// Time derivative of output `k`, for series with constant amplitudes and no polynomial.
    pub fn constant_rate(&self, k: usize, a: &Arguments) -> f64 {
        let (mut sin, mut cos, mut rate) = ([0.0; MAX], [0.0; MAX], [0.0; MAX]);
        self.sin_cos(a, &mut sin, &mut cos);
        for (g, m) in self.multipliers.iter().enumerate() {
            rate[g * W..(g + 1) * W].copy_from_slice(&phase(m, &a.rate, (g + 1) * W > self.near).0);
        }
        debug_assert!(self.sums[k].high.is_empty() && self.sums[k].polynomial.is_empty());
        self.sums[k].terms.iter().fold(0.0, |v, &(j, s, c)| {
            let j = j as usize;
            v + ((0.0 - c * rate[j]) * sin[j] + (0.0 + s * rate[j]) * cos[j])
        })
    }
}
