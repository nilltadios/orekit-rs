//! Sums of periodic terms with secular amplitudes (Poisson series), as used for nutation and tides.
use super::dual::Dual;
use super::conventions::Conventions;
use super::series::{ARGUMENTS, GMST_MINUS_ERA};
use super::sidereal;
use super::era_from_ut1;
use crate::lof::Number;
use crate::math::lanes::Lanes;
use crate::math::second::Second;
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
pub(crate) fn polynomial_rate(c: &[f64], t: f64) -> f64 {
    c.iter().enumerate().skip(1).rev().fold(0.0, |p, (i, &a)| p * t + i as f64 * a) / JULIAN_CENTURY
}

/// Fundamental arguments at one date: GMST+pi, then the others in the order of `ARGUMENTS`.
pub struct Arguments { pub tc: f64, pub angle: [f64; 15], pub rate: [f64; 15] }

impl Arguments {
    /// Those of the 2010 conventions.
    pub fn new(date: Epoch) -> Self { Self::of(&ARGUMENTS, date) }
    pub(crate) fn of(coefficients: &[&[f64]; 14], date: Epoch) -> Self {
        let tc = date.since(Epoch::J2000) / JULIAN_CENTURY;
        let mut a = Self { tc, angle: [0.0; 15], rate: [0.0; 15] };
        for (o, c) in a.angle[1..].iter_mut().zip(coefficients) { *o = polynomial(c, tc); }
        a
    }
    /// Adds GMST+pi, given UT1-TAI in seconds.
    pub fn with_sidereal_time(mut self, date: Epoch, ut1_tai: f64) -> Self {
        self.angle[0] = era_from_ut1(date, ut1_tai) + polynomial(GMST_MINUS_ERA, self.tc) + PI;
        self
    }
    /// What the ocean tide terms of the Earth orientation need: sidereal time (from TT in place of UT1) and all rates.
    pub(super) fn tidal(conventions: Conventions, date: Epoch) -> Self { Self::sidereal(conventions, date, 32.184) }
    /// All arguments and their rates, given UT1-TAI in seconds.
    pub fn sidereal(conventions: Conventions, date: Epoch, ut1_tai: f64) -> Self {
        let mut a = Self::of(conventions.arguments(), date);
        let (gmst, rate) = conventions.mean_sidereal_time(date, ut1_tai);
        (a.angle[0], a.rate[0]) = (gmst + PI, rate);
        for (o, c) in a.rate[1..].iter_mut().zip(conventions.arguments()) { *o = polynomial_rate(c, a.tc); }
        a
    }
}

/// Compensated sums, in Orekit's term order.
#[inline(always)]
fn plain_sums<const K: usize, const N: usize>(sums: &[Sum; K], tc: f64, sin: &[f64; N], cos: &[f64; N]) -> [f64; K] {
    // one row per position in the sums; shorter sums end in zeros, which change nothing
    let mut v = [[0.0; K]; N];
    for (k, sum) in sums.iter().enumerate() {
        for (v, &(j, s, c)) in v.iter_mut().zip(sum.terms) {
            v[k] = s * sin[j as usize % N] + c * cos[j as usize % N];
        }
        for &(i, s, c) in sum.high {
            let j = sum.terms[i as usize].0 as usize;
            v[i as usize][k] = polynomial(s, tc) * sin[j] + polynomial(c, tc) * cos[j];
        }
    }
    let (mut high, mut low) = ([0.0; K], [0.0; K]);
    let longest = sums.iter().map(|s| s.terms.len()).max().unwrap_or(0);
    for x in &v[..longest] {
        for k in 0..K {
            let s = high[k] + x[k];
            let x1 = s - high[k];
            let h1 = s - x1;
            low[k] += (high[k] - h1) + (x[k] - x1);
            high[k] = s;
        }
    }
    std::array::from_fn(|k| high[k] + (low[k] + polynomial(sums[k].polynomial, tc)))
}

/// The values of [`dual_sums`] at a fixed date, where all derivatives are zero.
#[inline(always)]
fn fixed_sums<const K: usize, const N: usize>(sums: &[Sum; K], tc: f64, sin: &[f64; N], cos: &[f64; N]) -> [Dual; K] {
    std::array::from_fn(|k| {
        let sum = &sums[k];
        let mut row = [0.0; N];
        for (row, &(j, s, c)) in row.iter_mut().zip(sum.terms) { *row = s * sin[j as usize % N] + c * cos[j as usize % N]; }
        for &(i, s, c) in sum.high {
            let j = sum.terms[i as usize].0 as usize;
            row[i as usize] = polynomial(s, tc) * sin[j] + polynomial(c, tc) * cos[j];
        }
        Dual::constant(row[..sum.terms.len()].iter().fold(0.0, |v, x| v + x) + polynomial(sum.polynomial, tc))
    })
}

/// Sums with their time derivatives. They are not compensated, as in Orekit's version for differentiated numbers, so
/// values may differ from [`plain_sums`] in the last bits.
#[inline(always)]
fn dual_sums<const K: usize, const N: usize>(sums: &[Sum; K], tc: Dual, sin: &[f64; N], cos: &[f64; N], rate: &[f64; N]) -> [Dual; K] {
    let (mut sin_rate, mut cos_rate) = ([0.0; N], [0.0; N]);
    for j in 0..N { (sin_rate[j], cos_rate[j]) = (cos[j] * rate[j], -sin[j] * rate[j]); }
    let mut rows = [[Dual::constant(0.0); K]; N];
    for (k, sum) in sums.iter().enumerate() {
        // Orekit's compensated products with a constant amplitude round to the plain ones
        for (row, &(j, s, c)) in rows.iter_mut().zip(sum.terms) {
            let j = j as usize % N;
            row[k] = Dual { v: s * sin[j] + c * cos[j], d: s * sin_rate[j] + c * cos_rate[j] };
        }
        for &(i, s, c) in sum.high {
            let j = sum.terms[i as usize].0 as usize;
            rows[i as usize][k] = Dual::polynomial(s, tc) * Dual { v: sin[j], d: sin_rate[j] } + Dual::polynomial(c, tc) * Dual { v: cos[j], d: cos_rate[j] };
        }
    }
    let mut total = [Dual::constant(0.0); K];
    let longest = sums.iter().map(|s| s.terms.len()).max().unwrap_or(0);
    for row in &rows[..longest] { for k in 0..K { total[k] = total[k] + row[k]; } }
    std::array::from_fn(|k| total[k] + Dual::polynomial(sums[k].polynomial, tc))
}

/// Sums with two time derivatives, as [`dual_sums`]. `sin` and `cos` belong to the phases of the terms.
fn second_sums<const K: usize>(sums: &[Sum; K], tc: Second, sin_cos: impl Fn(usize) -> (Second, Second)) -> [Second; K] {
    std::array::from_fn(|k| {
        let sum = &sums[k];
        let mut high = sum.high.iter().peekable();
        let total = sum.terms.iter().enumerate().fold(Second::ZERO, |total, (i, &(j, s, c))| {
            let (sin, cos) = sin_cos(j as usize);
            total + match high.next_if(|h| h.0 as usize == i) {
                Some(&(_, s, c)) => sidereal::polynomial(s, tc) * sin + sidereal::polynomial(c, tc) * cos,
                None => sin * s + cos * c,
            }
        });
        debug_assert!(high.next().is_none());
        total + sidereal::polynomial(sum.polynomial, tc)
    })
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
    pub fn value(&self, a: &Arguments) -> [f64; K] {
        if self.multipliers.len() * W <= SHORT { self.sized_value::<SHORT>(a) } else { self.sized_value::<MAX>(a) }
    }

    fn sized_value<const N: usize>(&self, a: &Arguments) -> [f64; K] {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.value_avx2::<N>(a) };
        }
        self.value_anywhere::<N>(a)
    }

    /// Without the instructions of newer processors. A function of its own, or its tables would take stack beside those of the other one.
    #[inline(never)]
    fn value_anywhere<const N: usize>(&self, a: &Arguments) -> [f64; K] { self.value_impl::<N>(a) }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn value_avx2<const N: usize>(&self, a: &Arguments) -> [f64; K] { self.value_impl::<N>(a) }

    #[inline(always)]
    fn sin_cos<const N: usize>(&self, a: &Arguments, sin: &mut [f64; N], cos: &mut [f64; N]) {
        for (g, m) in self.multipliers.iter().enumerate() {
            let (s, c) = phase(m, &a.angle, (g + 1) * W > self.near).sin_cos();
            sin[g * W..(g + 1) * W].copy_from_slice(&s.0);
            cos[g * W..(g + 1) * W].copy_from_slice(&c.0);
        }
    }

    #[inline(always)]
    fn value_impl<const N: usize>(&self, a: &Arguments) -> [f64; K] {
        let mut sin = [0.0; N];
        let mut cos = [0.0; N];
        self.sin_cos(a, &mut sin, &mut cos);
        plain_sums(&self.sums, a.tc, &sin, &cos)
    }

    /// Values and time derivatives of the first `D` sums, for date `tc` and arguments `a`, and plain values of the `V` sums
    /// from number `from` on, for arguments `plain`. Both belong to one date, but Orekit rounds the time differently for
    /// the two kinds; sines and cosines are computed once if that made no difference. Without `plain`, its sums are zero.
    pub fn mixed<const D: usize, const V: usize>(&self, tc: Dual, a: &[Dual; 14], from: usize, plain: Option<&Arguments>) -> ([Dual; D], [f64; V]) {
        if self.multipliers.len() * W <= SHORT { self.sized_mixed::<D, V, SHORT>(tc, a, from, plain) }
        else { self.sized_mixed::<D, V, MAX>(tc, a, from, plain) }
    }

    fn sized_mixed<const D: usize, const V: usize, const N: usize>(&self, tc: Dual, a: &[Dual; 14], from: usize, plain: Option<&Arguments>) -> ([Dual; D], [f64; V]) {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.mixed_avx2::<D, V, N>(tc, a, from, plain) };
        }
        self.mixed_anywhere::<D, V, N>(tc, a, from, plain)
    }

    /// See [`Self::value_anywhere`].
    #[inline(never)]
    fn mixed_anywhere<const D: usize, const V: usize, const N: usize>(&self, tc: Dual, a: &[Dual; 14], from: usize, plain: Option<&Arguments>) -> ([Dual; D], [f64; V]) {
        self.mixed_impl::<D, V, N>(tc, a, from, plain)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn mixed_avx2<const D: usize, const V: usize, const N: usize>(&self, tc: Dual, a: &[Dual; 14], from: usize, plain: Option<&Arguments>) -> ([Dual; D], [f64; V]) {
        self.mixed_impl::<D, V, N>(tc, a, from, plain)
    }

    #[inline(always)]
    fn mixed_impl<const D: usize, const V: usize, const N: usize>(&self, tc: Dual, a: &[Dual; 14], from: usize, plain: Option<&Arguments>) -> ([Dual; D], [f64; V]) {
        let mut x = Arguments { tc: tc.v, angle: [0.0; 15], rate: [0.0; 15] };
        for (i, a) in a.iter().enumerate() { (x.angle[i + 1], x.rate[i + 1]) = (a.v, a.d); }
        let mut sin = [0.0; N];
        let mut cos = [0.0; N];
        let mut rate = [0.0; N];
        self.sin_cos(&x, &mut sin, &mut cos);
        let sums = self.sums[..D].try_into().unwrap();
        let duals = if tc.d == 0.0 { fixed_sums(sums, tc.v, &sin, &cos) } else {
            for (g, m) in self.multipliers.iter().enumerate() {
                rate[g * W..(g + 1) * W].copy_from_slice(&phase(m, &x.rate, (g + 1) * W > self.near).0);
            }
            dual_sums(sums, tc, &sin, &cos, &rate)
        };
        let Some(plain) = plain else { return (duals, [0.0; V]) };
        if plain.tc != x.tc || plain.angle[1..] != x.angle[1..] { self.sin_cos(plain, &mut sin, &mut cos); }
        (duals, plain_sums(self.sums[from..from + V].try_into().unwrap(), plain.tc, &sin, &cos))
    }

    /// The first `D` sums with two time derivatives, for the arguments `a` without sidereal time.
    pub(super) fn twice<const D: usize>(&self, tc: Second, a: &[Second; 14]) -> [Second; D] {
        let of = |f: fn(&Second) -> f64| std::array::from_fn(|i| if i == 0 { 0.0 } else { f(&a[i - 1]) });
        let (angle, rate, bend) = (Arguments { tc: tc.v, angle: of(|a| a.v), rate: [0.0; 15] }, of(|a| a.d), of(|a| a.dd));
        let mut sin = [0.0; MAX];
        let mut cos = [0.0; MAX];
        let mut rates = [0.0; MAX];
        let mut bends = [0.0; MAX];
        self.sin_cos(&angle, &mut sin, &mut cos);
        for (g, m) in self.multipliers.iter().enumerate() {
            let planets = (g + 1) * W > self.near;
            rates[g * W..(g + 1) * W].copy_from_slice(&phase(m, &rate, planets).0);
            bends[g * W..(g + 1) * W].copy_from_slice(&phase(m, &bend, planets).0);
        }
        second_sums(self.sums[..D].try_into().unwrap(), tc, |j| {
            let (s, c, phase) = (sin[j], cos[j], Second { v: 0.0, d: rates[j], dd: bends[j] });
            (phase.compose([s, c, -s]), phase.compose([c, -s, -c]))
        })
    }

    /// Time derivative of output `k`, for series with constant amplitudes and no polynomial.
    pub fn constant_rate(&self, k: usize, a: &Arguments) -> f64 {
        let mut sin = [0.0; MAX];
        let mut cos = [0.0; MAX];
        let mut rate = [0.0; MAX];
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
