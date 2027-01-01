//! Numbers and polynomials that the averaged equations are made of.
use super::term::Term;
use crate::math::fast::{exp, powi};
use crate::math::polynomial::Polynomial;
use crate::math::special::log_gamma;
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

/// V_n^s by n and s, for n below `order`.
pub fn v(order: usize) -> Vec<Vec<f64>> {
    let mut v: Vec<Vec<f64>> = (0..order).map(|n| vec![0.0; n + 1]).collect();
    for n in 0..order {
        for s in (0..=n).rev().step_by(2) {
            v[n][s] = if n == 0 { 1.0 } else if n == s { v[n - 1][n - 1] / (2.0 * n as f64) }
                else { v[n - 2][s] * (-(n as f64 - 2.0) + s as f64 - 1.0) / ((n - 2) as f64 + s as f64 + 2.0) };
        }
    }
    v
}

/// Q_n^s(gamma) by n and s, for n up to `max` and s up to `order` + 1.
pub(crate) fn q<T: Term>(gamma: T, max: usize, order: usize) -> Vec<Vec<T>> {
    let columns = (order + 1).min(max) + 1;
    let mut q: Vec<Vec<T>> = vec![vec![T::ONE]];
    for n in 1..=max {
        let row = (0..(n + 1).min(columns)).map(|s| {
            let (nf, sf) = (n as f64, s as f64);
            // a factor, gamma and an earlier one
            let by = |f: f64, q: T| T::either(|| gamma * f * q, || q * gamma * f);
            if n == s { q[s - 1][s - 1] * (2.0 * sf - 1.0) }
            else if n == s + 1 { by(2.0 * sf + 1.0, q[s][s]) }
            else { (by(2.0 * nf - 1.0, q[n - 1][s]) - q[n - 2][s] * (nf + sf - 1.0)) / (n - s) as f64 }
        }).collect();
        q.push(row);
    }
    q
}

/// G_s and H_s for s up to `order`.
pub(crate) fn g_h<T: Term>([k, h]: [T; 2], [alpha, beta]: [T; 2], order: usize) -> Vec<[T; 2]> {
    let (a, b) = (h * alpha - k * beta, k * alpha + h * beta);
    let mut all = vec![[T::ONE, T::ZERO]];
    for s in 0..order {
        let [g, h] = all[s];
        all.push([b * g - a * h, a * g + b * h]);
    }
    all
}

/// n! as from Hipparchus' `CombinatoricsUtils`.
pub fn factorial(n: i32) -> f64 {
    if n < 21 { return (1..=n as u64).product::<u64>() as f64; }
    (exp(log_gamma((n + 1) as f64)) + 0.5).floor()
}

/// Upper bound of a Hansen coefficient over chi^l, for the choice of the largest power of the eccentricity.
pub fn hansen_bound(chi2: f64, power: f64, n: i32, l: i32) -> f64 {
    if n < l + 2 { return power; }
    let mut last = power;
    let mut bound = (l + 1) as f64 * chi2 * power;
    for j in l + 3..=n {
        let before = std::mem::replace(&mut last, bound);
        bound = (j - 1) as f64 * chi2 * ((2 * j - 3) as f64 * last - (j - 2) as f64 * before) / ((j - 1) * (j - 1) - l * l) as f64;
    }
    bound
}

/// Upper bound of an inclination function; `sign` is 1 or -1.
pub fn inclination_bound(gamma: f64, n: i32, l: i32, m: i32, sign: i32) -> f64 {
    let sin2 = 1.0 - gamma * gamma;
    let bound = powi(f64::max(0.03, sin2.sqrt()), (l - m * sign) as i64) * powi(1.0 + gamma, (m * sign) as i64);
    if n <= l { return bound; }
    let mut slope = ((l + 1) * sign) as f64;
    let mut value = slope * gamma - m as f64;
    let (mut before, mut slope_before) = (1.0, 0.0);
    for i in l + 2..=n {
        let (less, both) = (i - 1, 2 * i - 1);
        let below = (less * (i * i - l * l)) as f64;
        let old = (i * (less * less - m * m)) as f64;
        let rise = (both * i * less * sign) as f64;
        let factor = rise * gamma - (both * (m * l)) as f64;
        let next = (factor * value - old * before) / below;
        let next_slope = (factor * slope - old * slope_before + rise * value) / below;
        (before, slope_before) = (value, slope);
        (value, slope) = (next, next_slope);
    }
    bound * (value * value + slope * slope * sin2 / ((n - l) * (n + l + 1)) as f64).sqrt()
}

/// Real and imaginary part of the powers of k + i h, by exponent, and their derivatives.
pub struct Powers<T>(Vec<[T; 2]>);

impl<T: Term> Powers<T> {
    pub fn new(k: T, h: T, max: usize) -> Self {
        let mut all = vec![[T::ONE, T::ZERO], [k, h]];
        // Hipparchus compensates the products of plain numbers only
        let sum = |a: [T; 2], b: [T; 2]| T::either(|| T::combine(a, b), || a[0] * b[0] + a[1] * b[1]);
        for j in 1..max { let [c, s] = all[j]; all.push([sum([c, -s], [k, h]), sum([c, s], [h, k])]); }
        Self(all)
    }
    pub fn get(&self, j: i32) -> [T; 2] { self.0[j as usize] }
    /// Derivatives of both with respect to k.
    pub fn by_k(&self, j: i32) -> [T; 2] { if j == 0 { [T::ZERO; 2] } else { self.get(j - 1).map(|x| x * j as f64) } }
    /// Derivatives of both with respect to h.
    pub fn by_h(&self, j: i32) -> [T; 2] { if j == 0 { [T::ZERO; 2] } else { let [c, s] = self.get(j - 1); [s * -j as f64, c * j as f64] } }
}

/// Exact fraction with a positive denominator, in lowest terms.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Fraction { n: i128, d: i128 }

impl Fraction {
    fn new(n: i128, d: i128) -> Self {
        let (mut a, mut b) = (n.unsigned_abs(), d.unsigned_abs());
        while b != 0 { (a, b) = (b, a % b); }
        let g = if d < 0 { -(a as i128) } else { a as i128 };
        Self { n: n / g, d: d / g }
    }
    fn times(self, o: Self) -> Option<Self> {
        // dividing first keeps the numbers small
        let (a, b) = (Self::new(self.n, o.d), Self::new(o.n, self.d));
        Some(Self::new(a.n.checked_mul(b.n)?, a.d.checked_mul(b.d)?))
    }
    fn plus(self, o: Self) -> Option<Self> {
        let common = Self::new(self.d, o.d);
        Some(Self::new(self.n.checked_mul(common.d)?.checked_add(o.n.checked_mul(common.n)?)?, self.d.checked_mul(common.d)?))
    }
    fn value(self) -> f64 { self.n as f64 / self.d as f64 }
}

/// Jacobi polynomial of a degree with parameters v and w. `None` if the fractions become too large.
pub fn jacobi(degree: i32, v: i32, w: i32) -> Option<Polynomial> {
    let zero = Fraction { n: 0, d: 1 };
    let (mut before, mut last) = (vec![], vec![Fraction { n: 1, d: 1 }]);
    if degree > 0 { (before, last) = (last, vec![Fraction::new((v - w) as i128, 2), Fraction::new((2 + v + w) as i128, 2)]); }
    let (v, w) = (v as i128, w as i128);
    for k in 2..=degree as i128 {
        let kvw = k + v + w;
        let twice = kvw + k;
        let d = 2 * k * kvw * (twice - 2);
        let (a, b, c) = (Fraction::new((twice - 1) * (v * v - w * w), d), Fraction::new((twice - 1) * twice * (twice - 2), d), Fraction::new(-2 * (k + v - 1) * (k + w - 1) * twice, d));
        let at = |p: &[Fraction], i: usize| p.get(i).copied().unwrap_or(zero);
        let next = (0..=k as usize).map(|i| {
            let same = at(&last, i).times(a)?.plus(at(&before, i).times(c)?)?;
            same.plus(if i == 0 { zero } else { at(&last, i - 1).times(b)? })
        }).collect::<Option<Vec<_>>>()?;
        (before, last) = (last, next);
    }
    Some(Polynomial::new(last.into_iter().map(Fraction::value).collect()))
}

/// Value and derivative, rounded as in Orekit.
pub(crate) fn value_and_slope<T: Term>(p: &Polynomial, x: T) -> (T, T) { T::either(|| plain_value_and_slope(p, x), || p.value_and_slope_at(x)) }

fn plain_value_and_slope<T: Term>(p: &Polynomial, x: T) -> (T, T) {
    let c = p.coefficients();
    let degree = c.len() - 1;
    let (mut value, mut slope) = (T::constant(c[degree]), T::constant(c[degree] * degree as f64));
    for j in (1..degree).rev() {
        value = value * x + T::constant(c[j]);
        slope = slope * x + T::constant(c[j] * j as f64);
    }
    if degree > 0 { value = value * x + T::constant(c[0]); }
    (value, slope)
}

/// (n + m)! (n - m)! / ((n + s)! (n - s)!). `None` if that is too large.
pub fn factorials_ratio(m: i32, n: i32, s: i32) -> Option<f64> {
    let mut ratio = Fraction { n: 1, d: 1 };
    let (m, n, s) = (m as i128, n as i128, s.abs() as i128);
    for i in 1..=m { ratio = ratio.times(Fraction::new(n + i, n - (i - 1)))?; }
    for i in 1..=s { ratio = ratio.times(Fraction::new(n - (i - 1), n + i))?; }
    Some(ratio.value())
}

/// Newcomb operators, polynomials of n whose coefficients are polynomials of s, made on demand. They are the same for all fields and orbits, so that each thread keeps them, as Orekit does.
#[derive(Default)]
pub struct Newcomb;

thread_local! { static NEWCOMB: RefCell<HashMap<[i32; 2], Rc<Vec<Polynomial>>>> = RefCell::default(); }

impl Newcomb {
    pub fn get(&mut self, rho: i32, sigma: i32, n: i32, s: i32) -> f64 {
        let (mut value, mut power) = (0.0, 1.0);
        for p in &*self.polynomials(rho, sigma) {
            value += p.value(s as f64) * power;
            power *= n as f64;
        }
        value
    }

    fn polynomials(&self, rho: i32, sigma: i32) -> Rc<Vec<Polynomial>> {
        if let Some(p) = NEWCOMB.with_borrow(|made| made.get(&[rho, sigma]).cloned()) { return p; }
        let list = |rows: &[&[f64]]| rows.iter().map(|r| Polynomial::new(r.to_vec())).collect::<Vec<_>>();
        let result = match [rho, sigma] {
            [0, 0] => list(&[&[1.0]]),
            [0, 1] => list(&[&[0.0, -1.0], &[-0.5]]),
            [1, 0] => list(&[&[0.0, 1.0], &[-0.5]]),
            [1, 1] => list(&[&[1.5, 0.0, -1.0], &[1.25], &[0.25]]),
            _ => {
                let d = 1.0 / (4.0 * (rho + sigma) as f64);
                let (d2, d4) = (2.0 * d, 4.0 * d);
                let mut sum = Vec::new();
                if rho >= 2 { sum = products(&list(&[&[0.0, d], &[-d]]), &shifted(&self.polynomials(rho - 2, sigma), 2.0)); }
                if rho >= 1 && sigma >= 1 { sum = sums(&sum, &products(&list(&[&[1.0 + d4], &[d2 + d4]]), &self.polynomials(rho - 1, sigma - 1))); }
                if rho >= 1 { sum = sums(&sum, &products(&list(&[&[0.0, d4], &[-d2]]), &shifted(&self.polynomials(rho - 1, sigma), 1.0))); }
                if sigma >= 2 { sum = sums(&sum, &products(&list(&[&[0.0, -d], &[-d]]), &shifted(&self.polynomials(rho, sigma - 2), -2.0))); }
                if sigma >= 1 { sum = sums(&sum, &products(&list(&[&[0.0, -d4], &[-d2]]), &shifted(&self.polynomials(rho, sigma - 1), -1.0))); }
                sum
            }
        };
        let result = Rc::new(result);
        NEWCOMB.with_borrow_mut(|made| made.insert([rho, sigma], result.clone()));
        result
    }
}

fn products(a: &[Polynomial], b: &[Polynomial]) -> Vec<Polynomial> {
    let mut all = vec![Polynomial::constant(0.0); a.len() + b.len() - 1];
    for (i, a) in a.iter().enumerate() { for (j, b) in b.iter().enumerate() { all[i + j] = all[i + j].plus(&a.times(b)); } }
    all
}

fn sums(a: &[Polynomial], b: &[Polynomial]) -> Vec<Polynomial> {
    (0..a.len().max(b.len())).map(|i| match (a.get(i), b.get(i)) { (Some(a), Some(b)) => a.plus(b), (a, b) => a.or(b).expect("one of them is long enough").clone() }).collect()
}

/// The polynomials of s + `shift`.
fn shifted(all: &[Polynomial], shift: f64) -> Vec<Polynomial> {
    all.iter().map(|p| {
        let c = p.coefficients();
        let mut new = vec![0.0; c.len()];
        // Pascal's triangle
        let mut row = vec![1.0; c.len()];
        for (i, new) in new.iter_mut().enumerate() {
            if i > 0 { for j in 1..c.len() { row[j] += row[j - 1]; } }
            let mut power = 1.0;
            for (j, c) in c[i..].iter().enumerate() {
                *new += row[j] * c * power;
                power *= shift;
            }
        }
        Polynomial::new(new)
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first step of the recurrence is that of Orekit from left to right, which is not the same with the last two factors together.
    #[test]
    fn a_bound_is_rounded_like_orekit() {
        let (chi2, power) = (1.6257203041080541, 0.06552885923981311);
        assert_eq!(hansen_bound(chi2, power, 4, 2), 3.0 * chi2 * power);
        assert_ne!(3.0 * chi2 * power, 3.0 * (chi2 * power));
        assert_eq!([hansen_bound(chi2, power, 3, 2), hansen_bound(2.0, 3.0, 4, 1)], [power, 40.5]);
    }
}
