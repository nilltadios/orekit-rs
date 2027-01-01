//! Polynomials and their roots, by Laguerre's method or by formulas, with the rounding of Hipparchus' `PolynomialFunction`, `LaguerreSolver` and `Complex`.
use super::fast::hypot;
use super::gradient::Real;
use super::vector::linear_combination;
use std::ops::{Add, Div, Mul, Sub};

/// Coefficients, the constant one first. The last one is not zero unless it is the only one.
#[derive(Clone, Debug, PartialEq)]
pub struct Polynomial(Vec<f64>);

impl Polynomial {
    pub fn new(mut coefficients: Vec<f64>) -> Self {
        while coefficients.len() > 1 && coefficients.last() == Some(&0.0) { coefficients.pop(); }
        if coefficients.is_empty() { coefficients.push(0.0); }
        Self(coefficients)
    }
    pub fn constant(c: f64) -> Self { Self(vec![c]) }
    pub fn coefficients(&self) -> &[f64] { &self.0 }

    pub fn value(&self, x: f64) -> f64 { self.0[..self.0.len() - 1].iter().rev().fold(self.0[self.0.len() - 1], |sum, c| x * sum + c) }

    pub(crate) fn at<T: Real>(&self, x: T) -> T { self.0[..self.0.len() - 1].iter().rev().fold(T::constant(self.0[self.0.len() - 1]), |sum, &c| x * sum + T::constant(c)) }

    /// With the derivative.
    pub(crate) fn value_and_slope_at<T: Real>(&self, x: T) -> (T, T) {
        let (&last, rest) = self.0.split_last().expect("there is always one coefficient");
        rest.iter().rev().fold((T::constant(0.0 + last), T::ZERO), |(value, slope), &c| (value * x + T::constant(c), slope * x + value))
    }

    pub fn plus(&self, o: &Self) -> Self {
        let (short, long) = if self.0.len() < o.0.len() { (self, o) } else { (o, self) };
        let mut sum = long.0.clone();
        for (a, b) in sum.iter_mut().zip(&short.0) { *a += b; }
        Self::new(sum)
    }

    pub fn times(&self, o: &Self) -> Self {
        let mut product = vec![0.0; self.0.len() + o.0.len() - 1];
        for (i, a) in self.0.iter().enumerate() { for (j, b) in o.0.iter().enumerate() { product[i + j] += a * b; } }
        Self::new(product)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Complex { pub re: f64, pub im: f64 }

impl Complex {
    pub const ZERO: Self = Self::real(0.0);
    const NAN: Self = Self::real(f64::NAN);
    pub const fn real(re: f64) -> Self { Self { re, im: 0.0 } }
    fn is_nan(self) -> bool { self.re.is_nan() || self.im.is_nan() }
    fn is_infinite(self) -> bool { !self.is_nan() && (self.re.is_infinite() || self.im.is_infinite()) }
    pub fn norm(self) -> f64 { if self.is_nan() { f64::NAN } else { hypot(self.re, self.im) } }
    pub fn sqrt(self) -> Self {
        let Self { re, im } = self;
        if self.is_nan() { return Self::NAN; }
        if re == 0.0 && im == 0.0 { return Self::ZERO; }
        let t = ((re.abs() + hypot(re, im)) * 0.5).sqrt();
        if re.is_sign_positive() { Self { re: t, im: im / (2.0 * t) } } else { Self { re: im.abs() / (2.0 * t), im: t.copysign(im) } }
    }
}

impl Add for Complex { type Output = Self; fn add(self, o: Self) -> Self { Self { re: self.re + o.re, im: self.im + o.im } } }
impl Sub for Complex { type Output = Self; fn sub(self, o: Self) -> Self { Self { re: self.re - o.re, im: self.im - o.im } } }

impl Mul for Complex {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        if self.is_nan() || o.is_nan() { return Self::NAN; }
        if self.is_infinite() || o.is_infinite() { return Self { re: f64::INFINITY, im: f64::INFINITY }; }
        Self { re: linear_combination([self.re, -self.im], [o.re, o.im]), im: linear_combination([self.re, self.im], [o.im, o.re]) }
    }
}

impl Div for Complex {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let (Self { re, im }, Self { re: c, im: d }) = (self, o);
        if self.is_nan() || o.is_nan() || c == 0.0 && d == 0.0 { return Self::NAN; }
        if o.is_infinite() && !self.is_infinite() { return Self::ZERO; }
        if c.abs() < d.abs() {
            let q = c / d;
            let scale = c * q + d;
            Self { re: (re * q + im) / scale, im: (im * q - re) / scale }
        } else {
            let q = d / c;
            let scale = d * q + c;
            Self { re: (im * q + re) / scale, im: (im - re * q) / scale }
        }
    }
}

/// All roots of a polynomial, whose coefficients start with the constant one, each searched from `initial`. `accuracy` is that of the
/// roots, relative and absolute, and of the value. `None` after 100,000 steps.
pub fn roots<const N: usize>(coefficients: [f64; N], initial: f64, accuracy: f64) -> Option<Vec<Complex>> {
    let mut c = coefficients.map(Complex::real);
    let mut steps = 0;
    (1..N).rev().map(|degree| {
        let root = root(&c[..=degree], Complex::real(initial), accuracy, &mut steps)?;
        // divide by the root
        let mut carry = c[degree];
        for c in c[..degree].iter_mut().rev() {
            let old = *c;
            *c = carry;
            carry = old + carry * root;
        }
        Some(root)
    }).collect()
}

fn root(c: &[Complex], initial: Complex, accuracy: f64, steps: &mut u32) -> Option<Complex> {
    const NOWHERE: Complex = Complex { re: f64::INFINITY, im: f64::INFINITY };
    let degree = c.len() - 1;
    let (n, less) = (Complex::real(degree as f64), Complex::real(degree as f64 - 1.0));
    let (mut z, mut old) = (initial, NOWHERE);
    loop {
        // the value and its derivatives
        let (mut p, mut d, mut dd) = (c[degree], Complex::ZERO, Complex::ZERO);
        for &c in c[..degree].iter().rev() {
            dd = d + z * dd;
            d = p + z * d;
            p = c + z * p;
        }
        dd = dd * Complex::real(2.0);
        if (z - old).norm() <= f64::max(accuracy * z.norm(), accuracy) || p.norm() <= accuracy { return Some(z); }
        let g = d / p;
        let square = g * g;
        let h = square - dd / p;
        let delta = (less * (n * h - square)).sqrt();
        let (plus, minus) = (g + delta, g - delta);
        let denominator = if plus.norm() > minus.norm() { plus } else { minus };
        if denominator == Complex::ZERO {
            z = z + Complex { re: accuracy, im: accuracy };
            old = NOWHERE;
        } else {
            old = z;
            z = z - n / denominator;
        }
        *steps += 1;
        if *steps > 100_000 { return None; }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_all_roots() {
        // (x - 1) (x - 2) (x^2 + 1)
        let found = roots([2.0, -3.0, 3.0, -3.0, 1.0], 5.0, 1e-10).unwrap();
        for (re, im) in [(1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (0.0, -1.0)] { assert!(found.iter().any(|z| (*z - Complex { re, im }).norm() < 1e-8), "{found:?}"); }
    }

    #[test]
    fn empty_coefficients_become_zero() {
        let p = Polynomial::new(vec![]);
        assert_eq!(p.coefficients(), &[0.0]);
        assert_eq!(p.value(3.0), 0.0);
        let q = Polynomial::new(vec![1.0, 2.0]);
        assert_eq!(p.plus(&q), q);
        assert_eq!(p.times(&q), Polynomial::constant(0.0));
    }

    #[test]
    fn one_part_makes_a_number_infinite_or_none() {
        let z = Complex { re: 1.0, im: f64::NAN }.sqrt();
        assert!(z.re.is_nan() && z.im == 0.0);
        assert_eq!(Complex { re: f64::INFINITY, im: 1.0 } * Complex::real(2.0), Complex { re: f64::INFINITY, im: f64::INFINITY });
    }
}
