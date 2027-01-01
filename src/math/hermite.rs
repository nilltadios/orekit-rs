//! Interpolation through samples of values and derivatives.
use super::scalar::Scalar;
use super::vector::linear_combination;
use std::array::from_fn;

/// Newton's divided differences for up to `N` conditions on `K` values.
pub struct Hermite<const N: usize, const K: usize> { x: [f64; N], bottom: [[f64; K]; N], top: [[f64; K]; N], n: usize }

impl<const N: usize, const K: usize> Hermite<N, K> {
    #[inline(always)]
    pub fn new() -> Self { Self { x: [0.0; N], bottom: [[0.0; K]; N], top: [[0.0; K]; N], n: 0 } }

    /// `rows` holds the value at `x`, then its derivative, then half its second derivative. Panics if those of all samples together are more than `N`.
    #[inline(always)]
    pub fn add(&mut self, x: f64, rows: &[[f64; K]]) {
        for (i, &row) in rows.iter().enumerate() {
            let n = self.n;
            self.bottom.copy_within(n - i..n, n - i + 1);
            self.bottom[n - i] = row;
            let mut b0 = row;
            for p in (0..n - i).rev() {
                let inv = 1.0 / (x - self.x[p]);
                b0 = from_fn(|k| inv * (b0[k] - self.bottom[p][k]));
                self.bottom[p] = b0;
            }
            self.top[n] = b0;
            self.x[n] = x;
            self.n += 1;
        }
    }

    /// The value at `x`.
    pub fn at(&self, x: f64) -> [f64; K] {
        let (mut v, mut c) = ([0.0; K], 1.0);
        for (top, x0) in self.top.iter().zip(&self.x).take(self.n) {
            for k in 0..K { v[k] += top[k] * c; }
            c *= x - x0;
        }
        v
    }

    /// The same for numbers with derivatives, while the samples have none.
    pub(crate) fn value_at<T: Scalar>(&self, x: T) -> [T; K] {
        let (mut v, mut c) = ([T::ZERO; K], T::ONE);
        for (top, &x0) in self.top.iter().zip(&self.x).take(self.n) {
            for k in 0..K { v[k] = v[k] + c * top[k]; }
            c = c * (x - x0);
        }
        v
    }

    /// The value and the first `D - 1` derivatives at zero.
    #[inline(always)]
    pub fn at_zero<const D: usize>(&self) -> [[f64; K]; D] {
        let mut v = [[0.0; K]; D];
        let mut c: [f64; D] = from_fn(|j| if j == 0 { 1.0 } else { 0.0 });
        for (top, x) in self.top.iter().zip(&self.x).take(self.n) {
            let dx = 0.0 - x;
            for j in (0..D).rev() {
                for k in 0..K { v[j][k] += top[k] * c[j]; }
                c[j] *= dx;
                if j > 0 { c[j] += j as f64 * c[j - 1]; }
            }
        }
        v
    }

    /// Value and slope at zero, the slope rounded as Hipparchus does for differentiated numbers.
    pub fn dual_at_zero(&self) -> [[f64; K]; 2] {
        let mut v = [[0.0; K]; 2];
        let mut c = [1.0, 0.0];
        for (top, x) in self.top.iter().zip(&self.x).take(self.n) {
            for j in 0..2 { for k in 0..K { v[j][k] += top[k] * c[j]; } }
            let dx = 0.0 - x;
            c = [c[0] * dx, linear_combination([c[1], c[0]], [dx, 1.0])];
        }
        v
    }
}

/// The same for samples with derivatives, as Hipparchus' `FieldHermiteInterpolator`: any number of samples of `K` values and their derivatives by `x`.
#[derive(Clone, Debug)]
pub struct FieldHermite<T, const K: usize> { x: Vec<T>, bottom: Vec<[T; K]>, top: Vec<[T; K]> }

impl<T: Scalar, const K: usize> FieldHermite<T, K> {
    /// `n` is the number of conditions that are likely to come.
    pub fn with_capacity(n: usize) -> Self { Self { x: Vec::with_capacity(n), bottom: Vec::with_capacity(n), top: Vec::with_capacity(n) } }

    /// Adds a sample as [`Self::add`], with Hipparchus' error if there is one at the same place.
    pub fn sample(&mut self, x: T, rows: &[[T; K]]) -> Result<(), crate::errors::Error> {
        if self.add(x, rows) { Ok(()) } else { Err(crate::errors::Error::new(crate::errors::Hipparchus::DuplicatedAbscissaDivisionByZero, [x.value().into()])) }
    }

    /// Adds a sample: `rows` holds the values at `x`, then their derivatives of any order. False if there is one at the same place, after which the samples
    /// are of no use any more.
    pub fn add(&mut self, x: T, rows: &[[T; K]]) -> bool {
        let mut factorial = T::ONE;
        for (i, &row) in rows.iter().enumerate() {
            let mut y = row;
            if i > 1 {
                factorial = factorial * i as f64;
                let inverse = factorial.inverse();
                y = y.map(|y| y * inverse);
            }
            let known = self.x.len() - i;
            self.bottom.insert(known, y);
            for (&x0, low) in self.x[..known].iter().zip(&mut self.bottom).rev() {
                if x.same(x0) { return false; }
                let inverse = (x - x0).inverse();
                for (y, low) in y.iter_mut().zip(low) {
                    *y = inverse * (*y - *low);
                    *low = *y;
                }
            }
            self.top.push(y);
            self.x.push(x);
        }
        true
    }

    /// The values at `x`.
    pub fn value(&self, x: T) -> [T; K] {
        let (mut v, mut c) = ([T::ZERO; K], T::ONE);
        for (top, &x0) in self.top.iter().zip(&self.x) {
            for (v, &top) in v.iter_mut().zip(top) { *v = *v + top * c; }
            c = c * (x - x0);
        }
        v
    }

    /// The values and the first `D - 1` derivatives at `x`. The last bits of the values are the same as those of [`FieldHermite::value`].
    pub fn derivatives<const D: usize>(&self, x: T) -> [[T; K]; D] {
        let mut v = [[T::ZERO; K]; D];
        let mut c: [T; D] = from_fn(|j| if j == 0 { T::ONE } else { T::ZERO });
        for (top, &x0) in self.top.iter().zip(&self.x) {
            let dx = x - x0;
            for j in (0..D).rev() {
                for (v, &top) in v[j].iter_mut().zip(top) { *v = *v + top * c[j]; }
                c[j] = c[j] * dx;
                if j > 0 { c[j] = c[j] + T::from(j as f64) * c[j - 1]; }
            }
        }
        v
    }
}
