//! Interpolation through samples of values and derivatives.
use super::second::Second;
use super::vector::linear_combination;
use crate::lof::Number;
use std::array::from_fn;

/// Newton's divided differences for up to `N` conditions on `K` values.
pub struct Hermite<const N: usize, const K: usize> { x: [f64; N], bottom: [[f64; K]; N], top: [[f64; K]; N], n: usize }

impl<const N: usize, const K: usize> Hermite<N, K> {
    #[inline(always)]
    pub fn new() -> Self { Self { x: [0.0; N], bottom: [[0.0; K]; N], top: [[0.0; K]; N], n: 0 } }

    /// `rows` holds the value at `x`, then its derivative, then half its second derivative.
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

    /// The value at zero with two derivatives, rounded in the same way.
    pub(crate) fn second_at_zero(&self) -> [Second; K] {
        let mut v = [Second::ZERO; K];
        let mut c = Second::ONE;
        for (top, x) in self.top.iter().zip(&self.x).take(self.n) {
            for k in 0..K { v[k] = v[k] + c * top[k]; }
            c = c * Second { v: 0.0 - x, d: 1.0, dd: 0.0 };
        }
        v
    }
}
