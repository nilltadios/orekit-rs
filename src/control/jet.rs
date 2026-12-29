//! Numbers with derivatives with respect to a position, each of which may have derivatives itself.
use crate::math::gradient::Real;
use std::array::from_fn;
use std::ops::{Add, Div, Mul, Sub};

/// Plain numbers, and those with derivatives, for which Orekit has other formulas in places.
pub trait Value: Real { const PLAIN: bool; }
impl<T: Real> Value for T { const PLAIN: bool = !T::VARIES; }

/// What the attraction of an oblate body needs.
pub trait Jet: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Mul<f64, Output = Self> + Div<Output = Self> {
    fn constant(v: f64) -> Self;
    fn square(self) -> Self;
    fn sqrt(self) -> Self;
    fn inverse(self) -> Self;
    /// c / self
    fn under(self, c: f64) -> Self;
}

impl<T: Value> Jet for T {
    fn constant(v: f64) -> Self { Real::constant(v) }
    fn square(self) -> Self { self.square() }
    fn sqrt(self) -> Self { self.sqrt() }
    fn inverse(self) -> Self { self.inverse() }
    fn under(self, c: f64) -> Self { Real::under(self, c) }
}

/// A value and its derivatives with respect to three variables.
#[derive(Clone, Copy)]
pub struct Partial<T> { pub v: T, pub d: [T; 3] }

impl<T: Value> Partial<T> {
    pub fn variable(i: usize, v: T) -> Self { Self { v, d: from_fn(|k| if k == i { T::ONE } else { T::ZERO }) } }
    fn compose(self, v: T, slope: T) -> Self { Self { v, d: self.d.map(|d| slope * d) } }
}

impl<T: Value> Add for Partial<T> { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: from_fn(|i| self.d[i] + b.d[i]) } } }
impl<T: Value> Sub for Partial<T> { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: from_fn(|i| self.d[i] - b.d[i]) } } }
#[allow(clippy::suspicious_arithmetic_impl)]
impl<T: Value> Mul for Partial<T> { type Output = Self; fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: from_fn(|i| self.d[i] * b.v + self.v * b.d[i]) } } }
impl<T: Value> Mul<f64> for Partial<T> { type Output = Self; fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d.map(|d| d * b) } } }
impl<T: Value> Div for Partial<T> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        let square = inverse * inverse;
        Self { v: self.v * inverse, d: from_fn(|i| (self.d[i] * b.v - self.v * b.d[i]) * square) }
    }
}

impl<T: Value> Jet for Partial<T> {
    fn constant(v: f64) -> Self { Self { v: Real::constant(v), d: [T::ZERO; 3] } }
    fn square(self) -> Self { self.compose(self.v.square(), self.v * 2.0) }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); self.compose(s, (s + s).inverse()) }
    fn inverse(self) -> Self { let v = self.v.inverse(); self.compose(v, -v.square()) }
    fn under(self, c: f64) -> Self { self.inverse() * c }
}

/// Applies the rotation with quaternion `q`.
pub fn turn<S: Jet + Mul<Q, Output = S>, Q: Copy>([q0, q1, q2, q3]: [Q; 4], [x, y, z]: [S; 3]) -> [S; 3] {
    let s = x * q1 + y * q2 + z * q3;
    [((x * q0 - (z * q2 - y * q3)) * q0 + s * q1) * 2.0 - x,
     ((y * q0 - (x * q3 - z * q1)) * q0 + s * q2) * 2.0 - y,
     ((z * q0 - (y * q1 - x * q2)) * q0 + s * q3) * 2.0 - z]
}
