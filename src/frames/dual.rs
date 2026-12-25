//! Numbers that carry their time derivative, and rotations made of them.
use super::Spin;
use crate::lof::Number;
use crate::math::fast::{asin, atan, atan2, scalb, sin_cos};
use crate::math::vector::linear_combination;
use crate::math::{Rotation, Vector3};
use std::ops::{Add, Mul, Neg, Sub};

/// Power of two of a number.
pub fn exponent(x: f64) -> i32 { (x.to_bits() >> 52 & 0x7ff) as i32 - 1023 }

/// A value and its time derivative.
#[derive(Clone, Copy, Debug)]
pub struct Dual { pub v: f64, pub d: f64 }

impl Dual {
    pub const fn constant(v: f64) -> Self { Self { v, d: 0.0 } }
    pub fn sin_cos(self) -> (Self, Self) {
        let (s, c) = sin_cos(self.v);
        (Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d })
    }
    /// self / b
    pub fn over(self, b: Self) -> Self {
        let inverse = 1.0 / b.v;
        Self { v: self.v * inverse, d: linear_combination([self.d, -self.v], [b.v, b.d]) * (inverse * inverse) }
    }
    /// A function of this number, given its value and derivative here.
    pub(crate) fn compose(self, v: f64, d: f64) -> Self { Self { v, d: self.d * d } }
    pub fn square(self) -> Self { self.compose(self.v * self.v, 2.0 * self.v) }
    pub fn sqrt(self) -> Self { let s = self.v.sqrt(); self.compose(s, 1.0 / (2.0 * s)) }
    pub fn asin(self) -> Self { self.compose(asin(self.v), 1.0 / (1.0 - self.v * self.v).sqrt()) }
    pub fn inverse(self) -> Self { let v = 1.0 / self.v; self.compose(v, -v * v) }
    pub fn atan(self) -> Self { self.compose(atan(self.v), 1.0 / (1.0 + self.v * self.v)) }
    pub fn atan2(self, x: Self) -> Self {
        Self { v: atan2(self.v, x.v), d: linear_combination([x.v, -x.d], [self.d, self.v]) * (1.0 / (self.v * self.v + x.v * x.v)) }
    }
    pub fn copysign(self, sign: f64) -> Self { if self.v.is_sign_negative() == sign.is_sign_negative() { self } else { -self } }
    pub fn scalb(self, n: i32) -> Self { Self { v: scalb(self.v, n), d: scalb(self.d, n) } }
    pub fn polynomial(c: &[f64], t: Self) -> Self { c.iter().rev().fold(Self::constant(0.0), |p, &a| p * t + Self::constant(a)) }
}

impl Add for Dual { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d } } }
impl Sub for Dual { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d } } }
impl Neg for Dual { type Output = Self; fn neg(self) -> Self { Self { v: -self.v, d: -self.d } } }
impl Mul<f64> for Dual { type Output = Self; fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl Mul for Dual {
    type Output = Self;
    fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: linear_combination([self.d, self.v], [b.v, b.d]) } }
}

/// Numbers with one or more time derivatives, and the functions that geodetic coordinates need.
pub(crate) trait Timed: Number {
    fn constant(v: f64) -> Self;
    /// self / b
    fn over(self, b: Self) -> Self;
    fn atan(self) -> Self;
    fn atan2(self, x: Self) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn copysign(self, sign: f64) -> Self;
    fn scalb(self, n: i32) -> Self;
    /// The square root as in geodetic coordinates, which for one derivative is rounded differently from [`Number::sqrt`].
    fn root(self) -> Self { self.sqrt() }
}

impl Timed for Dual {
    fn constant(v: f64) -> Self { Self::constant(v) }
    fn over(self, b: Self) -> Self { self.over(b) }
    fn atan(self) -> Self { self.atan() }
    fn atan2(self, x: Self) -> Self { self.atan2(x) }
    fn sin_cos(self) -> (Self, Self) { self.sin_cos() }
    fn copysign(self, sign: f64) -> Self { self.copysign(sign) }
    fn scalb(self, n: i32) -> Self { self.scalb(n) }
    fn root(self) -> Self { self.sqrt() }
}

/// Rotation between frames that varies with time.
#[derive(Clone, Copy, Debug)]
pub struct DualRotation(pub [Dual; 4]);

impl DualRotation {
    /// Frame rotation by `angle` about axis 1, 2 or 3.
    pub fn about(axis: usize, angle: Dual) -> Self {
        let (s, c) = (angle * 0.5).sin_cos();
        let mut q = [Dual::constant(0.0); 4];
        (q[0], q[axis]) = (c, s);
        Self(q)
    }
    pub fn constant(q: Rotation) -> Self { Self([q.q0, q.q1, q.q2, q.q3].map(Dual::constant)) }
    pub fn normalized(q: [Dual; 4]) -> Self {
        let inverse = (q[0].square() + q[1].square() + q[2].square() + q[3].square()).sqrt().inverse();
        Self(q.map(|q| inverse * q))
    }
    pub fn revert(self) -> Self { let [q0, q1, q2, q3] = self.0; Self([-q0, q1, q2, q3]) }
    pub fn apply(self, [x, y, z]: [Dual; 3]) -> [Dual; 3] {
        let [q0, q1, q2, q3] = self.0;
        let s = q1 * x + q2 * y + q3 * z;
        let turned = |a: Dual, b: Dual, q: Dual| { let half = q0 * (a * q0 - b) + s * q; half + half - a };
        [turned(x, q2 * z - q3 * y, q1), turned(y, q3 * x - q1 * z, q2), turned(z, q1 * y - q2 * x, q3)]
    }
    /// This rotation at the date itself.
    pub fn now(self) -> Rotation { let [q0, q1, q2, q3] = self.0.map(|q| q.v); Rotation::new(q0, q1, q2, q3) }
    /// This frame change followed by `next`.
    pub fn then(self, next: Self) -> Self {
        let ([q0, q1, q2, q3], [r0, r1, r2, r3]) = (next.0, self.0);
        Self([r0 * q0 - (r1 * q1 + r2 * q2 + r3 * q3), r1 * q0 + r0 * q1 + (r2 * q3 - r3 * q2),
              r2 * q0 + r0 * q2 + (r3 * q1 - r1 * q3), r3 * q0 + r0 * q3 + (r1 * q2 - r2 * q1)])
    }
    pub fn spin(self) -> Spin {
        let [q0, q1, q2, q3] = self.0.map(|q| q.v);
        let d = self.0.map(|q| q.d);
        let rate = Vector3::new(2.0 * linear_combination([-q1, q0, q3, -q2], d), 2.0 * linear_combination([-q2, -q3, q0, q1], d),
                                2.0 * linear_combination([-q3, q2, -q1, q0], d));
        Spin { rotation: Rotation::new(q0, q1, q2, q3), rate }
    }
}
