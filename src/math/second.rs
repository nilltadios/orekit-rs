//! Numbers that carry their first and second time derivatives, with the rounding of Hipparchus' `UnivariateDerivative2`.
use super::fast::{acos, asin, atan, atan2, scalb, sin_cos};
use super::gradient::{Real, Triple};
use super::vector::{linear_combination, Vector3};
use crate::frames::dual::Timed;
use crate::lof::Number;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Second { pub v: f64, pub d: f64, pub dd: f64 }

impl Second {
    /// Coordinates with their first two derivatives.
    pub fn vector(p: Vector3, v: Vector3, a: Vector3) -> [Self; 3] {
        [(p.x, v.x, a.x), (p.y, v.y, a.y), (p.z, v.z, a.z)].map(|(v, d, dd)| Self { v, d, dd })
    }
    /// A polynomial, its constant term first.
    pub fn polynomial(c: &[f64], t: Self) -> Self { c.iter().rev().fold(Self::ZERO, |p, &a| (p * t).plus(a)) }
    /// This number and a constant.
    pub fn plus(self, x: f64) -> Self { Self { v: self.v + x, ..self } }
    /// A function of this number, given its value and derivatives here.
    pub fn compose(self, [v, slope, bend]: [f64; 3]) -> Self {
        Self { v, d: slope * self.d, dd: linear_combination([slope, bend], [self.dd, self.d * self.d]) }
    }
}

impl Add for Second { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d, dd: self.dd + b.dd } } }
impl Sub for Second { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d, dd: self.dd - b.dd } } }
impl Neg for Second { type Output = Self; fn neg(self) -> Self { Self { v: -self.v, d: -self.d, dd: -self.dd } } }
impl Mul<f64> for Second { type Output = Self; fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b, dd: self.dd * b } } }
impl Mul for Second {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self { v: self.v * b.v, d: linear_combination([self.d, self.v], [b.v, b.d]), dd: linear_combination([self.dd, 2.0 * self.d, self.v], [b.v, b.d, b.dd]) }
    }
}
impl Div for Second {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let inverse = 1.0 / b.v;
        let square = inverse * inverse;
        Self {
            v: self.v * inverse, d: linear_combination([self.d, -self.v], [b.v, b.d]) * square,
            dd: linear_combination([self.dd, -2.0 * self.d, 2.0 * self.v, -self.v], [b.v * b.v, b.v * b.d, b.d * b.d, b.v * b.dd]) * (inverse * square),
        }
    }
}

impl Div<f64> for Second { type Output = Self; fn div(self, b: f64) -> Self { self * (1.0 / b) } }

impl Number for Second {
    const ZERO: Self = Self { v: 0.0, d: 0.0, dd: 0.0 };
    const ONE: Self = Self { v: 1.0, d: 0.0, dd: 0.0 };
    fn value(self) -> f64 { self.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self {
            v: linear_combination([a.v, b.v], [x.v, y.v]), d: linear_combination([a.v, a.d, b.v, b.d], [x.d, x.v, y.d, y.v]),
            dd: linear_combination([a.v, 2.0 * a.d, a.dd, b.v, 2.0 * b.d, b.dd], [x.dd, x.d, x.v, y.dd, y.d, y.v]),
        }
    }
    fn square(self) -> Self { Self { v: self.v * self.v, d: 2.0 * self.v * self.d, dd: 2.0 * (self.v * self.dd + self.d * self.d) } }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        let twice = 2.0 * v;
        let d = self.d / twice;
        Self { v, d, dd: (self.dd - 2.0 * d * d) / twice }
    }
    fn inverse(self) -> Self {
        let v = 1.0 / self.v;
        let square = v * v;
        Self { v, d: -self.d * square, dd: linear_combination([2.0 * self.d, -self.v], [self.d, self.dd]) * (v * square) }
    }
}

impl Timed for Second {
    fn constant(v: f64) -> Self { Self { v, d: 0.0, dd: 0.0 } }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self {
        let k = 1.0 / (1.0 + self.v * self.v);
        self.compose([atan(self.v), k, -2.0 * self.v * k * k])
    }
    fn atan2(self, x: Self) -> Self { Self { v: atan2(self.v, x.v), ..if x.v != 0.0 { (self / x).atan() } else { (-(x / self)).atan() } } }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = sin_cos(self.v);
        (self.compose([s, c, -s]), self.compose([c, -s, -c]))
    }
    fn copysign(self, sign: f64) -> Self { if self.v.is_sign_negative() == sign.is_sign_negative() { self } else { -self } }
    fn scalb(self, n: i32) -> Self { Self { v: scalb(self.v, n), d: scalb(self.d, n), dd: scalb(self.dd, n) } }
}

impl Real for Second {
    const VARIES: bool = true;
    fn constant(v: f64) -> Self { Self { v, d: 0.0, dd: 0.0 } }
    fn combine3([a, b, c]: [Self; 3], [x, y, z]: [Self; 3]) -> Self {
        Self {
            v: linear_combination([a.v, b.v, c.v], [x.v, y.v, z.v]), d: linear_combination([a.v, a.d, b.v, b.d, c.v, c.d], [x.d, x.v, y.d, y.v, z.d, z.v]),
            dd: linear_combination([a.v, 2.0 * a.d, a.dd, b.v, 2.0 * b.d, b.dd, c.v, 2.0 * c.d, c.dd], [x.dd, x.d, x.v, y.dd, y.d, y.v, z.dd, z.d, z.v]),
        }
    }
    fn under(self, c: f64) -> Self { self.inverse() * c }
    fn polar(self, x: Self) -> Self { self.atan2(x) }
    fn moved(Triple([x, y, z]): Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        Triple(Self::vector(position(Vector3::new(x.v, y.v, z.v)), change(Vector3::new(x.d, y.d, z.d)), change(Vector3::new(x.dd, y.dd, z.dd))))
    }
    fn asin(self) -> Self {
        let inverse = 1.0 / (1.0 - self.v * self.v);
        let slope = inverse.sqrt();
        self.compose([asin(self.v), slope, slope * self.v * inverse])
    }
    fn acos(self) -> Self {
        let inverse = 1.0 / (1.0 - self.v * self.v);
        let slope = -inverse.sqrt();
        self.compose([acos(self.v), slope, slope * self.v * inverse])
    }
}
