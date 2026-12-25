//! Numbers with a time derivative on top of their other derivatives.
use super::number;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::Gradient;
use crate::orbits::smooth::{Settling, Smooth};
use std::ops::{Add, Mul, Neg, Sub};

/// What the number itself must offer.
pub(crate) trait Base: Number {
    fn constant(v: f64) -> Self;
    /// self / b
    fn over(self, b: Self) -> Self;
    fn cbrt(self) -> Self;
    fn atan(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
}

impl<const N: usize> Base for Gradient<N> {
    #[inline(always)] fn constant(v: f64) -> Self { number(v) }
    #[inline(always)] fn over(self, b: Self) -> Self { self / b }
    fn cbrt(self) -> Self { Smooth::cbrt(self) }
    fn atan(self) -> Self { Timed::atan(self) }
    #[inline(always)] fn sin_cos(self) -> (Self, Self) { Timed::sin_cos(self) }
}

/// A number and its time derivative, rounded like Hipparchus' `FieldUnivariateDerivative2`.
#[derive(Clone, Copy)]
pub(crate) struct Moving<T> { pub v: T, pub d: T }

impl<T: Base> Add for Moving<T> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d } } }
impl<T: Base> Sub for Moving<T> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d } } }
impl<T: Base> Neg for Moving<T> { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self { v: -self.v, d: -self.d } } }
impl<T: Base> Mul<f64> for Moving<T> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<T: Base> Mul<T> for Moving<T> { type Output = Self; #[inline(always)] fn mul(self, b: T) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<T: Base> Mul for Moving<T> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: T::combine([self.d, self.v], [b.v, b.d]) } }
}

impl<T: Base> Moving<T> {
    /// self + b, for a number that does not change.
    #[inline(always)] pub fn shift(self, b: T) -> Self { Self { v: self.v + b, d: self.d } }
    /// A function of this number, given its value and derivative here.
    fn chain(self, v: T, slope: T) -> Self { Self { v, d: slope * self.d } }
}

impl<T: Base> Number for Moving<T> {
    const ZERO: Self = Self { v: T::ZERO, d: T::ZERO };
    const ONE: Self = Self { v: T::ONE, d: T::ZERO };
    fn value(self) -> f64 { self.v.value() }
    fn combine(_: [Self; 2], _: [Self; 2]) -> Self { missing() }
    #[inline(always)] fn square(self) -> Self { self * self }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); Self { v: s, d: self.d.over(s * 2.0) } }
    fn inverse(self) -> Self { let v = self.v.inverse(); Self { v, d: -self.d * (v * v) } }
}

impl<T: Base> Timed for Moving<T> {
    fn constant(v: f64) -> Self { Self { v: T::constant(v), d: T::ZERO } }
    fn over(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        Self { v: self.v * inverse, d: T::combine([self.d, -self.v], [b.v, b.d]) * (inverse * inverse) }
    }
    fn atan(self) -> Self { self.chain(self.v.atan(), (self.v.square() + T::ONE).inverse()) }
    fn atan2(self, _: Self) -> Self { missing() }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.v.sin_cos(); (self.chain(s, c), self.chain(c, -s)) }
    fn copysign(self, _: f64) -> Self { missing() }
    fn scalb(self, _: i32) -> Self { missing() }
}

impl<T: Base> Smooth for Moving<T> {
    fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }
    fn cbrt(self) -> Self { let c = self.v.cbrt(); self.chain(c, (c.square() * 3.0).inverse()) }
    fn tanh(self) -> Self { missing() }
    fn sinh_cosh(self) -> (Self, Self) { missing() }
    fn sinh(self) -> Self { missing() }
    fn asinh(self) -> Self { missing() }
}

impl<T: Base> Settling for Moving<T> {
    fn size(self) -> f64 { missing() }
    fn is_small(self, _: Self, _: f64) -> bool { missing() }
}

/// The anomalies of an ellipse, for which these traits are here, do without the rest of them.
fn missing<T>() -> T { unreachable!("only for open orbits and other elements") }
