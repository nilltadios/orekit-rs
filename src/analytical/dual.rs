//! Values with their time derivative, for several dates at once, rounded like Hipparchus' `UnivariateDerivative2`.
use crate::math::lanes::{sum_of_products, Lanes};
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub struct Dual<const W: usize> { pub v: Lanes<W>, pub d: Lanes<W> }

impl<const W: usize> Dual<W> {
    #[inline(always)] pub fn new(v: Lanes<W>, d: f64) -> Self { Self { v, d: Lanes::splat(d) } }
    #[inline(always)] pub fn constant(v: f64) -> Self { Self::new(Lanes::splat(v), 0.0) }
    #[inline(always)] pub fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d })
    }
    #[inline(always)] pub fn square(self) -> Self { Self { v: self.v * self.v, d: 2.0 * self.v * self.d } }
    #[inline(always)] pub fn sqrt(self) -> Self { let s = self.v.sqrt(); Self { v: s, d: self.d / (2.0 * s) } }
    #[inline(always)] pub fn reciprocal(self) -> Self { let i = 1.0 / self.v; Self { v: i, d: -self.d * (i * i) } }
}

impl<const W: usize> Add for Dual<W> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d } } }
impl<const W: usize> Sub for Dual<W> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d } } }
impl<const W: usize> Neg for Dual<W> { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self { v: -self.v, d: -self.d } } }
impl<const W: usize> Add<f64> for Dual<W> { type Output = Self; #[inline(always)] fn add(self, b: f64) -> Self { Self { v: self.v + b, d: self.d } } }
impl<const W: usize> Sub<f64> for Dual<W> { type Output = Self; #[inline(always)] fn sub(self, b: f64) -> Self { Self { v: self.v - b, d: self.d } } }
impl<const W: usize> Mul<f64> for Dual<W> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<const W: usize> Mul for Dual<W> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: sum_of_products(self.d, b.v, self.v, b.d) } }
}
impl<const W: usize> Div for Dual<W> {
    type Output = Self;
    #[inline(always)] fn div(self, b: Self) -> Self {
        let inv = 1.0 / b.v;
        Self { v: self.v * inv, d: sum_of_products(self.d, b.v, -self.v, b.d) * (inv * inv) }
    }
}
