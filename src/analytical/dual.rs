//! Values with their time derivative, for several dates at once, rounded like Hipparchus' `UnivariateDerivative2`.
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::lanes::{sum_of_products, Lanes, Mask};
use crate::math::scalar::Derivative1;
use crate::math::second::Second;
use crate::math::Vector3;
use crate::orbits::smooth::Smooth;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub struct Dual<const W: usize> { pub v: Lanes<W>, pub d: Lanes<W> }

impl<const W: usize> Dual<W> {
    #[inline(always)] pub fn new(v: Lanes<W>, d: f64) -> Self { Self { v, d: Lanes::splat(d) } }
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

/// Numbers that change with time. A formula for them gives positions and velocities at several dates at once, with [`Dual`], or the acceleration at one date as well, with
/// `Second`. A plain group of values is one of them too: it leaves the rates out.
pub(crate) trait Flow<const W: usize>: Copy + Add<Output = Self> + Sub<Output = Self> + Neg<Output = Self> + Mul<Output = Self> + Div<Output = Self>
    + Add<f64, Output = Self> + Sub<f64, Output = Self> + Mul<f64, Output = Self> {
    /// A value with a constant rate.
    fn new(v: Lanes<W>, d: f64) -> Self;
    #[inline(always)] fn constant(v: f64) -> Self { Self::new(Lanes::splat(v), 0.0) }
    fn value(self) -> Lanes<W>;
    /// Another value that changes in the same way.
    fn with(self, v: Lanes<W>) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn square(self) -> Self;
    fn sqrt(self) -> Self;
    fn reciprocal(self) -> Self;
    fn pick(mask: Mask<W>, yes: Self, no: Self) -> Self;
}

/// What the solution of Kepler's equation needs besides.
pub(crate) trait Solving<const W: usize>: Flow<W> {
    /// The same for one date.
    type One: Solving<1>;
    fn cbrt(self) -> Self;
    fn atan(self) -> Self;
    fn lane(self, i: usize) -> Self::One;
    fn join(one: impl Fn(usize) -> Self::One) -> Self;
}

impl<const W: usize> Flow<W> for Dual<W> {
    #[inline(always)] fn new(v: Lanes<W>, d: f64) -> Self { Self::new(v, d) }
    #[inline(always)] fn value(self) -> Lanes<W> { self.v }
    #[inline(always)] fn with(self, v: Lanes<W>) -> Self { Self { v, ..self } }
    #[inline(always)] fn sin_cos(self) -> (Self, Self) { self.sin_cos() }
    #[inline(always)] fn square(self) -> Self { self.square() }
    #[inline(always)] fn sqrt(self) -> Self { self.sqrt() }
    #[inline(always)] fn reciprocal(self) -> Self { self.reciprocal() }
    #[inline(always)] fn pick(mask: Mask<W>, yes: Self, no: Self) -> Self { Self { v: mask.pick(yes.v, no.v), d: mask.pick(yes.d, no.d) } }
}

impl<const W: usize> Solving<W> for Dual<W> {
    type One = Dual<1>;
    #[inline(always)] fn cbrt(self) -> Self { let root = self.v.map(crate::math::fast::cbrt); Self { v: root, d: 1.0 / (3.0 * (root * root)) * self.d } }
    #[inline(always)] fn atan(self) -> Self { Self { v: self.v.atan2(Lanes::splat(1.0)), d: 1.0 / (1.0 + self.v * self.v) * self.d } }
    #[inline(always)] fn lane(self, i: usize) -> Dual<1> { Dual { v: Lanes([self.v.0[i]]), d: Lanes([self.d.0[i]]) } }
    #[inline(always)] fn join(one: impl Fn(usize) -> Dual<1>) -> Self {
        let one: [Dual<1>; W] = std::array::from_fn(one);
        Self { v: Lanes(std::array::from_fn(|i| one[i].v.0[0])), d: Lanes(std::array::from_fn(|i| one[i].d.0[0])) }
    }
}

impl Flow<1> for Second {
    fn new(v: Lanes<1>, d: f64) -> Self { Self { v: v.0[0], d, dd: 0.0 } }
    fn value(self) -> Lanes<1> { Lanes([self.v]) }
    fn with(self, v: Lanes<1>) -> Self { Self { v: v.0[0], ..self } }
    fn sin_cos(self) -> (Self, Self) { Timed::sin_cos(self) }
    fn square(self) -> Self { Number::square(self) }
    fn sqrt(self) -> Self { Number::sqrt(self) }
    fn reciprocal(self) -> Self { Number::inverse(self) }
    fn pick(mask: Mask<1>, yes: Self, no: Self) -> Self { if mask.any() { yes } else { no } }
}

impl Solving<1> for Second {
    type One = Self;
    fn cbrt(self) -> Self { Smooth::cbrt(self) }
    fn atan(self) -> Self { Timed::atan(self) }
    fn lane(self, _: usize) -> Self { self }
    fn join(one: impl Fn(usize) -> Self) -> Self { one(0) }
}

impl<const W: usize> Flow<W> for Lanes<W> {
    #[inline(always)] fn new(v: Lanes<W>, _: f64) -> Self { v }
    #[inline(always)] fn value(self) -> Lanes<W> { self }
    #[inline(always)] fn with(self, v: Lanes<W>) -> Self { v }
    #[inline(always)] fn sin_cos(self) -> (Self, Self) { self.sin_cos() }
    #[inline(always)] fn square(self) -> Self { self * self }
    #[inline(always)] fn sqrt(self) -> Self { self.sqrt() }
    #[inline(always)] fn reciprocal(self) -> Self { 1.0 / self }
    #[inline(always)] fn pick(mask: Mask<W>, yes: Self, no: Self) -> Self { mask.pick(yes, no) }
}

impl Flow<1> for Derivative1<f64> {
    fn new(v: Lanes<1>, d: f64) -> Self { Self { v: v.0[0], d } }
    fn value(self) -> Lanes<1> { Lanes([self.v]) }
    fn with(self, v: Lanes<1>) -> Self { Self { v: v.0[0], ..self } }
    fn sin_cos(self) -> (Self, Self) { Timed::sin_cos(self) }
    fn square(self) -> Self { Number::square(self) }
    fn sqrt(self) -> Self { Number::sqrt(self) }
    fn reciprocal(self) -> Self { Number::inverse(self) }
    fn pick(mask: Mask<1>, yes: Self, no: Self) -> Self { if mask.any() { yes } else { no } }
}

/// Position, velocity and acceleration.
pub(crate) fn motion(p: [Second; 3]) -> crate::attitude::State {
    let part = |f: fn(&Second) -> f64| Vector3::new(f(&p[0]), f(&p[1]), f(&p[2]));
    crate::attitude::State { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) }
}
