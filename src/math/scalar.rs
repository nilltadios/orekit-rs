//! The numbers that everything with derivatives is computed with: one trait for plain numbers, numbers with any fixed number of partial derivatives, and numbers
//! with one or two derivatives by one variable, whose parts may have partial derivatives themselves.
//!
//! | here | Hipparchus |
//! |---|---|
//! | `f64` | `Binary64` |
//! | [`Gradient<N>`] | `Gradient` |
//! | [`Derivative1`] | `UnivariateDerivative1` |
//! | [`Derivative2`] | `UnivariateDerivative2` |
//! | `Derivative1<Gradient<N>>` | `FieldUnivariateDerivative1<Gradient>` |
//! | `Derivative2<Gradient<N>>` | `FieldUnivariateDerivative2<Gradient>` |
//! | [`super::field_gradient::FieldGradient`] | `FieldGradient` |
//!
//! Each rounds as its own class does, so the same formula has other last bits in the derivatives of each.
use super::fast;
use super::gradient::{Gradient, Real, Triple};
use super::plain::Plain;
use super::vector::{sum_of_products, Vector3};
use crate::frames::dual::{exponent, Timed};
use crate::lof::Number;
use std::fmt::Debug;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A number that code with derivatives is written for.
pub trait Scalar: Real + Timed + Add<f64, Output = Self> + Sub<f64, Output = Self> + From<f64> + PartialEq + Debug + Send + Sync + 'static {
    /// Zero with the derivatives of this number, as `getAddendum`. Of a [`Derivative1`] or [`Derivative2`] only the derivatives by its own variable stay.
    fn addendum(self) -> Self;
    /// Whether two numbers are the same for Hipparchus, which lets partial derivatives of a [`Gradient`] differ by one unit in the last place.
    fn same(self, b: Self) -> bool { self == b }
    fn is_zero(self) -> bool { self.same(Self::ZERO) }
    /// Whether the value and all derivatives are small compared with those of another number.
    fn is_small(self, base: Self, threshold: f64) -> bool;
    /// Sum of the sizes of the value and the derivatives, as `norm`.
    fn size(self) -> f64;

    fn exp(self) -> Self;
    fn log(self) -> Self;
    fn log1p(self) -> Self;
    fn log10(self) -> Self;
    fn sin(self) -> Self { Timed::sin_cos(self).0 }
    fn cos(self) -> Self { Timed::sin_cos(self).1 }
    fn tan(self) -> Self;
    fn sinh(self) -> Self;
    fn cosh(self) -> Self;
    fn sinh_cosh(self) -> (Self, Self);
    fn tanh(self) -> Self;
    fn asinh(self) -> Self;
    fn cbrt(self) -> Self;
    /// The root of order `n`, which is not 0.
    fn nth_root(self, n: i32) -> Self;
    /// This number to a power that is constant.
    fn pow(self, p: f64) -> Self;
    fn powi(self, n: i32) -> Self;
    /// This number to a power with derivatives.
    fn power(self, p: Self) -> Self { (self.log() * p).exp() }
    /// A constant to this power.
    fn exponential(self, base: f64) -> Self;
    /// Length of the hypotenuse, without needless overflow.
    fn hypot(self, b: Self) -> Self {
        let (x, y) = (self.value(), b.value());
        if x.is_infinite() || y.is_infinite() { return Self::from(f64::INFINITY); }
        if x.is_nan() || y.is_nan() { return Self::from(f64::NAN); }
        let (ex, ey) = (exponent(x), exponent(y));
        if ex > ey + 27 { return Real::abs(self); }
        if ey > ex + 27 { return Real::abs(b); }
        let middle = (ex + ey) / 2;
        let (x, y) = (self.scalb(-middle), b.scalb(-middle));
        (x * x + y * y).sqrt().scalb(middle)
    }
    /// What remains after the division that is rounded to the nearest whole number, as `remainder`.
    fn remainder(self, b: Self) -> Self;
    /// The same for a constant divisor, which leaves the derivatives untouched.
    fn remainder_of(self, b: f64) -> Self;
    fn to_degrees(self) -> Self;
    fn to_radians(self) -> Self;
    // these are constant next to any date, so they have no derivatives
    fn floor(self) -> Self { Self::from(self.value().floor()) }
    fn ceil(self) -> Self { Self::from(self.value().ceil()) }
    fn rint(self) -> Self { Self::from(fast::rint(self.value())) }
    fn sign(self) -> Self { let v = self.value(); Self::from(if v < 0.0 { -1.0 } else if v > 0.0 { 1.0 } else { v }) }
    fn ulp(self) -> Self { let v = self.value(); Self::from(if v.is_infinite() { f64::INFINITY } else { (v - f64::from_bits(v.to_bits() ^ 1)).abs() }) }

    /// Compensated sum of products: `linearCombination` of two to four pairs, or with `ARRAYS` that of two arrays, whose last bit differs for three and four pairs.
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self;
    /// The same with constant weights.
    fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self;

    /// The parts of a [`Derivative1`] or [`Derivative2`] that stands for a `FieldUnivariateDerivative1` or `2` of these numbers. Only plain ones are others there:
    /// `Derivative1<f64>` is `UnivariateDerivative1`, which rounds some functions in another way than `FieldUnivariateDerivative1<Binary64>`.
    type Part: Scalar;
    fn part(self) -> Self::Part;
    fn whole(part: Self::Part) -> Self;

    /// Whether it is a [`Gradient`].
    const GRADIENT: bool = false;
    /// How many plain numbers it has: the value, then all derivatives.
    const COUNT: usize;
    fn nth(&self, i: usize) -> f64;
    fn set_nth(&mut self, i: usize, v: f64);

    // sums of many products, for functions that are compiled for wider vectors
    #[inline(always)] fn product(self, b: Self) -> Self { self * b }
    /// This number and the product of two others.
    #[inline(always)] fn plus_product(self, a: Self, b: Self) -> Self { self + a * b }
    #[inline(always)] fn plus_scaled(self, a: Self, k: f64) -> Self { self + a * k }
}

/// `FastMath.IEEEremainder`, which is not that of the standard where the quotient is large.
pub(crate) fn remainder(x: f64, y: f64) -> f64 {
    if !x.is_finite() || !y.is_finite() || y == 0.0 { return if y.is_infinite() && !x.is_infinite() { x } else { f64::NAN }; }
    let n = fast::rint(x / y);
    let r = if n.is_infinite() { 0.0 } else { x - y * n };
    if r == 0.0 { r.copysign(x) } else { r }
}

/// The same number up to one unit in the last place, as `Precision.equals`.
fn near(a: f64, b: f64) -> bool {
    a == b || a.is_sign_negative() == b.is_sign_negative() && a.to_bits().abs_diff(b.to_bits()) <= 1 && !a.is_nan() && !b.is_nan()
        || a.abs() + b.abs() <= f64::from_bits(1)
}

/// Whether Java sees a sign: it has only one NaN, without.
#[inline(always)]
pub(crate) fn is_negative(x: f64) -> bool { x.is_sign_negative() && !x.is_nan() }

impl Timed for f64 {
    fn constant(v: f64) -> Self { v }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self { fast::atan(self) }
    fn atan2(self, x: Self) -> Self { fast::atan2(self, x) }
    fn sin_cos(self) -> (Self, Self) { fast::sin_cos(self) }
    fn copysign(self, sign: f64) -> Self { self.copysign(sign) }
    fn scalb(self, n: i32) -> Self { fast::scalb(self, n) }
}

impl Scalar for f64 {
    fn addendum(self) -> Self { 0.0 }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.abs() <= (base * threshold).abs() }
    fn size(self) -> f64 { self.abs() }
    fn exp(self) -> Self { fast::exp(self) }
    fn log(self) -> Self { fast::log(self) }
    fn log1p(self) -> Self { fast::log1p(self) }
    fn log10(self) -> Self { fast::log10(self) }
    fn sin(self) -> Self { fast::sin(self) }
    fn cos(self) -> Self { fast::cos(self) }
    fn tan(self) -> Self { fast::tan(self) }
    fn sinh(self) -> Self { fast::sinh(self) }
    fn cosh(self) -> Self { fast::cosh(self) }
    fn sinh_cosh(self) -> (Self, Self) { fast::sinh_cosh(self) }
    fn tanh(self) -> Self { fast::tanh(self) }
    fn asinh(self) -> Self { fast::asinh(self) }
    fn cbrt(self) -> Self { fast::cbrt(self) }
    fn nth_root(self, n: i32) -> Self {
        if self < 0.0 { if n % 2 == 0 { f64::NAN } else { -fast::pow(-self, 1.0 / f64::from(n)) } } else { fast::pow(self, 1.0 / f64::from(n)) }
    }
    fn pow(self, p: f64) -> Self { fast::pow(self, p) }
    fn powi(self, n: i32) -> Self { fast::powi(self, n.into()) }
    fn power(self, p: Self) -> Self { fast::pow(self, p) }
    fn exponential(self, base: f64) -> Self { fast::pow(base, self) }
    fn hypot(self, b: Self) -> Self { fast::hypot(self, b) }
    fn remainder(self, b: Self) -> Self { remainder(self, b) }
    fn remainder_of(self, b: f64) -> Self { remainder(self, b) }
    fn to_degrees(self) -> Self { fast::to_degrees(self) }
    fn to_radians(self) -> Self { fast::to_radians(self) }
    #[inline(always)] fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self { sum_of_products::<ARRAYS>(pairs.len(), |i| pairs[i]) }
    #[inline(always)] fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self { Self::sum::<ARRAYS>(pairs) }
    type Part = Plain;
    #[inline(always)] fn part(self) -> Plain { Plain(self) }
    #[inline(always)] fn whole(part: Plain) -> Self { part.0 }
    const COUNT: usize = 1;
    fn nth(&self, _: usize) -> f64 { *self }
    fn set_nth(&mut self, _: usize, v: f64) { *self = v; }
}

impl<const N: usize> From<f64> for Gradient<N> { #[inline(always)] fn from(v: f64) -> Self { Self::constant(v) } }

/// Numbers whose parts are of the same type.
macro_rules! own_part { () => {
    type Part = Self;
    #[inline(always)] fn part(self) -> Self { self }
    #[inline(always)] fn whole(part: Self) -> Self { part }
}; }

impl<const N: usize> Scalar for Gradient<N> {
    const GRADIENT: bool = true;
    own_part!();
    const COUNT: usize = 1 + N;
    #[inline(always)] fn nth(&self, i: usize) -> f64 { if i == 0 { self.v } else { self.d[i - 1] } }
    #[inline(always)] fn set_nth(&mut self, i: usize, v: f64) { if i == 0 { self.v = v; } else { self.d[i - 1] = v; } }
    // plain loops, which the compiler turns into vectors also where it does not see through closures
    #[inline(always)]
    fn product(self, b: Self) -> Self {
        let mut p = Self::constant(self.v * b.v);
        for i in 0..N { p.d[i] = self.d[i] * b.v + self.v * b.d[i]; }
        p
    }
    #[inline(always)]
    fn plus_product(mut self, a: Self, b: Self) -> Self {
        self.v += a.v * b.v;
        for i in 0..N { self.d[i] += a.d[i] * b.v + a.v * b.d[i]; }
        self
    }
    #[inline(always)]
    fn plus_scaled(mut self, a: Self, k: f64) -> Self {
        self.v += a.v * k;
        for i in 0..N { self.d[i] += a.d[i] * k; }
        self
    }
    #[inline(always)] fn addendum(self) -> Self { Self { v: 0.0, ..self } }
    fn same(self, b: Self) -> bool { self.v == b.v && self.d.iter().zip(&b.d).all(|(&a, &b)| near(a, b)) }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.is_small(base, threshold) }
    fn size(self) -> f64 { self.size() }
    fn exp(self) -> Self { self.exp() }
    fn log(self) -> Self { self.log() }
    fn log1p(self) -> Self { self.compose(fast::log1p(self.v), 1.0 / (1.0 + self.v)) }
    fn log10(self) -> Self { self.log10() }
    fn tan(self) -> Self { self.tan() }
    fn sinh(self) -> Self { self.sinh() }
    fn cosh(self) -> Self { self.compose(fast::cosh(self.v), fast::sinh(self.v)) }
    fn sinh_cosh(self) -> (Self, Self) { self.sinh_cosh() }
    fn tanh(self) -> Self { let t = fast::tanh(self.v); self.compose(t, 1.0 - t * t) }
    fn asinh(self) -> Self { self.asinh() }
    fn cbrt(self) -> Self { let c = fast::cbrt(self.v); self.compose(c, 1.0 / (3.0 * c * c)) }
    fn nth_root(self, n: i32) -> Self {
        match n {
            2 => self.sqrt(),
            3 => Scalar::cbrt(self),
            _ => {
                let r = fast::pow(self.v, 1.0 / f64::from(n));
                self.compose(r, 1.0 / (f64::from(n) * fast::powi(r, i64::from(n) - 1)))
            }
        }
    }
    fn pow(self, p: f64) -> Self { self.pow(p) }
    fn powi(self, n: i32) -> Self { self.powi(n.into()) }
    fn exponential(self, base: f64) -> Self {
        if base == 0.0 { return Self::ZERO; }
        let v = fast::pow(base, self.v);
        self.compose(v, v * fast::log(base))
    }
    fn remainder(self, b: Self) -> Self {
        let v = remainder(self.v, b.v);
        let k = fast::rint((self.v - v) / b.v);
        Self { v, d: std::array::from_fn(|i| self.d[i] - k * b.d[i]) }
    }
    fn remainder_of(self, b: f64) -> Self { Self { v: remainder(self.v, b), ..self } }
    fn to_degrees(self) -> Self { self.to_degrees() }
    fn to_radians(self) -> Self { Self { v: fast::to_radians(self.v), d: self.d.map(fast::to_radians) } }
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self {
        Self {
            v: sum_of_products::<ARRAYS>(pairs.len(), |i| (pairs[i].0.v, pairs[i].1.v)),
            d: std::array::from_fn(|k| sum_of_products::<ARRAYS>(2 * pairs.len(), |i| {
                let (a, b) = &pairs[i / 2];
                if i % 2 == 0 { (a.v, b.d[k]) } else { (a.d[k], b.v) }
            })),
        }
    }
    fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self {
        Self {
            v: sum_of_products::<ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.v)),
            d: std::array::from_fn(|k| sum_of_products::<ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.d[k]))),
        }
    }
}

/// A number and its derivative by one variable, mostly time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Derivative1<T = f64> { pub v: T, pub d: T }

/// A number and its first two derivatives by one variable, mostly time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Derivative2<T = f64> { pub v: T, pub d: T, pub dd: T }

/// Computes with two numbers whose parts are of the kind `T`. Of a part with many numbers it is a function of its own, since the code of the library would be some times as large with all of them in line.
#[inline(always)]
fn together<T: Scalar, A, B, R>(a: A, b: B, compute: impl FnOnce(A, B) -> R) -> R { if T::COUNT > 3 { apart(a, b, compute) } else { compute(a, b) } }
#[inline(never)]
fn apart<A, B, R>(a: A, b: B, compute: impl FnOnce(A, B) -> R) -> R { compute(a, b) }

macro_rules! by_parts { ($type:ident: $($part:ident)*; $($derivative:ident)*) => {
    impl<T: Scalar> $type<T> {
        /// A number that does not change with the variable.
        pub const fn fixed(v: T) -> Self { Self { v, $($derivative: T::ZERO),* } }
        /// The variable itself: its derivative is one.
        pub const fn variable(v: T) -> Self { Self { d: T::ONE, ..Self::fixed(v) } }
        /// This number times one that does not change with the variable.
        pub fn times(self, b: T) -> Self { Self { $($part: self.$part * b),* } }
    }
    impl<T: Scalar> From<f64> for $type<T> { fn from(v: f64) -> Self { Self::fixed(T::from(v)) } }
    impl<T: Scalar> Add for $type<T> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { together::<T, _, _, _>(self, b, |a, b| Self { $($part: a.$part + b.$part),* }) } }
    impl<T: Scalar> Sub for $type<T> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { together::<T, _, _, _>(self, b, |a, b| Self { $($part: a.$part - b.$part),* }) } }
    impl<T: Scalar> Neg for $type<T> { type Output = Self; #[inline(always)] fn neg(self) -> Self { together::<T, _, _, _>(self, (), |a, ()| Self { $($part: -a.$part),* }) } }
    impl<T: Scalar> Add<f64> for $type<T> { type Output = Self; #[inline(always)] fn add(self, b: f64) -> Self { Self { v: self.v + b, ..self } } }
    impl<T: Scalar> Sub<f64> for $type<T> { type Output = Self; #[inline(always)] fn sub(self, b: f64) -> Self { Self { v: self.v - b, ..self } } }
    impl<T: Scalar> Mul<f64> for $type<T> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { together::<T, _, _, _>(self, b, |a, b| Self { $($part: a.$part * b),* }) } }
    impl<T: Scalar> Div<f64> for $type<T> { type Output = Self; #[inline(always)] fn div(self, b: f64) -> Self { self * (1.0 / b) } }
}; }
by_parts!(Derivative1: v d; d);
by_parts!(Derivative2: v d dd; d dd);

/// [`Scalar::sum`] of `n` pairs. Up to 12 of them, which is what four numbers with two derivatives need, take no memory from the heap.
pub(super) fn sum<T: Scalar, const ARRAYS: bool>(n: usize, pair: impl Fn(usize) -> (T, T)) -> T {
    const FEW: usize = 12;
    if n > FEW { return T::sum::<ARRAYS>(&(0..n).map(pair).collect::<Vec<_>>()); }
    let few: [(T, T); FEW] = std::array::from_fn(|i| if i < n { pair(i) } else { (T::ZERO, T::ZERO) });
    T::sum::<ARRAYS>(&few[..n])
}

/// The same for [`Scalar::weighted`].
pub(super) fn weighted<T: Scalar, const ARRAYS: bool>(n: usize, pair: impl Fn(usize) -> (f64, T)) -> T {
    const FEW: usize = 4;
    if n > FEW { return T::weighted::<ARRAYS>(&(0..n).map(pair).collect::<Vec<_>>()); }
    let few: [(f64, T); FEW] = std::array::from_fn(|i| if i < n { pair(i) } else { (0.0, T::ZERO) });
    T::weighted::<ARRAYS>(&few[..n])
}

/// What both kinds have from the parts they are made of.
macro_rules! scalar_by_parts { ($($part:ident)*) => {
    fn same(self, b: Self) -> bool { true $(&& self.$part.same(b.$part))* }
    fn is_small(self, base: Self, threshold: f64) -> bool { true $(&& self.$part.is_small(base.$part, threshold))* }
    fn size(self) -> f64 { 0.0 $(+ self.$part.size())* }
    fn to_degrees(self) -> Self { Self { $($part: self.$part.to_degrees()),* } }
    fn to_radians(self) -> Self { Self { $($part: self.$part.to_radians()),* } }
    fn remainder_of(self, b: f64) -> Self { Self { v: self.v.remainder_of(b), ..self } }
    const COUNT: usize = [$(stringify!($part)),*].len() * T::COUNT;
    fn nth(&self, i: usize) -> f64 { [$(self.$part),*][i / T::COUNT].nth(i % T::COUNT) }
    fn set_nth(&mut self, i: usize, v: f64) { let parts = [$(&mut self.$part),*]; if let Some(part) = parts.into_iter().nth(i / T::COUNT) { part.set_nth(i % T::COUNT, v); } }
    fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self {
        Self { $($part: weighted::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.$part))),* }
    }
}; }

impl<T: Scalar> Derivative1<T> {
    /// A function of this number, given its value and derivative here.
    #[inline(always)] pub fn compose(self, v: T, slope: T) -> Self { together::<T, _, _, _>(self, [v, slope], |a, [v, slope]| Self { v, d: slope * a.d }) }
}

impl<T: Scalar> Mul for Derivative1<T> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: Self) -> Self { together::<T, _, _, _>(self, b, |a, b| Self { v: a.v * b.v, d: T::combine([a.d, a.v], [b.v, b.d]) }) }
}
impl<T: Scalar> Div for Derivative1<T> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        Self { v: self.v * inverse, d: T::combine([self.d, -self.v], [b.v, b.d]) * (inverse * inverse) }
    }
}

impl<T: Scalar> Number for Derivative1<T> {
    const ZERO: Self = Self::fixed(T::ZERO);
    const ONE: Self = Self::fixed(T::ONE);
    fn value(self) -> f64 { self.v.value() }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self { v: T::combine([a.v, b.v], [x.v, y.v]), d: T::sum::<false>(&[(a.v, x.d), (a.d, x.v), (b.v, y.d), (b.d, y.v)]) }
    }
    fn square(self) -> Self { self.compose(self.v.square(), self.v * 2.0) }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); self.compose(s, (s + s).inverse()) }
    fn inverse(self) -> Self { let v = self.v.inverse(); self.compose(v, -v.square()) }
}

impl<T: Scalar> Timed for Derivative1<T> {
    fn constant(v: f64) -> Self { v.into() }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self { self.compose(self.v.atan(), (self.v.square() + 1.0).inverse()) }
    fn atan2(self, x: Self) -> Self {
        Self { v: self.v.atan2(x.v), d: T::combine([x.v, -x.d], [self.d, self.v]) * (self.v.square() + x.v.square()).inverse() }
    }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.v.sin_cos(); (self.compose(s, c), self.compose(c, -s)) }
    fn copysign(self, sign: f64) -> Self { if is_negative(self.value()) == is_negative(sign) { self } else { -self } }
    fn scalb(self, n: i32) -> Self { Self { v: self.v.scalb(n), d: self.d.scalb(n) } }
}

impl<T: Scalar> Real for Derivative1<T> {
    const VARIES: bool = true;
    fn constant(v: f64) -> Self { v.into() }
    fn combine3([a, b, c]: [Self; 3], [x, y, z]: [Self; 3]) -> Self {
        Self { v: T::combine3([a.v, b.v, c.v], [x.v, y.v, z.v]), d: T::sum::<false>(&[(a.v, x.d), (a.d, x.v), (b.v, y.d), (b.d, y.v), (c.v, z.d), (c.d, z.v)]) }
    }
    fn under(self, c: f64) -> Self { self.inverse() * c }
    fn asin(self) -> Self { self.compose(self.v.asin(), (-self.v.square() + 1.0).sqrt().inverse()) }
    fn acos(self) -> Self { self.compose(self.v.acos(), -(-self.v.square() + 1.0).sqrt().inverse()) }
    fn polar(self, x: Self) -> Self { self.atan2(x) }
    fn moved(Triple(u): Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        let (Triple([a, b, c]), Triple([x, y, z])) = (T::moved(Triple(u.map(|u| u.v)), position, &change), T::moved(Triple(u.map(|u| u.d)), &change, &change));
        Triple([Self { v: a, d: x }, Self { v: b, d: y }, Self { v: c, d: z }])
    }
}

impl<T: Scalar> Scalar for Derivative1<T> {
    own_part!();
    fn addendum(self) -> Self { Self { v: T::ZERO, ..self } }
    scalar_by_parts!(v d);
    fn exp(self) -> Self { let e = self.v.exp(); self.compose(e, e) }
    fn log(self) -> Self { self.compose(self.v.log(), self.v.inverse()) }
    fn log1p(self) -> Self { self.compose(self.v.log1p(), (self.v + 1.0).inverse()) }
    fn log10(self) -> Self { self.compose(self.v.log10(), (self.v * fast::log(10.0)).inverse()) }
    fn tan(self) -> Self { let t = self.v.tan(); self.compose(t, t * t + 1.0) }
    fn sinh(self) -> Self { if T::VARIES { self.sinh_cosh().0 } else { self.compose(self.v.sinh(), self.v.cosh()) } }
    fn cosh(self) -> Self { if T::VARIES { self.sinh_cosh().1 } else { self.compose(self.v.cosh(), self.v.sinh()) } }
    fn sinh_cosh(self) -> (Self, Self) { let (s, c) = self.v.sinh_cosh(); (self.compose(s, c), self.compose(c, s)) }
    fn tanh(self) -> Self { let t = self.v.tanh(); self.compose(t, -(t * t) + 1.0) }
    fn asinh(self) -> Self { self.compose(self.v.asinh(), (self.v.square() + 1.0).sqrt().inverse()) }
    fn cbrt(self) -> Self {
        let c = self.v.cbrt();
        self.compose(c, if T::VARIES { c.square() * 3.0 } else { c * 3.0 * c }.inverse())
    }
    fn nth_root(self, n: i32) -> Self {
        match n {
            2 => self.sqrt(),
            3 => self.cbrt(),
            _ => { let r = self.v.pow(1.0 / f64::from(n)); self.compose(r, (r.powi(n - 1) * f64::from(n)).inverse()) }
        }
    }
    fn pow(self, p: f64) -> Self {
        if p == 0.0 { return Self::ONE; }
        let less = self.v.pow(p - 1.0);
        self.compose(less * self.v, less * p)
    }
    fn powi(self, n: i32) -> Self {
        if n == 0 { return Self::ONE; }
        let less = self.v.powi(n - 1);
        self.compose(less * self.v, less * f64::from(n))
    }
    fn exponential(self, base: f64) -> Self {
        if base == 0.0 { return Self::ZERO; }
        // with derivatives inside, Hipparchus takes the power by the logarithm
        let v = if T::VARIES { T::from(base).power(self.v) } else { self.v.exponential(base) };
        self.compose(v, v * fast::log(base))
    }
    fn remainder(self, b: Self) -> Self {
        let v = self.v.remainder(b.v);
        Self { v, d: self.d - ((self.v - v) / b.v).rint() * b.d }
    }
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self {
        Self {
            v: sum::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0.v, pairs[i].1.v)),
            d: sum::<T, ARRAYS>(2 * pairs.len(), |i| { let (a, b) = &pairs[i / 2]; if i % 2 == 0 { (a.v, b.d) } else { (a.d, b.v) } }),
        }
    }
}

impl<T: Scalar> Derivative2<T> {
    /// A function of this number, given its value and derivatives here.
    #[inline(always)]
    pub fn compose(self, by: [T; 3]) -> Self {
        together::<T, _, _, _>(self, by, |a, [v, slope, bend]| Self { v, d: slope * a.d, dd: T::combine([slope, bend], [a.dd, a.d.square()]) })
    }
}

impl Derivative2 {
    /// Coordinates with their first two derivatives.
    pub(crate) fn vector(p: Vector3, v: Vector3, a: Vector3) -> [Self; 3] {
        [(p.x, v.x, a.x), (p.y, v.y, a.y), (p.z, v.z, a.z)].map(|(v, d, dd)| Self { v, d, dd })
    }
    /// This number and a constant.
    pub(crate) fn plus(self, x: f64) -> Self { self + x }
}

impl<T: Scalar> Mul for Derivative2<T> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, b: Self) -> Self {
        together::<T, _, _, _>(self, b, |a, b| Self { v: a.v * b.v, d: T::combine([a.d, a.v], [b.v, b.d]), dd: T::combine3([a.dd, a.d + a.d, a.v], [b.v, b.d, b.dd]) })
    }
}
impl<T: Scalar> Div for Derivative2<T> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        let square = inverse * inverse;
        Self {
            v: self.v * inverse, d: T::combine([self.d, -self.v], [b.v, b.d]) * square,
            dd: T::sum::<false>(&[(self.dd, b.v * b.v), (self.d * -2.0, b.v * b.d), (self.v + self.v, b.d * b.d), (-self.v, b.v * b.dd)]) * (inverse * square),
        }
    }
}

impl<T: Scalar> Number for Derivative2<T> {
    const ZERO: Self = Self::fixed(T::ZERO);
    const ONE: Self = Self::fixed(T::ONE);
    fn value(self) -> f64 { self.v.value() }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self {
            v: T::combine([a.v, b.v], [x.v, y.v]), d: T::sum::<false>(&[(a.v, x.d), (a.d, x.v), (b.v, y.d), (b.d, y.v)]),
            dd: T::sum::<false>(&[(a.v, x.dd), (a.d + a.d, x.d), (a.dd, x.v), (b.v, y.dd), (b.d + b.d, y.d), (b.dd, y.v)]),
        }
    }
    fn square(self) -> Self {
        if T::VARIES { return self * self; }
        Self { v: self.v * self.v, d: self.v * 2.0 * self.d, dd: (self.v * self.dd + self.d * self.d) * 2.0 }
    }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        let twice = v * 2.0;
        let d = self.d / twice;
        Self { v, d, dd: (self.dd - if T::VARIES { d.square() * 2.0 } else { d * 2.0 * d }) / twice }
    }
    fn inverse(self) -> Self {
        let v = self.v.inverse();
        let square = v * v;
        Self { v, d: -self.d * square, dd: T::combine([self.d + self.d, -self.v], [self.d, self.dd]) * (v * square) }
    }
}

impl<T: Scalar> Timed for Derivative2<T> {
    fn constant(v: f64) -> Self { v.into() }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self {
        let k = (self.v.square() + 1.0).inverse();
        self.compose([self.v.atan(), k, self.v * -2.0 * k * k])
    }
    fn atan2(self, x: Self) -> Self { Self { v: self.v.atan2(x.v), ..if x.v.is_zero() { (-(x / self)).atan() } else { (self / x).atan() } } }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (self.compose([s, c, -s]), self.compose([c, -s, -c]))
    }
    fn copysign(self, sign: f64) -> Self { if is_negative(self.value()) == is_negative(sign) { self } else { -self } }
    fn scalb(self, n: i32) -> Self { Self { v: self.v.scalb(n), d: self.d.scalb(n), dd: self.dd.scalb(n) } }
}

impl<T: Scalar> Real for Derivative2<T> {
    const VARIES: bool = true;
    fn constant(v: f64) -> Self { v.into() }
    fn combine3([a, b, c]: [Self; 3], [x, y, z]: [Self; 3]) -> Self {
        Self {
            v: T::combine3([a.v, b.v, c.v], [x.v, y.v, z.v]), d: T::sum::<false>(&[(a.v, x.d), (a.d, x.v), (b.v, y.d), (b.d, y.v), (c.v, z.d), (c.d, z.v)]),
            dd: T::sum::<false>(&[(a.v, x.dd), (a.d + a.d, x.d), (a.dd, x.v), (b.v, y.dd), (b.d + b.d, y.d), (b.dd, y.v), (c.v, z.dd), (c.d + c.d, z.d), (c.dd, z.v)]),
        }
    }
    fn under(self, c: f64) -> Self { self.inverse() * c }
    fn polar(self, x: Self) -> Self { self.atan2(x) }
    fn moved(Triple(u): Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        let (Triple(v), Triple(d), Triple(dd)) = (T::moved(Triple(u.map(|u| u.v)), position, &change), T::moved(Triple(u.map(|u| u.d)), &change, &change),
            T::moved(Triple(u.map(|u| u.dd)), &change, &change));
        Triple(std::array::from_fn(|i| Self { v: v[i], d: d[i], dd: dd[i] }))
    }
    fn asin(self) -> Self {
        let inverse = (-self.v.square() + 1.0).inverse();
        let slope = inverse.sqrt();
        self.compose([self.v.asin(), slope, slope * self.v * inverse])
    }
    fn acos(self) -> Self {
        let inverse = (-self.v.square() + 1.0).inverse();
        let slope = -inverse.sqrt();
        self.compose([self.v.acos(), slope, slope * self.v * inverse])
    }
}

impl<T: Scalar> Scalar for Derivative2<T> {
    own_part!();
    fn addendum(self) -> Self { Self { v: T::ZERO, ..self } }
    scalar_by_parts!(v d dd);
    fn exp(self) -> Self { self.compose([self.v.exp(); 3]) }
    fn log(self) -> Self { let i = self.v.inverse(); self.compose([self.v.log(), i, -(i * i)]) }
    fn log1p(self) -> Self { let i = (self.v + 1.0).inverse(); self.compose([self.v.log1p(), i, -(i * i)]) }
    fn log10(self) -> Self {
        let inverse = self.v.inverse();
        let slope = inverse / fast::log(10.0);
        self.compose([self.v.log10(), slope, -(slope * inverse)])
    }
    fn tan(self) -> Self {
        let t = self.v.tan();
        let slope = t * t + 1.0;
        self.compose([t, slope, (slope + slope) * t])
    }
    fn sinh(self) -> Self { let (s, c) = (self.v.sinh(), self.v.cosh()); self.compose([s, c, s]) }
    fn cosh(self) -> Self { let (s, c) = (self.v.sinh(), self.v.cosh()); self.compose([c, s, c]) }
    fn sinh_cosh(self) -> (Self, Self) { let (s, c) = self.v.sinh_cosh(); (self.compose([s, c, s]), self.compose([c, s, c])) }
    fn tanh(self) -> Self {
        let t = self.v.tanh();
        let slope = -(t * t) + 1.0;
        self.compose([t, slope, slope * -2.0 * t])
    }
    fn asinh(self) -> Self {
        let inverse = (self.v.square() + 1.0).inverse();
        let slope = inverse.sqrt();
        self.compose([self.v.asinh(), slope, -self.v * slope * inverse])
    }
    fn cbrt(self) -> Self {
        let c = self.v.cbrt();
        let square = c.square();
        self.compose([c, (square * 3.0).inverse(), (square * -4.5 * self.v).inverse()])
    }
    fn nth_root(self, n: i32) -> Self {
        match n {
            2 => self.sqrt(),
            3 => self.cbrt(),
            _ => {
                let r = self.v.pow(1.0 / f64::from(n));
                let z = r.powi(n - 1) * f64::from(n);
                let (less, below) = (f64::from(1 - n), z.square() * r);
                self.compose([r, z.inverse(), if T::VARIES { below.inverse() * less } else { T::from(less) / below }])
            }
        }
    }
    fn pow(self, p: f64) -> Self {
        if p == 0.0 { return Self::ONE; }
        let least = self.v.pow(p - 2.0);
        let less = least * self.v;
        self.compose([less * self.v, less * p, least * (p * (p - 1.0))])
    }
    fn powi(self, n: i32) -> Self {
        if n == 0 { return Self::ONE; }
        let least = self.v.powi(n - 2);
        let less = least * self.v;
        self.compose([less * self.v, less * f64::from(n), least * f64::from(n.wrapping_mul(n - 1))])
    }
    fn exponential(self, base: f64) -> Self {
        if base == 0.0 { return Self::ZERO; }
        let v = if T::VARIES { T::from(base).power(self.v) } else { self.v.exponential(base) };
        let log = fast::log(base);
        let slope = v * log;
        Self { v, d: slope * self.d, dd: slope * (self.d.square() * log + self.dd) }
    }
    fn remainder(self, b: Self) -> Self {
        let v = self.v.remainder(b.v);
        let k = ((self.v - v) / b.v).rint();
        Self { v, d: self.d - k * b.d, dd: self.dd - k * b.dd }
    }
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self {
        Self {
            v: sum::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0.v, pairs[i].1.v)),
            d: sum::<T, ARRAYS>(2 * pairs.len(), |i| { let (a, b) = &pairs[i / 2]; if i % 2 == 0 { (a.v, b.d) } else { (a.d, b.v) } }),
            dd: sum::<T, ARRAYS>(3 * pairs.len(), |i| { let (a, b) = &pairs[i / 3]; match i % 3 { 0 => (a.v, b.dd), 1 => (a.d + a.d, b.d), _ => (a.dd, b.v) } }),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Something of everything, near which nothing jumps.
    fn f<T: Scalar>(x: T, y: T) -> T {
        let a = (x.square() + y * 0.3 + 1.0).sqrt().log() / (x.exp() * y.inverse());
        let b = Scalar::sin(x * y) * Scalar::cos(x - y) + x.tan().atan() * x.atan2(y) + (x * 0.4).asin() - (y * 0.2).acos();
        let c = x.sinh() * y.cosh() + x.tanh() * y.asinh() + x.cbrt() * y.nth_root(5) + x.pow(1.3) * y.powi(3) + x.power(y) + y.exponential(2.5);
        a + b + c + x.hypot(y) + y.remainder(x) + x.log10().to_radians() + T::sum::<false>(&[(x, y), (y, x), (x, x)])
            + T::weighted::<true>(&[(0.3, x), (2.0, y)]) + T::combine3([x, y, x], [y, y, x]) + T::combine([x, y], [y, -x]) + (x - y * 9.0).abs()
    }

    /// A length that no longer counts for the value still counts for the derivatives: `tools/unit-values.sh`.
    #[test]
    fn lengths_of_different_sizes() {
        use crate::math::gradient::Gradient;
        let h = Scalar::hypot(Gradient::<2>::variable(0, 1.0), Gradient::variable(1, 1.0 / f64::from(1 << 27)));
        assert_eq!([h.v, h.d[0], h.d[1]].map(f64::to_bits), [0x3ff0000000000000, 0x3ff0000000000000, 0x3e40000000000000]);
    }

    /// The second derivative is a quotient, not a product with an inverse: values of `UnivariateDerivative2.rootN`, `tools/unit-values.sh`.
    #[test]
    fn roots_with_second_derivatives() {
        let roots = [1.0, 2.0, 3.0, 4.0].map(|k| {
            let r = Derivative2 { v: 1.7 * k, d: 1.0, dd: 0.0 }.nth_root(5);
            [r.v, r.d, r.dd].map(f64::to_bits)
        });
        assert_eq!(roots, [[0x3ff1ca983b603b59, 0x3fc0bead650f46ec, 0xbfaf850a27a44948], [0x3ff46fdafac687a0, 0x3fb33c19647e9dc2, 0xbf921a7240772b0f],
            [0x3ff629ccaabf3a49, 0x3fabd00fe5545d3c, 0xbf81737d6cc17bc3], [0x3ff779d2dc9fdb3f, 0x3fa6184dfcd2b03d, 0xbf74cb94b1b73c77]]);
    }

    #[test]
    fn all_kinds_agree_with_each_other_and_with_differences() {
        // along a line through the plane, by which the numbers with one variable are differentiated
        let (x, y, dx, dy) = (0.7, 1.9, 0.6, -0.8);
        let at = |t: f64| f(x + t * dx, y + t * dy);
        let h = 1e-4;
        let (slope, bend) = ((at(h) - at(-h)) / (2.0 * h), (at(h) - 2.0 * at(0.0) + at(-h)) / (h * h));
        let near = |a: f64, b: f64, tolerance: f64| assert!((a - b).abs() < tolerance, "{a} {b}");
        let g = f(Gradient { v: x, d: [1.0, 0.0] }, Gradient { v: y, d: [0.0, 1.0] });
        let first = f(Derivative1 { v: x, d: dx }, Derivative1 { v: y, d: dy });
        let second = f(Derivative2 { v: x, d: dx, dd: 0.0 }, Derivative2 { v: y, d: dy, dd: 0.0 });
        near(g.d[0] * dx + g.d[1] * dy, slope, 1e-6);
        near(first.d, slope, 1e-6);
        near(second.dd, bend, 1e-5);
        let moving = |v: f64, d: f64, i: usize| Derivative2 { v: Gradient::<2>::variable(i, v), d: Gradient::constant(d), dd: Gradient::ZERO };
        let both = f(moving(x, dx, 0), moving(y, dy, 1));
        let once = f(Derivative1 { v: Gradient::<2>::variable(0, x), d: Gradient::constant(dx) }, Derivative1 { v: Gradient::variable(1, y), d: Gradient::constant(dy) });
        for value in [at(0.0), g.v, first.v, second.v, both.v.v, once.v.v] { near(value, at(0.0), 1e-13); }
        for (i, (a, b)) in both.d.d.into_iter().zip(once.d.d).enumerate() {
            near(both.v.d[i], g.d[i], 1e-13);
            near(a, b, 1e-12);
        }
        near(both.d.d[0] * dx + both.d.d[1] * dy, second.dd, 1e-12);
        near(both.dd.v, second.dd, 1e-12);
    }

    #[test]
    fn signs_and_zeros() {
        let g = Gradient::<1> { v: f64::NAN, d: [2.0] };
        assert_eq!(Real::abs(-g).d, [-2.0]);
        assert_eq!(remainder(-4.0, 2.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(remainder(5.0, 3.0), -1.0);
        assert!(remainder(1.0, 0.0).is_nan() && remainder(1.0, f64::INFINITY) == 1.0);
        // the smallest derivative there is counts as zero for partial derivatives alone
        assert!(Gradient { v: 0.0, d: [f64::from_bits(1)] }.is_zero() && !Derivative1 { v: 0.0, d: f64::from_bits(1) }.is_zero());
        assert!(Derivative1::<Gradient<1>>::variable(g).addendum() == Derivative1 { v: Gradient::ZERO, d: Gradient::ONE });
    }

    /// Partial derivatives of plain numbers and of numbers with a derivative.
    #[test]
    fn nested_partial_derivatives_agree_with_the_others() {
        use crate::math::field_gradient::FieldGradient;
        let (x, y) = (0.7, 1.9);
        let near = |a: f64, b: f64, tolerance: f64| assert!((a - b).abs() < tolerance, "{a} {b}");
        let g = f(Gradient::<2>::variable(0, x), Gradient::variable(1, y));
        let plain = f(FieldGradient::<f64, 2>::variable(0, x), FieldGradient::variable(1, y));
        near(plain.v, g.v, 1e-13);
        for i in 0..2 { near(plain.d[i], g.d[i], 1e-12); }
        let nested = f(FieldGradient::<Derivative1<f64>, 2>::variable(0, Derivative1 { v: x, d: 1.0 }), FieldGradient::variable(1, Derivative1 { v: y, d: 0.0 }));
        let twice = f(Derivative2 { v: x, d: 1.0, dd: 0.0 }, Derivative2 { v: y, d: 0.0, dd: 0.0 });
        near(nested.v.d, g.d[0], 1e-12);
        near(nested.d[0].v, g.d[0], 1e-12);
        near(nested.d[1].v, g.d[1], 1e-12);
        near(nested.d[0].d, twice.dd, 1e-10);
    }

    /// All numbers in one, in their order.
    #[test]
    fn numbers_by_their_place() {
        use crate::math::field_gradient::FieldGradient;
        fn check<T: Scalar>(mut x: T) {
            for i in 0..T::COUNT { x.set_nth(i, i as f64 + 1.0); }
            assert_eq!((0..T::COUNT).map(|i| x.nth(i)).collect::<Vec<_>>(), (1..=T::COUNT).map(|i| i as f64).collect::<Vec<_>>());
            assert_eq!(x.size(), (T::COUNT * (T::COUNT + 1)) as f64 / 2.0);
            assert!(x.is_small(x, 1.0) && !x.is_small(x, 0.5));
            for i in 0..T::COUNT { let mut large = x; large.set_nth(i, 1e3); assert!(!large.is_small(x, 1.0) && !large.same(x), "{i}"); }
            for sign in [1.0, -1.0] { assert_eq!((Timed::copysign(x, sign).value(), Timed::copysign(-x, sign).value()), (sign, sign)); }
            // one and two terms have their own way, and many too
            for n in [1, 2, 3, 13] {
                let pairs = vec![(x, T::from(1.0)); n];
                assert_eq!((T::sum::<false>(&pairs), T::weighted::<false>(&vec![(1.0, x); n])), (x * n as f64, x * n as f64), "{n}");
            }
        }
        check(0.0);
        check(Derivative1 { v: 0.0, d: 0.0 });
        check(Derivative2 { v: 0.0, d: 0.0, dd: 0.0 });
        check(Derivative2 { v: Gradient::<2>::ZERO, d: Gradient::ZERO, dd: Gradient::ZERO });
        check(FieldGradient::<f64, 3>::ZERO);
        check(FieldGradient::<Derivative1<f64>, 2>::ZERO);
    }
}
