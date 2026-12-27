//! Plain numbers as parts of numbers with derivatives.
use super::gradient::{Real, Triple};
use super::scalar::Scalar;
use super::vector::Vector3;
use crate::frames::dual::Timed;
use crate::lof::Number;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A plain number in a [`super::scalar::Derivative1`] or [`super::scalar::Derivative2`] that stands for a `FieldUnivariateDerivative1<Binary64>` or `2`. With `f64`
/// these are `UnivariateDerivative1` and `2`, which round some functions in another way.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plain(pub f64);

impl From<f64> for Plain { #[inline(always)] fn from(v: f64) -> Self { Self(v) } }
impl Neg for Plain { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self(-self.0) } }
macro_rules! operators { ($($op:ident $f:ident)*) => { $(
    impl $op for Plain { type Output = Self; #[inline(always)] fn $f(self, b: Self) -> Self { Self(self.0.$f(b.0)) } }
    impl $op<f64> for Plain { type Output = Self; #[inline(always)] fn $f(self, b: f64) -> Self { Self(self.0.$f(b)) } }
)* }; }
operators!(Add add Sub sub Mul mul Div div);

/// The same functions as those of `f64`.
macro_rules! as_plain { ($trait:ident: $($f:ident)*; $($g:ident)*) => {
    $(#[inline(always)] fn $f(self) -> Self { Self($trait::$f(self.0)) })*
    $(#[inline(always)] fn $g(self, b: Self) -> Self { Self($trait::$g(self.0, b.0)) })*
}; }

impl Number for Plain {
    const ZERO: Self = Self(0.0);
    const ONE: Self = Self(1.0);
    #[inline(always)] fn value(self) -> f64 { self.0 }
    #[inline(always)] fn combine(a: [Self; 2], b: [Self; 2]) -> Self { Self(f64::combine(a.map(|a| a.0), b.map(|b| b.0))) }
    as_plain!(Number: square sqrt inverse;);
}

impl Timed for Plain {
    #[inline(always)] fn constant(v: f64) -> Self { Self(v) }
    #[inline(always)] fn sin_cos(self) -> (Self, Self) { let (s, c) = Timed::sin_cos(self.0); (Self(s), Self(c)) }
    fn copysign(self, sign: f64) -> Self { Self(self.0.copysign(sign)) }
    fn scalb(self, n: i32) -> Self { Self(self.0.scalb(n)) }
    as_plain!(Timed: atan; over atan2);
}

impl Real for Plain {
    const VARIES: bool = true;
    #[inline(always)] fn constant(v: f64) -> Self { Self(v) }
    #[inline(always)] fn combine3(a: [Self; 3], b: [Self; 3]) -> Self { Self(f64::combine3(a.map(|a| a.0), b.map(|b| b.0))) }
    fn under(self, c: f64) -> Self { Self(c / self.0) }
    fn moved(u: Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        Triple(f64::moved(Triple(u.0.map(|u| u.0)), position, change).0.map(Self))
    }
    as_plain!(Real: asin acos; polar);
}

impl Scalar for Plain {
    type Part = Self;
    fn part(self) -> Self { self }
    fn whole(part: Self) -> Self { part }
    const COUNT: usize = 1;
    fn nth(&self, _: usize) -> f64 { self.0 }
    fn set_nth(&mut self, _: usize, v: f64) { self.0 = v; }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.0.is_small(base.0, threshold) }
    fn size(self) -> f64 { self.0.size() }
    #[inline(always)] fn sinh_cosh(self) -> (Self, Self) { let (s, c) = Scalar::sinh_cosh(self.0); (Self(s), Self(c)) }
    fn nth_root(self, n: i32) -> Self { Self(self.0.nth_root(n)) }
    fn pow(self, p: f64) -> Self { Self(Scalar::pow(self.0, p)) }
    fn powi(self, n: i32) -> Self { Self(Scalar::powi(self.0, n)) }
    fn exponential(self, base: f64) -> Self { Self(self.0.exponential(base)) }
    fn remainder_of(self, b: f64) -> Self { Self(self.0.remainder_of(b)) }
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self { Self(super::vector::sum_of_products::<ARRAYS>(pairs.len(), |i| (pairs[i].0.0, pairs[i].1.0))) }
    fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self { Self(super::vector::sum_of_products::<ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.0))) }
    as_plain!(Scalar: addendum exp log log1p log10 sin cos tan sinh cosh tanh asinh cbrt to_degrees to_radians; power hypot remainder);
}
