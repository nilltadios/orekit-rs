//! Numbers for the averaged equations: plain ones, or with derivatives.
use crate::lof::Number;
use crate::math::fast;
use crate::math::gradient::{Gradient, Real};

pub(crate) trait Term: Real {
    /// The variable with number `i` if there are derivatives.
    fn variable(i: usize, v: f64) -> Self;
    /// Whether the value and all derivatives are zero.
    fn is_zero(self) -> bool;
    fn atan(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn powi(self, n: i64) -> Self;
    fn cbrt(self) -> Self;
    fn atan2(self, x: Self) -> Self;
    /// Another value with the same derivatives.
    fn moved_to(self, v: f64) -> Self;
    /// The first for plain numbers, the second for those with derivatives, where Orekit rounds in another order.
    fn either<R>(plain: impl FnOnce() -> R, derived: impl FnOnce() -> R) -> R;
}

impl Term for f64 {
    fn variable(_: usize, v: f64) -> Self { v }
    fn is_zero(self) -> bool { self == 0.0 }
    fn atan(self) -> Self { fast::atan(self) }
    fn sin_cos(self) -> (Self, Self) { fast::sin_cos(self) }
    fn powi(self, n: i64) -> Self { fast::powi(self, n) }
    fn cbrt(self) -> Self { fast::cbrt(self) }
    fn atan2(self, x: Self) -> Self { fast::atan2(self, x) }
    fn moved_to(self, v: f64) -> Self { v }
    #[inline(always)] fn either<R>(plain: impl FnOnce() -> R, _: impl FnOnce() -> R) -> R { plain() }
}

impl<const N: usize> Term for Gradient<N> {
    fn variable(i: usize, v: f64) -> Self { Gradient::variable(i, v) }
    fn is_zero(self) -> bool { self.v == 0.0 && self.d.iter().all(|&d| d == 0.0) }
    fn atan(self) -> Self { crate::frames::dual::Timed::atan(self) }
    fn sin_cos(self) -> (Self, Self) { crate::frames::dual::Timed::sin_cos(self) }
    fn atan2(self, x: Self) -> Self { crate::frames::dual::Timed::atan2(self, x) }
    fn powi(self, n: i64) -> Self { if n == 0 { Self::ONE } else { Gradient::powi(self, n) } }
    fn cbrt(self) -> Self { crate::orbits::smooth::Smooth::cbrt(self) }
    fn moved_to(self, v: f64) -> Self { Self { v, ..self } }
    #[inline(always)] fn either<R>(_: impl FnOnce() -> R, derived: impl FnOnce() -> R) -> R { derived() }
}
