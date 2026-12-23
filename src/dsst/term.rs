//! Numbers for the averaged equations: plain ones, or with derivatives.
use crate::lof::Number;
use crate::math::fast;
use crate::math::gradient::{Gradient, Real};

pub(crate) trait Term: Real {
    fn atan(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn powi(self, n: i64) -> Self;
    /// Another value with the same derivatives.
    fn moved_to(self, v: f64) -> Self;
    /// The first for plain numbers, the second for those with derivatives, where Orekit rounds in another order.
    fn either(plain: impl FnOnce() -> Self, derived: impl FnOnce() -> Self) -> Self;
}

impl Term for f64 {
    fn atan(self) -> Self { fast::atan(self) }
    fn sin_cos(self) -> (Self, Self) { fast::sin_cos(self) }
    fn powi(self, n: i64) -> Self { fast::powi(self, n) }
    fn moved_to(self, v: f64) -> Self { v }
    #[inline(always)] fn either(plain: impl FnOnce() -> Self, _: impl FnOnce() -> Self) -> Self { plain() }
}

impl<const N: usize> Term for Gradient<N> {
    fn atan(self) -> Self { crate::frames::dual::Timed::atan(self) }
    fn sin_cos(self) -> (Self, Self) { crate::frames::dual::Timed::sin_cos(self) }
    fn powi(self, n: i64) -> Self { if n == 0 { Self::ONE } else { Gradient::powi(self, n) } }
    fn moved_to(self, v: f64) -> Self { Self { v, ..self } }
    #[inline(always)] fn either(_: impl FnOnce() -> Self, derived: impl FnOnce() -> Self) -> Self { derived() }
}
