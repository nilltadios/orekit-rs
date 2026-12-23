//! Numbers that carry their first and second time derivatives, with the rounding of Hipparchus' `DerivativeStructure`, which is not that of [`super::second`].
use super::vector::linear_combination;
use std::ops::{Add, Div, Mul, Neg};

/// The value and its derivatives.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Taylor(pub [f64; 3]);

impl Taylor {
    pub const ZERO: Self = Self([0.0; 3]);
    pub const ONE: Self = Self([1.0, 0.0, 0.0]);

    pub fn sqrt(self) -> Self {
        let [v, d, dd] = self.0;
        let s = v.sqrt();
        let first = d / (s * 2.0);
        Self([s, first, (dd - 2.0 * (first * first)) / (s * 2.0)])
    }

    /// The sum of products, whose value is rounded once.
    pub fn sum<const N: usize>(a: [Self; N], b: [Self; N]) -> Self {
        let mut total = (1..N).fold(a[0] * b[0], |sum, i| sum + a[i] * b[i]);
        total.0[0] = linear_combination(a.map(|a| a.0[0]), b.map(|b| b.0[0]));
        total
    }

    pub fn norm([x, y, z]: [Self; 3]) -> Self { (x * x + y * y + z * z).sqrt() }

    /// A unit vector across another one.
    pub fn orthogonal(u @ [x, y, z]: [Self; 3]) -> [Self; 3] {
        let threshold = 0.6 * Self::norm(u).0[0];
        let inverse = |a: Self, b: Self| Self::ONE / (a * a + b * b).sqrt();
        if x.0[0].abs() <= threshold { let i = inverse(y, z); [Self::ZERO, i * z, -(i * y)] }
        else if y.0[0].abs() <= threshold { let i = inverse(x, z); [-(i * z), Self::ZERO, i * x] }
        else { let i = inverse(x, y); [i * y, -(i * x), Self::ZERO] }
    }
}

impl Add for Taylor { type Output = Self; fn add(self, b: Self) -> Self { Self(std::array::from_fn(|i| self.0[i] + b.0[i])) } }
impl Neg for Taylor { type Output = Self; fn neg(self) -> Self { Self(self.0.map(|v| -v)) } }
impl Mul<f64> for Taylor { type Output = Self; fn mul(self, k: f64) -> Self { Self(self.0.map(|v| v * k)) } }
impl Mul for Taylor {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let ([v, d, dd], [w, e, ee]) = (self.0, b.0);
        // never -0
        Self([v * w + 0.0, v * e + d * w + 0.0, v * ee + 2.0 * d * e + dd * w + 0.0])
    }
}
impl Div for Taylor {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let ([v, d, dd], [w, e, ee]) = (self.0, b.0);
        let ratio = v / w;
        let first = (d - ratio * e) / w;
        Self([ratio, first, (dd - ratio * ee - 2.0 * (first * e)) / w])
    }
}
