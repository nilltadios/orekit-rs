//! Partial derivatives of numbers that have derivatives themselves.
use super::fast;
use super::gradient::{Real, Triple};
use super::scalar::{is_negative, sum, weighted, Scalar};
use super::vector::Vector3;
use crate::frames::dual::Timed;
use crate::lof::Number;
use std::array::from_fn;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A number and its derivatives by `N` more variables, as `FieldGradient`, which rounds in another way than [`super::gradient::Gradient`]: its products are not compensated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldGradient<T, const N: usize> { pub v: T, pub d: [T; N] }

impl<T: Scalar, const N: usize> FieldGradient<T, N> {
    pub const fn fixed(v: T) -> Self { Self { v, d: [T::ZERO; N] } }
    pub fn variable(i: usize, v: T) -> Self { Self { v, d: from_fn(|k| if k == i { T::ONE } else { T::ZERO }) } }
    /// A function of this number, given its value and derivative here.
    fn compose(self, v: T, slope: T) -> Self { Self { v, d: self.d.map(|d| slope * d) } }
    /// The same where Hipparchus has the factors the other way round, which can count for second derivatives inside.
    fn composed(self, v: T, slope: T) -> Self { Self { v, d: self.d.map(|d| d * slope) } }
    fn each(self, f: impl Fn(T) -> T) -> Self { Self { v: f(self.v), d: self.d.map(f) } }
}

impl<T: Scalar, const N: usize> From<f64> for FieldGradient<T, N> { fn from(v: f64) -> Self { Self::fixed(T::from(v)) } }
impl<T: Scalar, const N: usize> Neg for FieldGradient<T, N> { type Output = Self; fn neg(self) -> Self { self.each(|x| -x) } }
impl<T: Scalar, const N: usize> Add for FieldGradient<T, N> { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: from_fn(|i| self.d[i] + b.d[i]) } } }
impl<T: Scalar, const N: usize> Sub for FieldGradient<T, N> { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: from_fn(|i| self.d[i] - b.d[i]) } } }
impl<T: Scalar, const N: usize> Mul for FieldGradient<T, N> { type Output = Self; fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: from_fn(|i| self.d[i] * b.v + self.v * b.d[i]) } } }
impl<T: Scalar, const N: usize> Div for FieldGradient<T, N> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        let square = inverse * inverse;
        Self { v: self.v * inverse, d: from_fn(|i| (self.d[i] * b.v - self.v * b.d[i]) * square) }
    }
}
impl<T: Scalar, const N: usize> Add<f64> for FieldGradient<T, N> { type Output = Self; fn add(self, b: f64) -> Self { Self { v: self.v + b, ..self } } }
impl<T: Scalar, const N: usize> Sub<f64> for FieldGradient<T, N> { type Output = Self; fn sub(self, b: f64) -> Self { Self { v: self.v - b, ..self } } }
impl<T: Scalar, const N: usize> Mul<f64> for FieldGradient<T, N> { type Output = Self; fn mul(self, b: f64) -> Self { self.each(|x| x * b) } }
impl<T: Scalar, const N: usize> Div<f64> for FieldGradient<T, N> { type Output = Self; fn div(self, b: f64) -> Self { self.each(|x| x / b) } }

impl<T: Scalar, const N: usize> Number for FieldGradient<T, N> {
    const ZERO: Self = Self::fixed(T::ZERO);
    const ONE: Self = Self::fixed(T::ONE);
    fn value(self) -> f64 { self.v.value() }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self { v: T::combine([a.v, b.v], [x.v, y.v]), d: from_fn(|i| T::sum::<false>(&[(a.v, x.d[i]), (a.d[i], x.v), (b.v, y.d[i]), (b.d[i], y.v)])) }
    }
    fn square(self) -> Self { self.compose(self.v.square(), self.v * 2.0) }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); self.compose(s, (s + s).inverse()) }
    fn inverse(self) -> Self { let v = self.v.inverse(); self.compose(v, -v.square()) }
}

impl<T: Scalar, const N: usize> Timed for FieldGradient<T, N> {
    fn constant(v: f64) -> Self { v.into() }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self { self.compose(self.v.atan(), (self.v.square() + 1.0).inverse()) }
    fn atan2(self, x: Self) -> Self {
        let inverse = (self.v.square() + x.v.square()).inverse();
        let (across, along) = (x.v * inverse, -self.v * inverse);
        Self { v: self.v.atan2(x.v), d: from_fn(|i| across * self.d[i] + x.d[i] * along) }
    }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.v.sin_cos(); (self.composed(s, c), self.composed(c, -s)) }
    fn copysign(self, sign: f64) -> Self { if is_negative(self.value()) == is_negative(sign) { self } else { -self } }
    fn scalb(self, n: i32) -> Self { self.each(|x| x.scalb(n)) }
}

impl<T: Scalar, const N: usize> Real for FieldGradient<T, N> {
    const VARIES: bool = true;
    fn constant(v: f64) -> Self { v.into() }
    fn combine3([a, b, c]: [Self; 3], [x, y, z]: [Self; 3]) -> Self {
        Self {
            v: T::combine3([a.v, b.v, c.v], [x.v, y.v, z.v]),
            d: from_fn(|i| T::sum::<true>(&[(a.v, x.d[i]), (a.d[i], x.v), (b.v, y.d[i]), (b.d[i], y.v), (c.v, z.d[i]), (c.d[i], z.v)])),
        }
    }
    fn under(self, c: f64) -> Self { self.inverse() * c }
    fn asin(self) -> Self { self.compose(self.v.asin(), (-self.v.square() + 1.0).sqrt().inverse()) }
    fn acos(self) -> Self { self.compose(self.v.acos(), -(-self.v.square() + 1.0).sqrt().inverse()) }
    fn polar(self, x: Self) -> Self { self.atan2(x) }
    fn moved(Triple(u): Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        let Triple(v) = T::moved(Triple(u.map(|u| u.v)), position, &change);
        let d: [Triple<T>; N] = from_fn(|k| T::moved(Triple(u.map(|u| u.d[k])), &change, &change));
        Triple(from_fn(|i| Self { v: v[i], d: from_fn(|k| d[k].0[i]) }))
    }
}

impl<T: Scalar, const N: usize> Scalar for FieldGradient<T, N> {
    type Part = Self;
    const COUNT: usize = (1 + N) * T::COUNT;
    fn nth(&self, i: usize) -> f64 { let (k, i) = (i / T::COUNT, i % T::COUNT); if k == 0 { self.v.nth(i) } else { self.d[k - 1].nth(i) } }
    fn set_nth(&mut self, i: usize, v: f64) { let (k, i) = (i / T::COUNT, i % T::COUNT); if k == 0 { self.v.set_nth(i, v); } else { self.d[k - 1].set_nth(i, v); } }
    fn part(self) -> Self { self }
    fn whole(part: Self) -> Self { part }
    fn addendum(self) -> Self { Self { v: T::ZERO, ..self } }
    fn same(self, b: Self) -> bool { self.v.same(b.v) && self.d.iter().zip(b.d).all(|(a, b)| a.same(b)) }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.v.is_small(base.v, threshold) && self.d.iter().zip(base.d).all(|(a, b)| a.is_small(b, threshold)) }
    fn size(self) -> f64 { self.d.iter().fold(self.v.size(), |sum, d| sum + d.size()) }
    fn exp(self) -> Self { let e = self.v.exp(); self.compose(e, e) }
    fn log(self) -> Self { self.compose(self.v.log(), self.v.inverse()) }
    fn log1p(self) -> Self { self.compose(self.v.log1p(), (self.v + 1.0).inverse()) }
    fn log10(self) -> Self { self.compose(self.v.log10(), (self.v * fast::log(10.0)).inverse()) }
    fn sin(self) -> Self { let (s, c) = self.v.sin_cos(); self.compose(s, c) }
    fn cos(self) -> Self { let (s, c) = self.v.sin_cos(); self.compose(c, -s) }
    fn tan(self) -> Self { let t = self.v.tan(); self.compose(t, t * t + 1.0) }
    fn sinh(self) -> Self { let (s, c) = self.v.sinh_cosh(); self.compose(s, c) }
    fn cosh(self) -> Self { let (s, c) = self.v.sinh_cosh(); self.compose(c, s) }
    fn sinh_cosh(self) -> (Self, Self) { let (s, c) = self.v.sinh_cosh(); (self.composed(s, c), self.composed(c, s)) }
    fn tanh(self) -> Self { let t = self.v.tanh(); self.compose(t, -(t * t) + 1.0) }
    fn asinh(self) -> Self { self.compose(self.v.asinh(), (self.v.square() + 1.0).sqrt().inverse()) }
    fn cbrt(self) -> Self { let c = self.v.cbrt(); self.compose(c, (c.square() * 3.0).inverse()) }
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
        let v = T::from(base).power(self.v);
        self.compose(v, v * fast::log(base))
    }
    fn remainder(self, b: Self) -> Self {
        let v = self.v.remainder(b.v);
        let k = ((self.v - v) / b.v).rint();
        Self { v, d: from_fn(|i| self.d[i] - k * b.d[i]) }
    }
    fn remainder_of(self, b: f64) -> Self { Self { v: self.v.remainder_of(b), ..self } }
    fn to_degrees(self) -> Self { self.each(T::to_degrees) }
    fn to_radians(self) -> Self { self.each(T::to_radians) }
    fn sum<const ARRAYS: bool>(pairs: &[(Self, Self)]) -> Self {
        Self {
            v: sum::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0.v, pairs[i].1.v)),
            d: from_fn(|k| sum::<T, ARRAYS>(2 * pairs.len(), |i| { let (a, b) = &pairs[i / 2]; if i % 2 == 0 { (a.v, b.d[k]) } else { (a.d[k], b.v) } })),
        }
    }
    fn weighted<const ARRAYS: bool>(pairs: &[(f64, Self)]) -> Self {
        Self { v: weighted::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.v)), d: from_fn(|k| weighted::<T, ARRAYS>(pairs.len(), |i| (pairs[i].0, pairs[i].1.d[k]))) }
    }
}

/// Solves `columns` times x = `y` by reflections, as `FieldQRDecomposition`. `None` if a column depends on the others so far that its number on the diagonal is not above `threshold`.
pub(crate) fn solve<T: Scalar, const N: usize>(mut columns: [[T; N]; N], mut y: [T; N], threshold: f64) -> Option<[T; N]> {
    let mut diagonal = [T::ZERO; N];
    for k in 0..N {
        let length = columns[k][k..].iter().fold(T::ZERO, |sum, x| sum + x.square()).sqrt();
        let a = if columns[k][k].value() > 0.0 { -length } else { length };
        diagonal[k] = a;
        if a.is_zero() { continue; }
        columns[k][k] = columns[k][k] - a;
        let (done, rest) = columns.split_at_mut(k + 1);
        let mirror = &done[k];
        for column in rest {
            let share = (k..N).fold(T::ZERO, |sum, i| sum - column[i] * mirror[i]) / (a * mirror[k]);
            for i in k..N { column[i] = column[i] - share * mirror[i]; }
        }
    }
    if diagonal.iter().any(|d| d.value().abs() <= threshold) { return None; }
    for (k, mirror) in columns.iter().enumerate() {
        let share = (k..N).fold(T::ZERO, |sum, i| sum + y[i] * mirror[i]) / (diagonal[k] * mirror[k]);
        for i in k..N { y[i] = y[i] + share * mirror[i]; }
    }
    for k in (0..N).rev() {
        y[k] = y[k] / diagonal[k];
        for i in 0..k { y[i] = y[i] - y[k] * columns[k][i]; }
    }
    Some(y)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Columns whose reflections are exactly as large as the limit do not count as independent.
    #[test]
    fn systems_of_equations() {
        let x = solve([[2.0, 1.0], [-1.0, 3.0]], [0.0, 7.0], 1e-10).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-15 && (x[1] - 2.0).abs() < 1e-15);
        assert!(solve([[2.0, 0.0], [0.0, 3.0]], [1.0, 1.0], 2.0).is_none() && solve([[2.0, 0.0], [0.0, 3.0]], [1.0, 1.0], 1.9).is_some());
    }

    #[test]
    fn small_with_all_derivatives() {
        let number = |v: f64, d: f64| FieldGradient::<f64, 2> { v, d: [0.0, d] };
        let one = FieldGradient::<f64, 2> { v: 1.0, d: [1.0; 2] };
        assert_eq!([number(1e-9, 1e-9), number(1e-9, 1e-3), number(1e-3, 1e-9)].map(|x| x.is_small(one, 1e-6)), [true, false, false]);
    }

    #[test]
    fn numbers_by_their_place_in_a_gradient() {
        let mut x = FieldGradient::<f64, 4> { v: 1.0, d: [2.0, 3.0, 4.0, 5.0] };
        assert_eq!([0, 1, 2].map(|i| x.nth(i)), [1.0, 2.0, 3.0]);
        x.set_nth(1, 7.0);
        assert_eq!((x.v, x.d), (1.0, [7.0, 3.0, 4.0, 5.0]));
    }
}
