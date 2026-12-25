//! Numbers that carry a fixed number of partial derivatives, with the rounding of Hipparchus' `Gradient`, and code that
//! works on them as well as on plain numbers.
use super::fast;
use super::quaternion::{apply, turned};
use super::scalar::is_negative;
use super::vector::{linear_combination, Vector3};
use crate::frames::{dual::Timed, Spin};
use crate::lof::Number;
use std::array::from_fn;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A value and its derivatives with respect to `N` variables.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gradient<const N: usize> { pub v: f64, pub d: [f64; N] }

impl<const N: usize> Gradient<N> {
    /// A number that does not depend on the variables.
    pub const fn constant(v: f64) -> Self { Self { v, d: [0.0; N] } }
    /// Variable number `i`.
    pub fn variable(i: usize, v: f64) -> Self { Self { v, d: from_fn(|k| if k == i { 1.0 } else { 0.0 }) } }
    /// Function of this number, given its value and derivative here.
    #[inline(always)]
    pub(crate) fn compose(self, value: f64, slope: f64) -> Self { Self { v: value, d: self.d.map(|d| slope * d) } }
}

impl<const N: usize> Add for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: from_fn(|i| self.d[i] + b.d[i]) } }
}
impl<const N: usize> Sub for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: from_fn(|i| self.d[i] - b.d[i]) } }
}
impl<const N: usize> Neg for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn neg(self) -> Self { Self { v: -self.v, d: self.d.map(|d| -d) } }
}
impl<const N: usize> Mul for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: from_fn(|i| self.d[i] * b.v + self.v * b.d[i]) } }
}
impl<const N: usize> Mul<f64> for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d.map(|d| d * b) } }
}
impl<const N: usize> Div for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn div(self, b: Self) -> Self {
        let inverse = 1.0 / b.v;
        let square = inverse * inverse;
        Self { v: self.v * inverse, d: from_fn(|i| (self.d[i] * b.v - self.v * b.d[i]) * square) }
    }
}
impl<const N: usize> Div<f64> for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn div(self, b: f64) -> Self { Self { v: self.v / b, d: self.d.map(|d| d / b) } }
}

impl<const N: usize> Add<f64> for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn add(self, b: f64) -> Self { Self { v: self.v + b, ..self } }
}
impl<const N: usize> Sub<f64> for Gradient<N> {
    type Output = Self;
    #[inline(always)] fn sub(self, b: f64) -> Self { Self { v: self.v - b, ..self } }
}

impl<const N: usize> Number for Gradient<N> {
    const ZERO: Self = Self { v: 0.0, d: [0.0; N] };
    const ONE: Self = Self { v: 1.0, d: [0.0; N] };
    #[inline(always)] fn value(self) -> f64 { self.v }
    #[inline(always)]
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self { v: linear_combination([a.v, b.v], [x.v, y.v]), d: from_fn(|i| linear_combination([a.v, a.d[i], b.v, b.d[i]], [x.d[i], x.v, y.d[i], y.v])) }
    }
    #[inline(always)] fn square(self) -> Self { self.compose(self.v * self.v, 2.0 * self.v) }
    #[inline(always)] fn sqrt(self) -> Self { let s = self.v.sqrt(); self.compose(s, 1.0 / (2.0 * s)) }
    #[inline(always)] fn inverse(self) -> Self { let v = 1.0 / self.v; self.compose(v, -v * v) }
}

impl<const N: usize> Timed for Gradient<N> {
    fn constant(v: f64) -> Self { Self::constant(v) }
    fn over(self, b: Self) -> Self { self / b }
    fn atan(self) -> Self { self.compose(fast::atan(self.v), 1.0 / (1.0 + self.v * self.v)) }
    fn atan2(self, x: Self) -> Self {
        let inverse = 1.0 / (self.v * self.v + x.v * x.v);
        Self { v: fast::atan2(self.v, x.v), d: from_fn(|i| (x.v * self.d[i] - x.d[i] * self.v) * inverse) }
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = fast::sin_cos(self.v);
        (self.compose(s, c), self.compose(c, -s))
    }
    fn copysign(self, sign: f64) -> Self { if is_negative(self.v) == is_negative(sign) { self } else { -self } }
    fn scalb(self, n: i32) -> Self { Self { v: fast::scalb(self.v, n), d: self.d.map(|d| fast::scalb(d, n)) } }
}

impl<const N: usize> Gradient<N> {
    pub(crate) fn exp(self) -> Self { let e = fast::exp(self.v); self.compose(e, e) }
    pub(crate) fn log(self) -> Self { self.compose(fast::log(self.v), 1.0 / self.v) }
    pub(crate) fn log10(self) -> Self { self.compose(fast::log10(self.v), 1.0 / (self.v * fast::log(10.0))) }
    pub(crate) fn sin(self) -> Self { Timed::sin_cos(self).0 }
    pub(crate) fn cos(self) -> Self { Timed::sin_cos(self).1 }
    /// This number to a power that is constant.
    pub(crate) fn pow(self, p: f64) -> Self {
        if p == 0.0 { return Self::ONE; }
        let less = fast::pow(self.v, p - 1.0);
        self.compose(less * self.v, p * less)
    }
    /// This number to a power with derivatives, by its logarithm.
    pub(crate) fn power(self, p: Self) -> Self { (self.log() * p).exp() }
    pub(crate) fn to_degrees(self) -> Self { Self { v: fast::to_degrees(self.v), d: self.d.map(fast::to_degrees) } }
    pub(crate) fn to_radians(self) -> Self { Self { v: fast::to_radians(self.v), d: self.d.map(fast::to_radians) } }
    pub(crate) fn tan(self) -> Self { let t = fast::tan(self.v); self.compose(t, 1.0 + t * t) }
    pub(crate) fn powi(self, n: i64) -> Self {
        if n == 0 { return Self::ONE; }
        let p = fast::powi(self.v, n - 1);
        self.compose(p * self.v, n as f64 * p)
    }
    pub(crate) fn sinh(self) -> Self { self.compose(fast::sinh(self.v), fast::cosh(self.v)) }
    pub(crate) fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = fast::sinh_cosh(self.v);
        (self.compose(s, c), self.compose(c, s))
    }
    pub(crate) fn asinh(self) -> Self { self.compose(fast::asinh(self.v), 1.0 / (self.v * self.v + 1.0).sqrt()) }
    /// Whether the value and all derivatives are small compared with those of another number.
    pub(crate) fn is_small(self, base: Self, threshold: f64) -> bool {
        let small = |x: f64, y: f64| x.abs() <= (y * threshold).abs();
        small(self.v, base.v) && self.d.iter().zip(base.d).all(|(&x, y)| small(x, y))
    }
    /// Sum of the sizes of the value and the derivatives.
    pub(crate) fn size(self) -> f64 { self.d.iter().fold(self.v.abs(), |sum, d| sum + d.abs()) }
}

/// Numbers with the functions that forces need.
pub(crate) trait Real: Number + Div<Output = Self> + Div<f64, Output = Self> {
    /// Whether it has derivatives.
    const VARIES: bool;
    fn constant(v: f64) -> Self;
    /// a[0] * b[0] + a[1] * b[1] + a[2] * b[2], compensated.
    fn combine3(a: [Self; 3], b: [Self; 3]) -> Self;
    /// c / self
    fn under(self, c: f64) -> Self;
    fn asin(self) -> Self;
    fn acos(self) -> Self;
    /// Angle of the point with this height and the distance `x`.
    fn polar(self, x: Self) -> Self;
    /// A vector after a motion, which is given for positions and for their changes.
    fn moved(u: Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self>;
    fn abs(self) -> Self { if is_negative(self.value()) { -self } else { self } }
    fn copysign(self, sign: Self) -> Self { if is_negative(self.value()) == is_negative(sign.value()) { self } else { -self } }
    /// The larger of this and a constant, and the smaller.
    fn at_least(self, c: f64) -> Self { if self.value() <= c { Self::constant(c) } else { self } }
    fn at_most(self, c: f64) -> Self { if self.value() > c { Self::constant(c) } else { self } }
}

impl Real for f64 {
    const VARIES: bool = false;
    #[inline(always)] fn constant(v: f64) -> Self { v }
    #[inline(always)] fn combine3(a: [Self; 3], b: [Self; 3]) -> Self { linear_combination(a, b) }
    #[inline(always)] fn under(self, c: f64) -> Self { c / self }
    fn asin(self) -> Self { fast::asin(self) }
    fn acos(self) -> Self { fast::acos(self) }
    fn polar(self, x: Self) -> Self { fast::atan2(self, x) }
    #[inline(always)] fn moved(Triple([x, y, z]): Triple<Self>, position: impl Fn(Vector3) -> Vector3, _: impl Fn(Vector3) -> Vector3) -> Triple<Self> { position(Vector3::new(x, y, z)).into() }
}

impl<const N: usize> Real for Gradient<N> {
    const VARIES: bool = true;
    #[inline(always)] fn constant(v: f64) -> Self { Self { v, d: [0.0; N] } }
    #[inline(always)]
    fn combine3([a, b, c]: [Self; 3], [x, y, z]: [Self; 3]) -> Self {
        Self { v: linear_combination([a.v, b.v, c.v], [x.v, y.v, z.v]),
            d: from_fn(|i| linear_combination([a.v, a.d[i], b.v, b.d[i], c.v, c.d[i]], [x.d[i], x.v, y.d[i], y.v, z.d[i], z.v])) }
    }
    #[inline(always)] fn under(self, c: f64) -> Self { self.inverse() * c }
    fn asin(self) -> Self { self.compose(fast::asin(self.v), 1.0 / (1.0 - self.v * self.v).sqrt()) }
    fn acos(self) -> Self { self.compose(fast::acos(self.v), -1.0 / (1.0 - self.v * self.v).sqrt()) }
    fn polar(self, x: Self) -> Self { self.atan2(x) }
    fn moved(Triple([x, y, z]): Triple<Self>, position: impl Fn(Vector3) -> Vector3, change: impl Fn(Vector3) -> Vector3) -> Triple<Self> {
        let value = position(Vector3::new(x.v, y.v, z.v));
        let d: [Vector3; N] = from_fn(|i| change(Vector3::new(x.d[i], y.d[i], z.d[i])));
        Triple([Self { v: value.x, d: d.map(|d| d.x) }, Self { v: value.y, d: d.map(|d| d.y) }, Self { v: value.z, d: d.map(|d| d.z) }])
    }
}

impl Triple<Gradient<4>> {
    /// A vector that depends on a position, by its changes along three axes, and on time.
    pub fn moving(v: Vector3, axes: [Vector3; 3], rate: Vector3) -> Self {
        let part = |of: fn(Vector3) -> f64| Gradient { v: of(v), d: [of(axes[0]), of(axes[1]), of(axes[2]), of(rate)] };
        Self([part(|v| v.x), part(|v| v.y), part(|v| v.z)])
    }

    /// Such a position in a frame that turns as `spin`, rounded as Orekit's derivative of a turned frame by time.
    pub fn seen_in(self, spin: &Spin) -> Self {
        let q = spin.rotation;
        let time = Gradient { v: 0.0, d: [0.0, 0.0, 0.0, 1.0] };
        Self(apply(turned([q.q0, q.q1, q.q2, q.q3].map(<Gradient<4> as Timed>::constant), Self::from(spin.rate).0, time), self.0))
    }
}

/// Vector of numbers of one kind; see also [`super::field_vector`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Triple<T>(pub [T; 3]);

impl<T: Real> From<Vector3> for Triple<T> { #[inline(always)] fn from(v: Vector3) -> Self { Self([v.x, v.y, v.z].map(T::constant)) } }

impl From<Triple<f64>> for Vector3 { #[inline(always)] fn from(v: Triple<f64>) -> Self { let [x, y, z] = v.0; Self::new(x, y, z) } }

impl<const N: usize> Triple<Gradient<N>> {
    /// a[0] u[0] + a[1] u[1] + ... with weights that are constant, compensated.
    pub fn weighted<const M: usize>(a: [f64; M], u: [Self; M]) -> Self {
        Self(from_fn(|i| Gradient { v: linear_combination(a, u.map(|u| u.0[i].v)), d: from_fn(|k| linear_combination(a, u.map(|u| u.0[i].d[k]))) }))
    }
    /// Three variables, the first with number `first`.
    #[inline(always)]
    pub fn variables(first: usize, v: Vector3) -> Self {
        Self([Gradient::variable(first, v.x), Gradient::variable(first + 1, v.y), Gradient::variable(first + 2, v.z)])
    }
}

#[expect(private_bounds)]
impl<T: Real> Triple<T> {
    #[inline(always)] pub fn scale(self, a: T) -> Self { Self(self.0.map(|c| c * a)) }
    #[inline(always)] pub fn norm_sq(self) -> T { let [x, y, z] = self.0; x.square() + y.square() + z.square() }
    #[inline(always)] pub fn norm(self) -> T { self.norm_sq().sqrt() }
    #[inline(always)] pub fn normalize(self) -> Self { self.scale(self.norm().inverse()) }
    #[inline(always)] pub fn dot(self, b: Self) -> T { T::combine3(self.0, b.0) }
    #[inline(always)] pub fn cross(self, b: Self) -> Self {
        let ([ax, ay, az], [bx, by, bz]) = (self.0, b.0);
        Self([T::combine([ay, -az], [bz, by]), T::combine([az, -ax], [bx, bz]), T::combine([ax, -ay], [by, bx])])
    }
    /// a u + b v, compensated.
    #[inline(always)] pub fn combine(a: [T; 2], [u, v]: [Self; 2]) -> Self { Self(from_fn(|i| T::combine(a, [u.0[i], v.0[i]]))) }
    /// a u + b v + c w, compensated.
    pub fn combine3(a: [T; 3], [u, v, w]: [Self; 3]) -> Self { Self(from_fn(|i| T::combine3(a, [u.0[i], v.0[i], w.0[i]]))) }
    pub fn distance(self, b: Self) -> T { (b - self).norm() }

    /// See [`Vector3::orthogonal`].
    pub fn orthogonal(self) -> Self {
        let [x, y, z] = self.0;
        let threshold = 0.6 * self.norm().value();
        if x.value().abs() <= threshold {
            let inverse = (y.square() + z.square()).sqrt().inverse();
            Self([T::ZERO, inverse * z, -(inverse * y)])
        } else if y.value().abs() <= threshold {
            let inverse = (x.square() + z.square()).sqrt().inverse();
            Self([-(inverse * z), T::ZERO, inverse * x])
        } else {
            let inverse = (x.square() + y.square()).sqrt().inverse();
            Self([inverse * y, -(inverse * x), T::ZERO])
        }
    }

    /// See [`Vector3::angle`].
    pub fn angle(self, b: Self) -> T {
        let n = self.norm() * b.norm();
        let dot = self.dot(b);
        if dot.value().abs() > n.value() * 0.9999 {
            let a = (self.cross(b).norm() / n).asin();
            return if dot.value() >= 0.0 { a } else { -(a - T::constant(std::f64::consts::PI)) };
        }
        (dot / n).acos()
    }

    /// Applies the rotation with quaternion `q`.
    pub fn rotate(self, [m0, q1, q2, q3]: [T; 4]) -> Self {
        let [x, y, z] = self.0;
        let s = q1 * x + q2 * y + q3 * z;
        Self([(m0 * (x * m0 - (q2 * z - q3 * y)) + s * q1) * 2.0 - x,
              (m0 * (y * m0 - (q3 * x - q1 * z)) + s * q2) * 2.0 - y,
              (m0 * (z * m0 - (q1 * y - q2 * x)) + s * q3) * 2.0 - z])
    }

    /// Applies its inverse.
    pub fn rotate_back(self, [q0, q1, q2, q3]: [T; 4]) -> Self { self.rotate([-q0, q1, q2, q3]) }
}

impl<T: Real> Add for Triple<T> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self(from_fn(|i| self.0[i] + b.0[i])) } }
impl<T: Real> Neg for Triple<T> { type Output = Self; fn neg(self) -> Self { Self(self.0.map(|c| -c)) } }
impl<T: Real> Sub for Triple<T> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self(from_fn(|i| self.0[i] - b.0[i])) } }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivatives_match_differences() {
        let f = |x: Gradient<2>, y: Gradient<2>| {
            let (u, v) = (Triple([x, y, x * y]), Triple([y, x.square(), Real::constant(0.3)]));
            u.cross(v).normalize().dot(u.orthogonal()) + u.angle(v) * (x / y).asin() + (y * 0.1).acos().sqrt() + x.under(2.0)
        };
        let at = |x: f64, y: f64| f(Gradient::variable(0, x), Gradient::variable(1, y));
        let (x, y, h) = (0.7, 1.9, 1e-6);
        let g = at(x, y);
        for (d, (a, b)) in g.d.iter().zip([(at(x + h, y), at(x - h, y)), (at(x, y + h), at(x, y - h))]) {
            assert!((d - (a.v - b.v) / (2.0 * h)).abs() < 1e-8);
        }
    }
}
