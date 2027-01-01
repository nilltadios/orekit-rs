//! Numbers that carry their first three derivatives, with the rounding of Hipparchus' `DerivativeStructure`.
use super::fast::{acos, asin, sin_cos};
use super::vector::{linear_combination, Vector3};
use std::array::from_fn;
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Neg};

/// The value, then its derivatives.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Third(pub [f64; 4]);

impl Third {
    pub fn variable(x: f64) -> Self { Self([x, 1.0, 0.0, 0.0]) }
    pub fn plus(self, x: f64) -> Self { let mut s = self; s.0[0] += x; s }

    /// A function of this number, given its value and derivatives here.
    fn compose(self, f: [f64; 4]) -> Self {
        let [_, x, y, z] = self.0;
        // the zero in front turns a negative zero into a positive one
        Self([0.0 + f[0], 0.0 + f[1] * x, 0.0 + f[2] * x * x + f[1] * y, 0.0 + f[3] * x * x * x + 3.0 * f[2] * x * y + f[1] * z])
    }
    pub fn cos(self) -> Self { let (s, c) = sin_cos(self.0[0]); self.compose([c, -s, -c, s]) }
    /// The function whose first derivative is `sign / sqrt(1 - x^2)`.
    fn arc(self, value: f64, sign: f64) -> Self {
        let x = self.0[0];
        let square = x * x;
        let f = 1.0 / (1.0 - square);
        let c1 = f.sqrt();
        let c2 = c1 * f;
        let c3 = c2 * f;
        self.compose([value, c1 * sign, c2 * (sign * x), c3 * (2.0 * sign * square + sign)])
    }
    fn acos(self) -> Self { self.arc(acos(self.0[0]), -1.0) }
    fn asin(self) -> Self { self.arc(asin(self.0[0]), 1.0) }
    pub fn sqrt(self) -> Self {
        let [v, x, y, z] = self.0;
        let r = v.sqrt();
        let r1 = x / (r * 2.0);
        let r2 = (y - 2.0 * (r1 * r1)) / (r * 2.0);
        Self([r, r1, r2, (z - 3.0 * (r1 * r2) - 3.0 * (r2 * r1)) / (r * 2.0)])
    }
    pub fn copysign(self, sign: f64) -> Self { if self.0[0].is_sign_negative() == sign.is_sign_negative() { self } else { -self } }

    /// Sum of products with constants.
    fn combine<const N: usize>(a: [f64; N], b: [Self; N]) -> Self { Self(from_fn(|i| linear_combination(a, b.map(|b| b.0[i])))) }
    /// Coordinates of a sum of constant vectors times numbers.
    pub fn vector<const N: usize>(a: [Self; N], u: [Vector3; N]) -> [Self; 3] {
        [Self::combine(u.map(|u| u.x), a), Self::combine(u.map(|u| u.y), a), Self::combine(u.map(|u| u.z), a)]
    }
    fn norm([x, y, z]: [Self; 3]) -> Self { (x * x + y * y + z * z).sqrt() }

    /// The angle between two directions.
    pub fn angle(a: [Self; 3], b: Vector3) -> Self {
        let norms = Self::norm(a) * b.norm();
        let dot = Self::combine([b.x, b.y, b.z], a);
        let (value, limit) = (dot.0[0], norms.0[0] * 0.9999);
        if value < -limit || value > limit {
            let [x, y, z] = a;
            let cross = [Self::combine([b.z, -b.y], [y, z]), Self::combine([b.x, -b.z], [z, x]), Self::combine([b.y, -b.x], [x, y])];
            let angle = (Self::norm(cross) / norms).asin();
            return if value >= 0.0 { angle } else { -angle.plus(-PI) };
        }
        (dot / norms).acos()
    }
}

impl Add for Third { type Output = Self; fn add(self, b: Self) -> Self { Self(from_fn(|i| self.0[i] + b.0[i])) } }
impl Neg for Third { type Output = Self; fn neg(self) -> Self { Self(self.0.map(|x| -x)) } }
impl Mul<f64> for Third { type Output = Self; fn mul(self, b: f64) -> Self { Self(self.0.map(|x| x * b)) } }
impl Mul for Third {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let ([a, a1, a2, a3], [b, b1, b2, b3]) = (self.0, b.0);
        Self([0.0 + a * b, 0.0 + a * b1 + a1 * b, 0.0 + a * b2 + 2.0 * a1 * b1 + a2 * b, 0.0 + a * b3 + 3.0 * a1 * b2 + 3.0 * a2 * b1 + a3 * b])
    }
}
impl Div for Third {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let ([a, a1, a2, a3], [b, b1, b2, b3]) = (self.0, b.0);
        let r = a / b;
        let r1 = (a1 - r * b1) / b;
        let r2 = (a2 - r * b2 - 2.0 * (r1 * b1)) / b;
        Self([r, r1, r2, (a3 - r * b3 - 3.0 * (r1 * b2) - 3.0 * (r2 * b1)) / b])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivatives_are_those_of_the_functions() {
        let f = |x: Third| { let c = x.cos(); let y = (c * c + x * 0.5).sqrt(); Third::angle([y, c, x], Vector3::new(0.3, -0.2, 0.9)) / y };
        let (x, h) = (0.7, 1e-3);
        let at = |k: f64| f(Third::variable(x + k * h)).0;
        for i in 0..3 {
            let slope = (8.0 * (at(1.0)[i] - at(-1.0)[i]) - (at(2.0)[i] - at(-2.0)[i])) / (12.0 * h);
            assert!((slope - at(0.0)[i + 1]).abs() < 1e-8 * (1.0 + slope.abs()), "derivative {}", i + 1);
        }
    }

    #[test]
    fn the_angle_of_a_cosine_is_the_angle() {
        for (i, x) in Third::variable(0.7).cos().acos().0.into_iter().enumerate() { assert!((x - [0.7, 1.0, 0.0, 0.0][i]).abs() < 1e-14, "{i}: {x}"); }
    }
}
