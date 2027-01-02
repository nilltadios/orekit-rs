//! 3D vectors with Hipparchus' compensated dot and cross products.
use super::fast;
use std::ops::{Add, Neg, Sub};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C)]
pub struct Vector3 { pub x: f64, pub y: f64, pub z: f64 }

/// Product with the low-order part the reference uses: 26/27-bit splitting. An FMA would be more
/// exact, but the split form can round the lowest product, so the two are not interchangeable.
#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let ah = f64::from_bits(a.to_bits() & (!0u64 << 27));
    let bh = f64::from_bits(b.to_bits() & (!0u64 << 27));
    let (al, bl) = (a - ah, b - bh);
    let p = a * b;
    (p, al * bl - (((p - ah * bh) - al * bh) - ah * bl))
}

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let p = s - b;
    (s, (b - (s - p)) + (a - p))
}

/// Accurate sum of products a[0]*b[0] + a[1]*b[1] + ... for 2 terms or more.
#[inline(always)]
pub fn linear_combination<const N: usize>(a: [f64; N], b: [f64; N]) -> f64 {
    let (mut hi, mut low) = two_prod(a[0], b[0]);
    let mut errs = [0.0; N];
    for i in 1..N {
        let (p, l) = two_prod(a[i], b[i]);
        low += l;
        (hi, errs[i]) = two_sum(hi, p);
    }
    // the grouping decides the last bit: product errors first, then sum errors in order; beyond 4 terms the reference
    // sums the latter apart
    if N > 4 { low += errs[1..].iter().fold(0.0, |sum, e| sum + e); } else { for e in &errs[1..] { low += e; } }
    let r = hi + low;
    if r.is_nan() || r == 0.0 {
        let mut s = a[0] * b[0];
        for i in 1..N { s += a[i] * b[i]; }
        return s;
    }
    r
}

/// The same for any number of terms. With `ARRAYS` the errors of the sums are always added apart, as Hipparchus does for arrays, and otherwise only
/// beyond 4 terms.
#[inline(always)]
pub(crate) fn sum_of_products<const ARRAYS: bool>(n: usize, pair: impl Fn(usize) -> (f64, f64)) -> f64 {
    if n == 0 { return 0.0; }
    let (a, b) = pair(0);
    if n == 1 { return a * b; }
    let (mut hi, mut low) = two_prod(a, b);
    let (mut errs, mut sum) = ([0.0; 4], 0.0);
    for i in 1..n {
        let (a, b) = pair(i);
        let (p, l) = two_prod(a, b);
        low += l;
        let e;
        (hi, e) = two_sum(hi, p);
        sum += e;
        if let Some(slot) = errs.get_mut(i) { *slot = e; }
    }
    if ARRAYS || n > 4 { low += sum; } else { for e in &errs[1..n] { low += e; } }
    let r = hi + low;
    if r == 0.0 || r.is_nan() {
        let mut s = a * b;
        for i in 1..n { let (a, b) = pair(i); s += a * b; }
        return s;
    }
    r
}

impl Vector3 {
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);
    pub const PLUS_I: Self = Self::new(1.0, 0.0, 0.0);
    pub const PLUS_J: Self = Self::new(0.0, 1.0, 0.0);
    pub const PLUS_K: Self = Self::new(0.0, 0.0, 1.0);
    pub const MINUS_I: Self = Self::new(-1.0, 0.0, 0.0);

    #[inline(always)]
    pub const fn new(x: f64, y: f64, z: f64) -> Self { Self { x, y, z } }

    /// Unit vector from right ascension and declination.
    pub fn from_angles(alpha: f64, delta: f64) -> Self {
        let ((sa, ca), (sd, cd)) = (fast::sin_cos(alpha), fast::sin_cos(delta));
        Self::new(ca * cd, sa * cd, sd)
    }

    /// Accurate a1*u1 + a2*u2 (+ ...).
    #[inline(always)]
    pub fn combine<const N: usize>(a: [f64; N], u: [Self; N]) -> Self {
        Self::new(linear_combination(a, u.map(|v| v.x)),
                  linear_combination(a, u.map(|v| v.y)),
                  linear_combination(a, u.map(|v| v.z)))
    }

    #[inline(always)] pub fn scale(self, a: f64) -> Self { Self::new(a * self.x, a * self.y, a * self.z) }
    #[inline(always)] pub fn norm_sq(self) -> f64 { self.x * self.x + self.y * self.y + self.z * self.z }
    #[inline(always)] pub fn norm(self) -> f64 { self.norm_sq().sqrt() }
    #[inline] pub fn normalize(self) -> Self { self.scale(1.0 / self.norm()) }
    pub fn alpha(self) -> f64 { fast::atan2(self.y, self.x) }
    pub fn delta(self) -> f64 { fast::asin(self.z / self.norm()) }

    #[inline(always)]
    pub fn dot(self, v: Self) -> f64 { linear_combination([self.x, self.y, self.z], [v.x, v.y, v.z]) }

    #[inline(always)]
    pub fn cross(self, v: Self) -> Self {
        Self::new(linear_combination([self.y, -self.z], [v.z, v.y]),
                  linear_combination([self.z, -self.x], [v.x, v.z]),
                  linear_combination([self.x, -self.y], [v.y, v.x]))
    }

    pub fn distance(self, v: Self) -> f64 { (v - self).norm() }

    /// A unit vector orthogonal to this one.
    pub fn orthogonal(self) -> Self {
        let Self { x, y, z } = self;
        let threshold = 0.6 * self.norm();
        if x.abs() <= threshold {
            let inv = 1.0 / (y * y + z * z).sqrt();
            Self::new(0.0, inv * z, -inv * y)
        } else if y.abs() <= threshold {
            let inv = 1.0 / (x * x + z * z).sqrt();
            Self::new(-inv * z, 0.0, inv * x)
        } else {
            let inv = 1.0 / (x * x + y * y).sqrt();
            Self::new(inv * y, -inv * x, 0.0)
        }
    }

    /// Angular separation, accurate for nearly parallel vectors too.
    pub fn angle(self, v: Self) -> f64 {
        let n = self.norm() * v.norm();
        let dot = self.dot(v);
        if dot.abs() > n * 0.9999 {
            let a = fast::asin(self.cross(v).norm() / n);
            return if dot >= 0.0 { a } else { std::f64::consts::PI - a };
        }
        fast::acos(dot / n)
    }
}

impl Add for Vector3 {
    type Output = Self;
    #[inline(always)] fn add(self, v: Self) -> Self { Self::new(self.x + v.x, self.y + v.y, self.z + v.z) }
}
impl Sub for Vector3 {
    type Output = Self;
    #[inline(always)] fn sub(self, v: Self) -> Self { Self::new(self.x - v.x, self.y - v.y, self.z - v.z) }
}
impl Neg for Vector3 {
    type Output = Self;
    #[inline(always)] fn neg(self) -> Self { Self::new(-self.x, -self.y, -self.z) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sums of products of arrays and of three or four pairs, which Hipparchus rounds in two ways: `tools/unit-values.sh`.
    #[test]
    fn sums_for_arrays_and_for_numbers() {
        let some = |k: i64| (k.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407) >> 11) as f64 * 2f64.powi((k % 7) as i32 - 52);
        let hash = |values: [f64; 1000]| values.iter().fold(0u64, |h, v| h.wrapping_mul(6364136223846793005).wrapping_add(v.to_bits()));
        let sums = [3, 4].map(|n| {
            // the last product almost cancels the others
            let given = |k: usize, i: usize| (some((8 * k + 2 * i + 1) as i64), some((8 * k + 2 * i + 2) as i64));
            let pair = |k: usize, i: usize| {
                let of = |i| { let (x, y) = given(k, i); x * y };
                let y = given(k, i).1;
                if i + 1 == n { (-(of(0) + of(1) + if n == 4 { of(2) } else { 0.0 }) / y, y) } else { given(k, i) }
            };
            [hash(std::array::from_fn(|k| sum_of_products::<true>(n, |i| pair(k, i)))), hash(std::array::from_fn(|k| sum_of_products::<false>(n, |i| pair(k, i))))]
        });
        assert_eq!(sums, [[0xfe0b401424644354; 2], [0x7708491e852692b3, 0x00639985a43cbfbc]]);
    }
}
