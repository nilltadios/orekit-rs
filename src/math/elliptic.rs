//! Jacobi's elliptic functions and the complete integral of the first kind, with the rounding of Hipparchus.
use super::fast::{exp, sin_cos, sinh_cosh};
use super::vector::linear_combination;
use std::f64::consts::{FRAC_PI_2, PI};

/// Complete elliptic integral of the first kind K(m).
pub fn complete(m: f64) -> f64 { if m < 1.0e-8 { (1.0 + 0.25 * m) * FRAC_PI_2 } else { carlson(0.0, 1.0 - m, 1.0) } }

fn nome(m: f64) -> f64 {
    if m < 1.0e-16 {
        let q = m * 0.0625;
        return q * (1.0 + 8.0 * q);
    }
    exp(-PI * carlson(0.0, m, 1.0) / complete(m))
}

/// Carlson's integral R_F.
fn carlson(x: f64, y: f64, z: f64) -> f64 {
    if x == 0.0 { return between(y, z); }
    if y == 0.0 { return between(x, z); }
    if z == 0.0 { return between(x, y); }
    let start = [x, y, z];
    let first = (x + y + z) / 3.0;
    let widest = start.iter().fold(0.0, |most, v| super::fast::max(most, (first - v).abs()));
    let accuracy = widest / (f64::EPSILON * 3.0).sqrt().sqrt().sqrt();
    let (mut v, mut mean, mut scale) = (start, first, 1.0);
    for i in 0..16 {
        if i > 0 && accuracy < scale * f64::abs(mean) { break; }
        let [a, b, c] = v.map(f64::sqrt);
        let next = |v: f64| linear_combination([0.25; 4], [v, a * b, a * c, b * c]);
        (v, mean) = (v.map(next), next(mean));
        scale *= 4.0;
    }
    let inv = 1.0 / (mean * scale);
    let (x, y) = ((first - start[0]) * inv, (first - start[1]) * inv);
    let z = -(x + y);
    let e2 = x * y - z * z;
    let e3 = x * y * z;
    let e22 = e2 * e2;
    let sum = e22 * e2 * -5775.0 + e3 * e3 * 6930.0 + e2 * e3 * -16380.0 + e22 * 10010.0 + e3 * 17160.0 + e2 * -24024.0 + 240240.0;
    sum / 240240.0 / mean.sqrt()
}

/// The same if the third number is zero, by the arithmetic-geometric mean.
fn between(x: f64, y: f64) -> f64 {
    let (mut a, mut g) = (x.sqrt(), y.sqrt());
    for _ in 1..32 {
        (a, g) = ((a + g) * 0.5, (a * g).sqrt());
        if (a - g).abs() <= 4.0 * (a.abs().next_up() - a.abs()) { break; }
    }
    PI / (a + g)
}

/// The functions sn, cn and dn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Values { pub sn: f64, pub cn: f64, pub dn: f64 }

#[derive(Clone, Copy, Debug)]
enum Method {
    NearZero,
    NearOne,
    /// By theta functions of this nome, given their values at zero.
    Theta { q: f64, root: f64, zero: [f64; 4], scale: f64 },
}

#[derive(Clone, Copy, Debug)]
enum Range { Inside, Above, Below }

/// Jacobi's functions for one parameter m, the square of the modulus.
#[derive(Clone, Copy, Debug)]
pub struct Elliptic {
    pub m: f64,
    range: Range,
    /// The parameter between 0 and 1 that is used instead, and scales of the argument and of sn.
    inner: f64, scales: [f64; 2],
    method: Method,
}

impl Elliptic {
    pub fn new(m: f64) -> Self {
        let (range, inner, scale) = if m < 0.0 { (Range::Below, -m / (1.0 - m), (1.0 - m).sqrt()) } else if m > 1.0 { (Range::Above, 1.0 / m, m.sqrt()) } else { (Range::Inside, m, 1.0) };
        let method = if inner < 1.0e-9 { Method::NearZero } else if inner > 0.999999999 { Method::NearOne } else {
            let q = nome(inner);
            let root = q.sqrt().sqrt();
            Method::Theta { q, root, zero: thetas(q, root, 0.0), scale: FRAC_PI_2 / complete(inner) }
        };
        Self { m, range, inner, scales: [scale, 1.0 / scale], method }
    }

    pub fn values(&self, u: f64) -> Values {
        match self.range {
            Range::Inside => self.within(u),
            Range::Above => {
                let v = self.within(u * self.scales[0]);
                Values { sn: self.scales[1] * v.sn, cn: v.dn, dn: v.cn }
            }
            Range::Below => {
                let v = self.within(u * self.scales[0]);
                let nd = 1.0 / v.dn;
                Values { sn: self.scales[1] * (nd * v.sn), cn: nd * v.cn, dn: nd }
            }
        }
    }

    fn within(&self, u: f64) -> Values {
        match &self.method {
            Method::NearZero => {
                let (s, c) = sin_cos(u);
                let f = 0.25 * self.inner * (u - s * c);
                Values { sn: s - f * c, cn: c + f * s, dn: 1.0 - 0.5 * self.inner * s * s }
            }
            Method::NearOne => {
                let (sinh, cosh) = sinh_cosh(u);
                let sech = 1.0 / cosh;
                let tanh = sinh * sech;
                let f = 0.25 * (1.0 - self.inner) * (sinh * cosh - u) * sech;
                Values { sn: tanh + f * sech, cn: sech - f * tanh, dn: sech + f * tanh }
            }
            Method::Theta { q, root, zero: [_, z2, z3, z4], scale } => {
                let [t1, t2, t3, t4] = thetas(*q, *root, u * scale);
                Values { sn: z3 * t1 / (z2 * t4), cn: z4 * t2 / (z2 * t4), dn: z4 * t3 / (z3 * t4) }
            }
        }
    }

    /// Inverse of sn.
    pub fn arcsn(&self, x: f64) -> f64 {
        let x2 = x * x;
        x * carlson(1.0, 1.0 + -1.0 * x2, 1.0 + -self.m * x2)
    }

    /// Inverse of cn.
    pub fn arccn(&self, x: f64) -> f64 {
        let x2 = x * x;
        let w = (1.0 - x2) / 1.0;
        let u = w.sqrt() * carlson(x2, 1.0, 1.0 + -self.m * w);
        if x < 0.0 { 2.0 * complete(self.m) - u } else { u }
    }
}

/// The four theta functions, for a nome and its fourth root.
fn thetas(q: f64, root: f64, z: f64) -> [f64; 4] {
    let first = sin_cos(z);
    let add = |a: (f64, f64)| (linear_combination([a.0, a.1], [first.1, first.0]), linear_combination([a.1, -a.0], [first.1, first.0]));
    let (mut sign, mut even, mut twice, mut odd) = (1.0, 1.0, 1.0, 1.0);
    let mut turned = first;
    let [mut t1, mut t2, mut t3, mut t4] = [first.0, first.1, 0.0, 0.0];
    for _ in 1..100 {
        sign = -sign;
        even = even * twice * q;
        twice *= q * q;
        odd *= twice;
        turned = add(turned);
        t3 += turned.1 * even;
        t4 += turned.1 * (sign * even);
        turned = add(turned);
        t1 += turned.0 * (sign * odd);
        t2 += turned.1 * odd;
        if odd.abs() <= 0.5 * f64::EPSILON { break; }
    }
    [t1 * (2.0 * root), t2 * (2.0 * root), 2.0 * t3 + 1.0, 2.0 * t4 + 1.0]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn functions_belong_together() {
        for m in [-3.0, -0.2, 0.0, 1e-10, 0.3, 0.9, 0.9999999999, 1.4, 20.0] {
            let e = Elliptic::new(m);
            for u in [-2.3, 0.0, 0.4, 1.1] {
                let Values { sn, cn, dn } = e.values(u);
                assert!((sn * sn + cn * cn - 1.0).abs() < 1e-8 && (dn * dn + m * sn * sn - 1.0).abs() < 1e-7, "{m} {u}");
                // the derivative of sn is cn dn
                let [before, after] = [u - 1e-5, u + 1e-5].map(|u| e.values(u).sn);
                assert!(((after - before) / 2e-5 - cn * dn).abs() < 1e-7, "{m} {u}");
            }
        }
        let e = Elliptic::new(0.3);
        assert!((e.arcsn(e.values(0.7).sn) - 0.7).abs() < 1e-14 && (e.arccn(e.values(2.1).cn) - 2.1).abs() < 1e-14);
        assert!((complete(0.5) - 1.854_074_677_301_371_9).abs() < 1e-15);
    }
}
