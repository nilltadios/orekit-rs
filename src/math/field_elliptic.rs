//! Jacobi's elliptic functions for numbers with derivatives, by their argument and by their parameter, with the rounding of Hipparchus. See [`super::elliptic`] for plain ones,
//! which have other last bits.
use super::scalar::Scalar;
use std::f64::consts::PI;

const EPSILON: f64 = f64::EPSILON;

fn pi<T: Scalar>() -> T { T::from(PI) }

/// Complete elliptic integral of the first kind K(m).
pub fn complete<T: Scalar>(m: T) -> T {
    if m.value().abs() < 1.0e7 * EPSILON { (T::ONE + m * 0.25) * (pi::<T>() * 0.5) } else { carlson(T::ZERO, T::ONE - m, T::ONE) }
}

fn nome<T: Scalar>(m: T) -> T {
    if m.value().abs() < 100.0 * EPSILON {
        let q = m * 0.0625;
        return q * (q * 8.0 + 1.0);
    }
    (carlson(T::ZERO, m, T::ONE) / complete(m) * -pi::<T>()).exp()
}

/// Carlson's integral R_F.
fn carlson<T: Scalar>(x: T, y: T, z: T) -> T {
    if x.is_zero() { return between(y, z); }
    if y.is_zero() { return between(x, z); }
    if z.is_zero() { return between(x, y); }
    let start = [x, y, z];
    let first = (x + y + z) / 3.0;
    let widest = start.iter().fold(0.0, |most, v| super::fast::max(most, (first - *v).value().abs()));
    // the width is divided in the numbers with derivatives, some of which multiply by the inverse
    let accuracy = (T::from(widest) / (T::from(EPSILON) * 3.0).sqrt().sqrt().sqrt()).value();
    let (mut v, mut mean, mut scale) = (start, first, 1.0);
    for i in 0..16 {
        if i > 0 && accuracy < scale * mean.value().abs() { break; }
        let [a, b, c] = v.map(T::sqrt);
        let next = |v: T| T::weighted::<false>(&[(0.25, v), (0.25, a * b), (0.25, a * c), (0.25, b * c)]);
        (v, mean) = (v.map(next), next(mean));
        scale *= 4.0;
    }
    let inv = (mean * scale).inverse();
    let (x, y) = ((first - start[0]) * inv, (first - start[1]) * inv);
    let z = -(x + y);
    let e2 = x * y - z * z;
    let e3 = x * y * z;
    let e22 = e2 * e2;
    let sum = e22 * e2 * -5775.0 + e3 * e3 * 6930.0 + e2 * e3 * -16380.0 + e22 * 10010.0 + e3 * 17160.0 + e2 * -24024.0 + 240240.0;
    sum / 240240.0 / mean.sqrt()
}

/// The same if the third number is zero, by the arithmetic-geometric mean.
fn between<T: Scalar>(x: T, y: T) -> T {
    let (mut a, mut g) = (x.sqrt(), y.sqrt());
    for _ in 1..32 {
        (a, g) = ((a + g) * 0.5, (a * g).sqrt());
        if (a - g).value().abs() <= 4.0 * Scalar::ulp(a).value() { break; }
    }
    (a + g).inverse() * pi::<T>()
}

/// The functions sn, cn and dn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldValues<T> { pub sn: T, pub cn: T, pub dn: T }

#[derive(Clone, Copy, Debug)]
enum Method<T> { NearZero, NearOne, Theta { q: T, root: T, zero: [T; 4], scale: T } }

#[derive(Clone, Copy, Debug)]
enum Range { Inside, Above, Below }

/// Jacobi's functions for one parameter m, the square of the modulus.
#[derive(Clone, Copy, Debug)]
pub struct FieldElliptic<T> { pub m: T, range: Range, inner: T, scales: [T; 2], method: Method<T> }

impl<T: Scalar> FieldElliptic<T> {
    pub fn new(m: T) -> Self {
        let less = T::ONE - m;
        let (range, inner, scale) = if m.value() < 0.0 { (Range::Below, -m / less, less.sqrt()) } else if m.value() > 1.0 { (Range::Above, m.inverse(), m.sqrt()) } else { (Range::Inside, m, T::ONE) };
        let method = if inner.value() < 1.0e-9 { Method::NearZero } else if inner.value() > 0.999999999 { Method::NearOne } else {
            let q = nome(inner);
            let root = q.sqrt().sqrt();
            Method::Theta { q, root, zero: thetas(q, root, T::ZERO), scale: complete(inner).inverse() * (pi::<T>() * 0.5) }
        };
        Self { m, range, inner, scales: [scale, scale.inverse()], method }
    }

    pub fn values(&self, u: T) -> FieldValues<T> {
        match self.range {
            Range::Inside => self.within(u),
            Range::Above => {
                let v = self.within(u * self.scales[0]);
                FieldValues { sn: self.scales[1] * v.sn, cn: v.dn, dn: v.cn }
            }
            Range::Below => {
                let v = self.within(u * self.scales[0]);
                let nd = v.dn.inverse();
                FieldValues { sn: self.scales[1] * (nd * v.sn), cn: nd * v.cn, dn: nd }
            }
        }
    }

    fn within(&self, u: T) -> FieldValues<T> {
        let m = self.inner;
        match self.method {
            Method::NearZero => {
                let (s, c) = u.sin_cos();
                let f = m * (u - s * c) * 0.25;
                FieldValues { sn: s - f * c, cn: c + f * s, dn: m * s * s * -0.5 + 1.0 }
            }
            Method::NearOne => {
                let (sinh, cosh) = u.sinh_cosh();
                let sech = cosh.inverse();
                let tanh = sinh * sech;
                let f = (sinh * cosh - u) * sech * ((T::ONE - m) * 0.25);
                FieldValues { sn: tanh + f * sech, cn: sech - f * tanh, dn: sech + f * tanh }
            }
            Method::Theta { q, root, zero: [_, z2, z3, z4], scale } => {
                let [t1, t2, t3, t4] = thetas(q, root, u * scale);
                FieldValues { sn: z3 * t1 / (z2 * t4), cn: z4 * t2 / (z2 * t4), dn: z4 * t3 / (z3 * t4) }
            }
        }
    }

    /// Inverse of sn.
    pub fn arcsn(&self, x: T) -> T {
        let x2 = x.square();
        x * carlson(T::ONE, -T::ONE * x2 + 1.0, -self.m * x2 + 1.0)
    }

    /// Inverse of cn.
    pub fn arccn(&self, x: T) -> T {
        let x2 = x.square();
        let w = -(x2 - 1.0);
        let u = w.sqrt() * carlson(x2 * T::ONE, T::ONE, -self.m * w + T::ONE);
        if super::scalar::is_negative(x.value()) { complete(self.m) * 2.0 - u } else { u }
    }
}

/// The four theta functions, for a nome and its fourth root.
fn thetas<T: Scalar>(q: T, root: T, z: T) -> [T; 4] {
    let (s1, c1) = z.sin_cos();
    let add = |(s, c): (T, T)| (T::combine([s, c], [c1, s1]), T::combine([c, -s], [c1, s1]));
    let (mut sign, mut even, mut twice, mut odd) = (1.0, T::ONE, T::ONE, T::ONE);
    let mut turned = (s1, c1);
    let [mut t1, mut t2, mut t3, mut t4] = [s1, c1, T::ZERO, T::ZERO];
    let square = q * q;
    for _ in 1..100 {
        sign = -sign;
        even = even * twice * q;
        twice = twice * square;
        odd = odd * twice;
        turned = add(turned);
        t3 = t3 + turned.1 * even;
        t4 = t4 + turned.1 * (even * sign);
        turned = add(turned);
        t1 = t1 + turned.0 * (odd * sign);
        t2 = t2 + turned.1 * odd;
        if odd.value().abs() <= EPSILON { break; }
    }
    let double = root * 2.0;
    [t1 * double, t2 * double, t3 * 2.0 + 1.0, t4 * 2.0 + 1.0]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::elliptic::Elliptic;
    use crate::math::gradient::Gradient;
    use crate::lof::Number;

    #[test]
    fn values_and_slopes_are_those_of_the_plain_functions() {
        for m in [-3.0, -0.2, 1e-10, 0.3, 0.9, 1.4, 20.0] {
            let all = FieldElliptic::new(Gradient::<2>::variable(0, m));
            for u in [-2.3, 0.4, 1.1] {
                let v = all.values(Gradient::variable(1, u));
                let plain = |m: f64, u: f64| { let v = Elliptic::new(m).values(u); [v.sn, v.cn, v.dn] };
                let (h, k) = (1e-5 * m.abs().max(1e-6), 1e-5);
                for (i, x) in [v.sn, v.cn, v.dn].into_iter().enumerate() {
                    assert!((x.value() - plain(m, u)[i]).abs() < 1e-13, "{m} {u}");
                    let slopes = [(plain(m + h, u)[i] - plain(m - h, u)[i]) / (2.0 * h), (plain(m, u + k)[i] - plain(m, u - k)[i]) / (2.0 * k)];
                    assert!((x.d[1] - slopes[1]).abs() < 1e-6 && (m.abs() < 1e-6 || (x.d[0] - slopes[0]).abs() < 1e-5), "{m} {u}: {:?} {slopes:?}", x.d);
                }
            }
        }
        let e = FieldElliptic::new(Gradient::<1>::from(0.3));
        let u = Gradient::<1>::variable(0, 0.7);
        assert!((e.arcsn(e.values(u).sn).d[0] - 1.0).abs() < 1e-13 && (e.arccn(e.values(u).cn).d[0] - 1.0).abs() < 1e-13);
    }

    /// Hipparchus computes some of them in another way for numbers with derivatives, so that not all have the same bits. How many do shows a change in the last place.
    #[test]
    fn plain_numbers_are_close_to_the_plain_functions() {
        let (mut state, mut equal) = (7u64, 0);
        let mut next = || { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (state >> 11) as f64 / (1u64 << 53) as f64 };
        for i in 0..3000 {
            let (m, u) = ([next(), 1.0 + 9.0 * next(), -5.0 * next(), 1e-10 * next(), 1.0 - 1e-10 * next(), 1.0 + 1e-10 * next(), -1e-10 * next()][i % 7], 6.0 * next() - 3.0);
            let (a, b) = (FieldElliptic::new(m).values(u), Elliptic::new(m).values(u));
            for (a, b) in [(a.sn, b.sn), (a.cn, b.cn), (a.dn, b.dn)] {
                assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()), "{m} {u}: {a} {b}");
                equal += u32::from(a == b);
            }
            assert!((b.sn * b.sn + b.cn * b.cn - 1.0).abs() < 1e-9 && (b.dn * b.dn + m * b.sn * b.sn - 1.0).abs() < 1e-9, "{m} {u}");
        }
        assert_eq!(equal, 7293);
    }

    /// At the limits the branch counts that Hipparchus takes, whose derivatives are rounded in another way.
    #[test]
    fn limits_belong_to_the_branch_of_hipparchus() {
        let m = Gradient::<1>::variable(0, 1.0e7 * EPSILON);
        assert_eq!(complete(m), carlson(Gradient::ZERO, Gradient::ONE - m, Gradient::ONE));
        assert!(matches!(FieldElliptic::new(1.0).range, Range::Inside) && matches!(FieldElliptic::new(1.0f64.next_up()).range, Range::Above));
    }

    #[test]
    fn the_nome_of_small_parameters() {
        for m in [1.0e-15, -2.0e-15] { assert!((nome(m) / (m / 16.0) - 1.0).abs() < 1e-14, "{m}"); }
    }

    /// Values of Hipparchus, see `tools/UnitValues.java`.
    #[test]
    fn carlson_of_java() {
        let wanted: [[u64; 1]; 4] = [
            [0x3ff0_123a_ac46_546c],
            [0x3fec_e378_7b3b_4e69],
            [0x3fea_b79e_a39b_f3e9],
            [0x3fe9_1457_e1f0_3f7c],
        ];
        for (i, wanted) in wanted.into_iter().enumerate() {
            let k = (i + 1) as f64;
            assert_eq!([carlson(0.3 * k, 1.0, 1.9 + 0.3 * k).to_bits()], wanted);
        }
    }
}
