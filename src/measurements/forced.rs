//! Elements of a satellite that change by other forces than the central attraction, with derivatives, as Orekit's `FieldEquinoctialOrbit` with rates.
use super::ellipse::Ellipse;
use super::has_other_forces;
use super::partials::{number, value, V};
use crate::frames::dual::Timed;
use crate::lof::{Axis, Number};
use crate::math::gradient::{Gradient, Triple};
use crate::math::vector::linear_combination;
use crate::orbits::smooth::{argument, Origin, Settling};
use crate::orbits::Anomaly;
use std::array::from_fn;
use std::ops::{Add, Mul, Neg, Sub};

/// A number and its rate, with the rounding of Hipparchus' `FieldUnivariateDerivative1`, or that of these two in `FieldUnivariateDerivative2` if `SECOND`.
#[derive(Clone, Copy)]
struct Rated<const N: usize, const SECOND: bool> { v: Gradient<N>, d: Gradient<N> }

type First<const N: usize> = Rated<N, false>;

impl<const N: usize, const S: bool> Add for Rated<N, S> { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d } } }
impl<const N: usize, const S: bool> Sub for Rated<N, S> { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d } } }
impl<const N: usize, const S: bool> Neg for Rated<N, S> { type Output = Self; fn neg(self) -> Self { Self { v: -self.v, d: -self.d } } }
impl<const N: usize, const S: bool> Mul<f64> for Rated<N, S> { type Output = Self; fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<const N: usize, const S: bool> Mul for Rated<N, S> {
    type Output = Self;
    fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: Gradient::combine([self.d, self.v], [b.v, b.d]) } }
}

impl<const N: usize, const SECOND: bool> Number for Rated<N, SECOND> {
    const ZERO: Self = Self { v: Gradient::ZERO, d: Gradient::ZERO };
    const ONE: Self = Self { v: Gradient::ONE, d: Gradient::ZERO };
    fn value(self) -> f64 { self.v.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self { Self { v: Gradient::combine([a.v, b.v], [x.v, y.v]), d: combine4([a.v, a.d, b.v, b.d], [x.d, x.v, y.d, y.v]) } }
    fn square(self) -> Self { if SECOND { self * self } else { Self { v: self.v.square(), d: self.v * 2.0 * self.d } } }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        Self { v, d: if SECOND { self.d / (v * 2.0) } else { (v + v).inverse() * self.d } }
    }
    fn inverse(self) -> Self { let v = self.v.inverse(); Self { v, d: -self.d * (v * v) } }
}

impl<const N: usize, const S: bool> Rated<N, S> {
    /// self / b
    fn by(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        Self { v: self.v * inverse, d: Gradient::combine([self.d, -self.v], [b.v, b.d]) * (inverse * inverse) }
    }
    fn plus(self, b: f64) -> Self { Self { v: self.v.plus(b), ..self } }
}

impl<const N: usize> Timed for First<N> {
    fn constant(v: f64) -> Self { Self { v: number(v), d: Gradient::ZERO } }
    fn over(self, b: Self) -> Self { self.by(b) }
    fn atan(self) -> Self { Self { v: Timed::atan(self.v), d: self.v.square().plus(1.0).inverse() * self.d } }
    fn atan2(self, x: Self) -> Self {
        Self { v: self.v.atan2(x.v), d: Gradient::combine([x.v, -x.d], [self.d, self.v]) * (self.v.square() + x.v.square()).inverse() }
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d })
    }
    fn copysign(self, sign: f64) -> Self { if self.v.v.is_sign_negative() == sign.is_sign_negative() { self } else { -self } }
    fn scalb(self, n: i32) -> Self { Self { v: self.v.scalb(n), d: self.d.scalb(n) } }
}

impl<const N: usize> Settling for First<N> {
    fn size(self) -> f64 { self.v.size() + self.d.size() }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.v.is_small(base.v, threshold) && self.d.is_small(base.d, threshold) }
    fn plus(self, b: f64) -> Self { Rated::plus(self, b) }
}

/// a[0] * b[0] + a[1] * b[1] + ..., compensated.
fn combine4<const N: usize>([a, b, c, d]: [Gradient<N>; 4], [x, y, z, w]: [Gradient<N>; 4]) -> Gradient<N> {
    Gradient { v: linear_combination([a.v, b.v, c.v, d.v], [x.v, y.v, z.v, w.v]),
        d: from_fn(|i| linear_combination([a.v, a.d[i], b.v, b.d[i], c.v, c.d[i], d.v, d.d[i]], [x.d[i], x.v, y.d[i], y.v, z.d[i], z.v, w.d[i], w.v])) }
}

/// How the elements change, the true longitude argument last, unless the other forces are too small to count, and position and velocity if the orbit was made from them.
#[derive(Clone, Copy)]
pub(super) struct Rates<const N: usize> { of: Option<[Gradient<N>; 6]>, place: Option<(V<N>, V<N>)> }

impl<const N: usize> Ellipse<N> {
    /// The orbit through a position and velocity with an acceleration by other forces too.
    fn through((p, v): (V<N>, V<N>), acceleration: V<N>, mu: f64) -> Option<Self> {
        let (orbit, w) = (Self::new(p, v, mu), p.cross(v).normalize().0);
        let d = Gradient::ONE / (Gradient::ONE + w[2]);
        let place = Some((p, v));
        let orbit = Self { h: [-d * w[1], d * w[0]], rates: Some(Rates { of: None, place }), ..orbit };
        if !has_other_forces(value(p), value(acceleration), mu) { return Some(orbit); }
        let r2 = p.norm_sq();
        let [ax, ay, az] = (acceleration - p.scale((r2.sqrt() * r2).inverse() * -mu)).0;
        let rows = orbit.jacobian(p, v);
        let mut of = from_fn(|i| {
            let [.., x, y, z] = rows[i];
            if i == 5 { orbit.mean_motion() + x * ax + y * ay + z * az } else { x * ax + y * ay + z * az }
        });
        let rated = |v, d| First { v, d };
        of[5] = argument(Origin::Longitude, Anomaly::Mean, rated(orbit.angle(Anomaly::Mean)?, of[5]), rated(orbit.e[0], of[1]), rated(orbit.e[1], of[2]), Anomaly::True)?.d;
        Some(Self { rates: Some(Rates { of: Some(of), place }), ..orbit })
    }

    /// The same as Orekit converts it from a Cartesian orbit.
    pub fn converted(p: V<N>, v: V<N>, a: V<N>, mu: f64) -> Option<Self> {
        let whole = Self::through((p, v), a, mu)?;
        let [_, ex, ey, _, _, longitude] = whole.rates?.of?;
        let rated = |v: V<N>, d: V<N>| Axis::<Rated<N, true>>(from_fn(|i| Rated { v: v.0[i], d: d.0[i] }));
        let (q, w) = (rated(p, v), rated(v, a));
        let square = |u: Axis<Rated<N, true>>| { let [x, y, z] = u.0; x.square() + y.square() + z.square() };
        let r = square(q).sqrt();
        let axis = r.by(-(r * square(w) * (1.0 / mu)).plus(-2.0));
        let [wx, wy, wz] = q.cross(w).normalize().0;
        let above = wz.plus(1.0);
        let of = [axis.d, ex, ey, (-wy).by(above).d, wx.by(above).d, longitude];
        Some(Self { rates: Some(Rates { of: Some(of), place: None }), ..Self::new(p, v, mu) })
    }

    /// Position and velocity: those it was made of, or else from the elements.
    pub fn given(&self) -> Option<(V<N>, V<N>)> { self.rates.and_then(|r| r.place).or_else(|| self.place()) }

    /// The same, but known by its elements only.
    pub fn anew(self) -> Self { Self { rates: self.rates.map(|r| Rates { place: None, ..r }), ..self } }

    /// The acceleration by other forces, found again from the rates, if there are any.
    pub fn extra(&self) -> Option<Option<V<N>>> {
        let Some(Rates { of: Some(of), .. }) = self.rates else { return Some(None) };
        let (p, v) = self.given()?;
        let rated = |v, d| First { v, d };
        let longitude = argument(Origin::Longitude, self.kind, rated(self.longitude, of[5]), rated(self.e[0], of[1]), rated(self.e[1], of[2]), Anomaly::Mean)?.d;
        let [a, ex, ey, hx, hy, _] = of;
        let [.., x, y, z] = solve(self.jacobian(p, v), [a, ex, ey, hx, hy, longitude - self.mean_motion()])?;
        Some(Some(Triple([x, y, z])))
    }

    /// Position after two-body motion, and what a constant `extra` acceleration adds.
    pub fn pushed_position(self, extra: V<N>, dt: Gradient<N>) -> Option<V<N>> { Some(extra.scale(dt.square() / 2.0) + self.shifted(dt)?.place()?.0) }

    /// The orbit after that.
    pub fn pushed(self, extra: V<N>, dt: Gradient<N>) -> Option<Self> {
        let (p, v) = self.shifted(dt)?.place()?;
        let position = extra.scale(dt.square() / 2.0) + p;
        let r2 = position.norm_sq();
        Self::through((position, extra.scale(dt) + v), extra + p.scale(number(-self.mu) / (r2.sqrt() * r2)), self.mu)
    }

    /// Derivatives of the elements, the mean longitude argument last, with respect to position and velocity.
    fn jacobian(&self, p: V<N>, v: V<N>) -> [[Gradient<N>; 6]; 6] {
        let (one, a, [ex, ey], [hx, hy], mu) = (Gradient::ONE, self.a, self.e, self.h, number(self.mu));
        let r2 = p.norm_sq();
        let r3 = r2.sqrt() * r2;
        let sqrt_mu_a = (a * self.mu).sqrt();
        let twice_a2 = a.square() * 2.0;
        let epsilon = (one - (ex.square() + ey.square())).sqrt();
        let beta = one / epsilon.plus(1.0);
        let ratio = epsilon * beta;
        let (hx2, hy2, hxhy) = (hx.square(), hy.square(), hx * hy);
        let f = Triple([(hx2 - hy2).plus(1.0), hxhy * 2.0, hy * -2.0]).normalize();
        let g = Triple([hxhy * 2.0, hy2.plus(1.0) - hx2, hx * 2.0]).normalize();
        let w = p.cross(v).normalize();
        let (x, y, dx, dy) = (p.dot(f), p.dot(g), v.dot(f), v.dot(g));
        let c1 = a / (sqrt_mu_a * epsilon);
        let c2 = a * sqrt_mu_a * beta / r3;
        let c3 = sqrt_mu_a / (r3 * epsilon);
        let v_ex = Triple::combine([c1 * dx * dy - c2 * ey * x - c3 * x * y, -c1 * dx * dx - c2 * ey * y + c3 * x * x], [f, g]);
        let v_ey = Triple::combine([c1 * dy * dy + c2 * ex * x - c3 * y * y, -c1 * dx * dy + c2 * ex * y + c3 * x * y], [f, g]);
        let d1 = -a * ratio / r3;
        let d2 = (hy * dx - hx * dy) / (sqrt_mu_a * epsilon);
        let d3 = (hx * y - hy * x) / sqrt_mu_a;
        let ex_v = Triple::combine3([(x * 2.0 * dy - dx * y) / mu, -y * dy / mu, -ey * d3 / epsilon], [g, f, w]);
        let ey_v = Triple::combine3([(dx * 2.0 * y - x * dy) / mu, -x * dx / mu, ex * d3 / epsilon], [f, g, w]);
        let h = (hx2.plus(1.0) + hy2) / (sqrt_mu_a * 2.0 * epsilon);
        let l = -ratio / sqrt_mu_a;
        let four = |a: [Gradient<N>; 4], [s, t, u, w]: [V<N>; 4]| Triple(from_fn(|i| combine4(a, [s.0[i], t.0[i], u.0[i], w.0[i]])));
        [
            [p.scale(twice_a2 / r3), v.scale(twice_a2 / mu)],
            [Triple::combine3([ex * d1, -ey * d2, epsilon / sqrt_mu_a], [p, w, v_ey]), ex_v],
            [Triple::combine3([ey * d1, ex * d2, -epsilon / sqrt_mu_a], [p, w, v_ex]), ey_v],
            [w.scale(-h * dx), w.scale(h * x)],
            [w.scale(-h * dy), w.scale(h * y)],
            [four([-one / sqrt_mu_a, d2, l * ex, l * ey], [v, w, v_ex, v_ey]), four([number::<N>(-2.0) / sqrt_mu_a, ex * beta, -ey * beta, d3], [p, ey_v, ex_v, w])],
        ].map(|[Triple([a, b, c]), Triple([d, e, f])]| [a, b, c, d, e, f])
    }
}

/// Solves six equations by Hipparchus' LU decomposition. `None` if they depend on each other.
fn solve<const N: usize>(mut rows: [[Gradient<N>; 6]; 6], mut x: [Gradient<N>; 6]) -> Option<[Gradient<N>; 6]> {
    for col in 0..6 {
        for row in 0..6 {
            for i in 0..row.min(col) { rows[row][col] = rows[row][col] - rows[row][i] * rows[i][col]; }
        }
        let largest = (col..6).fold((col, f64::NEG_INFINITY), |best, row| { let size = rows[row][col].v.abs(); if size > best.1 { (row, size) } else { best } }).0;
        if rows[largest][col] == Gradient::ZERO { return None; }
        rows.swap(largest, col);
        x.swap(largest, col);
        for row in col + 1..6 { rows[row][col] = rows[row][col] / rows[col][col]; }
    }
    for col in 0..6 { for i in col + 1..6 { x[i] = x[i] - x[col] * rows[i][col]; } }
    for col in (0..6).rev() {
        x[col] = x[col] / rows[col][col];
        for i in 0..col { x[i] = x[i] - x[col] * rows[i][col]; }
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_with_a_rate() {
        let number = |v: [f64; 3], d: [f64; 3]| First::<2> { v: Gradient { v: v[0], d: [v[1], v[2]] }, d: Gradient { v: d[0], d: [d[1], d[2]] } };
        let x = number([1.0, -2.0, 4.0], [8.0, 16.0, -32.0]);
        assert_eq!(x.size(), 63.0);
        assert!(x.is_small(x, 1.0) && !x.is_small(x, 0.5));
        assert!(!number([1.0, -2.0, 4.0], [9.0, 16.0, -32.0]).is_small(x, 1.0) && !number([1.5, -2.0, 4.0], [8.0, 16.0, -32.0]).is_small(x, 1.0));
        for sign in [1.0, -1.0] { assert_eq!((x.copysign(sign).v.v, (-x).copysign(sign).v.v), (sign, sign)); }
        // the rate of an angle
        let (y, x) = (number([0.6, 1.0, 0.0], [0.5, 0.0, 0.0]), number([0.8, 0.0, 1.0], [-0.3, 0.0, 0.0]));
        let angle = y.atan2(x);
        assert!((angle.d.v - (0.8 * 0.5 + 0.6 * 0.3)).abs() < 1e-15 && (angle.v.d[0] - 0.8).abs() < 1e-15 && (angle.v.d[1] + 0.6).abs() < 1e-15);
    }
}
