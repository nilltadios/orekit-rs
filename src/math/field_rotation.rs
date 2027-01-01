//! Rotations of numbers with derivatives, rounded as Hipparchus' `FieldRotation`.
use super::gradient::Triple;
use super::quaternion::{apply, compose, revert};
use super::scalar::Scalar;
use super::{Convention, Rotation, Vector3};
use crate::errors::Hipparchus;

/// A unit quaternion, with the sign conventions of [`Rotation`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldRotation<T>(pub [T; 4]);

impl<T: Scalar> FieldRotation<T> {
    pub const IDENTITY: Self = Self([T::ONE, T::ZERO, T::ZERO, T::ZERO]);

    /// A rotation without derivatives.
    pub fn fixed(q: Rotation) -> Self { Self([q.q0, q.q1, q.q2, q.q3].map(|q| T::ZERO + q)) }

    /// From a quaternion of any length.
    pub fn normalized(q: [T; 4]) -> Self {
        let inverse = (q[0].square() + q[1].square() + q[2].square() + q[3].square()).sqrt().inverse();
        Self(q.map(|q| inverse * q))
    }

    /// The axis can have any length but zero.
    pub fn from_axis_angle(axis: Triple<T>, angle: T, convention: Convention) -> Result<Self, Hipparchus> {
        let norm = axis.norm();
        if norm.value() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis); }
        let (s, c) = (angle * if convention == Convention::VectorOperator { -0.5 } else { 0.5 }).sin_cos();
        let k = s / norm;
        let [x, y, z] = axis.0;
        Ok(Self([c, k * x, k * y, k * z]))
    }

    /// The rotation that takes the plane of two vectors to that of two others, and the first vector to its counterpart. Both planes must be defined.
    pub fn aligning(from: [Triple<T>; 2], to: [Triple<T>; 2]) -> Result<Self, Hipparchus> {
        let base = |[a, b]: [Triple<T>; 2]| {
            let c = a.cross(b).unit()?;
            Ok([a.unit()?, c.cross(a).unit()?, c].map(|v| v.0))
        };
        let ([a, b, c], [x, y, z]) = (base(from)?, base(to)?);
        Ok(Self::from_orthogonal(std::array::from_fn(|i| std::array::from_fn(|j| a[j] * x[i] + b[j] * y[i] + c[j] * z[i]))))
    }

    /// One of the rotations that turns `u` onto `v`, of which none must be zero.
    pub fn between(u: Triple<T>, v: Triple<T>) -> Result<Self, Hipparchus> {
        let n = u.norm() * v.norm();
        if n.value() == 0.0 { return Err(Hipparchus::ZeroNormForRotationDefiningVector); }
        let dot = u.dot(v);
        if dot.value() < (2.0e-15 - 1.0) * n.value() {
            let [x, y, z] = u.orthogonal().0;
            return Ok(Self([T::ZERO, -x, -y, -z]));
        }
        let q0 = ((dot / n + 1.0) * 0.5).sqrt();
        let k = (q0 * n * 2.0).inverse();
        let [x, y, z] = v.cross(u).0;
        Ok(Self([q0, k * x, k * y, k * z]))
    }

    fn from_orthogonal(m: [[T; 3]; 3]) -> Self {
        // the largest component is found first, so that nothing is divided by a small number
        let large = |s: T| { let q = (s + 1.0).sqrt() * 0.5; (q, q.inverse() * 0.25) };
        let (d0, d1, d2) = (|| m[1][2] - m[2][1], || m[2][0] - m[0][2], || m[0][1] - m[1][0]);
        let (s0, s1, s2) = (|| m[2][1] + m[1][2], || m[0][2] + m[2][0], || m[0][1] + m[1][0]);
        let s = m[0][0] + m[1][1] + m[2][2];
        if s.value() > -0.19 { let (q, k) = large(s); return Self([q, k * d0(), k * d1(), k * d2()]); }
        let s = m[0][0] - m[1][1] - m[2][2];
        if s.value() > -0.19 { let (q, k) = large(s); return Self([k * d0(), q, k * s2(), k * s1()]); }
        let s = m[1][1] - m[0][0] - m[2][2];
        if s.value() > -0.19 { let (q, k) = large(s); return Self([k * d1(), k * s2(), q, k * s0()]); }
        let (q, k) = large(m[2][2] - m[0][0] - m[1][1]);
        Self([k * d2(), k * s1(), k * s0(), q])
    }

    /// The rotation without its derivatives.
    pub fn plain(self) -> Rotation { let [q0, q1, q2, q3] = self.0.map(T::value); Rotation::new(q0, q1, q2, q3) }

    pub fn revert(self) -> Self { Self(revert(self.0)) }

    pub fn compose(self, r: Self, convention: Convention) -> Self { Self(if convention == Convention::VectorOperator { compose(self.0, r.0) } else { compose(r.0, self.0) }) }

    /// This rotation of axes followed by one without derivatives. Unlike with [`Self::fixed`] no zeros are added, which would show in the signs of others.
    pub fn turned_by(self, r: Rotation) -> Self {
        let ([q0, q1, q2, q3], Rotation { q0: r0, q1: r1, q2: r2, q3: r3 }) = (self.0, r);
        Self([q0 * r0 - (q1 * r1 + q2 * r2 + q3 * r3), q1 * r0 + q0 * r1 + (q2 * r3 - q3 * r2), q2 * r0 + q0 * r2 + (q3 * r1 - q1 * r3), q3 * r0 + q0 * r3 + (q1 * r2 - q2 * r1)])
    }

    /// The composition of the inverse of this rotation with another one.
    pub fn compose_inverse(self, r: Self, convention: Convention) -> Self {
        if convention == Convention::FrameTransform { return Self(compose(r.0, revert(self.0))); }
        let ([q0, q1, q2, q3], [r0, r1, r2, r3]) = (self.0, r.0);
        Self([-(r0 * q0 + r1 * q1 + r2 * q2 + r3 * q3), r0 * q1 + (r2 * q3 - r3 * q2) - r1 * q0,
            r0 * q2 + (r3 * q1 - r1 * q3) - r2 * q0, r0 * q3 + (r1 * q2 - r2 * q1) - r3 * q0])
    }

    pub fn apply(self, u: Triple<T>) -> Triple<T> { Triple(apply(self.0, u.0)) }
    pub fn apply_inverse(self, u: Triple<T>) -> Triple<T> { Triple(apply(revert(self.0), u.0)) }

    /// Turns a vector without derivatives.
    pub fn apply_fixed(self, u: Vector3) -> Triple<T> {
        let [q0, q1, q2, q3] = self.0;
        let Vector3 { x, y, z } = u;
        let s = q1 * x + q2 * y + q3 * z;
        let turned = |a: f64, b: T, q: T| (q0 * (q0 * a - b) + s * q) * 2.0 - a;
        Triple([turned(x, q2 * z - q3 * y, q1), turned(y, q3 * x - q1 * z, q2), turned(z, q1 * y - q2 * x, q3)])
    }
    pub fn apply_inverse_fixed(self, u: Vector3) -> Triple<T> { self.revert().apply_fixed(u) }

    pub fn angle(self) -> T {
        let [q0, q1, q2, q3] = self.0;
        if q0.value() < -0.1 || q0.value() > 0.1 { return (q1.square() + q2.square() + q3.square()).sqrt().asin() * 2.0; }
        if q0.value() < 0.0 { -q0 } else { q0 }.acos() * 2.0
    }

    /// The axis of the turn; the first one if there is no turn.
    pub fn axis(self, convention: Convention) -> Triple<T> {
        let [q0, q1, q2, q3] = self.0;
        let sine = q1.square() + q2.square() + q3.square();
        let operator = convention == Convention::VectorOperator;
        if sine.value() == 0.0 { return Triple([if operator { T::ONE } else { -T::ONE }, T::ZERO, T::ZERO]); }
        let inverse = sine.sqrt().inverse();
        let inverse = if q0.value() < 0.0 { inverse } else { -inverse } * if operator { 1.0 } else { -1.0 };
        Triple([q1 * inverse, q2 * inverse, q3 * inverse])
    }

    /// Rows of the matrix that does the same as [`FieldRotation::apply`].
    pub fn matrix(self) -> [[T; 3]; 3] {
        let [q0, q1, q2, q3] = self.0;
        let (q00, q01, q02, q03, q12, q13, q23) = (q0.square(), q0 * q1, q0 * q2, q0 * q3, q1 * q2, q1 * q3, q2 * q3);
        let on = |q: T| (q00 + q.square()) * 2.0 - 1.0;
        [[on(q1), (q12 + q03) * 2.0, (q13 - q02) * 2.0], [(q12 - q03) * 2.0, on(q2), (q23 + q01) * 2.0], [(q13 + q02) * 2.0, (q23 - q01) * 2.0, on(q3)]]
    }

    /// The angles of three turns about x, y and z, each about the axes as the turns before have left them, that make this rotation of a frame.
    pub fn angles_xyz(self) -> [T; 3] {
        const SAFE: f64 = 0.999;
        let (Triple(column), Triple([v, y, z])) = (self.apply_fixed(Vector3::PLUS_I), self.apply_inverse_fixed(Vector3::PLUS_K));
        let s = y * -1.0;
        if !((s.square() + z.square()).value() > 1.0e-30) {
            let Triple(middle) = self.apply_fixed(Vector3::PLUS_J);
            return [T::ZERO, crate::frames::dual::Timed::copysign(T::from(std::f64::consts::PI) * 0.5, (v * 1.0).value()), (middle[0] * 1.0).atan2(middle[1])];
        }
        let across = || (y.square() + z.square()).sqrt().acos();
        let angle = if v.value() < -SAFE { -across() } else if v.value() > SAFE { across() } else { v.asin() };
        [s.atan2(z), angle * 1.0, (column[1] * -1.0).atan2(column[0])]
    }

    /// The angle of the turn from one rotation to another.
    pub fn distance(self, r: Self) -> T { self.compose_inverse(r, Convention::VectorOperator).angle() }
}

/// The same for vectors with derivatives, turned by a rotation without.
impl Rotation {
    pub fn apply_to<T: Scalar>(self, Triple([x, y, z]): Triple<T>) -> Triple<T> {
        let Self { q0, q1, q2, q3 } = self;
        let s = x * q1 + y * q2 + z * q3;
        let turned = |a: T, b: T, q: f64| ((a * q0 - b) * q0 + s * q) * 2.0 - a;
        Triple([turned(x, z * q2 - y * q3, q1), turned(y, x * q3 - z * q1, q2), turned(z, y * q1 - x * q2, q3)])
    }
}
