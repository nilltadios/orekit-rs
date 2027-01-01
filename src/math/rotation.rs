//! Unit-quaternion rotations with Hipparchus' sign conventions.
use super::vector::linear_combination;
use super::{fast, Vector3};
use crate::errors::{Error, Hipparchus};

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Rotation { pub q0: f64, pub q1: f64, pub q2: f64, pub q3: f64 }

/// Whether a positive angle turns vectors or turns the frame they are expressed in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Convention { VectorOperator, FrameTransform }

impl Rotation {
    pub const IDENTITY: Self = Self::new(1.0, 0.0, 0.0, 0.0);

    #[inline(always)]
    pub const fn new(q0: f64, q1: f64, q2: f64, q3: f64) -> Self { Self { q0, q1, q2, q3 } }

    pub fn normalized(q0: f64, q1: f64, q2: f64, q3: f64) -> Self {
        let inv = 1.0 / (q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3).sqrt();
        Self::new(q0 * inv, q1 * inv, q2 * inv, q3 * inv)
    }

    pub fn from_axis_angle(axis: Vector3, angle: f64, conv: Convention) -> Self {
        let half = if conv == Convention::VectorOperator { -0.5 * angle } else { 0.5 * angle };
        let (s, c) = fast::sin_cos(half);
        let k = s / axis.norm();
        Self::new(c, k * axis.x, k * axis.y, k * axis.z)
    }

    /// One of the rotations that turns `u` onto `v`.
    pub fn between(u: Vector3, v: Vector3) -> Self {
        let n = u.norm() * v.norm();
        let dot = u.dot(v);
        if dot < (2.0e-15 - 1.0) * n {
            let w = u.orthogonal();
            return Self::new(0.0, -w.x, -w.y, -w.z);
        }
        let q0 = (0.5 * (1.0 + dot / n)).sqrt();
        let k = 1.0 / (2.0 * q0 * n);
        let q = v.cross(u);
        Self::new(q0, k * q.x, k * q.y, k * q.z)
    }

    /// Rows of the matrix that does the same as [`Rotation::apply`].
    pub fn matrix(self) -> [[f64; 3]; 3] {
        let Self { q0, q1, q2, q3 } = self;
        [[2.0 * (q0 * q0 + q1 * q1) - 1.0, 2.0 * (q1 * q2 + q0 * q3), 2.0 * (q1 * q3 - q0 * q2)],
            [2.0 * (q1 * q2 - q0 * q3), 2.0 * (q0 * q0 + q2 * q2) - 1.0, 2.0 * (q2 * q3 + q0 * q1)],
            [2.0 * (q1 * q3 + q0 * q2), 2.0 * (q2 * q3 - q0 * q1), 2.0 * (q0 * q0 + q3 * q3) - 1.0]]
    }

    /// The rotation that takes the plane of two vectors to that of two others, and the first vector to its counterpart.
    pub fn aligning(from: [Vector3; 2], to: [Vector3; 2]) -> Self {
        let base = |[a, b]: [Vector3; 2]| {
            let c = a.cross(b).normalize();
            [a.normalize(), c.cross(a).normalize(), c]
        };
        let (u, v) = (base(from), base(to));
        let row = |v: [f64; 3]| [u.map(|u| u.x), u.map(|u| u.y), u.map(|u| u.z)].map(|u| linear_combination(u, v));
        Self::from_orthogonal([row(v.map(|v| v.x)), row(v.map(|v| v.y)), row(v.map(|v| v.z))])
    }

    /// The rotation nearest to a matrix, whose correction changes by at most `threshold` in the last step. The matrix
    /// must not be too far from a rotation.
    pub fn from_matrix(m: [[f64; 3]; 3], threshold: f64) -> Result<Self, Error> {
        let (mut x, mut last) = (m, 0.0);
        for _ in 0..11 {
            let p: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| m[0][i] * x[0][j] + m[1][i] * x[1][j] + m[2][i] * x[2][j]));
            let o: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| x[i][j] - 0.5 * (x[i][0] * p[0][j] + x[i][1] * p[1][j] + x[i][2] * p[2][j] - m[i][j])));
            let correction = (0..9).map(|k| o[k / 3][k % 3] - m[k / 3][k % 3]).fold(0.0, |sum, c| sum + c * c);
            if (correction - last).abs() <= threshold {
                let minor = |a: usize, b: usize| o[a][1] * o[b][2] - o[b][1] * o[a][2];
                let determinant = o[0][0] * minor(1, 2) - o[1][0] * minor(0, 2) + o[2][0] * minor(0, 1);
                if determinant < 0.0 { return Err(Error::new(Hipparchus::ClosestOrthogonalMatrixHasNegativeDeterminant, [determinant.into()])); }
                return Ok(Self::from_orthogonal(o));
            }
            (x, last) = (o, correction);
        }
        Err(Error::new(Hipparchus::UnableToOrthogonolizeMatrix, [10.into()]))
    }

    fn from_orthogonal(m: [[f64; 3]; 3]) -> Self {
        // start from a component of the quaternion that is not small
        let start = |s: f64| { let q = 0.5 * (s + 1.0).sqrt(); (q, 0.25 / q) };
        let s = [m[0][0] + m[1][1] + m[2][2], m[0][0] - m[1][1] - m[2][2], m[1][1] - m[0][0] - m[2][2], m[2][2] - m[0][0] - m[1][1]];
        let (d0, d1, d2) = (m[1][2] - m[2][1], m[2][0] - m[0][2], m[0][1] - m[1][0]);
        let (s0, s1, s2) = (m[2][1] + m[1][2], m[0][2] + m[2][0], m[0][1] + m[1][0]);
        if s[0] > -0.19 {
            let (q, k) = start(s[0]);
            Self::new(q, k * d0, k * d1, k * d2)
        } else if s[1] > -0.19 {
            let (q, k) = start(s[1]);
            Self::new(k * d0, q, k * s2, k * s1)
        } else if s[2] > -0.19 {
            let (q, k) = start(s[2]);
            Self::new(k * d1, k * s2, q, k * s0)
        } else {
            let (q, k) = start(s[3]);
            Self::new(k * d2, k * s1, k * s0, q)
        }
    }

    #[inline(always)] pub fn revert(self) -> Self { Self::new(-self.q0, self.q1, self.q2, self.q3) }

    #[inline(always)]
    pub fn apply(self, u: Vector3) -> Vector3 { self.rotate(u, self.q0) }

    #[inline(always)]
    pub fn apply_inverse(self, u: Vector3) -> Vector3 { self.rotate(u, -self.q0) }

    #[inline(always)]
    fn rotate(self, Vector3 { x, y, z }: Vector3, m0: f64) -> Vector3 {
        let Self { q1, q2, q3, .. } = self;
        let s = q1 * x + q2 * y + q3 * z;
        Vector3::new(2.0 * (m0 * (x * m0 - (q2 * z - q3 * y)) + s * q1) - x,
                     2.0 * (m0 * (y * m0 - (q3 * x - q1 * z)) + s * q2) - y,
                     2.0 * (m0 * (z * m0 - (q1 * y - q2 * x)) + s * q3) - z)
    }

    #[inline(always)]
    pub fn compose(self, r: Self, conv: Convention) -> Self {
        if conv == Convention::VectorOperator { self.compose_internal(r) } else { r.compose_internal(self) }
    }

    #[inline(always)]
    pub fn compose_inverse(self, r: Self, conv: Convention) -> Self {
        if conv == Convention::VectorOperator { self.compose_inverse_internal(r) } else { r.compose_internal(self.revert()) }
    }

    #[inline(always)]
    fn compose_internal(self, r: Self) -> Self {
        let Self { q0, q1, q2, q3 } = self;
        Self::new(r.q0 * q0 - (r.q1 * q1 + r.q2 * q2 + r.q3 * q3),
                  r.q1 * q0 + r.q0 * q1 + (r.q2 * q3 - r.q3 * q2),
                  r.q2 * q0 + r.q0 * q2 + (r.q3 * q1 - r.q1 * q3),
                  r.q3 * q0 + r.q0 * q3 + (r.q1 * q2 - r.q2 * q1))
    }

    #[inline(always)]
    fn compose_inverse_internal(self, r: Self) -> Self {
        let Self { q0, q1, q2, q3 } = self;
        Self::new(-r.q0 * q0 - (r.q1 * q1 + r.q2 * q2 + r.q3 * q3),
                  -r.q1 * q0 + r.q0 * q1 + (r.q2 * q3 - r.q3 * q2),
                  -r.q2 * q0 + r.q0 * q2 + (r.q3 * q1 - r.q1 * q3),
                  -r.q3 * q0 + r.q0 * q3 + (r.q1 * q2 - r.q2 * q1))
    }

    pub fn angle(self) -> f64 {
        let Self { q0, q1, q2, q3 } = self;
        if !(-0.1..=0.1).contains(&q0) {
            2.0 * fast::asin((q1 * q1 + q2 * q2 + q3 * q3).sqrt())
        } else if q0 < 0.0 { 2.0 * fast::acos(-q0) } else { 2.0 * fast::acos(q0) }
    }

    pub fn axis(self, conv: Convention) -> Vector3 {
        let Self { q0, q1, q2, q3 } = self;
        let sq = q1 * q1 + q2 * q2 + q3 * q3;
        let vector_op = conv == Convention::VectorOperator;
        if sq == 0.0 { return if vector_op { Vector3::PLUS_I } else { Vector3::MINUS_I }; }
        let sgn = if vector_op { 1.0 } else { -1.0 };
        let inv = (if q0 < 0.0 { sgn } else { -sgn }) / sq.sqrt();
        Vector3::new(q1 * inv, q2 * inv, q3 * inv)
    }
}
