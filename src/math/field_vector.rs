//! What Hipparchus' `FieldVector3D` has beyond the vectors that forces need: sums with weights of any kind, and vectors without derivatives among the others,
//! which leave zeros with other signs than constants do.
pub use super::gradient::Triple;
use super::scalar::Scalar;
use super::Vector3;
use crate::errors::Hipparchus;
use std::array::from_fn;

fn parts(v: Vector3) -> [f64; 3] { [v.x, v.y, v.z] }

impl<T: Scalar> Triple<T> {
    pub const ZERO: Self = Self([T::ZERO; 3]);

    /// A vector without derivatives.
    pub fn fixed(v: Vector3) -> Self { Self(parts(v).map(|c| T::ZERO + c)) }

    /// Unit vector from right ascension and declination.
    pub fn from_angles(alpha: T, delta: T) -> Self {
        let ((sa, ca), (sd, cd)) = (alpha.sin_cos(), delta.sin_cos());
        Self([ca * cd, sa * cd, sd])
    }

    /// The vector without its derivatives.
    pub fn plain(self) -> Vector3 { let [x, y, z] = self.0.map(T::value); Vector3::new(x, y, z) }

    /// a times this vector.
    pub fn by(self, a: T) -> Self { Self(self.0.map(|c| a * c)) }

    /// This vector times a constant.
    pub fn times(self, a: f64) -> Self { Self(self.0.map(|c| c * a)) }

    /// a[0] u[0] + a[1] u[1] + ..., compensated.
    pub fn sum<const N: usize>(a: [T; N], u: [Self; N]) -> Self { Self(from_fn(|i| T::sum::<false>(&from_fn::<_, N, _>(|k| (a[k], u[k].0[i]))))) }

    /// The same with constant weights.
    pub fn sum_of<const N: usize>(a: [f64; N], u: [Self; N]) -> Self { Self(from_fn(|i| T::weighted::<false>(&from_fn::<_, N, _>(|k| (a[k], u[k].0[i]))))) }

    /// The same with vectors that have no derivatives.
    pub fn sum_fixed<const N: usize>(a: [T; N], u: [Vector3; N]) -> Self {
        let u = u.map(parts);
        Self(from_fn(|i| T::weighted::<false>(&from_fn::<_, N, _>(|k| (u[k][i], a[k])))))
    }

    /// The product with a vector that has no derivatives.
    pub fn dot_fixed(self, v: Vector3) -> T {
        let ([x, y, z], [a, b, c]) = (self.0, parts(v));
        T::weighted::<false>(&[(a, x), (b, y), (c, z)])
    }

    pub fn cross_fixed(self, v: Vector3) -> Self {
        let [x, y, z] = self.0;
        Self([T::weighted::<false>(&[(v.z, y), (-v.y, z)]), T::weighted::<false>(&[(v.x, z), (-v.z, x)]), T::weighted::<false>(&[(v.y, x), (-v.x, y)])])
    }

    /// Right ascension and declination.
    pub fn alpha(self) -> T { self.0[1].atan2(self.0[0]) }
    pub fn delta(self) -> T { (self.0[2] / self.norm()).asin() }

    /// The vector of length one. There is none for a zero.
    pub fn unit(self) -> Result<Self, Hipparchus> {
        let norm = self.norm();
        if norm.value() == 0.0 { Err(Hipparchus::CannotNormalizeAZeroNormVector) } else { Ok(self.scale(norm.inverse())) }
    }

    /// The angle between two vectors, of which none must be zero.
    pub fn angle_to(self, b: Self) -> Result<T, Hipparchus> { if (self.norm() * b.norm()).value() == 0.0 { Err(Hipparchus::ZeroNorm) } else { Ok(self.angle(b)) } }

    /// The same for a vector without derivatives.
    pub fn angle_to_fixed(self, v: Vector3) -> Result<T, Hipparchus> {
        let n = self.norm() * v.norm();
        if n.value() == 0.0 { return Err(Hipparchus::ZeroNorm); }
        let dot = self.dot_fixed(v);
        if dot.value().abs() > n.value() * 0.9999 {
            let a = (self.cross_fixed(v).norm() / n).asin();
            return Ok(if dot.value() >= 0.0 { a } else { -(a - T::from(std::f64::consts::PI)) });
        }
        Ok((dot / n).acos())
    }

    /// From this vector to another one, for a share between zero and one. None for any other share, but for a rounding error.
    pub fn blend(self, other: Self, share: T) -> Option<Self> {
        /// `SmoothStepFactory.EPSILON`
        const LITTLE: f64 = 1e-10;
        if share.value() < 0.0 - LITTLE || share.value() > 1.0 + LITTLE { return None; }
        Some(self.scale(T::ONE - share) + other.scale(share))
    }
}
