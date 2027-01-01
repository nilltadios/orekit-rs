//! What encounters and relative motion with derivatives need besides the changes of frame.
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::errors::Hipparchus;
use crate::frames::{Chain, FieldKinematicTransform, FieldStaticTransform, FieldTransform};
use crate::lof::{Axes, Lof};
use crate::math::scalar::Scalar;
use std::array::from_fn;

pub(crate) fn still<T: Scalar>(translation: Triple<T>, rotation: FieldRotation<T>) -> FieldTransform<T> {
    FieldTransform { place: FieldPlace::new(translation, Triple::ZERO), turn: FieldTurn::still(rotation) }
}
pub(crate) fn same_frame_position<T: Scalar>(p: Triple<T>, plain_date: bool) -> Triple<T> { if plain_date { FieldStaticTransform::IDENTITY.position(p) } else { p } }
pub(crate) fn same_frame_only_pv<T: Scalar>(pv: FieldPlace<T>, plain_date: bool) -> FieldPlace<T> {
    let (p, v) = if plain_date { FieldKinematicTransform::IDENTITY.position_velocity(pv.position, pv.velocity) } else { (pv.position, pv.velocity) };
    FieldPlace::new(p, v)
}
/// The place in the frame where it already is: Orekit changes the frame all the same at dates without derivatives, which turns -0.0 into 0.0.
pub(crate) fn same_frame_place<T: Scalar>(place: FieldPlace<T>, plain_date: bool) -> FieldPlace<T> { if plain_date { FieldTransform::IDENTITY.apply(place) } else { place } }

impl Lof {
    /// A place in this local orbital frame of the satellite at `center`, seen in another one of it. The same frame changes nothing, not even the sign of a zero.
    pub(crate) fn field_place_in<T: Scalar>(self, other: Self, center: &FieldPlace<T>, place: FieldPlace<T>) -> Result<FieldPlace<T>, Hipparchus> {
        if self == other { Ok(place) } else { Ok(self.field_transform_to(other, center)?.apply(place)) }
    }

    /// All 17 Orekit `LOFType` entries in enum order.
    pub const ALL: [Lof; 17] = [
        Lof { axes: Axes::Tnw, inertial: false },
        Lof { axes: Axes::Tnw, inertial: true },
        Lof { axes: Axes::Qsw, inertial: false },
        Lof { axes: Axes::Qsw, inertial: true },
        Lof { axes: Axes::Lvlh, inertial: false },
        Lof { axes: Axes::Lvlh, inertial: true },
        Lof { axes: Axes::LvlhCcsds, inertial: false },
        Lof { axes: Axes::LvlhCcsds, inertial: true },
        Lof { axes: Axes::Vvlh, inertial: false },
        Lof { axes: Axes::Vvlh, inertial: true },
        Lof { axes: Axes::Vnc, inertial: false },
        Lof { axes: Axes::Vnc, inertial: true },
        Lof { axes: Axes::Eqw, inertial: true },
        Lof { axes: Axes::Ntw, inertial: false },
        Lof { axes: Axes::Ntw, inertial: true },
        Lof { axes: Axes::Enu, inertial: false },
        Lof { axes: Axes::Ned, inertial: false },
    ];
}

/// Matrix product `A * B`, matching Hipparchus `Array2DRowFieldMatrix.multiply`.
pub(crate) fn mat_mul<T: Scalar, const R: usize, const K: usize, const C: usize>(a: &[[T; K]; R], b: &[[T; C]; K]) -> [[T; C]; R] {
    from_fn(|row| {
        from_fn(|col| {
            let mut sum = T::ZERO;
            for i in 0..K {
                sum = sum + a[row][i] * b[i][col];
            }
            sum
        })
    })
}

/// Matrix product `A * B^T`, matching Hipparchus `Array2DRowFieldMatrix.multiplyTransposed`.
pub(crate) fn mat_mul_t<T: Scalar, const R: usize, const K: usize, const C: usize>(a: &[[T; K]; R], b: &[[T; K]; C]) -> [[T; C]; R] {
    from_fn(|row| {
        from_fn(|col| {
            let mut sum = T::ZERO;
            for i in 0..K {
                sum = sum + a[row][i] * b[col][i];
            }
            sum
        })
    })
}

/// Matrix product `A^T * B`, matching Hipparchus `Array2DRowFieldMatrix.transposeMultiply`.
pub(crate) fn mat_t_mul<T: Scalar, const K: usize, const R: usize, const C: usize>(a: &[[T; R]; K], b: &[[T; C]; K]) -> [[T; C]; R] {
    let mut out = [[T::ZERO; C]; R];
    for k in 0..K {
        for row in 0..R {
            let a_kr = a[k][row];
            for col in 0..C {
                out[row][col] = out[row][col] + a_kr * b[k][col];
            }
        }
    }
    out
}

/// Matrix sum `A + B`, matching Hipparchus `Array2DRowFieldMatrix.add`.
pub(crate) fn mat_add<T: Scalar, const R: usize, const C: usize>(a: &[[T; C]; R], b: &[[T; C]; R]) -> [[T; C]; R] {
    from_fn(|r| from_fn(|c| a[r][c] + b[r][c]))
}

/// Matrix difference `A - B`, matching Hipparchus `Array2DRowFieldMatrix.subtract`.
pub(crate) fn mat_sub<T: Scalar, const R: usize, const C: usize>(a: &[[T; C]; R], b: &[[T; C]; R]) -> [[T; C]; R] {
    from_fn(|r| from_fn(|c| a[r][c] - b[r][c]))
}

/// Matrix scalar product `A * s`, matching Hipparchus `Array2DRowFieldMatrix.scalarMultiply`.
pub(crate) fn mat_scale<T: Scalar, const R: usize, const C: usize>(a: &[[T; C]; R], s: T) -> [[T; C]; R] {
    from_fn(|r| from_fn(|c| a[r][c] * s))
}

/// Matrix-vector product `M * v`, matching Hipparchus `Array2DRowFieldMatrix.operate(FieldVector)`.
pub(crate) fn mat_vec<T: Scalar, const R: usize, const C: usize>(m: &[[T; C]; R], v: [T; C]) -> [T; R] {
    from_fn(|row| {
        let mut sum = T::ZERO;
        for i in 0..C {
            sum = sum + m[row][i] * v[i];
        }
        sum
    })
}
