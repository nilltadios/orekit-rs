//! Local orbital frames and rigid transforms with derivatives, as Orekit's `FieldTransform`, `FieldKinematicTransform`,
//! `FieldStaticTransform`, `LOF` and `LOFType`.
use super::{Axes, Lof};
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::math::scalar::{Derivative2, Scalar};
use crate::math::{Convention, Vector3};
use std::array::from_fn;

/// A rigid frame transform with translation, velocity, acceleration, rotation, rotation rate and rotation acceleration,
/// matching Orekit's `FieldTransform` (and its `FieldIdentityTransform` fast path when `identity` is true).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldTransform<T> {
    pub place: FieldPlace<T>,
    pub turn: FieldTurn<T>,
    pub identity: bool,
}

impl<T: Scalar> FieldTransform<T> {
    /// Identity transform matching `FieldTransform.getIdentity(field)` (`FieldIdentityTransform`).
    pub const IDENTITY: Self = Self { place: FieldPlace::ZERO, turn: FieldTurn::IDENTITY, identity: true };

    /// Non-fast-path identity transform matching `new FieldTransform<>(field, Transform.IDENTITY)` /
    /// `FieldKinematicTransform.of(field, KinematicTransform.getIdentity())`.
    pub const PLAIN_IDENTITY: Self = Self { place: FieldPlace::ZERO, turn: FieldTurn::IDENTITY, identity: false };

    pub fn from_translation(translation: Triple<T>) -> Self {
        Self { place: FieldPlace { position: translation, velocity: Triple::ZERO, acceleration: Triple::ZERO }, turn: FieldTurn::IDENTITY, identity: false }
    }

    pub fn from_place(place: FieldPlace<T>) -> Self {
        Self { place, turn: FieldTurn::IDENTITY, identity: false }
    }

    pub fn from_rotation(rotation: FieldRotation<T>) -> Self {
        Self { place: FieldPlace::ZERO, turn: FieldTurn::still(rotation), identity: false }
    }

    pub fn from_translation_rotation(translation: Triple<T>, rotation: FieldRotation<T>) -> Self {
        Self { place: FieldPlace::new(translation, Triple::ZERO), turn: FieldTurn::still(rotation), identity: false }
    }

    pub fn from_rotation_rate(rotation: FieldRotation<T>, rate: Triple<T>) -> Self {
        Self { place: FieldPlace::ZERO, turn: FieldTurn::uniform(rotation, rate), identity: false }
    }

    pub fn from_turn(turn: FieldTurn<T>) -> Self {
        Self { place: FieldPlace::ZERO, turn, identity: false }
    }

    /// Composition applying `self` first, then `second`, matching `new FieldTransform<>(date, first, second)`.
    pub fn compose(self, second: Self) -> Self {
        let (p1, v1, a1) = (self.place.position, self.place.velocity, self.place.acceleration);
        let (r1, o1, o_dot1) = (self.turn.rotation, self.turn.rate, self.turn.acceleration);
        let (p2, v2, a2) = (second.place.position, second.place.velocity, second.place.acceleration);
        let (r2, o2, o_dot2) = (second.turn.rotation, second.turn.rate, second.turn.acceleration);

        let position = p1 + r1.apply_inverse(p2);
        let cross_p = o1.cross(p2);
        let velocity = v1 + r1.apply_inverse(v2 + cross_p);

        let cross_cross_p = o1.cross(o1.cross(p2));
        let cross_v = o1.cross(v2);
        let cross_dot_p = o_dot1.cross(p2);
        let acceleration = a1 + r1.apply_inverse(Triple::sum_of([1.0, 2.0, 1.0, 1.0], [a2, cross_v, cross_cross_p, cross_dot_p]));

        let rotation = r1.compose(r2, Convention::FrameTransform);
        let rate = o2 + r2.apply(o1);
        let rot_acc = Triple::sum_of([1.0, 1.0, -1.0], [o_dot2, r2.apply(o_dot1), o2.cross(r2.apply(o1))]);

        Self {
            place: FieldPlace { position, velocity, acceleration },
            turn: FieldTurn { rotation, rate, acceleration: rot_acc },
            identity: false,
        }
    }

    /// Static composition (`FieldStaticTransform.compose(date, first, second)`).
    pub fn compose_static(self, second: Self) -> Self {
        let position = self.place.position + self.turn.rotation.apply_inverse(second.place.position);
        let rotation = self.turn.rotation.compose(second.turn.rotation, Convention::FrameTransform);
        Self::from_translation_rotation(position, rotation)
    }

    /// Inverse transform matching `FieldTransform.getInverse()`.
    pub fn inverse(self) -> Self {
        if self.identity {
            return self;
        }
        let (r, o, o_dot) = (self.turn.rotation, self.turn.rate, self.turn.acceleration);
        let rp = r.apply(self.place.position);
        let rv = r.apply(self.place.velocity);
        let ra = r.apply(self.place.acceleration);

        let p_inv = -rp;
        let cross_p = o.cross(rp);
        let v_inv = cross_p - rv;
        let cross_v = o.cross(rv);
        let cross_dot_p = o_dot.cross(rp);
        let cross_cross_p = o.cross(cross_p);
        let a_inv = Triple::sum_of([-1.0, 2.0, 1.0, -1.0], [ra, cross_v, cross_dot_p, cross_cross_p]);

        Self { place: FieldPlace { position: p_inv, velocity: v_inv, acceleration: a_inv }, turn: self.turn.revert(), identity: false }
    }

    /// `FieldStaticTransform.transformPosition(FieldVector3D)`.
    pub fn transform_position(self, position: Triple<T>) -> Triple<T> {
        if self.identity {
            return position;
        }
        self.turn.rotation.apply(self.place.position + position)
    }

    /// `FieldStaticTransform.transformVector(FieldVector3D)`.
    pub fn transform_vector(self, vector: Triple<T>) -> Triple<T> {
        if self.identity {
            return vector;
        }
        self.turn.rotation.apply(vector)
    }

    /// `FieldKinematicTransform.transformOnlyPV(FieldPVCoordinates)`.
    pub fn transform_only_pv(self, pv: FieldPlace<T>) -> FieldPlace<T> {
        if self.identity {
            return FieldPlace::new(pv.position, pv.velocity);
        }
        let transformed_p = self.transform_position(pv.position);
        let cross_p = self.turn.rate.cross(transformed_p);
        let transformed_v = self.turn.rotation.apply(pv.velocity + self.place.velocity) - cross_p;
        FieldPlace::new(transformed_p, transformed_v)
    }

    /// `FieldTransform.transformPVCoordinates(FieldPVCoordinates)`.
    pub fn transform_place(self, pv: FieldPlace<T>) -> FieldPlace<T> {
        if self.identity {
            return pv;
        }
        self.turn.apply(FieldPlace {
            position: pv.position + self.place.position,
            velocity: pv.velocity + self.place.velocity,
            acceleration: pv.acceleration + self.place.acceleration,
        })
    }

    /// 6x6 Jacobian of `transformOnlyPV`, matching `FieldKinematicTransform.getPVJacobian()`.
    pub fn pv_jacobian(&self) -> [[T; 6]; 6] {
        let m = self.turn.rotation.matrix();
        let Triple([ox, oy, oz]) = self.turn.rate;
        let mut jac = [[T::ZERO; 6]; 6];
        for r in 0..3 {
            for c in 0..3 {
                jac[r][c] = m[r][c];
                jac[r + 3][c + 3] = m[r][c];
            }
        }
        for i in 0..3 {
            jac[3][i] = oz * m[1][i] - oy * m[2][i];
            jac[4][i] = ox * m[2][i] - oz * m[0][i];
            jac[5][i] = oy * m[0][i] - ox * m[1][i];
        }
        jac
    }
}

/// Applies `frame.getStaticTransformTo(frame, date).transformPosition(p)`:
/// when `date.hasZeroField()` is true, Orekit builds a non-identity `FieldStaticTransform` from `StaticTransform.getIdentity()`,
/// which evaluates `IDENTITY.apply(ZERO + p)` (flipping `-0.0` to `+0.0`); otherwise it returns `p` unchanged.
pub(crate) fn same_frame_position<T: Scalar>(p: Triple<T>, has_zero_field: bool) -> Triple<T> {
    if has_zero_field {
        FieldTransform::PLAIN_IDENTITY.transform_position(p)
    } else {
        p
    }
}

/// Applies `frame.getKinematicTransformTo(frame, date).transformOnlyPV(pv)`:
/// when `date.hasZeroField()` is true, Orekit builds a non-identity `FieldKinematicTransform` from `KinematicTransform.getIdentity()`.
pub(crate) fn same_frame_only_pv<T: Scalar>(pv: FieldPlace<T>, has_zero_field: bool) -> FieldPlace<T> {
    if has_zero_field {
        FieldTransform::PLAIN_IDENTITY.transform_only_pv(pv)
    } else {
        FieldPlace::new(pv.position, pv.velocity)
    }
}

/// Applies `frame.getTransformTo(frame, date).transformPVCoordinates(pv)`:
/// when `date.hasZeroField()` is true, Orekit builds `new FieldTransform<>(field, Transform.IDENTITY)`;
/// otherwise it returns `FieldIdentityTransform`, leaving `pv` unchanged.
pub(crate) fn same_frame_place<T: Scalar>(pv: FieldPlace<T>, has_zero_field: bool) -> FieldPlace<T> {
    if has_zero_field {
        FieldTransform::PLAIN_IDENTITY.transform_place(pv)
    } else {
        pv
    }
}

/// East direction for `LOFType.ENU` and `LOFType.NED`.
fn east<T: Scalar>(pv: FieldPlace<T>) -> Triple<T> {
    let [px, py, _] = pv.position.0;
    if px.is_zero() && py.is_zero() {
        Triple::fixed(Vector3::PLUS_J)
    } else {
        Triple([-py, px, T::ZERO])
    }
}

fn map_place_part<T: Scalar>(pv: FieldPlace<T>) -> FieldPlace<T::Part> {
    let map = |v: Triple<T>| Triple(v.0.map(T::part));
    FieldPlace { position: map(pv.position), velocity: map(pv.velocity), acceleration: map(pv.acceleration) }
}

fn map_turn_whole<T: Scalar>(t: FieldTurn<T::Part>) -> FieldTurn<T> {
    let map = |v: Triple<T::Part>| Triple(v.0.map(T::whole));
    FieldTurn {
        rotation: FieldRotation(t.rotation.0.map(T::whole)),
        rate: map(t.rate),
        acceleration: map(t.acceleration),
    }
}

impl Lof {
    /// Rotation from the inertial frame of `pv` to this local orbital frame, matching `LOFType.rotationFromInertial(Field, FieldPVCoordinates)`.
    /// `None` if the defining vectors are zero or collinear.
    pub fn field_rotation<T: Scalar>(self, pv: FieldPlace<T>) -> Option<FieldRotation<T>> {
        let plus_i = || Triple::fixed(Vector3::PLUS_I);
        let plus_j = || Triple::fixed(Vector3::PLUS_J);
        let plus_k = || Triple::fixed(Vector3::PLUS_K);
        let minus_j = || Triple::fixed(Vector3::new(0.0, -1.0, 0.0));
        let minus_k = || Triple::fixed(Vector3::new(0.0, 0.0, -1.0));
        match self.axes {
            Axes::Tnw => FieldRotation::aligning([pv.velocity, pv.momentum()], [plus_i(), plus_k()]),
            Axes::Qsw | Axes::Lvlh => FieldRotation::aligning([pv.position, pv.momentum()], [plus_i(), plus_k()]),
            Axes::LvlhCcsds | Axes::Vvlh => FieldRotation::aligning([pv.position, pv.momentum()], [minus_k(), minus_j()]),
            Axes::Vnc => FieldRotation::aligning([pv.velocity, pv.momentum()], [plus_i(), plus_j()]),
            Axes::Eqw => {
                let m = pv.momentum();
                FieldRotation::aligning([Triple([-m.0[1], m.0[0], T::ZERO]), m], [plus_i(), plus_k()])
            }
            Axes::Ntw => FieldRotation::aligning([pv.velocity, pv.momentum()], [plus_j(), plus_k()]),
            Axes::Enu => FieldRotation::aligning([pv.position, east(pv)], [plus_k(), plus_i()]),
            Axes::Ned => FieldRotation::aligning([pv.position, east(pv)], [minus_k(), plus_j()]),
        }
    }

    /// Rotation from this local orbital frame to the inertial frame, matching `LOFType.rotationToInertial`.
    pub fn field_rotation_to_inertial<T: Scalar>(self, pv: FieldPlace<T>) -> Option<FieldRotation<T>> {
        self.field_rotation(pv).map(FieldRotation::revert)
    }

    /// Rotation from `self` to `other`, matching `LOF.rotationFromLOFInToLOFOut(field, self, other, date, pv)`.
    pub fn field_rotation_to<T: Scalar>(self, other: Self, pv: FieldPlace<T>) -> Option<FieldRotation<T>> {
        if self == other {
            return Some(FieldRotation::IDENTITY);
        }
        let to_inertial = self.field_rotation_to_inertial(pv)?;
        let inertial_to_other = other.field_rotation(pv)?;
        Some(to_inertial.compose(inertial_to_other, Convention::FrameTransform))
    }

    /// Transform from the inertial frame of `pv` to this local orbital frame, matching `LOF.transformFromInertial(date, pv)`.
    ///
    /// Note that `Axes::Eqw` is always quasi-inertial in Orekit regardless of `self.inertial`.
    pub fn field_transform_from_inertial<T: Scalar>(self, pv: FieldPlace<T>) -> Option<FieldTransform<T>> {
        if self.inertial || self.axes == Axes::Eqw {
            return Some(FieldTransform::from_translation_rotation(-pv.position, self.field_rotation(pv)?));
        }
        if pv.acceleration.0.iter().all(|c| c.is_zero()) {
            let translation = FieldTransform::from_place(-pv);
            let r = self.field_rotation(pv)?;
            let momentum = pv.momentum();
            let rate = r.apply(momentum).by(pv.position.norm_sq().inverse());
            let rotation = FieldTransform::from_rotation_rate(r, rate);
            return Some(translation.compose(rotation));
        }
        let fud2_pv: FieldPlace<Derivative2<T::Part>> = map_place_part(pv).accelerating();
        let fud2_rot = self.field_rotation(fud2_pv)?;
        let turn: FieldTurn<T> = map_turn_whole(FieldTurn::from(fud2_rot));
        Some(FieldTransform::from_place(-pv).compose(FieldTransform::from_turn(turn)))
    }

    /// Transform from this local orbital frame to the inertial frame, matching `LOF.transformToInertial(date, pv)`.
    pub fn field_transform_to_inertial<T: Scalar>(self, pv: FieldPlace<T>) -> Option<FieldTransform<T>> {
        self.field_transform_from_inertial(pv).map(FieldTransform::inverse)
    }

    /// Transform from `self` to `other`, matching `LOF.transformFromLOFInToLOFOut(self, other, date, pv)`.
    pub fn field_transform_to<T: Scalar>(self, other: Self, pv: FieldPlace<T>) -> Option<FieldTransform<T>> {
        if self == other {
            return Some(FieldTransform::IDENTITY);
        }
        let to_inertial = self.field_transform_to_inertial(pv)?;
        let inertial_to_other = other.field_transform_from_inertial(pv)?;
        Some(to_inertial.compose(inertial_to_other))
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn field_lof_matches_plain_and_roundtrips() {
        let p = Vector3::new(5e6, 4e6, 3e6);
        let v = Vector3::new(-4e3, 1e3, 6e3);
        let r2 = p.norm_sq();
        let a = p.scale(-3.986004415e14 / (r2 * r2.sqrt()));
        let pv_f = FieldPlace::<f64>::fixed([p, v, a]);
        for lof in Lof::ALL {
            let t = lof.field_transform_from_inertial(pv_f).unwrap();
            let plain = lof.full([p, v, a]);
            assert!((t.turn.rotation.plain().q0 - plain.turn.rotation.q0).abs() < 1e-14, "{lof:?}");
            assert!((t.turn.rate.plain() - plain.turn.rate).norm() < 1e-15, "{lof:?}");
            assert!((t.turn.acceleration.plain() - plain.turn.acceleration).norm() < 1e-15, "{lof:?}");
            // Inverse roundtrip on a Gradient place
            type G = Gradient<2>;
            let pv_g = FieldPlace {
                position: Triple([G::variable(0, p.x), G::from(p.y), G::from(p.z)]),
                velocity: Triple([G::from(v.x), G::variable(1, v.y), G::from(v.z)]),
                acceleration: Triple::fixed(a),
            };
            let tg = lof.field_transform_from_inertial(pv_g).unwrap();
            let back = tg.compose(tg.inverse());
            assert!(back.place.position.norm().v < 1e-8 && back.turn.rotation.angle().v < 1e-12, "{lof:?}");
        }
    }
}
