//! Local orbital frames of satellites whose motion has derivatives, as the methods of Orekit's `LOFType` and `LOF` for `FieldPVCoordinates`.
use super::{Axes, Lof};
use crate::coordinates::{FieldPlace, FieldTurn, Triple};
use crate::errors::Hipparchus;
use crate::frames::{Chain, FieldTransform};
use crate::math::field_rotation::FieldRotation;
use crate::math::scalar::{Derivative2, Scalar};
use crate::math::{Convention, Vector3};
use std::any::TypeId;

const MINUS_J: Vector3 = Vector3::new(0.0, -1.0, 0.0);
const MINUS_K: Vector3 = Vector3::new(0.0, 0.0, -1.0);

fn whole<T: Scalar>(Triple(v): Triple<T::Part>) -> Triple<T> { Triple(v.map(T::whole)) }
fn parts<T: Scalar>(Triple(v): Triple<T>) -> Triple<T::Part> { Triple(v.map(T::part)) }

/// Whether Orekit's `equals` takes numbers for zero: with all their derivatives. For `Binary64` a zero with a sign is another number.
fn are_zero<T: Scalar>(numbers: &[T]) -> bool {
    let signed = TypeId::of::<T>() == TypeId::of::<f64>();
    numbers.iter().all(|x| x.is_zero() && !(signed && x.value().is_sign_negative()))
}

/// Towards the east as seen from the center; along y above a pole, if the satellite stays there.
fn east<T: Scalar>(p: Triple<T>, above_pole: bool) -> Triple<T> {
    let [x, y, _] = p.0;
    if above_pole { Triple([T::ZERO, T::ONE, T::ZERO]) } else { Triple([-y, x, T::ZERO]) }
}

impl Lof {
    /// Rotation from the inertial frame in which a satellite is at `place`. Its motion must define the axes, see [`Lof::is_defined`].
    pub fn field_rotation<T: Scalar>(self, place: &FieldPlace<T>) -> Result<FieldRotation<T>, Hipparchus> {
        let [x, y, _] = place.position.0;
        self.rotation_at(place, x.is_zero() && y.is_zero())
    }

    fn rotation_at<T: Scalar>(self, place: &FieldPlace<T>, above_pole: bool) -> Result<FieldRotation<T>, Hipparchus> {
        let (p, v, m) = (place.position, place.velocity, place.momentum());
        let (first, second, to) = match self.axes {
            Axes::Tnw => (v, m, [Vector3::PLUS_I, Vector3::PLUS_K]),
            Axes::Qsw | Axes::Lvlh => (p, m, [Vector3::PLUS_I, Vector3::PLUS_K]),
            Axes::LvlhCcsds | Axes::Vvlh => (p, m, [MINUS_K, MINUS_J]),
            Axes::Vnc => (v, m, [Vector3::PLUS_I, Vector3::PLUS_J]),
            Axes::Eqw => (Triple([-m.0[1], m.0[0], T::ZERO]), m, [Vector3::PLUS_I, Vector3::PLUS_K]),
            Axes::Ntw => (v, m, [Vector3::PLUS_J, Vector3::PLUS_K]),
            Axes::Enu => (p, east(p, above_pole), [Vector3::PLUS_K, Vector3::PLUS_I]),
            Axes::Ned => (p, east(p, above_pole), [MINUS_K, Vector3::PLUS_J]),
        };
        FieldRotation::aligning([first, second], to.map(Triple::fixed)).ok_or_else(|| Hipparchus::CannotNormalizeAZeroNormVector.into())
    }

    /// Change of frame from the inertial frame in which a satellite is at `place` to this one, centered on the satellite: `transformFromInertial`. An acceleration
    /// of zero, with all its derivatives, counts as unknown, see [`Lof::transform`]. The change back is the [`Chain::inverse`].
    pub fn field_transform<T: Scalar>(self, place: &FieldPlace<T>) -> Result<FieldTransform<T>, Hipparchus> {
        if self.inertial { return Ok(FieldTransform { place: FieldPlace::new(-place.position, Triple::ZERO), turn: FieldTurn::still(self.field_rotation(place)?) }); }
        let turn = if are_zero(&place.acceleration.0) {
            let rotation = self.field_rotation(place)?;
            FieldTurn::uniform(rotation, rotation.apply(place.momentum()).scale(place.position.norm_sq().inverse()))
        } else {
            let FieldPlace { position, velocity, acceleration } = *place;
            let moving: FieldPlace<Derivative2<T::Part>> = FieldPlace { position: parts(position), velocity: parts(velocity), acceleration: parts(acceleration) }.accelerating();
            let turn = FieldTurn::from(self.rotation_at(&moving, [position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2])))?);
            FieldTurn { rotation: FieldRotation(turn.rotation.0.map(T::whole)), rate: whole(turn.rate), acceleration: whole(turn.acceleration) }
        };
        Ok(FieldTransform::from(-*place).then(&turn.into()))
    }

    /// Rotation between two local orbital frames of one satellite.
    pub fn field_rotation_to<T: Scalar>(self, other: Self, place: &FieldPlace<T>) -> Result<FieldRotation<T>, Hipparchus> {
        if self == other { return Ok(FieldRotation::IDENTITY); }
        Ok(self.field_rotation(place)?.revert().compose(other.field_rotation(place)?, Convention::FrameTransform))
    }

    /// Change of frame between two local orbital frames of one satellite.
    pub fn field_transform_to<T: Scalar>(self, other: Self, place: &FieldPlace<T>) -> Result<FieldTransform<T>, Hipparchus> {
        if self == other { return Ok(FieldTransform::IDENTITY); }
        Ok(self.field_transform(place)?.inverse().then(&other.field_transform(place)?))
    }
}
