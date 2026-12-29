//! Attitude laws at dates with derivatives, as the functions of `AttitudeProvider` for `FieldAbsoluteDate`.
use super::{Error, FieldAttitude, FieldPath};
use crate::coordinates::{FieldRotation, FieldTurn, StampedPlace, Triple};
use crate::frames::{Chain, FieldStaticTransform, FieldTransform, FieldTree, Frame, FrameError};
use crate::lof::Lof;
use crate::math::scalar::Scalar;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, FieldEpoch};

/// Where a satellite is at any date, in any frame (`FieldPVCoordinatesProvider`): a path that goes on by itself, or a propagator.
pub trait Whereabouts<T: Scalar> {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error>;
    /// The position alone, which can have other last digits.
    fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { Ok(self.stamped_at(tree, at, frame)?.place.position) }
    /// The position alone at a date without derivatives, which can have others again.
    fn plain_position_at(&self, tree: &FieldTree<'_, T>, date: Epoch, frame: Frame) -> Result<Vector3, Error> { Ok(self.position_at(tree, &date.into(), frame)?.plain()) }
}

impl<T: Scalar> Whereabouts<T> for FieldPath<T> {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> { Self::stamped_at(self, tree, at, frame) }
    fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { Self::position_at(self, tree, at, frame) }
}

/// Says how a satellite is turned.
pub trait FieldLaw<T: Scalar> {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error>;
    /// The attitude without its rate, which can have other last digits.
    fn rotation(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> {
        Ok(self.attitude(tree, path, at, frame)?.stamped.turn.rotation)
    }
}

/// Along the axes of a frame (`FrameAlignedProvider`). For a fixed rotation as seen from a frame, hang another frame below that one.
#[derive(Clone, Copy, Debug)]
pub struct AlongFrame(pub Frame);

impl<T: Scalar> FieldLaw<T> for AlongFrame {
    fn attitude(&self, tree: &FieldTree<'_, T>, _: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> { FieldAttitude::aligned(tree, self.0, at, frame) }
    fn rotation(&self, tree: &FieldTree<'_, T>, _: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> {
        Ok(tree.transform::<FieldStaticTransform<T>>(frame, self.0, at)?.rotation)
    }
}

/// Along local axes of the motion in an inertial frame, followed by a rotation (`LofOffset`, whose rotation this is and not the inverse one that its constructor takes the angles of).
#[derive(Clone, Copy, Debug)]
pub struct AlongPath { pub axes: Lof, pub offset: Rotation, pub inertial: Frame }

impl AlongPath {
    /// The axes at this place, and what comes before them.
    fn check<T: Scalar>(&self, tree: &FieldTree<'_, T>) -> Result<(), Error> {
        if tree.plain().is_inertial(self.inertial) { Ok(()) } else { Err(FrameError::NotInertial(tree.plain().name(self.inertial).into()).into()) }
    }
}

impl<T: Scalar> FieldLaw<T> for AlongPath {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> {
        self.check(tree)?;
        let place = path.stamped_at(tree, at, self.inertial)?.place;
        let axes = self.axes.field_transform(&place).ok_or(Error::Attitude)?;
        let FieldTurn { rotation, rate, acceleration } = tree.transform::<FieldTransform<T>>(frame, self.inertial, at)?.then(&axes).turn;
        let turn = FieldTurn { rotation: rotation.turned_by(self.offset), rate: self.offset.apply_to(rate), acceleration: self.offset.apply_to(acceleration) };
        Ok(FieldAttitude { frame, stamped: turn.at(*at) })
    }
    fn rotation(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> {
        self.check(tree)?;
        let axes = self.axes.field_rotation(&path.stamped_at(tree, at, self.inertial)?.place).ok_or(Error::Attitude)?;
        let turned = tree.transform::<FieldStaticTransform<T>>(frame, self.inertial, at)?.rotation;
        Ok(turned.compose(axes, Convention::FrameTransform).turned_by(self.offset))
    }
}
