//! Positions, motions and orbits with derivatives that are given in one frame of a tree and wanted in another.
use super::field::{FieldLevel, FieldTree};
use super::{Frame, FrameError};
use crate::coordinates::{FieldAbsolute, FieldPlace, StampedPlace, Triple};
use crate::frames::heap::{apart, boxed, boxed_some};
use crate::frames::{FieldKinematicTransform, FieldStaticTransform, FieldTransform};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::time::FieldEpoch;

impl<T: Scalar> FieldTree<'_, T> {
    /// Whether Orekit's change of frame leaves what it gets as it is, even the signs of zeros: from a frame to itself, but not at a date without derivatives, where
    /// the change is that of [`super::Tree::transform`].
    pub(crate) fn leaves(&self, from: Frame, to: Frame, date: &FieldEpoch<T>) -> bool { from == to && (!date.has_zero_field() || self.plain().peer(from) == Some(to)) }

    /// A change of frame, or none if Orekit leaves everything as it is.
    pub(crate) fn change<L: FieldLevel<T>>(&self, from: Frame, to: Frame, date: &FieldEpoch<T>) -> Result<Option<L>, FrameError> { if self.leaves(from, to, date) { Ok(None) } else { self.transform(from, to, date).map(Some) } }

    /// A position, by the [`FieldStaticTransform`].
    pub fn position(&self, from: Frame, to: Frame, date: &FieldEpoch<T>, p: Triple<T>) -> Result<Triple<T>, FrameError> {
        if self.leaves(from, to, date) { return Ok(p); }
        self.transform_boxed::<FieldStaticTransform<T>>(from, to, date).map(|t| apart(|| t.position(p)))
    }

    /// Position and velocity, by the [`FieldKinematicTransform`]; the last digits of the position can differ from [`FieldTree::position`].
    pub fn position_velocity(&self, from: Frame, to: Frame, date: &FieldEpoch<T>, p: Triple<T>, v: Triple<T>) -> Result<(Triple<T>, Triple<T>), FrameError> {
        if self.leaves(from, to, date) { return Ok((p, v)); }
        self.transform_boxed::<FieldKinematicTransform<T>>(from, to, date).map(|t| apart(|| t.position_velocity(p, v)))
    }

    /// Position, velocity and acceleration, by the [`FieldTransform`].
    pub fn state(&self, from: Frame, to: Frame, date: &FieldEpoch<T>, place: FieldPlace<T>) -> Result<FieldPlace<T>, FrameError> {
        if self.leaves(from, to, date) { return Ok(place); }
        self.transform_boxed::<FieldTransform<T>>(from, to, date).map(|t| apart(|| t.apply(place)))
    }

    /// The place `stamped` in another frame; in its own one it stays as it is, whatever the date.
    pub(super) fn moved(&self, mut stamped: Box<StampedPlace<T>>, from: Frame, to: Frame) -> Result<Box<StampedPlace<T>>, FrameError> {
        if from == to || self.leaves(from, to, &stamped.at) { return Ok(stamped); }
        let change = self.transform_boxed::<FieldTransform<T>>(from, to, &stamped.at)?;
        apart(|| stamped.place = change.apply(stamped.place));
        Ok(stamped)
    }

    /// A place that knows its frame, at its own date in the frame `to`.
    pub fn place(&self, place: &FieldAbsolute<T>, to: Frame) -> Result<StampedPlace<T>, FrameError> { self.moved(boxed(|| place.stamped), place.frame, to).map(|p| *p) }

    /// The same at another date.
    pub fn place_at(&self, place: &FieldAbsolute<T>, date: &FieldEpoch<T>, to: Frame) -> Result<StampedPlace<T>, FrameError> { self.moved(boxed(|| place.place_at(date)), place.frame, to).map(|p| *p) }

    /// The position at another date in the frame `to`. Orekit has an error here: `FieldAbsolutePVCoordinates.getPosition` stays in the frame of the place.
    pub fn position_at(&self, place: &FieldAbsolute<T>, date: &FieldEpoch<T>, to: Frame) -> Result<Triple<T>, FrameError> {
        let position = place.position_at(date);
        if place.frame == to { Ok(position) } else { self.position(place.frame, to, date, position) }
    }

    /// The place of a satellite on an orbit that is given in the frame `from`.
    pub fn orbit_place(&self, orbit: &FieldOrbit<T>, from: Frame, to: Frame) -> Result<StampedPlace<T>, FrameError> { self.moved(boxed_some(|| orbit.stamped().ok()).ok_or(FrameError::NoOrbit)?, from, to).map(|p| *p) }

    /// Its velocity alone, which can have other last digits.
    pub fn orbit_velocity(&self, orbit: &FieldOrbit<T>, from: Frame, to: Frame) -> Result<Triple<T>, FrameError> {
        let place = orbit.place().ok().ok_or(FrameError::NoOrbit)?;
        if from == to { return Ok(place.velocity); }
        Ok(self.position_velocity(from, to, &orbit.at, place.position, place.velocity)?.1)
    }

    /// The place at another date.
    pub fn orbit_place_at(&self, orbit: &FieldOrbit<T>, from: Frame, date: &FieldEpoch<T>, to: Frame) -> Result<StampedPlace<T>, FrameError> {
        self.orbit_place_at_boxed(orbit, from, date, to).map(|p| *p)
    }
    pub(super) fn orbit_place_at_boxed(&self, orbit: &FieldOrbit<T>, from: Frame, date: &FieldEpoch<T>, to: Frame) -> Result<Box<StampedPlace<T>>, FrameError> {
        self.moved(boxed_some(|| orbit.place_at(date).ok()).ok_or(FrameError::NoOrbit)?, from, to)
    }

    /// The velocity alone at another date. As in Orekit the change of frame is that at the date of the orbit (F293).
    pub fn orbit_velocity_at(&self, orbit: &FieldOrbit<T>, from: Frame, date: &FieldEpoch<T>, to: Frame) -> Result<Triple<T>, FrameError> {
        let place = self.orbit_place_at(orbit, from, date, from)?.place;
        if from == to { return Ok(place.velocity); }
        Ok(self.position_velocity(from, to, &orbit.at, place.position, place.velocity)?.1)
    }

    /// The position at another date, or at that of the orbit; it can have other last digits than the place.
    pub fn orbit_position_at(&self, orbit: &FieldOrbit<T>, from: Frame, date: &FieldEpoch<T>, to: Frame) -> Result<Triple<T>, FrameError> {
        self.position(from, to, date, apart(|| orbit.ahead_at(date)).ok().ok_or(FrameError::NoOrbit)?)
    }

    /// An orbit with the same kind of elements in another inertial frame: the counterpart of `FieldOrbit.inFrame`. As in Orekit the new one is made from position and
    /// velocity, even in the same frame, and has an acceleration of its own only if other forces than the central attraction act. Both frames must be inertial.
    pub fn orbit(&self, orbit: &FieldOrbit<T>, from: Frame, to: Frame) -> Result<FieldOrbit<T>, FrameError> {
        let tree = self.plain();
        if let Some(turning) = [from, to].into_iter().find(|&f| !tree.is_inertial(f)) { return Err(FrameError::NotInertial(tree.name(turning).into())); }
        let place = orbit.place().ok().ok_or(FrameError::NoOrbit)?;
        let place = if !orbit.forced {
            let (p, v) = self.position_velocity(from, to, &orbit.at, place.position, place.velocity)?;
            FieldPlace::new(p, v)
        } else if from == to { place } else { self.state(from, to, &orbit.at, place)? };
        orbit.remade(place).ok().ok_or(FrameError::NoOrbit)
    }
}
