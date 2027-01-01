//! What laws look at: frames, bodies and the satellite, none of which there need be.
use super::{Moving, Motion, State};
use crate::attitude::{no_axes, no_body};
use crate::bodies::{BodyAxes, BodyFrame, Center, Ephemeris};
use crate::errors::Error;
use crate::frames::{FieldProvider, FieldStaticTransform, FieldTree, Frame, FullTransform, Level, Mover, Path, StaticTransform, Track, Tree};
use crate::lof::Lof;
use crate::math::scalar::Derivative2;
use crate::math::second::Second;
use crate::math::{Rotation, Vector3};
use crate::time::{Epoch, FieldEpoch};
use std::sync::Arc;

/// Frames and bodies for [`Framed`](super::Framed) laws. It remembers what interpolated frames need for dates with derivatives, so its answers can depend on the
/// dates asked for before, as Orekit's do.
pub struct Sky<'s> { pub tree: &'s Tree<'s>, moving: FieldTree<'s, Second>, ephemeris: Option<&'s Ephemeris> }

/// Something at which a satellite can look.
#[derive(Clone)]
pub enum Mark {
    /// A body of the ephemeris, whose motion is known in a frame of the tree; made by [`Mark::body`].
    Body(Center, Frame),
    /// Anything else that moves.
    Moving(Arc<Mover<dyn Path + Send + Sync>>),
}

impl Mark {
    /// A body or a barycenter, with the frames above it.
    pub fn body<'a>(tree: &mut Tree<'a>, ephemeris: &'a Ephemeris, center: Center) -> Self {
        Self::Body(center, tree.body(ephemeris, BodyFrame::new(center.parent(), BodyAxes::Icrf)))
    }

    /// Something that moves along a path in some frame.
    pub fn moving(mover: Mover<impl Path + Send + Sync + 'static>) -> Self { Self::Moving(Arc::new(mover)) }
}

impl<'s> Sky<'s> {
    pub fn new(tree: &'s Tree<'_>) -> Self { let moving = FieldTree::new(tree); Self { tree: moving.plain(), moving, ephemeris: None } }

    /// With the ephemeris for the laws that look at bodies.
    pub fn with(self, ephemeris: &'s Ephemeris) -> Self { Self { ephemeris: Some(ephemeris), ..self } }

    /// Says how a frame that hangs by something of the user changes at dates with derivatives, see [`FieldTree::give`]. Only laws that look straight down need this.
    pub fn give(&mut self, frame: Frame, provider: impl FieldProvider<Derivative2<f64>> + 's) { self.moving.give(frame, provider); }

    /// The change from one frame to another, if both are defined.
    pub(super) fn change<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> Result<T, Error> {
        let change = self.tree.transform::<T>(from, to, date);
        if change.is_undefined() { Err(undefined()) } else { Ok(change) }
    }

    /// Its rotation, computed alone.
    pub(super) fn axes(&self, from: Frame, to: Frame, date: Epoch) -> Result<Rotation, Error> { Ok(self.change::<StaticTransform>(from, to, date)?.rotation) }

    /// The change at a date that moves on.
    pub(super) fn moving_change(&self, from: Frame, to: Frame, date: Epoch) -> Result<FieldStaticTransform<Second>, Error> {
        let date = FieldEpoch::from(date).shifted_by(Second { v: 0.0, d: 1.0, dd: 0.0 });
        self.moving.transform(from, to, &date)
    }

    pub(super) fn state(&self, mover: &Moving<'_>, date: Epoch, to: Frame) -> Result<State, Error> { known(mover.state(self.tree, to, date)) }

    /// The position alone.
    pub(super) fn place(&self, mover: &Moving<'_>, date: Epoch, to: Frame) -> Result<Vector3, Error> {
        let p = mover.position(self.tree, to, date);
        if p.x.is_nan() { Err(nowhere()) } else { Ok(p) }
    }

    pub(super) fn mark(&self, mark: &Mark, date: Epoch, to: Frame) -> Result<State, Error> { self.looking(mark, |mover| self.state(mover, date, to)) }
    pub(super) fn mark_place(&self, mark: &Mark, date: Epoch, to: Frame) -> Result<Vector3, Error> { self.looking(mark, |mover| self.place(mover, date, to)) }

    fn looking<R>(&self, mark: &Mark, ask: impl FnOnce(&Moving<'_>) -> Result<R, Error>) -> Result<R, Error> {
        match mark {
            Mark::Body(center, frame) => ask(&Mover { frame: *frame, path: Track { ephemeris: self.ephemeris.ok_or_else(no_body)?, center: *center } }),
            Mark::Moving(mover) => ask(&**mover),
        }
    }

    /// Something given in one frame as it is in another; in the same one it stays as it is.
    pub(super) fn moved(&self, state: State, from: Frame, to: Frame, date: Epoch) -> Result<State, Error> {
        if from == to { Ok(state) } else { Ok(self.change::<FullTransform>(from, to, date)?.apply(state.parts()).into()) }
    }

    /// The position alone.
    pub(super) fn moved_place(&self, place: Vector3, from: Frame, to: Frame, date: Epoch) -> Result<Vector3, Error> {
        if from == to { Ok(place) } else { Ok(self.change::<StaticTransform>(from, to, date)?.position(place)) }
    }

    /// An attitude relative to one frame as that relative to another (`Attitude.withReferenceFrame`).
    pub fn turned(&self, attitude: Motion, from: Frame, to: Frame, date: Epoch) -> Result<Motion, Error> {
        if from == to { Ok(attitude) } else { Ok(attitude.relative_to(self.change::<FullTransform>(to, from, date)?.turn)) }
    }

    /// The satellite in an inertial frame, if it has these axes: Orekit fails for one that has not, as straight up.
    pub(super) fn along(&self, axes: Lof, satellite: &Moving<'_>, inertial: Frame, date: Epoch) -> Result<State, Error> {
        let s = self.state(satellite, date, inertial)?;
        if axes.is_defined(s.position, s.velocity) { Ok(s) } else { Err(no_axes()) }
    }

    /// The turn from a frame to local axes that are defined in an inertial one.
    pub(super) fn local(&self, axes: Lof, satellite: &Moving<'_>, inertial: Frame, date: Epoch, to: Frame) -> Result<Motion, Error> {
        let s = self.along(axes, satellite, inertial, date)?;
        let axes = super::certain(axes.motion(s.position, s.velocity, s.acceleration))?;
        Ok(axes.after(self.change::<FullTransform>(to, inertial, date)?.turn))
    }
}

#[cold]
fn undefined() -> Error { Error::told("there is no change from one frame to the other") }

#[cold]
fn nowhere() -> Error { Error::told("something is nowhere at this date") }

fn known(state: [Vector3; 3]) -> Result<State, Error> { if state[0].x.is_nan() { Err(nowhere()) } else { Ok(state.into()) } }
