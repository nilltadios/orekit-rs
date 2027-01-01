//! What laws look at: frames, bodies and the satellite, none of which there need be.
use super::{Moving, Motion, State};
use crate::bodies::{BodyAxes, BodyFrame, Center, Ephemeris};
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
    pub(super) fn change<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> Option<T> { Some(self.tree.transform::<T>(from, to, date)).filter(|t| !t.is_undefined()) }

    /// Its rotation, computed alone.
    pub(super) fn axes(&self, from: Frame, to: Frame, date: Epoch) -> Option<Rotation> { Some(self.change::<StaticTransform>(from, to, date)?.rotation) }

    /// The change at a date that moves on.
    pub(super) fn moving_change(&self, from: Frame, to: Frame, date: Epoch) -> Option<FieldStaticTransform<Second>> {
        let date = FieldEpoch::from(date).shifted_by(Second { v: 0.0, d: 1.0, dd: 0.0 });
        self.moving.transform(from, to, &date).ok()
    }

    pub(super) fn state(&self, mover: &Moving<'_>, date: Epoch, to: Frame) -> Option<State> { known(mover.state(self.tree, to, date)) }

    /// The position alone.
    pub(super) fn place(&self, mover: &Moving<'_>, date: Epoch, to: Frame) -> Option<Vector3> { Some(mover.position(self.tree, to, date)).filter(|p| !p.x.is_nan()) }

    pub(super) fn mark(&self, mark: &Mark, date: Epoch, to: Frame) -> Option<State> { self.looking(mark, |mover| self.state(mover, date, to)) }
    pub(super) fn mark_place(&self, mark: &Mark, date: Epoch, to: Frame) -> Option<Vector3> { self.looking(mark, |mover| self.place(mover, date, to)) }

    fn looking<R>(&self, mark: &Mark, ask: impl FnOnce(&Moving<'_>) -> Option<R>) -> Option<R> {
        match mark {
            Mark::Body(center, frame) => ask(&Mover { frame: *frame, path: Track { ephemeris: self.ephemeris?, center: *center } }),
            Mark::Moving(mover) => ask(&**mover),
        }
    }

    /// Something given in one frame as it is in another; in the same one it stays as it is.
    pub(super) fn moved(&self, state: State, from: Frame, to: Frame, date: Epoch) -> Option<State> {
        if from == to { Some(state) } else { Some(self.change::<FullTransform>(from, to, date)?.apply(state.parts()).into()) }
    }

    /// The position alone.
    pub(super) fn moved_place(&self, place: Vector3, from: Frame, to: Frame, date: Epoch) -> Option<Vector3> {
        if from == to { Some(place) } else { Some(self.change::<StaticTransform>(from, to, date)?.position(place)) }
    }

    /// An attitude relative to one frame as that relative to another (`Attitude.withReferenceFrame`).
    pub fn turned(&self, attitude: Motion, from: Frame, to: Frame, date: Epoch) -> Option<Motion> {
        if from == to { Some(attitude) } else { Some(attitude.relative_to(self.change::<FullTransform>(to, from, date)?.turn)) }
    }

    /// The satellite in an inertial frame, if it has these axes: Orekit fails for one that has not, as straight up.
    pub(super) fn along(&self, axes: Lof, satellite: &Moving<'_>, inertial: Frame, date: Epoch) -> Option<State> {
        self.state(satellite, date, inertial).filter(|s| axes.is_defined(s.position, s.velocity))
    }

    /// The turn from a frame to local axes that are defined in an inertial one.
    pub(super) fn local(&self, axes: Lof, satellite: &Moving<'_>, inertial: Frame, date: Epoch, to: Frame) -> Option<Motion> {
        let s = self.along(axes, satellite, inertial, date)?;
        let axes = Some(axes.motion(s.position, s.velocity, s.acceleration)).filter(|m| !m.rotation.q0.is_nan())?;
        Some(axes.after(self.change::<FullTransform>(to, inertial, date)?.turn))
    }
}

fn known(state: [Vector3; 3]) -> Option<State> { if state[0].x.is_nan() { None } else { Some(state.into()) } }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn states_without_a_position() {
        let (v, some) = (Vector3::PLUS_I, Vector3::new(f64::NAN, 1.0, 2.0));
        assert!(known([some, v, v]).is_none() && known([v, some, v]).is_some());
    }
}
