//! The motion of a body in any frame of a tree.
use super::{Frame, FullTransform, Tree, Way};
use crate::bodies::{BodyAxes, BodyFrame, Center, Detail, Ephemeris, Moment};
use crate::frames::transform::between;
use crate::math::Vector3;
use crate::time::Epoch;

/// A frame of the tree, or one of the ephemeris, which need not hang in the tree.
#[derive(Clone, Copy, PartialEq)]
enum Place { Tree(Frame), Body(BodyFrame) }

/// The axes of GCRF around a center.
fn axes(center: Center) -> BodyFrame { BodyFrame::new(center, BodyAxes::Icrf) }

impl Tree<'_> {
    fn whose(&self, frame: Frame) -> Place {
        match self.node(frame).way { _ if frame == Self::GCRF => Place::Body(BodyFrame::GCRF), Way::Body(_, f) => Place::Body(f), _ => Place::Tree(frame) }
    }

    /// Position, velocity and acceleration of a body or a barycenter in a frame: the counterpart of `JPLCelestialBody.getPVCoordinates`. As there one change of frame leads from
    /// where the ephemeris has its origin to the wanted frame; the last digits differ from a way over GCRF.
    pub fn center(&self, ephemeris: &Ephemeris, center: Center, frame: Frame, date: Epoch) -> [Vector3; 3] {
        let at = Moment::new(date);
        let origin = Place::Body(axes(center.parent()));
        let to = self.whose(frame);
        let above = |place| match place { Place::Tree(f) => self.parent(f).map(|f| self.whose(f)), Place::Body(f) => f.parent().map(Place::Body) };
        let state = ephemeris.leg(center, at);
        if origin == to { return state; }
        between::<_, FullTransform>(origin, to, above, |place| match place { Place::Tree(f) => self.step(f, date), Place::Body(f) => Detail::step(ephemeris, f, at) }).apply(state)
    }
}
