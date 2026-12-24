//! How a spacecraft without an orbit is oriented: attitude laws that refer to another frame than that of the motion.
use crate::attitude::{central, pointing, towards_moving, Attitude};
use crate::bodies::{Body, BodyFrame, Detail, Ephemeris, Moment};
use crate::events::Frame;
use crate::ellipsoid::Geodetic;
use crate::frames::{between, Chain, FullTransform, Spin, StaticTransform, Transform};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;

/// The frame of a motion and the inertial one in which attitude laws are given.
#[derive(Clone, Copy)]
pub struct Seen<'a> { pub(super) ephemeris: &'a Ephemeris, pub(super) frame: BodyFrame, pub(super) laws: BodyFrame }

/// The frames of bodies, and the one of a spacecraft with constant axes, which hangs below that of the laws.
#[derive(Clone, Copy, PartialEq)]
enum Node { Body(BodyFrame), Spacecraft }

impl Seen<'_> {
    /// The frame of the motion, for detectors.
    pub(crate) fn own(&self) -> Frame { if self.frame == BodyFrame::GCRF { Frame::Gcrf } else { Frame::Of(self.frame) } }

    /// Position of a body in the frame of the motion.
    pub(crate) fn body(&self, body: Body, date: Epoch) -> Vector3 { self.ephemeris.position_in(body.into(), self.frame, Moment::new(date)) }

    /// The same with its rate, for frames along the axes of ICRF.
    pub(crate) fn body_varied(&self, body: Body, at: Moment) -> (Vector3, Vector3) {
        self.ephemeris.varied_in(body.into(), self.frame, at)
    }

    /// Whether the motion is in this frame.
    pub(crate) fn within(&self, frame: BodyFrame) -> bool { self.frame == frame }

    /// From the frame of the motion to another one.
    pub(crate) fn to(&self, frame: BodyFrame, date: Epoch) -> StaticTransform { self.ephemeris.static_transform(self.frame, frame, Moment::new(date)) }

    /// Whether a law can be used with these frames.
    pub(crate) fn fits(&self, law: &Attitude) -> bool {
        match law {
            Attitude::Fixed(_) => true,
            Attitude::Local(..) => self.laws.is_inertial(),
            Attitude::Nadir(_) | Attitude::Centre(_) => self.laws == BodyFrame::GCRF,
        }
    }

    /// Whether the laws need no other frames, so that they can be used as if the motion was in GCRF.
    pub(super) fn same(&self) -> bool { self.frame == self.laws }

    /// To the frame of the laws. Orekit composes accelerations too, and rounds velocities in another way without them.
    fn whole(&self, at: Moment) -> Transform { self.ephemeris.full_transform(self.frame, self.laws, at).into() }

    /// To the frame of the laws, and the rotation there as it comes with its rate or alone.
    pub(super) fn to_laws(&self, date: Epoch, with_rate: bool) -> (Transform, Rotation) {
        let whole = self.whole(Moment::new(date));
        (whole, if with_rate { whole.spin.rotation } else { self.ephemeris.static_transform(self.frame, self.laws, Moment::new(date)).rotation })
    }

    /// To constant axes. Orekit puts the changes of frame together in the order of the tree.
    fn constant<T: Detail>(&self, q: Rotation, at: Moment) -> T {
        let parent = |n: Node| match n { Node::Body(f) => f.parent().map(Node::Body), Node::Spacecraft => Some(Node::Body(self.laws)) };
        between(Node::Body(self.frame), Node::Spacecraft, parent, |n| match n {
            Node::Body(f) => T::step(self.ephemeris, f, at),
            Node::Spacecraft => FullTransform::from(StaticTransform { translation: Vector3::ZERO, rotation: q }).into(),
        })
    }

    /// Rotation from the frame of the motion to the spacecraft at a state. `to_earth` leads from GCRF to the Earth-fixed frame.
    pub(crate) fn rotation(&self, law: &Attitude, date: Epoch, p: Vector3, v: Vector3, to_earth: impl FnOnce() -> Rotation) -> Rotation {
        if self.same() { return law.rotation(p, v, to_earth); }
        let at = Moment::new(date);
        if let Attitude::Fixed(q) = law { return self.constant::<StaticTransform>(*q, at).rotation; }
        let change = self.ephemeris.static_transform(self.frame, self.laws, at);
        let (place, v) = self.whole(at).position_velocity(p, v);
        match law {
            Attitude::Fixed(q) => *q,
            Attitude::Local(axes, offset) => change.rotation.compose(axes.rotation(place, v), Convention::FrameTransform).compose(*offset, Convention::FrameTransform),
            Attitude::Nadir(earth) => {
                // the position alone comes from another change of frame than that with the velocity
                let q = to_earth();
                let below = earth.position(&Geodetic { altitude: 0.0, ..earth.geodetic(q.apply(change.position(p))) });
                pointing(q.apply_inverse(below), place, v).compose(change.rotation, Convention::VectorOperator)
            }
            Attitude::Centre(earth) => {
                let q = to_earth();
                let fixed = change.then(&StaticTransform { translation: Vector3::ZERO, rotation: q });
                pointing(q.apply_inverse(central(earth, fixed.position(p))), place, v).compose(change.rotation, Convention::VectorOperator)
            }
        }
    }

    /// The same as Orekit computes it together with its rate. The first rotation to the Earth-fixed frame is as it comes with derivatives.
    pub(crate) fn rotation_with_rate(&self, law: &Attitude, date: Epoch, p: Vector3, v: Vector3, [to_earth, to_centre]: [&dyn Fn() -> Rotation; 2]) -> Rotation {
        if self.same() { return law.rotation_with_rate(p, v, [to_earth, to_centre]); }
        let at = Moment::new(date);
        if let Attitude::Fixed(q) = law { return Transform::from(self.constant::<FullTransform>(*q, at)).spin.rotation; }
        let change = self.whole(at);
        let (place, v) = change.position_velocity(p, v);
        let turn = change.spin.rotation;
        match law {
            Attitude::Fixed(q) => *q,
            Attitude::Local(axes, offset) => offset.compose(turn.compose(axes.rotation(place, v), Convention::FrameTransform), Convention::VectorOperator),
            Attitude::Nadir(_) => law.rotation_with_rate(place, v, [to_earth, to_centre]).compose(turn, Convention::VectorOperator),
            Attitude::Centre(earth) => {
                let q = to_centre();
                let fixed = change.then(&Spin { rotation: q, rate: Vector3::ZERO }.into());
                towards_moving(q.apply_inverse(central(earth, fixed.position(p))), place, v).compose(turn, Convention::VectorOperator)
            }
        }
    }
}
