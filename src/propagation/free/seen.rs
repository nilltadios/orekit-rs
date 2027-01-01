//! The frame of a propagation, if it is not GCRF around the Earth: how forces, attitude laws and detectors find their way from there.
//!
//! Orekit's changes between the same two frames differ in their last digits by their kind, their direction and the way through the tree, so
//! there is one function here for each way that Orekit goes. `docs/PORTING.md` lists them.
use crate::attitude::{central, pointing, towards_moving, Attitude};
use crate::bodies::{Body, BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::errors::Error;
use crate::events;
use crate::forces::{Force, Place};
use crate::frames::{between, Chain, Frame, FullTransform, Level, Spin, StaticTransform, Transform, Tree};
use crate::ground::Station;
use crate::math::gradient::Gradient;
use crate::math::{Convention, Rotation, Vector3};
use crate::propagation::Forces;
use crate::time::{Epoch, FieldEpoch};

/// The frame of a motion, the inertial one in which attitude laws are given and the one that is fixed to the central body.
#[derive(Clone, Copy)]
pub struct Seen<'a> { world: World<'a>, frame: Node, laws: Node, ground: Node }

/// The frames that there are.
#[derive(Clone, Copy)]
enum World<'a> { Bodies(&'a Ephemeris), Tree(&'a Tree<'a>, Option<Known<'a>>, Frame) }

/// An ephemeris with the frames of a tree that it needs: along ICRF at the barycentres of the Earth and the Moon and of the solar system, and the
/// one that turns with the Moon; `icrf` is the first pseudo-inertial one there.
#[derive(Clone, Copy)]
struct Known<'a> { ephemeris: &'a Ephemeris, earth_moon: Frame, solar_system: Frame, moon: Frame, icrf: Frame }

/// A frame of the world, or one that hangs there for a propagation alone.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Node {
    Body(BodyFrame), Tree(Frame),
    /// Fixed to the Earth and right below GCRF.
    Earth,
    /// See [`Leaf`].
    Leaf(usize),
}

/// A frame below another one that is of use only once.
type Leaf = (Node, StaticTransform);

/// The frames of a tree that matter to a propagation. To find them can add some to the tree, which after that only has to be asked.
#[derive(Clone, Copy)]
pub struct Places<'a> { frame: Frame, laws: Frame, ground: Option<Frame>, known: Option<Known<'a>>, teme: Frame }

impl<'a> Places<'a> {
    /// The frame of the states.
    pub(super) fn frame(&self) -> Frame { self.frame }

    /// For states in `frame`, where attitude laws are given too. Without an ephemeris there are no other bodies.
    pub fn new(tree: &mut Tree<'a>, frame: Frame, ephemeris: Option<&'a Ephemeris>) -> Self {
        let known = ephemeris.map(|ephemeris| {
            let [earth_moon, solar_system, moon, icrf] = [(Center::EarthMoon, BodyAxes::Icrf), (Center::SolarSystem, BodyAxes::Icrf), (Center::Moon, BodyAxes::Fixed), (Center::SolarSystem, BodyAxes::Equator)].map(|(c, a)| tree.body(ephemeris, BodyFrame::new(c, a)));
            Known { ephemeris, earth_moon, solar_system, moon, icrf }
        });
        Self { frame, laws: frame, ground: None, known, teme: tree.teme() }
    }
    /// The frame in which attitude laws are given.
    pub fn with_laws(self, laws: Frame) -> Self { Self { laws, ..self } }
    /// The frame that is fixed to the central body. If there is none, it is that of the Earth, right below GCRF and turned by the data that each force has.
    pub fn around(self, ground: Frame) -> Self { Self { ground: Some(ground), ..self } }
}

impl<'a> Seen<'a> {
    /// With another frame of a body for the laws.
    pub(super) fn with_laws(self, laws: BodyFrame) -> Result<Self, Error> { if self.in_tree() { Err(Error::refused("a tree has the frame of the laws from the start")) } else { Ok(Self { laws: Node::Body(laws), ..self }) } }

    /// Among the frames of bodies, near the Earth or without a central body.
    pub(super) fn of_bodies(ephemeris: &'a Ephemeris, frame: BodyFrame, laws: BodyFrame) -> Self {
        Self { world: World::Bodies(ephemeris), frame: Node::Body(frame), laws: Node::Body(laws), ground: Node::Earth }
    }

    /// Among the frames of a tree.
    pub fn among(tree: &'a Tree<'a>, places: Places<'a>) -> Self {
        Self { world: World::Tree(tree, places.known, places.teme), frame: Node::Tree(places.frame), laws: Node::Tree(places.laws), ground: places.ground.map_or(Node::Earth, Node::Tree) }
    }
}

impl Seen<'_> {
    fn is_inertial(&self, node: Node) -> bool {
        match (node, self.world) {
            (Node::Body(f), _) => f.is_inertial(),
            (Node::Tree(f), World::Tree(tree, ..)) => tree.is_inertial(f),
            _ => false,
        }
    }
    /// Whether there can be an orbit in the frame of the motion.
    pub fn has_orbits(&self) -> bool { self.is_inertial(self.frame) }
    /// Whether it is among the frames of a tree.
    pub(crate) fn in_tree(&self) -> bool { matches!(self.world, World::Tree(..)) }
    /// Whether what is fixed to the ground turns by the orientation of the Earth that a force has.
    pub(crate) fn needs_earth(&self) -> bool { self.ground == Node::Earth }

    /// The frame of the motion, for detectors.
    pub(crate) fn own(&self) -> events::Frame {
        match self.frame { Node::Body(BodyFrame::GCRF) => events::Frame::Gcrf, Node::Body(f) => events::Frame::Of(f), Node::Tree(f) => events::Frame::Tree(f), _ => events::Frame::Own }
    }

    fn gcrf(&self) -> Node { match self.world { World::Bodies(_) => Node::Body(BodyFrame::GCRF), World::Tree(..) => Node::Tree(Tree::GCRF) } }

    /// The frame of a body: in a tree the one there, or if there is none, one below those that are.
    fn placed(&self, frame: BodyFrame) -> Node { if let World::Tree(tree, ..) = self.world && let Some(f) = tree.find_body(frame) { Node::Tree(f) } else { Node::Body(frame) } }

    /// The change between two frames. `earth` leads from GCRF to the Earth-fixed axes, if the way goes there.
    fn way<T: Level>(&self, from: Node, to: Node, date: Epoch, earth: Spin, leaves: &[Leaf]) -> T {
        let above = |n: Node| match (n, self.world) {
            (Node::Body(f), _) => f.parent().map(|f| self.placed(f)),
            (Node::Tree(f), World::Tree(tree, ..)) => tree.parent(f).map(Node::Tree),
            (Node::Tree(_), _) => None,
            (Node::Earth, _) => Some(self.gcrf()),
            (Node::Leaf(i), _) => Some(leaves[i].0),
        };
        let other = |n: Node| match (n, self.world) { (Node::Leaf(i), _) => T::from(leaves[i].1.into()), (Node::Body(f), World::Tree(_, Some(known), _)) => T::step(known.ephemeris, f, Moment::new(date)), _ => T::from(FullTransform { turn: Motion::uniform(earth.rotation, earth.rate), ..FullTransform::IDENTITY }) };
        match self.world {
            World::Bodies(ephemeris) => {
                let at = Moment::new(date);
                between(from, to, above, |n| if let Node::Body(f) = n { T::step(ephemeris, f, at) } else { other(n) })
            }
            World::Tree(tree, ..) => {
                if let (Node::Tree(a), Node::Tree(b)) = (from, to) { return tree.transform(a, b, date); }
                let end = |n: Node| { let mut n = n; loop { match n { Node::Tree(f) => return f, _ => n = above(n).unwrap_or(self.gcrf()) } } };
                let step = tree.steps::<T>(end(from), end(to), date);
                between(from, to, above, |n| if let Node::Tree(f) = n { step(f) } else { other(n) })
            }
        }
    }

    /// Where Orekit knows a center: a frame along ICRF, and position, velocity and acceleration there.
    fn whereabouts(&self, center: Center, date: Epoch) -> Option<(Node, [Vector3; 3])> {
        let at = Moment::new(date);
        Some(match self.world {
            World::Bodies(ephemeris) => { let (parent, state) = ephemeris.known(center, at); (Node::Body(BodyFrame::new(parent, BodyAxes::Icrf)), state) }
            World::Tree(_, known, _) => {
                let known = known?;
                let (parent, state) = known.ephemeris.known(center, at);
                (Node::Tree(match parent { Center::EarthMoon => known.earth_moon, Center::SolarSystem => known.solar_system, _ => Tree::GCRF }), state)
            }
        })
    }

    /// Position of a center in some frame (`getPosition`); not a number without an ephemeris.
    fn position(&self, center: Center, to: Node, date: Epoch, earth: Spin, leaves: &[Leaf]) -> Vector3 {
        self.whereabouts(center, date).map_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN), |(from, state)| self.way::<StaticTransform>(from, to, date, earth, leaves).position(state[0]))
    }

    /// From ICRF at the barycentre of the solar system to the frame of the motion, for what falls in it.
    pub(crate) fn from_icrf(&self, date: Epoch) -> Option<FullTransform> {
        let World::Tree(_, Some(known), _) = self.world else { return None };
        Some(self.way(Node::Tree(known.icrf), self.frame, date, Spin::IDENTITY, &[]))
    }

    /// Position of a body in the frame of the motion.
    pub(crate) fn body(&self, body: impl Into<Center>, date: Epoch) -> Vector3 { self.position(body.into(), self.frame, date, Spin::IDENTITY, &[]) }

    /// The same with its rate, for frames of bodies.
    pub(crate) fn body_varied(&self, body: Body, date: Epoch) -> (Vector3, Vector3) {
        let nowhere = (Vector3::new(f64::NAN, f64::NAN, f64::NAN), Vector3::ZERO);
        let (World::Bodies(ephemeris), Node::Body(frame)) = (self.world, self.frame) else { return nowhere };
        if frame.is_still() { return ephemeris.varied_in(body.into(), frame, Moment::new(date)); }
        let of = |part: fn(Gradient<1>) -> f64, p: [Gradient<1>; 3]| { let [x, y, z] = p.map(part); Vector3::new(x, y, z) };
        ephemeris.field_position_in(body.into(), frame, &FieldEpoch { date, shift: Gradient::variable(0, 0.0) }).map_or(nowhere, |p| (of(|x| x.v, p.0), of(|x| x.d[0], p.0)))
    }

    /// A frame that a detector looks at, in a tree; none if it is not named by that.
    fn node(&self, frame: events::Frame) -> Option<Node> {
        let World::Tree(_, known, teme) = self.world else { return None };
        Some(match frame {
            events::Frame::Own => self.frame,
            events::Frame::Tree(f) => Node::Tree(f),
            events::Frame::Gcrf => Node::Tree(Tree::GCRF),
            events::Frame::Teme => Node::Tree(teme),
            events::Frame::Itrf => self.ground,
            events::Frame::Moon => Node::Tree(known?.moon),
            events::Frame::Of(f) if known.is_some() => self.placed(f),
            _ => return None,
        })
    }
    /// The change between two frames for a detector.
    pub(crate) fn between<T: Level>(&self, [from, to]: [events::Frame; 2], date: Epoch, earth: Spin) -> Option<T> { Some(self.way(self.node(from)?, self.node(to)?, date, earth, &[])) }
    /// The change to a station from another frame, or back.
    pub(crate) fn station<T: Level>(&self, station: &Station, frame: events::Frame, back: bool, date: Epoch, earth: Spin) -> Option<T> {
        let (frame, at) = (self.node(frame)?, Node::Leaf(0));
        let [from, to] = if back { [at, frame] } else { [frame, at] };
        Some(self.way(from, to, date, earth, &[(self.ground, StaticTransform { translation: station.offset, rotation: station.rotation })]))
    }
    /// The same as [`Self::body`]; `at` is the date with its reading that bodies share.
    pub(super) fn body_at(&self, center: Center, date: Epoch, at: Moment) -> Vector3 {
        if let (World::Bodies(ephemeris), Node::Body(frame)) = (self.world, self.frame) { ephemeris.position_in(center, frame, at) } else { self.body(center, date) }
    }
    /// Why there is no way from the frame of a body to that of the motion at a date, if the ephemeris is the reason.
    #[cold]
    pub(super) fn missing(&self, from: BodyFrame, date: Epoch) -> Option<Error> {
        let at = Moment::new(date);
        let ephemeris = match self.world { World::Bodies(ephemeris) => ephemeris, World::Tree(_, known, _) => known?.ephemeris };
        let own = if let Node::Body(frame) = self.frame { Some(frame) } else { None };
        std::iter::once(from).chain(own).find_map(|frame| ephemeris.fault_of(frame, at))
    }
    /// Position, velocity and acceleration of a center in the frame of the motion.
    pub(super) fn state(&self, center: Center, date: Epoch, at: Moment) -> [Vector3; 3] {
        if let (World::Bodies(ephemeris), Node::Body(frame)) = (self.world, self.frame) { return ephemeris.state_in(center, frame, at); }
        self.whereabouts(center, date).map_or([Vector3::new(f64::NAN, f64::NAN, f64::NAN); 3], |(from, state)| if from == self.frame { state } else { self.way::<FullTransform>(from, self.frame, date, Spin::IDENTITY, &[]).apply(state) })
    }
    /// The change to the frame of the motion from that of a body.
    pub(super) fn from_body<T: Level>(&self, frame: BodyFrame, date: Epoch, at: Moment) -> T {
        if let (World::Bodies(ephemeris), Node::Body(to)) = (self.world, self.frame) { return between(frame, to, BodyFrame::parent, |f| T::step(ephemeris, f, at)); }
        self.way(self.placed(frame), self.frame, date, Spin::IDENTITY, &[])
    }
    /// The change from another frame of the tree.
    pub(super) fn from_frame(&self, frame: Frame, date: Epoch) -> FullTransform { self.way(Node::Tree(frame), self.frame, date, Spin::IDENTITY, &[]) }
    /// Whether a frame of the tree is inertial; there are none among those of bodies alone.
    pub(super) fn holds_inertial(&self, frame: Frame) -> bool { matches!(self.world, World::Tree(..)) && self.is_inertial(Node::Tree(frame)) }
    /// The frame of the motion among those of bodies, if it is one of them.
    pub(super) fn of_body(&self) -> Option<BodyFrame> { match self.frame { Node::Body(frame) => Some(frame), _ => None } }

    /// Position of a center for a detector.
    pub(crate) fn center(&self, center: Center, frame: events::Frame, date: Epoch, earth: Spin) -> Option<Vector3> { Some(self.position(center, self.node(frame)?, date, earth, &[])) }
    /// The same with its velocity.
    pub(crate) fn center_motion(&self, center: Center, frame: events::Frame, date: Epoch, earth: Spin) -> Option<(Vector3, Vector3)> {
        let ((from, state), to) = (self.whereabouts(center, date)?, self.node(frame)?);
        let [p, v, _] = if from == to { state } else { self.way::<FullTransform>(from, to, date, earth, &[]).apply(state) };
        Some((p, v))
    }

    /// Whether the motion is in this frame.
    pub(crate) fn within(&self, frame: BodyFrame) -> bool { self.frame == Node::Body(frame) }

    /// From the frame of the motion to GCRF.
    pub(crate) fn to_gcrf(&self, date: Epoch) -> StaticTransform { self.way(self.frame, self.gcrf(), date, Spin::IDENTITY, &[]) }

    /// From the frame of the motion to the one that is fixed to the central body.
    pub(crate) fn to_ground(&self, date: Epoch, earth: Spin) -> StaticTransform { self.way(self.frame, self.ground, date, earth, &[]) }
    /// The way back.
    pub(crate) fn from_ground<T: Level>(&self, date: Epoch, earth: Spin) -> T { self.way(self.ground, self.frame, date, earth, &[]) }
    /// Position of a center in the frame that is fixed to the central body.
    pub(crate) fn on_ground(&self, body: impl Into<Center>, date: Epoch, earth: Spin) -> Vector3 { self.position(body.into(), self.ground, date, earth, &[]) }

    /// The frame of something that hides the Sun. For a sphere Orekit hangs one below the first inertial frame at or above the one that is fixed to the central body.
    fn shape(&self, place: Place, date: Epoch, earth: Spin) -> (Option<Node>, Leaf) {
        let none = (self.gcrf(), StaticTransform::IDENTITY);
        match (place, self.world) {
            (Place::Earth, _) => (Some(self.ground), none),
            (Place::Moon, World::Bodies(_)) => (Some(Node::Body(BodyFrame::new(Center::Moon, BodyAxes::Fixed))), none),
            (Place::Moon, World::Tree(_, known, _)) => (known.map(|k| Node::Tree(k.moon)), none),
            (Place::At(body), _) => {
                let mut above = self.ground;
                while !self.is_inertial(above) { above = match (above, self.world) { (Node::Tree(f), World::Tree(tree, ..)) => tree.parent(f).map_or(self.gcrf(), Node::Tree), _ => self.gcrf() }; }
                (None, (above, StaticTransform { translation: -self.position(body.into(), above, date, earth, &[]), rotation: Rotation::IDENTITY }))
            }
        }
    }

    /// From the frame of the motion to that of something that hides the Sun.
    pub(crate) fn to_shape(&self, place: Place, date: Epoch, earth: Spin) -> StaticTransform {
        let (node, leaf) = self.shape(place, date, earth);
        self.way(self.frame, node.unwrap_or(Node::Leaf(0)), date, earth, &[leaf])
    }
    /// Position of a body in such a frame.
    pub(crate) fn by_shape(&self, body: Body, place: Place, date: Epoch, earth: Spin) -> Vector3 {
        let (node, leaf) = self.shape(place, date, earth);
        self.position(body.into(), node.unwrap_or(Node::Leaf(0)), date, earth, &[leaf])
    }
    /// Position of the origin of one such frame in another.
    pub(crate) fn between_shapes(&self, [from, to]: [Place; 2], date: Epoch, earth: Spin) -> Vector3 {
        let ((a, first), (b, second)) = (self.shape(from, date, earth), self.shape(to, date, earth));
        self.way::<StaticTransform>(a.unwrap_or(Node::Leaf(0)), b.unwrap_or(Node::Leaf(1)), date, earth, &[first, second]).position(Vector3::ZERO)
    }

    /// Whether a law can be used with these frames.
    pub(crate) fn fits(&self, law: &Attitude) -> bool {
        match (law, self.world) {
            (Attitude::Fixed(_), _) => true,
            (Attitude::Nadir(_) | Attitude::Centre(_), World::Bodies(_)) => self.laws == self.gcrf(),
            _ => self.is_inertial(self.laws),
        }
    }
    /// Whether the law is also known together with its rate: for the point right below that needs changes of frame with derivatives, which only the way from GCRF to the Earth has.
    pub(crate) fn fits_with_rate(&self, law: &Attitude) -> bool { self.fits(law) && (!matches!(law, Attitude::Nadir(_)) || self.laws == self.gcrf() && self.ground == Node::Earth) }

    /// Why an orbit cannot be propagated here with these forces, if it cannot; Orekit refuses most of that too.
    pub(crate) fn refuses(&self, forces: &Forces) -> Option<&'static str> {
        if !self.has_orbits() { return Some("an orbit needs an inertial frame"); }
        self.refuses_laws(forces)
    }
    /// The same for attitude laws alone, in any motion.
    pub(super) fn refuses_laws(&self, forces: &Forces) -> Option<&'static str> {
        if forces.more.is_some_and(|m| m.guidance.is_some()) { return Some("laws that follow each other are known in GCRF only"); }
        if forces.maneuvers.is_some_and(|m| m.impulses.iter().any(|i| matches!(i.aim, crate::control::Aim::MeanSemiMajorAxis { .. }))) { return Some("sizes of impulses by mean elements are known in GCRF only"); }
        let burns = forces.maneuvers.iter().flat_map(|m| m.burns.iter().filter_map(|b| Some((b.attitude.as_ref()?, false))));
        let impulses = forces.maneuvers.iter().flat_map(|m| m.impulses.iter().filter_map(|i| Some((i.attitude.as_ref()?, i.own))));
        let more = forces.more.iter().flat_map(|m| m.forces.iter().filter_map(Force::law).chain([&m.scene.attitude])).map(|law| (law, false));
        let fits = |(law, with_rate): (&Attitude, bool)| if with_rate { self.fits_with_rate(law) } else { self.fits(law) };
        (!burns.chain(impulses).chain(more).all(fits)).then_some("the attitudes do not fit their frame")
    }

    /// Whether a law needs no other frames, so that it can be used as if the motion was in GCRF.
    pub(super) fn same(&self, law: &Attitude) -> bool {
        self.frame == self.laws && (!matches!(law, Attitude::Nadir(_) | Attitude::Centre(_)) || self.ground == Node::Earth && self.frame == self.gcrf())
    }

    /// Whether there is no way to the frame of a law, since the ephemeris ends before a date.
    pub(super) fn lost(&self, law: &Attitude, date: Epoch) -> bool { !self.same(law) && self.still(date).translation.x.is_nan() }

    /// Why there is none.
    #[cold]
    pub(super) fn fault(&self, date: Epoch) -> Error {
        let known = match (self.world, self.frame, self.laws) {
            (World::Tree(tree, ..), Node::Tree(from), Node::Tree(to)) => Some(tree.fault(from, to, date)),
            (World::Bodies(ephemeris), ..) => [self.frame, self.laws].into_iter().find_map(|n| if let Node::Body(f) = n { ephemeris.fault_of(f, Moment::new(date)) } else { None }),
            _ => None,
        };
        known.unwrap_or_else(|| Error::refused("there is no way to the frame of the attitude at this date"))
    }

    /// To the frame of the laws. Orekit composes accelerations too, and rounds velocities in another way without them.
    fn whole(&self, date: Epoch) -> Transform { self.way::<FullTransform>(self.frame, self.laws, date, Spin::IDENTITY, &[]).into() }
    fn still(&self, date: Epoch) -> StaticTransform { self.way(self.frame, self.laws, date, Spin::IDENTITY, &[]) }

    /// To the frame of the laws, and the rotation there as it comes with its rate or alone.
    pub(super) fn to_laws(self, date: Epoch, with_rate: bool) -> (Transform, Rotation) {
        let whole = self.whole(date);
        (whole, if with_rate { whole.spin.rotation } else { self.still(date).rotation })
    }

    /// To constant axes, whose frame hangs below that of the laws.
    fn constant<T: Level>(&self, q: Rotation, date: Epoch) -> T {
        self.way(self.frame, Node::Leaf(0), date, Spin::IDENTITY, &[(self.laws, StaticTransform { translation: Vector3::ZERO, rotation: q })])
    }

    /// The state as the laws see it: as it is in their own frame.
    fn followed(&self, change: &Transform, p: Vector3, v: Vector3) -> (Vector3, Vector3) { if self.frame == self.laws { (p, v) } else { change.position_velocity(p, v) } }
    /// An attitude that is given in the frame of the laws, in that of the motion.
    fn back(&self, q: Rotation, change: Rotation) -> Rotation { if self.frame == self.laws { q } else { q.compose(change, Convention::VectorOperator) } }

    /// Rotation from the frame of the motion to the spacecraft at a state. `to_earth` leads from GCRF to the Earth-fixed frame.
    pub(crate) fn rotation(&self, law: &Attitude, date: Epoch, p: Vector3, v: Vector3, to_earth: impl FnOnce() -> Rotation) -> Rotation {
        if self.same(law) { return law.rotation(p, v, to_earth); }
        if let Attitude::Fixed(q) = law { return self.constant::<StaticTransform>(*q, date).rotation; }
        let (change, whole) = (self.still(date), self.whole(date));
        let (place, v) = self.followed(&whole, p, v);
        let earth = || Spin { rotation: if self.needs_earth() { to_earth() } else { Rotation::IDENTITY }, rate: Vector3::ZERO };
        match law {
            Attitude::Fixed(q) => *q,
            Attitude::Local(axes, offset) => change.rotation.compose(axes.rotation(place, v), Convention::FrameTransform).compose(*offset, Convention::FrameTransform),
            Attitude::Nadir(shape) => {
                // the position alone comes from another change of frame than that with the velocity
                let down: StaticTransform = self.way(self.laws, self.ground, date, earth(), &[]);
                let here = if self.frame == self.laws { p } else { change.position(p) };
                let below = shape.below(down.position(here));
                self.back(pointing(down.inverse().position(below), place, v), change.rotation)
            }
            Attitude::Centre(shape) => {
                let earth = earth();
                let [down, up]: [StaticTransform; 2] = [[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way(from, to, date, earth, &[]));
                self.back(pointing(up.position(central(shape, down.position(p))), place, v), change.rotation)
            }
        }
    }

    /// The same as Orekit computes it together with its rate. The first rotation to the Earth-fixed frame is as it comes with derivatives.
    pub(crate) fn rotation_with_rate(&self, law: &Attitude, date: Epoch, p: Vector3, v: Vector3, [to_earth, to_centre]: [&dyn Fn() -> Rotation; 2]) -> Rotation {
        if self.same(law) { return law.rotation_with_rate(p, v, [to_earth, to_centre]); }
        if let Attitude::Fixed(q) = law { return Transform::from(self.constant::<FullTransform>(*q, date)).spin.rotation; }
        let change = self.whole(date);
        let (place, v) = self.followed(&change, p, v);
        let turn = change.spin.rotation;
        match law {
            Attitude::Fixed(q) => *q,
            Attitude::Local(axes, offset) => offset.compose(turn.compose(axes.rotation(place, v), Convention::FrameTransform), Convention::VectorOperator),
            Attitude::Nadir(_) => self.back(law.rotation_with_rate(place, v, [to_earth, to_centre]), turn),
            Attitude::Centre(shape) => {
                let earth = Spin { rotation: if self.needs_earth() { to_centre() } else { Rotation::IDENTITY }, rate: Vector3::ZERO };
                let [down, up]: [Transform; 2] = [[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way::<FullTransform>(from, to, date, earth, &[]).into());
                self.back(towards_moving(up.position(central(shape, down.position(p))), place, v), turn)
            }
        }
    }
}
