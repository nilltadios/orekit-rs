//! Frames at things that move, and changes of frame that are interpolated between exact ones.
use super::field::{Kind, Route};
use super::steps::{UNKNOWN, UNTURNED};
use super::{Frame, FullTransform, Hanging, Provider, StaticTransform, Transform, Tree, Way};
use crate::bodies::{hourly, BodyAxes, BodyFrame, Center, Detail, Ephemeris, LagrangeFrame, Moment};
use crate::errors::Error;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::{Interpolating, Motion, Shifting};
use crate::ground::{Station, Tracking};
use crate::lof::Lof;
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::time::Epoch;
use crate::propagation::Variables;
use crate::tle::{Sgp4, MU};
use std::sync::{Mutex, MutexGuard, PoisonError};

/// The way of something that moves, as seen from one frame. A function that gives the motion for a date is one, and so can be any propagation.
pub trait Path {
    /// Position, velocity and acceleration, all three `NaN` where there are none.
    fn motion(&self, date: Epoch) -> [Vector3; 3];
    /// The position alone, for changes of frame without rates. It may be rounded otherwise, or be known where the motion is not.
    fn position(&self, date: Epoch) -> Vector3 { self.motion(date)[0] }
    /// Whether the position in another frame comes from the change of the whole motion, as where Orekit has no other way to ask for it.
    #[doc(hidden)]
    fn moves_whole(&self) -> bool { false }
    #[doc(hidden)]
    fn route(&self) -> Route<'_> { Route::Plain }
    /// Why there is no motion at a date, if there is none and this is known.
    fn fault(&self, _: Epoch) -> Option<Error> { None }
}

impl<F: Fn(Epoch) -> [Vector3; 3]> Path for F {
    fn motion(&self, date: Epoch) -> [Vector3; 3] { self(date) }
}

/// Something that moves along a path that is given in one frame of the tree.
pub struct Mover<P: ?Sized> { pub frame: Frame, pub path: P }

/// Always at the origin of the frame.
pub struct Origin;

impl Path for Origin {
    fn motion(&self, _: Epoch) -> [Vector3; 3] { [Vector3::ZERO; 3] }
    fn route(&self) -> Route<'_> { Route::Origin }
}

impl Mover<Origin> {
    /// The origin of a frame.
    pub fn origin(frame: Frame) -> Self { Self { frame, path: Origin } }
}

impl<P: Path + ?Sized> Mover<P> {
    /// Without a motion there is no change of frame either, as in Orekit, so that tables of samples on the way stay as they are.
    pub(crate) fn state(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> [Vector3; 3] {
        let motion = self.path.motion(date);
        if motion.iter().all(|v| v.x.is_nan()) { motion } else { tree.state(self.frame, to, date, motion) }
    }
    pub(crate) fn position(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Vector3 {
        if self.path.moves_whole() { return self.state(tree, to, date)[0]; }
        let position = self.path.position(date);
        if position.x.is_nan() { position } else { tree.position(self.frame, to, date, position) }
    }
}

/// The way along an orbit from a date on.
pub struct OrbitPath { orbit: Orbit, date: Epoch }

impl Path for OrbitPath {
    fn motion(&self, date: Epoch) -> [Vector3; 3] {
        self.orbit.shifted(date.since(self.date)).and_then(|o| Ok([o.position, o.velocity, o.acceleration()?])).unwrap_or([UNKNOWN; 3])
    }
    fn position(&self, date: Epoch) -> Vector3 { self.orbit.position_after(date.since(self.date)).unwrap_or(UNKNOWN) }
    fn route(&self) -> Route<'_> { Route::Orbit(&self.orbit, self.date) }
    fn fault(&self, date: Epoch) -> Option<Error> {
        let dt = date.since(self.date);
        self.orbit.shifted(dt).and_then(|o| o.acceleration()).err().or_else(|| self.orbit.position_after(dt).err())
    }
}

/// A satellite on an orbit that goes on from a date with constant acceleration by other forces than the attraction of the central body.
pub fn on_orbit(frame: Frame, orbit: Orbit, date: Epoch) -> Mover<OrbitPath> { Mover { frame, path: OrbitPath { orbit, date } } }

/// The way by SGP4 or SDP4 in the frame TEME.
pub struct ElementsPath(Sgp4);

impl Path for ElementsPath {
    fn motion(&self, date: Epoch) -> [Vector3; 3] {
        let found = self.0.at(date).ok().and_then(|(p, v)| Some([p, v, Orbit::from_motion(Variables::Cartesian, p, v, Vector3::ZERO, MU).ok()?.acceleration().ok()?]));
        found.unwrap_or([UNKNOWN; 3])
    }
    fn route(&self) -> Route<'_> { Route::Elements(self.0.tle()) }
    fn fault(&self, date: Epoch) -> Option<Error> { self.0.at(date).map_err(Error::from).and_then(|(p, v)| Orbit::from_motion(Variables::Cartesian, p, v, Vector3::ZERO, MU)?.acceleration()).err() }
}

/// A satellite of two-line elements (`TleExtendedPositionProvider`); `teme` is that frame of the tree.
pub fn on_elements(teme: Frame, model: Sgp4) -> Mover<ElementsPath> { Mover { frame: teme, path: ElementsPath(model) } }

/// The way of a body or a barycenter of an ephemeris.
pub(crate) struct Track<'e> { pub ephemeris: &'e Ephemeris, pub center: Center }

impl Path for Track<'_> {
    fn motion(&self, date: Epoch) -> [Vector3; 3] { self.ephemeris.leg(self.center, Moment::new(date)) }
    fn fault(&self, date: Epoch) -> Option<Error> { self.center.track().and_then(|body| self.ephemeris.fault(body, Moment::new(date))) }
}

/// The change from the frame above the given one, so that another frame can hang in the same way elsewhere or be interpolated.
impl Provider for Frame {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { tree.step(*self, date) }
    fn kinematic(&self, tree: &Tree<'_>, date: Epoch) -> Transform { tree.step(*self, date) }
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform { tree.step(*self, date) }
    fn dated(&self, tree: &Tree<'_>, date: Epoch) -> (Epoch, FullTransform) { if let Way::Given(p) = &tree.node(*self).way { p.dated(tree, date) } else { (date, tree.step(*self, date)) } }
    fn kind(&self) -> Kind<'_> { Kind::Like(*self) }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> { tree.fault_of(*self, date) }
}

fn locked<T>(kept: &Mutex<T>) -> MutexGuard<'_, T> { kept.lock().unwrap_or_else(PoisonError::into_inner) }

struct Between<P> { raw: P, kept: Mutex<Interpolating> }

impl<P: Provider> Provider for Between<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { locked(&self.kept).between(date, &mut |t| self.raw.dated(tree, t)) }
    fn kind(&self) -> Kind<'_> { Kind::Interpolated(&self.raw, &self.kept) }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> { self.raw.fault(tree, date) }
}

struct Continued<P> { raw: P, kept: Mutex<Shifting> }

impl<P: Provider> Provider for Continued<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { self.dated(tree, date).1 }
    fn dated(&self, tree: &Tree<'_>, date: Epoch) -> (Epoch, FullTransform) { locked(&self.kept).dated(date, &mut |t| self.raw.dated(tree, t)) }
    fn kind(&self) -> Kind<'_> { Kind::Shifted(&self.raw, &self.kept) }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> { self.raw.fault(tree, date) }
}

/// The results of these depend on the dates that were asked for before, as in Orekit. A [`Frame`] as `raw` stands for its change from the one above it.
impl<'a> Hanging<'a> {
    /// By changes that are interpolated between those of `raw`: the counterpart of `InterpolatingTransformProvider`.
    pub fn interpolated(raw: impl Provider + Send + Sync + 'a, interpolating: Interpolating) -> Self { Self::by(Between { raw, kept: Mutex::new(interpolating) }) }

    /// By changes that go on from the nearest interpolated one: the counterpart of `ShiftingTransformProvider`.
    pub fn shifted(raw: impl Provider + Send + Sync + 'a, shifting: Shifting) -> Self { Self::by(Continued { raw, kept: Mutex::new(shifting) }) }
}

/// Moves the origin only.
struct Centered<P> { parent: Frame, mover: Mover<P> }

impl<P: Path> Provider for Centered<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {
        let [p, v, a] = self.mover.state(tree, self.parent, date);
        // Orekit stops where there is no motion, even if only the axes are wanted
        let turn = if v.x.is_nan() { Motion::uniform(UNTURNED, UNKNOWN) } else { FullTransform::IDENTITY.turn };
        FullTransform { turn, translation: -p, velocity: -v, acceleration: -a }
    }
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform {
        StaticTransform { translation: -self.mover.position(tree, self.parent, date), rotation: Rotation::IDENTITY }
    }
    fn kind(&self) -> Kind<'_> { Kind::Centered { parent: self.parent, frame: self.mover.frame, way: self.mover.path.route() } }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> { self.mover.fault_in(tree, self.parent, date) }
}

/// Moves and turns with a satellite.
struct Local<P> { parent: Frame, axes: Lof, mover: Mover<P> }

impl<P: Path> Provider for Local<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {
        let [p, v, a] = self.mover.state(tree, self.parent, date);
        let still = FullTransform { translation: -p, turn: self.axes.motion(p, v, a), ..FullTransform::IDENTITY };
        if self.axes.inertial { still } else { FullTransform { velocity: -v, acceleration: -a, ..still } }
    }
    fn kind(&self) -> Kind<'_> { Kind::Local { parent: self.parent, axes: self.axes, frame: self.mover.frame, way: self.mover.path.route() } }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> {
        let missing = || { let [p, v, _] = self.mover.state(tree, self.parent, date); (!self.axes.is_defined(p, v)).then(crate::attitude::no_axes) };
        self.mover.fault_in(tree, self.parent, date).or_else(missing)
    }
}

/// Turns only.
struct Turned { parent: Frame, axes: Frame }

impl Provider for Turned {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {
        FullTransform { turn: tree.transform::<FullTransform>(self.parent, self.axes, date).turn, ..FullTransform::IDENTITY }
    }
    fn kinematic(&self, tree: &Tree<'_>, date: Epoch) -> Transform { tree.transform::<Transform>(self.parent, self.axes, date).spin.into() }
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform {
        StaticTransform { rotation: tree.transform::<StaticTransform>(self.parent, self.axes, date).rotation, translation: Vector3::ZERO }
    }
    fn kind(&self) -> Kind<'_> { Kind::Turned { parent: self.parent, axes: self.axes } }
    fn fault(&self, tree: &Tree<'_>, date: Epoch) -> Option<Error> { tree.transform::<StaticTransform>(self.parent, self.axes, date).rotation.q0.is_nan().then(|| tree.fault(self.parent, self.axes, date)) }
}

/// Hangs as a frame of a body does.
struct OfBody<'e> { ephemeris: &'e Ephemeris, frame: BodyFrame }

impl Provider for OfBody<'_> {
    fn full(&self, _: &Tree<'_>, date: Epoch) -> FullTransform { StaticTransform::step(self.ephemeris, self.frame, Moment::new(date)).into() }
    fn kind(&self) -> Kind<'_> { Kind::Body(self.ephemeris, self.frame) }
    fn fault(&self, _: &Tree<'_>, date: Epoch) -> Option<Error> { self.ephemeris.fault_of(self.frame, Moment::new(date)) }
}

/// Moved to the center of mass of two bodies, without its motion.
struct Balanced<'e> { ephemeris: &'e Ephemeris, primary: Center, secondary: Center, ratio: f64 }

impl Provider for Balanced<'_> {
    fn full(&self, _: &Tree<'_>, date: Epoch) -> FullTransform {
        let [p, ..] = self.ephemeris.state_in(self.secondary, BodyFrame::new(self.primary, BodyAxes::Equator), Moment::new(date));
        FullTransform { translation: -p.scale(self.ratio), ..FullTransform::IDENTITY }
    }
    fn kind(&self) -> Kind<'_> { Kind::Barycenter(self.ephemeris, self.primary, self.secondary) }
    fn fault(&self, _: &Tree<'_>, date: Epoch) -> Option<Error> { self.ephemeris.fault_of(BodyFrame::new(self.primary, BodyAxes::Rotating { other: self.secondary, ratio: self.ratio }), Moment::new(date)) }
}

/// At a point of a body.
struct Standing { shape: Ellipsoid, point: Geodetic, station: Station }

impl Provider for Standing {
    fn full(&self, _: &Tree<'_>, _: Epoch) -> FullTransform { self.station.frame().into() }
    fn fixed(&self, _: &Tree<'_>, _: Epoch) -> StaticTransform { self.station.frame() }
    fn kind(&self) -> Kind<'_> { Kind::Standing(&self.shape, &self.point) }
}

impl<'a> Tree<'a> {
    /// The same as [`Tree::station`] for a point of an ellipsoid, also with Orekit's last digits at dates with derivatives, where the transform is made anew.
    pub fn standing(&mut self, parent: Frame, shape: Ellipsoid, point: Geodetic, name: impl Into<String>) -> Frame {
        self.moving(parent, Standing { shape, point, station: Station::at(&shape, &point) }, name, false)
    }

    /// East, north and zenith at a station, below the frame that turns with the body on which it stands: the counterpart of `TopocentricFrame`.
    pub fn station(&mut self, parent: Frame, station: &Station, name: impl Into<String>) -> Frame {
        self.fixed(parent, station.frame().into(), name, false)
    }

    /// The local orbital frame of anything that moves, the counterpart of `LocalOrbitalFrame`. The axes are those that it has as seen from `parent`,
    /// which should be inertial.
    pub fn orbital(&mut self, parent: Frame, axes: Lof, mover: Mover<impl Path + Send + Sync + 'a>, name: impl Into<String>) -> Frame {
        self.moving(parent, Local { parent, axes, mover }, name, false)
    }

    /// A frame with the axes of `parent` that goes with something: the counterpart of `ExtendedPositionProviderAdapter`.
    pub fn centered(&mut self, parent: Frame, mover: Mover<impl Path + Send + Sync + 'a>, name: impl Into<String>, inertial: bool) -> Frame {
        self.moving(parent, Centered { parent, mover }, name, inertial)
    }

    /// A frame with the origin of `parent` and the axes of another frame: the counterpart of `AngularTransformProvider`.
    pub fn turned(&mut self, parent: Frame, axes: Frame, name: impl Into<String>, inertial: bool) -> Frame {
        self.moving(parent, Turned { parent, axes }, name, inertial)
    }

    /// A frame at a Lagrange point with its motion, the counterpart of `L1Frame` and `L2Frame`; `None` for other frames. Each call makes a new
    /// one, because its results depend on the dates that it was asked for before.
    pub fn lagrange(&mut self, ephemeris: &'a Ephemeris, frame: BodyFrame) -> Option<Frame> {
        LagrangeFrame::new(frame)?;
        let parent = self.body(ephemeris, frame.parent()?);
        Some(self.hang(parent, Hanging::shifted(OfBody { ephemeris, frame }, hourly()), frame.name(), true))
    }

    /// The center of mass of two bodies with the axes along the equator of the first: the counterpart of `TwoBodiesBaryFrame`. Each call makes a new
    /// frame, see [`Tree::lagrange`].
    pub fn barycenter(&mut self, ephemeris: &'a Ephemeris, primary: Center, secondary: Center) -> Frame {
        let parent = self.body(ephemeris, BodyFrame::new(primary, BodyAxes::Equator));
        let raw = Balanced { ephemeris, primary, secondary, ratio: ephemeris.mass_ratio(primary, secondary) };
        self.hang(parent, Hanging::shifted(raw, hourly()), format!("{}-{}-Barycenter", primary.name(), secondary.name()), true)
    }

    /// Where a point given in any frame is seen from a station, or from the origin of any other frame, with x as east, y as north and z as the zenith.
    pub fn tracking(&self, station: Frame, from: Frame, date: Epoch, p: Vector3) -> Tracking { Tracking::new(self.position(from, station, date, p)) }

    /// Rate of the distance (m/s) to a station.
    pub fn range_rate(&self, station: Frame, from: Frame, date: Epoch, p: Vector3, v: Vector3) -> f64 {
        let (p, v) = self.position_velocity(from, station, date, p, v);
        p.dot(v) / p.norm()
    }
}
