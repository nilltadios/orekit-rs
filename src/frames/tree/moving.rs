//! Frames at things that move, and changes of frame that are interpolated between exact ones.
use super::{Frame, FullTransform, Hanging, Provider, StaticTransform, Transform, Tree};
use crate::bodies::{hourly, BodyAxes, BodyFrame, Center, Ephemeris, LagrangeFrame, Moment};
use crate::frames::{Interpolating, Shifting};
use crate::ground::{Station, Tracking};
use crate::lof::Lof;
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::time::Epoch;
use std::sync::{Mutex, MutexGuard, PoisonError};

const UNKNOWN: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);

/// Something that moves: `motion` gives its position, velocity and acceleration at a date in one frame of the tree, `NaN` where there are none. The position may be known alone. Any
/// propagation can serve as one.
pub struct Mover<F> { pub frame: Frame, pub motion: F }

impl Mover<fn(Epoch) -> [Vector3; 3]> {
    /// The origin of a frame.
    pub fn origin(frame: Frame) -> Self { Self { frame, motion: |_| [Vector3::ZERO; 3] } }
}

/// A satellite on an orbit that goes on from a date with constant acceleration by other forces than the attraction of the central body.
pub fn on_orbit(frame: Frame, orbit: Orbit, date: Epoch) -> Mover<impl Fn(Epoch) -> [Vector3; 3]> {
    let motion = move |at: Epoch| {
        let dt = at.since(date);
        let there = orbit.shifted(dt).and_then(|o| Some([o.position, o.velocity, o.acceleration()?]));
        there.unwrap_or_else(|| [orbit.position_after(dt).unwrap_or(UNKNOWN), UNKNOWN, UNKNOWN])
    };
    Mover { frame, motion }
}

/// The change from the frame above the given one, so that another frame can hang in the same way elsewhere or be interpolated.
impl Provider for Frame {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { tree.step(*self, date) }
    fn kinematic(&self, tree: &Tree<'_>, date: Epoch) -> Transform { tree.step(*self, date) }
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform { tree.step(*self, date) }
}

fn locked<T>(kept: &Mutex<T>) -> MutexGuard<'_, T> { kept.lock().unwrap_or_else(PoisonError::into_inner) }

struct Between<P> { raw: P, kept: Mutex<Interpolating> }

impl<P: Provider> Provider for Between<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { locked(&self.kept).at(date, &mut |t| self.raw.full(tree, t)) }
}

struct Continued<P> { raw: P, kept: Mutex<Shifting> }

impl<P: Provider> Provider for Continued<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { locked(&self.kept).at(date, &mut |t| self.raw.full(tree, t)) }
}

/// The results of these depend on the dates that were asked for before, as in Orekit. A [`Frame`] as `raw` stands for its change from the one above it.
impl<'a> Hanging<'a> {
    /// By changes that are interpolated between those of `raw`: the counterpart of `InterpolatingTransformProvider`.
    pub fn interpolated(raw: impl Provider + Send + Sync + 'a, interpolating: Interpolating) -> Self { Self::by(Between { raw, kept: Mutex::new(interpolating) }) }

    /// By changes that go on from the nearest interpolated one: the counterpart of `ShiftingTransformProvider`.
    pub fn shifted(raw: impl Provider + Send + Sync + 'a, shifting: Shifting) -> Self { Self::by(Continued { raw, kept: Mutex::new(shifting) }) }
}

/// Moves the origin only.
struct Centered<F> { parent: Frame, mover: Mover<F> }

impl<F: Fn(Epoch) -> [Vector3; 3]> Provider for Centered<F> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {
        let [p, v, a] = tree.state(self.mover.frame, self.parent, date, (self.mover.motion)(date));
        FullTransform { translation: -p, velocity: -v, acceleration: -a, ..FullTransform::IDENTITY }
    }
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform {
        StaticTransform { translation: -tree.position(self.mover.frame, self.parent, date, (self.mover.motion)(date)[0]), rotation: Rotation::IDENTITY }
    }
}

/// Moves and turns with a satellite.
struct Local<F> { parent: Frame, axes: Lof, mover: Mover<F> }

impl<F: Fn(Epoch) -> [Vector3; 3]> Provider for Local<F> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {
        let [p, v, a] = tree.state(self.mover.frame, self.parent, date, (self.mover.motion)(date));
        // some axes need the position alone, but Orekit asks for all
        let p = if v.x.is_nan() { UNKNOWN } else { p };
        let still = FullTransform { translation: -p, turn: self.axes.motion(p, v, a), ..FullTransform::IDENTITY };
        if self.axes.inertial { still } else { FullTransform { velocity: -v, acceleration: -a, ..still } }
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
}

impl<'a> Tree<'a> {
    /// East, north and zenith at a station, below the frame that turns with the body on which it stands: the counterpart of `TopocentricFrame`.
    pub fn station(&mut self, parent: Frame, station: &Station, name: impl Into<String>) -> Frame {
        self.fixed(parent, station.frame().into(), name, false)
    }

    /// The local orbital frame of anything that moves, the counterpart of `LocalOrbitalFrame`. The axes are those that it has as seen from `parent`,
    /// which should be inertial.
    pub fn orbital(&mut self, parent: Frame, axes: Lof, mover: Mover<impl Fn(Epoch) -> [Vector3; 3] + Send + Sync + 'a>, name: impl Into<String>) -> Frame {
        self.moving(parent, Local { parent, axes, mover }, name, false)
    }

    /// A frame with the axes of `parent` that goes with something: the counterpart of `ExtendedPositionProviderAdapter`.
    pub fn centered(&mut self, parent: Frame, mover: Mover<impl Fn(Epoch) -> [Vector3; 3] + Send + Sync + 'a>, name: impl Into<String>, inertial: bool) -> Frame {
        self.moving(parent, Centered { parent, mover }, name, inertial)
    }

    /// A frame with the origin of `parent` and the axes of another frame: the counterpart of `AngularTransformProvider`.
    pub fn turned(&mut self, parent: Frame, axes: Frame, name: impl Into<String>, inertial: bool) -> Frame {
        self.moving(parent, Turned { parent, axes }, name, inertial)
    }

    /// A frame at a Lagrange point with its motion, the counterpart of `L1Frame` and `L2Frame`; `None` for other frames. Each call makes a new
    /// one, because its results depend on the dates that it was asked for before.
    pub fn lagrange(&mut self, ephemeris: &'a Ephemeris, frame: BodyFrame) -> Option<Frame> {
        let kept = Mutex::new(LagrangeFrame::new(frame)?);
        let parent = self.body(ephemeris, frame.parent()?);
        Some(self.moving(parent, move |date: Epoch| locked(&kept).step(ephemeris, Moment::new(date)), frame.name(), true))
    }

    /// The center of mass of two bodies with the axes along the equator of the first: the counterpart of `TwoBodiesBaryFrame`. Each call makes a new
    /// frame, see [`Tree::lagrange`].
    pub fn barycenter(&mut self, ephemeris: &'a Ephemeris, primary: Center, secondary: Center) -> Frame {
        let equator = BodyFrame::new(primary, BodyAxes::Equator);
        let parent = self.body(ephemeris, equator);
        let ratio = ephemeris.mass_ratio(primary, secondary);
        let raw = move |date: Epoch| {
            let [p, ..] = ephemeris.state_in(secondary, equator, Moment::new(date));
            FullTransform { translation: -p.scale(ratio), ..FullTransform::IDENTITY }
        };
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
