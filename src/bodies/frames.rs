//! Frames centered on the Sun, the Moon, the planets and the barycenters of the ephemeris.
//!
//! As in Orekit, GCRF is the root. The solar system barycenter hangs below the Earth-Moon barycenter, and the Sun and the planets
//! below that. Each body carries a frame aligned with ICRF, then one along its equator, then one that turns with it. Frames shared with
//! a second body hang below the one along the equator, and those of stations below the one that turns.
use super::{Body, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::frames::{between, Chain, Conditions, FullTransform, Grid, Interpolating, Shifting, StaticTransform, Transform};
use crate::frames::dual::{Dual, DualRotation};
use crate::ground::Station;
use crate::math::second::Second;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{JULIAN_DAY, JULIAN_YEAR};

/// What a frame is centered on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Center { Mercury, Venus, EarthMoon, Mars, Jupiter, Saturn, Uranus, Neptune, Pluto, Moon, Sun, Earth, SolarSystem }

impl Center {
    pub const ALL: [Self; 13] = [Self::Mercury, Self::Venus, Self::EarthMoon, Self::Mars, Self::Jupiter, Self::Saturn, Self::Uranus,
        Self::Neptune, Self::Pluto, Self::Moon, Self::Sun, Self::Earth, Self::SolarSystem];

    /// The body whose track in the ephemeris leads from the parent to this point, `None` for the Earth. For the solar system
    /// barycenter it leads the other way.
    pub(super) fn track(self) -> Option<Body> {
        Some(match self { Self::Earth => return None, Self::SolarSystem => Body::EarthMoon, Self::EarthMoon => Body::Moon, _ => Body::ALL[self as usize] })
    }
    /// As in Orekit.
    pub(crate) fn name(self) -> &'static str {
        ["Mercury", "Venus", "Earth-Moon barycenter", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto", "Moon", "Sun", "Earth", "solar system barycenter"][self as usize]
    }
    pub(crate) fn parent(self) -> Self {
        match self { Self::Earth | Self::Moon | Self::EarthMoon => Self::Earth, Self::SolarSystem => Self::EarthMoon, _ => Self::SolarSystem }
    }
}

impl From<Body> for Center { fn from(body: Body) -> Self { Self::ALL[body as usize] } }

/// How a frame is turned, and where its origin is if that is not the center itself.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BodyAxes {
    /// Aligned with ICRF.
    Icrf,
    /// z along the rotation axis of the body, x towards the node of its equator.
    Equator,
    /// Turning with the body, x through its prime meridian.
    Fixed,
    /// Origin at the Lagrange point between the center and another body, x towards that body, y in the plane of its orbit. As in Orekit's
    /// `L1TransformProvider` its motion is left out: velocities in it are those in the equator frame, only turned. For the motion
    /// see [`LagrangeFrame`].
    L1(Center),
    /// The same for the Lagrange point beyond the other body.
    L2(Center),
    /// The rotating frame of the circular restricted three-body problem: origin at the center of mass, x towards the other body, z along
    /// the momentum of its orbit. `ratio` is the mass of the other body in units of both, see [`Ephemeris::mass_ratio`].
    Rotating { other: Center, ratio: f64 },
    /// East, north and zenith at a station.
    Local(Station),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BodyFrame { pub(super) center: Center, pub(super) axes: BodyAxes }

impl BodyFrame {
    /// The frame aligned with ICRF at the center of the Earth.
    pub const GCRF: Self = Self { center: Center::Earth, axes: BodyAxes::Icrf };

    /// The barycenters only have axes aligned with ICRF, which stand for the others.
    pub const fn new(center: Center, axes: BodyAxes) -> Self {
        let same = matches!(center, Center::EarthMoon | Center::SolarSystem) && matches!(axes, BodyAxes::Equator | BodyAxes::Fixed);
        Self { center, axes: if same { BodyAxes::Icrf } else { axes } }
    }

    /// Whether its axes are those of ICRF.
    pub(crate) fn is_still(self) -> bool { self.axes == BodyAxes::Icrf }

    /// Whether Orekit takes the frame for an inertial one. It does so for all but those that turn with a body.
    pub fn is_inertial(self) -> bool { !matches!(self.axes, BodyAxes::Fixed | BodyAxes::Local(_)) }

    /// The name that Orekit gives it. It has none for a station, which is called after its body.
    pub(crate) fn name(self) -> String {
        let name = self.center.name();
        match self.axes {
            BodyAxes::Icrf if self.center == Center::Earth => "GCRF".into(),
            BodyAxes::Icrf if self.center == Center::SolarSystem => "ICRF".into(),
            BodyAxes::Icrf => format!("{name}/ICRF"),
            BodyAxes::Equator => format!("{name}/inertial"),
            BodyAxes::Fixed => format!("{name}/rotating"),
            BodyAxes::L1(other) => format!("{name}-{}-L1", other.name()),
            BodyAxes::L2(other) => format!("{name}-{}-L2", other.name()),
            BodyAxes::Rotating { other, .. } => format!("{name}-{}-CR3BPBarycenter", other.name()),
            BodyAxes::Local(_) => format!("{name}/station"),
        }
    }

    pub(crate) fn parent(self) -> Option<Self> {
        let Self { center, axes } = self;
        Some(match axes {
            BodyAxes::Local(_) => Self::new(center, BodyAxes::Fixed),
            BodyAxes::Fixed | BodyAxes::L1(_) | BodyAxes::L2(_) | BodyAxes::Rotating { .. } => Self::new(center, BodyAxes::Equator),
            BodyAxes::Equator => Self { center, axes: BodyAxes::Icrf },
            BodyAxes::Icrf if center == Center::Earth => return None,
            BodyAxes::Icrf => Self { center: center.parent(), axes },
        })
    }
}

/// Minus zero, which is what Orekit moves the origin by between frames of one body.
const STAY: Vector3 = Vector3::new(-0.0, -0.0, -0.0);

fn quaternion([q0, q1, q2, q3]: [f64; 4]) -> Rotation { Rotation::new(q0, q1, q2, q3) }

fn meridian(angle: f64) -> Rotation { Rotation::from_axis_angle(Vector3::PLUS_K, angle, Convention::FrameTransform) }

impl Ephemeris {
    pub(super) fn sign_and_scale(&self, center: Center) -> f64 {
        match center { Center::SolarSystem => -1.0, Center::EarthMoon => 1.0 / (1.0 + self.earth_moon_ratio), _ => 1.0 }
    }

    /// Position, velocity and acceleration of a point from the one it hangs below, along ICRF.
    pub(crate) fn leg(&self, center: Center, at: Moment) -> [Vector3; 3] {
        let Some(body) = center.track() else { return [Vector3::ZERO; 3] };
        let k = self.sign_and_scale(center);
        self.raw::<3>(body, at).map(|u| u.scale(k))
    }

    /// The frame along ICRF below which Orekit knows a point, and its position, velocity and acceleration there.
    pub(crate) fn known(&self, center: Center, at: Moment) -> (Center, [Vector3; 3]) { (center.parent(), self.leg(center, at)) }

    /// Gravitational coefficient (m^3/s^2) of what a frame is centered on; for the solar system that of the Sun and all planets.
    pub fn gm_of(&self, center: Center) -> f64 {
        match center {
            Center::Earth => self.earth_moon_ratio * self.gm(Body::Moon),
            Center::SolarSystem => Body::ALL[..9].iter().fold(self.gm(Body::Sun), |sum, &b| sum + self.gm(b)),
            _ => self.gm(Body::ALL[center as usize]),
        }
    }

    /// Change between frames with accelerations.
    pub fn full_transform(&self, from: BodyFrame, to: BodyFrame, at: Moment) -> FullTransform {
        between(from, to, BodyFrame::parent, |frame| self.full_step(frame, at))
    }

    fn full_step(&self, BodyFrame { center, axes }: BodyFrame, at: Moment) -> FullTransform {
        let still = FullTransform::IDENTITY;
        match axes {
            BodyAxes::Icrf => {
                let [p, v, a] = self.leg(center, at);
                FullTransform { translation: -p, velocity: -v, acceleration: -a, ..still }
            }
            BodyAxes::Equator => FullTransform { translation: STAY, velocity: STAY, acceleration: STAY, turn: Motion::of(self.equator::<Second>(center, at)) },
            BodyAxes::Fixed => {
                let (angle, rate) = self.turning_meridian(center, at);
                FullTransform { turn: Motion::uniform(meridian(angle), Vector3::PLUS_K.scale(rate)), ..still }
            }
            BodyAxes::Rotating { other, ratio } => self.rotating_full_step(center, other, ratio, at),
            BodyAxes::L1(_) | BodyAxes::L2(_) | BodyAxes::Local(_) => self.static_step(BodyFrame { center, axes }, at).into(),
        }
    }

    /// Change between frames.
    pub fn transform(&self, from: BodyFrame, to: BodyFrame, at: Moment) -> Transform {
        between(from, to, BodyFrame::parent, |frame| self.step(frame, at))
    }

    fn step(&self, frame: BodyFrame, at: Moment) -> Transform {
        let BodyFrame { center, axes } = frame;
        if axes == BodyAxes::Equator {
            return Transform { translation: STAY, velocity: STAY, spin: DualRotation(self.equator::<Dual>(center, at)).spin() };
        }
        self.full_step(frame, at).into()
    }

    /// Change between frames for positions only. Its last digits can differ from those of the others, as in Orekit.
    pub fn static_transform(&self, from: BodyFrame, to: BodyFrame, at: Moment) -> StaticTransform {
        between(from, to, BodyFrame::parent, |frame| self.static_step(frame, at))
    }

    fn static_step(&self, BodyFrame { center, axes }: BodyFrame, at: Moment) -> StaticTransform {
        match axes {
            BodyAxes::Icrf => StaticTransform { translation: -self.leg(center, at)[0], rotation: Rotation::IDENTITY },
            BodyAxes::Equator => StaticTransform { translation: STAY, rotation: quaternion(self.equator::<f64>(center, at)) },
            BodyAxes::Fixed => StaticTransform { translation: Vector3::ZERO, rotation: meridian(self.prime_meridian(center, at)) },
            BodyAxes::L1(other) => self.libration_step(center, other, false, at),
            BodyAxes::L2(other) => self.libration_step(center, other, true, at),
            BodyAxes::Rotating { other, ratio } => self.rotating_step(center, other, ratio, at),
            BodyAxes::Local(station) => station.frame(),
        }
    }

    /// Change between frames of any detail, those at Lagrange points with their motion. The results depend on the dates that were asked
    /// for before, as in Orekit; all frames at L1 or L2 that are not in `moving` stand still.
    pub fn moving_transform<T: Detail>(&self, from: BodyFrame, to: BodyFrame, at: Moment, moving: &mut [LagrangeFrame]) -> T {
        let steps: Vec<_> = moving.iter_mut().map(|m| (m.frame, T::from(m.step(self, at)))).collect();
        between(from, to, BodyFrame::parent, |frame| steps.iter().find(|s| s.0 == frame).map_or_else(|| T::step(self, frame, at), |s| s.1))
    }

    /// Position, velocity and acceleration of the origin of one frame in another.
    pub fn origin_in(&self, origin: BodyFrame, frame: BodyFrame, at: Moment) -> [Vector3; 3] {
        self.full_transform(origin, frame, at).apply([Vector3::ZERO; 3])
    }

    /// Position, velocity and acceleration of a center in a frame.
    pub fn state_in(&self, center: Center, frame: BodyFrame, at: Moment) -> [Vector3; 3] {
        let parent = BodyFrame { center: center.parent(), axes: BodyAxes::Icrf };
        let state = self.leg(center, at);
        if parent == frame { state } else { self.full_transform(parent, frame, at).apply(state) }
    }

    /// Velocity of a center in a frame, as Orekit gives it alone.
    pub fn velocity_in(&self, center: Center, frame: BodyFrame, at: Moment) -> Vector3 {
        let parent = BodyFrame { center: center.parent(), axes: BodyAxes::Icrf };
        let [p, v, _] = self.leg(center, at);
        self.transform(parent, frame, at).position_velocity(p, v).1
    }

    /// Position and velocity of a center in a frame along the axes of ICRF, the latter as the derivative that Orekit gets from a date with derivatives.
    pub(crate) fn varied_in(&self, center: Center, frame: BodyFrame, at: Moment) -> (Vector3, Vector3) {
        let leg = |center: Center| center.track().map_or([Vector3::ZERO; 2], |body| self.raw_varied(body, at).map(|u| u.scale(self.sign_and_scale(center))));
        let [p, v] = leg(center);
        let step = |f: BodyFrame| { let [p, v] = leg(f.center); Transform { translation: -p, velocity: -v, ..Transform::IDENTITY } };
        between(BodyFrame { center: center.parent(), axes: BodyAxes::Icrf }, frame, BodyFrame::parent, step).position_velocity(p, v)
    }

    /// Position of a center in a frame, as Orekit gives it alone.
    pub fn position_in(&self, center: Center, frame: BodyFrame, at: Moment) -> Vector3 {
        let parent = BodyFrame { center: center.parent(), axes: BodyAxes::Icrf };
        self.static_transform(parent, frame, at).position(self.leg(center, at)[0])
    }
}

/// A change of frame with as much detail as is wanted: [`StaticTransform`], [`Transform`] or [`FullTransform`].
pub trait Detail: Chain + From<FullTransform> {
    /// The change from the frame above.
    fn step(ephemeris: &Ephemeris, frame: BodyFrame, at: Moment) -> Self;
}

impl Detail for StaticTransform { fn step(e: &Ephemeris, frame: BodyFrame, at: Moment) -> Self { e.static_step(frame, at) } }
impl Detail for Transform { fn step(e: &Ephemeris, frame: BodyFrame, at: Moment) -> Self { e.step(frame, at) } }
impl Detail for FullTransform { fn step(e: &Ephemeris, frame: BodyFrame, at: Moment) -> Self { e.full_step(frame, at) } }

/// A frame at a Lagrange point with its motion, which as in Orekit's `L1Frame` and `L2Frame` comes from interpolation between hourly
/// positions. The hours start at the first date that is asked for.
pub struct LagrangeFrame { frame: BodyFrame, shifting: Shifting }

/// How Orekit follows the points of two bodies.
pub(crate) fn hourly() -> Shifting {
    let grid = Grid { step: JULIAN_DAY / 24.0, series: 100, span: JULIAN_YEAR, gap: 30.0 * JULIAN_DAY };
    Shifting::new(Interpolating::new(5, Conditions::VALUES, grid).expect("the grid can hold these points"))
}

impl LagrangeFrame {
    /// `None` for a frame that is not at a Lagrange point.
    pub fn new(frame: BodyFrame) -> Option<Self> {
        matches!(frame.axes, BodyAxes::L1(_) | BodyAxes::L2(_)).then(|| Self { frame, shifting: hourly() })
    }

    /// The change from the frame along the equator of the center.
    pub fn step(&mut self, ephemeris: &Ephemeris, at: Moment) -> FullTransform {
        self.shifting.at(at.date, &mut |t| ephemeris.static_step(self.frame, Moment::new(t)).into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bodies::poles::{self, pole};
    use crate::time::Epoch;

    #[test]
    fn the_pole_is_z_and_there_is_a_way_between_all_frames() {
        let at = Moment::new(Epoch::J2000);
        for center in Center::ALL {
            let frame = BodyFrame::new(center, BodyAxes::Equator);
            if frame.axes == BodyAxes::Icrf { continue; }
            let q = quaternion(poles::equator::<f64>(center, None, at));
            let [z, x] = pole(center, at);
            assert!((q.apply(z) - Vector3::PLUS_K).norm() < 1e-15);
            // the node of the Earth is given separately and the pole is exactly north at J2000
            assert!((q.apply(x.normalize()) - Vector3::PLUS_I).norm() < 1e-15, "{center:?}");
        }
        for a in Center::ALL {
            let mut frame = Some(BodyFrame::new(a, BodyAxes::Fixed));
            let mut steps = 0;
            while let Some(f) = frame { frame = f.parent(); steps += 1; }
            assert!(steps <= 6);
        }
    }

    #[test]
    fn which_frames_are_still() { assert_eq!([BodyAxes::Icrf, BodyAxes::Equator, BodyAxes::Fixed].map(|axes| BodyFrame { center: Center::Mars, axes }.is_still()), [true, false, false]); }
}
