//! Frames centered on the Sun, the Moon, the planets and the barycenters of the ephemeris.
//!
//! As in Orekit, GCRF is the root. The solar system barycenter hangs below the Earth-Moon barycenter, and the Sun and the planets
//! below that. Each body carries a frame aligned with ICRF, then one along its equator, then one that turns with it.
use super::poles::{equator, prime_meridian, turning_meridian};
use super::{Body, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::frames::{between, FullTransform, Spin, StaticTransform, Transform};
use crate::frames::dual::{Dual, DualRotation};
use crate::math::second::Second;
use crate::math::{Convention, Rotation, Vector3};

/// What a frame is centered on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Center { Mercury, Venus, EarthMoon, Mars, Jupiter, Saturn, Uranus, Neptune, Pluto, Moon, Sun, Earth, SolarSystem }

impl Center {
    pub const ALL: [Self; 13] = [Self::Mercury, Self::Venus, Self::EarthMoon, Self::Mars, Self::Jupiter, Self::Saturn, Self::Uranus,
        Self::Neptune, Self::Pluto, Self::Moon, Self::Sun, Self::Earth, Self::SolarSystem];

    /// The body whose track in the ephemeris leads from the parent to this point, `None` for the Earth. For the solar system
    /// barycenter it leads the other way.
    fn track(self) -> Option<Body> {
        Some(match self { Self::Earth => return None, Self::SolarSystem => Body::EarthMoon, Self::EarthMoon => Body::Moon, _ => Body::ALL[self as usize] })
    }
    fn parent(self) -> Self {
        match self { Self::Earth | Self::Moon | Self::EarthMoon => Self::Earth, Self::SolarSystem => Self::EarthMoon, _ => Self::SolarSystem }
    }
}

impl From<Body> for Center { fn from(body: Body) -> Self { Self::ALL[body as usize] } }

/// How a frame is turned.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum BodyAxes {
    /// Aligned with ICRF.
    Icrf,
    /// z along the rotation axis of the body, x towards the node of its equator.
    Equator,
    /// Turning with the body, x through its prime meridian.
    Fixed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BodyFrame { center: Center, axes: BodyAxes }

impl BodyFrame {
    /// The frame aligned with ICRF at the center of the Earth.
    pub const GCRF: Self = Self { center: Center::Earth, axes: BodyAxes::Icrf };

    /// The barycenters only have axes aligned with ICRF, which stand for the others.
    pub fn new(center: Center, axes: BodyAxes) -> Self {
        Self { center, axes: if matches!(center, Center::EarthMoon | Center::SolarSystem) { BodyAxes::Icrf } else { axes } }
    }

    fn parent(self) -> Option<Self> {
        let Self { center, axes } = self;
        Some(match axes {
            BodyAxes::Fixed => Self { center, axes: BodyAxes::Equator },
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
    fn sign_and_scale(&self, center: Center) -> f64 {
        match center { Center::SolarSystem => -1.0, Center::EarthMoon => 1.0 / (1.0 + self.earth_moon_ratio), _ => 1.0 }
    }

    /// Position, velocity and acceleration of a point from the one it hangs below, along ICRF.
    fn leg(&self, center: Center, at: Moment) -> [Vector3; 3] {
        let Some(body) = center.track() else { return [Vector3::ZERO; 3] };
        let ((p, v), k) = (self.raw(body, at), self.sign_and_scale(center));
        [p, v, self.raw_acceleration(body, at)].map(|u| u.scale(k))
    }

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
            BodyAxes::Equator => FullTransform { translation: STAY, velocity: STAY, acceleration: STAY, turn: Motion::of(equator::<Second>(center, at)) },
            BodyAxes::Fixed => {
                let (angle, rate) = turning_meridian(center, at);
                FullTransform { turn: Motion::uniform(meridian(angle), Vector3::PLUS_K.scale(rate)), ..still }
            }
        }
    }

    /// Change between frames.
    pub fn transform(&self, from: BodyFrame, to: BodyFrame, at: Moment) -> Transform {
        between(from, to, BodyFrame::parent, |frame| self.step(frame, at))
    }

    fn step(&self, frame: BodyFrame, at: Moment) -> Transform {
        let BodyFrame { center, axes } = frame;
        if axes == BodyAxes::Equator {
            return Transform { translation: STAY, velocity: STAY, spin: DualRotation(equator::<Dual>(center, at)).spin() };
        }
        let FullTransform { translation, velocity, turn, .. } = self.full_step(frame, at);
        Transform { translation, velocity, spin: Spin { rotation: turn.rotation, rate: turn.rate } }
    }

    /// Change between frames for positions only. Its last digits can differ from those of the others, as in Orekit.
    pub fn static_transform(&self, from: BodyFrame, to: BodyFrame, at: Moment) -> StaticTransform {
        between(from, to, BodyFrame::parent, |BodyFrame { center, axes }| match axes {
            BodyAxes::Icrf => StaticTransform { translation: -self.leg(center, at)[0], rotation: Rotation::IDENTITY },
            BodyAxes::Equator => StaticTransform { translation: STAY, rotation: quaternion(equator::<f64>(center, at)) },
            BodyAxes::Fixed => StaticTransform { translation: Vector3::ZERO, rotation: meridian(prime_meridian(center, at)) },
        })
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

    /// Position of a center in a frame, as Orekit gives it alone.
    pub fn position_in(&self, center: Center, frame: BodyFrame, at: Moment) -> Vector3 {
        let parent = BodyFrame { center: center.parent(), axes: BodyAxes::Icrf };
        self.static_transform(parent, frame, at).position(self.leg(center, at)[0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bodies::poles::pole;
    use crate::time::Epoch;

    #[test]
    fn the_pole_is_z_and_there_is_a_way_between_all_frames() {
        let at = Moment::new(Epoch::J2000);
        for center in Center::ALL {
            let frame = BodyFrame::new(center, BodyAxes::Equator);
            if frame.axes == BodyAxes::Icrf { continue; }
            let q = quaternion(equator::<f64>(center, at));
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
}
