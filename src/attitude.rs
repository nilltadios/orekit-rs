//! Attitude laws: how a satellite is oriented, as rotations from the frame of its state to its own axes. [`Attitude`] gives
//! the rotation alone, and the functions the rotation with its rate and acceleration, a [`Motion`].
mod framed;
mod free;
mod guidance;
mod law;
mod moving;
mod sequence;
mod table;
pub use crate::ccsds::Motion;
pub use framed::{Aligned, Blender, Blending, Builder, Event, FieldSky, Following, Framed, Ground, Look, Mark, Moving, Relative, Relay, Seen, Sky, Switching, Transition};
pub use free::{FieldTorqueFree, Inertia, TorqueFree};
pub use guidance::{Blend, Change, Dated, Duration, Guidance, Listener, Path, Turning};
pub(crate) use guidance::{Course, Guide, World};
pub use law::{Law, Yaw};
pub(crate) use law::Around;
pub(crate) use moving::too_large;
pub use moving::{aligned, celestial, compensated, facing, seen, sight_shifts, spinning, steered, Direction, State, Target};
use moving::span;
pub use sequence::{Failed, Sequence, Switch, Timeline};
pub use table::Table;

use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus};
use crate::lof::{from_axes, Lof};
use crate::geodetic;
use crate::math::gradient::{Real, Triple};
use crate::math::{Convention, Rotation, Vector3};

/// Two directions along one line, or one without a length, give no axes: Hipparchus fails at the vector that is across both.
#[cold]
pub(crate) fn no_axes() -> Error { Hipparchus::CannotNormalizeAZeroNormVector.into() }

#[cold]
pub(crate) fn no_body() -> Error { Error::refused("the law looks at a body, and there is no ephemeris") }

/// Orekit has no message of its own for laws of which there are none.
#[cold]
pub(crate) fn no_law() -> Error { Error::unchecked("there are no laws to choose from") }

/// How the satellite is oriented.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Attitude {
    /// Constant in the inertial frame; the identity follows its axes.
    Fixed(Rotation),
    /// Local axes, followed by a constant rotation.
    Local(Lof, Rotation),
    /// Z towards the point of the ellipsoid right below, with the velocity in the XZ plane.
    Nadir(Ellipsoid),
    /// The same towards the point of the ellipsoid in the direction of the Earth's centre.
    Centre(Ellipsoid),
}

impl Attitude {
    /// Whether the satellite has an attitude with its rate here: some local axes do not exist for every motion.
    pub fn is_defined(&self, p: Vector3, v: Vector3) -> bool { if let Self::Local(axes, _) = self { axes.is_defined_with_rate(p, v) } else { true } }

    /// Whether `q`, which this law gave, shows that the satellite has none of its local axes. Orekit then fails, even for an engine without thrust.
    pub(crate) fn has_no_axes(&self, q: Rotation) -> bool { matches!(self, Self::Local(..)) && q.q0.is_nan() }

    /// Rotation from the inertial frame of `p` and `v` to the satellite. `to_earth` gives the rotation from this frame
    /// to the Earth-fixed one, which only the last two laws use.
    pub fn rotation(&self, p: Vector3, v: Vector3, to_earth: impl FnOnce() -> Rotation) -> Rotation {
        match self {
            Self::Fixed(q) => *q,
            Self::Local(axes, offset) => offset.compose(axes.rotation(p, v), Convention::VectorOperator),
            Self::Nadir(earth) => {
                let q = to_earth();
                pointing(q.apply_inverse(earth.below(q.apply(p))), p, v)
            }
            Self::Centre(earth) => {
                let q = to_earth();
                pointing(q.apply_inverse(central(earth, q.apply(p))), p, v)
            }
        }
    }

    /// The same as Orekit computes it together with its rate, which can differ in the last bits. The first of the rotations to the Earth-fixed
    /// frame is as it comes with derivatives.
    pub(crate) fn rotation_with_rate(&self, p: Vector3, v: Vector3, [to_earth, to_centre]: [&dyn Fn() -> Rotation; 2]) -> Rotation {
        match self {
            Self::Nadir(earth) => {
                let q = to_earth();
                towards_moving(q.apply_inverse(geodetic::below(earth, q.apply(p))), p, v)
            }
            Self::Centre(earth) => {
                let q = to_centre();
                towards_moving(q.apply_inverse(central(earth, q.apply(p))), p, v)
            }
            law => law.rotation(p, v, || Rotation::IDENTITY),
        }
    }
}

/// Where the line from the centre to an Earth-fixed position crosses the ellipsoid.
pub(crate) fn central(earth: &Ellipsoid, f: Vector3) -> Vector3 {
    let polar = earth.radius * (1.0 - earth.flattening);
    f.scale(1.0 / Vector3::new(f.x / earth.radius, f.y / earth.radius, f.z / polar).norm())
}

pub(crate) fn towards_moving(target: Vector3, p: Vector3, v: Vector3) -> Rotation {
    let sight = target - p;
    Rotation::aligning([sight.normalize(), sight.cross(v).normalize()], [Vector3::PLUS_K, Vector3::PLUS_J])
}

pub(crate) fn pointing(target: Vector3, p: Vector3, v: Vector3) -> Rotation {
    let [q0, q1, q2, q3] = towards::<f64>(target.into(), p.into(), v.into(), false);
    Rotation::new(q0, q1, q2, q3)
}

/// Quaternion to axes with Z towards the target and the velocity in the XZ plane; `moving` as Orekit computes it together with its rate.
pub(crate) fn towards<T: Real>(target: Triple<T>, p: Triple<T>, v: Triple<T>, moving: bool) -> [T; 4] {
    let line = target - p;
    let sight = line.normalize();
    let normal = if moving { line } else { sight }.cross(v).normalize();
    let c = sight.cross(normal).normalize();
    let b = c.cross(sight).normalize();
    from_axes([c.0.map(|c| -c), b.0, sight.normalize().0])
}
