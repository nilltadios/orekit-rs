//! Attitude laws: how a satellite is oriented, as rotations from the frame of its state to its own axes.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::lof::{from_axes, Lof};
use crate::math::{Convention, Rotation, Vector3};

/// Unit vectors along `u`, along the part of `v` orthogonal to it, and along their cross product.
fn orthonormal(u: Vector3, v: Vector3) -> [Vector3; 3] {
    let c = u.cross(v).normalize();
    [u.normalize(), c.cross(u).normalize(), c]
}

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
    /// Rotation from the inertial frame of `p` and `v` to the satellite. `to_earth` gives the rotation from this frame
    /// to the Earth-fixed one, which only the last two laws use.
    pub fn rotation(&self, p: Vector3, v: Vector3, to_earth: impl FnOnce() -> Rotation) -> Rotation {
        match self {
            Self::Fixed(q) => *q,
            Self::Local(axes, offset) => offset.compose(axes.rotation(p, v), Convention::VectorOperator),
            Self::Nadir(earth) => {
                let q = to_earth();
                let below = Geodetic { altitude: 0.0, ..earth.geodetic(q.apply(p)) };
                towards(q.apply_inverse(earth.position(&below)), p, v)
            }
            Self::Centre(earth) => {
                let q = to_earth();
                towards(q.apply_inverse(central(earth, q.apply(p))), p, v)
            }
        }
    }
}

/// Where the line from the centre to an Earth-fixed position crosses the ellipsoid.
pub(crate) fn central(earth: &Ellipsoid, f: Vector3) -> Vector3 {
    let polar = earth.radius * (1.0 - earth.flattening);
    f.scale(1.0 / Vector3::new(f.x / earth.radius, f.y / earth.radius, f.z / polar).norm())
}

/// The same rotation as Orekit computes it together with its rate, which can differ in the last bits.
pub(crate) fn towards_moving(target: Vector3, p: Vector3, v: Vector3) -> Rotation {
    let sight = target - p;
    Rotation::aligning([sight.normalize(), sight.cross(v).normalize()], [Vector3::PLUS_K, Vector3::PLUS_J])
}

fn towards(target: Vector3, p: Vector3, v: Vector3) -> Rotation {
    let sight = (target - p).normalize();
    let [a, b, c] = orthonormal(sight, sight.cross(v).normalize());
    let [q0, q1, q2, q3] = from_axes([-c, b, a].map(|v| [v.x, v.y, v.z]));
    Rotation::new(q0, q1, q2, q3)
}
