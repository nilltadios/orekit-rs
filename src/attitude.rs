//! Attitude laws: how a satellite is oriented, as rotations from the frame of its state to its own axes.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::{Convention, Rotation, Vector3};

/// Axes that move along the orbit. `u` is towards the satellite, `w` along the angular momentum and `t` along the
/// velocity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LocalAxes {
    /// X along `t`, Z along `w`.
    Tnw,
    /// X along `u`, Z along `w`; Orekit's `LVLH` is the same.
    Qsw,
    /// Z along `-u`, Y along `-w`; Orekit's `VVLH` is the same.
    LvlhCcsds,
    /// X along `t`, Y along `w`.
    Vnc,
    /// X towards the ascending node, Z along `w`.
    Eqw,
    /// Y along `t`, Z along `w`.
    Ntw,
    /// Z along `u`, X towards the east.
    Enu,
    /// Z along `-u`, Y towards the east.
    Ned,
}

impl LocalAxes {
    pub const ALL: [Self; 8] = [Self::Tnw, Self::Qsw, Self::LvlhCcsds, Self::Vnc, Self::Eqw, Self::Ntw, Self::Enu, Self::Ned];

    /// Rotation from the inertial frame of `p` and `v` to these axes.
    pub fn rotation(self, p: Vector3, v: Vector3) -> Rotation {
        let w = p.cross(v);
        let east = || if p.x == 0.0 && p.y == 0.0 { Vector3::PLUS_J } else { Vector3::new(-p.y, p.x, 0.0) };
        let (main, second) = match self {
            Self::Tnw | Self::Vnc | Self::Ntw => (v, w),
            Self::Qsw | Self::LvlhCcsds => (p, w),
            Self::Eqw => (Vector3::new(-w.y, w.x, 0.0), w),
            Self::Enu | Self::Ned => (p, east()),
        };
        let [a, b, c] = orthonormal(main, second);
        from_axes(match self {
            Self::Tnw | Self::Qsw | Self::Eqw => [a, -c, b],
            Self::LvlhCcsds => [-c, -b, -a],
            Self::Vnc => [a, b, c],
            Self::Ntw => [c, a, b],
            Self::Enu => [b, c, a],
            Self::Ned => [c, b, -a],
        })
    }
}

/// Unit vectors along `u`, along the part of `v` orthogonal to it, and along their cross product.
fn orthonormal(u: Vector3, v: Vector3) -> [Vector3; 3] {
    let c = u.cross(v).normalize();
    [u.normalize(), c.cross(u).normalize(), c]
}

/// The rotation to axes given by their unit vectors.
fn from_axes([x, y, z]: [Vector3; 3]) -> Rotation {
    // start from a component that is not small
    let quarter = |s: f64| { let q = 0.5 * (s + 1.0).sqrt(); (q, 0.25 / q) };
    let s = x.x + y.y + z.z;
    if s > -0.19 {
        let (q, k) = quarter(s);
        return Rotation::new(q, k * (y.z - z.y), k * (z.x - x.z), k * (x.y - y.x));
    }
    let s = x.x - y.y - z.z;
    if s > -0.19 {
        let (q, k) = quarter(s);
        return Rotation::new(k * (y.z - z.y), q, k * (x.y + y.x), k * (x.z + z.x));
    }
    let s = y.y - x.x - z.z;
    if s > -0.19 {
        let (q, k) = quarter(s);
        return Rotation::new(k * (z.x - x.z), k * (x.y + y.x), q, k * (z.y + y.z));
    }
    let (q, k) = quarter(z.z - x.x - y.y);
    Rotation::new(k * (x.y - y.x), k * (x.z + z.x), k * (z.y + y.z), q)
}

/// How the satellite is oriented.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Attitude {
    /// Constant in the inertial frame; the identity follows its axes.
    Fixed(Rotation),
    /// Local axes, followed by a constant rotation.
    Local(LocalAxes, Rotation),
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
                let f = q.apply(p);
                let polar = earth.radius * (1.0 - earth.flattening);
                let scaled = Vector3::new(f.x / earth.radius, f.y / earth.radius, f.z / polar);
                towards(q.apply_inverse(f.scale(1.0 / scaled.norm())), p, v)
            }
        }
    }
}

fn towards(target: Vector3, p: Vector3, v: Vector3) -> Rotation {
    let sight = (target - p).normalize();
    let [a, b, c] = orthonormal(sight, sight.cross(v).normalize());
    from_axes([-c, b, a])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_axes_point_where_they_say() {
        let (p, v) = (Vector3::new(5e6, 4e6, 3e6), Vector3::new(-4e3, 1e3, 6e3));
        let (up, along, out) = (p.normalize(), v.normalize(), p.cross(v).normalize());
        let east = Vector3::new(-p.y, p.x, 0.0).normalize();
        let node = Vector3::PLUS_K.cross(out).normalize();
        let (x, y, z) = (Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K);
        for (axes, first, second) in [(LocalAxes::Tnw, (along, x), (out, z)), (LocalAxes::Qsw, (up, x), (out, z)),
            (LocalAxes::LvlhCcsds, (up, -z), (out, -y)), (LocalAxes::Vnc, (along, x), (out, y)), (LocalAxes::Eqw, (node, x), (out, z)),
            (LocalAxes::Ntw, (along, y), (out, z)), (LocalAxes::Enu, (up, z), (east, x)), (LocalAxes::Ned, (up, -z), (east, y))] {
            let q = axes.rotation(p, v);
            for (from, to) in [first, second] { assert!((q.apply(from) - to).norm() < 1e-14, "{axes:?}"); }
        }
    }
}
