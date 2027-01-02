//! Local orbital frames, whose axes follow the position and velocity of a satellite.
pub mod field;

use crate::ccsds::Motion;
use crate::frames::dual::{Dual, DualRotation};
use crate::frames::{FullTransform, Spin, Transform};
use crate::math::second::Second;
use crate::math::vector::linear_combination;
use crate::math::{Convention, Rotation, Vector3};
use std::array::from_fn;
use std::ops::{Add, Mul, Neg, Sub};

/// Axes of a local orbital frame.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axes {
    /// X along the velocity, Z along the momentum.
    Tnw,
    /// X along the position, Z along the momentum: two names for the same axes.
    Qsw, Lvlh,
    /// Z towards the Earth, Y opposite to the momentum: also two names.
    LvlhCcsds, Vvlh,
    /// X along the velocity, Y along the momentum.
    Vnc,
    /// X towards the ascending node, Z along the momentum.
    Eqw,
    /// Y along the velocity, Z along the momentum.
    Ntw,
    /// East, north, up, and north, east, down, from the direction of the satellite as seen from the center.
    Enu, Ned,
}

/// A local orbital frame. An inertial one follows the satellite but is taken as not rotating.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lof { pub axes: Axes, pub inertial: bool }

impl Lof {
    /// By name, as in Orekit's `LOFType`.
    pub fn from_name(name: &str) -> Option<Self> {
        let (axes, inertial) = name.strip_suffix("_INERTIAL").map_or((name, false), |n| (n, true));
        let axes = match axes {
            "TNW" => Axes::Tnw, "QSW" => Axes::Qsw, "LVLH" => Axes::Lvlh, "LVLH_CCSDS" => Axes::LvlhCcsds, "VVLH" => Axes::Vvlh,
            "VNC" => Axes::Vnc, "NTW" => Axes::Ntw,
            "EQW" if !inertial => return Some(Self { axes: Axes::Eqw, inertial: true }),
            "ENU" if !inertial => Axes::Enu, "NED" if !inertial => Axes::Ned,
            _ => return None,
        };
        Some(Self { axes, inertial })
    }

    /// Rotation from the inertial frame of `p` and `v`. The result is not a number if they do not define the axes.
    pub fn rotation(self, p: Vector3, v: Vector3) -> Rotation {
        let [q0, q1, q2, q3] = quaternion(self.axes, p.into(), v.into(), p.x == 0.0 && p.y == 0.0);
        Rotation::new(q0, q1, q2, q3)
    }

    /// Whether these axes exist: not if the motion is straight up or down, or so fast that the square of a product is infinite, nor along a velocity of zero, nor [`Axes::Eqw`] for a satellite that stays exactly above the equator. Orekit fails there.
    pub fn is_defined(self, p: Vector3, v: Vector3) -> bool {
        let (a, b) = directions(self.axes, p.into(), v.into(), p.x == 0.0 && p.y == 0.0);
        let across = a.cross(b).0;
        let square = across.iter().map(|x| x * x).sum::<f64>();
        a.0 != [0.0; 3] && square != 0.0 && (square != f64::INFINITY || across.iter().any(|x| x.is_infinite()))
    }

    /// The same where Orekit asks for the rate of the axes as well: those that point to the East do not exist then right above a pole for a satellite that moves on.
    pub fn is_defined_with_rate(self, p: Vector3, v: Vector3) -> bool {
        let leaves_pole = !self.inertial && matches!(self.axes, Axes::Enu | Axes::Ned) && p.x == 0.0 && p.y == 0.0 && (v.x != 0.0 || v.y != 0.0);
        !leaves_pole && self.is_defined(p, v)
    }

    /// Quaternion of [`Lof::rotation`], for numbers of any kind.
    pub(crate) fn quaternion<T: Number>(self, p: [T; 3], v: [T; 3]) -> [T; 4] {
        quaternion(self.axes, Axis(p), Axis(v), p[0].value() == 0.0 && p[1].value() == 0.0)
    }

    /// Change of frame from the inertial frame of `p` and `v` to this one, centered on the satellite.
    ///
    /// A zero acceleration `a` counts as unknown. The angular velocity is then that of the position, whatever the axes, as
    /// in Orekit; it does not fit axes along the velocity unless the orbit is circular, nor [`Axes::Enu`] and [`Axes::Ned`].
    pub fn transform(self, p: Vector3, v: Vector3, a: Vector3) -> Transform {
        if self.inertial {
            return Transform { translation: -p, velocity: Vector3::ZERO, spin: Spin { rotation: self.rotation(p, v), rate: Vector3::ZERO } };
        }
        let spin = if a == Vector3::ZERO {
            let rotation = self.rotation(p, v);
            Spin { rotation, rate: rotation.apply(p.cross(v)).scale(1.0 / p.norm_sq()) }
        } else {
            let at_pole = [p.x, p.y, v.x, v.y, a.x, a.y] == [0.0; 6];
            let moving = |x: Vector3, d: Vector3| Axis([Dual { v: x.x, d: d.x }, Dual { v: x.y, d: d.y }, Dual { v: x.z, d: d.z }]);
            DualRotation(quaternion(self.axes, moving(p, v), moving(v, a), at_pole)).spin()
        };
        Transform { translation: -p, velocity: -v, spin }
    }

    /// Rotation from the inertial frame of `p`, `v` and `a` with its rate and acceleration, those of a Keplerian orbit. A zero
    /// acceleration counts as unknown, see [`Lof::transform`].
    pub fn motion(self, p: Vector3, v: Vector3, a: Vector3) -> Motion {
        if self.inertial { return Motion::still(self.rotation(p, v)); }
        if a == Vector3::ZERO {
            let Spin { rotation, rate } = self.transform(p, v, a).spin;
            return Motion::uniform(rotation, rate);
        }
        let at_pole = [p.x, p.y, v.x, v.y, a.x, a.y] == [0.0; 6];
        Motion::of(quaternion(self.axes, Axis(Second::vector(p, v, a)), Axis(Second::vector(v, a, keplerian_jerk(p, v, a))), at_pole))
    }

    /// The change of frame of [`Lof::transform`] with accelerations.
    pub fn full(self, [p, v, a]: [Vector3; 3]) -> FullTransform {
        let still = FullTransform { translation: -p, turn: self.motion(p, v, a), ..FullTransform::IDENTITY };
        if self.inertial { still } else { FullTransform { velocity: -v, acceleration: -a, ..still } }
    }

    /// Change of frame between two local orbital frames of one satellite.
    pub fn to(self, other: Self, p: Vector3, v: Vector3, a: Vector3) -> Transform {
        if self == other { Transform::IDENTITY } else { self.transform(p, v, a).inverse().then(&other.transform(p, v, a)) }
    }

    /// Rotation between two local orbital frames of one satellite.
    pub fn rotation_to(self, other: Self, p: Vector3, v: Vector3) -> Rotation {
        if self == other { Rotation::IDENTITY } else { self.rotation(p, v).revert().compose(other.rotation(p, v), Convention::FrameTransform) }
    }
}

/// Derivative of the acceleration in two-body motion.
pub(crate) fn keplerian_jerk(p: Vector3, v: Vector3, a: Vector3) -> Vector3 {
    let r2 = p.norm_sq();
    Vector3::combine([-3.0 * (p.dot(v) / r2), -(a.norm() / r2.sqrt())], [a, v])
}

/// Plain numbers and numbers with their time derivative.
#[doc(hidden)]
pub trait Number: Copy + Add<Output = Self> + Sub<Output = Self> + Neg<Output = Self> + Mul<Output = Self> + Mul<f64, Output = Self> {
    const ZERO: Self;
    const ONE: Self;
    fn value(self) -> f64;
    /// a[0] * b[0] + a[1] * b[1], compensated.
    fn combine(a: [Self; 2], b: [Self; 2]) -> Self;
    fn square(self) -> Self;
    fn sqrt(self) -> Self;
    fn inverse(self) -> Self;
    /// This number and one, as Hipparchus adds a constant: a derivative that is -0 stays that.
    fn and_one(self) -> Self { -(-self - Self::ONE) }
}

impl Number for f64 {
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    fn value(self) -> f64 { self }
    fn combine(a: [Self; 2], b: [Self; 2]) -> Self { linear_combination(a, b) }
    fn square(self) -> Self { self * self }
    fn sqrt(self) -> Self { self.sqrt() }
    fn inverse(self) -> Self { 1.0 / self }
}

impl Number for Dual {
    const ZERO: Self = Self::constant(0.0);
    const ONE: Self = Self::constant(1.0);
    fn value(self) -> f64 { self.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self { v: linear_combination([a.v, b.v], [x.v, y.v]), d: linear_combination([a.v, a.d, b.v, b.d], [x.d, x.v, y.d, y.v]) }
    }
    fn square(self) -> Self { Self { v: self.v * self.v, d: 2.0 * self.v * self.d } }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        Self { v, d: self.d / (2.0 * v) }
    }
    fn inverse(self) -> Self {
        let v = 1.0 / self.v;
        Self { v, d: -self.d * (v * v) }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Axis<T>(pub [T; 3]);

impl From<Vector3> for Axis<f64> { fn from(v: Vector3) -> Self { Self([v.x, v.y, v.z]) } }

impl<T: Number> Axis<T> {
    pub fn cross(self, b: Self) -> Self {
        let (Self([ax, ay, az]), Self([bx, by, bz])) = (self, b);
        Self([T::combine([ay, -az], [bz, by]), T::combine([az, -ax], [bx, bz]), T::combine([ax, -ay], [by, bx])])
    }
    pub fn normalize(self) -> Self {
        let [x, y, z] = self.0;
        let k = (x.square() + y.square() + z.square()).sqrt().inverse();
        Self(self.0.map(|c| c * k))
    }
    pub fn opposite(self) -> Self { Self(self.0.map(|c| -c)) }
}

/// The two directions from which the axes are made; `at_pole` if east is undefined.
#[inline(always)]
fn directions<T: Number>(axes: Axes, p: Axis<T>, v: Axis<T>, at_pole: bool) -> (Axis<T>, Axis<T>) {
    // `first` is kept, `second` is made orthogonal to it
    match axes {
        Axes::Tnw | Axes::Vnc | Axes::Ntw => (v, p.cross(v)),
        Axes::Qsw | Axes::Lvlh | Axes::LvlhCcsds | Axes::Vvlh => (p, p.cross(v)),
        Axes::Eqw => {
            let m = p.cross(v);
            (Axis([-m.0[1], m.0[0], T::ZERO]), m)
        }
        Axes::Enu | Axes::Ned => (p, Axis(if at_pole { [T::ZERO, T::ONE, T::ZERO] } else { [-p.0[1], p.0[0], T::ZERO] })),
    }
}

/// Quaternion from the inertial frame to the local one; `at_pole` if east is undefined.
fn quaternion<T: Number>(axes: Axes, p: Axis<T>, v: Axis<T>, at_pole: bool) -> [T; 4] {
    let (first, second) = directions(axes, p, v, at_pole);
    let third = first.cross(second).normalize();
    let (first, second) = (first.normalize(), third.cross(first).normalize());
    let [x, y, z] = match axes {
        Axes::Tnw | Axes::Qsw | Axes::Lvlh | Axes::Eqw => [first, third.opposite(), second],
        Axes::LvlhCcsds | Axes::Vvlh => [third.opposite(), second.opposite(), first.opposite()],
        Axes::Vnc => [first, second, third],
        Axes::Ntw => [third, first, second],
        Axes::Enu => [second, third, first],
        Axes::Ned => [third, second, first.opposite()],
    };
    let mut m = [x.0, y.0, z.0];
    if m.iter().flatten().any(|c| c.value() == 0.0) {
        // the signs of zeros come from the whole product of these axes and of those they turn into
        let unit = |i: usize, sign: f64| Axis(from_fn(|j| if i == j { T::ONE * sign } else { T::ZERO }));
        let (a, b) = match axes {
            Axes::Tnw | Axes::Qsw | Axes::Lvlh | Axes::Eqw => (unit(0, 1.0), unit(2, 1.0)),
            Axes::LvlhCcsds | Axes::Vvlh => (unit(2, -1.0), unit(1, -1.0)),
            Axes::Vnc => (unit(0, 1.0), unit(1, 1.0)),
            Axes::Ntw => (unit(1, 1.0), unit(2, 1.0)),
            Axes::Enu => (unit(2, 1.0), unit(0, 1.0)),
            Axes::Ned => (unit(2, -1.0), unit(1, 1.0)),
        };
        let c = a.cross(b).normalize();
        let b = c.cross(a).normalize();
        m = from_fn(|j| from_fn(|i| first.0[i] * a.0[j] + second.0[i] * b.0[j] + third.0[i] * c.0[j]));
    }
    from_axes(m)
}

/// Quaternion of the change to a frame with the given axes.
pub(crate) fn from_axes<T: Number>(axes: [[T; 3]; 3]) -> [T; 4] { from_axes_with(axes, T::sqrt) }

/// The same with another way to round square roots.
#[inline(always)]
pub(crate) fn from_axes_with<T: Number>([x, y, z]: [[T; 3]; 3], root: impl Fn(T) -> T) -> [T; 4] {
    // the largest component is found first, so that nothing is divided by a small number
    let large = |s: T| {
        let q = root(s.and_one()) * 0.5;
        (q, q.inverse() * 0.25)
    };
    let s = x[0] + y[1] + z[2];
    if s.value() > -0.19 {
        let (q, k) = large(s);
        return [q, k * (y[2] - z[1]), k * (z[0] - x[2]), k * (x[1] - y[0])];
    }
    let s = x[0] - y[1] - z[2];
    if s.value() > -0.19 {
        let (q, k) = large(s);
        return [k * (y[2] - z[1]), q, k * (x[1] + y[0]), k * (x[2] + z[0])];
    }
    let s = y[1] - x[0] - z[2];
    if s.value() > -0.19 {
        let (q, k) = large(s);
        return [k * (z[0] - x[2]), k * (x[1] + y[0]), q, k * (z[1] + y[2])];
    }
    let (q, k) = large(z[2] - x[0] - y[1]);
    [k * (x[1] - y[0]), k * (x[2] + z[0]), k * (z[1] + y[2]), q]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Nor are they defined without a place or a velocity, even if the other is no number.
    #[test]
    fn axes_without_a_length() {
        let (p, zero, none) = (Vector3::new(7e6, 1e5, 2e5), Vector3::ZERO, Vector3::new(f64::NAN, f64::NAN, f64::NAN));
        let defined = |p, v| Lof { axes: Axes::Qsw, inertial: false }.is_defined(p, v);
        assert_eq!([defined(p, Vector3::new(1.0, 7e3, 0.0)), defined(zero, none), defined(p, p), defined(p, zero)], [true, false, false, false]);
    }

    /// East is undefined above the poles only, not for all places without a part along y.
    #[test]
    fn east_of_a_place_without_y() {
        let axes = Lof { axes: Axes::Enu, inertial: false };
        let (p, v) = (Vector3::new(5e6, 0.0, 5e6), Vector3::new(-4e3, 1e3, 4e3));
        let [q0, q1, q2, q3] = axes.quaternion([p.x, p.y, p.z], [v.x, v.y, v.z]);
        let wanted = axes.rotation(p, v);
        assert_eq!(Rotation::new(q0, q1, q2, q3), wanted);
        assert!((wanted.apply(Vector3::PLUS_J).x - 1.0).abs() < 1e-15);
    }

    #[test]
    fn some_places_have_no_axes() {
        let axes = Lof { axes: Axes::Ned, inertial: false };
        let (p, v) = (Vector3::new(5e6, 4e6, 3e6), Vector3::new(-4e3, 1e3, 6e3));
        assert!(axes.is_defined(p, v) && !axes.is_defined(Vector3::ZERO, v));
        let above = Vector3::new(0.0, 0.0, 7e6);
        assert!(axes.is_defined(above, v) && !axes.is_defined_with_rate(above, v) && axes.is_defined_with_rate(p, v));
        assert!(Lof { inertial: true, ..axes }.is_defined_with_rate(above, v) && axes.is_defined_with_rate(above, Vector3::new(0.0, 0.0, 1e3)));
    }

    #[test]
    fn local_axes_point_where_they_say() {
        let (p, v) = (Vector3::new(5e6, 4e6, 3e6), Vector3::new(-4e3, 1e3, 6e3));
        let (up, along, out) = (p.normalize(), v.normalize(), p.cross(v).normalize());
        let east = Vector3::new(-p.y, p.x, 0.0).normalize();
        let node = Vector3::PLUS_K.cross(out).normalize();
        let (x, y, z) = (Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K);
        for (axes, first, second) in [(Axes::Tnw, (along, x), (out, z)), (Axes::Qsw, (up, x), (out, z)),
            (Axes::LvlhCcsds, (up, -z), (out, -y)), (Axes::Vnc, (along, x), (out, y)), (Axes::Eqw, (node, x), (out, z)),
            (Axes::Ntw, (along, y), (out, z)), (Axes::Enu, (up, z), (east, x)), (Axes::Ned, (up, -z), (east, y))] {
            let q = Lof { axes, inertial: false }.rotation(p, v);
            for (from, to) in [first, second] { assert!((q.apply(from) - to).norm() < 1e-14, "{axes:?}"); }
        }
    }

    /// Only right above a pole there is no East.
    #[test]
    fn east_is_known_next_to_the_pole() {
        for name in ["ENU", "NED"] {
            let axes = Lof::from_name(name).unwrap();
            let v = Vector3::new(1.0, 7e3, 3.0);
            assert_eq!([Vector3::new(7e6, 0.0, 1e6), Vector3::new(0.0, 7e6, 1e6), Vector3::new(0.0, 0.0, 7e6)].map(|p| axes.is_defined_with_rate(p, v)), [true, true, false]);
            // the axes do not jump where one coordinate is zero
            for p in [Vector3::new(7e6, 0.0, 1e6), Vector3::new(0.0, 7e6, 1e6)] {
                let turn = |p: Vector3| axes.rotation(p, v);
                assert!(turn(p).compose_inverse(turn(p + Vector3::new(1e-3, 1e-3, 0.0)), crate::math::rotation::Convention::VectorOperator).angle() < 1e-9, "{name}");
            }
        }
    }
}
