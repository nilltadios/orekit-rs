//! Small effects of gravitation and of accelerated frames.
use super::Satellite;
use crate::bodies::{Ephemeris, Moment};
use crate::math::fast::to_radians;
use crate::math::{Rotation, Vector3};
use crate::propagation::C2;
use crate::time::Epoch;
use std::fmt;
use std::sync::Arc;

/// Second term of equation 10.12 in the IERS 2010 conventions, given the pole of the central body.
pub(super) fn lense_thirring(gm: f64, s: &Satellite, pole: Vector3) -> Vector3 {
    // angular momentum of the Earth per unit of mass
    let j = pole.scale(9.8e8);
    let r = s.p.norm();
    let r2 = r * r;
    Vector3::combine([3.0 * s.p.dot(j) / r2, 1.0], [s.p.cross(s.v), s.v.cross(j)]).scale(2.0 * gm / (r2 * r * C2))
}

/// Third term. As in Orekit, the motion of the Earth is taken along axes that turn with the Sun's equator, but the velocity
/// of the satellite along those of GCRF.
pub(super) fn de_sitter(gm: f64, ephemeris: &Ephemeris, s: &Satellite) -> Vector3 {
    let (turning, r3) = turning_of_earth(ephemeris, s.date);
    turning.cross(s.v).scale(-3.0 * gm / (C2 * r3))
}

/// The opposite of the angular momentum of the Earth around the Sun per unit of mass, and the cube of its distance.
pub(super) fn turning_of_earth(ephemeris: &Ephemeris, date: Epoch) -> (Vector3, f64) {
    let pole = Vector3::from_angles(to_radians(286.13), to_radians(63.87));
    let axes = Rotation::aligning([pole, Vector3::PLUS_K.cross(pole)], [Vector3::PLUS_K, Vector3::PLUS_I]);
    let (p, v) = ephemeris.earth_from_sun(Moment::new(date));
    let (p, v) = (axes.apply(p), axes.apply(v));
    let r = p.norm();
    (v.cross(p), r * r * r)
}

/// How flat a body is: always the same or by the date, as for `J2OnlyPerturbation` with a function or with the harmonics of a gravity field.
#[derive(Clone)]
pub enum J2 { Constant(f64), ByDate(Arc<dyn Fn(Epoch) -> f64 + Send + Sync>) }

impl From<f64> for J2 { fn from(j2: f64) -> Self { Self::Constant(j2) } }

impl J2 { pub(crate) fn at(&self, date: Epoch) -> f64 { match self { Self::Constant(j2) => *j2, Self::ByDate(of) => of(date) } } }

impl fmt::Debug for J2 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { match self { Self::Constant(j2) => write!(f, "{j2:?}"), Self::ByDate(_) => f.write_str("by date") } }
}

/// In Earth-fixed axes.
pub(super) fn only_j2(p: Vector3, gm: f64, radius: f64, j2: f64) -> Vector3 {
    let r2 = p.norm_sq();
    let five = 5.0 * (p.z * p.z) / r2;
    let less = five - 1.0;
    let factor = 3.0 * j2 * gm * (radius * radius / r2) / (2.0 * (r2 * r2.sqrt()));
    Vector3::new(p.x * less, p.y * less, p.z * (five - 3.0)).scale(factor)
}

/// The opposite of the acceleration of the Earth.
pub(super) fn falling(ephemeris: &Ephemeris, date: Epoch) -> Vector3 { -ephemeris.acceleration_of_earth(Moment::new(date)) }

/// What a frame that turns with the Earth adds: Coriolis and centrifugal accelerations of a state in that frame, given its rate
/// (`InertialForces` in such a frame).
pub fn turning(rate: Vector3, p: Vector3, v: Vector3) -> Vector3 {
    Vector3::ZERO - Vector3::combine([2.0, 1.0], [rate.cross(v), rate.cross(rate.cross(p))])
}
