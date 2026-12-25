//! Coordinates with derivatives by whatever they depend on: places with their velocity and acceleration, as Orekit's `FieldPVCoordinates`, turns with their rate and
//! acceleration ([`turn`]), as `FieldAngularCoordinates`, both at a date, and places that know their frame ([`absolute`]).
pub mod absolute;
mod interpolation;
pub mod turn;
pub use crate::math::field_rotation::FieldRotation;
pub use crate::math::field_vector::Triple;
pub use absolute::{FieldAbsolute, FrameError};
pub use turn::{FieldTurn, StampedTurn};

use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::Vector3;
use crate::time::{Dated, Epoch, FieldEpoch, TimeOffset};
use std::array::from_fn;
use std::ops::{Neg, Sub};

/// Position (m), velocity (m/s) and acceleration (m/s^2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldPlace<T> { pub position: Triple<T>, pub velocity: Triple<T>, pub acceleration: Triple<T> }

/// Three numbers, each with one derivative by time, from two vectors.
pub(crate) fn first<T: Scalar>(p: Triple<T>, v: Triple<T>) -> Triple<Derivative1<T>> { Triple(from_fn(|i| Derivative1 { v: p.0[i], d: v.0[i] })) }

/// The same with two derivatives.
pub(crate) fn second<T: Scalar>(p: Triple<T>, v: Triple<T>, a: Triple<T>) -> Triple<Derivative2<T>> { Triple(from_fn(|i| Derivative2 { v: p.0[i], d: v.0[i], dd: a.0[i] })) }

/// The place that a position with its derivatives by time stands for. After one derivative, the acceleration is zero.
impl<T: Scalar> From<Triple<Derivative1<T>>> for FieldPlace<T> {
    fn from(p: Triple<Derivative1<T>>) -> Self { Self { position: Triple(p.0.map(|p| p.v)), velocity: Triple(p.0.map(|p| p.d)), acceleration: Triple::ZERO } }
}

impl<T: Scalar> From<Triple<Derivative2<T>>> for FieldPlace<T> {
    fn from(p: Triple<Derivative2<T>>) -> Self { Self { position: Triple(p.0.map(|p| p.v)), velocity: Triple(p.0.map(|p| p.d)), acceleration: Triple(p.0.map(|p| p.dd)) } }
}

/// From the first place to the second one.
impl<T: Scalar> Sub for FieldPlace<T> {
    type Output = Self;
    fn sub(self, b: Self) -> Self { Self { position: self.position - b.position, velocity: self.velocity - b.velocity, acceleration: self.acceleration - b.acceleration } }
}

impl<T: Scalar> Neg for FieldPlace<T> { type Output = Self; fn neg(self) -> Self { self.map(|v| -v) } }

impl<T: Scalar> FieldPlace<T> {
    pub const ZERO: Self = Self { position: Triple::ZERO, velocity: Triple::ZERO, acceleration: Triple::ZERO };

    /// Without an acceleration.
    pub fn new(position: Triple<T>, velocity: Triple<T>) -> Self { Self { position, velocity, acceleration: Triple::ZERO } }

    /// A place without derivatives.
    pub fn fixed([p, v, a]: [Vector3; 3]) -> Self { Self { position: Triple::fixed(p), velocity: Triple::fixed(v), acceleration: Triple::fixed(a) } }

    fn map(self, f: impl Fn(Triple<T>) -> Triple<T>) -> Self { Self { position: f(self.position), velocity: f(self.velocity), acceleration: f(self.acceleration) } }

    fn of<U, const N: usize>(places: [U; N], part: impl Fn(&U) -> [Triple<T>; 3], sum: impl Fn([Triple<T>; N]) -> Triple<T>) -> Self {
        let parts = places.each_ref().map(part);
        let [position, velocity, acceleration] = from_fn(|k| sum(from_fn(|i| parts[i][k])));
        Self { position, velocity, acceleration }
    }

    fn parts(&self) -> [Triple<T>; 3] { [self.position, self.velocity, self.acceleration] }

    /// a times this place.
    pub fn by(self, a: T) -> Self { self.map(|v| v.by(a)) }

    /// This place times a constant.
    pub fn times(self, a: f64) -> Self { self.map(|v| v.times(a)) }

    /// a times a place without derivatives.
    pub fn of_fixed(a: T, place: [Vector3; 3]) -> Self {
        let [position, velocity, acceleration] = place.map(|v| Triple([a * v.x, a * v.y, a * v.z]));
        Self { position, velocity, acceleration }
    }

    /// a[0] b[0] + a[1] b[1] + ..., compensated, for two to four places.
    pub fn sum<const N: usize>(a: [T; N], b: [Self; N]) -> Self { Self::of(b, Self::parts, |u| Triple::sum(a, u)) }

    /// The same with constant weights.
    pub fn sum_of<const N: usize>(a: [f64; N], b: [Self; N]) -> Self { Self::of(b, Self::parts, |u| Triple::sum_of(a, u)) }

    /// The same with places that have no derivatives.
    pub fn sum_fixed<const N: usize>(a: [T; N], b: [[Vector3; 3]; N]) -> Self {
        let [position, velocity, acceleration] = from_fn(|k| Triple::sum_fixed(a, b.map(|b| b[k])));
        Self { position, velocity, acceleration }
    }

    /// The place without its derivatives.
    pub fn plain(self) -> [Vector3; 3] { self.parts().map(Triple::plain) }

    /// The position with its derivatives by time.
    pub fn first(self) -> Triple<Derivative1<T>> { first(self.position, self.velocity) }
    pub fn second(self) -> Triple<Derivative2<T>> { second(self.position, self.velocity, self.acceleration) }

    /// The first two derivatives of the acceleration by time, as if only a central body acted.
    fn beyond<const TWO: bool>(self) -> [Triple<T>; 2] {
        let Self { position: p, velocity: v, acceleration: a } = self;
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        let pv = p.dot(v) / r2;
        let size = a.norm();
        let ratio = size / r;
        let jerk = Triple::sum([pv * -3.0, -ratio], [a, v]);
        if !TWO { return [jerk, Triple::ZERO]; }
        let pa = p.dot(a);
        let aj = a.dot(jerk);
        let jounce = Triple::sum([(v.norm_sq() + pa) * -3.0 / r2 + pv * pv * 15.0 - ratio, ratio * 4.0 * pv - aj / (size * r)], [a, v]);
        [jerk, jounce]
    }

    /// The place with its own derivatives by time, those of the acceleration as if only a central body acted.
    pub fn moving(self) -> FieldPlace<Derivative1<T>> {
        let [jerk, _] = self.beyond::<false>();
        FieldPlace { position: self.first(), velocity: first(self.velocity, self.acceleration), acceleration: first(self.acceleration, jerk) }
    }

    /// The same with two derivatives.
    pub fn accelerating(self) -> FieldPlace<Derivative2<T>> {
        let [jerk, jounce] = self.beyond::<true>();
        FieldPlace { position: self.second(), velocity: second(self.velocity, self.acceleration, jerk), acceleration: second(self.acceleration, jerk, jounce) }
    }

    /// The mean velocity between two positions.
    pub fn estimate_velocity(start: Triple<T>, end: Triple<T>, dt: f64) -> Triple<T> { let scale = 1.0 / dt; Triple::sum_of([scale, -scale], [end, start]) }

    /// The place some seconds later, if the acceleration stays the same.
    pub fn shifted(self, dt: f64) -> Self {
        let Self { position: p, velocity: v, acceleration: a } = self;
        Self { position: Triple::sum_of([1.0, dt, 0.5 * dt * dt], [p, v, a]), velocity: Triple::sum_of([1.0, dt], [v, a]), acceleration: a }
    }

    /// The same for a time with derivatives, which also rounds other digits.
    pub fn shifted_by(self, dt: T) -> Self {
        Self { position: self.position_shifted_by(dt), velocity: Triple::sum([T::ONE, dt], [self.velocity, self.acceleration]), acceleration: self.acceleration }
    }

    pub fn position_shifted_by(self, dt: T) -> Triple<T> { Triple::sum([T::ONE, dt, dt.square() * 0.5], self.parts()) }

    pub fn momentum(self) -> Triple<T> { self.position.cross(self.velocity) }

    /// The angular velocity of the position around the origin.
    pub fn angular_velocity(self) -> Triple<T> { self.momentum().scale(self.position.norm_sq().inverse()) }

    /// The direction of the position, with the velocity and the acceleration that it has.
    pub fn normalized(self) -> Self {
        let inverse = self.position.norm().inverse();
        let [u, v, w] = self.parts().map(|part| part.by(inverse));
        let (uv, v2, uw) = (u.dot(v), v.dot(v), u.dot(w));
        Self { position: u, velocity: Triple::sum([T::ONE, uv * -1.0], [v, u]), acceleration: Triple::sum([T::ONE, uv * -2.0, uv * uv * 3.0 - v2 - uw], [w, v, u]) }
    }

    pub fn cross(self, b: Self) -> Self {
        let ([p, v, a], [q, w, c]) = (self.parts(), b.parts());
        Self { position: p.cross(q), velocity: Triple::sum_of([1.0, 1.0], [p.cross(w), v.cross(q)]), acceleration: Triple::sum_of([1.0, 2.0, 1.0], [p.cross(c), v.cross(w), a.cross(q)]) }
    }

    /// See [`Triple::blend`].
    pub fn blend(self, other: Self, share: T) -> Option<Self> {
        Some(Self { position: self.position.blend(other.position, share)?, velocity: self.velocity.blend(other.velocity, share)?, acceleration: self.acceleration.blend(other.acceleration, share)? })
    }

    pub fn at(self, at: FieldEpoch<T>) -> StampedPlace<T> { StampedPlace { at, place: self } }
}

/// A place at a date, as `TimeStampedFieldPVCoordinates`.
#[derive(Clone, Copy, Debug)]
pub struct StampedPlace<T> { pub at: FieldEpoch<T>, pub place: FieldPlace<T> }

impl<T: Scalar> Dated<T> for StampedPlace<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> StampedPlace<T> {
    /// A place without derivatives at a date without.
    pub fn fixed(at: Epoch, place: [Vector3; 3]) -> Self { FieldPlace::fixed(place).at(at.into()) }

    pub fn plain(&self) -> (Epoch, [Vector3; 3]) { (self.at.date, self.place.plain()) }

    /// The place some seconds later, if the acceleration stays the same; rounded as [`FieldPlace::shifted_by`].
    pub fn shifted(&self, dt: f64) -> Self { self.shifted_by(T::from(dt)) }
    pub fn shifted_by(&self, dt: T) -> Self { self.place.shifted_by(dt).at(self.at.shifted_by(dt)) }
    pub fn shifted_exact(&self, dt: TimeOffset) -> Self { self.place.shifted_by(T::from(dt.to_f64())).at(self.at.shifted_exact(dt)) }

    /// See [`FieldPlace::moving`] and [`FieldEpoch::moving`], after which the date has lost its partial derivatives.
    pub fn moving(&self) -> StampedPlace<Derivative1<T>> { self.place.moving().at(self.at.moving()) }
    pub fn accelerating(&self) -> StampedPlace<Derivative2<T>> { self.place.accelerating().at(self.at.accelerating()) }
}

/// Azimuth and elevation (rad) and distance (m) of what is seen from a station, as `FieldTrackingCoordinates`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldTracking<T> { pub azimuth: T, pub elevation: T, pub range: T }

impl<T: Scalar> FieldTracking<T> {
    /// Without derivatives.
    pub fn fixed(azimuth: f64, elevation: f64, range: f64) -> Self { Self { azimuth: T::from(azimuth), elevation: T::from(elevation), range: T::from(range) } }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::math::Convention::VectorOperator;
    use crate::time::Interpolation;

    type N = Gradient<2>;

    fn near(a: [N; 3], b: [N; 3], tolerance: f64) {
        for (a, b) in a.into_iter().zip(b) { assert!((a.v - b.v).abs() < tolerance && (0..2).all(|i| (a.d[i] - b.d[i]).abs() < tolerance), "{a:?} {b:?}"); }
    }

    /// Something that moves around the origin, whose size and speed are the variables.
    fn place() -> FieldPlace<N> {
        let (r, v) = (N::variable(0, 2.0), N::variable(1, 0.7));
        FieldPlace { position: Triple([r, r * 0.5, N::from(0.3)]), velocity: Triple([-v, v * 0.2, v * v]), acceleration: Triple([r * -0.1, v * 0.3, N::from(0.0)]) }
    }

    #[test]
    fn a_time_with_derivatives_moves_a_place() {
        let dt = N { v: 3.0, d: [0.0, 1.0] };
        let (now, later) = (place(), place().shifted_by(dt));
        let still = place().shifted(3.0);
        // what the time adds is the velocity that is reached
        for i in 0..3 { assert!((later.position.0[i].d[1] - still.position.0[i].d[1] - still.velocity.0[i].v).abs() < 1e-14); }
        near(later.shifted_by(-dt).position.0, now.position.0, 1e-14);
        assert_eq!(FieldPlace::from(now.second()), now);
        assert_eq!(FieldPlace::from(now.first()).acceleration, Triple::ZERO);
    }

    #[test]
    fn turns_and_their_inverses() {
        let axis = |a: f64| Triple([N::variable(0, a), N::variable(1, 0.2), N::from(-0.4)]);
        let turn = FieldTurn { rotation: FieldRotation::from_axis_angle(axis(0.5), N::variable(1, 0.8), VectorOperator).unwrap(), rate: axis(0.01), acceleration: axis(-0.02) };
        let there = turn.apply(place());
        let back = turn.revert().apply(there);
        for (a, b) in [(back.position, place().position), (back.velocity, place().velocity), (back.acceleration, place().acceleration)] { near(a.0, b.0, 1e-14); }
        let nothing = turn.without(turn);
        near(nothing.rate.0, Triple::ZERO.0, 1e-15);
        assert!(nothing.rotation.angle().v.abs() < 1e-7);
        let again = FieldTurn::from_modified_rodrigues(turn.modified_rodrigues(1.0));
        near(again.acceleration.0, turn.acceleration.0, 1e-14);
        near(FieldTurn::from(turn.second()).rate.0, turn.rate.0, 1e-15);
        // two directions show the whole turn
        let other = FieldPlace { position: place().velocity, velocity: place().acceleration, acceleration: place().position };
        let found = FieldTurn::aligning([place(), other], [there, turn.apply(other)], 1e-9).unwrap();
        near(found.rate.0, turn.rate.0, 1e-13);
        near(found.acceleration.0, turn.acceleration.0, 1e-13);
    }

    #[test]
    fn a_turn_between_two_others() {
        // it turns faster and faster, almost by a whole turn from the first to the last sample
        let turn = |t: f64| FieldTurn {
            rotation: FieldRotation::from_axis_angle(Triple([N::from(1.0), N::from(2.0), N::from(0.0)]), N::variable(0, 0.5) * t + 0.05 * t * t, VectorOperator).unwrap(),
            rate: Triple::ZERO, acceleration: Triple::ZERO,
        };
        let samples: Vec<_> = (0..9).map(|k| turn(f64::from(k)).at(Epoch::J2000.shifted(f64::from(k)).into())).collect();
        let rules = Interpolation { points: 9, threshold: 0.0 };
        let found = StampedTurn::interpolate(&samples, &Epoch::J2000.shifted(4.5).into(), &rules, 0).unwrap().turn;
        let rest = found.rotation.compose(turn(4.5).rotation.revert(), VectorOperator);
        assert!(rest.angle().v < 1e-3, "{rest:?}");
        // the mean rate and what it changes by the first variable
        assert!((found.rate.norm().v - 0.95).abs() < 1e-3 && (found.rate.norm().d[0] - 1.0).abs() < 1e-2, "{:?}", found.rate);
    }
}
