//! Changes of frame with derivatives by whatever they depend on, as Orekit's `FieldStaticTransform`, `FieldKinematicTransform` and `FieldTransform`, and what the
//! changes without derivatives do to coordinates that have them. The last bits are those of Orekit's classes for numbers with derivatives, which round in another
//! order than those for plain numbers, also where there are no derivatives.
use crate::errors::Hipparchus;
use super::{Chain, Conditions, FullTransform, StaticTransform, Transform};
use crate::ccsds::Motion;
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, StampedTurn, Triple};
use crate::errors::Error;
use crate::math::field_line::FieldLine;
use crate::math::line::Line;
use crate::math::scalar::Scalar;
use crate::math::{Convention, Vector3};
use crate::time::{Epoch, FieldEpoch, Interpolation};
use std::array::from_fn;

/// How far from its origin the second point of a line is taken that is seen in another frame (m).
const FAR_ALONG: f64 = 1.0e6;

/// The product of a vector without derivatives and one with them.
fn cross<T: Scalar>(a: Vector3, Triple([x, y, z]): Triple<T>) -> Triple<T> {
    let product = |p: f64, u: T, q: f64, v: T| T::weighted::<false>(&[(p, u), (-q, v)]);
    Triple([product(a.y, z, a.z, y), product(a.z, x, a.x, z), product(a.x, y, a.y, x)])
}

/// A sum in which the second vector has no derivatives to add.
fn plus<T: Scalar>(a: Triple<T>, b: Vector3) -> Triple<T> { let [x, y, z] = a.0; Triple([x + b.x, y + b.y, z + b.z]) }

/// A translation, then a rotation, both without their rates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldStaticTransform<T> { pub translation: Triple<T>, pub rotation: FieldRotation<T> }

impl<T: Scalar> FieldStaticTransform<T> {
    /// A change of frame without derivatives.
    pub fn fixed(t: &StaticTransform) -> Self { Self { translation: Triple::fixed(t.translation), rotation: FieldRotation::fixed(t.rotation) } }

    /// The change of frame without its derivatives.
    pub fn plain(&self) -> StaticTransform { StaticTransform { translation: self.translation.plain(), rotation: self.rotation.plain() } }

    pub fn position(&self, p: Triple<T>) -> Triple<T> { self.rotation.apply(self.translation + p) }
    /// The same for a position without derivatives.
    pub fn position_fixed(&self, p: Vector3) -> Triple<T> { self.rotation.apply(plus(self.translation, p)) }

    /// A direction, which is only turned.
    pub fn vector(&self, v: Triple<T>) -> Triple<T> { self.rotation.apply(v) }
    pub fn vector_fixed(&self, v: Vector3) -> Triple<T> { self.rotation.apply_fixed(v) }

    /// A line as seen in the other frame. None if two of its points become the same.
    pub fn line(&self, line: &FieldLine<T>) -> Result<FieldLine<T>, Hipparchus> { FieldLine::through(self.position(line.origin), self.position(line.at_fixed(FAR_ALONG))) }
    pub fn line_fixed(&self, line: &Line) -> Result<FieldLine<T>, Hipparchus> { FieldLine::through(self.position_fixed(line.origin), self.position_fixed(line.at(FAR_ALONG))) }

    /// The inverse as `getStaticInverse` computes it, where some zeros have another sign than in [`Chain::inverse`].
    pub fn static_inverse(&self) -> Self { Self { translation: self.rotation.apply(-self.translation), rotation: self.rotation.revert() } }
}

impl<T: Scalar> Chain for FieldStaticTransform<T> {
    const IDENTITY: Self = Self { translation: Triple::ZERO, rotation: FieldRotation::IDENTITY };
    fn then(&self, next: &Self) -> Self {
        Self { translation: self.translation + self.rotation.apply_inverse(next.translation), rotation: self.rotation.compose(next.rotation, Convention::FrameTransform) }
    }
    fn inverse(&self) -> Self { Self { translation: -self.rotation.apply(self.translation), rotation: self.rotation.revert() } }
}

/// A translation with its velocity, then a rotation with its rate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldKinematicTransform<T> { pub translation: Triple<T>, pub velocity: Triple<T>, pub rotation: FieldRotation<T>, pub rate: Triple<T> }

impl<T: Scalar> FieldKinematicTransform<T> {
    /// A change of frame without derivatives.
    pub fn fixed(t: &Transform) -> Self {
        Self { translation: Triple::fixed(t.translation), velocity: Triple::fixed(t.velocity), rotation: FieldRotation::fixed(t.spin.rotation), rate: Triple::fixed(t.spin.rate) }
    }

    /// The change of frame without its derivatives.
    pub fn plain(&self) -> Transform {
        Transform { translation: self.translation.plain(), velocity: self.velocity.plain(), spin: super::Spin { rotation: self.rotation.plain(), rate: self.rate.plain() } }
    }

    /// The change of frame without its rates.
    pub fn at_rest(&self) -> FieldStaticTransform<T> { FieldStaticTransform { translation: self.translation, rotation: self.rotation } }

    pub fn position_velocity(&self, p: Triple<T>, v: Triple<T>) -> (Triple<T>, Triple<T>) {
        let p = self.at_rest().position(p);
        let across = self.rate.cross(p);
        (p, self.rotation.apply(v + self.velocity) - across)
    }

    /// Derivatives of the position and velocity in the new frame with respect to those in the old one.
    pub fn jacobian(&self) -> [[T; 6]; 6] {
        let (r, z) = (self.rotation.matrix(), T::ZERO);
        let turned = turned(self.rate, &r);
        from_fn(|j| { let ([a, b, c], [d, e, f]) = if j < 3 { (r[j], [z; 3]) } else { (turned[j - 3], r[j - 3]) }; [a, b, c, d, e, f] })
    }
}

/// The derivatives of what a turning frame takes away from the derivative by time of a vector whose own derivatives are the rows `m`.
fn turned<T: Scalar>(Triple([ox, oy, oz]): Triple<T>, m: &[[T; 3]]) -> [[T; 3]; 3] {
    [from_fn(|i| oz * m[1][i] - oy * m[2][i]), from_fn(|i| ox * m[2][i] - oz * m[0][i]), from_fn(|i| oy * m[0][i] - ox * m[1][i])]
}

fn velocity_after<T: Scalar>(first: (Triple<T>, FieldRotation<T>, Triple<T>), p: Triple<T>, v: Triple<T>) -> Triple<T> {
    let (velocity, rotation, rate) = first;
    velocity + rotation.apply_inverse(v + rate.cross(p))
}

impl<T: Scalar> Chain for FieldKinematicTransform<T> {
    const IDENTITY: Self = Self { translation: Triple::ZERO, velocity: Triple::ZERO, rotation: FieldRotation::IDENTITY, rate: Triple::ZERO };
    fn then(&self, next: &Self) -> Self {
        let FieldStaticTransform { translation, rotation } = self.at_rest().then(&next.at_rest());
        Self { translation, rotation, velocity: velocity_after((self.velocity, self.rotation, self.rate), next.translation, next.velocity), rate: next.rate + next.rotation.apply(self.rate) }
    }
    fn inverse(&self) -> Self {
        let p = self.rotation.apply(self.translation);
        let back = self.rotation.revert();
        Self { translation: -p, velocity: self.rate.cross(p) - self.rotation.apply(self.velocity), rotation: back, rate: -back.apply(self.rate) }
    }
}

/// The same with accelerations: a translation that moves, then a turn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldTransform<T> { pub place: FieldPlace<T>, pub turn: FieldTurn<T> }

impl<T: Scalar> From<FieldPlace<T>> for FieldTransform<T> { fn from(place: FieldPlace<T>) -> Self { Self { place, turn: FieldTurn::IDENTITY } } }
impl<T: Scalar> From<FieldTurn<T>> for FieldTransform<T> { fn from(turn: FieldTurn<T>) -> Self { Self { place: FieldPlace::ZERO, turn } } }

impl<T: Scalar> FieldTransform<T> {
    /// A change of frame without derivatives.
    pub fn fixed(t: &FullTransform) -> Self { Self { place: FieldPlace::fixed([t.translation, t.velocity, t.acceleration]), turn: FieldTurn::fixed(&t.turn) } }

    /// The change of frame without its derivatives.
    pub fn plain(&self) -> FullTransform {
        let [translation, velocity, acceleration] = self.place.plain();
        FullTransform { translation, velocity, acceleration, turn: self.turn.plain() }
    }

    /// The change of frame without its accelerations.
    pub fn kinematic(&self) -> FieldKinematicTransform<T> {
        FieldKinematicTransform { translation: self.place.position, velocity: self.place.velocity, rotation: self.turn.rotation, rate: self.turn.rate }
    }

    /// The change of frame without its rates.
    pub fn at_rest(&self) -> FieldStaticTransform<T> { FieldStaticTransform { translation: self.place.position, rotation: self.turn.rotation } }

    /// The change of frame that has no rates: [`FieldTransform::at_rest`] with rates that are zero.
    pub fn freeze(&self) -> Self { Self { place: FieldPlace::new(self.place.position, Triple::ZERO), turn: FieldTurn::still(self.turn.rotation) } }

    /// The change of frame some seconds later if its accelerations stay the same.
    pub fn shifted(&self, dt: f64) -> Self { Self { place: self.place.shifted(dt), turn: self.turn.shifted_by(T::from(dt)) } }

    /// The same for a time with derivatives, which also rounds other digits.
    pub fn shifted_by(&self, dt: T) -> Self { Self { place: self.place.shifted_by(dt), turn: self.turn.shifted_by(dt) } }

    /// Only the translation and the rotation of it, of which some last digits differ.
    pub fn static_shifted_by(&self, dt: T) -> FieldStaticTransform<T> {
        FieldStaticTransform { translation: self.place.position_shifted_by(dt), rotation: self.turn.rotation_shifted_by(dt) }
    }

    /// The change of frame at a date from others, all of which count; their order changes last digits. As in Orekit, their dates count without their derivatives. An error if
    /// two of them have the same date, or if the turn between them cannot be interpolated.
    pub fn interpolate(samples: &[(Epoch, Self)], at: &FieldEpoch<T>, conditions: Conditions) -> Result<Self, Error> {
        let rules = Interpolation { points: samples.len(), ..Interpolation::default() };
        let places: Vec<_> = samples.iter().map(|(date, t)| t.place.at((*date).into())).collect();
        let turns: Vec<_> = samples.iter().map(|(date, t)| t.turn.at((*date).into())).collect();
        let place = crate::coordinates::StampedPlace::interpolate(&places, at, &rules, conditions.translation - 1)?.place;
        Ok(Self { place, turn: StampedTurn::interpolate(&turns, at, &rules, conditions.rotation - 1)?.turn })
    }

    /// Position, velocity and acceleration in the new frame.
    pub fn apply(&self, p: FieldPlace<T>) -> FieldPlace<T> {
        let t = &self.place;
        self.turn.apply(FieldPlace { position: p.position + t.position, velocity: p.velocity + t.velocity, acceleration: p.acceleration + t.acceleration })
    }

    /// The same for a place without derivatives.
    pub fn apply_fixed(&self, [p, v, a]: [Vector3; 3]) -> FieldPlace<T> {
        let t = &self.place;
        self.turn.apply(FieldPlace { position: plus(t.position, p), velocity: plus(t.velocity, v), acceleration: plus(t.acceleration, a) })
    }

    /// Derivatives of position, velocity and acceleration in the new frame with respect to those in the old one.
    pub fn jacobian(&self) -> [[T; 9]; 9] {
        let mut m = [[T::ZERO; 9]; 9];
        for (row, known) in m.iter_mut().zip(self.kinematic().jacobian()) { row[..6].copy_from_slice(&known); }
        let left: [[T; 3]; 6] = from_fn(|j| from_fn(|i| m[j][i]));
        let (faster, moved) = (turned(self.turn.acceleration, &left[..3]), turned(self.turn.rate, &left[3..]));
        let still = turned(self.turn.rate, &left[..3]);
        for j in 0..3 {
            for i in 0..3 {
                m[6 + j][i] = faster[j][i] + moved[j][i];
                m[6 + j][3 + i] = still[j][i] * 2.0;
                m[6 + j][6 + i] = m[j][i];
            }
        }
        m
    }
}

impl<T: Scalar> Chain for FieldTransform<T> {
    const IDENTITY: Self = Self { place: FieldPlace::ZERO, turn: FieldTurn::IDENTITY };
    fn then(&self, next: &Self) -> Self {
        let (FieldTurn { rotation, rate, acceleration }, FieldPlace { position: p, velocity: v, acceleration: a }) = (self.turn, next.place);
        let bent = Triple::sum_of([1.0, 2.0, 1.0, 1.0], [a, rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)]);
        let place = FieldPlace {
            position: self.place.position + rotation.apply_inverse(p), velocity: velocity_after((self.place.velocity, rotation, rate), p, v),
            acceleration: self.place.acceleration + rotation.apply_inverse(bent),
        };
        Self { place, turn: next.turn.after(self.turn) }
    }
    fn inverse(&self) -> Self {
        let FieldTurn { rotation, rate, acceleration } = self.turn;
        let [p, v, a] = [self.place.position, self.place.velocity, self.place.acceleration].map(|u| rotation.apply(u));
        let across = rate.cross(p);
        let place = FieldPlace {
            position: -p, velocity: across - v,
            acceleration: Triple::sum_of([-1.0, 2.0, 1.0, -1.0], [a, rate.cross(v), acceleration.cross(p), rate.cross(across)]),
        };
        Self { place, turn: self.turn.revert() }
    }
}

/// The dates for which changes of frame are computed to interpolate between them; none of the dates has derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldTransformGenerator {
    pub neighbors: usize,
    /// Seconds between two dates.
    pub step: f64,
}

impl FieldTransformGenerator {
    /// What `make` gives at the first dates, from `date` on, or if there is an `existing` date, at those from there until just beyond `date`, in the order of the dates.
    pub fn generate<T: Scalar>(&self, existing: Option<Epoch>, date: Epoch, mut make: impl FnMut(FieldEpoch<T>) -> FieldTransform<T>) -> Vec<(Epoch, FieldTransform<T>)> {
        let mut one = |t: Epoch| (t, make(t.into()));
        let Some(mut t) = existing else { return (0..self.neighbors).map(|i| one(date.shifted(i as f64 * self.step))).collect() };
        let mut all = Vec::new();
        if date > t {
            loop {
                t = t.shifted(self.step);
                all.push(one(t));
                if t > date { return all; }
            }
        }
        loop {
            t = t.shifted(-self.step);
            all.push(one(t));
            if t < date { all.reverse(); return all; }
        }
    }
}

/// What a change of frame without derivatives does to coordinates that have them.
impl StaticTransform {
    pub fn field_position<T: Scalar>(&self, p: Triple<T>) -> Triple<T> { self.rotation.apply_to(plus(p, self.translation)) }
    pub fn field_vector<T: Scalar>(&self, v: Triple<T>) -> Triple<T> { self.rotation.apply_to(v) }
}

impl FullTransform {
    pub fn field_position<T: Scalar>(&self, p: Triple<T>) -> Triple<T> { StaticTransform::from(*self).field_position(p) }
    pub fn field_vector<T: Scalar>(&self, v: Triple<T>) -> Triple<T> { StaticTransform::from(*self).field_vector(v) }

    /// Position, velocity and acceleration in the new frame.
    pub fn field_apply<T: Scalar>(&self, p: FieldPlace<T>) -> FieldPlace<T> {
        let Motion { rotation, rate, acceleration } = self.turn;
        let position = rotation.apply_to(plus(p.position, self.translation));
        let across = cross(rate, position);
        let velocity = rotation.apply_to(plus(p.velocity, self.velocity)) - across;
        let parts = [rotation.apply_to(plus(p.acceleration, self.acceleration)), cross(rate, velocity), cross(rate, across), cross(acceleration, position)];
        FieldPlace { position, velocity, acceleration: Triple::sum_of([1.0, -2.0, -1.0, -1.0], parts) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    type N = Gradient<2>;

    fn change(k: f64) -> FieldTransform<N> {
        let vector = |a: f64, b: f64| Triple([N::variable(0, a * k), N::variable(1, b), N::from(0.3 - k)]);
        let rotation = FieldRotation::from_axis_angle(vector(0.4, -0.2), N::variable(1, 0.7 * k), Convention::FrameTransform).unwrap();
        FieldTransform { place: FieldPlace { position: vector(2.0, 1.0), velocity: vector(0.1, 0.2), acceleration: vector(-0.1, 0.05) },
            turn: FieldTurn { rotation, rate: vector(0.02, 0.01), acceleration: vector(-0.01, 0.03) } }
    }

    fn near(a: FieldPlace<N>, b: FieldPlace<N>) {
        for (a, b) in [(a.position, b.position), (a.velocity, b.velocity), (a.acceleration, b.acceleration)] {
            for (a, b) in a.0.into_iter().zip(b.0) { assert!((a.v - b.v).abs() < 1e-13 && (0..2).all(|i| (a.d[i] - b.d[i]).abs() < 1e-12), "{a:?} {b:?}"); }
        }
    }

    #[test]
    fn changes_follow_each_other_and_go_back() {
        let (a, b, p) = (change(1.0), change(-2.0), change(0.5).place);
        near(a.then(&b).apply(p), b.apply(a.apply(p)));
        near(a.inverse().apply(a.apply(p)), p);
        let (q, v) = a.kinematic().then(&b.kinematic()).position_velocity(p.position, p.velocity);
        let known = b.apply(a.apply(p));
        near(FieldPlace { position: q, velocity: v, ..known }, known);
        near(FieldTransform::fixed(&a.plain()).apply(p), a.plain().field_apply(p));
    }

    #[test]
    fn a_change_between_samples() {
        let from = Epoch::J2000;
        let samples: Vec<_> = [40.0, 0.0, 20.0].map(|t| (from.shifted(t), change(1.0).shifted(t * 0.01))).to_vec();
        let at = FieldEpoch::from(from).shifted_by(N::variable(0, 20.0));
        let found = FieldTransform::interpolate(&samples, &at, Conditions { translation: 3, rotation: 3 }).unwrap();
        assert!((found.place.position.0[1].v - samples[2].1.place.position.0[1].v).abs() < 1e-12);
        // two samples at one date
        assert!(FieldTransform::interpolate(&[samples[0], samples[0]], &at, Conditions::VALUES).is_err());
    }
}
