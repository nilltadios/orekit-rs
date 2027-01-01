//! Turns with their rate and acceleration and derivatives by whatever they depend on.
use super::{FieldPlace, FieldRotation, StampedPlace, Triple};
use crate::attitude::too_large;
use crate::ccsds::Motion;
use crate::errors::{Error, Hipparchus};
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::{Convention::{FrameTransform, VectorOperator}, Vector3};
use crate::time::{Dated, Epoch, FieldEpoch, TimeOffset};
use std::array::from_fn;

/// Rotation, its rate (rad/s) and its acceleration (rad/s^2), as [`Motion`] without derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldTurn<T> { pub rotation: FieldRotation<T>, pub rate: Triple<T>, pub acceleration: Triple<T> }

/// Twice the vector part of the product of a turn and a derivative of its quaternion.
fn spin<T: Scalar>([q0, q1, q2, q3]: [T; 4], [d0, d1, d2, d3]: [T; 4]) -> Triple<T> {
    let sum = |a: [T; 4]| T::sum::<false>(&[(a[0], d0), (a[1], d1), (a[2], d2), (a[3], d3)]) * 2.0;
    Triple([sum([-q1, q0, q3, -q2]), sum([-q2, -q3, q0, q1]), sum([-q3, q2, -q1, q0])])
}

/// The first two derivatives of the quaternion of a turn.
fn rates<T: Scalar, const TWO: bool>([q0, q1, q2, q3]: [T; 4], Triple([x, y, z]): Triple<T>, Triple([dx, dy, dz]): Triple<T>) -> [[T; 4]; 2] {
    let sum = |a: [T; 3]| T::combine3(a, [x, y, z]) * 0.5;
    let d = [sum([-q1, -q2, -q3]), sum([q0, -q3, q2]), sum([q3, q0, -q1]), sum([-q2, q1, q0])];
    if !TWO { return [d, [T::ZERO; 4]]; }
    let [d0, d1, d2, d3] = d;
    let sum = |a: [T; 6], b: [T; 6], half: f64| T::sum::<true>(&from_fn::<_, 6, _>(|i| (a[i], b[i]))) * half;
    [d, [sum([q1, q2, q3, d1, d2, d3], [dx, dy, dz, x, y, z], -0.5), sum([q0, q2, -q3, d0, d2, -d3], [dx, dz, dy, x, z, y], 0.5),
        sum([q0, q3, -q1, d0, d3, -d1], [dy, dx, dz, y, x, z], 0.5), sum([q0, q1, -q2, d0, d1, -d2], [dz, dy, dx, z, y, x], 0.5)]]
}

/// The turn that a rotation with derivatives by time stands for. After one derivative, the acceleration is zero.
impl<T: Scalar> From<FieldRotation<Derivative1<T>>> for FieldTurn<T> {
    fn from(FieldRotation(q): FieldRotation<Derivative1<T>>) -> Self {
        let now = q.map(|q| q.v);
        Self { rotation: FieldRotation(now), rate: spin(now, q.map(|q| q.d)), acceleration: Triple::ZERO }
    }
}

impl<T: Scalar> From<FieldRotation<Derivative2<T>>> for FieldTurn<T> {
    fn from(FieldRotation(q): FieldRotation<Derivative2<T>>) -> Self {
        let now = q.map(|q| q.v);
        Self { rotation: FieldRotation(now), rate: spin(now, q.map(|q| q.d)), acceleration: spin(now, q.map(|q| q.dd)) }
    }
}

impl<T: Scalar> FieldTurn<T> {
    pub const IDENTITY: Self = Self::still(FieldRotation::IDENTITY);

    pub const fn still(rotation: FieldRotation<T>) -> Self { Self { rotation, rate: Triple([T::ZERO; 3]), acceleration: Triple([T::ZERO; 3]) } }

    /// Without an acceleration.
    pub fn uniform(rotation: FieldRotation<T>, rate: Triple<T>) -> Self { Self { rotation, rate, acceleration: Triple::ZERO } }

    /// A turn without derivatives.
    pub fn fixed(m: &Motion) -> Self { Self { rotation: FieldRotation::fixed(m.rotation), rate: Triple::fixed(m.rate), acceleration: Triple::fixed(m.acceleration) } }

    /// The turn without its derivatives.
    pub fn plain(self) -> Motion { Motion { rotation: self.rotation.plain(), rate: self.rate.plain(), acceleration: self.acceleration.plain() } }

    /// The turn of a frame in which two directions that move as `from` move as `to`. An error if they cannot, which is seen from what is left over beyond a share `tolerance`
    /// of the larger vector.
    pub fn aligning(from: [FieldPlace<T>; 2], to: [FieldPlace<T>; 2], tolerance: f64) -> Result<Self, Error> {
        let ends = to.map(|v| v.position);
        let rotation = FieldRotation::aligning(from.map(|u| u.position), ends)?;
        let rate = crossing(ends, from_fn(|i| rotation.apply(from[i].velocity) - to[i].velocity), tolerance)?;
        let acceleration = crossing(ends, from_fn(|i| {
            let turned = rotation.apply(from[i].acceleration);
            Triple::sum_of([1.0, -2.0, -1.0, -1.0], [turned, rate.cross(to[i].velocity), rate.cross(rate.cross(ends[i])), to[i].acceleration])
        }), tolerance)?;
        Ok(Self { rotation, rate, acceleration })
    }

    /// The rotation with its derivative by time.
    pub fn first(self) -> FieldRotation<Derivative1<T>> {
        let [d, _] = rates::<T, false>(self.rotation.0, self.rate, self.acceleration);
        FieldRotation(from_fn(|i| Derivative1 { v: self.rotation.0[i], d: d[i] }))
    }

    /// The same with two derivatives.
    pub fn second(self) -> FieldRotation<Derivative2<T>> {
        let [d, dd] = rates::<T, true>(self.rotation.0, self.rate, self.acceleration);
        FieldRotation(from_fn(|i| Derivative2 { v: self.rotation.0[i], d: d[i], dd: dd[i] }))
    }

    /// The mean rate between two rotations.
    pub fn estimate_rate(start: FieldRotation<T>, end: FieldRotation<T>, dt: T) -> Triple<T> {
        let evolution = start.compose(end.revert(), VectorOperator);
        evolution.axis(VectorOperator).by(evolution.angle() / dt)
    }

    pub fn revert(self) -> Self {
        Self { rotation: self.rotation.revert(), rate: self.rotation.apply_inverse(-self.rate), acceleration: self.rotation.apply_inverse(-self.acceleration) }
    }

    /// This turn after another one.
    pub fn after(self, b: Self) -> Self {
        let (rate, acceleration) = (self.rotation.apply(b.rate), self.rotation.apply(b.acceleration));
        Self {
            rotation: self.rotation.compose(b.rotation, VectorOperator), rate: self.rate + rate,
            acceleration: Triple::sum_of([1.0, 1.0, -1.0], [self.acceleration, acceleration, self.rate.cross(rate)]),
        }
    }

    /// This turn after the inverse of another one.
    pub fn without(self, b: Self) -> Self { self.after(b.revert()) }

    /// The turn some seconds later, if the acceleration stays the same. It is right only if the rate and the acceleration have the same direction.
    pub fn shifted_by(self, dt: T) -> Self {
        let linear = Self::uniform(self.linear(dt), self.rate);
        let size = self.acceleration.norm();
        let Ok(bend) = FieldRotation::from_axis_angle(self.acceleration, size * (dt.square() * 0.5), FrameTransform) else { return linear };
        Self { rotation: bend, rate: self.acceleration.by(dt), acceleration: self.acceleration }.after(linear)
    }

    /// Only its rotation, of which some last digits differ.
    pub fn rotation_shifted_by(self, dt: T) -> FieldRotation<T> {
        let linear = self.linear(dt);
        let size = self.acceleration.norm();
        FieldRotation::from_axis_angle(self.acceleration, size * dt.square() * 0.5, FrameTransform).map_or(linear, |bend| bend.compose(linear, VectorOperator))
    }

    fn linear(self, dt: T) -> FieldRotation<T> {
        // no turn at all can still change the sign of a zero
        FieldRotation::from_axis_angle(self.rate, self.rate.norm() * dt, FrameTransform).unwrap_or(FieldRotation::IDENTITY).compose(self.rotation, VectorOperator)
    }

    fn see(self, position: Triple<T>, [velocity, acceleration]: [Triple<T>; 2]) -> FieldPlace<T> {
        let cross = self.rate.cross(position);
        let velocity = velocity - cross;
        let acceleration = Triple::sum_of([1.0, -2.0, -1.0, -1.0], [acceleration, self.rate.cross(velocity), self.rate.cross(cross), self.acceleration.cross(position)]);
        FieldPlace { position, velocity, acceleration }
    }

    /// A place as seen in a frame that turns like this.
    pub fn apply(self, place: FieldPlace<T>) -> FieldPlace<T> {
        let q = self.rotation;
        self.see(q.apply(place.position), [q.apply(place.velocity), q.apply(place.acceleration)])
    }

    /// The same for a place without derivatives.
    pub fn apply_fixed(self, [p, v, a]: [Vector3; 3]) -> FieldPlace<T> {
        let q = self.rotation;
        self.see(q.apply_fixed(p), [q.apply_fixed(v), q.apply_fixed(a)])
    }

    pub fn apply_at(self, place: &StampedPlace<T>) -> StampedPlace<T> { self.apply(place.place).at(place.at) }

    /// The modified Rodrigues vector with its first two derivatives; that of the opposite quaternion for a `sign` of -1.
    pub fn modified_rodrigues(self, sign: f64) -> [[T; 3]; 3] {
        let q = self.rotation.0.map(|q| q * sign);
        let [d, dd] = rates::<T, true>(q, self.rate, self.acceleration);
        let inverse = (q[0] + 1.0).inverse();
        let twice = inverse * d[0] * -2.0;
        let r: [T; 3] = from_fn(|i| inverse * q[i + 1]);
        let less = r.map(|r| -(inverse * r));
        let first: [T; 3] = from_fn(|i| T::combine([inverse, less[i]], [d[i + 1], d[0]]));
        [r, first, from_fn(|i| T::combine3([inverse, twice, less[i]], [dd[i + 1], first[i], dd[0]]))]
    }

    /// The inverse of [`FieldTurn::modified_rodrigues`].
    pub fn from_modified_rodrigues([r, d, dd]: [[T; 3]; 3]) -> Self {
        let size = r[0].square() + r[1].square() + r[2].square();
        let k = (size + 1.0).inverse() * 2.0;
        let q0 = k - 1.0;
        let [q1, q2, q3] = r.map(|r| k * r);
        let k2 = k * k;
        let q = [q0, q1, q2, q3];
        let slope = -(k2 * T::combine3(r, d));
        let [d1, d2, d3] = from_fn(|i| k * d[i] + r[i] * slope);
        let bend = (-(q0 - 1.0) / k) * slope.square() - k2 * T::combine3(r, dd) - (d1.square() + d2.square() + d3.square());
        let [e1, e2, e3] = from_fn(|i| T::combine3([k, d[i] + d[i], r[i]], [dd[i], slope, bend]));
        Self { rotation: FieldRotation(q), rate: spin(q, [slope, d1, d2, d3]), acceleration: spin(q, [bend, e1, e2, e3]) }
    }

    pub fn at(self, at: FieldEpoch<T>) -> StampedTurn<T> { StampedTurn { at, turn: self } }
}

/// The vector whose products with both `v` are `c`, by least squares.
fn crossing<T: Scalar>(v: [Triple<T>; 2], c: [Triple<T>; 2], tolerance: f64) -> Result<Triple<T>, Error> {
    let square = v[0].norm_sq();
    let sizes = [square.sqrt(), v[1].norm()].map(T::value);
    let threshold = if sizes[0] >= sizes[1] { sizes[0] * tolerance } else { sizes[1] * tolerance };
    let ([Triple([ax, ay, az]), Triple([bx, by, bz])], zero) = (v, T::ZERO);
    let mut columns = [[zero, -az, ay, zero, -bz, by], [az, zero, -ax, bz, zero, -bx], [-ay, ax, zero, -by, bx, zero]];
    let mut wanted = from_fn(|i| c[i / 3].0[i % 3]);
    let omega = if let Some(omega) = least_squares(&mut columns, &mut wanted) { Triple(omega) } else {
        let left = c.map(|c| c.norm().value());
        if left[0] <= threshold && left[1] <= threshold { return Ok(Triple::ZERO); }
        if let Some(i) = (0..2).find(|&i| sizes[i] <= threshold && left[i] >= threshold) { return Err(too_large(left[i])); }
        // the vectors are parallel; Orekit asks for the product of the first one with itself, which is always small
        if !(v[0].cross(v[0]).norm().value() <= threshold && square.value() > threshold) { return Err(Hipparchus::SingularMatrix.into()); }
        v[0].cross(c[0]).by(square.inverse())
    };
    // that not a number is fine here is Orekit's choice
    for i in 0..2 {
        let off = omega.cross(v[i]).distance(c[i]).value();
        // Orekit does not say how large (finding NEW-1)
        if off > threshold { return Err(Error::new(Hipparchus::NumberTooLarge, [0.into(), "true".into()])); }
    }
    Ok(omega)
}

/// The `x` for which the columns `q` times `x` come closest to `y`, as Hipparchus' `FieldQRDecomposition` finds it. None if a column depends on the others.
fn least_squares<T: Scalar, const M: usize, const N: usize>(q: &mut [[T; M]; N], y: &mut [T; M]) -> Option<[T; N]> {
    let mut diagonal = [T::ZERO; N];
    for k in 0..N {
        let (done, rest) = q.split_at_mut(k + 1);
        let v = &mut done[k];
        let norm = v[k..].iter().fold(T::ZERO, |sum, c| sum + c.square()).sqrt();
        let a = if v[k].value() > 0.0 { -norm } else { norm };
        diagonal[k] = a;
        if a.value() == 0.0 { return None; }
        v[k] = v[k] - a;
        for column in rest {
            let alpha = (k..M).fold(T::ZERO, |sum, i| sum - column[i] * v[i]) / (a * v[k]);
            for i in k..M { column[i] = column[i] - alpha * v[i]; }
        }
    }
    for (k, v) in q.iter().enumerate() {
        let dot = (k..M).fold(T::ZERO, |sum, i| sum + y[i] * v[i]) / (diagonal[k] * v[k]);
        for i in k..M { y[i] = y[i] + dot * v[i]; }
    }
    for k in (0..N).rev() {
        y[k] = y[k] / diagonal[k];
        for i in 0..k { y[i] = y[i] - y[k] * q[k][i]; }
    }
    Some(from_fn(|k| y[k]))
}

/// A turn at a date, as `TimeStampedFieldAngularCoordinates`.
#[derive(Clone, Copy, Debug)]
pub struct StampedTurn<T> { pub at: FieldEpoch<T>, pub turn: FieldTurn<T> }

impl<T: Scalar> Dated<T> for StampedTurn<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> StampedTurn<T> {
    /// A turn without derivatives at a date without.
    pub fn fixed(at: Epoch, turn: &Motion) -> Self { FieldTurn::fixed(turn).at(at.into()) }

    pub fn plain(&self) -> (Epoch, Motion) { (self.at.date, self.turn.plain()) }

    /// The turn some seconds later. As in Orekit, the date loses its derivatives here and in [`StampedTurn::revert`].
    pub fn shifted_by(&self, dt: T) -> Self { self.turn.shifted_by(dt).at(self.at.shifted_by(dt).date.into()) }
    pub fn shifted(&self, dt: f64) -> Self { self.shifted_by(T::from(dt)) }
    pub fn shifted_exact(&self, dt: TimeOffset) -> Self { self.turn.shifted_by(T::from(dt.to_f64())).at(self.at.shifted_exact(dt).date.into()) }

    pub fn revert(&self) -> Self { self.turn.revert().at(self.at.date.into()) }

    /// This turn after another one, and after the inverse of another one, at the same date.
    pub fn after(&self, b: FieldTurn<T>) -> Self { self.turn.after(b).at(self.at) }
    pub fn without(&self, b: FieldTurn<T>) -> Self { self.turn.without(b).at(self.at) }
}
