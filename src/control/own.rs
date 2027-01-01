//! Accelerations of one's own in the adjoint equations (`AbstractCartesianAdjointEquationTerm`).
use crate::coordinates::Triple;
use crate::math::field_gradient::FieldGradient;
use crate::math::gradient::Gradient;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};
use std::array::from_fn;

/// An acceleration (m/s^2) that depends on the date, the position and the velocity. How it pulls at the adjoint variables comes from the derivatives of the numbers with which it is
/// computed. [`super::field::FieldTerm::Own`] takes it among other forces.
pub trait Acceleration {
    fn at<T: Scalar>(&self, date: &FieldEpoch<T>, position: Triple<T>, velocity: Triple<T>) -> Triple<T>;
}

/// An [`Acceleration`] for one type of numbers.
pub trait Own<T: Scalar> {
    fn acceleration(&self, date: &FieldEpoch<T>, place: [Triple<T>; 2]) -> Triple<T>;
    /// What it adds to the rates of the adjoint variables of position and velocity; `along` holds those of the velocity. As in Orekit, the derivatives of the date are left out.
    fn rates(&self, date: &FieldEpoch<T>, place: [Triple<T>; 2], along: Triple<T>) -> [Triple<T>; 2];
}

impl<T: Scalar, A: Acceleration> Own<T> for A {
    fn acceleration(&self, date: &FieldEpoch<T>, [p, v]: [Triple<T>; 2]) -> Triple<T> { self.at(date, p, v) }

    fn rates(&self, date: &FieldEpoch<T>, place: [Triple<T>; 2], along: Triple<T>) -> [Triple<T>; 2] {
        let of = |k: usize| Triple(from_fn(|i| FieldGradient::<T, 6>::variable(3 * k + i, place[k].0[i])));
        let (Triple([x, y, z]), [lx, ly, lz]) = (self.at(&FieldEpoch::from(date.date), of(0), of(1)), along.0);
        [0, 3].map(|first| Triple(from_fn(|i| -(x.d[first + i] * lx + y.d[first + i] * ly + z.d[first + i] * lz))))
    }
}

/// What an acceleration adds to the rates of the adjoint variables of position and velocity, and to the Hamiltonian, for plain numbers, whose last digits differ from those of
/// [`Own`]. All are in the order position, velocity.
pub fn pull(acceleration: &impl Acceleration, date: Epoch, state: &[f64; 6], adjoint: &[f64; 6]) -> ([f64; 6], f64) {
    fn at<T: Scalar>(acceleration: &impl Acceleration, date: Epoch, y: [T; 6]) -> [T; 3] { acceleration.at(&FieldEpoch::from(date), Triple([y[0], y[1], y[2]]), Triple([y[3], y[4], y[5]])).0 }
    let ([x, y, z], [ax, ay, az]) = (at(acceleration, date, from_fn(|i| Gradient::<6>::variable(i, state[i]))), at(acceleration, date, *state));
    let [.., lx, ly, lz] = *adjoint;
    (from_fn(|i| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz)), ax * lx + ay * ly + az * lz)
}
