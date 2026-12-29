//! Orbits between two others, of which a propagator knows how they go on (`OrbitBlender`, `FieldOrbitBlender`).
use super::field::FieldOrbit;
use super::Orbit;
use crate::coordinates::{FieldPlace, Triple};
use crate::covariance::SmoothStep;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};

impl SmoothStep {
    /// The weight of the second orbit at a date between those of both.
    fn at(self, date: Epoch, [from, to]: [Epoch; 2]) -> Option<f64> { self.weight(date.since(from) / to.since(from)).filter(|&w| crate::covariance::unit(w)) }

    /// The same with derivatives.
    fn field_weight<T: Scalar>(self, x: T) -> Option<T> {
        if !crate::covariance::unit(x.value()) { return None; }
        let Self::Order(n) = self else { return Some(if (0.0..=0.5).contains(&x.value()) { x.square() * 2.0 } else { T::weighted::<false>(&[(4.0, x), (-2.0, x * x)]) - 1.0 }) };
        let all = self.coefficients(n);
        let (last, rest) = all.split_last()?;
        // added as a number with derivatives, which takes the sign from those that are zero
        Some(rest.iter().rev().fold(T::from(*last), |y, &c| x * y + T::from(c)))
    }
}

/// The Cartesian orbit at a date between two orbits with their dates. `propagate` takes each of them to that date, in the inertial frame where the result is wanted.
pub fn blend(orbits: [(Epoch, &Orbit); 2], date: Epoch, step: SmoothStep, propagate: impl Fn(&Orbit, Epoch) -> Option<Orbit>) -> Option<Orbit> {
    let place = |(from, orbit): (Epoch, &Orbit)| { let o = propagate(orbit, from)?; Some([o.position, o.velocity, o.acceleration()?]) };
    let (a, b) = (place(orbits[0])?, place(orbits[1])?);
    let w = step.at(date, orbits.map(|o| o.0))?;
    let [p, v, a]: [Vector3; 3] = std::array::from_fn(|i| a[i].scale(1.0 - w) + b[i].scale(w));
    Orbit::from_motion(Variables::Cartesian, p, v, a, orbits[0].1.mu)
}

/// The same with derivatives.
pub fn field_blend<T: Scalar>(orbits: [&FieldOrbit<T>; 2], at: &FieldEpoch<T>, step: SmoothStep, propagate: impl Fn(&FieldOrbit<T>) -> Option<FieldOrbit<T>>) -> Option<FieldOrbit<T>> {
    let (a, b) = (propagate(orbits[0])?.place()?, propagate(orbits[1])?.place()?);
    let w = step.field_weight(at.since(&orbits[0].at) / orbits[1].at.since(&orbits[0].at)).filter(|w| crate::covariance::unit(w.value()))?;
    let mix = |a: Triple<T>, b: Triple<T>| a.scale(T::ONE - w) + b.scale(w);
    let place = FieldPlace { position: mix(a.position, b.position), velocity: mix(a.velocity, b.velocity), acceleration: mix(a.acceleration, b.acceleration) };
    FieldOrbit::from_place(Variables::Cartesian, place, *at, orbits[0].mu)
}
