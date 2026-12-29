//! How motion and gravity change what is seen and when, for any numbers with derivatives.
use super::correction::at_rest;
use super::C;
use crate::math::field_vector::Triple;
use crate::math::scalar::Scalar;

/// Right ascension and declination in which a moving observer sees something, given those for one at rest (`AberrationModifier.fieldNaturalToProper`). The velocities are those of the observer and the barycenter of the solar system.
pub fn as_seen<T: Scalar>(angles: [T; 2], observer: Triple<T>, barycenter: Triple<T>) -> [T; 2] { turned(angles, observer - barycenter) }

/// The way back (`fieldProperToNatural`).
pub fn as_from_rest<T: Scalar>(angles: [T; 2], observer: Triple<T>, barycenter: Triple<T>) -> [T; 2] { turned(angles, barycenter - observer) }

fn turned<T: Scalar>(angles: [T; 2], velocity: Triple<T>) -> [T; 2] {
    let seen = at_rest(angles, velocity.times(1.0 / C), T::sin_cos, |a, b| a / b);
    [seen.alpha(), seen.delta()]
}

/// How much longer the way of a signal seems by the gravity of the body in the center (`ShapiroModel`).
pub fn longer_by_gravity<T: Scalar>(mu: f64, sender: Triple<T>, receiver: Triple<T>) -> T {
    let (sum, between) = (sender.norm() + receiver.norm(), (receiver - sender).norm());
    ((sum + between) / (sum - between)).log() * (2.0 * mu / (C * C))
}
