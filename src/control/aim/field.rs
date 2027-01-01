//! Impulses with derivatives for one orbit: Orekit's `FieldSmaChangingImpulseProvider`, `FieldCircularizingImpulseProvider` and `FieldImpulseProvider`, and what a `FieldImpulseManeuver` does
//! to a state. Orekit has none for a mean semi-major axis.
use crate::coordinates::{FieldPlace, FieldRotation, Triple};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::propagation::{Cost, Variables, G0};

/// The change of velocity by an impulse (m/s), like [`Aim`](super::Aim). `most` may be infinite, and its sign does not count.
#[derive(Clone, Copy, Debug)]
pub enum FieldAim<T> {
    /// This vector, which a propagation backward undoes.
    Fixed(Triple<T>),
    /// Along the velocity, for this osculating semi-major axis.
    SemiMajorAxis { most: T, wanted: T },
    /// For a circular orbit in the same plane.
    Circular { most: T },
}

/// An impulse of an engine with a specific impulse `isp` (s).
#[derive(Clone, Copy, Debug)]
pub struct FieldImpulse<T> { pub aim: FieldAim<T>, pub isp: T, pub cost: Cost }

/// `None` for a vector without a direction.
fn unit<T: Scalar>(v: Triple<T>) -> Option<Triple<T>> { (v.norm().value() != 0.0).then(|| v.normalize()) }

fn limited<T: Scalar>(v: Triple<T>, most: T) -> Option<Triple<T>> {
    let most = most.abs();
    if v.norm().value() > most.value() { Some(unit(v)?.scale(most)) } else { Some(v) }
}

impl<T: Scalar> FieldAim<T> {
    /// The change of velocity in the satellite frame, which is taken for the inertial one, already undone if that is wanted. `None` where Orekit throws.
    pub fn at(&self, orbit: &FieldOrbit<T>, forward: bool) -> Option<Triple<T>> {
        match *self {
            Self::Fixed(delta_v) => Some(if forward { delta_v } else { -delta_v }),
            Self::SemiMajorAxis { most, wanted } => {
                let (position, velocity) = (orbit.position().ok()?, orbit.place().ok()?.velocity);
                let energy = -orbit.mu / (wanted * 2.0);
                let speed = ((energy + orbit.mu / position.norm()) * 2.0).sqrt();
                limited(unit(velocity)?.scale(speed - velocity.norm()), most)
            }
            Self::Circular { most } => {
                let (position, place) = (orbit.position().ok()?, orbit.place().ok()?);
                let speed = (orbit.mu / position.norm()).sqrt();
                limited(unit(place.momentum().cross(position))?.scale(speed) - place.velocity, most)
            }
        }
    }
}

impl<T: Scalar> FieldImpulse<T> {
    /// Orbit and mass after the impulse of a satellite that `rotation` turns out of the inertial frame. The angles of the new orbit are as near to the old ones as whole turns allow.
    pub fn applied(&self, orbit: &FieldOrbit<T>, mass: T, rotation: FieldRotation<T>, forward: bool) -> Option<(FieldOrbit<T>, T)> {
        let delta_v = self.aim.at(orbit, forward)?;
        let place = orbit.place().ok()?;
        let one = T::from(1.0);
        let sign = if forward { one } else { -one };
        let zero = Triple([T::from(0.0); 3]);
        let new = FieldPlace { position: place.position, velocity: place.velocity + rotation.apply_inverse(delta_v), acceleration: zero };
        let mass = mass * (cost(self.cost, delta_v) * -sign / (self.isp * G0)).exp();
        let new = FieldOrbit::from_place(Variables::Cartesian, new, orbit.at, orbit.mu).ok()?;
        Some((new.near(orbit, orbit.variables).ok()?, mass))
    }
}

fn cost<T: Scalar>(cost: Cost, Triple([x, y, z]): Triple<T>) -> T {
    // of numbers without an order the first one
    let larger = |a: T, b: T| if a.value() < b.value() || !(b.value() < a.value() || a.value().is_nan()) { b } else { a };
    match cost {
        Cost::Nothing => T::from(0.0),
        Cost::SumOfComponents => x.abs() + y.abs() + z.abs(),
        Cost::Norm => Triple([x, y, z]).norm(),
        Cost::LargestComponent => larger(x.abs(), larger(y.abs(), z.abs())),
    }
}
