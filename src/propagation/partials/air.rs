//! Derivatives of the density of the air and of its velocity.
use crate::frames::{Chain, Spin, StaticTransform, Transform};
use crate::math::gradient::{Gradient, Triple};
use crate::math::Vector3;
use std::array::from_fn;

const AXES: [Vector3; 3] = [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K];

/// Density at an Earth-fixed position. It changes with position only, by differences over 1 m as in Orekit.
pub(crate) fn density<const N: usize>(mut at: impl FnMut(Vector3) -> f64, fixed: Vector3, spin: &Spin) -> Gradient<N> {
    let v = at(fixed);
    let slopes = AXES.map(|e| at(fixed + e) - v);
    let mut rho = Gradient { v, d: [0.0; N] };
    for (d, e) in rho.d.iter_mut().zip(AXES.map(|e| spin.position(e))) { *d = slopes[0] * e.x + slopes[1] * e.y + slopes[2] * e.z; }
    rho
}

/// Density that depends on the position only, for more variables of which the position is the first.
pub(crate) fn widened<const N: usize>(rho: Gradient<3>) -> Gradient<N> { Gradient { v: rho.v, d: from_fn(|i| if i < 3 { rho.d[i] } else { 0.0 }) } }

/// The same in another frame, given the way back from the one that is fixed to the central body.
pub(crate) fn wind_through<const N: usize>(back: &Transform, p: Vector3, v: Vector3) -> Triple<Gradient<N>> {
    let down = StaticTransform { translation: back.translation, rotation: back.spin.rotation }.inverse();
    let wind = crate::atmosphere::wind_through(back, p, v);
    let winds = AXES.map(|e| back.spin.position_velocity(down.rotation.apply(e), Vector3::ZERO).1);
    past(wind, winds)
}

/// Velocity of the air past a satellite, see [`crate::atmosphere::wind`]. It is linear in the position, since the air turns with the Earth.
pub(crate) fn wind<const N: usize>(fixed: Vector3, v: Vector3, spin: &Spin) -> Triple<Gradient<N>> {
    let back = spin.inverse();
    let wind = crate::atmosphere::wind(fixed, v, spin);
    let winds = AXES.map(|e| back.position_velocity(spin.position(e), Vector3::ZERO).1);
    past(wind, winds)
}

/// Such a velocity, given what it changes by with each coordinate of the position.
fn past<const N: usize>(wind: Vector3, winds: [Vector3; 3]) -> Triple<Gradient<N>> {
    let part = |v: f64, of: fn(Vector3) -> f64| Gradient { v, d: from_fn(|i| if i < 3 { of(winds[i]) } else if i < 6 { -of(AXES[i - 3]) } else { 0.0 }) };
    Triple([part(wind.x, |v| v.x), part(wind.y, |v| v.y), part(wind.z, |v| v.z)])
}
