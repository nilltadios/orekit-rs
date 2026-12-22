//! Numerical orbit propagation in Cartesian coordinates.
mod dp853;
mod gravity;
mod ode;
pub use gravity::{Gravity, GravityWork};
pub use ode::{integrate, Failure, Steps};

use crate::frames::Earth;
use crate::math::Vector3;
use crate::time::Epoch;

/// Forces on the satellite: central attraction plus an optional Earth gravity field.
pub struct Forces<'a> {
    pub mu: f64,
    pub gravity: Option<(&'a Gravity, &'a Earth)>,
}

/// Position (m), velocity (m/s) and mass (kg). Mass takes part in the step size control, as in Orekit.
pub type State = [f64; 7];

impl Forces<'_> {
    /// Time derivative of a GCRF state.
    pub fn derivative(&self, date: Epoch, y: &State, work: &mut GravityWork) -> State {
        let p = Vector3::new(y[0], y[1], y[2]);
        let r2 = p.norm_sq();
        let k = -self.mu / (r2 * r2.sqrt());
        let mut a = Vector3::new(k * y[0], k * y[1], k * y[2]);
        if let Some((gravity, earth)) = self.gravity {
            let q = earth.gcrf_to_itrf(date).rotation;
            a = q.apply_inverse(gravity.acceleration(q.apply(p), work)) + a;
        }
        [y[3], y[4], y[5], a.x, a.y, a.z, 0.0]
    }
}

/// Propagates `state` from `start` to `end`; also returns the number of force evaluations.
pub fn propagate(forces: &Forces, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>) -> Result<(State, u32), Failure> {
    let mut work = GravityWork::default();
    integrate(|t, y| forces.derivative(start.shifted(t), y, &mut work), state, end.since(start), steps)
}
