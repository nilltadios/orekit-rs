//! Small changes of the orbit that are added to the motion of a model: Orekit's `AdapterPropagator`, `SmallManeuverAnalyticalModel` and
//! `J2DifferentialEffect`, which is the one of stored orbits.
use super::State;
use crate::math::fast::exp;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Variables, G0};
use crate::stored::J2Effect;
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub enum SmallEffect { Impulse(Impulse), Drift(J2Effect) }

impl SmallEffect {
    /// The state with the effect; `None` where Orekit throws.
    pub fn apply(&self, state: &State) -> Option<State> {
        match self {
            Self::Impulse(e) => e.apply(state),
            Self::Drift(e) => Some(State { orbit: e.apply(state.date, &state.orbit)?, ..*state }),
        }
    }

    /// The drift that this effect causes from the date of a state on, or also before; see [`J2Effect::of`].
    pub fn drift(&self, state: &State, before: bool, field: [f64; 3]) -> Option<J2Effect> {
        J2Effect::of(state.date, &state.orbit, |date, orbit| Some(self.apply(&State { date, orbit, ..*state })?.orbit), before, field)
    }
}

/// An impulse so small that the elements change in proportion to it. [`crate::forces::SmallImpulse`] is the same for states of numerical
/// propagations, and also gives derivatives.
#[derive(Clone, Debug)]
pub struct Impulse {
    date: Epoch,
    /// The elements that are changed, with the mean anomaly or argument.
    elements: Variables,
    change: [f64; 6],
    /// Change of the mean motion with the semi-major axis.
    slope: f64,
    mass_ratio: f64,
}

impl Impulse {
    /// For a satellite with this orbit and a change of velocity `delta_v` (m/s) in the frame of the orbit. Without `elements`, they are Keplerian from
    /// an eccentricity of 0.9 on and equinoctial below. `None` where they cannot describe the orbit.
    pub fn new(date: Epoch, orbit: &Orbit, elements: Option<Variables>, delta_v: Vector3, isp: f64) -> Option<Self> {
        let [a, e, _] = orbit.shape().ok()?;
        let elements = elements.unwrap_or(if e < 0.9 { Variables::Equinoctial(Anomaly::Mean) } else { Variables::Keplerian(Anomaly::Mean) }).with_angle(Anomaly::Mean);
        // Cartesian coordinates need a position, which some elements do not give
        let change = orbit.convert(elements).ok()?.jacobian(elements).ok()?.map(|[.., x, y, z]| x * delta_v.x + y * delta_v.y + z * delta_v.z);
        Some(Self { date, elements, change, slope: -1.5 * (orbit.mu / a).sqrt() / (a * a), mass_ratio: exp(-delta_v.norm() / (G0 * isp)) })
    }

    fn apply(&self, state: &State) -> Option<State> {
        if state.date <= self.date { return Some(*state); }
        let orbit = state.orbit.convert(self.elements).ok()?;
        let mut values = orbit.values;
        if let Ok((angle, _)) = orbit.angle(Anomaly::Mean) { values[5] = angle; }
        let mut change = self.change;
        change[5] += self.slope * change[0] * state.date.since(self.date);
        for (x, d) in values.iter_mut().zip(change) { *x += d; }
        let orbit = Orbit::new(self.elements, values, orbit.mu).ok()?.convert(state.orbit.variables).ok()?;
        Some(State { orbit, mass: self.mass_ratio * state.mass, ..*state })
    }
}
