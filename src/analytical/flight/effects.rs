//! Small changes of the orbit that are added to the motion of a model: Orekit's `AdapterPropagator`, `SmallManeuverAnalyticalModel` and
//! `J2DifferentialEffect`.
use super::State;
use crate::math::fast::{exp, sin_cos, tan};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Variables, G0};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub enum SmallEffect { Impulse(Impulse), Drift(Drift) }

impl SmallEffect {
    /// The state with the effect; `None` where Orekit throws.
    pub fn apply(&self, state: &State) -> Option<State> {
        match self {
            Self::Impulse(e) => e.apply(state),
            Self::Drift(e) => Some(State { orbit: e.apply(state.date, &state.orbit)?, ..*state }),
        }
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
        let [a, e, _] = orbit.shape()?;
        let elements = elements.unwrap_or(if e < 0.9 { Variables::Equinoctial(Anomaly::Mean) } else { Variables::Keplerian(Anomaly::Mean) }).with_angle(Anomaly::Mean);
        // Cartesian coordinates need a position, which some elements do not give
        let change = orbit.convert(elements)?.jacobian(elements)?.map(|[.., x, y, z]| x * delta_v.x + y * delta_v.y + z * delta_v.z);
        Some(Self { date, elements, change, slope: -1.5 * (orbit.mu / a).sqrt() / (a * a), mass_ratio: exp(-delta_v.norm() / (G0 * isp)) })
    }

    fn apply(&self, state: &State) -> Option<State> {
        if state.date <= self.date { return Some(*state); }
        let orbit = state.orbit.convert(self.elements)?;
        let mut values = orbit.values;
        if let Some((angle, _)) = orbit.angle(Anomaly::Mean) { values[5] = angle; }
        let mut change = self.change;
        change[5] += self.slope * change[0] * state.date.since(self.date);
        for (x, d) in values.iter_mut().zip(change) { *x += d; }
        let orbit = Orbit::new(self.elements, values, orbit.mu)?.convert(state.orbit.variables)?;
        Some(State { orbit, mass: self.mass_ratio * state.mass, ..*state })
    }
}

/// What J2 adds over time to a small change of an orbit: the perigee and the node drift at other rates.
#[derive(Clone, Debug)]
pub struct Drift { date: Epoch, before: bool, perigee_rate: f64, node_rate: f64 }

impl Drift {
    /// From the orbits without and with the change at one date, and the radius (m), central attraction and J2 of the gravity field. `before`: whether the
    /// effect holds for earlier dates too. `None` for an orbit without a plane.
    pub fn new(date: Epoch, without: &Orbit, with: &Orbit, before: bool, [radius, mu, j2]: [f64; 3]) -> Option<Self> {
        let ([a0, e0, i0], [a1, e1, i1]) = (without.shape()?, with.shape()?);
        let open = 1.0 - e0 * e0;
        let ratio = radius / (a0 * open);
        let (sin, cos) = sin_cos(i0);
        let c = ratio * ratio * ((mu / a0).sqrt() / a0) * j2;
        let (perigee, node) = (0.75 * c * (4.0 - 5.0 * sin * sin), -1.5 * c * cos);
        let change = |by_a: f64, by_e: f64, by_i: f64| by_a * (a1 - a0) + by_e * (e1 - e0) + by_i * (i1 - i0);
        Some(Self { date, before,
            perigee_rate: change(-3.5 * perigee / a0, 4.0 * perigee * e0 / open, -7.5 * c * sin * cos),
            node_rate: change(-3.5 * node / a0, 4.0 * node * e0 / open, -node * tan(i0)) })
    }

    /// From a state and another effect at its date, which is seen a millisecond later.
    pub fn of(state: &State, effect: &SmallEffect, before: bool, field: [f64; 3]) -> Option<Self> {
        let later = State { date: state.date.shifted(0.001), orbit: state.orbit.shifted(0.001)?, ..*state };
        Self::new(state.date, &state.orbit, &effect.apply(&later)?.orbit.shifted(-0.001)?, before, field)
    }

    fn apply(&self, date: Epoch, orbit: &Orbit) -> Option<Orbit> {
        if date <= self.date && !self.before { return Some(*orbit); }
        let kind = Variables::Equinoctial(Anomaly::True);
        let o = orbit.convert(kind)?;
        let [a, ex, ey, hx, hy, _] = o.values;
        let dt = date.since(self.date);
        let turn = (self.perigee_rate + self.node_rate) * dt;
        let ((s, c), (sn, cn)) = (sin_cos(turn), sin_cos(self.node_rate * dt));
        let longitude = o.angle(Anomaly::True)?.0 + turn;
        Orbit::new(kind, [a, ex * c - ey * s, ex * s + ey * c, hx * cn - hy * sn, hx * sn + hy * cn, longitude], o.mu)?.convert(orbit.variables)
    }
}
