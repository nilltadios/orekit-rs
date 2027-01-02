//! Engines that start and stop when something happens, with a thrust that may change (`Maneuver`).
use super::Spans;
use crate::attitude::Attitude;
use crate::events::{Detector, Driven, Measure};
use crate::math::{Rotation, Vector3};
use crate::propagation::{Action, Cost, Event, Parameter, G0};
use crate::time::Epoch;

/// When an engine burns.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // each engine has one
pub enum Trigger {
    /// While a measure is positive (`IntervalEventTrigger`, `DateBasedManeuverTriggers`, `TimeIntervalsManeuverTrigger`).
    While(Detector),
    /// From an increasing event of the first detector to one of the second (`StartStopEventsTrigger`).
    Between(Detector, Detector),
    /// Between two dates that can be adjusted (`DateBasedManeuverTriggers`).
    Dates(Driven),
}

/// Thrust (N) in the axes of the satellite, and the rate of change of the mass (kg/s), not positive.
#[derive(Clone, Debug)]
pub enum Thrust {
    /// `BasicConstantThrustPropulsionModel`: the size of the thrust along a unit vector.
    Basic { unit: Vector3, thrust: f64, flow: f64 },
    /// `ScaledConstantThrustPropulsionModel`: each component is scaled, but the mass changes as without that.
    Scaled { nominal: Vector3, factors: Vector3, flow: f64 },
    /// `SphericalConstantThrustPropulsionModel`: the direction by right ascension and declination (rad); `flow` is that for 1 N.
    Spherical { thrust: f64, alpha: f64, delta: f64, flow: f64 },
    /// `ProfileThrustPropulsionModel`: none in some spans.
    Profile { segments: Spans<Option<Segment>>, isp: f64, cost: Cost },
}

/// Polynomials for the three components of a thrust, by the time since a date (`PolynomialThrustSegment`).
#[derive(Clone, Debug)]
pub struct Segment { pub reference: Epoch, pub components: [Vec<f64>; 3] }

impl Segment {
    fn at(&self, date: Epoch) -> Vector3 {
        let dt = date.since(self.reference);
        let [x, y, z] = self.components.each_ref().map(|c| {
            let Some((last, rest)) = c.split_last() else { return 0.0 };
            rest.iter().rev().fold(*last, |sum, c| dt * sum + c)
        });
        Vector3::new(x, y, z)
    }
}

impl Thrust {
    /// Thrust in N, specific impulse in s.
    pub fn basic(thrust: f64, isp: f64, direction: Vector3, cost: Cost) -> Self {
        let unit = direction.normalize();
        Self::Basic { unit, thrust, flow: -cost.of(unit.scale(thrust)) / (G0 * isp) }
    }

    pub fn scaled(thrust: f64, isp: f64, direction: Vector3, factors: Vector3) -> Self {
        let nominal = direction.normalize().scale(thrust);
        Self::Scaled { nominal, factors, flow: -nominal.norm() / (G0 * isp) }
    }

    pub fn spherical(isp: f64, thrust: f64, alpha: f64, delta: f64) -> Self { Self::Spherical { thrust, alpha, delta, flow: -1.0 / (G0 * isp) } }

    pub(crate) fn at(&self, date: Epoch) -> Vector3 {
        match self {
            Self::Basic { unit, thrust, .. } => unit.scale(*thrust),
            Self::Scaled { nominal: n, factors: f, .. } => Vector3::new(n.x * f.x, n.y * f.y, n.z * f.z),
            Self::Spherical { thrust, alpha, delta, .. } => Vector3::from_angles(*alpha, *delta).scale(*thrust),
            Self::Profile { segments, .. } => segments.at(date).as_ref().map_or(Vector3::ZERO, |s| s.at(date)),
        }
    }

    fn flow(&self, date: Epoch) -> f64 {
        match self {
            Self::Basic { flow, .. } | Self::Scaled { flow, .. } => *flow,
            Self::Spherical { flow, .. } => self.at(date).norm() * flow,
            Self::Profile { isp, cost, .. } => -cost.of(self.at(date)) / (G0 * isp),
        }
    }
}

#[derive(Clone)]
pub struct Engine {
    pub(crate) thrust: Thrust,
    /// If it is not that of the satellite.
    pub(crate) attitude: Option<Attitude>,
    /// Those of the trigger, then the one for changes of the profile.
    pub(super) detectors: Vec<Detector>,
    /// Whether the trigger has two detectors.
    between: bool,
    /// What Orekit calls it in the names of the parameters of its thrust, and of the dates of its burns.
    pub(crate) name: Option<String>, pub(crate) burn_name: Option<String>,
    /// Parameters of its thrust that are those of another force, since they have the same name.
    pub(super) shared: Vec<(usize, Parameter)>,
    /// The dates of the trigger, if it goes by dates that can be adjusted.
    dates: Option<Driven>,
}

impl Engine {
    /// `attitude` replaces that of the satellite during the burns. `None` if the dates of a profile make no sense.
    pub fn new(trigger: Trigger, thrust: Thrust, attitude: Option<Attitude>) -> Option<Self> {
        let (mut detectors, between, dates) = match trigger {
            Trigger::While(d) => (vec![d], false, None),
            Trigger::Between(start, stop) => (vec![start, stop], true, None),
            Trigger::Dates(dates) => (vec![dates.detector()], false, Some(dates)),
        };
        if let Thrust::Profile { segments, .. } = &thrust { detectors.push(segments.detector()?); }
        Some(Self { thrust, attitude, detectors, between, name: None, burn_name: None, shared: Vec::new(), dates })
    }

    /// With names, maybe empty ones, for its parameters: that of the propulsion model comes before those of the thrust, and that of `DateBasedManeuverTriggers` before those of the dates. A parameter
    /// without a name is one of this engine alone.
    pub fn named(self, thrust: Option<String>, burn: Option<String>) -> Self { Self { name: thrust, burn_name: burn, ..self } }

    /// The dates between which it burns, if a detector for two dates says so.
    pub(crate) fn dates(&self) -> Option<[Epoch; 2]> {
        match self.detectors[0].measure { Measure::Between(from, to) if !self.between => Some([from, to]), _ => None }
    }

    /// Burns between other dates; when to check for them stays as it is.
    pub(crate) fn burn_between(&mut self, [from, to]: [Epoch; 2]) { if self.dates().is_some() { self.detectors[0].measure = Measure::Between(from, to); } }

    /// Accuracy of these dates (s).
    pub(crate) fn accuracy(&self) -> f64 { self.detectors[0].threshold }

    /// Its dates, if they are the trigger.
    pub(crate) fn driven(&self) -> Option<Driven> { self.dates }
    /// The same between other dates, if it goes by dates.
    pub(crate) fn move_to(&mut self, dates: Driven) { if self.dates.is_some() { (self.detectors[0], self.dates) = (dates.detector(), Some(dates)); } }

    pub(super) fn events(&self) -> Vec<Event> {
        self.detectors.iter().enumerate().map(|(k, d)| Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls,
            action: if self.between && k < 2 { Action::ResetWhen { increasing: true } } else { Action::ResetDerivatives } }).collect()
    }

    /// Whether detector `k` finds something else than dates, so that a change of the start changes when that is.
    pub(crate) fn follows_state(&self, k: usize) -> bool { !self.detectors[k].measure.of_dates() }
    /// The same for any of them.
    pub(crate) fn follows_states(&self) -> bool { (0..self.detectors.len()).any(|k| self.follows_state(k)) }

    /// Whether it burns when a propagation starts; `g` gives the value of a detector some seconds after the start.
    pub(crate) fn burning(&self, forward: bool, mut g: impl FnMut(usize, f64) -> f64) -> bool {
        let later = |k: usize| 2.0 * self.detectors[k].threshold;
        let now = g(0, 0.0);
        if !self.between { return if now == 0.0 { g(0, if forward { later(0) } else { -later(0) }) > 0.0 } else { now > 0.0 }; }
        // on a start or stop, what counts is the side from which the propagation leaves
        if now == 0.0 { return g(0, later(0)) > 0.0 && forward; }
        if now < 0.0 { return false; }
        let stop = g(1, 0.0);
        if stop == 0.0 { return g(1, later(1)) > 0.0 && !forward; }
        !(stop > 0.0)
    }

    /// Whether it burns after an event, in the direction of the propagation; `None` if the event does not matter for that.
    pub(crate) fn burns_after(&self, k: usize, increasing: bool, forward: bool) -> Option<bool> {
        match (self.between, k) {
            (false, 0) => Some(increasing == forward),
            (true, 0) => Some(forward),
            (true, 1) => Some(!forward),
            _ => None,
        }
    }

    /// Acceleration in GCRF for a mass (kg), given the attitude of the engine.
    pub(crate) fn acceleration(&self, date: Epoch, mass: f64, q: Rotation) -> Vector3 {
        let vector = self.thrust.at(date);
        let size = vector.norm();
        if size == 0.0 { return Vector3::ZERO; }
        q.apply_inverse(vector.normalize()).scale(size / mass)
    }

    pub(crate) fn flow(&self, date: Epoch) -> f64 { self.thrust.flow(date) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dates_move_with_their_detector() {
        let burn = |t: f64| Driven::new(Epoch::J2000.shifted(t), Epoch::J2000.shifted(t + 60.0));
        let mut e = Engine::new(Trigger::Dates(burn(0.0)), Thrust::basic(1.0, 300.0, Vector3::PLUS_I, Cost::Norm), None).unwrap();
        e.move_to(burn(100.0));
        assert_eq!((e.driven().unwrap().dates(), e.dates()), (burn(100.0).dates(), Some(burn(100.0).dates())));
    }
}
