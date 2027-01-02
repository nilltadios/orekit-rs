//! Forces with derivatives, and impulses. The numbers that describe them have none of their own, as in Orekit.
mod air;
mod craft;
mod gravity;
mod light;
pub use air::{Air, Assumed};
pub use craft::Looks;
pub use gravity::{Attraction, Carried, Dragging, Harmonics, Inertia, Raised, Schwarzschild, Seen};
pub use light::{Cast, Glow, Radiation, Sunshine};

use super::events::{Answer, Detector, Event};
use super::measures::{greater, Interval, Live, Measure};
use super::numerical::{Force, Push};
use super::{Error, FieldLaw, FieldPath, FieldState};
use crate::coordinates::{FieldAbsolute, FieldPlace, Triple};
use crate::events::Driven;
use crate::forces::{Segment, Thrust, J2};
use crate::frames::{FieldStaticTransform, FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::propagation::maneuvers::Firing;
use crate::propagation::{Cost, Variables, G0};
use crate::time::{Dated, Epoch, FieldEpoch};
use std::cell::RefCell;
use std::sync::Arc;

/// The flattening of a body alone (`J2OnlyPerturbation`): its attraction (m³/s²), its radius at the equator (m), its J2 and the frame that turns with it.
#[derive(Clone, Debug)]
pub struct Flattening { pub gm: f64, pub radius: f64, pub j2: J2, pub frame: Frame }

impl<T: Scalar> Force<T> for Flattening {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let to_body: FieldStaticTransform<T> = tree.transform(state.frame(), self.frame, &state.at())?;
        let p = to_body.position(state.path.position().ok_or(Error::Orbit)?);
        let [x, y, z] = p.0;
        let r2 = p.norm_sq();
        let five = z.square() * 5.0 / r2;
        let across = five - 1.0;
        let pull = Triple([x * across, y * across, z * (five - 3.0)]);
        let factor = T::from(self.j2.at(state.at().date)) * self.gm * 3.0 * (r2.inverse() * (self.radius * self.radius)) / (r2 * r2.sqrt() * 2.0);
        Ok(Some(to_body.static_inverse().vector(pull.scale(factor)).into()))
    }
}

impl Cost {
    fn of_field<T: Scalar>(self, v: Triple<T>) -> T {
        let [x, y, z] = v.0.map(T::abs);
        match self { Self::Nothing => T::ZERO, Self::SumOfComponents => x + y + z, Self::Norm => v.norm(), Self::LargestComponent => greater(x, greater(y, z)) }
    }
}

/// The thrust at a date, and how fast it uses the mass up.
fn thrust_at<T: Scalar>(thrust: &Thrust, date: &FieldEpoch<T>) -> (Triple<T>, T) {
    match thrust {
        Thrust::Basic { unit, thrust, flow } => (Triple([unit.x, unit.y, unit.z].map(|u| T::from(*thrust) * u)), T::from(*flow)),
        Thrust::Scaled { nominal: n, factors: f, flow } => (Triple([T::from(f.x) * n.x, T::from(f.y) * n.y, T::from(f.z) * n.z]), T::from(*flow)),
        Thrust::Spherical { thrust, alpha, delta, flow } => {
            let vector = Triple::from_angles(T::from(*alpha), T::from(*delta)).scale(T::from(*thrust));
            (vector, vector.norm() * *flow)
        }
        Thrust::Profile { segments, isp, cost } => {
            let vector = segments.at(date.date).as_ref().map_or(Triple::ZERO, |s| segment_at(s, date));
            (vector, cost.of_field(vector) / -(G0 * isp))
        }
    }
}

fn segment_at<T: Scalar>(segment: &Segment, date: &FieldEpoch<T>) -> Triple<T> {
    let dt = date.since_epoch(segment.reference);
    Triple(segment.components.each_ref().map(|c| {
        let Some((last, rest)) = c.split_last() else { return T::ZERO };
        rest.iter().rev().fold(T::ZERO + *last, |sum, c| sum * dt + *c)
    }))
}

/// When an engine burns.
enum Burning<'l, T: Scalar> {
    Between([Epoch; 2]),
    /// Makes the detectors that start and stop it.
    #[allow(clippy::type_complexity)]
    Events(Box<dyn Fn() -> [Detector<'l, T>; 2] + 'l>),
}

/// An engine that burns between two dates (`Maneuver` with `DateBasedManeuverTriggers`), or from event to event (`StartStopEventsTrigger`).
pub struct Engine<'l, T: Scalar> {
    burning: Burning<'l, T>,
    /// Accuracy (s) with which these dates are found, and the most evaluations for that.
    pub threshold: f64, pub max_calls: u32,
    thrust: Thrust,
    /// That of the satellite if there is none.
    attitude: Option<Arc<dyn FieldLaw<T> + 'l>>,
    firing: RefCell<Firing>,
}

impl<'l, T: Scalar> Engine<'l, T> {
    /// From a date on for some seconds, or up to it if these are negative.
    pub fn new(date: Epoch, duration: f64, thrust: Thrust) -> Self {
        let other = date.shifted(duration);
        Self::with(Burning::Between(if duration >= 0.0 { [date, other] } else { [other, date] }), date, thrust)
    }
    /// From each event of the first detector where its measure increases to the next one of the second. It burns at the start if the first measure is positive there and the second one negative.
    pub fn by_events(detectors: impl Fn() -> [Detector<'l, T>; 2] + 'l, thrust: Thrust) -> Self { Self::with(Burning::Events(Box::new(detectors)), Epoch::J2000, thrust) }

    fn with(burning: Burning<'l, T>, date: Epoch, thrust: Thrust) -> Self {
        Self { burning, threshold: 1e-10, max_calls: 100, thrust, attitude: None, firing: RefCell::new(Firing::starting(date, true, false)) }
    }
    /// With another attitude than that of the satellite while it burns.
    pub fn turned(self, law: impl FieldLaw<T> + 'l) -> Self { Self { attitude: Some(Arc::new(law)), ..self } }
}

impl<T: Scalar> Force<T> for Engine<'_, T> {
    fn begin(&self, tree: &FieldTree<'_, T>, initial: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> {
        let start = initial.at().date;
        let forward = target.date >= start;
        let on = match &self.burning {
            Burning::Between([from, to]) => {
                let inside = |at: Epoch| crate::math::fast::min(at.since(*from), -at.since(*to));
                let mut now = inside(start);
                if now == 0.0 { now = inside(start.shifted(if forward { 2.0 } else { -2.0 } * self.threshold)); }
                now > 0.0
            }
            Burning::Events(detectors) => {
                let detectors = detectors();
                let value = |k: usize, s: &FieldState<T>| Ok::<f64, Error>(Live::new(&detectors[k].measure, forward).value(tree, s)?.value());
                let rises = |k: usize| Ok::<_, Error>(value(k, &initial.shifted(2.0 * detectors[k].threshold.value())?)? > 0.0);
                let [from, to] = [value(0, initial)?, value(1, initial)?];
                if from == 0.0 { forward && rises(0)? } else { from > 0.0 && if to == 0.0 { !forward && rises(1)? } else { to < 0.0 } }
            }
        };
        *self.firing.borrow_mut() = Firing::starting(start, forward, on);
        Ok(())
    }

    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let at = state.at();
        if !self.firing.borrow().on(at.date) { return Ok(None); }
        let rotation = match &self.attitude { None => state.attitude.stamped.turn.rotation, Some(law) => law.rotation(tree, &state.path, &at, state.frame())? };
        let (vector, flow) = thrust_at(&self.thrust, &at);
        let size = vector.norm();
        let acceleration = match vector.unit() {
            None => rotation.apply_inverse(vector.scale(state.mass.inverse())),
            Some(unit) => rotation.apply_inverse(unit).by(size / state.mass),
        };
        Ok(Some(Push { acceleration, flow: Some(flow) }))
    }

    fn switches(&self) -> Vec<Detector<'_, T>> {
        let mut all = match &self.burning {
            Burning::Between(dates) => vec![Detector { measure: Measure::driven(&Driven::new(dates[0], dates[1])), interval: Interval::dates(dates), threshold: T::from(self.threshold), max_calls: self.max_calls }],
            Burning::Events(detectors) => detectors().into(),
        };
        if let Thrust::Profile { segments, .. } = &self.thrust { all.extend(super::measures::corners(&segments.dates())); }
        all
    }

    fn switched(&self, detector: usize, at: &FieldEpoch<T>, increasing: bool, forward: bool) -> bool {
        match (&self.burning, detector) {
            (Burning::Between(_), 0) => self.firing.borrow_mut().change(at.date, increasing == forward),
            (Burning::Events(_), 0 | 1) => {
                if !increasing { return false; }
                self.firing.borrow_mut().change(at.date, (detector == 0) == forward);
            }
            _ => {}
        }
        true
    }
}

/// A sudden change of the velocity after an event (`FieldImpulseManeuver`).
pub struct Impulse<'l, T> {
    /// The change (m/s) in the axes of the satellite, for its state and whether the propagation goes forward.
    #[allow(clippy::type_complexity)]
    pub change: Box<dyn Fn(&FieldState<T>, bool) -> Triple<T> + 'l>,
    /// Specific impulse (s).
    pub isp: T,
    pub cost: Cost,
    /// That of the satellite if there is none.
    pub attitude: Option<Arc<dyn FieldLaw<T> + 'l>>,
}

impl<'l, T: Scalar> Impulse<'l, T> {
    /// The same change every time, which going backward undoes.
    pub fn new(change: Triple<T>, isp: T) -> Self {
        Self { change: Box::new(move |_, forward| if forward { change } else { -change }), isp, cost: Cost::Norm, attitude: None }
    }

    /// The answer to an event that sets it off.
    pub fn answer(&self, tree: &FieldTree<'_, T>, event: &Event<T>) -> Result<Answer<T>, Error> { Ok(Answer::Reset(self.after(tree, event.here, event.forward)?)) }

    /// The state after the impulse. The mass grows if the propagation goes backward.
    pub fn after(&self, tree: &FieldTree<'_, T>, old: &FieldState<T>, forward: bool) -> Result<FieldState<T>, Error> {
        let at = old.at();
        let rotation = match &self.attitude { None => old.attitude.stamped.turn.rotation, Some(law) => law.rotation(tree, &old.path, &at, old.frame())? };
        let change = (self.change)(old, forward);
        let place = old.path.stamped().ok_or(Error::Orbit)?.place;
        let new = FieldPlace::new(place.position, place.velocity + rotation.apply_inverse(change));
        let sign = if forward { T::ONE } else { -T::ONE };
        let mass = old.mass * (self.cost.of_field(change) * -sign / (self.isp * G0)).exp();
        let path = match &old.path {
            FieldPath::Orbit(orbit, frame) => {
                let new = FieldOrbit::from_place(Variables::Cartesian, new, at, orbit.mu).and_then(|new| new.near(orbit, orbit.elements().variables)).ok_or(Error::Orbit)?;
                FieldPath::Orbit(new, *frame)
            }
            FieldPath::Free(place) => FieldPath::Free(FieldAbsolute { frame: place.frame, stamped: new.at(at) }),
        };
        Ok(FieldState { path, attitude: old.attitude, mass, mass_rate: T::ZERO, extra: old.extra.clone(), rates: old.rates.clone() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_of_a_thrust() {
        for v in [[-3.0, 1.0, 2.0], [1.0, -3.0, 2.0], [1.0, 2.0, -3.0]] { assert_eq!((Cost::LargestComponent.of_field(Triple(v)), Cost::SumOfComponents.of_field(Triple(v))), (3.0, 6.0)); }
    }

    #[test]
    fn how_often_a_switch_is_looked_for() {
        let engine = Engine::<f64>::new(Epoch::J2000, 10.0, Thrust::Basic { unit: crate::math::Vector3::PLUS_I, thrust: 1.0, flow: -0.1 });
        assert_eq!((engine.max_calls, engine.threshold), (100, 1e-10));
    }
}
