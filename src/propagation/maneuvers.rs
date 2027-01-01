//! Manoeuvres: engines that burn between two dates, and instantaneous changes of velocity.
use super::partials::{Along, Parameter};
use super::{Action, Event, Forces, Seen, State, Variables, Work};
use crate::attitude::Attitude;
use crate::control::{Aim, Site};
use crate::forces::{Force, Satellite};
use crate::frames::Earth;
use crate::math::fast::{exp, max, normalize_angle};
use crate::math::{Rotation, Vector3};
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::time::Epoch;
use std::ops::Add;

/// Standard gravity (m/s^2), which relates specific impulse and exhaust speed.
pub(crate) const G0: f64 = 9.80665;

/// Which size of a thrust or velocity change sets the propellant used: the usual one is `Norm`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Cost { Nothing, SumOfComponents, #[default] Norm, LargestComponent }

impl Cost {
    pub const ALL: [Self; 4] = [Self::Nothing, Self::SumOfComponents, Self::Norm, Self::LargestComponent];

    pub(crate) fn of(self, v: Vector3) -> f64 {
        match self {
            Self::Nothing => 0.0,
            Self::SumOfComponents => v.x.abs() + v.y.abs() + v.z.abs(),
            Self::Norm => v.norm(),
            Self::LargestComponent => max(max(v.x.abs(), v.y.abs()), v.z.abs()),
        }
    }
}

/// Constant thrust between two dates.
#[derive(Clone, Copy, Debug)]
pub struct Burn {
    start: Epoch, stop: Epoch,
    /// The same when it was made, by which Orekit always chooses when to check.
    first: [Epoch; 2],
    /// Smallest distance between different dates among the two (s), or a large value.
    gap: f64,
    /// Thrust (N) and its direction in the satellite frame.
    thrust: f64, direction: Vector3,
    /// The same as given, with a direction even for no thrust.
    pub(super) nominal: f64, pub(super) unit: Vector3,
    /// Rate of change of the mass (kg/s), not positive.
    flow: f64,
    /// If it is not that of the laws that guide the satellite.
    pub(crate) attitude: Option<Attitude>,
    /// See [`Self::in_own_attitude`].
    pub(crate) own: bool,
    /// Its thrust and its flow, if they are parameters of another engine too, since they have the same name.
    pub(super) shared: [Option<Parameter>; 2],
}

impl Burn {
    /// Whether the attitude is that of the satellite itself, which has to be the same law, and not one that replaces it: Orekit rounds the two in different ways in some derivatives.
    pub fn in_own_attitude(self, own: bool) -> Self { Self { own, ..self } }

    /// Burns for `duration` seconds from `date`, or up to `date` if `duration` is negative. `thrust` is in N, the
    /// specific impulse `isp` in s and `direction` in the satellite frame.
    pub fn new(date: Epoch, duration: f64, thrust: f64, isp: f64, direction: Vector3, cost: Cost, attitude: impl Into<Option<Attitude>>) -> Self {
        let other = date.shifted(duration);
        let (start, stop) = if duration >= 0.0 { (date, other) } else { (other, date) };
        let gap = if start == stop { 1.0e10 } else { stop.since(start).abs().min(start.since(stop).abs()).min(1.0e10) };
        let unit = direction.normalize();
        let vector = unit.scale(thrust);
        let direction = if thrust == 0.0 { Vector3::ZERO } else { vector.normalize() };
        Self { start, stop, first: [start, stop], gap, thrust: vector.norm(), direction, nominal: thrust, unit, flow: -cost.of(vector) / (G0 * isp), attitude: attitude.into(), own: false, shared: [None; 2] }
    }

    /// Thrust (N).
    pub fn thrust(&self) -> f64 { self.nominal }

    /// The same with another thrust but the same rate of change of the mass.
    pub fn with_thrust(self, thrust: f64) -> Self {
        let vector = self.unit.scale(thrust);
        Self { thrust: vector.norm(), direction: if thrust == 0.0 { Vector3::ZERO } else { vector.normalize() }, nominal: thrust, ..self }
    }

    /// When it starts and stops.
    pub(crate) fn dates(&self) -> [Epoch; 2] { [self.start, self.stop] }

    /// The same between other dates. As in Orekit, a start or stop far from the first dates can be missed.
    pub(crate) fn between(self, [start, stop]: [Epoch; 2]) -> Self { Self { start, stop, ..self } }

    /// Rate of change of the mass (kg/s).
    pub fn flow(&self) -> f64 { self.flow }

    /// The same with another rate of change of the mass (kg/s), not positive.
    pub fn with_flow(self, flow: f64) -> Self { Self { flow, ..self } }

    /// What its thrust and its flow are called if it is burn `i`.
    pub(super) fn parameters(&self, i: usize) -> [Parameter; 2] { [self.shared[0].unwrap_or(Parameter::Thrust(i)), self.shared[1].unwrap_or(Parameter::Flow(i))] }

    /// Acceleration for a mass, given its attitude.
    pub(super) fn push(&self, q: Rotation, mass: f64) -> Vector3 { q.apply_inverse(self.direction).scale(self.thrust / mass) }

    /// Positive while the engine is on.
    fn inside(&self, date: Epoch) -> f64 { date.since(self.start).min(-date.since(self.stop)) }

    /// How long to go without checking for a start or stop.
    fn max_check(&self, date: Epoch, forward: bool) -> f64 {
        let next = if forward {
            self.first.into_iter().find(|&d| date < d).map(|d| d.since(date))
        } else {
            self.first.into_iter().rev().find(|&d| date > d).map(|d| date.since(d))
        };
        next.unwrap_or(f64::INFINITY).abs() + self.gap / 2.0
    }
}

/// When an engine was found to be on. Changes hold after their date when going forward and before it when going
/// backward, so that going backward the state at the date itself still counts as before the change, as in Orekit.
pub(super) struct Firing { forward: bool, changes: Vec<(Epoch, bool)> }

impl Firing {
    fn new(burn: &Burn, start: Epoch, forward: bool) -> Self {
        let mut inside = burn.inside(start);
        if inside == 0.0 { inside = burn.inside(start.shifted(if forward { 2.0 } else { -2.0 } * THRESHOLD)); }
        Self::starting(start, forward, inside > 0.0)
    }

    /// `on` tells whether the engine burns from the start.
    pub(super) fn starting(start: Epoch, forward: bool, on: bool) -> Self { Self { forward, changes: if on { vec![(start, true)] } else { Vec::new() } } }

    /// Notes whether the engine burns after a date, in the direction of the propagation.
    /// If an event has moved the date, or a search that trembles around a root steps back a little, what was noted beyond this one stays, as in Orekit's `TimeSpanMap`.
    pub(super) fn change(&mut self, date: Epoch, on: bool) {
        let i = self.changes.partition_point(|c| if self.forward { c.0 < date } else { c.0 > date });
        match self.changes.get_mut(i) { Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date, on)) }
    }

    pub(super) fn on(&self, date: Epoch) -> bool {
        self.changes.iter().rev().find(|c| if self.forward { c.0 <= date } else { date < c.0 }).is_some_and(|c| c.1)
    }
}

/// Accuracy of dates (s).
pub(super) const THRESHOLD: f64 = 1.0e-10;

/// What sets off an impulse.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Trigger {
    Date(Epoch),
    /// Crossing of the XY plane of the inertial frame, upwards for an ascending node.
    Node(Watch),
    /// Closest or farthest point of the orbit; the distance starts to grow at the closest one.
    Apside(Watch),
    /// Whenever the detector with this number, of those that watch the propagation, would stop it: the impulse comes instead.
    Detector(usize),
}

/// How to look for a crossing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Watch {
    /// Longest interval between checks (s), accuracy (s) and most evaluations per search.
    pub max_check: f64, pub threshold: f64, pub max_calls: u32,
    /// Only ascending nodes and closest points (true), only the others (false), or all.
    pub increasing: Option<bool>,
}

/// Instantaneous change of velocity.
#[derive(Clone, Copy, Debug)]
pub struct Impulse {
    pub trigger: Trigger,
    /// Change of velocity in the satellite frame. A fixed one is undone when going backward.
    pub aim: Aim,
    /// Specific impulse (s).
    pub isp: f64,
    pub cost: Cost,
    /// If it is not that of the laws that guide the satellite.
    pub attitude: Option<Attitude>,
    /// Whether that is the attitude of the satellite itself, which Orekit takes as it comes with its rate; another one replaces it for the impulse.
    pub own: bool,
}

impl Impulse {
    fn event(&self) -> Event {
        match self.trigger {
            Trigger::Date(_) | Trigger::Detector(_) => Event { max_check: 1.0e10, threshold: THRESHOLD, max_calls: 100, action: Action::ResetDerivatives },
            Trigger::Node(w) | Trigger::Apside(w) => Event { max_check: w.max_check, threshold: w.threshold, max_calls: w.max_calls,
                action: w.increasing.map_or(Action::ResetDerivatives, |increasing| Action::ResetWhen { increasing }) },
        }
    }
}

/// The manoeuvres of one satellite.
#[derive(Clone)]
pub struct Maneuvers<'a> {
    /// Their accelerations are added in this order, after all other forces but the central attraction.
    pub burns: Vec<Burn>,
    /// The name of each burn, maybe an empty one, which comes before those of its parameters; those of a burn without a name are its own.
    pub names: Vec<Option<String>>,
    pub impulses: Vec<Impulse>,
    /// Orientation of the Earth, for attitudes that look at it.
    pub earth: &'a Earth,
}

impl Maneuvers<'_> {
    /// Whether any of them needs the attitude of the satellite, which is that of [`Guidance`](crate::attitude::Guidance).
    pub(crate) fn follow_the_satellite(&self) -> bool { self.burns.iter().any(|b| b.attitude.is_none()) || self.impulses.iter().any(|i| i.attitude.is_none()) }
    pub(super) fn firing(&self, start: Epoch, forward: bool) -> Vec<Firing> { self.burns.iter().map(|b| Firing::new(b, start, forward)).collect() }
    pub(super) fn impulse_events(&self) -> impl Iterator<Item = Event> { self.impulses.iter().map(Impulse::event) }
    pub(super) fn burn_events(&self) -> impl Iterator<Item = Event> {
        self.burns.iter().map(|_| Event { max_check: 1.0e10, threshold: THRESHOLD, max_calls: 100, action: Action::ResetDerivatives })
    }
    pub(super) fn burn_switch(&self, i: usize, date: Epoch) -> f64 { self.burns[i].inside(date) }
    pub(super) fn burn_check(&self, i: usize, date: Epoch, forward: bool) -> f64 { self.burns[i].max_check(date, forward) }

    /// The impulse that takes the place of a stop by detector `k`.
    pub(super) fn prompted(&self, k: usize) -> Option<usize> { self.impulses.iter().position(|i| i.trigger == Trigger::Detector(k)) }

    /// The impulse that event number `event` of a propagation with these manoeuvres sets off: their own events come first, then those of the detectors that watch.
    pub(crate) fn set_off(&self, event: usize) -> Option<&Impulse> { self.impulses.get(event).filter(|i| !matches!(i.trigger, Trigger::Detector(_))).or_else(|| Some(&self.impulses[self.prompted(event.checked_sub(self.impulses.len())?)?])) }

    /// Whether event `i` is an impulse that a detector finds, so that Orekit has only the event of that detector.
    pub(super) fn is_found(&self, i: usize) -> bool { self.impulses.get(i).is_some_and(|i| matches!(i.trigger, Trigger::Detector(_))) }

    /// Zero when impulse `i` is due; `y` is Cartesian.
    pub(super) fn impulse_switch(&self, i: usize, date: Epoch, y: &State) -> f64 {
        match self.impulses[i].trigger {
            Trigger::Date(d) => date.since(d),
            Trigger::Node(_) => y[2],
            // the detector finds it
            Trigger::Detector(_) => 1.0,
            Trigger::Apside(_) => Vector3::new(y[0], y[1], y[2]).dot(Vector3::new(y[3], y[4], y[5])),
        }
    }
}

impl Work {
    /// Notes that engine `i` was found to start or stop.
    pub(super) fn switched(&mut self, i: usize, date: Epoch, increasing: bool) {
        let firing = &mut self.firing[i];
        firing.change(date, increasing == firing.forward);
    }
}

/// Rotation from the frame of a state to the satellite, computed together with its rate or alone.
pub fn attitude_in(seen: Option<&Seen>, law: &Attitude, with_rate: bool, date: Epoch, [p, v]: [Vector3; 2], earth: &Earth) -> Rotation {
    let still = || earth.gcrf_to_itrf(date, None).rotation;
    let ways: [&dyn Fn() -> Rotation; 2] = [&|| earth.turning_to_itrf(false, date).now(), &still];
    match (seen, with_rate) {
        (None, false) => law.rotation(p, v, still),
        (None, true) => law.rotation_with_rate(p, v, ways),
        (Some(seen), false) => seen.rotation(law, date, p, v, still),
        (Some(seen), true) => seen.rotation_with_rate(law, date, p, v, ways),
    }
}

impl Forces<'_> {
    /// Adds the accelerations of the engines that are on.
    pub(super) fn add_thrust<A: Add<Vector3, Output = A>>(&self, m: &Maneuvers, date: Epoch, y: &State, work: &mut Work, along: &mut impl Along, mut a: A) -> A {
        for (i, burn) in m.burns.iter().enumerate() {
            if !work.firing.get(i).is_some_and(|f| f.on(date)) { continue; }
            let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
            let (mut to_earth, whole, plain) = (Rotation::IDENTITY, burn.own && work.with_rate, work.plain);
            let turn = || { to_earth = self.to_earth_fixed(m.earth, date, work).rotation; to_earth };
            let q = match (&burn.attitude, &self.seen) {
                (None, _) => work.turned.unwrap_or(Rotation::IDENTITY),
                // the states on both sides of an edge have no acceleration
                (Some(law), None) if whole && plain => { let q = self.to_earth_fixed(m.earth, date, work).rotation; law.rotation_with_rate(p, v, [&|| q; 2]) }
                (Some(law), _) if whole => self.attitude(law, true, date, [p, v], m.earth, work),
                (Some(law), None) => law.rotation(p, v, turn),
                (Some(law), Some(seen)) => seen.rotation(law, date, p, v, turn),
            };
            // without thrust not even an attitude that is not a number matters, but there has to be one
            // (at a place that is no number Orekit finds axes that are none)
            let none = burn.attitude.as_ref().is_some_and(|law| law.has_no_axes(q)) && !y.iter().any(|y| y.is_nan());
            work.failed |= none;
            a = a + if burn.thrust == 0.0 && !none { Vector3::ZERO } else { burn.push(q, y[6]) };
            along.thrust(i, burn, &Satellite { date, p, v, mass: y[6], attitude: q, seen: self.seen.as_ref() }, to_earth);
        }
        a
    }

    /// Rotation from the frame of a state to the satellite, computed together with its rate or alone.
    pub(super) fn attitude(&self, law: &Attitude, with_rate: bool, date: Epoch, [p, v]: [Vector3; 2], earth: &Earth, work: &mut Work) -> Rotation {
        if !with_rate {
            let to_earth = || self.to_earth_fixed(earth, date, work).rotation;
            return match &self.seen { None => law.rotation(p, v, to_earth), Some(seen) => seen.rotation(law, date, p, v, to_earth) };
        }
        let centre = if matches!(law, Attitude::Centre(_)) { self.to_earth_fixed(earth, date, work).rotation } else { Rotation::IDENTITY };
        let ways: [&dyn Fn() -> Rotation; 2] = [&|| earth.turning_to_itrf(false, date).now(), &|| centre];
        match &self.seen { None => law.rotation_with_rate(p, v, ways), Some(seen) => seen.rotation_with_rate(law, date, p, v, ways) }
    }

    /// Rate of change of the mass (kg/s).
    pub(super) fn mass_rate(&self, date: Epoch, work: &Work) -> f64 {
        let mut rate = 0.0;
        if let Some(more) = self.more {
            for (force, firing) in more.forces.iter().zip(&work.engines) {
                if let (Force::Engine(e), Some(f)) = (force, firing) && f.on(date) { rate += e.flow(date); }
            }
        }
        let Some(m) = self.maneuvers else { return rate };
        m.burns.iter().zip(&work.firing).filter(|(_, f)| f.on(date)).fold(rate, |sum, (b, _)| sum + b.flow)
    }

    /// State right after impulse `i`, given the attitude of the satellite, and whether that is known also where the impulse says what it is; `None` if the variables cannot describe it.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn after_impulse(&self, i: usize, (forward, orbit): (bool, bool), date: Epoch, variables: Variables, y: &State, (turned, known): (Rotation, bool), work: &mut Work) -> Option<State> {
        let m = self.maneuvers?;
        let impulse = &m.impulses[i];
        if let Aim::Chaser { .. } = impulse.aim { return Some(*y); }
        let [x0, x1, x2, v0, v1, v2, mass] = variables.to_cartesian(y, self.mu)?;
        let (p, v) = (Vector3::new(x0, x1, x2), Vector3::new(v0, v1, v2));
        let q = impulse.attitude.as_ref().filter(|_| !(impulse.own && known)).map_or(turned, |law| self.attitude(law, impulse.own, date, [p, v], m.earth, work));
        let sign = if forward { 1.0 } else { -1.0 };
        let delta_v = impulse.aim.at(&Site { date, position: p, motion: [p, v], mu: orbit.then_some(self.mu), earth: m.earth, in_teme: false }, forward)?;
        let v = v + q.apply_inverse(delta_v);
        let mass = mass * exp(-sign * impulse.cost.of(delta_v) / (G0 * impulse.isp));
        let [a, b, c, d, e, f] = match variables {
            Variables::Cartesian => [p.x, p.y, p.z, v.x, v.y, v.z],
            Variables::Keplerian(kind) => near::<Keplerian>(y, kind, Anomaly::Eccentric, &[3, 4], p, v, self.mu)?,
            Variables::Circular(kind) => near::<Circular>(y, kind, Anomaly::True, &[4], p, v, self.mu)?,
            Variables::Equinoctial(kind) => near::<Equinoctial>(y, kind, Anomaly::True, &[], p, v, self.mu)?,
        };
        Some([a, b, c, d, e, f, mass])
    }
}

/// Elements of the orbit through `p` and `v`, with their angles within half a turn of those in `y`. The angles with
/// numbers `angles` are compared as they are, the last one as an angle of kind `compared`. That also happens to the
/// anomaly of a hyperbola, though it is not periodic, as in Orekit.
fn near<E: Elements>(y: &State, kind: Anomaly, compared: Anomaly, angles: &[usize], p: Vector3, v: Vector3, mu: f64) -> Option<[f64; 6]> {
    let old = E::new([y[0], y[1], y[2], y[3], y[4], y[5]], kind);
    let mut new = E::from_cartesian_orbit(p, v, mu, compared)?.elements();
    for &i in angles { new[i] = normalize_angle(new[i], old.elements()[i]); }
    new[5] = normalize_angle(new[5], old.angle(compared));
    let new = E::new(new, compared);
    if new.refused() { return None; }
    let [a, b, c, d, e, _] = new.elements();
    Some([a, b, c, d, e, new.angle(kind)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn largest_component_includes_nan() {
        let cost = Cost::LargestComponent;
        assert_eq!(cost.of(Vector3::new(-3.0, 2.0, 1.0)), 3.0);
        for v in [[f64::NAN, 0.0, 0.0], [0.0, f64::NAN, 0.0], [0.0, 0.0, f64::NAN]] {
            assert!(cost.of(Vector3::new(v[0], v[1], v[2])).is_nan());
        }
    }

    /// As `EventDetectionSettings` of Orekit has it.
    #[test]
    fn how_an_impulse_is_searched() {
        let w = Watch { max_check: 60.0, threshold: 1e-3, max_calls: 7, increasing: Some(true) };
        let of = |trigger| Impulse { trigger, aim: Vector3::PLUS_I.into(), isp: 300.0, cost: Cost::Norm, attitude: None, own: false }.event();
        let [e, node] = [of(Trigger::Date(Epoch::J2000)), of(Trigger::Node(w))];
        assert_eq!((e.max_check, e.max_calls), (1.0e10, 100));
        assert_eq!((node.max_check, node.threshold, node.max_calls), (60.0, 1e-3, 7));
    }
}
