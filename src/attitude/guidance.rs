//! The attitude of a satellite in a propagation with forces, by laws that can follow each other when something happens (`AttitudesSequence`,
//! `AttitudesSwitcher`). The laws see the state that is integrated, and forces and detectors follow the law that holds.
use super::law::{Around, Law};
use super::table::between;
use super::{Motion, State};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::events::{Detector, Response, Scene, Watching};
use crate::forces::corners;
use crate::frames::Spin;
use crate::math::Rotation;
use crate::orbits::Orbit;
use crate::propagation::{Action, State as Values};
use crate::time::Epoch;
use std::rc::Rc;
use std::sync::Arc;

/// An attitude and the date for which it counts.
pub type Dated = (Epoch, Motion);

/// How long it takes to turn from one law to the next (s).
#[derive(Clone)]
pub enum Duration {
    Fixed(f64),
    /// Asked from the date, state, mass (kg) and attitude at the event. As in Orekit, this is only possible forward.
    Asked(Arc<dyn Fn(Epoch, State, f64, Motion) -> Option<f64> + Send + Sync>),
}

/// The attitudes on the way from one law to the next.
#[derive(Clone)]
pub enum Blend {
    /// Interpolation that matches the rotations at both ends (1), the rates too (2), or the accelerations too (3): `TanyginTransitionModel`.
    Conditions(usize),
    /// Of one's own, from both ends, the date and the state then.
    Own(Arc<dyn Fn([Dated; 2], Epoch, State) -> Option<Motion> + Send + Sync>),
}

/// Where another path is at a date.
pub type Path = Arc<dyn Fn(Epoch) -> Option<State> + Send + Sync>;

/// A transition, which starts at the event forward and ends there backward.
#[derive(Clone)]
pub struct Turning {
    pub duration: Duration,
    pub blend: Blend,
    /// The path from which the law on the other side is seen, once, at the event. Without one it is seen from the orbit of each state, shifted to that side.
    pub path: Option<Path>,
}

/// From one law, given by its number, to another when an event occurs.
#[derive(Clone)]
pub struct Change {
    pub detector: Detector,
    /// Which changes of the measure count.
    pub increasing: bool,
    pub decreasing: bool,
    pub past: usize,
    pub future: usize,
    /// Without it one law replaces the other at once, and the integration restarts after every event, as with `AttitudesSwitcher`.
    pub turning: Option<Turning>,
}

impl Change {
    /// The duration of a transition that comes before the event of a propagation backward.
    fn ahead(&self, forward: bool) -> Option<&Duration> { self.turning.as_ref().filter(|_| !forward && self.past != self.future).map(|t| &t.duration) }
}

/// Hears the attitude at each date that is wanted, by its number, and at the end.
pub type Listener = Arc<dyn Fn(Option<usize>, Motion) + Send + Sync>;

#[derive(Clone)]
pub struct Guidance {
    laws: Vec<Law>,
    /// The law at the start of the propagation, also of one backward.
    first: usize,
    changes: Vec<Change>,
    detectors: Vec<Detector>,
    told: Option<Listener>,
}

impl Guidance {
    /// `None` if a change makes no sense.
    pub fn new(laws: Vec<Law>, first: usize, changes: Vec<Change>) -> Option<Self> {
        let known = |k: usize| k < laws.len();
        if !known(first) || changes.iter().any(|c| !known(c.past) || !known(c.future)) { return None; }
        let usable = |t: &Turning| !matches!(t.duration, Duration::Fixed(d) if !(d > 0.0 && d.is_finite())) && !matches!(t.blend, Blend::Conditions(n) if !(1..=3).contains(&n));
        if !changes.iter().filter_map(|c| c.turning.as_ref()).all(usable) { return None; }
        let mut detectors: Vec<Detector> = changes.iter().map(|c| c.detector.clone()).collect();
        for (d, c) in detectors.iter_mut().zip(&changes) { if c.turning.is_none() { d.response = Response::Restart; } }
        // Orekit restarts where one of several laws follows the other by itself, but not if they are part of a sequence
        if let ([Law::Joined(all)], true) = (&laws[..], changes.is_empty()) {
            detectors.push(Detector { response: Response::Restart, ..corners(&all.iter().map(|l| l.0).collect::<Vec<_>>())? });
        }
        Some(Self { laws, first, changes, detectors, told: None })
    }

    /// The same, telling the attitudes that it finds.
    pub fn telling(self, told: Listener) -> Self { Self { told: Some(told), ..self } }
}

/// What holds between two dates.
#[derive(Clone)]
enum Phase { Law(usize), Turn(Rc<Turn>) }

struct Turn {
    change: usize,
    /// The attitude at the event.
    anchor: Dated,
    /// The law on the other side and the date there, with the orientation of the Earth then.
    other: usize, date: Epoch, earth: Spin,
    /// The attitude there, if it is seen from another path.
    seen: Option<Motion>,
    range: [Epoch; 2],
}

/// Which phase holds from which date on, the first one also before, as in Orekit's `TimeSpanMap`.
struct Timeline(Vec<(Option<Epoch>, Phase)>);

impl Timeline {
    fn number(&self, date: Epoch) -> usize { self.0.iter().rposition(|p| p.0.is_none_or(|d| d <= date)).unwrap_or(0) }
    fn at(&self, date: Epoch) -> &Phase { &self.0[self.number(date)].1 }
    fn is_law(&self, date: Epoch, law: usize) -> bool { matches!(self.at(date), Phase::Law(k) if *k == law) }

    /// The phase holds from a date up to the next change that is known.
    fn add_after(&mut self, phase: Phase, date: Epoch) {
        let i = self.number(date);
        if self.0[i].0 == Some(date) { self.0[i].1 = phase; } else { self.0.insert(i + 1, (Some(date), phase)); }
    }

    /// The phase holds up to a date from the change before that is known.
    fn add_before(&mut self, phase: Phase, date: Epoch) {
        let i = self.number(date);
        if self.0[i].0 == Some(date) { self.0[i - 1].1 = phase; return; }
        let after = std::mem::replace(&mut self.0[i].1, phase);
        self.0.insert(i + 1, (Some(date), after));
    }
}

/// What is around a satellite at any date.
pub(crate) struct World<'x> { pub earth: &'x mut dyn FnMut(Epoch) -> Spin, pub ephemeris: Option<&'x Ephemeris> }

/// The same at one date, for an orbit that is shifted there or for another path.
struct Here<'x, 'y> { world: &'x mut World<'y>, date: Epoch, orbit: Result<(&'x Orbit, f64), State>, earth: Option<Spin> }

pub(super) fn state(orbit: &Orbit) -> Option<State> { Some(State { position: orbit.position, velocity: orbit.velocity, acceleration: orbit.acceleration()? }) }

impl Around for Here<'_, '_> {
    fn satellite(&mut self) -> Option<State> {
        // Orekit moves the orbit to the date first
        if self.orbit.as_ref().is_ok_and(|(orbit, _)| !orbit.moves_to(self.date)) { return None; }
        match self.orbit { Ok((orbit, 0.0)) => state(orbit), Ok((orbit, dt)) => state(&orbit.shifted_by(dt)?), Err(state) => Some(state) }
    }
    fn earth(&mut self) -> Spin { *self.earth.get_or_insert_with(|| (self.world.earth)(self.date)) }
    fn body(&mut self, body: Body) -> Option<State> {
        // no body is anywhere at a date that is no number
        if self.date.0.is_nan() { return None; }
        let [position, velocity, acceleration] = self.world.ephemeris?.motion(body, Moment::new(self.date));
        Some(State { position, velocity, acceleration })
    }
}

/// The guidance of one propagation.
pub(crate) struct Guide<'a> { plan: &'a Guidance, line: Timeline, forward: bool, pub watching: Watching<'a> }

impl<'a> Guide<'a> {
    /// `None` if a detector or a change cannot be used.
    pub fn new(plan: &'a Guidance, scene: &'a Scene<'a>, mu: f64, start: Epoch, forward: bool) -> Option<Self> {
        if plan.changes.iter().any(|c| matches!(c.ahead(forward), Some(Duration::Asked(_)))) { return None; }
        let mut watching = Watching::new(scene, None, &plan.detectors).ok()?;
        watching.begin(mu, start, forward);
        Some(Self { plan, line: Timeline(vec![(None, Phase::Law(plan.first))]), forward, watching })
    }

    pub fn tells(&self) -> bool { self.plan.told.is_some() }
    pub fn tell(&self, k: Option<usize>, motion: Motion) { if let Some(told) = &self.plan.told { told(k, motion); } }

    /// The law that decides at a date, if it is one.
    fn law(&self, date: Epoch) -> Result<&'a Law, &Turn> {
        Ok(&self.plan.laws[match self.line.at(date) {
            Phase::Law(k) => *k,
            Phase::Turn(t) if date < t.range[0] => self.plan.changes[t.change].past,
            Phase::Turn(t) if date > t.range[1] => self.plan.changes[t.change].future,
            Phase::Turn(t) => return Err(t),
        }])
    }

    /// The attitude with its rate; `None` where Orekit has none.
    pub fn motion(&self, date: Epoch, orbit: &Orbit, world: &mut World) -> Option<Motion> {
        let turn = match self.law(date) { Ok(law) => return law.motion(date, &mut Here { world, date, orbit: Ok((orbit, 0.0)), earth: None }), Err(turn) => turn };
        let other = &self.plan.laws[turn.other];
        let there = match turn.seen {
            Some(motion) => motion,
            None => other.motion(turn.date, &mut Here { world, date: turn.date, orbit: Ok((orbit, turn.date.since(date))), earth: Some(turn.earth) })?,
        };
        let there = (other.date(turn.date), there);
        let ends = if self.forward { [turn.anchor, there] } else { [there, turn.anchor] };
        match &self.plan.changes[turn.change].turning.as_ref()?.blend {
            Blend::Conditions(n) => between(&ends, *n, date),
            Blend::Own(blend) => blend(ends, date, state(orbit)?),
        }
    }

    /// The rotation alone, which can differ: see [`Law::rotation`].
    pub fn rotation(&self, date: Epoch, orbit: &Orbit, world: &mut World) -> Option<Rotation> {
        match self.law(date) {
            Ok(law) => law.rotation(date, &mut Here { world, date, orbit: Ok((orbit, 0.0)), earth: None }),
            Err(_) => Some(self.motion(date, orbit, world)?.rotation),
        }
    }

    /// Whether the event is shown an attitude without rate.
    pub fn frozen(&self, k: usize) -> bool { self.plan.changes.get(k).is_none_or(|c| c.turning.is_none()) && self.watching.frozen(k) }

    /// The function of event `k`; `y` is Cartesian and `a` the semi-major axis if elements are integrated.
    pub fn switch(&mut self, k: usize, date: Epoch, y: &Values, a: Option<f64>, orbit: &Orbit, attitude: Motion) -> f64 {
        let ahead = self.plan.changes.get(k).and_then(|c| c.ahead(self.forward));
        let Some(Duration::Fixed(d)) = ahead else {
            self.watching.turned = Some(attitude.rotation);
            return self.watching.value(k, date, y, a);
        };
        // backward the event ends the transition, so what counts is the state where it starts
        let Some(before) = orbit.shifted(-d) else { return f64::NAN };
        let (p, v) = (before.position, before.velocity);
        self.watching.turned = Some(attitude.shifted(-d).rotation);
        self.watching.alone = Some(before.position_alone());
        let g = self.watching.value(k, date.shifted(-d), &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], None);
        self.watching.alone = None;
        g
    }

    /// Notes event `k`, `t` seconds after the start, and says what to do; `None` where Orekit fails.
    #[allow(clippy::too_many_arguments)]
    pub fn respond(&mut self, k: usize, t: f64, date: Epoch, orbit: &Orbit, mass: f64, attitude: Motion, increasing: bool, world: &mut World) -> Option<Action> {
        let action = self.watching.respond(k, t, increasing);
        let Some(change) = self.plan.changes.get(k) else { return Some(action) };
        let (now, next) = if self.forward { (change.past, change.future) } else { (change.future, change.past) };
        if !(if increasing { change.increasing } else { change.decreasing }) || !self.line.is_law(date, now) { return Some(action); }
        let Some(turning) = change.turning.as_ref().filter(|_| now != next) else { self.add(Phase::Law(next), date); return Some(action) };
        let duration = match &turning.duration { Duration::Fixed(d) => *d, Duration::Asked(ask) => ask(date, state(orbit)?, mass, attitude)? };
        if !(duration > 0.0 && duration.is_finite()) { return None; }
        let other = date.shifted(if self.forward { duration } else { -duration });
        let earth = (world.earth)(other);
        let seen = match &turning.path { Some(path) => Err(path(other)?), None => Ok((orbit, other.since(date))) };
        // Orekit asks for this attitude in any case, and there may be none
        let there = self.plan.laws[next].motion(other, &mut Here { world, date: other, orbit: seen, earth: Some(earth) })?;
        let anchor = (self.plan.laws[now].date(date), attitude);
        let range = if self.forward { [anchor.0, other] } else { [other, anchor.0] };
        if range[1].since(range[0]) < change.detector.threshold { return None; }
        self.add(Phase::Turn(Rc::new(Turn { change: k, anchor, other: next, date: other, earth, seen: turning.path.is_some().then_some(there), range })), date);
        self.add(Phase::Law(next), other);
        Some(action)
    }

    fn add(&mut self, phase: Phase, date: Epoch) { if self.forward { self.line.add_after(phase, date); } else { self.line.add_before(phase, date); } }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::events::{Interval, Measure};
    use crate::math::Vector3;

    fn at(t: f64) -> Epoch { Epoch::J2000.shifted(t) }

    fn laws(line: &Timeline, dates: &[f64]) -> Vec<usize> { dates.iter().map(|&t| match line.at(at(t)) { Phase::Law(k) => *k, Phase::Turn(_) => 99 }).collect() }

    #[test]
    fn a_law_holds_up_to_the_next_date_that_is_known() {
        let mut line = Timeline(vec![(None, Phase::Law(0))]);
        line.add_after(Phase::Law(2), at(20.0));
        line.add_after(Phase::Law(1), at(10.0));
        assert_eq!(laws(&line, &[9.0, 10.0, 19.0, 20.0, 1e9]), [0, 1, 1, 2, 2]);
        line.add_after(Phase::Law(3), at(10.0));
        assert_eq!(laws(&line, &[9.0, 10.0, 20.0]), [0, 3, 2]);
    }

    #[test]
    fn backward_a_law_holds_down_to_the_date_before() {
        let mut line = Timeline(vec![(None, Phase::Law(0))]);
        line.add_before(Phase::Law(1), at(-10.0));
        line.add_before(Phase::Law(2), at(-20.0));
        assert_eq!(laws(&line, &[0.0, -10.0, -11.0, -20.0, -21.0]), [0, 0, 1, 1, 2]);
        line.add_before(Phase::Law(3), at(-10.0));
        assert_eq!(laws(&line, &[0.0, -11.0, -20.0, -21.0]), [0, 3, 3, 2]);
    }

    #[test]
    fn changes_that_make_no_sense_are_refused() {
        let law = || Law::Fixed(Rotation::from_axis_angle(Vector3::PLUS_I, 1.0, crate::math::Convention::FrameTransform));
        let change = |future, seconds| Change {
            detector: Detector { measure: Measure::Date(at(0.0)), interval: Interval::Constant(60.0), threshold: 1e-6, max_calls: 100, response: Response::Continue },
            increasing: true, decreasing: false, past: 0, future, turning: Some(Turning { duration: Duration::Fixed(seconds), blend: Blend::Conditions(2), path: None }),
        };
        let made = |change| Guidance::new(vec![law(), law()], 0, vec![change]).is_some();
        assert!(made(change(1, 30.0)));
        assert!(!made(change(2, 30.0)) && !made(change(1, 0.0)) && !made(change(1, f64::NAN)));
    }
}
