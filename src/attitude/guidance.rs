//! The attitude of a satellite in a propagation with forces, by laws that can follow each other when something happens (`AttitudesSequence`,
//! `AttitudesSwitcher`). The laws see the state that is integrated, and forces and detectors follow the law that holds.
use super::law::{Around, Law};
use super::framed::{Framed, Moving, Sky};
use super::table::between;
use super::{no_body, no_law, Motion, State};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::errors::{Error, Orekit};
use crate::events::{Detector, Response, Scene, Watching};
use crate::forces::corners;
use crate::frames::{on_orbit, Frame, Mover, Spin};
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::propagation::{Action, Seen, State as Values};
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
    Asked(Arc<dyn Fn(Epoch, State, f64, Motion) -> Result<f64, Error> + Send + Sync>),
}

/// The attitudes on the way from one law to the next.
#[derive(Clone)]
pub enum Blend {
    /// Interpolation that matches the rotations at both ends (1), the rates too (2), or the accelerations too (3): `TanyginTransitionModel`.
    Conditions(usize),
    /// Of one's own, from both ends, the date and the state then.
    Own(Arc<dyn Fn([Dated; 2], Epoch, State) -> Result<Motion, Error> + Send + Sync>),
}

/// Where another path is at a date.
pub type Path = Arc<dyn Fn(Epoch) -> Result<State, Error> + Send + Sync>;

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
    /// Laws for single engines and impulses, by their numbers.
    engines: Vec<(usize, Law)>,
    impulses: Vec<(usize, Law)>,
}

impl Guidance {
    /// An error if a change makes no sense.
    pub fn new(laws: Vec<Law>, first: usize, changes: Vec<Change>) -> Result<Self, Error> {
        let known = |k: usize| k < laws.len();
        if !known(first) || changes.iter().any(|c| !known(c.past) || !known(c.future)) { return Err(no_law()); }
        let usable = |t: &Turning| !matches!(t.duration, Duration::Fixed(d) if !(d > 0.0 && d.is_finite())) && !matches!(t.blend, Blend::Conditions(n) if !(1..=3).contains(&n));
        if !changes.iter().filter_map(|c| c.turning.as_ref()).all(usable) {
            let fixed = |t: &Turning| if let Duration::Fixed(d) = t.duration { d } else { f64::NAN };
            return Err(Error::new(Orekit::NotStrictlyPositive, [changes.iter().filter_map(|c| c.turning.as_ref()).find(|t| !usable(t)).map_or(f64::NAN, fixed).into()]));
        }
        let mut detectors: Vec<Detector> = changes.iter().map(|c| c.detector.clone()).collect();
        for (d, c) in detectors.iter_mut().zip(&changes) { if c.turning.is_none() { d.response = Response::Restart; } }
        // Orekit restarts where one of several laws follows the other by itself, but not if they are part of a sequence
        if let ([law], true) = (&laws[..], changes.is_empty()) {
            let mut dates: Vec<Epoch> = match law {
                Law::Joined(all) => all.iter().map(|l| l.0).collect(),
                Law::Framed(law) => if let Framed::Joined(all) = &**law { all.iter().map(|l| l.0).collect() } else { Vec::new() },
                _ => Vec::new(),
            };
            dates.dedup();
            if !dates.is_empty() { detectors.push(Detector { response: Response::Restart, ..corners(&dates).ok_or_else(no_law)? }); }
        }
        Ok(Self { laws, first, changes, detectors, told: None, engines: Vec::new(), impulses: Vec::new() })
    }

    /// The same, telling the attitudes that it finds.
    pub fn telling(self, told: Listener) -> Self { Self { told: Some(told), ..self } }

    /// The attitude by which an engine pushes, given by its number among the less common forces, if that is not the one of the satellite (`Maneuver`).
    pub fn with_engine(mut self, force: usize, law: Law) -> Self { self.engines.push((force, law)); self }

    /// The same for an impulse, given by its number among the manoeuvres (`ImpulseManeuver`).
    pub fn with_impulse(mut self, impulse: usize, law: Law) -> Self { self.impulses.push((impulse, law)); self }

    fn all(&self) -> impl Iterator<Item = &Law> { self.laws.iter().chain(self.engines.iter().chain(&self.impulses).map(|l| &l.1)) }

    /// Whether the laws need no orbit around the Earth, since they all find their way by a tree of frames.
    pub(crate) fn anywhere(&self) -> bool { self.all().all(|law| matches!(law, Law::Framed(_))) }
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

/// How a satellite goes on from a state, as far as laws know.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Course {
    Orbit(Orbit),
    /// Without a central body, with constant acceleration (`AbsolutePVCoordinates`).
    Straight(State),
}

impl Course {
    fn state(&self) -> Result<State, Error> { match self { Self::Orbit(orbit) => state(orbit), Self::Straight(s) => Ok(*s) } }

    /// The state later, with the acceleration on the way.
    fn later(&self, dt: f64) -> Result<State, Error> { match self { Self::Orbit(orbit) => state(&orbit.shifted_by(dt)?), Self::Straight(s) => Ok(s.after(dt)) } }

    /// Position and velocity later, and the position alone.
    fn passing(&self, dt: f64) -> Result<([Vector3; 2], Vector3), Error> {
        Ok(match self {
            Self::Orbit(orbit) => { let there = orbit.shifted(dt)?; ([there.position, there.velocity], there.position_alone()) }
            Self::Straight(s) => { let there = s.after(dt); ([there.position, there.velocity], there.position) }
        })
    }

    /// The whole way, given the date of the state.
    fn path(&self, frame: Frame, start: Epoch) -> Box<Moving<'static>> {
        match *self {
            Self::Orbit(orbit) => Box::new(on_orbit(frame, orbit, start)),
            Self::Straight(s) => Box::new(Mover { frame, path: move |date: Epoch| s.after(date.since(start)).parts() }),
        }
    }
}

/// Where a law looks from: the course from a state at a date, or another path.
#[derive(Clone, Copy)]
enum From<'x> { Course(&'x Course, Epoch), Path(&'x Path) }

/// What is around a satellite at one date.
struct Here<'x, 'y, 'a> { world: &'x mut World<'y>, sky: Option<&'x (Sky<'a>, Frame)>, date: Epoch, from: From<'x>, earth: Option<Spin> }

pub(super) fn state(orbit: &Orbit) -> Result<State, Error> { Ok(State { position: orbit.position, velocity: orbit.velocity, acceleration: orbit.acceleration()? }) }

impl Around for Here<'_, '_, '_> {
    fn satellite(&mut self) -> Result<State, Error> {
        // Orekit moves the orbit to the date first
        if let From::Course(Course::Orbit(orbit), _) = self.from && !orbit.moves_to(self.date) { return Err(no_date()); }
        match self.from {
            From::Course(course, start) if start == self.date => course.state(),
            From::Course(course, start) => course.later(self.date.since(start)),
            From::Path(path) => path(self.date),
        }
    }
    fn sky(&mut self) -> Option<(&Sky<'_>, Box<Moving<'_>>, Frame)> {
        let (sky, frame) = self.sky?;
        let satellite: Box<Moving<'_>> = match self.from {
            From::Course(course, start) => course.path(*frame, start),
            From::Path(path) => Box::new(Mover { frame: *frame, path: |date: Epoch| path(date).map_or([Vector3::new(f64::NAN, f64::NAN, f64::NAN); 3], State::parts) }),
        };
        Some((sky, satellite, *frame))
    }
    fn earth(&mut self) -> Spin { *self.earth.get_or_insert_with(|| (self.world.earth)(self.date)) }
    fn body(&mut self, body: Body) -> Result<State, Error> {
        // no body is anywhere at a date that is no number
        if self.date.0.is_nan() { return Err(no_date()); }
        let [position, velocity, acceleration] = self.world.ephemeris.ok_or_else(no_body)?.motion(body, Moment::new(self.date));
        Ok(State { position, velocity, acceleration })
    }
}

/// Nothing is anywhere at a date that is no number, for which Orekit has no message.
#[cold]
fn no_date() -> Error { Error::unchecked("the date is not a number") }

#[cold]
fn no_detector() -> Error { Error::refused("a detector does not work with this propagation") }

/// The guidance of one propagation.
pub(crate) struct Guide<'a> { plan: &'a Guidance, line: Timeline, forward: bool, sky: Option<(Sky<'a>, Frame)>, pub watching: Watching<'a>,
    /// Whether it matters which attitudes were asked for before, by a law or a frame that remembers.
    pub remembers: bool }

impl<'a> Guide<'a> {
    /// An error if a detector, a change or a law cannot be used. `seen` is for motion without a central body.
    pub fn new(plan: &'a Guidance, scene: &'a Scene<'a>, sky: Option<(Sky<'a>, Frame)>, seen: Option<Seen<'a>>, mu: f64, start: Epoch, forward: bool) -> Result<Self, Error> {
        if plan.changes.iter().any(|c| matches!(c.ahead(forward), Some(Duration::Asked(_)))) { return Err(Error::new(Orekit::BackwardPropagationNotSupportedByTransitionModel, ["".into()])); }
        if !plan.all().all(|law| law.fits(sky.as_ref().map(|s| s.0.tree))) { return Err(Error::refused("a law needs frames that there are not, or others than these")); }
        let mut watching = Watching::new(scene, None, &plan.detectors).map_err(|_| no_detector())?;
        if let Some(seen) = seen { watching.within(seen, false).map_err(|_| no_detector())?; }
        watching.begin(mu, start, forward);
        let remembers = sky.as_ref().is_some_and(|s| s.0.tree.remembers()) || plan.all().any(Law::remembers);
        Ok(Self { plan, line: Timeline(vec![(None, Phase::Law(plan.first))]), forward, sky, watching, remembers })
    }

    fn here<'x, 'y>(&'x self, world: &'x mut World<'y>, date: Epoch, from: From<'x>, earth: Option<Spin>) -> Here<'x, 'y, 'a> { Here { world, sky: self.sky.as_ref(), date, from, earth } }

    /// The attitude by which an impulse is given, if it has a law of its own.
    pub fn for_impulse(&self, impulse: usize, date: Epoch, course: &Course, world: &mut World) -> Option<Result<Rotation, Error>> {
        let law = &self.plan.impulses.iter().find(|l| l.0 == impulse)?.1;
        Some(law.rotation(date, &mut self.here(world, date, From::Course(course, date), None)))
    }

    /// The engines with laws of their own.
    pub fn engines(&self) -> impl Iterator<Item = usize> + 'a { self.plan.engines.iter().map(|l| l.0) }

    /// The attitude by which the engine with this place among them pushes.
    pub fn for_engine(&self, k: usize, date: Epoch, course: &Course, world: &mut World) -> Result<Rotation, Error> {
        self.plan.engines[k].1.rotation(date, &mut self.here(world, date, From::Course(course, date), None))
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

    /// The attitude with its rate;
    pub fn motion(&self, date: Epoch, course: &Course, world: &mut World) -> Result<Motion, Error> {
        let from = From::Course(course, date);
        let turn = match self.law(date) { Ok(law) => return law.motion(date, &mut self.here(world, date, from, None)), Err(turn) => turn };
        let other = &self.plan.laws[turn.other];
        let there = match turn.seen {
            Some(motion) => motion,
            None => other.motion(turn.date, &mut self.here(world, turn.date, from, Ok(turn.earth)))?,
        };
        let there = (other.date(turn.date), there);
        let ends = if self.forward { [turn.anchor, there] } else { [there, turn.anchor] };
        match &self.plan.changes[turn.change].turning.as_ref().expect("only with a transition").blend {
            Blend::Conditions(n) => between(&ends, *n, date),
            Blend::Own(blend) => blend(ends, date, course.state()?),
        }
    }

    /// The rotation alone, which can differ: see [`Law::rotation`]. In a transition it is that of the whole attitude, also where rounding puts the date just outside.
    pub fn rotation(&self, date: Epoch, course: &Course, world: &mut World) -> Result<Rotation, Error> {
        match self.line.at(date) {
            Phase::Law(k) => self.plan.laws[*k].rotation(date, &mut self.here(world, date, From::Course(course, date), None)),
            Phase::Turn(_) => Ok(self.motion(date, course, world)?.rotation),
        }
    }

    /// Whether the event is shown an attitude without rate.
    pub fn frozen(&self, k: usize) -> bool { self.plan.changes.get(k).is_none_or(|c| c.turning.is_none()) && self.watching.frozen(k) }

    /// The function of event `k`; `y` is Cartesian and `a` the semi-major axis if elements are integrated.
    pub fn switch(&mut self, k: usize, date: Epoch, y: &Values, a: Option<f64>, course: &Course, attitude: Motion) -> f64 {
        let ahead = self.plan.changes.get(k).and_then(|c| c.ahead(self.forward));
        let Some(Duration::Fixed(d)) = ahead else {
            self.watching.turned = Some(attitude.rotation);
            return self.watching.value(k, date, y, a);
        };
        // backward the event ends the transition, so what counts is the state where it starts
        let Ok(([p, v], alone)) = course.passing(-d) else { return f64::NAN };
        self.watching.turned = Some(attitude.shifted(-d).rotation);
        self.watching.alone = Some(alone);
        let g = self.watching.value(k, date.shifted(-d), &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], None);
        self.watching.alone = None;
        g
    }

    /// Notes event `k`, `t` seconds after the start, and says what to do.
    #[allow(clippy::too_many_arguments)]
    pub fn respond(&mut self, k: usize, t: f64, date: Epoch, course: &Course, mass: f64, attitude: Motion, increasing: bool, world: &mut World) -> Result<Action, Error> {
        let action = self.watching.respond(k, t, increasing);
        let Some(change) = self.plan.changes.get(k) else { return Ok(action) };
        let (now, next) = if self.forward { (change.past, change.future) } else { (change.future, change.past) };
        if !(if increasing { change.increasing } else { change.decreasing }) || !self.line.is_law(date, now) { return Ok(action); }
        let Some(turning) = change.turning.as_ref().filter(|_| now != next) else { self.add(Phase::Law(next), date); return Ok(action) };
        let duration = match &turning.duration { Duration::Fixed(d) => *d, Duration::Asked(ask) => ask(date, course.state()?, mass, attitude)? };
        if !(duration > 0.0 && duration.is_finite()) { return Err(Error::told("the transition has no duration")); }
        let other = date.shifted(if self.forward { duration } else { -duration });
        let earth = (world.earth)(other);
        let from = match &turning.path { Some(path) => From::Path(path), None => From::Course(course, date) };
        // Orekit asks for this attitude in any case, and there may be none
        let there = self.plan.laws[next].motion(other, &mut self.here(world, other, from, Ok(earth)))?;
        let anchor = (self.plan.laws[now].date(date), attitude);
        let range = if self.forward { [anchor.0, other] } else { [other, anchor.0] };
        let window = range[1].since(range[0]);
        if window < change.detector.threshold { return Err(Error::new(Orekit::TooShortTransitionTimeForAttitudesSwitch, [window.into(), change.detector.threshold.into()])); }
        self.add(Phase::Turn(Rc::new(Turn { change: k, anchor, other: next, date: other, earth, seen: turning.path.is_some().then_some(there), range })), date);
        self.add(Phase::Law(next), other);
        Ok(action)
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
        let made = |change| Guidance::new(vec![law(), law()], 0, vec![change]).is_ok();
        assert!(made(change(1, 30.0)));
        assert!(!made(change(2, 30.0)) && !made(change(1, 0.0)) && !made(change(1, f64::NAN)));
    }
}
