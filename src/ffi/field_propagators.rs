//! Propagators with derivatives, for the Java side. A case is a satellite with what goes along and a list of things to do with it. All that anyone sees of it goes into a row of numbers.
use super::dsst::Field;
use super::errors::{forget, note};
use super::field_frames::epoch;
use super::field_spacecraft::{describe, read, CHOICES, GIVEN, STATE};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::bodies::{Body, Center, Ephemeris};
use crate::dsst::term::Term;
use crate::dsst::Kind;
use crate::gnss::{Calendar, GnssDate, System};
use crate::coordinates::{FieldPlace, Triple};
use crate::frames::heap::{apart, boxed};
use crate::frames::{FieldTree, Frame};
use crate::lof::Lof;
use crate::math::plain::Plain;
use crate::math::scalar::Scalar;
use crate::math::field_rotation::FieldRotation;
use crate::math::{Rotation, Vector3};
use crate::orbits::field::FieldOrbit;
use crate::orbits::Anomaly;
use crate::analytical::Zonal;
use crate::tle::FieldTle;
use crate::forces::{Segment, Spans, Thrust};
use crate::propagation::{Cost, Variables};
use crate::propagator::Ticket;
use crate::errors::{Error, Orekit, Own};
use crate::propagation::field::{AlongFrame, AlongPath, Along, Analytical, Answer, Between, BrouwerLyddane, Celestial, Control, Detector, EcksteinHechler, Elements, Engine, Equations, Event, EventHandler, Events, Extra, FieldBroadcast, FieldEleven, FieldAttitude, FieldLaw, FieldPath, FieldState, FixedStepHandler, Flattening, Force, Handlers, Impulse, Integrated, Intelsat, Interpolator, Interval, Navigation, Kepler, MeanForce, Measure, Method, Numerical, Provided, Provider, Push, Recorder, Step, StepHandler, Stored, Whereabouts, };
use crate::time::{Dated, Epoch, FieldEpoch, Interpolation};
use std::cell::{Cell, RefCell};
use super::slice;
use std::sync::Arc;

const NAMES: [&str; 3] = ["one", "two", "three"];
const AXES: [&str; 16] = ["TNW", "QSW", "LVLH", "LVLH_CCSDS", "VVLH", "VNC", "EQW", "NTW", "ENU", "NED", "TNW_INERTIAL", "QSW_INERTIAL", "LVLH_INERTIAL", "LVLH_CCSDS_INERTIAL", "VVLH_INERTIAL", "VNC_INERTIAL"];

/// The numbers of one case.
#[repr(C)]
pub struct Case {
    /// 0 for two-body motion as it is, 1 with law, attraction and mass, 2 for states that are known, 3 with a law, 4 for integration, 5 for Eckstein-Hechler and 6 for Brouwer-Lyddane.
    /// The last two have radius, attraction and zonal terms of the field in `numeric.absolute`, M2 in the first of `numeric.steps`, and mean elements if `numeric.set` is 1.
    /// 7 for SGP4 and SDP4 with the first state as mean elements, B* in place of the attraction, and TEME as frame.
    /// 8 for Intelsat's elements at the date of the first state, made of other numbers here, with an inertial frame and an Earth-fixed one in place of `points`.
    /// 10 for the integration of mean elements: whether the initial ones are osculating in place of the kind of elements, and whether those that are told are in place of their angle.
    /// 9 for a navigation satellite with the same frames: the system in place of the kind of elements, and 1 in place of their angle if it starts from the first state, not from the elements of that.
    model: i32,
    /// How many points are interpolated, and the frame in which.
    points: i32, frame: i32,
    /// How many there are of each.
    states: i32, laws: i32, providers: i32, detectors: i32, tasks: i32,
    threshold: f64,
    /// From where the dates in the results count.
    from: [i64; 2],
    x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES],
    /// Along a frame (0) or along the path (1), its axes, and a frame.
    law: *const [i32; 3], offset: *const [f64; 4],
    /// What is provided, its name, and a number or the name that it waits for.
    provider: *const [i32; 3],
    /// The function, the most evaluations, the event that has an answer, the answer, and the state or name for that.
    detector: *const [i32; 5], interval: *const f64,
    /// What to do: which handlers of steps go along, which detectors, a frame, and which law, provider or state.
    task: *const [i32; 5], task_dates: *const [[i64; 2]; 2],
    numeric: Numeric,
    averaged: Averaged,
}

/// What an integration of mean elements needs beside that: the harmonics, the rate at which the body turns, and the frames in which the ephemeris gives the Sun and the Moon.
#[repr(C)]
struct Averaged { field: *const Field, rate: f64, bodies: [i32; 2] }

/// What an integration needs.
#[repr(C)]
struct Numeric {
    /// Order 8 or 4; the variables and their angle, or -1 for coordinates; whether the attraction is given (1), and whether the central body does not attract (2); whether the end is the next
    /// start; how many forces and equations there are, and how many forces and equations act from the start.
    method: i32, set: i32, angle: i32, attraction: i32, goes_on: i32, forces: i32, equations: i32, first_forces: i32,
    /// The least and largest step, the first one, the size of all, and the most evaluations.
    steps: [f64; 5], absolute: [f64; 7], relative: [f64; 7],
    /// What a force is, and between which dates it acts.
    force: *const i32, force_dates: *const [[i64; 2]; 2],
    /// The name of an equation, how many numbers it has, the one it waits for, and whether it changes the motion.
    equation: *const [i32; 4],
}

/// What was seen.
pub(super) struct Log<'a, T> { pub rows: RefCell<Vec<T>>, pub growing: &'a Growing, pub from: Epoch, /// Whether the order of names counts.
    pub in_order: bool }

impl<T: Row> Log<'_, T> {
    pub fn all(&self, x: impl IntoIterator<Item = T>) { self.rows.borrow_mut().extend(x); }
    pub fn mark(&self, code: f64) { self.all([T::from(code)]); }
    fn date(&self, at: &FieldEpoch<T>) { self.all([at.since_epoch(self.from)]); }
    /// In short what there is to know. Fails like the handlers in Java where Orekit finds no place for the orbit.
    pub fn note(&self, code: f64, state: &FieldState<T>) -> Result<(), Error> {
        self.mark(code);
        self.date(&state.at());
        let place = state.path.stamped()?.place;
        self.all(place.position.0);
        self.all(place.velocity.0);
        self.all(state.attitude.stamped.turn.rotation.0);
        self.all(state.attitude.stamped.turn.rate.0);
        self.all([state.mass, state.mass_rate]);
        for name in NAMES {
            let first = match state.extra.get(name) {
                None => T::from(-1.0),
                Some(Extra::Numbers(numbers)) => numbers.first().copied().unwrap_or(T::from(-2.0)),
                Some(Extra::Other(thing)) => T::from(thing.downcast_ref::<i32>().map_or(-3.0, |&n| f64::from(n))),
            };
            self.all([first]);
        }
        Ok(())
    }
    /// Writes -1, and notes why.
    fn failed(&self, why: &Error) { self.noted(why); self.mark(-1.0); }
    fn noted(&self, why: &Error) { note(self.rows.borrow().len(), why.clone()); }
    pub fn whole(&self, state: Result<&FieldState<T>, &Error>) {
        if let Err(why) = state { self.noted(why); }
        let mut row = vec![0.0; STATE * T::SIZE];
        describe(self.growing, state, self.from, self.in_order, &mut Results(&mut row));
        self.all(row.chunks_exact(T::SIZE).map(T::read));
    }
}

#[derive(Clone)]
pub(super) enum Law { Frame(AlongFrame), Path(AlongPath) }

impl<T: Row> FieldLaw<T> for Law {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> {
        match self { Self::Frame(law) => law.attitude(tree, path, at, frame), Self::Path(law) => law.attitude(tree, path, at, frame) }
    }
    fn rotation(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> {
        match self { Self::Frame(law) => law.rotation(tree, path, at, frame), Self::Path(law) => law.rotation(tree, path, at, frame) }
    }
}

struct Data<'a, T> { what: i32, name: &'static str, number: i32, c: T, log: &'a Log<'a, T> }

impl<T: Row> Provider<T> for Data<'_, T> {
    fn name(&self) -> &str { self.name }
    fn begin(&self, initial: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.log.note(50.0 + f64::from(self.what), initial)?; self.log.date(target); Ok(()) }
    fn waits(&self, state: &FieldState<T>) -> bool { match self.what { 1 => state.extra.get(NAMES[self.number as usize]).is_none(), 5 => true, _ => false } }
    fn data(&self, state: &FieldState<T>) -> Result<Extra<T>, Error> {
        let t = state.at().since_epoch(self.log.from);
        Ok(match self.what {
            0 => Extra::Numbers(vec![state.mass * 2.0 + self.c, t]),
            1 => match state.extra.get(NAMES[self.number as usize]) { Some(Extra::Numbers(n)) if !n.is_empty() => Extra::Numbers(vec![n[0] + self.c]), _ => Extra::Numbers(vec![self.c]) },
            2 => Extra::Other(Arc::new(self.number)),
            _ if t.value() > self.c.value() => return Err(Error::told("too late")),
            _ => Extra::Numbers(vec![t]),
        })
    }
}

/// Logs steps. It fails at one of them, if that is said, and may look at the middle of each.
struct Seer<'a, T> { code: f64, log: &'a Log<'a, T>, middle: bool, last: i32 }

impl<T: Row> StepHandler<T> for Seer<'_, T> {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.log.note(self.code, start)?; self.log.date(target); Ok(()) }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> {
        self.last -= 1;
        if self.last == 0 { return Err(Error::told("no more")); }
        self.log.mark(if step.forward() { 1.0 } else { 2.0 });
        self.log.note(self.code + 1.0, step.previous()?)?;
        self.log.note(self.code + 2.0, step.current()?)?;
        if self.middle {
            let (a, b) = (step.previous()?.at(), step.current()?.at());
            self.log.note(self.code + 3.0, &step.at(&a.shifted_by(b.since(&a) * 0.3))?)?;
        }
        Ok(())
    }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { self.log.note(self.code + 4.0, end)?; Ok(()) }
}

impl<T: Row> FixedStepHandler<T> for Seer<'_, T> {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>, seconds: T) -> Result<(), Error> { self.log.note(self.code, start)?; self.log.date(target); self.log.all([seconds]); Ok(()) }
    fn step(&mut self, state: &FieldState<T>) -> Result<(), Error> { self.log.note(self.code + 1.0, state)?; Ok(()) }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { self.log.note(self.code + 4.0, end)?; Ok(()) }
}

/// Handlers of which another one comes or goes at each of its first calls.
struct Company<'a, T: Scalar> { log: &'a Log<'a, T>, seconds: T, all: Handlers<'a, T>, tickets: Vec<Ticket>, calls: i32 }

impl<T: Row> Company<'_, T> {
    fn first(&mut self) -> Result<(), Error> { self.tickets = vec![self.all.add(Seer { code: 140.0, log: self.log, middle: false, last: 0 })?]; Ok(()) }
    fn called(&mut self) -> Result<(), Error> {
        let seer = |code, middle| Seer { code, log: self.log, middle, last: 0 };
        self.calls += 1;
        match self.calls {
            1 => { let ticket = self.all.every(self.seconds, seer(150.0, false))?; self.tickets.push(ticket); }
            2 => drop(self.all.add(seer(160.0, true))?),
            3 => self.all.remove(self.tickets[0])?,
            4 => self.all.remove(self.tickets[1])?,
            5 => drop(self.all.add(seer(170.0, false))?),
            6 => self.all.clear()?,
            7 => drop(self.all.add(seer(180.0, false))?),
            _ => {}
        }
        Ok(())
    }
}

impl<T: Row> StepHandler<T> for Company<'_, T> {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.all.begin(start, target)?; self.called() }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> { self.all.step(step)?; self.called() }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { self.all.finish(end)?; self.log.mark(self.all.len() as f64); Ok(()) }
}

/// What to do after one event of a detector, by its number.
pub(super) struct Watcher<'a, T> { pub log: &'a Log<'a, T>, pub plans: Vec<[i32; 5]>, pub amounts: Vec<T>, pub seen: Vec<i32>, pub states: &'a [Option<FieldState<T>>],
    /// For impulses.
    pub kick: Option<(&'a FieldTree<'a, T>, &'a Law)> }

impl<T: Row> Watcher<'_, T> {
    fn impulse(&self, event: &Event<T>, which: i32, c: T) -> Result<Answer<T>, Error> {
        let (tree, law) = self.kick.expect("a tree");
        let change = Triple([c * 1e-3, c * -2e-3, c * 3e-3]);
        let attitude = (which >= 3).then(|| Arc::new(law.clone()) as Arc<dyn FieldLaw<T>>);
        Impulse { cost: Cost::ALL[which as usize % 4], attitude, ..Impulse::new(change, c * c + 200.0) }.answer(tree, event)
    }
    /// Another state in place of the one at an event.
    fn other(&self, state: &FieldState<T>, what: i32, which: i32, amount: T) -> Result<FieldState<T>, Error> {
        let new = state.clone();
        Ok(match what {
            3 => FieldState { mass: state.mass - amount, ..new },
            4 => {
                let (FieldPath::Orbit(orbit, frame), Ok(place)) = (&state.path, state.path.stamped()) else { return Err(Orekit::UndefinedOrbit.into()) };
                let FieldPlace { position, velocity, acceleration } = place.place;
                let place = FieldPlace { position, velocity: velocity.scale(T::ONE + amount * 1e-5), acceleration };
                let orbit = FieldOrbit::from_place(orbit.variables, place, orbit.at, orbit.mu)?;
                FieldState::new(&self.log.growing.tree, FieldPath::Orbit(orbit, *frame), state.attitude, state.mass)?
            }
            5 => new.with(NAMES[which as usize % 3], vec![amount]),
            6 => state.shifted_by(amount)?,
            _ => self.states[which as usize % self.states.len()].clone().ok_or_else(no_state)?,
        })
    }
}

impl<T: Row> EventHandler<T> for Watcher<'_, T> {
    fn begin(&mut self, detector: usize, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.log.note(100.0 + detector as f64, start)?; self.log.date(target); Ok(()) }
    fn occurred(&mut self, event: &Event<T>) -> Result<Answer<T>, Error> {
        self.log.note(if event.increasing { 110.0 } else { 120.0 } + event.detector as f64, event.state)?;
        self.log.mark(if event.forward { 1.0 } else { 2.0 });
        self.seen[event.detector] += 1;
        let [_, _, number, what, which] = self.plans[event.detector];
        if self.seen[event.detector] != number { return Ok(Answer::Continue); }
        Ok(match what { 0 => Answer::Continue, 1 => Answer::Stop, 2 => Answer::Restart, 8 => return Err(Error::told("enough")), 9 => self.impulse(event, which, self.amounts[event.detector])?, 10 => Answer::LookAgain, _ => Answer::Reset(self.other(event.state, what, which, self.amounts[event.detector])?) })
    }
    fn finish(&mut self, detector: usize, end: &FieldState<T>) -> Result<(), Error> { self.log.note(130.0 + detector as f64, end)?; Ok(()) }
}

/// A force that only the test knows.
#[derive(Clone)]
struct Shove<T> { what: i32, c: T, from: Epoch, span: [Epoch; 2] }

/// Adds one of these, or one of the forces that the library has. What it is in the lowest four bits, then two for the cost, one for another attitude and one for a burn that ends at its date; the
/// frame, and one without thrust.
fn act<'l, T: Row>(model: &mut Numerical<'_, 'l, T>, force: &Shove<T>, frames: &[Frame], law: &Law) {
    let Shove { what, c, span: [from, to], .. } = *force;
    let on = |k: i32| what >> k & 1 != 0;
    let v = if on(16) { 0.0 } else { c.value() };
    let (isp, direction, cost) = (200.0 + 10.0 * v, Vector3::new(1.0, -0.3, 0.2 * v), Cost::ALL[(what >> 4 & 3) as usize]);
    let thrust = match what & 15 {
        0..=6 => return model.add_force(force.clone()),
        7 => return model.add_force(Flattening { gm: 3.986004415e14, radius: 6378136.3, j2: 1.0826e-3.into(), frame: frames[(what >> 8 & 255) as usize] }),
        8 | 12 => Thrust::basic(v, isp, direction, cost),
        9 => Thrust::scaled(v, isp, direction, Vector3::new(1.0, 0.5, -0.25)),
        10 => Thrust::spherical(isp, v, 0.7, -0.4),
        _ => {
            let middle = from.shifted(0.5 * to.since(from));
            let one = Segment { reference: from, components: [vec![v], vec![v, 1e-3], vec![0.1 * v, -1e-4, 1e-8]] };
            let two = Segment { reference: middle, components: [vec![-v, 1e-4], vec![0.0], vec![v, 0.0, 1e-9]] };
            Thrust::Profile { segments: Spans::new(None, vec![(from, Some(one)), (middle, Some(two)), (to, None)]).expect("dates in order"), isp, cost }
        }
    };
    if what & 15 == 12 {
        // from a node to an apside or the other way round, now and then only the events that increase, or later ones
        let (frame, swapped, slope, moved) = (frames[(what >> 8 & 255) as usize], on(17), on(18), on(19));
        let engine = Engine::by_events(move || {
            let mut both = if swapped { [Measure::apside(), Measure::node(frame)] } else { [Measure::node(frame), Measure::apside()] };
            if slope { let [a, b] = both; both = [a.slope(true), b]; }
            if moved { let [a, b] = both; both = [a, b.shifted(T::from(30.0), T::from(-20.0), false)]; }
            both.map(|measure| Detector { measure, interval: Interval::Constant(400.0), threshold: T::from(1e-7), max_calls: 100 })
        }, thrust);
        return model.add_force(if on(6) { engine.turned(law.clone()) } else { engine });
    }
    let engine = if on(7) { Engine::new(to, from.since(to), thrust) } else { Engine::new(from, to.since(from), thrust) };
    model.add_force(if on(6) { engine.turned(law.clone()) } else { engine });
}

impl<T: Row> Force<T> for Shove<T> {
    fn needs_spin(&self) -> bool { self.what == 4 }
    fn push(&self, _: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let t = state.at().since_epoch(self.from);
        let turn = &state.attitude.stamped.turn;
        let ahead = |c: T| turn.rotation.apply_inverse(Triple::fixed(Vector3::PLUS_I)).scale(c / state.mass);
        let place = || Ok::<_, Error>(state.path.stamped()?.place);
        Ok(Some(match self.what {
            0 => Push { acceleration: Triple([self.c * 1e-6, self.c * -2e-6, self.c * 3e-6]), flow: Some(self.c * self.c * -1e-7) },
            1 => ahead(self.c).into(),
            2 => place()?.velocity.scale(self.c * -1e-9).into(),
            3 => {
                let [a, b] = self.span.map(|d| state.at().since_epoch(d).value());
                if a < 0.0 || b >= 0.0 { return Ok(None); }
                Push { acceleration: ahead(self.c), flow: Some(self.c * self.c * -1e-6) }
            }
            4 => turn.rate.cross(place()?.position).scale(self.c * 1e-9).into(),
            5 if t.value() > self.c.value() * 1000.0 => return Err(Error::told("too late")),
            5 => Triple::ZERO.into(),
            _ => Push { acceleration: Triple::ZERO, flow: Some(self.c) },
        }))
    }
    fn switches(&self) -> Vec<Detector<'_, T>> {
        if self.what != 3 { return Vec::new(); }
        self.span.iter().map(|&d| Detector { measure: Measure::Of(Box::new(move |_, state| Ok(state.at().since_epoch(d)))), interval: 1000.0.into(), threshold: T::from(1e-6), max_calls: 100 }).collect()
    }
}

/// Numbers that are integrated along.
struct More<'a, T> { name: &'static str, count: usize, waits: i32, pushes: bool, c: T, log: &'a Log<'a, T> }

impl<T: Row> Equations<T> for More<'_, T> {
    fn name(&self) -> &str { self.name }
    fn count(&self) -> usize { self.count }
    fn begin(&self, initial: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.log.note(70.0, initial)?; self.log.date(target); Ok(()) }
    fn waits(&self, state: &FieldState<T>) -> bool { match self.waits { 0..=2 => state.rates.get(NAMES[self.waits as usize]).is_none(), 4 => true, _ => false } }
    fn rates(&self, state: &FieldState<T>) -> Result<(Vec<T>, Option<Vec<T>>), Error> {
        let y = state.numbers(self.name)?;
        let own = (0..self.count).map(|k| y[k] * -1e-4 + self.c + state.mass_rate * (k as f64)).collect();
        Ok((own, self.pushes.then(|| vec![self.c * 1e-15; 7])))
    }
}

/// A propagator, or the part of one that it has just gone.
enum Model<'t, 'l, T: Row> { Kepler(Box<Analytical<'t, 'l, T, Kepler<T>>>), Stored(Box<Analytical<'t, 'l, T, Stored<T>>>), KeplerPart(Box<Analytical<'t, 'l, T, Between<Kepler<T>>>>), StoredPart(Box<Analytical<'t, 'l, T, Between<Stored<T>>>>), Numerical(Box<Numerical<'t, 'l, T>>), NumericalPart(Box<Analytical<'t, 'l, T, Integrated<'l, T>>>),
    Hechler(Box<Analytical<'t, 'l, T, EcksteinHechler<T>>>), HechlerPart(Box<Analytical<'t, 'l, T, Between<EcksteinHechler<T>>>>), Lyddane(Box<Analytical<'t, 'l, T, BrouwerLyddane<T>>>), LyddanePart(Box<Analytical<'t, 'l, T, Between<BrouwerLyddane<T>>>>),
    Tle(Box<Analytical<'t, 'l, T, Elements<T>>>), TlePart(Box<Analytical<'t, 'l, T, Between<Elements<T>>>>), Intelsat(Box<Analytical<'t, 'l, T, Intelsat<T>>>), IntelsatPart(Box<Analytical<'t, 'l, T, Between<Intelsat<T>>>>),
    Navigation(Box<Analytical<'t, 'l, T, Navigation<T>>>), NavigationPart(Box<Analytical<'t, 'l, T, Between<Navigation<T>>>>) }

macro_rules! with_model { ($model:expr, $m:ident => $then:expr) => { match $model { Model::Kepler($m) => $then, Model::Stored($m) => $then, Model::KeplerPart($m) => $then, Model::StoredPart($m) => $then, Model::Numerical($m) => $then, Model::NumericalPart($m) => $then,
    Model::Hechler($m) => $then, Model::HechlerPart($m) => $then, Model::Lyddane($m) => $then, Model::LyddanePart($m) => $then, Model::Tle($m) => $then, Model::TlePart($m) => $then, Model::Intelsat($m) => $then, Model::IntelsatPart($m) => $then, Model::Navigation($m) => $then, Model::NavigationPart($m) => $then } }; }

/// So often no detector is asked in one propagation, unless Orekit looks for the same events for ever.
fn no_state() -> Error { Error::refused("this state does not exist") }

const MOST: usize = 100_000;

fn function<'d, T: Row>(what: i32, c: T, from: Epoch, asked: &'d Cell<usize>) -> impl Fn(&FieldTree<'_, T>, &FieldState<T>) -> Result<T, Error> + 'd {
    move |_, state| {
        asked.set(asked.get() + 1);
        if asked.get() > MOST { return Err(Error::endless("the function was asked too often")); }
        let t = state.at().since_epoch(from);
        let place = state.path.stamped()?.place;
        Ok(match what {
            0 => t - c,
            1 => place.position.0[2],
            2 => place.position.dot(place.velocity),
            3 => (t - c) * (t - c),
            4 => Scalar::sin(t * 6.283185307179586 / c),
            5 if t.value() > c.value() => return Err(Error::told("too late")),
            5 => place.position.0[0],
            _ => state.mass - c,
        })
    }
}

#[allow(clippy::too_many_lines)]
fn follow<T: Row + Term>(tree: &FieldTree<'_, T>, growing: &Growing, ephemeris: &'static Ephemeris, case: &Case) -> Vec<T> {
    let some = |n: i32| n as usize;
    let log = Log { rows: RefCell::default(), growing, from: epoch(case.from), in_order: !matches!(case.model, 2 | 3) };
    // the numbers: states, the attraction and the mass, one for each provider, two for each detector, three for each task, one for each force and equation
    let size = (some(case.states) * GIVEN + 2 + some(case.providers) + 2 * some(case.detectors) + 3 * some(case.tasks) + some(case.numeric.forces) + some(case.numeric.equations)) * T::SIZE;
    let mut x = Numbers(unsafe { slice::from_raw_parts(case.x, size) });
    let (dates, choices) = unsafe { (slice::from_raw_parts(case.dates, some(case.states)), slice::from_raw_parts(case.choices, some(case.states))) };
    let states: Vec<Option<FieldState<T>>> = dates.iter().zip(choices).map(|(d, c)| read(growing, &mut x, d.map(epoch), c)).collect();
    let [mu, mass] = x.some();
    let laws: Vec<Law> = unsafe { slice::from_raw_parts(case.law, some(case.laws)).iter().zip(slice::from_raw_parts(case.offset, some(case.laws))) }.map(|(&[what, axes, frame], &[a, b, c, d])| {
        let frame = growing.frames[some(frame)];
        if what == 0 { Law::Frame(AlongFrame(frame)) } else { Law::Path(AlongPath { axes: Lof::from_name(AXES[some(axes)]).expect("axes"), offset: Rotation::new(a, b, c, d), inertial: frame }) }
    }).collect();
    let mut provided_numbers = Vec::new();
    let provided: Vec<Provided<T>> = unsafe { slice::from_raw_parts(case.provider, some(case.providers)) }.iter().map(|&[what, name, number]| {
        let c: T = x.next();
        provided_numbers.push(c);
        if what == 3 {
            return Provided::Change(Arc::new(move |state: FieldState<T>| Ok(FieldState { mass: state.mass + c, ..state })));
        }
        Provided::data(Data { what, name: NAMES[some(name)], number, c, log: &log })
    }).collect();
    let plans = unsafe { slice::from_raw_parts(case.detector, some(case.detectors)) };
    let intervals = unsafe { slice::from_raw_parts(case.interval, some(case.detectors)) };
    let amounts: Vec<[T; 2]> = plans.iter().map(|_| x.some()).collect();
    let n = &case.numeric;
    let (kinds, spans) = unsafe { (slice::from_raw_parts(n.force, some(n.forces)), slice::from_raw_parts(n.force_dates, some(n.forces))) };
    let mut last = Numbers(&x.0[3 * some(case.tasks) * T::SIZE..]);
    let forces: Vec<Shove<T>> = kinds.iter().zip(spans).map(|(&what, d)| Shove { what, c: last.next(), from: log.from, span: d.map(epoch) }).collect();
    let equations: Vec<_> = unsafe { slice::from_raw_parts(n.equation, some(n.equations)) }.iter().map(|&[name, count, waits, pushes]| (NAMES[some(name)], some(count), waits, pushes == 1, last.next())).collect();

    let harmonics = unsafe { case.averaged.field.as_ref().map(|f| f.harmonics()) };
    let made = (|| {
        let first = states[0].clone().ok_or_else(no_state)?;
        // each in a function of its own, whose stack is free again before the propagation
        match (case.model, first.path) {
            (0, FieldPath::Orbit(orbit, frame)) => apart(|| Ok::<_, Error>(Model::Kepler(Box::new(Analytical::kepler(tree, orbit, frame)?)))),
            (1, FieldPath::Orbit(orbit, frame)) => apart(|| Ok(Model::Kepler(Box::new(Analytical::kepler_with(tree, orbit, frame, laws[0].clone(), mu, mass)?)))),
            (kind @ (5 | 6), FieldPath::Orbit(orbit, frame)) => apart(|| {
                let [radius, gm, c @ ..] = n.absolute;
                let (field, m2, is_mean) = (Zonal { radius, mu: gm, c }, T::from(n.steps[0]), n.set == 1);
                Ok(if kind == 5 { Model::Hechler(Box::new(Analytical::averaged(tree, orbit, frame, laws[0].clone(), field, mu, m2, mass, is_mean)?)) }
                else { Model::Lyddane(Box::new(Analytical::averaged(tree, orbit, frame, laws[0].clone(), field, mu, m2, mass, is_mean)?)) })
            }),
            (7, FieldPath::Orbit(orbit, _)) => apart(|| Ok(Model::Tle(Box::new(Analytical::tle_with(tree, FieldTle::from_orbit(&orbit, mu)?, growing.frames[some(case.frame)], laws[0].clone(), mass)?)))),
            // the numbers are those of the providers, detectors, forces and equations: enough for eleven
            (8, path) => apart(|| {
                let c: Vec<T> = provided_numbers.iter().copied().chain(amounts.iter().flatten().copied()).chain(forces.iter().map(|f| f.c)).collect();
                let small = |k: usize| c[k % c.len()] * n.relative[k % 7];
                let elements = FieldEleven { at: path.at(), mean: [small(0) * 100.0, small(1), small(2) * 0.01], longitude: [[small(3), small(4) * 0.1], [small(5), small(6) * 0.1]], latitude: [[small(7), small(8) * 0.1], [small(9), small(10) * 0.1]] };
                Ok(Model::Intelsat(Box::new(Analytical::intelsat_with(tree, elements, growing.frames[some(case.frame)], growing.frames[some(case.points)], laws[0].clone(), mass)?)))
            }),
            (9, path) => apart(|| {
                let c: Vec<T> = provided_numbers.iter().copied().chain(amounts.iter().flatten().copied()).chain(forces.iter().map(|f| f.c)).collect();
                let small = |k: usize, size: f64| c[k % c.len()] * (n.relative[k % 7] * size);
                let system = System::from_id(n.set).expect("one of five");
                let toe = GnssDate::from_epoch(path.at().date, [Calendar::Gps, Calendar::Galileo, Calendar::Beidou, Calendar::Gps, Calendar::Navic][n.set as usize]);
                let fixed = growing.frames[some(case.points)];
                let mut message = FieldBroadcast {
                    system, toe, mu, elements: [T::ZERO; 6], rates: [small(0, 1.0e-5), small(3, 1.0e-13), small(4, 1.0e-13)], motion: [small(1, 1.0e-13), small(2, 1.0e-17)],
                    harmonics: [[small(5, 1.0e-6), small(6, 1.0e-6)], [small(7, 1.0e-2), small(8, 1.0e-2)], [small(9, 1.0e-6), small(10, 1.0e-6)]],
                };
                Ok(if n.angle == 1 {
                    let state = states[0].as_ref().ok_or_else(no_state)?;
                    Model::Navigation(Box::new(Analytical::navigation_from(tree, state, &message, fixed, laws[0].clone())?))
                } else {
                    let FieldPath::Orbit(orbit, _) = path else { return Err(Orekit::UndefinedOrbit.into()) };
                    let k = orbit.convert(Variables::Keplerian(Anomaly::Eccentric))?;
                    let [a, e, i, pa, raan, _] = k.elements().values;
                    (message.mu, message.elements) = (k.mu, [a, e, i, pa, raan, k.angle(Anomaly::Mean)?]);
                    Model::Navigation(Box::new(Analytical::navigation_with(tree, message, growing.frames[some(case.frame)], fixed, laws[0].clone(), mass)?))
                })
            }),
            (0 | 1 | 5..=7, _) => return Err(Orekit::UndefinedOrbit.into()),
            (4 | 10, _) => apart(|| {
                let [min, max, first, fixed, most] = n.steps;
                let method = if n.method == 8 { Method::DormandPrince853(Control { min, max, absolute: n.absolute.to_vec(), relative: n.relative.to_vec(), first: (first > 0.0).then_some(first) }) } else { Method::RungeKutta4(fixed) };
                let initial = states[0].clone().ok_or_else(no_state)?;
                let mut model = if case.model == 4 {
                    let mut model = Numerical::new(tree, method, laws[0].clone(), initial);
                    model.set_variables(Variables::from_ids(n.set, n.angle));
                    model
                } else {
                    let field = harmonics.as_ref().expect("harmonics");
                    let body = |center, body, k: usize| MeanForce::Body(Celestial { ephemeris, center, frame: growing.frames[some(case.averaged.bodies[k])] }, ephemeris.gm(body));
                    let acting = kinds.iter().map(|&what| {
                        let frame = growing.frames[some(what >> 8)];
                        match what & 255 {
                            0 => MeanForce::Zonal(field, Some(frame)),
                            1 => MeanForce::Zonal(field, None),
                            2 => MeanForce::Tesseral(field, frame, case.averaged.rate),
                            3 => MeanForce::J2Squared(field),
                            4 => body(Center::Sun, Body::Sun, 0),
                            _ => body(Center::Moon, Body::Moon, 1),
                        }
                    }).collect();
                    Numerical::averaged(tree, method, laws[0].clone(), initial, acting, [n.set, n.angle].map(|k| if k == 1 { Kind::Osculating } else { Kind::Mean }))?
                };
                model.most = Some(most as u32);
                if n.attraction & 2 != 0 { model.without_center(); model.reset(states[0].as_ref().ok_or_else(no_state)?)?; }
                if n.attraction & 1 != 0 { model.set_attraction(mu); }
                model.goes_on = n.goes_on == 1;
                model.stores = true;
                if case.model == 4 { for force in &forces[..some(n.first_forces)] { act(&mut model, force, &growing.frames, &laws[1]); } }
                Ok(Model::Numerical(Box::new(model)))
            }),
            (model, _) => apart(|| {
                let how = Interpolator::new(Interpolation { points: some(case.points), threshold: case.threshold }, growing.frames[some(case.frame)]);
                // the last state is for events
                let known: Vec<_> = states[..states.len() - 1].iter().cloned().collect::<Option<_>>().ok_or_else(no_state)?;
                Ok(Model::Stored(Box::new(if model == 2 { Analytical::stored(tree, known, how)? } else { Analytical::stored_with(tree, known, how, laws[0].clone())? })))
            }),
        }
    })();
    let mut model = match made { Ok(model) => model, Err(why) => { log.failed(&why); return log.rows.take(); } };

    let (tasks, task_dates) = unsafe { (slice::from_raw_parts(case.task, some(case.tasks)), slice::from_raw_parts(case.task_dates, some(case.tasks))) };
    for (&[what, handlers, watched, frame, which], &task_dates) in tasks.iter().zip(task_dates) {
        let [shift, other_shift, seconds]: [T; 3] = x.some();
        let [date, start] = [(task_dates[0], shift), (task_dates[1], other_shift)].map(|(d, s)| FieldEpoch::from(epoch(d)).shifted_by(s));
        let (frame, which) = (growing.frames[some(frame)], some(which));
        log.mark(1000.0 + f64::from(what));
        match what {
            0 | 1 => {
                let mut recorder = Recorder { goes_on: which == 1, ..Recorder::default() };
                let seer = |code: f64, middle, last| Seer { code, log: &log, middle, last };
                let mut company = Company { log: &log, seconds, all: Handlers::new(), tickets: Vec::new(), calls: 0 };
                let mut steps = Handlers::new();
                if handlers & 1 != 0 { let _ = steps.add(seer(10.0, false, 0)); }
                if handlers & 2 != 0 { let _ = steps.every(seconds, seer(20.0, false, 0)); }
                if handlers & 4 != 0 { let _ = steps.add(seer(30.0, true, 0)); }
                if handlers & 8 != 0 { let _ = steps.add(seer(40.0, false, 3)); }
                if handlers & 16 != 0 { let _ = steps.add(&mut recorder); }
                if handlers & 32 != 0 { let _ = company.first().and_then(|()| steps.add(&mut company)); }
                let asked = Cell::new(0);
                let used: Vec<usize> = (0..plans.len()).filter(|d| watched >> d & 1 != 0).collect();
                let detectors: Vec<Detector<T>> = used.iter().map(|&d| Detector { measure: Measure::Of(Box::new(function(plans[d][0], amounts[d][0], log.from, &asked))), interval: intervals[d].into(), threshold: amounts[d][1], max_calls: plans[d][1] as u32 }).collect();
                let mut watcher = Watcher { log: &log, kick: Some((tree, &laws[1])), plans: used.iter().map(|&d| plans[d]).collect(), amounts: used.iter().map(|&d| amounts[d][0]).collect(), seen: vec![0; used.len()], states: &states };
                let along = Along { steps: if handlers == 0 { None } else { Some(&mut steps) }, events: if used.is_empty() { None } else { Some(Events { detectors: &detectors, handler: &mut watcher }) } };
                let end = with_model!(&mut model, m => boxed(|| if what == 0 { m.go(&date, along) } else { m.run(start, &date, along) }));
                drop(steps);
                for state in &recorder.states { let _ = log.note(60.0, state); }
                log.whole((*end).as_ref());
                // the propagator may be left halfway
                if end.as_ref().as_ref().is_err_and(|e| e.is(Own::Endless) || e.is(Own::Told)) { log.mark(-7.0); return log.rows.take(); }
            }
            2 => with_model!(&model, m => apart(|| log.whole(m.initial().as_ref()))),
            3 => match &model { Model::Numerical(_) => log.whole(Err(&Error::unchecked("an integrated motion has no state of its own at a date"))), Model::Kepler(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::Stored(m) => apart(|| log.whole(m.state(&date).as_ref())),
                Model::KeplerPart(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::StoredPart(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::NumericalPart(m) => apart(|| log.whole(m.state(&date).as_ref())),
                Model::Hechler(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::HechlerPart(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::Lyddane(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::LyddanePart(m) => apart(|| log.whole(m.state(&date).as_ref())),
                Model::Tle(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::TlePart(m) => apart(|| log.whole(m.state(&date).as_ref())),
                Model::Intelsat(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::IntelsatPart(m) => apart(|| log.whole(m.state(&date).as_ref())),
                Model::Navigation(m) => apart(|| log.whole(m.state(&date).as_ref())), Model::NavigationPart(m) => apart(|| log.whole(m.state(&date).as_ref())) },
            11 => {
                let Model::Numerical(m) = &mut model else { continue };
                let (name, count, waits, pushes, c) = equations[which];
                if let Err(why) = m.integrate_too(More { name, count, waits, pushes, c, log: &log }) { log.failed(&why); }
            }
            12 => { let Model::Numerical(m) = &mut model else { continue }; act(m, &forces[which], &growing.frames, &laws[1]); }
            13 => { let Model::Numerical(m) = &mut model else { continue }; m.set_attraction(mu); }
            4 => match with_model!(&mut model, m => apart(|| m.position(&date, frame))) { Ok(p) => log.all(p.0), Err(why) => log.failed(&why) },
            5 => match *with_model!(&mut model, m => boxed(|| m.place(&date, frame))) { Ok(ref s) => { log.date(&s.at); for v in [s.place.position, s.place.velocity, s.place.acceleration] { log.all(v.0); } } Err(ref why) => log.failed(why) },
            6 => if let Err(why) = with_model!(&mut model, m => m.provide(provided[which].clone())) { log.failed(&why) },
            7 => { let name = if which == 3 { "" } else { NAMES[which] }; with_model!(&mut model, m => m.withdraw(name)); }
            8 => with_model!(&mut model, m => m.set_law(laws[which].clone())),
            9 => {
                let done = states[which].clone().ok_or_else(no_state).and_then(|state| with_model!(&mut model, m => apart(|| m.reset(&state))));
                if let Err(why) = done { log.failed(&why); }
            }
            _ => {
                let part = match &model {
                    Model::Kepler(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::KeplerPart),
                    Model::Stored(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::StoredPart),
                    Model::Hechler(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::HechlerPart),
                    Model::Lyddane(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::LyddanePart),
                    Model::Tle(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::TlePart),
                    Model::Intelsat(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::IntelsatPart),
                    Model::Navigation(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::NavigationPart),
                    Model::Numerical(m) => apart(|| m.ephemeris().map(Box::new)).map(Model::NumericalPart),
                    _ => continue,
                };
                match part {
                    Ok(part) => {
                        if let Model::KeplerPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::StoredPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::HechlerPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::NavigationPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::IntelsatPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::TlePart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::LyddanePart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::NumericalPart(m) = &part { m.ends().iter().for_each(|at| log.date(at)); }
                        model = part;
                    }
                    Err(why) => log.failed(&why),
                }
            }
        }
        log.mark(f64::from(u8::from(with_model!(&model, m => m.frame()) == frame)));
        log.all([with_model!(&model, m => m.start()).since_epoch(log.from)]);
        log.mark(with_model!(&model, m => m.provided().len()) as f64);
    }
    log.rows.take()
}

/// Follows a case and writes what was seen as far as there is room. Gives how many numbers there are.
/// # Safety
/// The arrays of the case must have as many items as it says, `out` room for `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_propagator(tree: &Growing, ephemeris: &'static Ephemeris, kind: i32, case: &Case, room: usize, out: *mut f64) -> usize {
    unsafe fn run<T: Row + Term>(growing: &Growing, ephemeris: &'static Ephemeris, case: &Case, room: usize, out: *mut f64) -> usize {
        forget();
        let seen = follow(&field_tree::<T>(growing), growing, ephemeris, case);
        let out = unsafe { slice::from_raw_parts_mut(out, room * T::SIZE) };
        for (number, out) in seen.iter().zip(out.chunks_exact_mut(T::SIZE)) { number.write(out); }
        seen.len()
    }
    // Orekit's averaged propagator for numbers without derivatives rounds some functions in another way than the one for doubles
    if kind == 0 && case.model == 10 { return unsafe { run::<Plain>(tree, ephemeris, case, room, out) }; }
    unsafe { for_kind!(kind, run(tree, ephemeris, case, room, out)) }
}
