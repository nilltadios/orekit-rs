//! Propagators with derivatives, for the Java side. A case is a satellite with what goes along and a list of things to do with it. All that anyone sees of it goes into a row of numbers.
use super::field_frames::epoch;
use super::field_spacecraft::{describe, read, CHOICES, GIVEN, STATE};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::coordinates::FieldPlace;
use crate::frames::{FieldTree, Frame};
use crate::lof::Lof;
use crate::math::scalar::Scalar;
use crate::math::Rotation;
use crate::orbits::field::FieldOrbit;
use crate::propagation::field::{
    AlongFrame, AlongPath, Along, Analytical, Answer, Between, Detector, Error, Event, EventHandler, Events, Every, Extra, FieldAttitude, FieldLaw, FieldPath, FieldState, FixedStepHandler,
    Handlers, Interpolator, Kepler, Measure, Provided, Provider, Recorder, Step, StepHandler, Stored, Whereabouts,
};
use crate::time::{Dated, Epoch, FieldEpoch, Interpolation};
use std::cell::{Cell, RefCell};
use std::slice;
use std::sync::Arc;

const NAMES: [&str; 3] = ["one", "two", "three"];
const AXES: [&str; 16] = ["TNW", "QSW", "LVLH", "LVLH_CCSDS", "VVLH", "VNC", "EQW", "NTW", "ENU", "NED", "TNW_INERTIAL", "QSW_INERTIAL", "LVLH_INERTIAL", "LVLH_CCSDS_INERTIAL", "VVLH_INERTIAL", "VNC_INERTIAL"];

/// The numbers of one case.
#[repr(C)]
pub struct Case {
    /// 0 for two-body motion as it is, 1 with law, attraction and mass, 2 for states that are known, 3 with a law.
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
        let place = state.path.stamped().ok_or(Error::Orbit)?.place;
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
    pub fn whole(&self, state: Result<&FieldState<T>, &Error>) {
        let mut row = vec![0.0; STATE * T::SIZE];
        describe(self.growing, state, self.from, self.in_order, &mut Results(&mut row));
        self.all(row.chunks_exact(T::SIZE).map(T::read));
    }
}

#[derive(Clone)]
enum Law { Frame(AlongFrame), Path(AlongPath) }

impl<T: Row> FieldLaw<T> for Law {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> {
        match self { Self::Frame(law) => law.attitude(tree, path, at, frame), Self::Path(law) => law.attitude(tree, path, at, frame) }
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
            _ if t.value() > self.c.value() => return Err(Error::Told("too late".into())),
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
        if self.last == 0 { return Err(Error::Told("no more".into())); }
        self.log.mark(if step.forward() { 1.0 } else { 2.0 });
        self.log.note(self.code + 1.0, step.previous())?;
        self.log.note(self.code + 2.0, step.current())?;
        if self.middle {
            let (a, b) = (step.previous().at(), step.current().at());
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

/// What to do after one event of a detector, by its number.
pub(super) struct Watcher<'a, T> { pub log: &'a Log<'a, T>, pub plans: Vec<[i32; 5]>, pub amounts: Vec<T>, pub seen: Vec<i32>, pub states: &'a [Option<FieldState<T>>] }

impl<T: Row> Watcher<'_, T> {
    /// Another state in place of the one at an event.
    fn other(&self, state: &FieldState<T>, what: i32, which: i32, amount: T) -> Result<FieldState<T>, Error> {
        let new = state.clone();
        Ok(match what {
            3 => FieldState { mass: state.mass - amount, ..new },
            4 => {
                let (FieldPath::Orbit(orbit, frame), Some(place)) = (&state.path, state.path.stamped()) else { return Err(Error::Path) };
                let FieldPlace { position, velocity, acceleration } = place.place;
                let place = FieldPlace { position, velocity: velocity.scale(T::ONE + amount * 1e-5), acceleration };
                let orbit = FieldOrbit::from_place(orbit.variables, place, orbit.at, orbit.mu).ok_or(Error::Orbit)?;
                FieldState::new(&self.log.growing.tree, FieldPath::Orbit(orbit, *frame), state.attitude, state.mass)?
            }
            5 => new.with(NAMES[which as usize % 3], vec![amount]),
            6 => state.shifted_by(amount)?,
            _ => self.states[which as usize % self.states.len()].clone().ok_or(Error::Orbit)?,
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
        Ok(match what { 0 => Answer::Continue, 1 => Answer::Stop, 2 => Answer::Restart, 8 => return Err(Error::Told("enough".into())), _ => Answer::Reset(self.other(event.state, what, which, self.amounts[event.detector])?) })
    }
    fn finish(&mut self, detector: usize, end: &FieldState<T>) -> Result<(), Error> { self.log.note(130.0 + detector as f64, end)?; Ok(()) }
}

/// A propagator, or the part of one that it has just gone.
#[allow(clippy::large_enum_variant)]
enum Model<'t, 'l, T: Row> { Kepler(Analytical<'t, 'l, T, Kepler<T>>), Stored(Analytical<'t, 'l, T, Stored<T>>), KeplerPart(Analytical<'t, 'l, T, Between<Kepler<T>>>), StoredPart(Analytical<'t, 'l, T, Between<Stored<T>>>) }

macro_rules! with_model { ($model:expr, $m:ident => $then:expr) => { match $model { Model::Kepler($m) => $then, Model::Stored($m) => $then, Model::KeplerPart($m) => $then, Model::StoredPart($m) => $then } }; }

/// So often no detector is asked in one propagation, unless Orekit looks for the same events for ever.
const MOST: usize = 100_000;

fn function<'d, T: Row>(what: i32, c: T, from: Epoch, asked: &'d Cell<usize>) -> impl Fn(&FieldTree<'_, T>, &FieldState<T>) -> Result<T, Error> + 'd {
    move |_, state| {
        asked.set(asked.get() + 1);
        if asked.get() > MOST { return Err(Error::Endless(state.at().date)); }
        let t = state.at().since_epoch(from);
        let place = state.path.stamped().ok_or(Error::Orbit)?.place;
        Ok(match what {
            0 => t - c,
            1 => place.position.0[2],
            2 => place.position.dot(place.velocity),
            3 => (t - c) * (t - c),
            4 => Scalar::sin(t * 6.283185307179586 / c),
            5 if t.value() > c.value() => return Err(Error::Told("too late".into())),
            5 => place.position.0[0],
            _ => state.mass - c,
        })
    }
}

#[allow(clippy::too_many_lines)]
fn follow<T: Row>(tree: &FieldTree<'_, T>, growing: &Growing, case: &Case) -> Vec<T> {
    let some = |n: i32| n as usize;
    let log = Log { rows: RefCell::default(), growing, from: epoch(case.from), in_order: case.model < 2 };
    // the numbers: states, the attraction and the mass, one for each provider, two for each detector, three for each task
    let size = (some(case.states) * GIVEN + 2 + some(case.providers) + 2 * some(case.detectors) + 3 * some(case.tasks)) * T::SIZE;
    let mut x = Numbers(unsafe { slice::from_raw_parts(case.x, size) });
    let (dates, choices) = unsafe { (slice::from_raw_parts(case.dates, some(case.states)), slice::from_raw_parts(case.choices, some(case.states))) };
    let states: Vec<Option<FieldState<T>>> = dates.iter().zip(choices).map(|(d, c)| read(growing, &mut x, d.map(epoch), c)).collect();
    let [mu, mass] = x.some();
    let laws: Vec<Law> = unsafe { slice::from_raw_parts(case.law, some(case.laws)).iter().zip(slice::from_raw_parts(case.offset, some(case.laws))) }.map(|(&[what, axes, frame], &[a, b, c, d])| {
        let frame = growing.frames[some(frame)];
        if what == 0 { Law::Frame(AlongFrame(frame)) } else { Law::Path(AlongPath { axes: Lof::from_name(AXES[some(axes)]).expect("axes"), offset: Rotation::new(a, b, c, d), inertial: frame }) }
    }).collect();
    let provided: Vec<Provided<T>> = unsafe { slice::from_raw_parts(case.provider, some(case.providers)) }.iter().map(|&[what, name, number]| {
        let c: T = x.next();
        if what == 3 {
            return Provided::Change(Arc::new(move |state: FieldState<T>| Ok(FieldState { mass: state.mass + c, ..state })));
        }
        Provided::data(Data { what, name: NAMES[some(name)], number, c, log: &log })
    }).collect();
    let plans = unsafe { slice::from_raw_parts(case.detector, some(case.detectors)) };
    let intervals = unsafe { slice::from_raw_parts(case.interval, some(case.detectors)) };
    let amounts: Vec<[T; 2]> = plans.iter().map(|_| x.some()).collect();
    let failed = |log: &Log<T>| log.mark(-1.0);

    let made = (|| {
        let first = states[0].clone().ok_or(Error::Orbit)?;
        Ok::<_, Error>(match (case.model, first.path) {
            (0, FieldPath::Orbit(orbit, frame)) => Model::Kepler(Analytical::kepler(tree, orbit, frame)?),
            (1, FieldPath::Orbit(orbit, frame)) => Model::Kepler(Analytical::kepler_with(tree, orbit, frame, laws[0].clone(), mu, mass)?),
            (0 | 1, _) => return Err(Error::Path),
            (model, _) => {
                let how = Interpolator::new(Interpolation { points: some(case.points), threshold: case.threshold }, growing.frames[some(case.frame)]);
                // the last state is for events
                let known: Vec<_> = states[..states.len() - 1].iter().cloned().collect::<Option<_>>().ok_or(Error::Orbit)?;
                Model::Stored(if model == 2 { Analytical::stored(tree, known, how)? } else { Analytical::stored_with(tree, known, how, laws[0].clone())? })
            }
        })
    })();
    let Ok(mut model) = made else { failed(&log); return log.rows.take() };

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
                let mut steps = Handlers(Vec::new());
                if handlers & 1 != 0 { steps.0.push(Box::new(seer(10.0, false, 0))); }
                if handlers & 2 != 0 { steps.0.push(Box::new(Every::new(seconds, seer(20.0, false, 0)))); }
                if handlers & 4 != 0 { steps.0.push(Box::new(seer(30.0, true, 0))); }
                if handlers & 8 != 0 { steps.0.push(Box::new(seer(40.0, false, 3))); }
                if handlers & 16 != 0 { steps.0.push(Box::new(&mut recorder)); }
                let asked = Cell::new(0);
                let used: Vec<usize> = (0..plans.len()).filter(|d| watched >> d & 1 != 0).collect();
                let detectors: Vec<Detector<T>> = used.iter().map(|&d| Detector { measure: Measure::Of(Box::new(function(plans[d][0], amounts[d][0], log.from, &asked))), interval: intervals[d].into(), threshold: amounts[d][1], max_calls: plans[d][1] as u32 }).collect();
                let mut watcher = Watcher { log: &log, plans: used.iter().map(|&d| plans[d]).collect(), amounts: used.iter().map(|&d| amounts[d][0]).collect(), seen: vec![0; used.len()], states: &states };
                let along = Along { steps: if handlers == 0 { None } else { Some(&mut steps) }, events: if used.is_empty() { None } else { Some(Events { detectors: &detectors, handler: &mut watcher }) } };
                let end = with_model!(&mut model, m => if what == 0 { m.go(&date, along) } else { m.run(start, &date, along) });
                drop(steps);
                for state in &recorder.states { let _ = log.note(60.0, state); }
                log.whole(end.as_ref());
                // the propagator may be left halfway
                if let Err(Error::Endless(_)) = end { log.mark(-7.0); return log.rows.take(); }
            }
            2 => log.whole(with_model!(&model, m => m.initial()).as_ref()),
            3 => log.whole(with_model!(&model, m => m.state(&date)).as_ref()),
            4 => match with_model!(&mut model, m => m.position(&date, frame)) { Ok(p) => log.all(p.0), Err(_) => failed(&log) },
            5 => match with_model!(&mut model, m => m.place(&date, frame)) { Ok(s) => { log.date(&s.at); for v in [s.place.position, s.place.velocity, s.place.acceleration] { log.all(v.0); } } Err(_) => failed(&log) },
            6 => if with_model!(&mut model, m => m.provide(provided[which].clone())).is_err() { failed(&log) },
            7 => { let name = if which == 3 { "" } else { NAMES[which] }; with_model!(&mut model, m => m.withdraw(name)); }
            8 => with_model!(&mut model, m => m.set_law(laws[which].clone())),
            9 => {
                let done = states[which].clone().ok_or(Error::Orbit).and_then(|state| with_model!(&mut model, m => m.reset(&state)));
                if done.is_err() { failed(&log); }
            }
            _ => {
                let part = match &model {
                    Model::Kepler(m) => m.ephemeris().map(Model::KeplerPart),
                    Model::Stored(m) => m.ephemeris().map(Model::StoredPart),
                    _ => continue,
                };
                match part {
                    Ok(part) => {
                        if let Model::KeplerPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        if let Model::StoredPart(m) = &part { m.span().iter().for_each(|at| log.date(at)); }
                        model = part;
                    }
                    Err(_) => failed(&log),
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
pub unsafe extern "C" fn orekit_rs_field_propagator(tree: &Growing, kind: i32, case: &Case, room: usize, out: *mut f64) -> usize {
    unsafe fn run<T: Row>(growing: &Growing, case: &Case, room: usize, out: *mut f64) -> usize {
        let seen = follow(&field_tree::<T>(growing), growing, case);
        let out = unsafe { slice::from_raw_parts_mut(out, room * T::SIZE) };
        for (number, out) in seen.iter().zip(out.chunks_exact_mut(T::SIZE)) { number.write(out); }
        seen.len()
    }
    unsafe { for_kind!(kind, run(tree, case, room, out)) }
}
