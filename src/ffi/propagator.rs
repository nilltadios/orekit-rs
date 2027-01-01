//! Any propagator behind the interface of `propagator`, driven by a list of orders like those that Java gives to Orekit's. What comes out is one list of numbers, in the order in which
//! it happened: states, calls of handlers, and errors as -1 where Orekit throws.
use crate::errors::{Error, Orekit, Own};
use super::errors::{forget, note};
use super::events::{Reader, Watcher};
use super::guidance::{law, Reading};
use super::tree::Growing;
use super::maneuvers::{collect, Maneuver};
use super::dsst as mean;
use super::analytical::almanac;
use super::free::{read, FreeOf};
use super::{forces, stored, Context, Job, Settings, Shared};
use crate::analytical::flight::Theory;
use crate::analytical::{intelsat, Zonal};
use crate::attitude::{Attitude, Law, Motion};
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::events::{intervals::shortest_gap, Effect, Fleet, Scene};
use crate::frames::Frame;
use crate::gnss::{glonass as glonass_forces, Broadcast, StateMessage};
use crate::math::{Rotation, Vector3};
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Orbit};
use crate::propagation::{Action, Adaptive, Even, Forces, Maneuvers, Scheme, Steps, Variables};
use crate::propagator::*;
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::cell::RefCell;
use std::rc::Rc;
use super::slice;
use std::sync::atomic::{AtomicI64, Ordering};
use std::sync::{Arc, Mutex};

/// What happened. Handlers write to it too. What is computed for each state and has a lower number than the second one says nothing when it begins.
#[derive(Clone, Default)]
pub(super) struct Log(Arc<Mutex<Vec<i64>>>, Arc<AtomicI64>);

impl Log {
    pub fn put(&self, all: impl IntoIterator<Item = i64>) { self.0.lock().unwrap().extend(all); }
    pub fn mark(&self, what: i64) { self.put([what]); }
    /// Writes -1, and notes why.
    pub fn failed(&self, why: impl Into<Error>) { note(self.0.lock().unwrap().len(), why); self.mark(-1); }
    /// Writes 1 for what is done, otherwise that it failed.
    fn done<T>(&self, result: Result<T, Error>) { match result { Ok(_) => self.mark(1), Err(why) => self.failed(why) } }
    pub fn numbers(&self, all: &[f64]) { self.put(all.iter().map(|x| x.to_bits() as i64)); }
    pub fn vectors(&self, all: &[Vector3]) { for v in all { self.numbers(&[v.x, v.y, v.z]); } }
    pub fn date(&self, date: Epoch) { self.put([date.0.seconds, date.0.attos]); }
    fn named(&self, all: &Numbers) {
        // Orekit keeps some of them in a table without an order of its own
        let mut all: Vec<_> = all.iter().collect();
        all.sort_by_key(|n| n.0);
        self.mark(all.len() as i64);
        for (name, values) in all {
            self.put(name.encode_utf16().map(i64::from));
            self.numbers(values);
        }
    }
    /// What a harvester reads in a state.
    fn matrices(&self, harvester: &dyn Harvester, state: &State) {
        match harvester.matrix(state) { Ok(Some(m)) => { self.mark(1); self.numbers(m.as_flattened()); } Ok(None) => self.mark(0), Err(why) => self.failed(why) }
        match harvester.columns(state) { Ok(Some(c)) => { self.mark(c.len() as i64); self.numbers(c.as_flattened()); } Ok(None) => self.mark(0), Err(why) => self.failed(why) }
    }
    fn names<'a>(&self, p: &(dyn Propagator<'a> + 'a)) { for name in p.provided().iter().map(Provided::name).chain(p.integrated().into_iter().map(|e| e.0)) { self.put(name.encode_utf16().map(i64::from)); } }
    pub(super) fn state(&self, s: &State) {
        self.path(s);
        match s.motion() { Ok(m) => self.vectors(&[m.position, m.velocity, m.acceleration]), Err(_) => self.numbers(&[f64::NAN; 9]) }
        self.numbers(&s.attitude.to_array());
        self.numbers(&[s.mass, s.mass_rate]);
        self.named(&s.data);
        self.named(&s.rates);
    }
    /// The same for a handler, which in Orekit fails where the position cannot be found, after the elements.
    fn seen(&self, s: &State) -> Result<(), Error> {
        // Orekit ends here for a mean angle without an eccentric one, as for an eccentricity that is not a number
        let angle = match s.orbit() {
            Some(o) if o.variables == Variables::Circular(Anomaly::Mean) => Circular::new(o.values, Anomaly::Mean).angle(Anomaly::Eccentric),
            Some(o) if o.variables == Variables::Equinoctial(Anomaly::Mean) => Equinoctial::new(o.values, Anomaly::Mean).angle(Anomaly::Eccentric),
            _ => 0.0,
        };
        if angle.is_nan() { return Err(nowhere(s.date)); }
        if let Err(why) = s.motion() {
            self.path(s);
            return Err(why);
        }
        self.state(s);
        Ok(())
    }
    fn path(&self, s: &State) {
        self.date(s.date);
        match &s.path {
            Path::Orbit(o) => {
                self.mark(match o.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 });
                self.mark(o.variables.angle().map_or(-1, |k| k as i64));
                self.numbers(&[&o.values[..], &o.rates, &[o.mu]].concat());
            }
            Path::Free(_) => self.mark(-1),
        }
    }
    /// Writes a state, and gives it back if all of it can be found: Orekit says only here that it cannot find the acceleration of an orbit, or the place on it.
    pub fn result(&self, result: Result<State, Error>) -> Option<State> {
        let state = result.and_then(|s| { s.motion()?; Ok(s) });
        match &state { Ok(s) => { self.mark(1); self.state(s); } Err(why) => self.failed(why.clone()) }
        state.ok()
    }
}

/// A handler that writes down all that it sees, and gives up at its `fails`th step.
struct Witness { log: Log, name: i64, parts: Vec<f64>, fails: i64 }

impl Witness {
    fn sees(&mut self) -> Result<(), Error> {
        self.fails -= 1;
        if self.fails == 0 { Err(Error::told("enough")) } else { Ok(()) }
    }
}

impl StepHandler for Witness {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.log.mark(2000 + self.name); self.log.seen(start)?; self.log.date(target); Ok(()) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        self.log.mark(3000 + self.name);
        self.log.put([step.forward(), step.interpolated()[0], step.interpolated()[1]].map(i64::from));
        let (from, to) = (step.previous()?, step.current()?);
        for s in [from, to] { self.log.seen(s)?; }
        for part in &self.parts { self.log.seen(&step.at(from.date.shifted(part * to.date.since(from.date)))?)?; }
        self.sees()
    }
    fn finish(&mut self, end: &State) -> Result<(), Error> { self.log.mark(4000 + self.name); self.log.seen(end) }
}

impl FixedStepHandler for Witness {
    fn begin(&mut self, start: &State, target: Epoch, seconds: f64) -> Result<(), Error> { self.log.numbers(&[seconds]); StepHandler::begin(self, start, target) }
    fn step(&mut self, state: &State) -> Result<(), Error> { self.log.mark(3000 + self.name); self.log.seen(state)?; self.sees() }
    fn finish(&mut self, end: &State) -> Result<(), Error> { StepHandler::finish(self, end) }
}

/// A handler of events that writes down what it hears and does what it is told for each detector: where that would stop the propagation, an effect lets it go on, which the propagator works out or
/// the handler itself. Without an effect it can also make all detectors look again for once.
struct Listener { log: Log, plans: Vec<(crate::events::Response, Option<Effect>, bool)>, looked: Vec<usize> }

impl EventHandler for Listener {
    fn begin(&mut self, k: usize, start: &State, target: Epoch) -> Result<(), Error> { self.log.mark(5000 + k as i64); self.log.seen(start)?; self.log.date(target); Ok(()) }
    fn occurred(&mut self, event: &Event) -> Result<Answer, Error> {
        let (k, s) = (event.detector, event.state);
        self.log.mark(6000 + k as i64);
        self.log.put([event.increasing, event.forward].map(i64::from));
        self.log.seen(s)?;
        let (response, effect, own) = self.plans[k];
        if response.to(event.increasing) != Action::Stop { return Ok(Answer::Continue); }
        Ok(match (effect, &s.path) {
            (None, _) if own => if self.looked.contains(&k) { Answer::Continue } else { self.looked.push(k); Answer::LookAgain },
            (None, _) => Answer::Stop,
            (Some(Effect::Add { position, velocity, mass }), Path::Orbit(o)) if own => {
                let orbit = Orbit::from_motion(Variables::Cartesian, o.position + position, o.velocity + velocity, Vector3::ZERO, o.mu).ok().ok_or(Orekit::UndefinedOrbit)?;
                let mut new = State { path: Path::Orbit(orbit), mass: s.mass + mass, ..s.clone() };
                for (name, values) in s.data.iter() { new.data.put(name.clone(), values.iter().map(|x| x + 1.0).collect::<Vec<_>>()); }
                Answer::Reset(new)
            }
            (Some(effect), _) => Answer::Change(effect),
        })
    }
    fn finish(&mut self, k: usize, end: &State) -> Result<(), Error> { self.log.mark(7000 + k as i64); self.log.seen(end) }
}

/// Something computed for each state: numbers of several kinds, some of which wait for others or fail from a date on.
struct Extra { log: Log, k: i64, what: i64, name: String, need: String, x: f64, from: Epoch }

/// What a state says in Orekit if it is asked for numbers that it does not have.
fn lacks(name: &str) -> Error { Error::new(Orekit::UnknownAdditionalData, [name.into()]) }

impl Provider for Extra {
    fn name(&self) -> &str { &self.name }
    fn begin(&self, initial: &State, target: Epoch) -> Result<(), Error> { if self.k < self.log.1.load(Ordering::Relaxed) { return Ok(()); } self.log.mark(8000 + self.k); self.log.seen(initial)?; self.log.date(target); Ok(()) }
    fn waits(&self, s: &State) -> bool { match self.what { 1 => s.data.get(&self.need).is_none(), 4 => s.date <= self.from, _ => false } }
    fn numbers(&self, s: &State) -> Result<Vec<f64>, Error> {
        Ok(match self.what {
            0 => vec![s.position().norm(), s.mass],
            1 => s.data.get(&self.need).ok_or_else(|| lacks(&self.need))?.iter().map(|x| x * 2.0).collect(),
            2 => s.attitude.to_array().to_vec(),
            3 => if s.date > self.from { return Err(Error::told("enough")) } else { vec![self.x] },
            _ => vec![s.velocity().norm()],
        })
    }
}

/// Equations of several kinds for numbers beside the motion: from the state, from the numbers themselves or others, from the rates of others, with something for the motion too, failing from a date on, or with
/// rates of the wrong length.
struct Rated { log: Log, k: i64, what: i64, name: String, need: String, count: usize, x: f64, from: Epoch }

impl Equations for Rated {
    fn name(&self) -> &str { &self.name }
    fn dimension(&self) -> usize { self.count }
    fn begin(&self, initial: &State, target: Epoch) -> Result<(), Error> { self.log.mark(9000 + self.k); self.log.seen(initial)?; self.log.date(target); Ok(()) }
    fn waits(&self, s: &State) -> bool { match self.what { 2 => s.rates.get(&self.need).is_none(), 4 => s.data.get(&self.need).is_none(), 6 => s.date <= self.from, _ => false } }
    fn rates(&self, s: &State) -> Result<Rates, Error> {
        let Self { x, count, .. } = *self;
        let some = |all: &[f64]| (0..count).map(|i| x * all.get(i).copied().unwrap_or(i as f64)).collect::<Vec<_>>();
        let own = |s: &State| s.data.get(&self.name).map(some).ok_or_else(|| lacks(&self.name));
        Ok(match self.what {
            0 => { let m = s.motion()?; some(&[m.position.norm(), s.mass, m.velocity.x, m.acceleration.z, s.mass_rate]).into() }
            1 => own(s)?.into(),
            2 => some(s.rates.get(&self.need).ok_or_else(|| lacks(&self.need))?).into(),
            3 => if s.date > self.from { return Err(Error::told("enough")) } else { own(s)?.into() },
            4 => some(s.data.get(&self.need).ok_or_else(|| lacks(&self.need))?).into(),
            5 | 6 => Rates { own: some(&s.attitude.to_array()), motion: [1e-3, 1e-9, -1e-9, 1e-9, 1e-9, -1e-9, 1e-3].iter().take(self.k as usize % 8).map(|size| x * size).collect() },
            7 => vec![x; count + 1].into(),
            8 => vec![x; count - 1].into(),
            _ => Rates { own: vec![x; count], motion: vec![0.0; 8] },
        })
    }
}

/// Changes the mass and the velocity of each state.
fn changed(s: State, x: f64) -> Result<State, Error> {
    let path = match s.path {
        Path::Orbit(o) => Path::Orbit(Orbit::from_motion(Variables::Cartesian, o.position, o.velocity + Vector3::new(x, 0.0, 0.0), Vector3::ZERO, o.mu).ok().ok_or(Orekit::UndefinedOrbit)?),
        free => free,
    };
    Ok(State { path, mass: s.mass * 0.9, ..s })
}

/// A recorder that can be looked at while handlers hold it.
#[derive(Clone)]
struct Tape(Rc<RefCell<Recorder>>);

impl StepHandler for Tape {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.0.borrow_mut().begin(start, target) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { self.0.borrow_mut().step(step) }
}

#[derive(Clone)]
enum Change { Every(Vec<f64>, i64), Fixed(f64, i64), Record(bool), Remove(usize), Clear }

/// Handlers that change on the way, after so many of their calls.
#[derive(Default)]
struct Company { log: Log, all: Handlers<'static>, tickets: Vec<Ticket>, tapes: Vec<Tape>, plan: Vec<(i64, Change)>, calls: i64 }

impl Company {
    fn change(&mut self, change: Change) -> Result<(), Error> {
        let name = self.tickets.len() as i64;
        let witness = |parts, fails| Witness { log: self.log.clone(), name, parts, fails };
        let ticket = match change {
            Change::Every(parts, fails) => self.all.add(witness(parts, fails)),
            Change::Fixed(seconds, fails) => self.all.every(seconds, witness(Vec::new(), fails)),
            Change::Record(goes_on) => {
                let tape = Tape(Rc::new(RefCell::new(Recorder { goes_on, ..Recorder::default() })));
                self.tapes.push(tape.clone());
                self.all.add(tape)
            }
            Change::Remove(k) => return self.tickets.get(k).map_or(Ok(()), |&t| self.all.remove(t)),
            Change::Clear => return self.all.clear(),
        }?;
        self.tickets.push(ticket);
        Ok(())
    }
    fn called(&mut self) -> Result<(), Error> {
        let now = self.calls;
        self.calls += 1;
        for (_, change) in self.plan.clone().into_iter().filter(|p| p.0 == now) { self.change(change)?; }
        Ok(())
    }
}

impl StepHandler for Company {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.all.begin(start, target)?; self.called() }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { self.all.step(step)?; self.called() }
    fn finish(&mut self, end: &State) -> Result<(), Error> { self.all.finish(end)?; self.log.mark(self.all.len() as i64); Ok(()) }
}

/// The forces on a satellite that is propagated numerically, and how: these are read before the orders.
pub(super) enum Numerics<'a> { None, Orbits(Numerical<'a>), Mean(mean::Shared<'a>, &'a mean::Settings<'a>, &'a mean::Job), Free(&'a Context, Numerical<'a>, &'a FreeOf<'a>) }

pub(super) struct Numerical<'a> { set: &'a Settings<'a>, job: &'a Job, shared: Shared<'a>, more: Vec<forces::Own<'a>>, maneuvers: Vec<Maneuvers<'a>> }

impl<'a> Numerics<'a> {
    unsafe fn read(ctx: &'a Context, c: &mut Reader) -> Option<Self> {
        Some(match c.int()? {
            0 => Self::None,
            1 => Self::Orbits(unsafe { Numerical::read(ctx, c) }?),
            2 => {
                let (set, job) = unsafe { ((c.int()? as usize as *const mean::Settings).as_ref()?, (c.int()? as usize as *const mean::Job).as_ref()?) };
                if job.has_values() { return None; }
                Self::Mean(unsafe { mean::Shared::new(ctx, set) }, set, job)
            }
            3 => Self::Free(ctx, unsafe { Numerical::read(ctx, c) }?, unsafe { (c.int()? as usize as *const FreeOf).as_ref() }?),
            _ => return None,
        })
    }
}

impl<'a> Numerical<'a> {
    /// The addresses are those of settings, a job and its manoeuvres.
    unsafe fn read(ctx: &'a Context, c: &mut Reader) -> Option<Self> {
        let [set, job, count, maneuvers] = [c.int()? as usize, c.int()? as usize, c.int()? as usize, c.int()? as usize];
        let (set, job) = unsafe { ((set as *const Settings).as_ref()?, (job as *const Job).as_ref()?) };
        let maneuvers = collect(ctx, set, 1, if count == 0 { &[] } else { unsafe { slice::from_raw_parts(maneuvers as *const Maneuver, count) } })?;
        let more = unsafe { forces::read(ctx, set, 1) }.filter(|all| all.iter().all(|o| o.plain().is_some()))?;
        Some(Self { set, job, shared: Shared::new(ctx, set, slice::from_ref(job), &more)?, more, maneuvers })
    }
    pub fn forces(&self) -> Forces<'_> { Forces { more: self.more.first().map(|o| &o.more), ..self.shared.forces(self.job, self.maneuvers.first()) } }
    fn steps(&self) -> Steps<7> { Steps { min: self.set.min_step, max: self.set.max_step, absolute: self.job.absolute, relative: self.job.relative } }
}

/// A method of integration, for which the steps come from elsewhere.
#[derive(Clone, Copy)]
pub(super) enum Method { Even(Even, f64), Adaptive(Adaptive) }

impl Method {
    fn scheme(self, steps: Steps<7>) -> Scheme<7> { match self { Self::Even(method, length) => Scheme::Even(method, length), Self::Adaptive(method) => Scheme::Adaptive(method, steps) } }
}

pub(super) struct Orders<'a> { pub ctx: &'a Context, pub c: Reader<'a>, pub world: World<'a>, pub frames: &'a [Frame], pub ellipsoid: Ellipsoid, pub numerics: &'a Numerics<'a>,
    /// By which method the next propagator integrates, if it is not the usual one.
    method: Option<Method> }

impl<'a> Orders<'a> {
    pub fn size(&mut self) -> Option<usize> { usize::try_from(self.c.int()?).ok() }
    pub fn frame(&mut self) -> Option<Frame> { let k = self.size()?; self.frames.get(k).copied() }
    pub fn law(&mut self) -> Option<Law> { law(&mut self.c, &mut Reading { ellipsoid: self.ellipsoid, framed: None }, 10) }
    fn six(&mut self) -> Option<[f64; 6]> { let mut x = [0.0; 6]; for x in &mut x { *x = self.c.double()?; } Some(x) }
    /// The address of something that the caller keeps.
    pub unsafe fn at<T>(&mut self) -> Option<&'a T> { let address = self.size()?; unsafe { (address as *const T).as_ref() } }

    pub fn orbit(&mut self) -> Option<Orbit> {
        let (set, angle) = (self.c.int()? as i32, self.c.int()? as i32);
        let variables = Variables::from_ids(set, angle)?;
        let mu = self.c.double()?;
        match self.c.int()? {
            0 => Orbit::new(variables, self.six()?, mu).ok(),
            1 => Orbit::with_rates(variables, self.six()?, self.six()?, mu).ok(),
            _ => Orbit::from_motion(variables, self.c.vector()?, self.c.vector()?, self.c.vector()?, mu).ok(),
        }
    }

    fn motion(&mut self) -> Option<Motion> {
        let mut x = [0.0; 10];
        for x in &mut x { *x = self.c.double()?; }
        Some(Motion::from_slice(&x))
    }

    /// A state of its own, or the latest one, with changes. The inner one is missing if there is no latest one, and not a state if a change gives none.
    fn state(&mut self, latest: &Option<State>) -> Option<Option<Result<State, Error>>> {
        let mut fails = false;
        let mut state = if self.c.flag()? {
            let (date, frame) = (self.c.date()?, self.frame()?);
            let path = if self.c.flag()? { Path::Free(crate::attitude::State { position: self.c.vector()?, velocity: self.c.vector()?, acceleration: self.c.vector()? }) } else { Path::Orbit(self.orbit()?) };
            Some(State::new(date, frame, path, self.motion()?, self.c.double()?))
        } else { latest.clone() };
        for _ in 0..self.c.int()? {
            let what = self.c.int()?;
            match what {
                0 | 1 => { let x = self.c.double()?; if let Some(s) = &mut state { if what == 0 { s.mass = x; } else { s.mass_rate = x; } } }
                2 | 3 => {
                    let (name, values) = (self.name()?, self.c.list(Reader::double)?);
                    if let Some(s) = &mut state { if what == 2 { s.data.put(name, values) } else { s.rates.put(name, values) } }
                }
                // another velocity
                _ => {
                    let kick = self.c.vector()?;
                    match state.as_mut().map(|s| &mut s.path) {
                        Some(Path::Orbit(o)) => match o.acceleration().and_then(|a| Orbit::from_motion(o.variables, o.position, o.velocity + kick, a, o.mu)) { Ok(new) => *o = new, Err(_) => fails = true },
                        Some(Path::Free(s)) => s.velocity = s.velocity + kick,
                        None => (),
                    }
                }
            }
        }
        Some(state.map(|s| if fails { Err(Orekit::UndefinedOrbit.into()) } else { Ok(s) }))
    }

    fn scheme(&self, steps: Steps<7>) -> Scheme<7> { self.method.map_or(steps.into(), |m| m.scheme(steps)) }
    pub fn method(&mut self) -> Option<Method> {
        let (method, remembered, length) = (self.c.int()?, self.size()?, self.c.double()?);
        Some(match method {
            0 => Method::Even(Even::Euler, length),
            1 => Method::Even(Even::Midpoint, length),
            2 => Method::Even(Even::ClassicalRungeKutta, length),
            3 => Method::Even(Even::Gill, length),
            4 => Method::Even(Even::ThreeEighths, length),
            5 => Method::Even(Even::Luther, length),
            6 => Method::Adaptive(Adaptive::HighamHall54),
            7 => Method::Adaptive(Adaptive::DormandPrince54),
            8 => Method::Adaptive(Adaptive::DormandPrince853),
            9 => Method::Adaptive(Adaptive::GraggBulirschStoer),
            10 => Method::Adaptive(Adaptive::AdamsBashforth(remembered)),
            11 => Method::Adaptive(Adaptive::AdamsMoulton(remembered)),
            _ => return None,
        })
    }

    /// A propagator; the inner one is an error where Orekit refuses it.
    fn propagator(&mut self) -> Option<Result<Box<dyn Propagator<'a> + 'a>, Error>> {
        fn boxed<'a, F: Formula + Clone + 'a>(made: Result<Analytical<'a, F>, Error>) -> Result<Box<dyn Propagator<'a> + 'a>, Error> { made.map(|p| Box::new(p) as _) }
        let kind = self.c.int()?;
        if kind == 14 { self.method = Some(self.method()?); return self.propagator(); }
        let (frame, law, mass, world) = (self.frame()?, self.law()?, self.c.double()?, self.world);
        Some(match kind {
            0..=2 => {
                let (date, orbit) = (self.c.date()?, self.orbit()?);
                let (radius, mu, c, m2) = (self.c.double()?, self.c.double()?, [self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?], self.c.double()?);
                let field = Zonal { radius, mu, c };
                let theory = match kind { 0 => Theory::Kepler(mu), 1 => Theory::BrouwerLyddane(field, m2), _ => Theory::EcksteinHechler(field) };
                boxed(Analytical::new(world, frame, theory, date, &orbit, law, mass))
            }
            3 => boxed(Analytical::tle(world, frame, unsafe { self.at::<Vec<Sgp4>>() }?.first()?.clone(), law, mass)),
            4 => boxed(Analytical::navigation(world, frame, (*unsafe { self.at::<Broadcast>() }?).into(), law, mass)),
            5 => {
                let (ground, date, mu) = (self.frame()?, self.c.date()?, self.c.double()?);
                let mut state = [[0.0; 3]; 3];
                for x in state.as_flattened_mut() { *x = self.c.double()?; }
                let message = StateMessage { prn: 0, channel: 0, date, time: 0.0, state, clock: [0.0; 2], health: 0.0 };
                boxed(Analytical::of(world, frame, Fixed { motion: Sbas { message, mu }, mass, ground }, law))
            }
            6 => {
                let ground = self.frame()?;
                match almanac(self.ctx, &mut self.c)? {
                    Ok(almanac) => boxed(Analytical::of(world, frame, Fixed { motion: Glonass(almanac), mass, ground }, law)),
                    Err(why) => Err(why),
                }
            }
            7 => {
                let (ground, epoch) = (self.frame()?, self.c.date()?);
                let mut x = [0.0; 11];
                for x in &mut x { *x = self.c.double()?; }
                let elements = intelsat::Elements { epoch, mean: [x[0], x[1], x[2]], longitude: [[x[3], x[4]], [x[5], x[6]]], latitude: [[x[7], x[8]], [x[9], x[10]]] };
                boxed(Analytical::of(world, frame, Fixed { motion: elements, mass, ground }, law))
            }
            8 => {
                let Numerics::Orbits(n) = self.numerics else { return None };
                let mut p = Integrated::numerical(world, n.forces(), Variables::from_ids(n.set.variables, n.set.angle)?, self.scheme(n.steps()), law);
                p.stays = mass != 0.0;
                Ok(Box::new(p))
            }
            9 => {
                let Numerics::Mean(shared, set, job) = self.numerics else { return None };
                let [given, wanted] = set.kinds();
                let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
                let mut p = Integrated::mean(world, Averaging::new(shared.forces(job), self.scheme(steps), given, wanted), law);
                p.stays = mass != 0.0;
                Ok(Box::new(p))
            }
            10 => self.bounded()?.map(|b| b as _),
            11 => {
                let reference = if self.c.flag()? { self.bounded()?.map(|b| b as _) } else { self.propagator()? };
                let (count, changes) = (self.size()?, self.size()?);
                let changes = if count == 0 { &[] } else { unsafe { slice::from_raw_parts(changes as *const stored::Change, count) } };
                let effects: Result<Vec<_>, Error> = changes.iter().map(|c| Ok(c.effect()?.on_states())).collect();
                reference.and_then(|reference| boxed(Analytical::adapted(reference, effects?)))
            }
            12 => {
                let Numerics::Free(ctx, n, of) = self.numerics else { return None };
                let mut p = Integrated::free(world, frame, unsafe { read(ctx, n.set, of, n.forces()) }?, self.scheme(n.steps()), law);
                p.stays = mass != 0.0;
                Ok(Box::new(p))
            }
            13 => {
                let (ground, date, time) = (self.frame()?, self.c.date()?, self.c.double()?);
                let mut state = [[0.0; 3]; 3];
                for x in state.as_flattened_mut() { *x = self.c.double()?; }
                let settings = glonass_forces::Settings { step: self.c.double()?, moon: self.c.double()?, sun: self.c.double()? };
                let message = StateMessage { prn: 0, channel: 0, date, time, state, clock: [0.0; 2], health: 0.0 };
                Integrated::glonass(world, frame, ground, message, settings, law, mass).map(|p| Box::new(p) as _)
            }
            _ => return None,
        })
    }

    /// Something stored, several of these, or what a propagator by formula leaves.
    fn bounded(&mut self) -> Option<Result<Box<dyn Bounded<'a> + 'a>, Error>> {
        let world = self.world;
        Some(match self.c.int()? {
            0 => {
                let table = unsafe { self.at::<stored::Handle>() }?.0.clone();
                let law = self.c.flag()?.then_some(Law::Fixed(Rotation::IDENTITY));
                Analytical::stored(world, self.frames[0], table, law).map(|p| Box::new(p) as _)
            }
            1 => {
                let parts: Option<Vec<_>> = (0..self.c.int()?).map(|_| self.bounded()).collect();
                parts?.into_iter().collect::<Result<Vec<_>, _>>().and_then(|parts| Analytical::joined(world, parts)).map(|p| Box::new(p) as _)
            }
            _ => {
                let made = self.propagator()?;
                let (from, to) = (self.c.date()?, self.c.date()?);
                made.and_then(|mut p| { p.run(from, to, Along::default())?; p.ephemeris() })
            }
        })
    }

    fn provided(&mut self, log: &Log, k: i64) -> Option<Provided<'a>> {
        let what = self.c.int()?;
        let [name, need] = [self.name()?, self.name()?];
        let (x, from) = (self.c.double()?, self.c.date()?);
        Some(if what == 5 { Provided::Change(Arc::new(move |s| changed(s, x))) } else { Provided::numbers(Extra { log: log.clone(), k, what, name, need, x, from }) })
    }
    fn equations(&mut self, log: &Log, k: i64) -> Option<Rated> {
        let what = self.c.int()?;
        let [name, need] = [self.name()?, self.name()?];
        Some(Rated { log: log.clone(), k, what, name, need, count: self.size()?, x: self.c.double()?, from: self.c.date()? })
    }
    fn wanted(&mut self) -> Option<Wanted> {
        let name = self.name()?;
        let first = if self.c.flag()? { let mut m = [[0.0; 6]; 6]; for row in &mut m { *row = self.six()?; } Some(m) } else { None };
        let columns = (0..self.c.int()?).map(|_| {
            let name = self.name()?;
            let (kind, k) = (self.c.int()?, i32::try_from(self.c.int()?).ok()?);
            let by = match kind { 0 => By::Force(super::partials::parameter(k)?), 1 => By::Force(super::free::parameter(k)?), _ => By::Model(k as usize) };
            Some(Column { name, by, first: if self.c.flag()? { Some(self.six()?) } else { None } })
        }).collect::<Option<_>>()?;
        Some(Wanted { name, first, columns })
    }
    pub fn name(&mut self) -> Option<String> { String::from_utf16(&self.c.list(|c| u16::try_from(c.int()?).ok())?).ok() }

    fn change(&mut self) -> Option<Change> {
        Some(match self.c.int()? {
            0 => Change::Every(self.c.list(Reader::double)?, self.c.int()?),
            1 => Change::Fixed(self.c.double()?, self.c.int()?),
            2 => Change::Record(self.c.flag()?),
            3 => Change::Remove(self.size()?),
            _ => Change::Clear,
        })
    }

    fn run(&mut self, log: &Log) -> Option<()> {
        if self.c.peek() == Some(-1) { self.c.int(); return self.build(log); }
        self.followed(log).map(|_| ())
    }

    /// The propagator after all that is done to it, unless it cannot be made.
    #[allow(clippy::type_complexity)]
    fn followed(&mut self, log: &Log) -> Option<Option<Box<dyn Propagator<'a> + 'a>>> {
        let made = if self.c.peek() == Some(15) { self.c.int(); self.built(log)? } else { self.propagator()? };
        let mut p = match made { Ok(p) => p, Err(why) => { log.failed(why); return Some(None) } };
        let (mut latest, mut extras) = (None, 0);
        let mut harvesters: Vec<Box<dyn Harvester + 'a>> = Vec::new();
        let mut ways: Vec<Box<dyn Bounded<'a> + 'a>> = Vec::new();
        let mut company = Company { log: log.clone(), ..Company::default() };
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => { let target = self.c.date()?; let r = p.propagate(target); latest = log.result(r).or(latest); }
                1 => { let (start, target) = (self.c.date()?, self.c.date()?); let r = p.run(start, target, Along::default()); latest = log.result(r).or(latest); }
                // where there is none, Orekit gives null or falls over it
                2 => match p.initial() { Ok(s) if s.position().x.is_nan() => log.failed(Error::refused("a position that is not a number")), Ok(s) => latest = log.result(Ok(s)).or(latest), Err(why) if why.is(Orekit::InitialStateNotSpecifiedForOrbitPropagation) || why.is(Own::Unchecked) => log.mark(0), Err(why) => log.failed(why) },
                3 => if let Some(s) = self.state(&latest)? { let done = s.and_then(|s| p.reset(&s)); log.done(done); },
                4 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position(date, frame) { Ok(p) => log.vectors(&[p]), Err(why) => log.failed(why) } }
                5 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position_velocity(date, frame) { Ok((p, v)) => log.vectors(&[p, v]), Err(why) => log.failed(why) } }
                6 => p.set_law(self.law()?),
                // what the last propagation leaves takes the place of the propagator
                7 => {
                    match p.ephemeris() {
                        Ok(bounded) => {
                            for date in bounded.span() { log.date(date); }
                            p = bounded;
                        }
                        Err(why) => log.failed(why),
                    }
                }
                // the same, but the propagator goes on
                17 => match p.ephemeris() {
                    Ok(bounded) => {
                        for date in bounded.span() { log.date(date); }
                        ways.push(bounded);
                    }
                    Err(why) => log.failed(why),
                },
                // all of these one after the other take its place
                18 => match Analytical::joined(self.world, std::mem::take(&mut ways)) { Ok(all) => { log.mark(1); log.1.store(extras, Ordering::Relaxed); p = Box::new(all); } Err(why) => log.failed(why) },
                // something more for each state from now on, or less
                12 => { let new = self.provided(log, extras)?; extras += 1; log.done(p.provide(new)); log.names(&*p); }
                // the same for what is integrated
                14 => { let new = self.equations(log, extras)?; extras += 1; log.done(p.integrate(Arc::new(new))); log.names(&*p); }
                // matrices from now on
                15 => match p.matrices(self.wanted()?) {
                    Ok(h) => {
                        log.mark(1);
                        for name in h.names() { log.put(name.encode_utf16().map(i64::from)); }
                        harvesters.push(h);
                    }
                    Err(why) => log.failed(why),
                },
                // reads all of them in the latest state, perhaps with that as their reference
                16 => {
                    let how = self.c.int()?;
                    let Some(state) = &latest else { continue };
                    for h in &mut harvesters {
                        if how > 1 { log.done(h.renew(state)); }
                        if how > 0 { log.done(h.refer_to(state)); }
                        log.matrices(&**h, state);
                    }
                }
                13 => p.withdraw(&self.name()?),
                // keeps the way for that
                9 => { let target = self.c.date()?; let r = p.go(target, Along { keep: true, ..Along::default() }); latest = log.result(r).or(latest); }
                // with detectors, and perhaps a handler of steps
                11 => {
                    let start = if self.c.flag()? { Some(self.c.date()?) } else { None };
                    let (target, keep, seen) = (self.c.date()?, self.c.flag()?, self.c.flag()?);
                    let own = self.c.list(Reader::flag)?;
                    let watcher = unsafe { self.at::<Watcher>() }?;
                    let orbits = unsafe { watcher.others.orbits() };
                    let (code, scene) = unsafe { watcher.scene(self.world.earth, &None, &orbits) }?;
                    let watches = Reader::new(code, self.ellipsoid).with(self.world.ephemeris).list(|r| Some(crate::events::Watch { detector: r.detector()?, effect: r.effect(scene.ellipsoid)? }))?;
                    let mut listener = Listener { log: log.clone(), plans: watches.iter().zip(own).map(|(w, own)| (w.detector.response, w.effect, own)).collect(), looked: Vec::new() };
                    let detectors: Vec<_> = watches.into_iter().map(|w| w.detector).collect();
                    let mut witness = Witness { log: log.clone(), name: 90, parts: Vec::new(), fails: 0 };
                    let along = Along { steps: if seen { Some(&mut witness) } else { None }, events: Some(Events { scene: &scene, detectors: &detectors, handler: &mut listener }), keep };
                    let r = match start { Some(start) => p.run(start, target, along), None => p.go(target, along) };
                    latest = log.result(r).or(latest);
                }
                // looks at the latest state in another frame, and a little later or earlier
                10 => {
                    let (frame, dt) = (self.frame()?, self.c.double()?);
                    let Some(s) = &latest else { continue };
                    let m = match s.motion_in(self.world.tree, frame) { Ok(m) => m, Err(why) => { log.failed(why); continue } };
                    log.vectors(&[m.position, m.velocity, m.acceleration]);
                    log.numbers(&s.attitude_in(self.world.tree, frame).to_array());
                    // Orekit fails for an orbit whose acceleration cannot be found
                    let later = s.shifted(dt).and_then(|s| if s.position().x.is_nan() { Ok(s) } else { s.motion().map(|_| s) });
                    match later { Ok(s) => { log.mark(1); log.state(&s); } Err(why) => log.failed(why) }
                }
                // the shortest gap of dates, and an interval at the latest state
                19 => {
                    let (forward, gap, interval) = (self.c.flag()?, shortest_gap(&self.c.list(Reader::date)?), self.c.interval(9)?);
                    let Some(s) = &latest else { log.numbers(&[gap]); continue };
                    let scene = Scene { earth: self.world.earth, grids: None, ellipsoid: self.ellipsoid, ephemeris: self.world.ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
                    match interval.at_state(&scene, self.world.tree, s, forward) { Ok(x) => log.numbers(&[gap, x]), Err(why) => log.failed(why) }
                }
                // with handlers, which stay for the next time
                8 => {
                    let start = if self.c.flag()? { Some(self.c.date()?) } else { None };
                    let target = self.c.date()?;
                    for _ in 0..self.c.int()? { let change = self.change()?; if let Err(why) = company.change(change) { log.failed(why); } }
                    company.plan.clear();
                    for _ in 0..self.c.int()? { let call = self.c.int()?; company.plan.push((call, self.change()?)); }
                    company.calls = 0;
                    let along = Along { steps: Some(&mut company), ..Along::default() };
                    let r = match start { Some(start) => p.run(start, target, along), None => p.go(target, along) };
                    latest = log.result(r).or(latest);
                    for tape in &company.tapes {
                        let states = &tape.0.borrow().states;
                        log.mark(states.len() as i64);
                        for s in states { log.state(s); }
                    }
                }
                _ => return None,
            }
        }
        Some(Some(p))
    }
}

/// Calls `run` with something that reads the numbers after the first two, which are the radius and flattening of the Earth. `None` if they make no sense.
/// # Safety
/// Addresses among the numbers must be those of what they stand for.
pub(super) unsafe fn with_orders<T>(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, numbers: &[i64], run: impl FnOnce(&mut Orders) -> Option<T>) -> Option<T> {
    let [radius, flattening, code @ ..] = numbers else { return None };
    let ellipsoid = Ellipsoid { radius: f64::from_bits(*radius as u64), flattening: f64::from_bits(*flattening as u64) };
    let &ground = usize::try_from(ground).ok().and_then(|k| tree.frames.get(k))?;
    let world = World { tree: &tree.tree, ground, earth: &ctx.earth, ephemeris };
    let mut c = Reader::new(code, ellipsoid).with(ephemeris);
    let numerics = unsafe { Numerics::read(ctx, &mut c) }?;
    run(&mut Orders { ctx, c, world, frames: &tree.frames, ellipsoid, numerics: &numerics, method: None })
}

/// Makes a propagator and does with it what `orders` say; the first of the numbers are the radius and flattening of the Earth. Writes what happened to `out`, as far as there is `room`, and returns how
/// much that is; -1 if the orders make no sense.
/// # Safety
/// `orders` must point to `len` numbers and `out` to `room`; addresses among the orders must be those of what they stand for.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagator(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, orders: *const i64, len: usize, out: *mut i64, room: usize) -> i64 {
    forget();
    let log = Log::default();
    if unsafe { with_orders(ctx, tree, ephemeris, ground, slice::from_raw_parts(orders, len), |orders| orders.run(&log)) }.is_none() { return -1; }
    let log = log.0.lock().unwrap();
    let n = log.len().min(room);
    unsafe { std::ptr::copy_nonoverlapping(log.as_ptr(), out, n); }
    log.len() as i64
}

/// Looks at several satellites at once.
struct Onlooker { log: Log, parts: Vec<f64> }

impl GroupHandler for Onlooker {
    fn begin(&mut self, starts: &[State], target: Epoch) -> Result<(), Error> { self.log.mark(2000); for s in starts { self.log.seen(s)?; } self.log.date(target); Ok(()) }
    fn step(&mut self, steps: &[&dyn Step]) -> Result<(), Error> {
        self.log.mark(3000);
        for step in steps {
            self.log.put([step.forward(), step.interpolated()[0], step.interpolated()[1]].map(i64::from));
            let (from, to) = (step.previous()?, step.current()?);
            for s in [from, to] { self.log.seen(s)?; }
            // a propagation that is over is only asked for its end
            if from.date == to.date { continue; }
            for part in &self.parts { self.log.seen(&step.at(from.date.shifted(part * to.date.since(from.date)))?)?; }
        }
        Ok(())
    }
    fn finish(&mut self, ends: &[State]) -> Result<(), Error> { self.log.mark(4000); for s in ends { self.log.seen(s)?; } Ok(()) }
}

impl FixedGroupHandler for Onlooker {
    fn begin(&mut self, starts: &[State], target: Epoch, seconds: f64) -> Result<(), Error> { self.log.numbers(&[seconds]); GroupHandler::begin(self, starts, target) }
    fn step(&mut self, states: &[State]) -> Result<(), Error> { self.log.mark(3000); for s in states { self.log.seen(s)?; } Ok(()) }
    fn finish(&mut self, ends: &[State]) -> Result<(), Error> { GroupHandler::finish(self, ends) }
}

/// An event ends the propagation.
struct Stops;
impl EventHandler for Stops { fn occurred(&mut self, _: &Event) -> Result<Answer, Error> { Ok(Answer::Stop) } }

/// Makes `n` propagators, each from orders as for [`orekit_rs_propagator`], and propagates them side by side from one date to another. `every` is the distance of the states that are looked at (s), or 0 for
/// whole steps, inside of which `parts` are looked at. Those with another number than the start among `stops` end there. Writes and returns the same; -2 if one of them cannot be made.
/// # Safety
/// The arrays must have as many items as said, and `out` room for `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagators_together(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, n: usize, orders: *const *const i64, lengths: *const usize, dates: &[Epoch; 2], stops: *const Epoch,
    every: f64, count: usize, parts: *const f64, out: *mut i64, room: usize) -> i64 {
    let (orders, lengths, stops, parts) = unsafe { (slice::from_raw_parts(orders, n), slice::from_raw_parts(lengths, n), slice::from_raw_parts(stops, n), slice::from_raw_parts(parts, count)) };
    let Some(&ground) = usize::try_from(ground).ok().and_then(|k| tree.frames.get(k)) else { return -1 };
    let world = World { tree: &tree.tree, ground, earth: &ctx.earth, ephemeris };
    let mut readers = Vec::new();
    let mut ellipsoid = Ellipsoid::WGS84;
    for (&code, &len) in orders.iter().zip(lengths) {
        let [radius, flattening, code @ ..] = (unsafe { slice::from_raw_parts(code, len) }) else { return -1 };
        ellipsoid = Ellipsoid { radius: f64::from_bits(*radius as u64), flattening: f64::from_bits(*flattening as u64) };
        let mut c = Reader::new(code, ellipsoid).with(ephemeris);
        let Some(numerics) = (unsafe { Numerics::read(ctx, &mut c) }) else { return -1 };
        readers.push((c, numerics));
    }
    let mut all = Vec::new();
    for (c, numerics) in &mut readers {
        let c = std::mem::replace(c, Reader::new(&[], ellipsoid));
        match (Orders { ctx, c, world, frames: &tree.frames, ellipsoid, numerics, method: None }).followed(&Log::default()) { None => return -1, Some(None) => return -2, Some(Some(p)) => all.push(p) }
    }
    let scene = Scene { earth: world.earth, grids: None, ellipsoid, ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
    let detectors: Vec<[crate::events::Detector; 1]> = stops.iter().map(|&date| [crate::events::Detector::new(crate::events::Measure::Date(date))]).collect();
    let mut handlers: Vec<Stops> = stops.iter().map(|_| Stops).collect();
    let members = all.iter_mut().zip(&detectors).zip(&mut handlers).zip(stops).map(|(((p, detectors), handler), stop)|
        Member { events: if *stop == dates[0] { None } else { Some((&scene, detectors, handler)) }, ..Member::of(&mut **p) }).collect();
    forget();
    let log = Log::default();
    let watcher = Onlooker { log: log.clone(), parts: parts.to_vec() };
    let ends = if every == 0.0 { propagate_together(members, dates[0], dates[1], &mut { watcher }) } else { propagate_together(members, dates[0], dates[1], &mut EveryTogether::new(every, watcher)) };
    match ends { Ok(ends) => { log.mark(1); for s in &ends { log.state(s); } } Err(why) => log.failed(why) }
    let log = log.0.lock().unwrap();
    let n = log.len().min(room);
    unsafe { std::ptr::copy_nonoverlapping(log.as_ptr(), out, n); }
    log.len() as i64
}
