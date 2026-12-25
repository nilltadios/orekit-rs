//! Any propagator behind the interface of `propagator`, driven by a list of orders like those that Java gives to Orekit's. What comes out is one list of numbers, in the order in which
//! it happened: states, calls of handlers, and errors as -1 where Orekit throws.
use super::events::Reader;
use super::guidance::law;
use super::tree::Growing;
use super::Context;
use crate::analytical::flight::Theory;
use crate::analytical::{glonass, intelsat, Zonal};
use crate::attitude::{Law, Motion};
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::frames::Frame;
use crate::gnss::{Broadcast, StateMessage};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::propagator::*;
use crate::time::{Date, Epoch};
use crate::tle::Sgp4;
use std::cell::RefCell;
use std::rc::Rc;
use std::slice;

/// What happened. Handlers write to it too.
#[derive(Clone, Default)]
struct Log(Rc<RefCell<Vec<i64>>>);

impl Log {
    fn put(&self, all: impl IntoIterator<Item = i64>) { self.0.borrow_mut().extend(all); }
    fn mark(&self, what: i64) { self.put([what]); }
    fn numbers(&self, all: &[f64]) { self.put(all.iter().map(|x| x.to_bits() as i64)); }
    fn vectors(&self, all: &[Vector3]) { for v in all { self.numbers(&[v.x, v.y, v.z]); } }
    fn date(&self, date: Epoch) { self.put([date.0.seconds, date.0.attos]); }
    fn named(&self, all: &Numbers) {
        // Orekit keeps some of them in a table without an order of its own
        let mut all: Vec<_> = all.iter().collect();
        all.sort_by_key(|n| n.0);
        self.mark(all.len() as i64);
        for (name, values) in all {
            self.put(name.bytes().map(i64::from));
            self.numbers(values);
        }
    }
    fn state(&self, s: &State) {
        self.date(s.date);
        match &s.path {
            Path::Orbit(o) => {
                self.mark(match o.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 });
                self.mark(o.variables.angle().map_or(-1, |k| k as i64));
                self.numbers(&[&o.values[..], &o.rates, &[o.mu]].concat());
            }
            Path::Free(_) => self.mark(-1),
        }
        match s.motion() { Some(m) => self.vectors(&[m.position, m.velocity, m.acceleration]), None => self.numbers(&[f64::NAN; 9]) }
        self.numbers(&s.attitude.to_array());
        self.numbers(&[s.mass, s.mass_rate]);
        self.named(&s.data);
        self.named(&s.rates);
    }
    fn result(&self, result: &Result<State, Error>) { match result { Ok(s) => { self.mark(1); self.state(s); } Err(_) => self.mark(-1) } }
}

/// A handler that writes down all that it sees, and gives up at its `fails`th step.
struct Witness { log: Log, name: i64, parts: Vec<f64>, fails: i64 }

impl Witness {
    fn sees(&mut self) -> Result<(), Error> {
        self.fails -= 1;
        if self.fails == 0 { Err(Error::Handler("enough".into())) } else { Ok(()) }
    }
}

impl StepHandler for Witness {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.log.mark(2000 + self.name); self.log.state(start); self.log.date(target); Ok(()) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        self.log.mark(3000 + self.name);
        self.log.put([step.forward(), step.interpolated()[0], step.interpolated()[1]].map(i64::from));
        let (from, to) = (step.previous()?, step.current()?);
        for s in [from, to] { self.log.state(s); }
        for part in &self.parts { self.log.state(&step.at(from.date.shifted(part * to.date.since(from.date)))?); }
        self.sees()
    }
    fn finish(&mut self, end: &State) -> Result<(), Error> { self.log.mark(4000 + self.name); self.log.state(end); Ok(()) }
}

impl FixedStepHandler for Witness {
    fn begin(&mut self, start: &State, target: Epoch, seconds: f64) -> Result<(), Error> { self.log.numbers(&[seconds]); StepHandler::begin(self, start, target) }
    fn step(&mut self, state: &State) -> Result<(), Error> { self.log.mark(3000 + self.name); self.log.state(state); self.sees() }
    fn finish(&mut self, end: &State) -> Result<(), Error> { StepHandler::finish(self, end) }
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

struct Orders<'a> { c: Reader<'a>, world: World<'a>, frames: &'a [Frame], ellipsoid: Ellipsoid }

impl<'a> Orders<'a> {
    fn size(&mut self) -> Option<usize> { usize::try_from(self.c.int()?).ok() }
    fn frame(&mut self) -> Option<Frame> { let k = self.size()?; self.frames.get(k).copied() }
    fn law(&mut self) -> Option<Law> { law(&mut self.c, self.ellipsoid, 10) }
    fn six(&mut self) -> Option<[f64; 6]> { let mut x = [0.0; 6]; for x in &mut x { *x = self.c.double()?; } Some(x) }
    /// The address of something that the caller keeps.
    unsafe fn at<T>(&mut self) -> Option<&'a T> { let address = self.size()?; unsafe { (address as *const T).as_ref() } }

    fn orbit(&mut self) -> Option<Orbit> {
        let (set, angle) = (self.c.int()? as i32, self.c.int()? as i32);
        let variables = Variables::from_ids(set, angle)?;
        let mu = self.c.double()?;
        match self.c.int()? {
            0 => Orbit::new(variables, self.six()?, mu),
            1 => Orbit::with_rates(variables, self.six()?, self.six()?, mu),
            _ => Orbit::from_motion(variables, self.c.vector()?, self.c.vector()?, self.c.vector()?, mu),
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
            let path = Path::Orbit(self.orbit()?);
            Some(State::new(date, frame, path, self.motion()?, self.c.double()?))
        } else { latest.clone() };
        for _ in 0..self.c.int()? {
            let what = self.c.int()?;
            match what {
                0 | 1 => { let x = self.c.double()?; if let Some(s) = &mut state { if what == 0 { s.mass = x; } else { s.mass_rate = x; } } }
                2 | 3 => {
                    let name = self.c.list(|c| u8::try_from(c.int()?).ok())?;
                    let (name, values) = (String::from_utf8(name).ok()?, self.c.list(Reader::double)?);
                    if let Some(s) = &mut state { if what == 2 { s.data.put(name, values) } else { s.rates.put(name, values) } }
                }
                // another velocity
                _ => {
                    let kick = self.c.vector()?;
                    if let Some(s) = &mut state && let Path::Orbit(o) = &s.path {
                        match o.acceleration().and_then(|a| Orbit::from_motion(o.variables, o.position, o.velocity + kick, a, o.mu)) { Some(new) => s.path = Path::Orbit(new), None => fails = true }
                    }
                }
            }
        }
        Some(state.map(|s| if fails { Err(Error::Path) } else { Ok(s) }))
    }

    /// A propagator; the inner one is an error where Orekit refuses it.
    fn propagator(&mut self) -> Option<Result<Box<dyn Propagator<'a> + 'a>, Error>> {
        fn boxed<'a, F: Formula + Clone + 'a>(made: Result<Analytical<'a, F>, Error>) -> Result<Box<dyn Propagator<'a> + 'a>, Error> { made.map(|p| Box::new(p) as _) }
        let (kind, frame, law, mass, world) = (self.c.int()?, self.frame()?, self.law()?, self.c.double()?, self.world);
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
                let (date, mu) = (self.c.date()?, self.c.double()?);
                let mut state = [[0.0; 3]; 3];
                for x in state.as_flattened_mut() { *x = self.c.double()?; }
                let message = StateMessage { prn: 0, channel: 0, date, time: 0.0, state, clock: [0.0; 2], health: 0.0 };
                boxed(Analytical::of(world, frame, Fixed { motion: Sbas { message, mu }, mass }, law))
            }
            6 => {
                let day = Date::new(self.c.int()? as i32, self.c.int()? as i32, self.c.int()? as i32)?;
                let almanac = glonass::Almanac::new(day, self.c.double()?, self.six()?, &world.earth.utc)?;
                boxed(Analytical::of(world, frame, Fixed { motion: Glonass(almanac), mass }, law))
            }
            7 => {
                let epoch = self.c.date()?;
                let mut x = [0.0; 11];
                for x in &mut x { *x = self.c.double()?; }
                let elements = intelsat::Elements { epoch, mean: [x[0], x[1], x[2]], longitude: [[x[3], x[4]], [x[5], x[6]]], latitude: [[x[7], x[8]], [x[9], x[10]]] };
                boxed(Analytical::of(world, frame, Fixed { motion: elements, mass }, law))
            }
            _ => return None,
        })
    }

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
        let mut p = match self.propagator()? { Ok(p) => p, Err(_) => { log.mark(-1); return Some(()) } };
        let mut latest = None;
        let mut company = Company { log: log.clone(), ..Company::default() };
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => { let target = self.c.date()?; let r = p.propagate(target); log.result(&r); latest = r.ok().or(latest); }
                1 => { let (start, target) = (self.c.date()?, self.c.date()?); let r = p.run(start, target, Along::default()); log.result(&r); latest = r.ok().or(latest); }
                2 => match p.initial() { Some(s) if s.position().x.is_nan() => log.mark(-1), Some(s) => { log.mark(1); log.state(&s); latest = Some(s); } None => log.mark(0) },
                3 => if let Some(s) = self.state(&latest)? { let done = s.and_then(|s| p.reset(&s)); log.mark(if done.is_ok() { 1 } else { -1 }); },
                4 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position(date, frame) { Ok(p) => log.vectors(&[p]), Err(_) => log.mark(-1) } }
                5 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position_velocity(date, frame) { Ok((p, v)) => log.vectors(&[p, v]), Err(_) => log.mark(-1) } }
                6 => p.set_law(self.law()?),
                // what the last propagation leaves takes the place of the propagator
                7 => {
                    let bounded = p.ephemeris()?;
                    for date in bounded.span() { log.date(date); }
                    p = bounded;
                }
                // with handlers, which stay for the next time
                8 => {
                    let start = if self.c.flag()? { Some(self.c.date()?) } else { None };
                    let target = self.c.date()?;
                    for _ in 0..self.c.int()? { let change = self.change()?; company.change(change).ok()?; }
                    company.plan.clear();
                    for _ in 0..self.c.int()? { let call = self.c.int()?; company.plan.push((call, self.change()?)); }
                    company.calls = 0;
                    let along = Along { steps: Some(&mut company) };
                    let r = match start { Some(start) => p.run(start, target, along), None => p.go(target, along) };
                    log.result(&r);
                    latest = r.ok().or(latest);
                    for tape in &company.tapes {
                        let states = &tape.0.borrow().states;
                        log.mark(states.len() as i64);
                        for s in states { log.state(s); }
                    }
                }
                _ => return None,
            }
        }
        Some(())
    }
}

/// Makes a propagator and does with it what `orders` say; the first of the numbers are the radius and flattening of the Earth. Writes what happened to `out`, as far as there is `room`, and returns how
/// much that is; -1 if the orders make no sense.
/// # Safety
/// `orders` must point to `len` numbers and `out` to `room`; addresses among the orders must be those of what they stand for.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagator(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, orders: *const i64, len: usize, out: *mut i64, room: usize) -> i64 {
    let [radius, flattening, code @ ..] = (unsafe { slice::from_raw_parts(orders, len) }) else { return -1 };
    let ellipsoid = Ellipsoid { radius: f64::from_bits(*radius as u64), flattening: f64::from_bits(*flattening as u64) };
    let Some(&ground) = usize::try_from(ground).ok().and_then(|k| tree.frames.get(k)) else { return -1 };
    let world = World { tree: &tree.tree, ground, earth: &ctx.earth, ephemeris };
    let log = Log::default();
    let mut orders = Orders { c: Reader::new(code, ellipsoid).with(ephemeris), world, frames: &tree.frames, ellipsoid };
    if orders.run(&log).is_none() { return -1; }
    let log = log.0.borrow();
    let n = log.len().min(room);
    unsafe { std::ptr::copy_nonoverlapping(log.as_ptr(), out, n); }
    log.len() as i64
}
