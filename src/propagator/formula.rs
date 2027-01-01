//! Propagators that know the state at any date from a formula or from what is stored: the counterpart of `AbstractAnalyticalPropagator`.
use crate::errors::{Error, Orekit, Own};
use crate::analytical::flight::no_matrices;
use super::common::{attitude, Common, Site};
use super::matrices::{open, Followed, Following, Harvester, Wanted};
use super::{Along, Bounded, Numbers, Path, Propagator, Provided, State, Step, StepHandler, Watch, World, never_there, no_start, nowhere};
use crate::analytical::flight::{self, Flight, Theory, ToInertial};
use crate::analytical::{glonass, intelsat, Model};
use crate::attitude::{self, Law, Motion};
use crate::frames::{Frame, FullTransform, Tree};
use crate::gnss::partials::Inertial;
use crate::gnss::refit::Orbiting;
use crate::gnss::StateMessage;
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::events::{walk, At, EventState, Track};
use crate::propagation::{Action, Variables};
use crate::time::{Epoch, TimeOffset};
use crate::tle::{ResonanceCursor, Sgp4};
use std::cell::Cell;
use std::sync::{Arc, Mutex};

/// Where a formula says that a satellite is.
#[derive(Clone, Debug)]
pub struct Point {
    pub path: Path,
    /// In kg, and its rate in kg/s.
    pub mass: f64, pub mass_rate: f64,
    /// If it is known. Otherwise the law gives it.
    pub attitude: Option<Motion>,
    /// What the law sees if that is another path.
    pub facing: Option<Path>,
    /// Further numbers and their rates.
    pub data: Numbers, pub rates: Numbers,
}

impl Point {
    pub fn new(path: Path, mass: f64) -> Self { Self { path, mass, mass_rate: 0.0, attitude: None, facing: None, data: Numbers::default(), rates: Numbers::default() } }
}

/// What the initial state is after a reset, whether that succeeded or not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Adopted {
    /// The former one.
    Former,
    /// The one that was given.
    Given,
    /// The one that was given, but with the path of the formula at its date and a constant mass.
    Fitted,
    /// The one that the formula gives where it starts.
    Own,
}

/// What else changes when an event changes the motion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum After {
    /// The numbers that nothing computes.
    Numbers,
    /// The initial state, which is where the formula starts now, as after a reset.
    Start,
    Nothing,
}

/// How a satellite moves, for [`Analytical`].
pub trait Formula: Send {
    /// What can be used again at the next date, whatever that is.
    type Memory: Default + Send;
    /// Whether the initial state is worked out each time it is asked for, with the law of that moment.
    const ANEW: bool = false;
    /// Whether a state can depend on the date that was asked for before.
    const SEARCHES: bool = false;
    /// Whether the law is asked also where another propagator only wants the path and the mass.
    const TURNS: bool = false;
    /// Whether that one lacks what is computed for each state.
    fn starts_plain(&self) -> bool { false }
    /// Whether its mass is that of the initial state as [`Propagator::initial`] gives it, which a change of states has changed already then. What is computed may fail there.
    fn weighs_first(&self) -> bool { false }
    /// Whether a new initial state asks for the former one with all its numbers; what is computed may fail there.
    fn asks_first(&self) -> bool { false }
    /// The date of its own initial state.
    fn start(&self) -> Epoch;
    /// The satellite at a date, in the frame of the propagator.
    fn at(&self, date: Epoch, site: Site, memory: &mut Self::Memory) -> Result<Point, Error>;
    /// Adds numbers to a state that this gave, after all others and in place of those with the same names.
    fn also(&self, _state: &mut State, _memory: &mut Self::Memory) -> Result<(), Error> { Ok(()) }
    /// Which of several states at a date a question now gives, if that depends on the questions before. It counts as one of them.
    fn asked(&self, _date: Epoch, _memory: &mut Self::Memory) -> Option<usize> { None }
    /// The memory right after that question.
    fn after(_place: usize) -> Self::Memory { Self::Memory::default() }
    /// The date of the state that a question for a date has just given, which is another one after a last step without length: there event functions stay as they are.
    fn dated(&self, date: Epoch, _memory: &Self::Memory) -> Epoch { date }
    /// Whether a propagation can end at a date, if there is a state.
    fn reaches(&self, _date: Epoch) -> bool { true }
    /// Starts anew from a state.
    fn reset(&mut self, _state: &State, _world: World) -> (Adopted, Result<(), Error>) { (Adopted::Former, Err(Orekit::NonResetableState.into())) }
    /// The initial state, if that is somebody else's.
    fn initial(&self) -> Option<Result<State, Error>> { None }
    /// A position, and a velocity if that is wanted too, if these are found without going there.
    fn aside(&self, _date: Epoch, _frame: Frame, _moving: bool) -> Option<Result<(Vector3, Vector3), Error>> { None }
    /// The satellite, if its motion can be differentiated.
    fn flight(&self) -> Option<&Flight> { None }
    /// Another law was given to the propagator.
    fn turned(&mut self) {}
    /// Another mass, for a formula whose new initial state is its own.
    fn weigh(&mut self, _mass: f64) {}
    /// Changes the motion from a state on, or before it, up to the next change.
    fn reset_from(&mut self, _state: &State, _forward: bool, _world: World) -> Result<After, Error> { Err(Orekit::NonResetableState.into()) }
}

/// A propagator by formula. Its type says which one, so that nothing within is looked up at run time.
pub struct Analytical<'a, F: Formula> {
    common: Common<'a>,
    formula: F,
    memory: Cell<F::Memory>,
    /// From where to where the last propagation went.
    last: [Epoch; 2],
    /// Whether only the path and the mass of the formula count.
    bare: bool,
    /// The law that must give an attitude then too, if the other propagator has another one.
    behind: Option<Law>,
    /// What another propagator keeps, whose initial state gives the mass.
    original: Option<Box<Common<'a>>>,
    /// The states to which events have changed it meanwhile, with the satellite before.
    changed: Vec<(After, State, Option<Box<Flight>>)>,
    /// The matrices that go with it, which hear of all changes.
    followed: Vec<Arc<Mutex<Followed<'a>>>>,
    /// The satellite of the initial state for these, where the present one failed to get one.
    former: Option<Box<Flight>>,
}

impl<F: Formula + Clone> Clone for Analytical<'_, F> {
    fn clone(&self) -> Self { Self { common: self.common.clone(), formula: self.formula.clone(), memory: Cell::default(), last: self.last, bare: self.bare, behind: self.behind.clone(), original: None, changed: Vec::new(), followed: Vec::new(), former: self.former.clone() } }
}

const EVER: [Epoch; 2] = [Epoch(TimeOffset::NEG_INFINITY), Epoch(TimeOffset::POS_INFINITY)];

impl<'a, F: Formula> Analytical<'a, F> {
    /// With the initial state that the formula gives where it starts. Its states must be in this frame.
    pub fn of(world: World<'a>, frame: Frame, formula: F, law: Law) -> Result<Self, Error> {
        let mut new = Self { common: Common::new(world, frame, law), formula, memory: Cell::default(), last: EVER, bare: false, behind: None, original: None, changed: Vec::new(), followed: Vec::new(), former: None };
        let own = new.own()?;
        new.common.set(own);
        Ok(new)
    }

    /// Refuses one whose first position is not a number, or whose orbit has no size.
    pub(crate) fn sure(self) -> Result<Self, Error> where F: Clone + 'a {
        let first = usable(self.initial()?)?;
        if first.position().norm() == 0.0 { Err(nowhere(first.date)) } else { Ok(self) }
    }

    /// The same for a formula that holds only between two dates, with numbers that stay as they are.
    pub(super) fn with_numbers(world: World<'a>, frame: Frame, formula: F, law: Law, data: &Numbers) -> Result<Self, Error> { Self::with(Common::new(world, frame, law), formula, data) }

    /// The same with a law, and numbers that are computed, which are there already.
    pub(super) fn with(common: Common<'a>, formula: F, data: &Numbers) -> Result<Self, Error> {
        let mut new = Self { common, formula, memory: Cell::default(), last: EVER, bare: false, behind: None, original: None, changed: Vec::new(), followed: Vec::new(), former: None };
        let mut first = match new.formula.initial() { Some(theirs) => theirs?, None => new.plain(new.formula.start())? };
        for (name, values) in new.common.others(data).map(|(n, v)| (n.clone(), v.to_vec())).collect::<Vec<_>>() { first.data.put(name, values); }
        new.common.set(first);
        new.common.begin();
        let mut all = new.common.initial()?;
        new.also(&mut all)?;
        new.common.set(all);
        Ok(new)
    }

    pub fn formula(&self) -> &F { &self.formula }

    /// Orekit makes the initial state from the orbit, whose place at its own date can differ in the last digits from the one it was made with.
    fn own(&self) -> Result<State, Error> {
        let (date, Common { frame, .. }) = (self.formula.start(), &self.common);
        let point = self.formula.at(date, self.common.site(), &mut F::Memory::default())?;
        let attitude = match point.attitude { Some(known) => known, None => self.common.attitude_alone(date, point.facing.unwrap_or(point.path))? };
        Ok(State { mass_rate: if self.common.mass_rates { point.mass_rate } else { 0.0 }, ..State::new(date, *frame, point.path, attitude, point.mass) })
    }

    fn adopt(&mut self, adopted: Adopted, given: &State) -> Result<(), Error> {
        let new = match adopted {
            Adopted::Former => return Ok(()),
            Adopted::Given => given.clone(),
            Adopted::Fitted => State { path: self.formula.at(given.date, self.common.site(), &mut F::Memory::default())?.path, mass_rate: 0.0, ..given.clone() },
            Adopted::Own => match self.own() {
                Ok(own) => own,
                // the new elements stay without a new initial state, which has the mass
                Err(why) => {
                    if let Some(former) = &self.common.initial { self.formula.weigh(former.mass); }
                    return Err(why);
                }
            },
        };
        self.common.set(new);
        Ok(())
    }

    /// Tells the matrices where the satellite goes now.
    fn tell(&self) { if let Some(flight) = self.leading() { for one in &self.followed { open(one).flight = flight.clone(); } } }

    /// The satellite whose matrices are wanted: they begin with the initial state.
    fn leading(&self) -> Option<&Flight> { self.former.as_deref().or(self.formula.flight()) }

    /// The satellite before a reset, for a formula whose new initial state can fail after the formula itself has changed.
    fn before(&self) -> Option<Box<Flight>> { if self.formula.weighs_first() { self.leading().cloned().map(Box::new) } else { None } }

    fn follow(&mut self, after: After, state: &State, before: Option<Box<Flight>>) -> Result<(), Error> {
        match after {
            After::Numbers => self.common.change(state),
            After::Start => {
                let taken = self.adopt(Adopted::Own, state);
                self.settle(before, &taken);
                return taken;
            }
            After::Nothing => {}
        }
        Ok(())
    }

    /// What the matrices follow after a new initial state was wanted.
    fn settle(&mut self, before: Option<Box<Flight>>, taken: &Result<(), Error>) {
        self.former = before.filter(|_| taken.is_err());
        self.tell();
    }

    /// The state at a date with all its numbers.
    fn state(&self, date: Epoch) -> Result<State, Error> {
        let mut state = self.plain(date)?;
        if self.formula.weighs_first() {
            let first = self.original.as_deref().or((!self.bare).then_some(&self.common));
            if let Some(first) = first.filter(|c| !c.provided.is_empty()) { state.mass = first.initial()?.mass; }
        }
        let mut state = self.common.complete(state)?;
        self.also(&mut state)?;
        Ok(state)
    }

    /// Adds the numbers that the formula has beside the motion.
    fn also(&self, state: &mut State) -> Result<(), Error> {
        if self.bare { return Ok(()); }
        let mut memory = self.memory.take();
        let done = self.formula.also(state, &mut memory);
        self.memory.set(memory);
        done
    }

    /// The state at a date with the numbers of the formula alone.
    fn plain(&self, date: Epoch) -> Result<State, Error> {
        let Common { frame, .. } = self.common;
        let mut memory = self.memory.take();
        let point = self.formula.at(date, self.common.site(), &mut memory);
        let own = self.formula.dated(date, &memory);
        self.memory.set(memory);
        let point = match (point?, self.bare) {
            (point, false) => point,
            // Orekit asks for an orbit here
            (Point { path: Path::Free(_), .. }, _) => return Err(Orekit::UndefinedOrbit.into()),
            // and gets one of another date
            _ if own != date || !self.formula.reaches(date) => return Err(never_there(date)),
            (point, true) => Point { facing: point.facing, ..Point::new(point.path, point.mass) },
        };
        let date = own;
        if let (true, Some(law)) = (self.bare, &self.behind) { attitude(law, self.common.site(), date, point.facing.as_ref().unwrap_or(&point.path))?; }
        let attitude = match point.attitude { Some(known) => known, None => self.common.attitude(date, &point.facing.unwrap_or(point.path))? };
        Ok(State { mass_rate: if self.common.mass_rates { point.mass_rate } else { 0.0 }, data: point.data, rates: point.rates, ..State::new(date, frame, point.path, attitude, point.mass) })
    }

    fn asked(&self, date: Epoch) -> Option<usize> {
        let mut memory = self.memory.take();
        let place = self.formula.asked(date, &mut memory);
        self.memory.set(memory);
        place
    }

    /// The state that an earlier question gave.
    fn state_as_asked(&self, date: Epoch, place: Option<usize>) -> Result<State, Error> {
        let Some(place) = place else { return self.state(date) };
        let now = self.memory.replace(F::after(place));
        let state = self.state(date);
        self.memory.set(now);
        state
    }

    /// The state at the end, for which Orekit asks once more when handlers and detectors have asked for others. Matrices too belong to the date that was asked for last.
    fn again(&self, end: State, place: Option<usize>) -> Result<State, Error> { if self.followed.is_empty() && (!F::SEARCHES || place.is_some() && self.asked(end.date) == place) { Ok(end) } else { self.state(end.date) } }

    /// Orekit goes on for ever where a formula gives the state of another date.
    fn arrive(&self, target: Epoch) -> Result<State, Error> { let end = self.state(target)?; if end.date == target && self.formula.reaches(target) { Ok(end) } else { Err(never_there(target)) } }

    /// States at several dates, one after the other, without the calls through an interface and without a start.
    pub fn states(&self, dates: &[Epoch], mut each: impl FnMut(usize, Result<State, Error>)) { for (i, &date) in dates.iter().enumerate() { each(i, self.state(date)); } }
}

/// Refuses a state that is not a number. Where Kepler's equation has no solution, Orekit goes on with one and fails only when it is asked for the position.
fn usable(s: State) -> Result<State, Error> { if s.position().x.is_nan() { Err(nowhere(s.date)) } else { Ok(s) } }

/// How often the state may change in one propagation. Orekit has no limit and never ends if an event comes back at once each time.
const MOST_CHANGES: usize = 100_000;

impl<'a, F: Formula + Clone + 'a> Analytical<'a, F> {
    /// Goes from a state to a date with detectors, step by step from one change of the state to the next.
    fn watched(&mut self, first: State, target: Epoch, along: Along) -> Result<State, Error> {
        let Along { mut steps, events: Some(events), .. } = along else { return Err(no_start()) };
        let forward = target >= first.date;
        let mut watch = Watch::new(events, &self.common, &first, forward)?;
        watch.begin(&first, target)?;
        if let Some(handler) = &mut steps { handler.begin(&first, target)?; }
        let mut states: Vec<_> = watch.look.events().map(|e| EventState::new(e, forward, first.date)).collect();
        let (mut from, mut begun) = (first, false);
        for _ in 0..MOST_CHANGES {
            let there = self.asked(from.date);
            let to = self.state(target)?;
            // what is stored may end before; detectors still look at the way up to there
            if to.date == target && !self.formula.reaches(target) { return Err(never_there(target)); }
            let ends = [(from.date, there), (to.date, self.asked(target))];
            // matrices are asked for again at the start, where the first ones may be given ones
            let start = if self.followed.is_empty() { (there, from.clone()) } else { (ends[1].1, to.clone()) };
            let recent = [start, (ends[1].1, to.clone())];
            let mut course = Course { by: self, watch: &mut watch, steps: steps.as_deref_mut(), forward, recent, from, new: None, failed: None };
            let gone = if begun { Ok(()) } else { states.iter_mut().enumerate().try_for_each(|(i, s)| s.begin(i, &ends[0], &mut course)) };
            begun = true;
            let gone = gone.and_then(|()| walk(&mut states, ends[0], ends[1], &mut course, &mut Vec::new()));
            let Course { from: last, new, failed, .. } = course;
            // as in Orekit, what fails while a root is looked for is a root that is not found
            if let Err(lost) = &gone && lost.is_root() { return Err(lost.error()); }
            if let Some(why) = failed.or_else(|| watch.look.why()) { return Err(why); }
            let mut show = |ends: [&State; 2]| match &mut steps { Some(handler) => handler.step(&Leg { by: self, ends, forward }), None => Ok(()) };
            let (end, place) = match gone.map_err(|lost| watch.lost(lost))? {
                None if to.date != target => return Err(never_there(target)),
                None => { show([&last, &to])?; (to, ends[1].1) }
                Some((Action::Stop, (date, _))) => { let (end, place) = (self.state(date)?, self.asked(date)); show([&last, &end])?; (end, place) }
                Some(_) => {
                    let new = new.unwrap_or(last);
                    self.reset_from(&new, forward)?;
                    watch.look.restart(new.date);
                    from = self.state(new.date)?;
                    continue;
                }
            };
            if let Some(handler) = steps { handler.finish(&end)?; }
            let end = self.again(end, place)?;
            watch.finish(&end)?;
            return Ok(end);
        }
        Err(Error::endless(format!("events change the state again and again near {:?}", from.date)))
    }
}

/// The way between two changes of the state, on which detectors look for events.
struct Course<'x, 'a, 'c, 'h, F: Formula> { by: &'x Analytical<'a, F>, watch: &'x mut Watch<'c>, steps: Option<&'x mut (dyn StepHandler + 'h)>, forward: bool,
    /// The latest states, with which of several at their dates they are, and the one up to where the handler of steps has seen all.
    recent: [(Option<usize>, State); 2], from: State,
    /// The state after the latest event, if it is another one.
    new: Option<State>,
    failed: Option<Error> }

impl<F: Formula> Course<'_, '_, '_, '_, F> {
    fn show(&mut self, here: &State) -> Result<(), Error> { match &mut self.steps { Some(handler) => handler.step(&Leg { by: self.by, ends: [&self.from, here], forward: self.forward }), None => Ok(()) } }

    /// Does something with the state at a date; `None` if there is none or its position or velocity is not a number, which ends the search.
    fn with<T>(&mut self, &(date, place): &At<Epoch, Option<usize>>, act: impl FnOnce(&mut Watch, &State) -> T) -> Option<T> {
        // what failed first is the reason, also if that is a detector
        if self.is_lost() { return None; }
        let is_it = |(p, s): &(Option<usize>, State)| s.date == date && *p == place;
        if !is_it(&self.recent[0]) {
            if !is_it(&self.recent[1]) { match self.by.state_as_asked(date, place) { Ok(s) => self.recent[1] = (place, s), Err(why) => { self.failed = Some(why); return None; } } }
            self.recent.swap(0, 1);
        }
        let [(_, here), _] = &self.recent;
        // in Orekit an orbit that far away can have no velocity either, because its derivatives overflow
        let missing = |s: &State| s.position().x.is_nan() || s.velocity().x.is_nan() || s.position().norm_sq() > 1.0e60 && s.motion().is_err();
        if missing(here) { self.failed = Some(nowhere(date)); return None; }
        Some(act(self.watch, here))
    }
}

impl<F: Formula> Track for Course<'_, '_, '_, '_, F> {
    type Time = Epoch;
    /// States are found when a function asks for them. This is which of several at the date Orekit gets.
    type State = Option<usize>;
    fn looks_back(&self) -> bool { true }
    fn at(&mut self, t: Epoch) -> At<Epoch, Option<usize>> { (t, self.by.asked(t)) }
    fn switch(&mut self, event: usize, at: &At<Epoch, Option<usize>>) -> f64 { self.with(at, |w, s| w.look.value(event, s)).unwrap_or(f64::NAN) }
    fn max_check(&mut self, event: usize, at: &At<Epoch, Option<usize>>) -> Option<f64> {
        if let Some(constant) = self.watch.look.interval(event) { return Some(constant); }
        // without a state nothing is left to look for
        Some(self.with(at, |w, s| w.look.interval_at(event, s)).unwrap_or(f64::INFINITY))
    }
    fn is_lost(&self) -> bool { self.failed.is_some() || self.watch.look.broken() }
    fn give_up(&mut self, at: &At<Epoch, Option<usize>>) { if let Some(here) = self.with(at, |_, s| s.clone()) { self.failed = self.show(&here).err(); } }
    /// The handler of steps sees the way up to an event before that is told.
    fn respond(&mut self, event: usize, at: &At<Epoch, Option<usize>>, increasing: bool, _: Action) -> Action {
        // another detector may have failed right here
        if self.is_lost() { return Action::Stop; }
        let Some(here) = self.with(at, |_, s| s.clone()) else { return Action::Stop };
        let answer = self.show(&here).and_then(|()| self.watch.occurred(event, &here, increasing));
        self.from = here;
        match answer { Ok((action, new)) => { self.new = new; action } Err(why) => { self.failed = Some(why); Action::Stop } }
    }
}

/// The way of one propagation from the last event, or from its start, to its end.
struct Leg<'x, 'a, F: Formula> { by: &'x Analytical<'a, F>, ends: [&'x State; 2], forward: bool }

impl<F: Formula> Step for Leg<'_, '_, F> {
    fn previous(&self) -> Result<&State, Error> { Ok(self.ends[0]) }
    fn current(&self) -> Result<&State, Error> { Ok(self.ends[1]) }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: Epoch) -> Result<State, Error> { self.by.state(date) }
}

impl<'a, F: Formula + Clone + 'a> Propagator<'a> for Analytical<'a, F> {
    fn world(&self) -> World<'a> { self.common.world }
    fn frame(&self) -> Frame { self.common.frame }
    fn law(&self) -> &Law { &self.common.law }
    fn set_law(&mut self, law: Law) {
        self.common.law = law;
        self.formula.turned();
    }
    fn initial(&self) -> Result<State, Error> { if let Some(theirs) = self.formula.initial() { theirs } else if self.formula.starts_plain() { self.plain(self.formula.start()) } else if F::ANEW { self.state(self.formula.start()) } else { self.common.initial() } }
    fn start(&self) -> Option<Epoch> { self.common.start }
    fn provided(&self) -> &[Provided<'a>] { &self.common.provided }
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> { self.common.provide(new) }
    fn withdraw(&mut self, name: &str) { self.common.provided.retain(|p| p.name() != name); }
    fn matrices(&mut self, wanted: Wanted) -> Result<Box<dyn Harvester + 'a>, Error> {
        let wanted = wanted.sorted();
        let flight = self.leading().ok_or_else(no_matrices)?.clone();
        let now = Arc::new(Mutex::new(Followed::new(flight, self.common.world.earth, self.common.initial()?.date, &wanted)?));
        let following = Following { name: wanted.name.as_str().into(), names: wanted.names(), now: now.clone() };
        self.common.provide(Provided::numbers(following.clone()))?;
        self.followed.push(now);
        Ok(Box::new(following))
    }

    fn reset(&mut self, state: &State) -> Result<(), Error> {
        self.common.accepts(state)?;
        if self.formula.asks_first() { self.common.initial()?; }
        let before = self.before();
        let (adopted, done) = self.formula.reset(state, self.common.world);
        let taken = self.adopt(adopted, state);
        if adopted != Adopted::Former { self.settle(before, &taken); }
        taken.and(done)
    }

    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error> {
        if EVER.contains(&start) { return Err(Orekit::CannotStartPropagationFromInfinity.into()); }
        self.common.begin();
        self.last[0] = start;
        self.common.announce(target)?;
        let first = usable(self.state(start).map_err(|why| {
            // Orekit sets out with the state of another date too, and may fail at the end
            if why.is(Own::Endless) { self.state(target).err().filter(Error::is_orekit).unwrap_or(why) } else { why }
        })?)?;
        let end = if along.events.is_some() { self.watched(first, target, along)? } else { match along.steps {
            None => self.arrive(target)?,
            Some(handler) => {
                handler.begin(&first, target)?;
                let (end, place) = (self.arrive(target)?, self.asked(target));
                handler.step(&Leg { by: self, ends: [&first, &end], forward: target >= start })?;
                handler.finish(&end)?;
                self.again(end, place)?
            }
        } };
        self.last[1] = end.date;
        self.common.start = Some(end.date);
        usable(end)
    }

    fn reset_from(&mut self, state: &State, forward: bool) -> Result<(), Error> {
        self.common.accepts(state)?;
        let before = self.before();
        let after = self.formula.reset_from(state, forward, self.common.world)?;
        self.tell();
        if self.bare {
            if let Some(mut original) = self.original.take() {
                std::mem::swap(&mut self.common, &mut original);
                let done = self.follow(after, state, before);
                std::mem::swap(&mut self.common, &mut original);
                self.original = Some(original);
                return done;
            }
            self.changed.push((after, state.clone(), before));
            return Ok(());
        }
        self.follow(after, state, before)
    }

    fn position(&mut self, date: Epoch, frame: Frame) -> Result<Vector3, Error> {
        if let Some(there) = self.formula.aside(date, frame, false) { return Ok(there?.0); }
        Ok(self.propagate(date)?.position_in(self.common.world.tree, frame))
    }
    fn position_velocity(&mut self, date: Epoch, frame: Frame) -> Result<(Vector3, Vector3), Error> {
        if let Some(there) = self.formula.aside(date, frame, true) { return there; }
        let there = self.propagate(date)?;
        // Orekit asks for the acceleration too
        there.motion()?;
        Ok(there.position_velocity_in(self.common.world.tree, frame))
    }

    /// Between the dates of the last propagation, or without limits before the first one. It gives states outside of its span too.
    fn ephemeris(&self) -> Result<Box<dyn Bounded<'a> + 'a>, Error> {
        let [a, b] = self.last;
        Ok(Box::new(View { of: Self { followed: self.followed.clone(), ..self.clone() }, own: self.common.anew(Some(usable(self.initial()?)?)), last: EVER, span: if a <= b { [a, b] } else { [b, a] } }))
    }
}

/// What [`Analytical`] leaves behind: a copy of it, with a law, a start and numbers of its own, which knows neither rates of the mass nor stored attitudes. As in Orekit a new state is kept here even if the formula refuses it, though the initial state
/// that it shows is that of the copy.
#[derive(Clone)]
struct View<'a, F: Formula + Clone> { of: Analytical<'a, F>, own: Common<'a>, last: [Epoch; 2], span: [Epoch; 2] }

impl<'a, F: Formula + Clone + 'a> View<'a, F> {
    /// Does something with the propagator that has the numbers from here, but the initial state of the copy.
    fn with<T>(&mut self, act: impl FnOnce(&mut Analytical<'a, F>) -> T) -> T {
        let original = self.of.formula.weighs_first().then(|| Box::new(self.of.common.clone()));
        std::mem::swap(&mut self.of.common, &mut self.own);
        std::mem::swap(&mut self.of.last, &mut self.last);
        self.of.bare = true;
        self.of.original = original;
        let done = act(&mut self.of);
        self.of.bare = false;
        std::mem::swap(&mut self.of.common, &mut self.own);
        std::mem::swap(&mut self.of.last, &mut self.last);
        // events change the numbers of the copy and not those from here; the elements that follow another initial state may fail later
        if let Some(original) = self.of.original.take() { self.of.common = *original; }
        for (after, state, before) in std::mem::take(&mut self.of.changed) { _ = self.of.follow(after, &state, before); }
        done
    }
}

impl<'a, F: Formula + Clone + 'a> Propagator<'a> for View<'a, F> {
    fn world(&self) -> World<'a> { self.own.world }
    fn frame(&self) -> Frame { self.own.frame }
    fn law(&self) -> &Law { &self.own.law }
    /// Until then it is that of the copy.
    fn set_law(&mut self, law: Law) {
        self.own.law = law;
        if F::TURNS { self.of.behind.get_or_insert_with(|| self.of.common.law.clone()); }
    }
    fn initial(&self) -> Result<State, Error> { self.of.initial() }
    fn start(&self) -> Option<Epoch> { self.own.start }
    fn provided(&self) -> &[Provided<'a>] { &self.own.provided }
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> { self.own.provide(new) }
    fn withdraw(&mut self, name: &str) { self.own.provided.retain(|p| p.name() != name); }
    fn reset(&mut self, state: &State) -> Result<(), Error> {
        self.own.accepts(state)?;
        self.own.set(state.clone());
        self.of.reset(state)
    }
    fn reset_from(&mut self, state: &State, forward: bool) -> Result<(), Error> { self.with(|p| p.reset_from(state, forward)) }
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error> { self.with(|p| p.run(start, target, along)) }
    fn ephemeris(&self) -> Result<Box<dyn Bounded<'a> + 'a>, Error> {
        let [a, b] = self.last;
        let of = Analytical { followed: self.of.followed.clone(), ..self.of.clone() };
        Ok(Box::new(View { of, own: self.own.anew(Some(usable(self.initial()?)?)), last: EVER, span: if a <= b { [a, b] } else { [b, a] } }))
    }
}

impl<'a, F: Formula + Clone + 'a> Bounded<'a> for View<'a, F> {
    fn span(&self) -> [Epoch; 2] { self.span }
    fn copy(&self) -> Box<dyn Bounded<'a> + 'a> { Box::new(self.clone()) }
}

/// Two-body motion, Brouwer-Lyddane, Eckstein-Hechler, two-line elements and navigation satellites, also with small effects or joined.
impl Formula for Flight {
    type Memory = ResonanceCursor;
    fn start(&self) -> Epoch { self.start }
    fn at(&self, date: Epoch, site: Site, memory: &mut ResonanceCursor) -> Result<Point, Error> {
        let to_inertial = || site.from_ground(date);
        let placed = self.place(date, memory, ToInertial::Whole(&to_inertial))?;
        Ok(Point { facing: placed.facing.map(Path::Orbit), ..Point::new(Path::Orbit(placed.state.orbit), placed.state.mass) })
    }
    fn reset(&mut self, state: &State, world: World) -> (Adopted, Result<(), Error>) {
        let Some(&orbit) = state.orbit() else { return (Adopted::Former, Err(Orekit::UndefinedOrbit.into())) };
        let done = self.reset_initial(&flight::State { date: state.date, orbit, mass: state.mass }, Some(world.earth));
        let adopted = match (self.theory(), &done) {
            // these keep a state that they refuse as their initial one
            (Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_) | Theory::Tle(_), _) => Adopted::Given,
            (_, Err(_)) => Adopted::Former,
            (Theory::Kepler(_), _) => Adopted::Fitted,
            _ => Adopted::Own,
        };
        (adopted, done)
    }
    fn flight(&self) -> Option<&Flight> { Some(self) }
    fn weigh(&mut self, mass: f64) { Flight::weigh(self, mass); }
    fn weighs_first(&self) -> bool { matches!(self.theory(), Theory::Navigation(..)) }
    fn asks_first(&self) -> bool { matches!(self.theory(), Theory::Kepler(_)) }
    fn reset_from(&mut self, state: &State, forward: bool, world: World) -> Result<After, Error> {
        let orbit = *state.orbit().ok_or(Orekit::UndefinedOrbit)?;
        Flight::reset_from(self, &flight::State { date: state.date, orbit, mass: state.mass }, forward, Some(world.earth))?;
        Ok(if let Theory::Navigation(..) = self.theory() { After::Start } else { After::Numbers })
    }
}

impl<'a> Analytical<'a, Flight> {
    /// By one of the theories that begin with an osculating orbit. The initial state has the attitude that the law gives there.
    pub fn new(world: World<'a>, frame: Frame, theory: Theory, date: Epoch, orbit: &Orbit, law: Law, mass: f64) -> Result<Self, Error> {
        let common = Common::new(world, frame, law);
        let adopted = if let Theory::Kepler(_) = theory { Adopted::Fitted } else { Adopted::Given };
        let given = State::new(date, frame, Path::Orbit(*orbit), common.attitude_alone(date, Path::Orbit(*orbit))?, mass);
        let formula = Flight::new(theory, &flight::State { date, orbit: *orbit, mass })?;
        let mut new = Self { common, formula, memory: Cell::default(), last: EVER, bare: false, behind: None, original: None, changed: Vec::new(), followed: Vec::new(), former: None };
        new.adopt(adopted, &given)?;
        Ok(new)
    }

    /// `KeplerianPropagator`. From now on the central attraction is `mu`, whatever that of the orbit or of later ones.
    pub fn kepler(world: World<'a>, frame: Frame, date: Epoch, orbit: &Orbit, mu: f64, law: Law, mass: f64) -> Result<Self, Error> {
        Self::new(world, frame, Theory::Kepler(mu), date, orbit, law, mass)
    }

    /// `TLEPropagator`; `teme` is [`Tree::teme`] of the world.
    pub fn tle(world: World<'a>, teme: Frame, model: Sgp4, law: Law, mass: f64) -> Result<Self, Error> { Self::of(world, teme, Flight::of_tle(model, mass), law) }

    /// `GNSSPropagator`, in GCRF or in the frame of EME2000 in the tree.
    pub fn navigation(world: World<'a>, frame: Frame, satellite: Orbiting, law: Law, mass: f64) -> Result<Self, Error> {
        let inertial = if frame == Tree::GCRF { Inertial::Gcrf } else { Inertial::Eme2000 };
        Self::of(world, frame, Flight::navigation(satellite, inertial, mass), law)
    }
}

/// A motion that is given by a formula in an Earth-fixed frame and that cannot be changed, with a mass. The frame of its propagator must be inertial, as for any orbit;
/// that in which the formula holds may be any, also another one than what attitude laws take for the Earth, [`World::ground`].
#[derive(Clone, Copy, Debug)]
pub struct Fixed<M> { pub motion: M, pub mass: f64, pub ground: Frame }

impl<M> Fixed<M> {
    /// What the formula gives in the frame of the propagator, about a central body for which it is an orbit.
    fn seen(&self, site: Site, date: Epoch, s: attitude::State, mu: f64) -> Result<Point, Error> {
        let Site { world, frame, .. } = site;
        if !world.tree.is_inertial(frame) { return Err(world.tree.turning(frame)); }
        // what the propagator keeps is for the frame of the Earth, which this one need not be
        let change = if self.ground == world.ground { site.from_ground(date) } else { world.tree.transform::<FullTransform>(self.ground, frame, date) };
        let [p, v, a] = change.apply([s.position, s.velocity, s.acceleration]);
        if p.x.is_nan() { return Err(nowhere(date)); }
        Ok(Point::new(Path::Orbit(Orbit::from_motion(Variables::Cartesian, p, v, a, mu)?), self.mass))
    }
}

/// An SBAS satellite as its message says, with a central attraction (`SBASPropagator`).
#[derive(Clone, Copy, Debug)]
pub struct Sbas { pub message: StateMessage, pub mu: f64 }

impl Formula for Fixed<Sbas> {
    type Memory = ();
    fn start(&self) -> Epoch { self.motion.message.date }
    fn at(&self, date: Epoch, site: Site, _: &mut ()) -> Result<Point, Error> {
        let Sbas { message, mu } = &self.motion;
        let [[x, y, z, vx, vy, vz]] = message.states(Lanes([date.since(message.date)]));
        let [ax, ay, az] = message.state[2];
        self.seen(site, date, attitude::State { position: Vector3::new(x, y, z), velocity: Vector3::new(vx, vy, vz), acceleration: Vector3::new(ax, ay, az) }, *mu)
    }
}

/// A GLONASS satellite by its almanac (`GLONASSAnalyticalPropagator`).
#[derive(Clone, Copy, Debug)]
pub struct Glonass(pub glonass::Almanac);

impl Formula for Fixed<Glonass> {
    type Memory = ();
    fn start(&self) -> Epoch { self.motion.0.date }
    fn at(&self, date: Epoch, site: Site, _: &mut ()) -> Result<Point, Error> { self.seen(site, date, self.motion.0.state(date, &site.world.earth.utc), glonass::MU) }
}

/// `IntelsatElevenElementsPropagator`.
impl Formula for Fixed<intelsat::Elements> {
    type Memory = ();
    fn start(&self) -> Epoch { self.motion.epoch }
    fn at(&self, date: Epoch, site: Site, _: &mut ()) -> Result<Point, Error> { self.seen(site, date, self.motion.at(date).state, intelsat::MU) }
}
