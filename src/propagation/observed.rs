//! Handlers of steps beside an integration, which see its steps as Orekit shows them (`AbstractIntegratedPropagator`).
mod load;
pub(crate) use load::{carry, Freight, Laden, Landed, Load, Stowed};
mod flow;
pub(crate) use flow::{Flow, Jump};

use super::partials::{Parameter, Varied};
use super::{integrate, integrate_evenly, Event, Failure, Forces, Free, Motion, Occurrence, Outcome, Problem, Recording, Step, Steps, Variables};
use crate::attitude::Guidance;
use crate::events::Scene;
use crate::propagation::Action;
use crate::propagator::{self, Error, Once, StepHandler, Watch};
use crate::time::Epoch;
use std::cell::RefCell;

/// Makes the whole state from a time, the numbers that are integrated and their slopes.
pub(crate) type Shown<'x, const N: usize> = dyn Fn(f64, &[f64; N], &[f64; N], Turned) -> Result<propagator::State, Error> + 'x;

/// How a state is turned: as the law says with its rate, the same without the rate, or not at all because nobody asks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Turned { Whole, Still, Not }

/// A problem that can have other detectors beside its own ones.
pub(crate) trait Host<const N: usize>: Problem<N> {
    /// Another detector has met an event at this time.
    fn noted(&mut self, t: f64);
    /// The numbers to integrate from a new state.
    fn adopt(&mut self, new: &propagator::State) -> Option<[f64; N]>;
    /// After an event that interrupts the integration, which goes on from these numbers.
    fn resumed(&mut self, t: f64, y: &[f64; N]);
    /// How the latest slope changes with the motion, if anybody asks for matrices.
    fn flow(&self) -> Option<Flow<'_>> { None }
    /// What an event of its own does to matrices, if anything, and the time from where these go on.
    fn jump(&mut self, _event: usize, _t: f64, _y: &[f64; N]) -> Option<(f64, Option<Jump>)> { None }
    /// Whether Orekit makes a new state at an event of its own, and does not only begin to integrate anew.
    fn renews(&self, _event: usize) -> bool { false }
    /// Whether a new state could not be taken because there are no short-period terms for it. Orekit says so only when the first detector looks at that state.
    fn lacks_terms(&self) -> bool { false }
    /// Whether the propagation goes on from its start, though the rates there are no numbers, since attitudes are none.
    fn goes_on(&self) -> bool { false }
    /// Whether an event of its own looks at an attitude with its rate.
    fn looks_at_rates(&self, _event: usize) -> bool { false }
}

/// What is integrated for a state: position and velocity, or elements, and mass.
pub(crate) fn numbers(state: &propagator::State, variables: Option<Variables>) -> Option<super::State> {
    let Some(variables) = variables else { let [x, y, z, vx, vy, vz, mass] = state.row(); return Some([x, y, z, vx, vy, vz, mass]) };
    let orbit = state.orbit()?.convert(variables)?;
    let [a, b, c, d, e, last] = orbit.values;
    Some([a, b, c, d, e, match variables.angle() { Some(kind) => orbit.angle_alone(kind)?, None => last }, state.mass])
}

/// A time of a step with its numbers and slopes, and whether these are interpolated.
#[derive(Clone, Copy)]
struct End<const N: usize> { t: f64, y: [f64; N], slope: [f64; N], inside: bool }

/// A problem with a handler that sees its steps, and with detectors, whose events come before its own. An error of a handler ends the integration.
struct Observed<'x, 'h, 'c, P, const N: usize> {
    inner: P,
    show: &'x Shown<'x, N>,
    handler: &'x mut (dyn StepHandler + 'h),
    watch: Option<&'x mut Watch<'c>>,
    /// The slope of the state that detectors are shown next, and the state after their latest event, if it is another one.
    slope: [f64; N], new: Option<propagator::State>,
    start: Epoch,
    end: f64,
    begun: bool,
    /// The current step, and how far the handler has seen it.
    step: Option<Step<N>>,
    from: End<N>,
    /// Whether an event cut off the rest of the step.
    cut: bool,
    failed: Option<Error>,
}

impl<'x, 'h, 'c, P: Host<N>, const N: usize> Observed<'x, 'h, 'c, P, N> {
    pub fn new(inner: P, show: &'x Shown<'x, N>, handler: &'x mut (dyn StepHandler + 'h), watch: Option<&'x mut Watch<'c>>, start: Epoch, end: f64) -> Self {
        Self { inner, show, handler, watch, slope: [f64::NAN; N], new: None, start, end, begun: false, step: None, from: End { t: 0.0, y: [0.0; N], slope: [0.0; N], inside: false }, cut: false, failed: None }
    }

    /// Shows the handler what follows of the step up to here.
    fn show(&mut self, to: End<N>) {
        // what follows an event begins inside of the step, even of one too short to interpolate
        let from = std::mem::replace(&mut self.from, End { inside: true, ..to });
        if self.inner.is_lost() || self.watch.as_ref().is_some_and(|w| w.look.broken().is_some()) { return; }
        let Some(step) = self.step.as_mut().filter(|_| self.failed.is_none()) else { return };
        let look = Look { show: self.show, start: self.start, forward: self.end > 0.0, ends: [from, to], states: Default::default(), within: RefCell::new((&mut self.inner, step)) };
        self.failed = self.handler.step(&look).err();
    }

    /// Shows what happens at the end of a successful integration.
    pub fn finish(&mut self, done: &Outcome<N>) -> Result<(), Error> {
        if self.cut { self.show(End { t: done.t, y: done.y, slope: done.slope, inside: self.within() }); }
        if let Some(why) = self.failed.take() { return Err(why); }
        self.handler.finish(&(self.show)(done.t, &done.y, &done.slope, Turned::Whole)?)
    }

    /// Why a handler gave up, or a detector, if one did.
    pub fn failed(&mut self) -> Option<Error> { self.failed.take().or_else(|| self.watch.as_ref()?.look.broken().map(Error::Event)) }

    /// How many detectors there are beside the problem's own ones, which come first.
    fn others(&self) -> usize { self.watch.as_ref().map_or(0, |w| w.look.len()) }

    /// Whether an event in the step comes before its end, which Orekit says of all steps but those that are too short to interpolate.
    fn within(&self) -> bool { self.step.as_ref().is_none_or(|step| !step.is_point()) }

    /// Something that one of these says about a state.
    fn ask<T>(&mut self, event: usize, t: f64, y: &[f64; N], of: impl FnOnce(&mut Watch, &propagator::State) -> T) -> Option<T> {
        // nor once a force has none at the start of a step
        if self.inner.is_lost() { return None; }
        let watch = self.watch.as_mut().filter(|w| self.failed.is_none() && w.look.broken().is_none())?;
        let state = (self.show)(t, y, &self.slope, turned(watch, event)).and_then(|s| if s.velocity().x.is_nan() { Err(Error::Model(s.date)) } else { Ok(s) });
        match state { Ok(state) => Some(of(watch, &state)), Err(why) => { self.failed = Some(why); None } }
    }

    /// Numbers that nothing computes are those of the date itself again before a new state of the forces, also if a detector has just changed them there. Only backwards these are not the same.
    fn keep_as_it_was(&mut self, t: f64, y: &[f64; N]) {
        let state = (self.show)(t, y, &self.slope, Turned::Whole);
        match (state, &self.watch) { (Ok(state), Some(watch)) => watch.tell(&state), (Err(why), _) => self.failed = Some(why), _ => {} }
    }

    /// The handler of the detector sees the whole state, and may ask for another one.
    fn answer(&mut self, event: &Occurrence, y: &[f64; N]) -> Result<Action, Error> {
        self.inner.noted(event.t);
        let state = (self.show)(event.t, y, &self.slope, Turned::Whole)?;
        let Some(watch) = &mut self.watch else { return Ok(Action::Continue) };
        let (action, new) = watch.occurred(event.event, &state, event.increasing)?;
        self.new = new;
        Ok(action)
    }
}

impl<P: Host<N>, const N: usize> Problem<N> for Observed<'_, '_, '_, P, N> {
    const CONTROLLED: usize = P::CONTROLLED;
    const BESIDE: bool = P::BESIDE;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        // Orekit ends where a detector fails, and nothing after that may count
        if self.failed.is_some() || self.watch.as_ref().is_some_and(|w| w.look.broken().is_some()) { return [f64::NAN; N]; }
        let slope = self.inner.slope(t, y);
        // nothing begins where the forces fail at once
        if !std::mem::replace(&mut self.begun, true) && (!slope[..P::CONTROLLED].iter().any(|x| x.is_nan()) || self.inner.goes_on()) {
            let target = self.start.shifted(self.end);
            let begun = (self.show)(t, y, &slope, Turned::Whole).and_then(|first| {
                if let Some(watch) = &mut self.watch { watch.begin(&first, target)?; }
                self.handler.begin(&first, target)
            });
            self.failed = begun.err();
        }
        slope
    }
    fn events(&self) -> Vec<Event> { self.watch.iter().flat_map(|w| w.look.events()).chain(self.inner.events()).collect() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 {
        match event.checked_sub(self.others()) { Some(own) => self.inner.switch(own, t, y), None => self.ask(event, t, y, |w, s| w.look.value(event, s)).unwrap_or(f64::NAN) }
    }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.inner.sign(event.checked_sub(self.others())?, t, y) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> {
        if let Some(own) = event.checked_sub(self.others()) { return self.inner.max_check(own, t, y); }
        if let Some(constant) = self.watch.as_ref()?.look.interval(event) { return Some(constant); }
        // without a state nothing is left to look for
        Some(self.ask(event, t, y, |w, s| w.look.interval_at(event, s)).unwrap_or(f64::INFINITY))
    }
    fn show(&mut self, slope: impl FnOnce() -> [f64; N]) {
        if self.watch.is_none() { return self.inner.show(slope); }
        self.slope = slope();
        self.inner.show(|| self.slope);
    }
    /// The handler sees the step up to an event before anything happens there.
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action {
        // another detector may have failed right here
        if self.is_lost() { return Action::Stop; }
        let slope = self.step.as_mut().map(|step| { step.at(event.t, &mut self.inner); step.rates(event.t) });
        self.show(End { t: event.t, y: *y, slope: slope.unwrap_or([f64::NAN; N]), inside: self.within() });
        if self.failed.is_some() { return Action::Stop; }
        let action = match event.event.checked_sub(self.others()) {
            Some(own) => self.inner.respond(&Occurrence { event: own, ..*event }, y, action),
            None => self.answer(event, y).unwrap_or_else(|why| { self.failed = Some(why); Action::Stop }),
        };
        self.cut = action == Action::Stop;
        action
    }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        self.cut = true;
        if let Some(watch) = &mut self.watch { watch.look.restart(); }
        if let Some(own) = event.event.checked_sub(self.others()) {
            if self.end < 0.0 && self.watch.is_some() && self.inner.renews(own) { self.keep_as_it_was(event.t, y); }
            return self.inner.restart(&Occurrence { event: own, ..*event }, y);
        }
        let (t, y) = match self.new.take() {
            None => (event.t, *y),
            Some(new) => (new.date.since(self.start), self.inner.adopt(&new).unwrap_or_else(|| {
                self.failed = Some(Error::Model(new.date));
                if let (true, Some(watch)) = (self.inner.lacks_terms(), &self.watch) { let _ = (self.show)(event.t, &[f64::NAN; N], &self.slope, turned(watch, 0)); }
                [f64::NAN; N]
            })),
        };
        self.inner.resumed(t, &y);
        (t, y)
    }
    fn every_point(&self) -> bool { self.inner.every_point() }
    fn is_lost(&self) -> bool { self.inner.is_lost() || self.failed.is_some() || self.watch.as_ref().is_some_and(|w| w.look.broken().is_some()) }
    /// Detectors look at the state at the end of each step, so there must be one, also where an event cuts the step before, and its attitude has a rate if one of them asks for that.
    fn stepped(&mut self, step: &mut Step<N>) {
        self.inner.stepped(step);
        let events = self.events().len();
        if events > 0 && self.failed.is_none() && !self.inner.is_lost() {
            let rates = |event: usize| match event.checked_sub(self.others()) { Some(own) => self.inner.looks_at_rates(own), None => self.watch.as_ref().is_some_and(|w| w.look.sees_rates(event)) };
            let (first, any) = (rates(0), (0..events).any(rates));
            let show = |turned| (self.show)(step.t1, &step.y1, &step.slopes()[1], turned).err();
            self.failed = show(if any { Turned::Whole } else { Turned::Still });
            // the first detector sees it first
            if self.failed.is_some() && any && !first { show(Turned::Still); }
        }
        self.step = Some(step.clone());
        (self.from, self.cut) = (End { t: step.t0, y: step.y0, slope: step.slopes()[0], inside: false }, false);
    }
    fn accepted(&mut self, step: &mut Step<N>) {
        if !self.cut { self.show(End { t: step.t1, y: step.y1, slope: step.slopes()[1], inside: false }); }
        self.inner.accepted(step);
    }
}

/// How a detector sees the attitude.
fn turned(watch: &Watch, event: usize) -> Turned { match watch.look.turns(event) { None => Turned::Not, Some(true) => Turned::Whole, Some(false) => Turned::Still } }

/// A step, or a part of one, as handlers see it.
struct Look<'l, 'x, P, const N: usize> { show: &'l Shown<'x, N>, start: Epoch, forward: bool, ends: [End<N>; 2], states: [Once; 2], within: RefCell<(&'l mut P, &'l mut Step<N>)> }

impl<P: Problem<N>, const N: usize> Look<'_, '_, P, N> {
    fn end(&self, i: usize) -> Result<&propagator::State, Error> { let End { t, y, slope, .. } = &self.ends[i]; self.states[i].get(|| (self.show)(*t, y, slope, Turned::Whole)) }
}

impl<P: Problem<N>, const N: usize> propagator::Step for Look<'_, '_, P, N> {
    fn previous(&self) -> Result<&propagator::State, Error> { self.end(0) }
    fn current(&self) -> Result<&propagator::State, Error> { self.end(1) }
    fn interpolated(&self) -> [bool; 2] { self.ends.map(|e| e.inside) }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: Epoch) -> Result<propagator::State, Error> {
        let (problem, step) = &mut *self.within.borrow_mut();
        let (t, y) = step.at(date.since(self.start), *problem);
        (self.show)(t, &y, &step.rates(t), Turned::Whole)
    }
}

/// The motion, which comes first.
fn first<const N: usize>(y: &[f64; N]) -> &super::State { y.first_chunk().expect("the motion comes first") }

/// A handler of nothing.
struct Silent;
impl StepHandler for Silent { fn step(&mut self, _: &dyn propagator::Step) -> Result<(), Error> { Ok(()) } }

/// Integrates a problem with a handler and detectors or without. The caller looks whether the problem has got lost.
#[allow(clippy::too_many_arguments)]
pub(crate) fn accompany<P: Host<N>, const N: usize>(mut problem: P, show: &Shown<N>, handler: Option<&mut (dyn StepHandler + '_)>, watch: Option<&mut Watch>, start: Epoch, y: &[f64; N], end: f64, pace: Pace<N>, lost: impl Fn(&P) -> bool)
    -> Result<(Result<Outcome<N>, Failure>, P), Error> {
    let handler = match handler {
        Some(handler) => handler,
        None if problem.events().is_empty() && watch.is_none() => return Ok((pace.integrate(&mut problem, y, end), problem)),
        None => &mut Silent,
    };
    let mut observed = Observed::new(problem, show, handler, watch, start, end);
    let done = pace.integrate(&mut observed, y, end);
    if let Some(why) = observed.failed() { return Err(why); }
    if let (Ok(done), false) = (&done, lost(&observed.inner)) { observed.finish(done)?; }
    Ok((done, observed.inner))
}

/// Which steps are taken: as long as the tolerances allow, or all of the same length (s) with the classical Runge-Kutta method.
#[derive(Clone, Copy)]
pub(crate) enum Pace<'s, const N: usize> { Free(&'s Steps<N>), Even(f64) }

impl<const N: usize> Pace<'_, N> {
    fn integrate(self, problem: &mut impl Problem<N>, y: &[f64; N], end: f64) -> Result<Outcome<N>, Failure> {
        match self { Self::Free(steps) => integrate(problem, y, end, steps, &[], |_, _, _| ()), Self::Even(length) => integrate_evenly(problem, y, end, length) }
    }
}

/// What goes along with a numerical propagation: laws that guide the satellite and what they look at, whether the law of the propagator fails at a date where the state is no number, how to show its states, a handler, detectors, whether all steps are kept, numbers beside the motion, and the parameters of matrices among these.
pub(crate) struct Beside<'a, 'x, 'h, 'c, 'f> { pub laws: Option<(&'a Guidance, &'a Scene<'a>)>, pub unasked: &'a dyn Fn(Epoch, [f64; 6]) -> bool, pub show: &'x Laden<'x>, pub handler: Option<&'x mut (dyn StepHandler + 'h)>, pub watch: Option<&'x mut Watch<'c>>, pub keep: bool, pub freight: Option<Freight<'f>>, pub parameters: Option<&'a [Parameter]> }

/// A numerical propagation about a central body or, if that is given, without one.
#[allow(clippy::too_many_arguments)]
pub(crate) fn travel<'a>(forces: &'a Forces<'a>, free: Option<&'a Free<'a>>, variables: Variables, start: Epoch, y: &[f64; 7], end: f64, steps: &Steps<7>, beside: Beside<'a, '_, '_, '_, '_>)
    -> Result<(Outcome<7>, Option<Recording<7>>, Landed), Error> {
    let Beside { laws, unasked, show, handler, watch, keep, freight, parameters } = beside;
    let mut motion = match free {
        Some(free) => Motion::free(free, start, end >= 0.0, y, None),
        // with matrices forces say themselves how the satellite turns
        None => Motion::guided_by(laws.filter(|_| parameters.is_none()), forces, variables, start, end >= 0.0, None).and_then(|mut m| {
            if let (Some(laws), Some(_)) = (laws, parameters) { m.turned_by(laws)?; }
            m.begin(y);
            Ok(m)
        }),
    }?;
    // an engine that cannot tell whether it burns ends the propagation before the handlers hear of it
    if motion.lost() { return Err(Error::Event(start)); }
    motion.recording = keep.then(Recording::default);
    motion.unasked = Some(unasked);
    let (outcome, motion, landed) = match parameters {
        None => carry(motion, freight, show, handler, watch, start, y, end, Pace::Free(steps), keep, Motion::lost)?,
        Some(parameters) => {
            if !Varied::knows(forces, free, parameters) { return Err(Failure::NoDerivatives.into()); }
            let (outcome, mut varied, landed) = carry(Varied::new(motion, parameters), freight, show, handler, watch, start, y, end, Pace::Free(steps), keep, |v| v.motion.lost())?;
            varied.motion.work.inside |= varied.partials.inside;
            (outcome, varied.motion, landed)
        }
    };
    if motion.lost() { return Err(motion.failure().into()); }
    Ok((outcome?, motion.recording, landed))
}
