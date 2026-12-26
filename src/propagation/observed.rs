//! Handlers of steps beside an integration, which see its steps as Orekit shows them (`AbstractIntegratedPropagator`).
use super::{integrate, integrate_evenly, Event, Failure, Forces, Free, Motion, Occurrence, Outcome, Problem, Recording, Step, Steps, Variables};
use crate::attitude::Guidance;
use crate::events::Scene;
use crate::propagation::Action;
use crate::propagator::{self, Error, Once, StepHandler};
use crate::time::Epoch;
use std::cell::RefCell;

/// Makes the whole state from a time, the numbers that are integrated and their slopes.
pub(crate) type Shown<'x, const N: usize> = dyn Fn(f64, &[f64; N], &[f64; N]) -> Result<propagator::State, Error> + 'x;

/// A time of a step with its numbers and slopes, and whether these are interpolated.
#[derive(Clone, Copy)]
struct End<const N: usize> { t: f64, y: [f64; N], slope: [f64; N], inside: bool }

/// A problem with a handler that sees its steps. An error of the handler ends the integration.
struct Observed<'x, 'h, P, const N: usize> {
    inner: P,
    show: &'x Shown<'x, N>,
    handler: &'x mut (dyn StepHandler + 'h),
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

impl<'x, 'h, P: Problem<N>, const N: usize> Observed<'x, 'h, P, N> {
    pub fn new(inner: P, show: &'x Shown<'x, N>, handler: &'x mut (dyn StepHandler + 'h), start: Epoch, end: f64) -> Self {
        Self { inner, show, handler, start, end, begun: false, step: None, from: End { t: 0.0, y: [0.0; N], slope: [0.0; N], inside: false }, cut: false, failed: None }
    }

    /// Shows the handler what follows of the step up to here.
    fn show(&mut self, to: End<N>) {
        let from = std::mem::replace(&mut self.from, to);
        let Some(step) = self.step.as_mut().filter(|_| self.failed.is_none()) else { return };
        let look = Look { show: self.show, start: self.start, forward: self.end > 0.0, ends: [from, to], states: Default::default(), within: RefCell::new((&mut self.inner, step)) };
        self.failed = self.handler.step(&look).err();
    }

    /// Shows what happens at the end of a successful integration.
    pub fn finish(&mut self, done: &Outcome<N>) -> Result<(), Error> {
        if self.cut { self.show(End { t: done.t, y: done.y, slope: done.slope, inside: true }); }
        if let Some(why) = self.failed.take() { return Err(why); }
        self.handler.finish(&(self.show)(done.t, &done.y, &done.slope)?)
    }

    /// Why the handler gave up, if it did.
    pub fn failed(&mut self) -> Option<Error> { self.failed.take() }
}

impl<P: Problem<N>, const N: usize> Problem<N> for Observed<'_, '_, P, N> {
    const CONTROLLED: usize = P::CONTROLLED;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        if self.failed.is_some() { return [f64::NAN; N]; }
        let slope = self.inner.slope(t, y);
        // nothing begins where the forces fail at once
        if !std::mem::replace(&mut self.begun, true) && !self.inner.is_lost() {
            let begun = (self.show)(t, y, &slope).and_then(|first| self.handler.begin(&first, self.start.shifted(self.end)));
            self.failed = begun.err();
        }
        slope
    }
    fn events(&self) -> Vec<Event> { self.inner.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.inner.switch(event, t, y) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.inner.sign(event, t, y) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.inner.max_check(event, t, y) }
    fn show(&mut self, slope: impl FnOnce() -> [f64; N]) { self.inner.show(slope) }
    /// The handler sees the step up to an event before anything happens there.
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action {
        let slope = self.step.as_mut().map(|step| { step.at(event.t, &mut self.inner); step.rates(event.t) });
        self.show(End { t: event.t, y: *y, slope: slope.unwrap_or([f64::NAN; N]), inside: true });
        if self.failed.is_some() { return Action::Stop; }
        let action = self.inner.respond(event, y, action);
        self.cut = action == Action::Stop;
        action
    }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) { self.cut = true; self.inner.restart(event, y) }
    fn every_point(&self) -> bool { self.inner.every_point() }
    fn is_lost(&self) -> bool { self.inner.is_lost() || self.failed.is_some() }
    /// Detectors look at the whole state at the end of each step, so there must be one, also where an event cuts the step before.
    fn stepped(&mut self, step: &mut Step<N>) {
        self.inner.stepped(step);
        if !self.inner.events().is_empty() && self.failed.is_none() { self.failed = (self.show)(step.t1, &step.y1, &step.slopes()[1]).err(); }
        self.step = Some(step.clone());
        (self.from, self.cut) = (End { t: step.t0, y: step.y0, slope: step.slopes()[0], inside: false }, false);
    }
    fn accepted(&mut self, step: &mut Step<N>) {
        if !self.cut { self.show(End { t: step.t1, y: step.y1, slope: step.slopes()[1], inside: false }); }
        self.inner.accepted(step);
    }
}

/// A step, or a part of one, as handlers see it.
struct Look<'l, 'x, P, const N: usize> { show: &'l Shown<'x, N>, start: Epoch, forward: bool, ends: [End<N>; 2], states: [Once; 2], within: RefCell<(&'l mut P, &'l mut Step<N>)> }

impl<P: Problem<N>, const N: usize> Look<'_, '_, P, N> {
    fn end(&self, i: usize) -> Result<&propagator::State, Error> { let End { t, y, slope, .. } = &self.ends[i]; self.states[i].get(|| (self.show)(*t, y, slope)) }
}

impl<P: Problem<N>, const N: usize> propagator::Step for Look<'_, '_, P, N> {
    fn previous(&self) -> Result<&propagator::State, Error> { self.end(0) }
    fn current(&self) -> Result<&propagator::State, Error> { self.end(1) }
    fn interpolated(&self) -> [bool; 2] { self.ends.map(|e| e.inside) }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: Epoch) -> Result<propagator::State, Error> {
        let (problem, step) = &mut *self.within.borrow_mut();
        let (t, y) = step.at(date.since(self.start), *problem);
        (self.show)(t, &y, &step.rates(t))
    }
}

/// A handler of nothing.
struct Silent;
impl StepHandler for Silent { fn step(&mut self, _: &dyn propagator::Step) -> Result<(), Error> { Ok(()) } }

/// Integrates a problem with a handler or without. The caller looks whether the problem has got lost.
pub(crate) fn accompany<P: Problem<N>, const N: usize>(mut problem: P, show: &Shown<N>, handler: Option<&mut (dyn StepHandler + '_)>, start: Epoch, y: &[f64; N], end: f64, pace: Pace<N>, lost: impl Fn(&P) -> bool)
    -> Result<(Result<Outcome<N>, Failure>, P), Error> {
    let handler = match handler {
        Some(handler) => handler,
        None if problem.events().is_empty() => return Ok((pace.integrate(&mut problem, y, end), problem)),
        None => &mut Silent,
    };
    let mut observed = Observed::new(problem, show, handler, start, end);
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

/// What goes along with a numerical propagation: laws that guide the satellite and what they look at, how to show its states, a handler, and whether all steps are kept.
pub(crate) struct Beside<'a, 'x, 'h> { pub laws: Option<(&'a Guidance, &'a Scene<'a>)>, pub show: &'x Shown<'x, 7>, pub handler: Option<&'x mut (dyn StepHandler + 'h)>, pub keep: bool }

/// A numerical propagation about a central body or, if that is given, without one.
#[allow(clippy::too_many_arguments)]
pub(crate) fn travel<'a>(forces: &'a Forces<'a>, free: Option<&'a Free<'a>>, variables: Variables, start: Epoch, y: &[f64; 7], end: f64, steps: &Steps<7>, beside: Beside<'a, '_, '_>)
    -> Result<(Outcome<7>, Option<Recording<7>>), Error> {
    let Beside { laws, show, handler, keep } = beside;
    let mut motion = match free {
        Some(free) => Motion::free(free, start, end >= 0.0, y, None),
        None => Motion::guided_by(laws, forces, variables, start, end >= 0.0, None).map(|mut m| { m.begin(y); m }),
    }?;
    motion.recording = keep.then(Recording::default);
    let (outcome, motion) = accompany(motion, show, handler, start, y, end, Pace::Free(steps), Motion::lost)?;
    if motion.lost() { return Err(Failure::Singular.into()); }
    Ok((outcome?, motion.recording))
}
