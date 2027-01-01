//! What can look at a propagation while it runs, step by step: the counterpart of the package `propagation.sampling`.
use crate::errors::Error;
use super::{State};
use crate::time::Epoch;
use std::cell::OnceCell;

/// A step of a propagation, or the part of one up to an event or after it. States are worked out when they are asked for, and only once at the ends.
pub trait Step {
    /// The state at the start, and at the end.
    fn previous(&self) -> Result<&State, Error>;
    fn current(&self) -> Result<&State, Error>;
    /// Whether these two are interpolated, since events cut the step there. Never so for models by formula, as in Orekit.
    fn interpolated(&self) -> [bool; 2] { [false; 2] }
    fn forward(&self) -> bool;
    /// The state at a date in the step.
    fn at(&self, date: Epoch) -> Result<State, Error>;
    /// The state that these integrated numbers and rates mean at a date, with all that is computed for it. Only steps of propagators that integrate have one.
    #[doc(hidden)]
    fn of_numbers(&self, _date: Epoch, _numbers: &[f64], _rates: &[f64]) -> Result<State, Error> { Err(Error::refused("only a propagator that integrates can integrate more numbers")) }
}

/// Sees every step (`OrekitStepHandler`). An error ends the propagation.
pub trait StepHandler {
    /// At the start, with the date where the propagation is to end.
    fn begin(&mut self, _start: &State, _target: Epoch) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error>;
    fn finish(&mut self, _end: &State) -> Result<(), Error> { Ok(()) }
}

/// Sees states at equal distances (`OrekitFixedStepHandler`).
pub trait FixedStepHandler {
    fn begin(&mut self, _start: &State, _target: Epoch, _seconds: f64) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, state: &State) -> Result<(), Error>;
    /// The last state, which need not be at such a distance.
    fn finish(&mut self, _end: &State) -> Result<(), Error> { Ok(()) }
}

impl<H: StepHandler + ?Sized> StepHandler for &mut H {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { (**self).begin(start, target) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { (**self).step(step) }
    fn finish(&mut self, end: &State) -> Result<(), Error> { (**self).finish(end) }
}

impl<H: FixedStepHandler + ?Sized> FixedStepHandler for &mut H {
    fn begin(&mut self, start: &State, target: Epoch, seconds: f64) -> Result<(), Error> { (**self).begin(start, target, seconds) }
    fn step(&mut self, state: &State) -> Result<(), Error> { (**self).step(state) }
    fn finish(&mut self, end: &State) -> Result<(), Error> { (**self).finish(end) }
}

/// A function that sees those states.
pub struct Each<F>(pub F);

impl<F: FnMut(&State)> FixedStepHandler for Each<F> {
    fn step(&mut self, state: &State) -> Result<(), Error> { (self.0)(state); Ok(()) }
}

/// Turns steps into states at equal distances from the start (`OrekitStepNormalizer`). A state goes on only when the next one, or the end, is known. Forward the
/// last one can be at the end itself, backward it cannot, as in Orekit (finding F393).
pub struct Every<H> { seconds: f64, handler: H, last: Option<State> }

impl<H: FixedStepHandler> Every<H> {
    /// The sign of the distance does not matter.
    pub fn new(seconds: f64, handler: H) -> Self { Self { seconds: seconds.abs(), handler, last: None } }
    pub fn into_inner(self) -> H { self.handler }
}

impl<H: FixedStepHandler> StepHandler for Every<H> {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> {
        self.last = None;
        self.handler.begin(start, target, self.seconds)
    }

    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        // what was handed on last stays, also where the handler or the step fails
        let last = match &mut self.last { Some(last) => last, none => none.insert(step.previous()?.clone()) };
        let (forward, end) = (step.forward(), step.current()?.date);
        let seconds = if forward { self.seconds } else { -self.seconds };
        let mut next = last.date.shifted(seconds);
        while forward != (next > end) {
            self.handler.step(last)?;
            *last = step.at(next)?;
            next = next.shifted(seconds);
        }
        Ok(())
    }

    fn finish(&mut self, end: &State) -> Result<(), Error> {
        // Orekit hands on nothing at all if there was no step
        if let Some(last) = &self.last { self.handler.step(last)?; }
        self.handler.finish(end)
    }
}

/// Which handler of [`Handlers`] is meant, also of those with derivatives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ticket(pub(crate) u64);

/// Several handlers, called in the order in which they were added (`StepHandlerMultiplexer`). They can also come and go on the way, if another handler that holds these does so: one that
/// is added then begins at the end of the latest step, and one that is removed finishes there.
#[derive(Default)]
pub struct Handlers<'h> { all: Vec<(Ticket, Box<dyn StepHandler + 'h>)>, next: u64, now: Option<(State, Epoch)> }

impl<'h> Handlers<'h> {
    pub fn new() -> Self { Self::default() }

    pub fn add(&mut self, handler: impl StepHandler + 'h) -> Result<Ticket, Error> {
        let (ticket, mut handler) = (Ticket(self.next), Box::new(handler));
        self.next += 1;
        let begun = self.now.as_ref().map_or(Ok(()), |(last, target)| handler.begin(last, *target));
        self.all.push((ticket, handler));
        begun.map(|()| ticket)
    }

    pub fn every(&mut self, seconds: f64, handler: impl FixedStepHandler + 'h) -> Result<Ticket, Error> { self.add(Every::new(seconds, handler)) }

    /// Removes one and leaves the others. Nothing happens if it is gone already.
    pub fn remove(&mut self, ticket: Ticket) -> Result<(), Error> {
        let Some(i) = self.all.iter().position(|h| h.0 == ticket) else { return Ok(()) };
        if let Some((last, _)) = &self.now { self.all[i].1.finish(last)?; }
        self.all.remove(i);
        Ok(())
    }

    pub fn clear(&mut self) -> Result<(), Error> {
        if let Some((last, _)) = &self.now { for (_, h) in &mut self.all { h.finish(last)?; } }
        self.all.clear();
        Ok(())
    }

    pub fn len(&self) -> usize { self.all.len() }
    pub fn is_empty(&self) -> bool { self.all.is_empty() }
}

impl StepHandler for Handlers<'_> {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> {
        self.now = Some((start.clone(), target));
        self.all.iter_mut().try_for_each(|h| h.1.begin(start, target))
    }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        if let Some(now) = &mut self.now { now.0 = step.current()?.clone(); }
        self.all.iter_mut().try_for_each(|h| h.1.step(step))
    }
    fn finish(&mut self, end: &State) -> Result<(), Error> {
        self.now = None;
        self.all.iter_mut().try_for_each(|h| h.1.finish(end))
    }
}

/// Keeps the states at the ends of all steps (`PropagationStepRecorder`).
#[derive(Debug, Default)]
pub struct Recorder { pub states: Vec<State>, /// Whether a new propagation adds to those that are there; otherwise it removes them.
    pub goes_on: bool }

impl StepHandler for Recorder {
    fn begin(&mut self, _: &State, _: Epoch) -> Result<(), Error> {
        if !self.goes_on { self.states.clear(); }
        Ok(())
    }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { self.states.push(step.current()?.clone()); Ok(()) }
}

/// A state that is worked out at most once.
#[derive(Default)]
pub(crate) struct Once(OnceCell<Result<State, Error>>);

impl Once {
    pub fn get(&self, find: impl FnOnce() -> Result<State, Error>) -> Result<&State, Error> { self.0.get_or_init(find).as_ref().map_err(Error::clone) }
}
