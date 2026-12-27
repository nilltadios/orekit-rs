//! What can look at a propagation with derivatives step by step: the counterpart of the classes with `Field` in `propagation.sampling`.
use super::{Error, FieldState};
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use crate::time::{Dated, FieldEpoch};

/// A step of a propagation, or a part of one between two events.
pub trait Step<T: Scalar> {
    /// The states at its ends are made when they are asked for, which can fail.
    fn previous(&self) -> Result<&FieldState<T>, Error>;
    fn current(&self) -> Result<&FieldState<T>, Error>;
    fn forward(&self) -> bool;
    /// The state at a date in the step.
    fn at(&self, date: &FieldEpoch<T>) -> Result<FieldState<T>, Error>;
}

/// Sees every step (`FieldOrekitStepHandler`). An error ends the propagation.
pub trait StepHandler<T: Scalar> {
    /// At the start, with the date where the propagation is to end.
    fn begin(&mut self, _start: &FieldState<T>, _target: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error>;
    fn finish(&mut self, _end: &FieldState<T>) -> Result<(), Error> { Ok(()) }
    /// The last step of an integration, followed by the end. Several handlers hear of both one after the other.
    fn last(&mut self, step: &dyn Step<T>) -> Result<(), Error> { self.step(step)?; self.finish(step.current()?) }
}

/// Sees states at equal distances (`FieldOrekitFixedStepHandler`).
pub trait FixedStepHandler<T: Scalar> {
    fn begin(&mut self, _start: &FieldState<T>, _target: &FieldEpoch<T>, _seconds: T) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, state: &FieldState<T>) -> Result<(), Error>;
    /// The last state, which need not be at such a distance.
    fn finish(&mut self, _end: &FieldState<T>) -> Result<(), Error> { Ok(()) }
}

impl<T: Scalar, H: StepHandler<T> + ?Sized> StepHandler<T> for &mut H {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { (**self).begin(start, target) }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> { (**self).step(step) }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { (**self).finish(end) }
    fn last(&mut self, step: &dyn Step<T>) -> Result<(), Error> { (**self).last(step) }
}

impl<T: Scalar, H: FixedStepHandler<T> + ?Sized> FixedStepHandler<T> for &mut H {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>, seconds: T) -> Result<(), Error> { (**self).begin(start, target, seconds) }
    fn step(&mut self, state: &FieldState<T>) -> Result<(), Error> { (**self).step(state) }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { (**self).finish(end) }
}

/// Turns steps into states at equal distances from the start (`FieldOrekitStepNormalizer`), which can have derivatives. A state goes on only when the next one, or the end, is known.
pub struct Every<T, H> { seconds: T, handler: H, last: Option<FieldState<T>> }

impl<T: Scalar, H: FixedStepHandler<T>> Every<T, H> {
    /// The sign of the distance does not matter.
    pub fn new(seconds: T, handler: H) -> Self { Self { seconds: Real::abs(seconds), handler, last: None } }
    pub fn into_inner(self) -> H { self.handler }
}

impl<T: Scalar, H: FixedStepHandler<T>> StepHandler<T> for Every<T, H> {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> {
        self.last = None;
        self.handler.begin(start, target, self.seconds)
    }

    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> {
        let last = match &mut self.last { Some(last) => last, none => none.insert(step.previous()?.clone()) };
        let (forward, end) = (step.forward(), step.current()?.at());
        let seconds = if forward { self.seconds } else { self.seconds * -1.0 };
        let mut next = last.at().shifted_by(seconds);
        while forward != next.is_after(&end) {
            self.handler.step(last)?;
            *last = step.at(&next)?;
            next = next.shifted_by(seconds);
        }
        Ok(())
    }

    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> {
        if let Some(last) = &self.last { self.handler.step(last)?; }
        self.handler.finish(end)
    }
}

/// Several handlers, called in their order (`FieldStepHandlerMultiplexer`). They are lent for a whole propagation, so none can come or go on the way.
pub struct Handlers<'h, T>(pub Vec<Box<dyn StepHandler<T> + 'h>>);

impl<T: Scalar> StepHandler<T> for Handlers<'_, T> {
    fn begin(&mut self, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.0.iter_mut().try_for_each(|h| h.begin(start, target)) }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> { self.0.iter_mut().try_for_each(|h| h.step(step)) }
    fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> { self.0.iter_mut().try_for_each(|h| h.finish(end)) }
    fn last(&mut self, step: &dyn Step<T>) -> Result<(), Error> { self.0.iter_mut().try_for_each(|h| h.last(step)) }
}

/// Keeps the states at the ends of all steps (`FieldPropagationStepRecorder`).
#[derive(Debug)]
pub struct Recorder<T> { pub states: Vec<FieldState<T>>, /// Whether a new propagation adds to those that are there; otherwise it removes them.
    pub goes_on: bool }

impl<T> Default for Recorder<T> { fn default() -> Self { Self { states: Vec::new(), goes_on: false } } }

impl<T: Scalar> StepHandler<T> for Recorder<T> {
    fn begin(&mut self, _: &FieldState<T>, _: &FieldEpoch<T>) -> Result<(), Error> {
        if !self.goes_on { self.states.clear(); }
        Ok(())
    }
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> { self.states.push(step.current()?.clone()); Ok(()) }
}
