//! What goes along with a propagation with derivatives: detectors of events and what follows from these, as `FieldEventDetector` and `FieldEventHandler`.
use super::measures::{Interval, Live, Measure};
use super::steps::StepHandler;
use super::{Error, FieldLaw, FieldState};
use crate::frames::FieldTree;
use crate::math::scalar::Scalar;
use crate::propagation::events::Event as Rules;
use crate::propagation::Action;
use crate::time::FieldEpoch;

/// What goes along with one propagation. All of it is lent for the time of the propagation.
pub struct Along<'c, T: Scalar> { pub steps: Option<&'c mut (dyn StepHandler<T> + 'c)>, pub events: Option<Events<'c, T>> }

impl<T: Scalar> Default for Along<'_, T> { fn default() -> Self { Self { steps: None, events: None } } }

/// Detectors for one propagation and who hears of their events. Among events at the same date their order counts. They always start afresh, while those of Orekit remember the last event of the
/// propagation before (finding F19).
pub struct Events<'c, T: Scalar> { pub detectors: &'c [Detector<'c, T>], pub handler: &'c mut (dyn EventHandler<T> + 'c) }

/// A function of the state whose sign changes are events.
pub type Function<'d, T> = dyn Fn(&FieldTree<'_, T>, &FieldState<T>) -> Result<T, Error> + 'd;

/// What to watch, and how.
pub struct Detector<'d, T: Scalar> {
    pub measure: Measure<'d, T>,
    /// Longest interval between checks: a shorter excursion may be missed.
    pub interval: Interval<'d, T>,
    /// Accuracy of the date (s). Its derivatives go into those of the dates around an event.
    pub threshold: T,
    /// Most evaluations for one event.
    pub max_calls: u32,
}

/// An event of one of the detectors.
pub struct Event<'s, T> { pub detector: usize, pub state: &'s FieldState<T>, pub increasing: bool,
    /// The state where the propagation is. It is another one than `state` if the measure looks at shifted states.
    pub here: &'s FieldState<T>,
    /// Whether the propagation goes forward.
    pub forward: bool }

/// What to do after an event. An error ends the propagation.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // there is one at a time
pub enum Answer<T> {
    Continue,
    Stop,
    /// Looks for all events once more from here, since the detectors change, while the motion goes on as it was (`RESET_EVENTS`).
    LookAgain,
    /// Goes on from the same state, since the forces change.
    Restart,
    /// Goes on from this state.
    Reset(FieldState<T>),
}

/// Hears of events. A function of an [`Event`] can be one too.
pub trait EventHandler<T: Scalar> {
    /// At the start, for each detector, with the date where the propagation is to end.
    fn begin(&mut self, _detector: usize, _start: &FieldState<T>, _target: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }
    fn occurred(&mut self, event: &Event<T>) -> Result<Answer<T>, Error>;
    /// At the end, for each detector.
    fn finish(&mut self, _detector: usize, _end: &FieldState<T>) -> Result<(), Error> { Ok(()) }
}

impl<T: Scalar, F: FnMut(&Event<T>) -> Result<Answer<T>, Error>> EventHandler<T> for F {
    fn occurred(&mut self, event: &Event<T>) -> Result<Answer<T>, Error> { self(event) }
}

/// Detectors at work.
pub(super) struct Watch<'c, T: Scalar> { detectors: &'c [Detector<'c, T>], live: Vec<Live<'c, 'c, T>>, handler: Option<&'c mut (dyn EventHandler<T> + 'c)>, forward: bool,
    /// The law of attitude with its own detectors, which come first.
    law: Option<(&'c dyn FieldLaw<T>, &'c [Detector<'c, T>])> }

impl<T: Scalar> Detector<'_, T> {
    pub(super) fn rules(&self) -> Rules { Rules { max_check: f64::INFINITY, threshold: self.threshold.value(), max_calls: self.max_calls, action: Action::Continue } }
}

impl<'c, T: Scalar> Watch<'c, T> {
    pub fn new(events: Events<'c, T>, forward: bool) -> Self { Self::with(None, Some(events), forward) }
    /// Also with detectors of a law of attitude.
    pub fn with<'e: 'c>(law: Option<(&'c dyn FieldLaw<T>, &'c [Detector<'c, T>])>, events: Option<Events<'e, T>>, forward: bool) -> Self {
        let (detectors, handler): (&'c [Detector<'c, T>], Option<&'c mut (dyn EventHandler<T> + 'c)>) = match events { Some(Events { detectors, handler }) => (detectors, Some(handler)), None => (&[], None) };
        let live = law.iter().flat_map(|l| l.1).chain(detectors).map(|d| Live::new(&d.measure, forward)).collect();
        Self { detectors, live, handler, forward, law }
    }
    pub fn count(&self) -> usize { self.detectors.len() }
    fn own(&self) -> usize { self.law.map_or(0, |l| l.1.len()) }
    fn all(&self) -> impl Iterator<Item = &'c Detector<'c, T>> { self.law.into_iter().flat_map(|l| l.1).chain(self.detectors) }
    pub fn measure(&self, k: usize) -> &'c Measure<'c, T> { &self.detectors[k].measure }
    /// The rules of each detector, with its accuracy.
    pub fn events(&self) -> impl Iterator<Item = (Rules, T)> {
        self.all().map(|d| (d.rules(), d.threshold))
    }
    pub fn begin(&mut self, first: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> {
        if let Some((law, _)) = self.law { law.begin(first, target); }
        let Some(handler) = &mut self.handler else { return Ok(()) };
        (0..self.detectors.len()).try_for_each(|k| handler.begin(k, first, target))
    }
    pub fn value(&mut self, tree: &FieldTree<'_, T>, k: usize, state: &FieldState<T>) -> Result<T, Error> { self.live[k].value(tree, state) }
    pub fn interval(&self, tree: &FieldTree<'_, T>, k: usize, state: &FieldState<T>, forward: bool) -> Result<f64, Error> { self.all().nth(k).expect("one of them").interval.at(tree, state, forward) }
    /// Tells the handler. Gives what follows and, if that is another one, the state to go on from.
    pub fn occurred(&mut self, tree: &FieldTree<'_, T>, k: usize, state: &FieldState<T>, increasing: bool) -> Result<(Action, Option<FieldState<T>>), Error> {
        let (told, increasing) = self.live[k].told(state, increasing)?;
        if let Some((law, _)) = self.law && k < self.own() { return Ok((law.switched(tree, k, told.as_ref().unwrap_or(state), increasing)?, None)); }
        let k = k - self.own();
        let Some(handler) = &mut self.handler else { return Ok((Action::Continue, None)) };
        Ok(match handler.occurred(&Event { detector: k, state: told.as_ref().unwrap_or(state), here: state, increasing, forward: self.forward })? {
            Answer::Continue => (Action::Continue, None),
            Answer::Stop => (Action::Stop, None),
            Answer::LookAgain => (Action::LookAgain, None),
            Answer::Restart => (Action::ResetDerivatives, None),
            Answer::Reset(new) => (Action::ResetDerivatives, Some(new)),
        })
    }
    /// After a change of the motion. The target may lie in another direction from the new state.
    pub fn restart(&mut self, forward: bool) { for live in &mut self.live { live.restart(forward); } }
    pub fn finish(&mut self, end: &FieldState<T>) -> Result<(), Error> {
        let Some(handler) = &mut self.handler else { return Ok(()) };
        (0..self.detectors.len()).try_for_each(|k| handler.finish(k, end))
    }
}

/// What a handler was told, and its answer.
#[derive(Clone, Debug)]
pub struct Logged<T> { pub detector: usize, pub state: FieldState<T>, pub increasing: bool, pub answer: Answer<T> }

/// Writes down all events before they are handled further (`FieldEventsLogger`). It hears what the handler hears, so for a filtered measure the direction and state of the innermost one.
pub struct EventsLogger<'h, T: Scalar> { handler: &'h mut (dyn EventHandler<T> + 'h), pub events: Vec<Logged<T>> }

impl<'h, T: Scalar> EventsLogger<'h, T> { pub fn new(handler: &'h mut (dyn EventHandler<T> + 'h)) -> Self { Self { handler, events: Vec::new() } } }

impl<T: Scalar> EventHandler<T> for EventsLogger<'_, T> {
    fn begin(&mut self, detector: usize, start: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.handler.begin(detector, start, target) }
    fn occurred(&mut self, event: &Event<T>) -> Result<Answer<T>, Error> {
        let answer = self.handler.occurred(event)?;
        self.events.push(Logged { detector: event.detector, state: event.state.clone(), increasing: event.increasing, answer: answer.clone() });
        Ok(answer)
    }
    fn finish(&mut self, detector: usize, end: &FieldState<T>) -> Result<(), Error> { self.handler.finish(detector, end) }
}
