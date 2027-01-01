//! Detectors of events that go along with a propagation, and what their handler makes of the events: the counterpart of `EventDetector` and `EventHandler` in propagators.
use crate::errors::Error;
use super::common::Common;
use super::{State, no_event, nowhere};
use crate::events::{Detector, Effect, Lookout, Scene};
use crate::propagation::events::Lost;
use crate::propagation::Action;
use crate::time::Epoch;

/// Detectors for one propagation and who hears of their events. Among events at the same date their order counts, and they come before those of forces and impulses that belong to the propagator.
/// They always start afresh, while those of Orekit remember the last event of the propagation before (finding F19).
pub struct Events<'c> {
    /// What detectors look at besides the satellite. Attitudes come from the propagator, not from here.
    pub scene: &'c Scene<'c>,
    /// The handler decides what follows an event, and not their [`Response`](crate::events::Response).
    pub detectors: &'c [Detector],
    pub handler: &'c mut (dyn EventHandler + 'c),
}

impl<'c> Events<'c> {
    /// For a shorter time.
    pub(super) fn lent<'s>(self) -> Events<'s> where 'c: 's { Events { scene: self.scene, detectors: self.detectors, handler: self.handler } }
}

/// An event of one of the detectors. Filters tell the date, the state and the direction of the event that they pass on, as in Orekit.
pub struct Event<'s> { pub detector: usize, pub state: &'s State, pub increasing: bool,
    /// Whether the propagation goes forward.
    pub forward: bool }

/// What to do after an event. An error ends the propagation.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // there is one at a time
pub enum Answer {
    Continue,
    Stop,
    /// Looks for all events once more from here, since the detectors change, while the motion goes on as it was (`RESET_EVENTS`).
    LookAgain,
    /// Goes on from this state.
    Reset(State),
    /// Goes on from the state with a change, such as an impulse, or anew from the same state.
    Change(Effect),
}

/// Hears of events. A function of an [`Event`] can be one too.
pub trait EventHandler {
    /// At the start, for each detector, with the date where the propagation is to end.
    fn begin(&mut self, _detector: usize, _start: &State, _target: Epoch) -> Result<(), Error> { Ok(()) }
    fn occurred(&mut self, event: &Event) -> Result<Answer, Error>;
    /// At the end, for each detector.
    fn finish(&mut self, _detector: usize, _end: &State) -> Result<(), Error> { Ok(()) }
}

impl<F: FnMut(&Event) -> Result<Answer, Error>> EventHandler for F {
    fn occurred(&mut self, event: &Event) -> Result<Answer, Error> { self(event) }
}

/// Detectors at work.
pub(crate) struct Watch<'c> { pub look: Lookout<'c>, handler: &'c mut (dyn EventHandler + 'c), forward: bool,
    /// Hears of new states during an integration.
    changed: Option<&'c dyn Fn(&State)> }

impl<'c> Watch<'c> {
    pub(super) fn new(events: Events<'c>, common: &Common, first: &State, forward: bool) -> Result<Self, Error> {
        let Events { scene, detectors, handler } = events;
        let own = common.world.tree.for_events(common.frame).ok_or_else(|| Error::refused("detectors look at states in GCRF, TEME or the frame of a body only"))?;
        let look = Lookout::new(scene, detectors, own, first.orbit().is_some(), forward).map_err(Error::refused)?;
        Ok(Self { look, handler, forward, changed: None })
    }
    pub(super) fn telling(self, changed: &'c dyn Fn(&State)) -> Self { Self { changed: Some(changed), ..self } }

    pub fn begin(&mut self, first: &State, target: Epoch) -> Result<(), Error> {
        (0..self.look.len()).try_for_each(|k| {
            self.handler.begin(k, first, target)?;
            self.look.begin(first, target);
            self.look.broken().map_or(Ok(()), |date| Err(no_event(date)))
        })
    }

    /// An impulse of the forces, or another new state. Orekit then takes the numbers at that date for new ones as well, which undoes what an event at the same date has changed if the propagation goes back.
    pub fn tell(&self, new: &State) { if let Some(changed) = self.changed { changed(new); } }

    /// Tells the handler. Gives what follows and, if that is another one, the state to go on from.
    pub fn occurred(&mut self, k: usize, state: &State, increasing: bool) -> Result<(Action, Option<State>), Error> {
        let fails = || nowhere(state.date);
        let (told, increasing) = self.look.told(k, state, increasing).ok_or_else(fails)?;
        let new = match self.handler.occurred(&Event { detector: k, state: &told, increasing, forward: self.forward })? {
            Answer::Continue => return Ok((Action::Continue, None)),
            Answer::Stop => return Ok((Action::Stop, None)),
            Answer::LookAgain => return Ok((Action::LookAgain, None)),
            Answer::Change(Effect::Restart) => None,
            Answer::Reset(new) => Some(new),
            Answer::Change(Effect::Impulse { attitude: Some(law), .. }) if !self.look.fits(&law) => return Err(Error::refused("the law of an impulse can look at the Earth only in GCRF or TEME")),
            // an impulse is given where the detector sees the event, while other changes begin with what the filter tells
            Answer::Change(effect) => Some(self.look.changed(&effect, if let Effect::Add { .. } = effect { &told } else { state }).ok_or_else(fails)?),
        };
        if let Some(new) = &new { self.tell(new); }
        Ok((Action::ResetDerivatives, new))
    }

    pub fn finish(&mut self, end: &State) -> Result<(), Error> { (0..self.look.len()).try_for_each(|k| self.handler.finish(k, end)) }

    /// Why the search has ended.
    pub fn lost(&self, Lost(date): Lost<Epoch>) -> Error { no_event(self.look.broken().unwrap_or(date)) }
}
