//! Propagators by formula with impulses of their own, which every propagation gives and undoes: what Orekit has when detectors stay with a propagator.
use crate::errors::Error;
use super::{Along, Analytical, Answer, Bounded, Event, EventHandler, Events, Harvester, Propagator, Provided, State, StepHandler, Wanted, World};
use crate::analytical::flight::Flight;
use crate::attitude::Law;
use crate::events::{Detector, Scene, Watch};
use crate::frames::Frame;
use crate::propagation::Action;
use crate::time::Epoch;

/// Its events come before those of the detectors that a propagation brings. If there are such ones, all look at the scene that comes with them.
pub struct Impelled<'a> {
    pub flight: Analytical<'a, Flight>,
    /// What the detectors look at.
    pub scene: Scene<'a>,
    /// Where each happens, and what it does there.
    pub impulses: Vec<Watch>,
}

/// Hears of all events, and tells those of others to their handler.
struct Both<'h> { own: &'h [Watch], others: Option<&'h mut dyn EventHandler> }

impl Both<'_> {
    fn tell(&mut self, detector: usize, tell: impl FnOnce(&mut dyn EventHandler, usize) -> Result<(), Error>) -> Result<(), Error> {
        match (detector.checked_sub(self.own.len()), &mut self.others) { (Some(k), Some(handler)) => tell(&mut **handler, k), _ => Ok(()) }
    }
}

impl EventHandler for Both<'_> {
    fn begin(&mut self, detector: usize, start: &State, target: Epoch) -> Result<(), Error> { self.tell(detector, |handler, k| handler.begin(k, start, target)) }
    fn finish(&mut self, detector: usize, end: &State) -> Result<(), Error> { self.tell(detector, |handler, k| handler.finish(k, end)) }
    fn occurred(&mut self, event: &Event) -> Result<Answer, Error> {
        match self.own.get(event.detector) {
            Some(w) if w.detector.response.to(event.increasing) == Action::Continue => Ok(Answer::Continue),
            Some(w) => Ok(w.effect.map_or(Answer::Stop, Answer::Change)),
            None => self.others.as_mut().map_or(Ok(Answer::Continue), |handler| handler.occurred(&Event { detector: event.detector - self.own.len(), ..*event })),
        }
    }
}

impl<'a> Propagator<'a> for Impelled<'a> {
    fn world(&self) -> World<'a> { self.flight.world() }
    fn frame(&self) -> Frame { self.flight.frame() }
    fn law(&self) -> &Law { self.flight.law() }
    fn set_law(&mut self, law: Law) { self.flight.set_law(law); }
    fn initial(&self) -> Result<State, Error> { self.flight.initial() }
    fn reset(&mut self, state: &State) -> Result<(), Error> { self.flight.reset(state) }
    fn start(&self) -> Option<Epoch> { self.flight.start() }
    fn provided(&self) -> &[Provided<'a>] { self.flight.provided() }
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> { self.flight.provide(new) }
    fn withdraw(&mut self, name: &str) { self.flight.withdraw(name); }
    /// As in Orekit, those of the motion from the last initial state, in which the impulses do not count.
    fn matrices(&mut self, wanted: Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { self.flight.matrices(wanted) }
    fn reset_from(&mut self, state: &State, forward: bool) -> Result<(), Error> { self.flight.reset_from(state, forward) }
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error> {
        let Along { steps, events, keep } = along;
        // for as long as the detectors are at work
        let (steps, events) = (steps.map(|handler| handler as &mut dyn StepHandler), events.map(Events::lent));
        let (scene, others, handler) = match events { Some(e) => (e.scene, e.detectors, Some(e.handler)), None => (&self.scene, &[][..], None) };
        let detectors: Vec<Detector> = self.impulses.iter().map(|w| &w.detector).chain(others).cloned().collect();
        let mut all = Both { own: &self.impulses, others: handler };
        self.flight.run(start, target, Along { steps, events: Some(Events { scene, detectors: &detectors, handler: &mut all }), keep })
    }
    /// Without the impulses but with what they have changed so far.
    fn ephemeris(&self) -> Result<Box<dyn Bounded<'a> + 'a>, Error> { self.flight.ephemeris() }
}
