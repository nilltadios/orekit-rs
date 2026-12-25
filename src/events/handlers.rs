//! Handlers for propagations that return a list of events. Choose the response before the search and collect
//! the events of interest afterwards, in the order in which the propagator met them.
use super::{Change, Found, Response};
use crate::propagation::Action;
use crate::time::Epoch;

/// EventsLogger and RecordAndContinue. A stop marker gives the final date, not another occurrence.
#[derive(Default, Debug, Clone)]
pub struct EventsLogger { events: Vec<Found> }

impl EventsLogger {
    /// Append the occurrences, possibly from several searches.
    pub fn record(&mut self, found: &[Found]) {
        self.events.extend(found.iter().copied().filter(|e| e.change != Change::Stopped));
    }

    pub fn events(&self) -> &[Found] { &self.events }
    pub fn clear(&mut self) { self.events.clear(); }

    /// CountAndContinue or CountingHandler, including the wrap of a Java int.
    pub fn count(&self, start: i32, keep: impl Fn(&Found) -> bool) -> i32 {
        self.events.iter().filter(|e| keep(e)).fold(start, |n, _| n.wrapping_add(1))
    }

    /// RecallLastOccurrence. None means the initial infinity: past going forward, future going backward.
    pub fn last(&self, satellite: usize, detector: usize) -> Option<Epoch> {
        self.events.iter().rev().find(|e| e.satellite == satellite && e.detector == detector).map(|e| e.date)
    }
}

impl Response {
    /// EventMultipleHandler for the actions supported here. Stopping takes precedence over restarting.
    pub fn together(handlers: &[Self]) -> Self {
        let stops = |up| handlers.iter().any(|h| h.to(up) == Action::Stop);
        let restart = |up| handlers.iter().any(|h| h.to(up) == Action::ResetDerivatives);
        match (stops(true), stops(false)) {
            (true, true) => Self::Stop,
            (true, false) if restart(false) => Self::StopIncreasingElseRestart,
            (false, true) if restart(true) => Self::StopDecreasingElseRestart,
            (true, false) => Self::StopIncreasing,
            (false, true) => Self::StopDecreasing,
            _ if restart(true) || restart(false) => Self::Restart,
            _ => Self::Continue,
        }
    }
}
