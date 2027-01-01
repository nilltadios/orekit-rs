//! Mean elements on their way past events, which may change the state or stop the propagation, and with other equations beside them.
use super::osculating::{converted, Orbit, SEARCH};
use super::{first, points_of, Auxiliary, Motion, Partials, State};
use crate::analytical::flight;
use crate::events::{Effect, Watching};
use crate::orbits::{self, Anomaly};
use crate::propagation::observed::{Flow, Host};
use crate::propagation::{Action, Event, Failure, Occurrence, Outcome, Parameter, Problem, Recording, Step, Variables};
use crate::time::Epoch;
use std::cell::RefCell;
use std::collections::VecDeque;

/// Detectors that look for events, and for each of them what happens where it would stop the propagation, which goes on then; `None` lets it stop.
/// They see states of the kind that is wanted. As in Orekit, the short-period terms are no longer updated once an event has changed an osculating state (F342 in
/// docs/UPSTREAM-FINDINGS.md).
pub struct Watched<'w, 'a> { pub watching: &'w mut Watching<'a>, pub effects: &'w [Option<Effect>] }

/// Gets a date, the mean elements with the mass and the numbers of its own that follow them. Gives what it adds to the rates of the mean elements and the mass, and the rates of its own
/// numbers.
pub type Equations<'e, const N: usize> = dyn FnMut(Epoch, &[f64; N]) -> [f64; N] + 'e;

const ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);

pub(super) struct Course<'c, 'e, 'a, const N: usize> { motion: &'c mut Motion<'a, 'a>, watched: Option<Watched<'c, 'a>>, equations: Option<&'c mut Equations<'e, N>>,
    /// The latest time that detectors asked for, with the elements and the position and velocity there.
    latest: Option<(f64, [State; 2])>,
    /// Whether there was no orbit somewhere, or no mass.
    pub(super) lost: bool,
    /// Whether short-period terms are missing for a new state.
    lacks_terms: bool,
    /// The states of the kind that is wanted, made at the dates that are wanted: an event that changes the state changes the terms too, also for the step before it, which Orekit has shown by then.
    shown: Option<(&'c [Epoch], &'c RefCell<VecDeque<State>>)>,
    /// Keeps the steps.
    pub(super) recording: Option<Recording<N>>,
    /// How the latest rates change with the elements and with these parameters, for matrices beside the motion.
    pub(super) flow: Option<(&'c [Parameter], Partials)> }

impl<'c, 'e, 'a, const N: usize> Course<'c, 'e, 'a, N> {
    pub fn new(motion: &'c mut Motion<'a, 'a>, mut watched: Option<Watched<'c, 'a>>, equations: Option<&'c mut Equations<'e, N>>, end: f64) -> Self {
        if let Some(w) = &mut watched {
            w.watching.begin(motion.averaged.mu(), motion.start, end >= 0.0);
            w.watching.until(end);
        }
        Self { motion, watched, equations, latest: None, lost: false, lacks_terms: false, shown: None, recording: None, flow: None }
    }

    /// Leaves the states at the wanted dates there, one after the other.
    pub fn showing(mut self, wanted: &'c [Epoch], shown: &'c RefCell<VecDeque<State>>) -> Self { self.shown = Some((wanted, shown)); self }

    pub fn finish(self, done: Result<Outcome<N>, Failure>) -> Result<Outcome<N>, Failure> {
        let done = done?;
        if self.lost || self.watched.as_ref().is_some_and(|w| w.watching.broken()) { return Err(Failure::Singular); }
        if let Some(w) = self.watched { w.watching.end(done.t); }
        Ok(done)
    }

    /// Elements of the kind that is wanted, and position and velocity, each with the mass.
    fn states(&mut self, t: f64, y: &[f64; N]) -> Option<[State; 2]> {
        if let Some((_, states)) = self.latest.filter(|l| l.0 == t) { return Some(states); }
        let mean = first(y);
        let elements = self.motion.short.as_ref().map_or(mean, |s| s.borrow().add_to(self.motion.start.shifted(t), &mean));
        let there = if mean[6] > 0.0 && [&mean, &elements].iter().all(|e| Auxiliary::of(e).is_elliptic()) { ELEMENTS.to_cartesian(&elements, self.motion.averaged.mu()).ok() } else { None };
        self.lost |= there.is_none();
        self.latest = Some((t, [elements, there?]));
        self.latest.map(|l| l.1)
    }

    /// Something that a detector says about a state, which comes with its semi-major axis.
    fn ask<T>(&mut self, t: f64, y: &[f64; N], of: impl FnOnce(&mut Watching<'a>, &State, Option<f64>) -> T) -> Option<T> {
        let [elements, there] = self.states(t, y)?;
        self.watched.as_mut().map(|w| of(w.watching, &there, Some(elements[0])))
    }

    /// Time and state after an event.
    fn changed(&mut self, t: f64, effect: &Effect, y: &[f64; N]) -> Option<(f64, [f64; N])> {
        let mut y = *y;
        if let Effect::Restart = effect { return Some((t, y)); }
        let (start, [elements, there]) = (self.motion.start, self.states(t, &y)?);
        let [a, ex, ey, hx, hy, longitude, mass] = elements;
        let orbit = orbits::Orbit::new(ELEMENTS, [a, ex, ey, hx, hy, longitude], self.motion.averaged.mu()).ok()?;
        let new = self.watched.as_mut()?.watching.changed(effect, t, &there, orbit, mass)?;
        y[..7].copy_from_slice(&self.mean(&new)?);
        Some((new.date.since(start), y))
    }

    /// The mean elements for a new state of the kind that is wanted.
    fn mean(&mut self, new: &flight::State) -> Option<State> {
        let mut orbit = Orbit::of(&new.orbit)?;
        if let Some(terms) = &self.motion.short {
            let averaged = &mut self.motion.averaged;
            let reach = averaged.reach();
            orbit = converted(averaged, new.date, orbit, new.mass, SEARCH)?.through(new.orbit.variables, averaged.mu()).as_ref().and_then(Orbit::of)?;
            averaged.keep_reach(reach);
            self.lacks_terms = !terms.borrow_mut().keep(averaged.tesseral.as_ref());
            if self.lacks_terms { return None; }
        }
        Some(orbit.state(new.mass))
    }
}

impl Host<7> for Course<'_, '_, '_, 7> {
    fn noted(&mut self, t: f64) { if let Some(r) = &mut self.recording { r.event(t); } }
    fn adopt(&mut self, new: &crate::propagator::State) -> Option<State> { self.mean(&flight::State { date: new.date, orbit: *new.orbit()?, mass: new.mass }) }
    fn resumed(&mut self, t: f64, y: &State) {
        if let Some(r) = &mut self.recording { r.cut(); }
        self.latest = None;
        self.lost |= self.states(t, y).is_none();
    }
    fn is_over(&self) -> bool { self.lost }
    fn lacks_terms(&self) -> bool { self.lacks_terms }
    fn flow(&self) -> Option<Flow<'_>> { self.flow.as_ref().map(|(_, now)| Flow::Elements { factor: &now.elements, columns: &now.parameters }) }
}

impl<const N: usize> Problem<N> for Course<'_, '_, '_, N> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.lost |= y[6] <= 0.0;
        if self.lost { return [f64::NAN; N]; }
        let Some(equations) = &mut self.equations else {
            let slope = self.motion.slope(t, y);
            if let Some((parameters, latest)) = &mut self.flow {
                *latest = self.motion.averaged.partials(self.motion.start.shifted(t), &first(y), parameters);
                self.lost |= latest.elements[0][0].is_nan();
            }
            return slope;
        };
        let date = self.motion.start.shifted(t);
        let rates = self.motion.averaged.rates(date, &first(y));
        let mut slope = equations(date, y);
        for (s, r) in slope.iter_mut().zip(rates) { *s += r; }
        slope
    }
    fn every_point(&self) -> bool { Problem::<N>::every_point(self.motion) }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.motion.doubts(y) }
    fn whole(&self) -> bool { self.equations.is_some() }
    /// Events that come after a detector failed are none in Orekit either.
    fn is_lost(&self) -> bool { self.lost || self.watched.as_ref().is_some_and(|w| w.watching.broken()) }
    fn stepped(&mut self, step: &mut Step<N>) {
        self.latest = None;
        if self.motion.short.is_none() { return; }
        let points = points_of(step, self.motion.averaged.forces.grid, self);
        self.lost |= !self.motion.renew(&points);
    }
    fn events(&self) -> Vec<Event> { self.watched.iter().flat_map(|w| w.watching.events()).collect() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.ask(t, y, |w, there, a| w.switch(event, t, there, a)).unwrap_or(f64::NAN) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.ask(t, y, |w, there, a| w.sign(event, t, there, a))? }
    /// Without an orbit the propagation fails, so there is nothing more to look for.
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> {
        let Some([elements, there]) = self.states(t, y) else { return Some(f64::INFINITY) };
        self.watched.as_mut().map(|w| w.watching.max_check(event, t, &there, Some(elements[0]), ELEMENTS, &elements))
    }
    fn tells(&self) -> bool { self.shown.is_some() }
    fn wanted(&mut self, i: usize, _: f64, y: &[f64; N], _: impl FnOnce() -> [f64; N]) {
        let (Some((wanted, shown)), mean) = (self.shown, first(y)) else { return };
        shown.borrow_mut().push_back(self.motion.short.as_ref().map_or(mean, |s| s.borrow().add_to(wanted[i], &mean)));
    }
    fn respond(&mut self, event: &Occurrence, _: &[f64; N], action: Action) -> Action {
        if let Some(r) = &mut self.recording { r.event(event.t); }
        let Some(w) = &mut self.watched else { return action };
        let action = w.watching.respond(event.event, event.t, event.increasing);
        if action != Action::Stop || w.effects[event.event].is_none() { return action; }
        w.watching.go_on();
        Action::ResetDerivatives
    }
    fn accepted(&mut self, step: &mut Step<N>) {
        let Some(mut recording) = self.recording.take() else { return };
        recording.accept(step, self);
        self.recording = Some(recording);
    }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        if let Some(r) = &mut self.recording { r.cut(); }
        let effect = self.watched.as_ref().and_then(|w| w.effects[event.event]);
        let new = effect.and_then(|e| self.changed(event.t, &e, y));
        self.latest = None;
        if let Some(w) = &mut self.watched { w.watching.restart(new.map_or(event.t, |n| n.0)); }
        // detectors look at the new state at once
        let new = new.filter(|(t, y)| self.states(*t, y).is_some());
        self.lost |= new.is_none();
        new.unwrap_or((event.t, [f64::NAN; N]))
    }
}
