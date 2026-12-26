//! Locating sign changes of functions of the state, following Hipparchus's `DetectorBasedEventState` for integration
//! steps and Orekit's `EventState` for analytical motion, so that events fall on the same instants. Both follow the
//! same steps and differ only in how they count time, which is what [`Clock`] describes.
use crate::math::roots::bracket_root;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};
use std::ops::{Div, Mul, Neg};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Continue,
    Stop,
    /// Restart from the event, because the forces change there.
    ResetDerivatives,
    /// The same, only if the function increases with time, or only if it decreases.
    ResetWhen { increasing: bool },
}

/// How to watch a function for sign changes.
#[derive(Clone, Copy, Debug)]
pub struct Event {
    /// Longest interval between checks (s): a shorter excursion may be missed.
    pub max_check: f64,
    /// Accuracy of the event time (s).
    pub threshold: f64,
    pub max_calls: u32,
    pub action: Action,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Occurrence<T = f64> { pub event: usize, pub t: T, pub increasing: bool }

/// A time as the search sees it: seconds from the start of an integration, or a date.
pub(crate) trait Clock: Copy + PartialEq {
    /// What lies between two times: seconds, which may have derivatives.
    type Span: Copy + Neg<Output = Self::Span> + Mul<f64, Output = Self::Span> + Div<f64, Output = Self::Span>;
    fn seconds(span: Self::Span) -> f64;
    fn is_before(self, other: Self) -> bool;
    fn since(self, other: Self) -> Self::Span;
    fn shifted(self, dt: Self::Span) -> Self;
    /// The next time that counts as different.
    fn next(self, forward: bool) -> Self;
    /// The interval given to the root finder for a search from `a` to `b`, whichever is the earlier.
    fn interval(a: Self, b: Self) -> (f64, f64);
    /// The time that stands for `x` in that interval.
    fn inside(a: Self, b: Self, x: f64) -> Self;
}

impl Clock for f64 {
    type Span = f64;
    fn seconds(span: f64) -> f64 { span }
    fn is_before(self, other: Self) -> bool { self < other }
    fn since(self, other: Self) -> f64 { self - other }
    fn shifted(self, dt: f64) -> Self { self + dt }
    fn next(self, forward: bool) -> Self { if forward { self.next_up() } else { self.next_down() } }
    fn interval(a: Self, b: Self) -> (f64, f64) { (a.min(b), a.max(b)) }
    fn inside(_: Self, _: Self, x: f64) -> Self { x }
}

impl Clock for Epoch {
    type Span = f64;
    fn seconds(span: f64) -> f64 { span }
    fn is_before(self, other: Self) -> bool { self < other }
    fn since(self, other: Self) -> f64 { Epoch::since(self, other) }
    fn shifted(self, dt: f64) -> Self { Epoch::shifted(self, dt) }
    fn next(self, forward: bool) -> Self { Epoch::shifted(self, if forward { f64::EPSILON / 2.0 } else { -f64::EPSILON / 2.0 }) }
    fn interval(a: Self, b: Self) -> (f64, f64) { let d = b.since(a); (d.min(0.0), d.max(0.0)) }
    /// Counted from the nearer end, so that both ends are reproduced exactly.
    fn inside(a: Self, b: Self, x: f64) -> Self {
        let d = b.since(a);
        if (d >= 0.0) == (x <= 0.5 * d) { a.shifted(x) } else { b.shifted(x - d) }
    }
}

/// Only the search for a root is without derivatives, and so are the shifts that it leads to.
impl<T: Scalar> Clock for FieldEpoch<T> {
    type Span = T;
    fn seconds(span: T) -> f64 { span.value() }
    fn is_before(self, other: Self) -> bool { FieldEpoch::is_before(&self, &other) }
    fn since(self, other: Self) -> T { FieldEpoch::since(&self, &other) }
    fn shifted(self, dt: T) -> Self { self.shifted_by(dt) }
    fn next(self, forward: bool) -> Self { FieldEpoch::shifted(&self, if forward { f64::EPSILON / 2.0 } else { -f64::EPSILON / 2.0 }) }
    fn interval(a: Self, b: Self) -> (f64, f64) { let d = Clock::since(b, a).value(); (d.min(0.0), d.max(0.0)) }
    fn inside(a: Self, b: Self, x: f64) -> Self {
        let d = Clock::since(b, a).value();
        if (d >= 0.0) == (x <= 0.5 * d) { FieldEpoch::shifted(&a, x) } else { FieldEpoch::shifted(&b, x - d) }
    }
}

/// A time and the state there.
pub(crate) type At<T, S> = (T, S);

/// The motion during a step, with the functions whose sign changes are wanted.
pub(crate) trait Track {
    type Time: Clock;
    type State: Clone;
    fn at(&mut self, t: Self::Time) -> At<Self::Time, Self::State>;
    /// The function of event number `event`.
    fn switch(&mut self, event: usize, at: &At<Self::Time, Self::State>) -> f64;
    /// The same, or another value of which only the sign is right, if that is quicker to find. The search needs true values
    /// only around events.
    fn sign(&mut self, _event: usize, _at: &At<Self::Time, Self::State>) -> Option<f64> { None }
    /// Longest interval to the next check of event number `event`, if it depends on the time.
    fn max_check(&mut self, _event: usize, _at: &At<Self::Time, Self::State>) -> Option<f64> { None }
    /// Whether the motion could not be computed somewhere, which ends the search.
    fn is_lost(&self) -> bool { false }
    /// What to do about an event that occurs, given what it asks for.
    fn respond(&mut self, _event: usize, _at: &At<Self::Time, Self::State>, _increasing: bool, action: Action) -> Action { action }
}

/// No root could be found before this time.
pub(crate) struct Lost<T>(pub T);

/// The next time to check on the way from `t` to `end`, or `None` if it is `end` itself.
pub(crate) fn next_check<T: Clock>(t: T, end: T, max_check: f64) -> Option<T> {
    let left = end.since(t);
    let n = ((T::seconds(left).abs() / max_check).ceil() as i32).max(1);
    (n > 1).then(|| t.shifted(left / n as f64))
}

/// Where one event function stands.
pub(crate) struct EventState<T: Clock> {
    event: Event,
    /// The accuracy, perhaps with derivatives.
    threshold: T::Span,
    forward: bool,
    /// The latest time asked for with its value, and whether that is the true one. Orekit remembers no earlier ones, which shows
    /// when the state changes at an event.
    last: Option<(T, f64, bool)>,
    /// Time and value already dealt with.
    t0: T, g0: f64, positive: bool,
    pending: Option<Pending<T>>,
    /// No event before this time, which is just after the previous one.
    earliest: Option<T>,
}

#[derive(Clone, Copy)]
struct Pending<T> { t: T, stop: T, after: (T, f64), increasing: bool }

impl<T: Clock<Span = f64>> EventState<T> {
    pub fn new(event: Event, forward: bool, start: T) -> Self { Self::with(event, event.threshold, forward, start) }
}

impl<T: Clock> EventState<T> {
    pub fn with(event: Event, threshold: T::Span, forward: bool, start: T) -> Self {
        Self { event, threshold, forward, last: None, t0: start, g0: f64::NAN, positive: true, pending: None, earliest: None }
    }

    fn g<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> f64 {
        match self.last {
            Some((t, g, true)) if t == at.0 => g,
            _ => { let g = track.switch(i, at); self.last = Some((at.0, g, true)); g }
        }
    }
    /// A value with the right sign.
    fn sign<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> f64 {
        if let Some((t, g, _)) = self.last && t == at.0 { return g; }
        let Some(g) = track.sign(i, at) else { return self.g(i, at, track) };
        self.last = Some((at.0, g, false));
        g
    }
    fn g_at(&mut self, i: usize, t: T, track: &mut impl Track<Time = T>) -> f64 {
        let at = track.at(t);
        self.g(i, &at, track)
    }
    fn before(&self, a: T, b: T) -> bool { if self.forward { a.is_before(b) } else { b.is_before(a) } }
    fn earlier(&self, a: T, b: T) -> T { if self.before(b, a) { b } else { a } }
    /// Shifts by the accuracy, never by more.
    fn nudge(&self, t: T) -> T {
        let d = self.threshold;
        let r = t.shifted(if self.forward { d } else { -d });
        if T::seconds(r.since(t)).abs() > self.event.threshold { r.next(!self.forward) } else { r }
    }

    /// Finds the sign at the start of the motion. Orekit never comes back from a function that stays zero.
    pub fn begin<S: Clone>(&mut self, i: usize, start: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> Result<(), Lost<T>> {
        const PATIENCE: u32 = 100_000;
        self.t0 = start.0;
        self.g0 = self.g(i, start, track);
        let mut calls = 0;
        while self.g0 == 0.0 {
            calls += 1;
            if calls > PATIENCE { return Err(Lost(start.0)); }
            let half = self.t0.shifted(self.threshold * if self.forward { 0.5 } else { -0.5 });
            self.t0 = if half == self.t0 { half.next(self.forward) } else { half };
            self.g0 = self.g_at(i, self.t0, track);
        }
        self.positive = self.g0 > 0.0;
        Ok(())
    }

    /// Looks for the first event between two states.
    fn search<S: Clone>(&mut self, i: usize, from: &At<T, S>, to: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> Result<bool, Lost<T>> {
        self.pending = None;
        if T::seconds(to.0.since(self.t0)).abs() < self.event.threshold { return Ok(false); }
        let mut a = (self.t0, self.g0);
        let mut last = from.clone();
        loop {
            let next = next_check(last.0, to.0, track.max_check(i, &last).unwrap_or(self.event.max_check));
            let here = next.map_or_else(|| to.clone(), |t| track.at(t));
            let b = (here.0, self.sign(i, &here, track));
            if b.1 == 0.0 || self.positive != (b.1 > 0.0) {
                if self.locate(i, a, b, track)? { return Ok(true); }
            } else { a = b; }
            if next.is_none() { return Ok(false); }
            // At an apside the interval may be zero and the shift may round away (F335).
            if here.0 == last.0 { return Err(Lost(last.0)); }
            last = here;
        }
    }

    /// Locates a crossing between `a` and `b`, of whose values only the signs count; false if the function only touches zero.
    fn locate(&mut self, i: usize, a: (T, f64), b: (T, f64), track: &mut impl Track<Time = T>) -> Result<bool, Lost<T>> {
        // the reference gives up as well if the function is not a number here
        if !(a.1 == 0.0 || b.1 == 0.0 || a.1 > 0.0 && b.1 < 0.0 || a.1 < 0.0 && b.1 > 0.0) { return Err(Lost(b.0)); }
        let (mut at, mut before, mut after) = (a, a, (a.0, 0.0));
        if a.0 == b.0 {
            after.0 = self.nudge(a.0);
            after.1 = self.g_at(i, after.0, track);
        } else if a.1 != 0.0 && b.1 == 0.0 {
            before = b;
            after.0 = self.nudge(b.0);
            after.1 = self.g_at(i, after.0, track);
        } else if a.1 != 0.0 {
            // the function may differ slightly from the value seen before a restart
            let again = self.g_at(i, a.0, track);
            if (a.1 > 0.0) != (again > 0.0) {
                let t = self.earlier(self.nudge(a.0), b.0);
                let next = (t, self.g_at(i, t, track));
                if (next.1 > 0.0) == self.positive { at = next; } else { (before, after) = ((a.0, again), next); }
            }
        }
        while (after.1 == 0.0 || (after.1 > 0.0) == self.positive) && self.before(after.0, b.0) {
            if track.is_lost() { return Err(Lost(at.0)); }
            if at.1 == 0.0 {
                before = at;
                after.0 = self.earlier(self.nudge(at.0), b.0);
                after.1 = self.g_at(i, after.0, track);
            } else {
                let (low, high) = T::interval(at.0, b.0);
                let (accuracy, calls) = (self.event.threshold, self.event.max_calls);
                let (left, right) = bracket_root(|x| self.g_at(i, T::inside(at.0, b.0, x), track), low, high, accuracy, calls).ok_or(Lost(b.0))?;
                let [left, right] = [left, right].map(|(x, g)| (T::inside(at.0, b.0, x), g));
                (before, after) = if self.forward { (left, right) } else { (right, left) };
            }
            if before.0 == after.0 {
                after.0 = after.0.next(self.forward);
                after.1 = self.g_at(i, after.0, track);
            }
            at = after;
        }
        if after.1 == 0.0 || (after.1 > 0.0) == self.positive { return Ok(false); }
        // here too the reference gives up
        if before.1.is_nan() { return Err(Lost(before.0)); }
        self.pending = Some(Pending { t: before.0, stop: if before.1 == 0.0 { before.0 } else { after.0 }, after, increasing: !self.positive });
        Ok(true)
    }

    /// Moves past a state reached by another event; true if this event turns out to come first.
    fn advance<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> Result<bool, Lost<T>> {
        let mut first = false;
        if !self.earliest.is_some_and(|e| self.before(at.0, e)) {
            let g = self.sign(i, at, track);
            if (g > 0.0) == self.positive { self.g0 = g; } else {
                let old = self.pending.map(|p| p.t);
                first = self.locate(i, (self.t0, self.g0), (at.0, g), track)? && old != self.pending.map(|p| p.t);
            }
        }
        if !first { self.t0 = at.0; }
        Ok(first)
    }
}

// The events to come form a binary heap, the first one at the root. Java's PriorityQueue moves them in the same way,
// which decides between events at the same time.

fn sooner<T: Clock>(a: usize, b: usize, states: &[EventState<T>]) -> bool {
    states[a].pending.zip(states[b].pending).is_some_and(|(p, q)| states[a].before(p.t, q.t))
}

fn push<T: Clock>(heap: &mut Vec<usize>, event: usize, states: &[EventState<T>]) {
    heap.push(event);
    let last = heap.len() - 1;
    rise(heap, last, states);
}

fn rise<T: Clock>(heap: &mut [usize], mut k: usize, states: &[EventState<T>]) {
    while k > 0 && sooner(heap[k], heap[(k - 1) / 2], states) {
        heap.swap(k, (k - 1) / 2);
        k = (k - 1) / 2;
    }
}

/// Removes the event at place `k`; the last one takes its place and sinks or rises.
fn take<T: Clock>(heap: &mut Vec<usize>, k: usize, states: &[EventState<T>]) -> usize {
    let event = heap.swap_remove(k);
    let mut at = k;
    while 2 * at + 1 < heap.len() {
        let (left, right) = (2 * at + 1, 2 * at + 2);
        let child = if right < heap.len() && sooner(heap[right], heap[left], states) { right } else { left };
        if !sooner(heap[child], heap[at], states) { break; }
        heap.swap(at, child);
        at = child;
    }
    if at == k && k < heap.len() { rise(heap, k, states); }
    event
}

/// Handles all events within a step, in order of time. Returns the state to go on from if one of them interrupts it.
#[allow(clippy::type_complexity)]
pub(crate) fn walk<T: Clock, S: Clone>(states: &mut [EventState<T>], mut from: At<T, S>, to: At<T, S>, track: &mut impl Track<Time = T, State = S>,
    occurred: &mut Vec<Occurrence<T>>) -> Result<Option<(Action, At<T, S>)>, Lost<T>> {
    /// So often one event can come before another without that any occurs. Orekit goes on for ever if two at the same date differ in their derivatives (finding NEW-4).
    const TURNS: u32 = 100_000;
    let mut turns = 0;
    let mut queue = Vec::new();
    for i in 0..states.len() { if states[i].search(i, &from, &to, track)? { push(&mut queue, i, states); } }
    loop {
        'events: while !queue.is_empty() {
            if track.is_lost() { return Err(Lost(from.0)); }
            let current = take(&mut queue, 0, states);
            let pending = states[current].pending.unwrap();
            let at = track.at(pending.t);
            for i in 0..states.len() {
                if i != current && states[i].advance(i, &at, track)? {
                    if let Some(k) = queue.iter().position(|&q| q == i) { take(&mut queue, k, states); }
                    push(&mut queue, i, states);
                    push(&mut queue, current, states);
                    turns += 1;
                    if turns > TURNS { return Err(Lost(at.0)); }
                    continue 'events;
                }
            }
            turns = 0;
            let s = &mut states[current];
            let increasing = pending.increasing == s.forward;
            occurred.push(Occurrence { event: current, t: at.0, increasing });
            (s.pending, s.earliest) = (None, Some(pending.after.0));
            ((s.t0, s.g0), s.positive) = (pending.after, pending.increasing);
            match track.respond(current, &at, increasing, s.event.action) {
                Action::Stop => return Ok(Some((Action::Stop, track.at(pending.stop)))),
                Action::ResetDerivatives => return Ok(Some((Action::ResetDerivatives, at))),
                Action::ResetWhen { increasing: wanted } if wanted == increasing => return Ok(Some((Action::ResetDerivatives, at))),
                Action::Continue | Action::ResetWhen { .. } => {}
            }
            from = at;
            if states[current].search(current, &from, &to, track)? { push(&mut queue, current, states); }
        }
        for i in 0..states.len() { if states[i].advance(i, &to, track)? { push(&mut queue, i, states); } }
        if queue.is_empty() { return Ok(None); }
    }
}
