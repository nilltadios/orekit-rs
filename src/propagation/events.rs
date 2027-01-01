//! Locating sign changes of functions of the state, following Hipparchus's `DetectorBasedEventState` for integration
//! steps and Orekit's `EventState` for analytical motion, so that events fall on the same instants. Both follow the
//! same steps and differ only in how they count time, which is what [`Clock`] describes.
use crate::errors::{Error, Hipparchus, Message, Orekit, Part, HIPPARCHUS};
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
    /// All events after this one are looked for once more, since the functions change there while the motion goes on (`RESET_EVENTS`).
    LookAgain,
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
    /// What functions of the state give: numbers, which may have derivatives where the search for a root has them.
    type Value: Copy;
    fn seconds(span: Self::Span) -> f64;
    fn number(g: Self::Value) -> f64;
    /// Whether nothing is left of a value, not even a derivative.
    fn is_zero(g: Self::Value) -> bool;
    /// Whether no time passes from one to the other.
    fn is_at(self, other: Self) -> bool { self == other }
    fn is_before(self, other: Self) -> bool;
    fn since(self, other: Self) -> Self::Span;
    fn shifted(self, dt: Self::Span) -> Self;
    /// The next time that counts as different.
    fn next(self, forward: bool) -> Self;
    /// Two times around a root between `a` and `b`, whichever is the earlier, with the values there; the earlier one first.
    fn bracket(a: Self, b: Self, f: impl FnMut(Self) -> Self::Value, accuracy: Self::Span, calls: u32) -> Option<[(Self, Self::Value); 2]>;
    /// Whether a state of this time is one for an event at another time.
    fn serves(self, event: Self) -> bool;
    /// The message where no root is found, and the time in it.
    const NO_ROOT: Message;
    fn part(self) -> Part;
}

impl Clock for f64 {
    type Span = f64;
    type Value = f64;
    fn seconds(span: f64) -> f64 { span }
    fn number(g: f64) -> f64 { g }
    fn is_zero(g: f64) -> bool { g == 0.0 }
    fn is_before(self, other: Self) -> bool { self < other }
    fn since(self, other: Self) -> f64 { self - other }
    fn shifted(self, dt: f64) -> Self { self + dt }
    fn next(self, forward: bool) -> Self { if forward { self.next_up() } else { self.next_down() } }
    fn bracket(a: Self, b: Self, f: impl FnMut(Self) -> f64, accuracy: f64, calls: u32) -> Option<[(Self, f64); 2]> { bracket_root(f, a.min(b), a.max(b), accuracy, calls).map(|(a, b)| [a, b]) }
    const NO_ROOT: Message = Message::Hipparchus(Hipparchus::FindRoot);
    fn part(self) -> Part { self.into() }
    fn serves(self, event: Self) -> bool { (self - event).abs() <= self.abs().next_up() - self.abs() }
}

impl Clock for Epoch {
    type Span = f64;
    type Value = f64;
    fn seconds(span: f64) -> f64 { span }
    fn number(g: f64) -> f64 { g }
    fn is_zero(g: f64) -> bool { g == 0.0 }
    fn is_before(self, other: Self) -> bool { self < other }
    fn since(self, other: Self) -> f64 { Epoch::since(self, other) }
    fn shifted(self, dt: f64) -> Self { Epoch::shifted(self, dt) }
    fn next(self, forward: bool) -> Self { Epoch::shifted(self, if forward { f64::EPSILON / 2.0 } else { -f64::EPSILON / 2.0 }) }
    fn bracket(a: Self, b: Self, f: impl FnMut(Self) -> f64, accuracy: f64, calls: u32) -> Option<[(Self, f64); 2]> { bracket_dates(b.since(a), |x| Epoch::shifted(a, x), |x| Epoch::shifted(b, x), f, accuracy, calls) }
    const NO_ROOT: Message = Message::Orekit(Orekit::FindRoot);
    fn part(self) -> Part { self.into() }
    fn serves(self, event: Self) -> bool { self == event }
}

/// Looks for a root between two dates `d` seconds apart, counted from the nearer end, so that both ends are reproduced exactly.
#[inline]
fn bracket_dates<D>(d: f64, after_a: impl Fn(f64) -> D, after_b: impl Fn(f64) -> D, mut f: impl FnMut(D) -> f64, accuracy: f64, calls: u32) -> Option<[(D, f64); 2]> {
    let inside = |x: f64| if (d >= 0.0) == (x <= 0.5 * d) { after_a(x) } else { after_b(x - d) };
    let (left, right) = bracket_root(|x| f(inside(x)), d.min(0.0), d.max(0.0), accuracy, calls)?;
    Some([left, right].map(|(x, g)| (inside(x), g)))
}

/// Only the search for a root is without derivatives, and so are the shifts that it leads to.
impl<T: Scalar> Clock for FieldEpoch<T> {
    type Span = T;
    type Value = f64;
    fn seconds(span: T) -> f64 { span.value() }
    fn number(g: f64) -> f64 { g }
    fn is_zero(g: f64) -> bool { g == 0.0 }
    fn is_before(self, other: Self) -> bool { FieldEpoch::is_before(&self, &other) }
    fn since(self, other: Self) -> T { FieldEpoch::since(&self, &other) }
    fn shifted(self, dt: T) -> Self { self.shifted_by(dt) }
    fn next(self, forward: bool) -> Self { FieldEpoch::shifted(&self, if forward { f64::EPSILON / 2.0 } else { -f64::EPSILON / 2.0 }) }
    const NO_ROOT: Message = Message::Orekit(Orekit::FindRoot);
    fn part(self) -> Part { self.date.into() }
    fn serves(self, event: Self) -> bool { self == event }
    fn bracket(a: Self, b: Self, f: impl FnMut(Self) -> f64, accuracy: T, calls: u32) -> Option<[(Self, f64); 2]> {
        bracket_dates(Clock::since(b, a).value(), |x| FieldEpoch::shifted(&a, x), |x| FieldEpoch::shifted(&b, x), f, accuracy.value(), calls)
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
    fn switch(&mut self, event: usize, at: &At<Self::Time, Self::State>) -> <Self::Time as Clock>::Value;
    /// The same, or another value of which only the sign is right, if that is quicker to find. The search needs true values
    /// only around events.
    fn sign(&mut self, _event: usize, _at: &At<Self::Time, Self::State>) -> Option<<Self::Time as Clock>::Value> { None }
    /// The true value where `sign` gave another one not long ago.
    fn exact(&mut self, _event: usize, _t: Self::Time) -> Option<<Self::Time as Clock>::Value> { None }
    /// Longest interval to the next check of event number `event`, if it depends on the time.
    fn max_check(&mut self, _event: usize, _at: &At<Self::Time, Self::State>) -> Option<f64> { None }
    /// Whether the motion could not be computed somewhere, which ends the search.
    fn is_lost(&self) -> bool { false }
    /// Whether `LookAgain` goes through the whole step once more, as with motions by formula, where events before that one can be found again.
    fn looks_back(&self) -> bool { false }
    /// Called instead of `respond` when the search gives up at an event, after which nothing follows.
    fn give_up(&mut self, _at: &At<Self::Time, Self::State>) {}
    /// What to do about an event that occurs, given what it asks for.
    fn respond(&mut self, _event: usize, _at: &At<Self::Time, Self::State>, _increasing: bool, action: Action) -> Action { action }
}

/// Why the search for events ends, and where.
pub(crate) struct Lost<T>(Box<(T, Why<T>)>);

enum Why<T> {
    /// What was asked on the way has no answer, and knows why.
    Asked,
    /// Something that Orekit takes for a mistake of its own.
    Internal,
    /// Orekit would go on for ever.
    Endless,
    /// No root between two times with these values; the last one asked for comes last.
    NoRoot([(T, f64); 3]),
}

impl<T: Clock> Lost<T> {
    #[cold]
    fn new(at: T, why: Why<T>) -> Self { Self(Box::new((at, why))) }
    #[cold]
    pub fn asked(at: T) -> Self { Self::new(at, Why::Asked) }
    #[cold]
    fn internal(at: T) -> Self { Self::new(at, Why::Internal) }
    #[cold]
    fn endless(at: T) -> Self { Self::new(at, Why::Endless) }

    pub fn at(&self) -> T { self.0.0 }

    /// Whether no root was found where there had to be one, which then counts more than what the function failed for.
    pub fn is_root(&self) -> bool { matches!(self.0.1, Why::NoRoot(_)) }

    /// The error, which says little if what was asked on the way knows more.
    #[cold]
    pub fn error(&self) -> Error {
        match &self.0.1 {
            Why::Asked => Error::refused("something that was asked on the way has no answer"),
            Why::Internal if matches!(T::NO_ROOT, Message::Orekit(_)) => Error::internal(),
            Why::Internal => Error::new(Hipparchus::InternalError, [HIPPARCHUS.into()]),
            Why::Endless => Error::endless("one event comes before another again and again"),
            Why::NoRoot([a, b, last]) => Error::new(T::NO_ROOT, ["an event detector".into(), a.0.part(), a.1.into(), b.0.part(), b.1.into(), last.0.part(), last.1.into()]),
        }
    }
}

/// The next time to check on the way from `t` to `end`, or `None` if it is `end` itself.
pub(crate) fn next_check<T: Clock>(t: T, end: T, max_check: f64) -> Option<T> {
    let left = end.since(t);
    // divided as a number with derivatives, whose value can differ in the last bit from that of the values
    let checks = T::seconds(left / max_check);
    // the size of what is left, but the sign of the interval, which a detector may have below zero: then there is one check
    let n = (if T::seconds(left) < 0.0 { -checks } else { checks }.ceil() as i32).max(1);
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
    last: Option<(T, T::Value, bool)>,
    /// Time and value already dealt with.
    t0: T, g0: Option<T::Value>, positive: bool,
    pending: Option<Pending<T>>,
    /// No event before this time, which is just after the previous one.
    earliest: Option<T>,
}

#[derive(Clone, Copy)]
struct Pending<T: Clock> { t: T, stop: T, after: (T, T::Value), increasing: bool }

impl<T: Clock<Span = f64>> EventState<T> {
    pub fn new(event: Event, forward: bool, start: T) -> Self { Self::with(event, event.threshold, forward, start) }
}

impl<T: Clock> EventState<T> {
    pub fn with(event: Event, threshold: T::Span, forward: bool, start: T) -> Self {
        Self { event, threshold, forward, last: None, t0: start, g0: None, positive: true, pending: None, earliest: None }
    }

    fn g<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> T::Value {
        match self.last {
            Some((t, g, true)) if t == at.0 => g,
            _ => { let g = track.switch(i, at); self.keep((at.0, g, true), track); g }
        }
    }
    /// A value with the right sign.
    fn sign<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> T::Value {
        if let Some((t, g, _)) = self.last && t == at.0 { return g; }
        let Some(g) = track.sign(i, at) else { return self.g(i, at, track) };
        self.keep((at.0, g, false), track);
        g
    }
    /// Orekit remembers nothing of a call that fails.
    fn keep(&mut self, asked: (T, T::Value, bool), track: &impl Track<Time = T>) { if !track.is_lost() { self.last = Some(asked); } }
    fn g_at(&mut self, i: usize, t: T, track: &mut impl Track<Time = T>) -> T::Value {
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
        let mut g0 = self.g(i, start, track);
        let mut calls = 0;
        while T::is_zero(g0) {
            calls += 1;
            if calls > PATIENCE { return Err(Lost::endless(start.0)); }
            let half = self.t0.shifted(self.threshold * if self.forward { 0.5 } else { -0.5 });
            self.t0 = if half == self.t0 { half.next(self.forward) } else { half };
            g0 = self.g_at(i, self.t0, track);
        }
        (self.g0, self.positive) = (Some(g0), T::number(g0) > 0.0);
        Ok(())
    }

    /// Looks for the first event between two states.
    fn search<S: Clone>(&mut self, i: usize, from: &At<T, S>, to: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> Result<bool, Lost<T>> {
        self.pending = None;
        if T::seconds(to.0.since(self.t0)).abs() < self.event.threshold { return Ok(false); }
        let Some(g0) = self.g0 else { return Err(Lost::internal(from.0)) };
        let mut a = (self.t0, g0);
        let mut last = from.clone();
        loop {
            let next = next_check(last.0, to.0, track.max_check(i, &last).unwrap_or(self.event.max_check));
            let here = next.map_or_else(|| to.clone(), |t| track.at(t));
            let b = (here.0, self.sign(i, &here, track));
            if T::number(b.1) == 0.0 || self.positive != (T::number(b.1) > 0.0) {
                if self.locate(i, a, b, track)? { return Ok(true); }
            } else { a = b; }
            if next.is_none() { return Ok(false); }
            // At an apside the interval may be zero and the shift may round away (F335).
            if here.0 == last.0 { return Err(Lost::endless(last.0)); }
            last = here;
        }
    }

    /// The error for no root between two times, with the last one that was asked for.
    #[cold]
    fn no_root(&self, i: usize, a: (T, T::Value), b: (T, T::Value), track: &mut impl Track<Time = T>) -> Lost<T> {
        let last = self.last.map_or((a.0, f64::NAN), |(t, g, _)| (t, T::number(g)));
        // a function that remembers can have the other sign when it is asked again
        let [a, b] = [a, b].map(|(t, g)| (t, track.exact(i, t).map_or(T::number(g), |exact| T::number(exact).abs().copysign(T::number(g)))));
        Lost::new(b.0, Why::NoRoot(if self.forward { [a, b, last] } else { [b, a, last] }))
    }

    /// Locates a crossing between `a` and `b`, of whose values only the signs count; false if the function only touches zero.
    fn locate(&mut self, i: usize, a: (T, T::Value), b: (T, T::Value), track: &mut impl Track<Time = T>) -> Result<bool, Lost<T>> {
        let positive = |g: T::Value| T::number(g) > 0.0;
        // the reference gives up as well if the function is not a number here
        let (ga, gb) = (T::number(a.1), T::number(b.1));
        if !(ga == 0.0 || gb == 0.0 || ga > 0.0 && gb < 0.0 || ga < 0.0 && gb > 0.0) { return Err(if track.is_lost() { Lost::asked(b.0) } else { Lost::internal(b.0) }); }
        // nothing is after the root yet
        let (mut at, mut before, mut after) = (a, a, None);
        if a.0.is_at(b.0) {
            let t = self.nudge(a.0);
            after = Some((t, self.g_at(i, t, track)));
        } else if !T::is_zero(a.1) && T::is_zero(b.1) {
            before = b;
            let t = self.nudge(b.0);
            after = Some((t, self.g_at(i, t, track)));
        } else if !T::is_zero(a.1) {
            // the function may differ slightly from the value seen before a restart
            let again = self.g_at(i, a.0, track);
            if positive(a.1) != positive(again) {
                let t = self.earlier(self.nudge(a.0), b.0);
                let next = (t, self.g_at(i, t, track));
                if positive(next.1) == self.positive { at = next; } else { (before, after) = ((a.0, again), Some(next)); }
            }
        }
        // Without a step the reference counts zero at the start as after the root.
        while after.map_or_else(|| self.before(a.0, b.0), |(t, g)| (T::is_zero(g) || positive(g) == self.positive) && self.before(t, b.0)) {
            if track.is_lost() { return Err(Lost::asked(at.0)); }
            let mut next;
            if T::number(at.1) == 0.0 {
                before = at;
                let t = self.earlier(self.nudge(at.0), b.0);
                next = (t, self.g_at(i, t, track));
            } else {
                let (accuracy, calls) = (self.threshold, self.event.max_calls);
                let found = T::bracket(at.0, b.0, |t| self.g_at(i, t, track), accuracy, calls);
                let Some([left, right]) = found.filter(|_| !track.is_lost()) else { return Err(self.no_root(i, at, b, track)) };
                (before, next) = if self.forward { (left, right) } else { (right, left) };
            }
            if before.0 == next.0 {
                let t = next.0.next(self.forward);
                next = (t, self.g_at(i, t, track));
            }
            after = Some(next);
            at = next;
        }
        let Some(after) = after.filter(|&(_, g)| T::number(g) != 0.0 && positive(g) != self.positive) else { return Ok(false) };
        // here too the reference gives up
        if T::number(before.1).is_nan() { return Err(if track.is_lost() { Lost::asked(before.0) } else { Lost::internal(before.0) }); }
        self.pending = Some(Pending { t: before.0, stop: if T::is_zero(before.1) { before.0 } else { after.0 }, after, increasing: !self.positive });
        Ok(true)
    }

    /// Moves past a state reached by another event; true if this event turns out to come first.
    fn advance<S: Clone>(&mut self, i: usize, at: &At<T, S>, track: &mut impl Track<Time = T, State = S>) -> Result<bool, Lost<T>> {
        // an event that was passed unseen makes the reference give up
        if self.pending.is_some_and(|p| self.before(p.t, at.0)) { return Err(Lost::internal(at.0)); }
        let mut first = false;
        if !self.earliest.is_some_and(|e| self.before(at.0, e)) {
            let g = self.sign(i, at, track);
            if (T::number(g) > 0.0) == self.positive { self.g0 = Some(g); } else {
                let Some(g0) = self.g0 else { return Err(Lost::internal(at.0)) };
                let old = self.pending.map(|p| p.t);
                first = self.locate(i, (self.t0, g0), (at.0, g), track)? && old != self.pending.map(|p| p.t);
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
    /// So often one event can come before another without that any occurs. Orekit goes on for ever if two at the same date differ in their derivatives (finding F415).
    const TURNS: u32 = 100_000;
    let (mut turns, mut again) = (0, 0);
    let mut queue = Vec::new();
    let whole = track.looks_back().then(|| from.clone());
    for i in 0..states.len() { if states[i].search(i, &from, &to, track)? { push(&mut queue, i, states); } }
    // a function may have failed without an event to show it
    if track.is_lost() { return Err(Lost::asked(to.0)); }
    loop {
        'events: while !queue.is_empty() {
            if track.is_lost() { return Err(Lost::asked(from.0)); }
            let current = take(&mut queue, 0, states);
            let pending = states[current].pending.unwrap();
            let at = track.at(pending.t);
            for i in 0..states.len() {
                if i != current && states[i].advance(i, &at, track)? {
                    if let Some(k) = queue.iter().position(|&q| q == i) { take(&mut queue, k, states); }
                    push(&mut queue, i, states);
                    push(&mut queue, current, states);
                    turns += 1;
                    if turns > TURNS { return Err(Lost::endless(at.0)); }
                    continue 'events;
                }
            }
            turns = 0;
            // a step without length has only the state at its end, which Orekit refuses for an event at another time
            if !at.0.serves(pending.t) { track.give_up(&at); return Err(Lost::internal(at.0)); }
            let s = &mut states[current];
            let increasing = pending.increasing == s.forward;
            occurred.push(Occurrence { event: current, t: at.0, increasing });
            (s.pending, s.earliest) = (None, Some(pending.after.0));
            (s.t0, s.g0, s.positive) = (pending.after.0, Some(pending.after.1), pending.increasing);
            match track.respond(current, &at, increasing, s.event.action) {
                Action::Stop => return Ok(Some((Action::Stop, track.at(pending.stop)))),
                Action::ResetDerivatives => return Ok(Some((Action::ResetDerivatives, at))),
                Action::ResetWhen { increasing: wanted } if wanted == increasing => return Ok(Some((Action::ResetDerivatives, at))),
                Action::LookAgain => {
                    again += 1;
                    if again > TURNS { return Err(Lost::endless(at.0)); }
                    from = at;
                    queue.clear();
                    let start = whole.as_ref().unwrap_or(&from);
                    for i in 0..states.len() { if states[i].search(i, start, &to, track)? { push(&mut queue, i, states); } }
                    continue;
                }
                Action::Continue | Action::ResetWhen { .. } => {}
            }
            from = at;
            if states[current].search(current, &from, &to, track)? { push(&mut queue, current, states); }
        }
        for i in 0..states.len() { if states[i].advance(i, &to, track)? { push(&mut queue, i, states); } }
        if queue.is_empty() { return Ok(None); }
    }
}

#[cfg(test)]
mod tests {
    use super::next_check;
    use crate::math::scalar::Derivative2;
    use crate::propagation::field::ode::Seconds;

    /// 240 s are four times 60 s, but a little more for a number with derivatives on the way before: Orekit's division multiplies there.
    #[test]
    fn checks_are_counted_as_numbers_with_derivatives() {
        let (start, end) = (-179.28961934932178, -419.2896193493218);
        let steps = |next: f64| start - next;
        let plain = next_check(start, end, 60.0).unwrap();
        let varied = next_check(Seconds(Derivative2::<f64>::from(start)), Seconds(end.into()), 60.0).unwrap().0.v;
        assert!((steps(plain) - 48.0).abs() < 1e-9 && (steps(varied) - 60.0).abs() < 1e-9, "{plain} {varied}");
        assert!(next_check(start, end, -60.0).is_none() && next_check(end, start, -60.0).is_none());
    }
}
