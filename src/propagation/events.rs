//! Locating sign changes of functions of the state during integration, following Hipparchus's
//! `DetectorBasedEventState` so that events fall on the same instants.
use super::ode::{At, Failure, Problem, Step};
use crate::math::roots::bracket_root;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Continue,
    Stop,
    /// Restart from the event, because the forces change there.
    ResetDerivatives,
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
pub struct Occurrence { pub event: usize, pub t: f64, pub increasing: bool }

/// Where one event function stands.
pub(super) struct EventState {
    event: Event,
    forward: bool,
    last: At1,
    /// Time and value already dealt with.
    t0: f64, g0: f64, positive: bool,
    pending: Option<Pending>,
    /// No event before this time, which is just after the previous one.
    earliest: f64,
}

type At1 = (f64, f64);

#[derive(Clone, Copy)]
struct Pending { t: f64, stop: f64, after: At1, increasing: bool }

impl EventState {
    pub fn new(event: Event, forward: bool) -> Self {
        Self { event, forward, last: (f64::NAN, f64::NAN), t0: f64::NAN, g0: f64::NAN, positive: true, pending: None, earliest: f64::NAN }
    }

    fn g<const N: usize>(&mut self, i: usize, at: &At<N>, problem: &mut impl Problem<N>) -> f64 {
        if at.0 != self.last.0 { self.last = (at.0, problem.switch(i, at.0, &at.1)); }
        self.last.1
    }
    fn g_at<const N: usize>(&mut self, i: usize, t: f64, step: &mut Step<N>, problem: &mut impl Problem<N>) -> f64 {
        let at = step.at(t, problem);
        self.g(i, &at, problem)
    }
    fn before(&self, a: f64, b: f64) -> bool { if self.forward { a < b } else { b < a } }
    fn earlier(&self, a: f64, b: f64) -> f64 { if self.forward { a.min(b) } else { a.max(b) } }
    fn next_after(&self, t: f64) -> f64 { if self.forward { t.next_up() } else { t.next_down() } }
    /// Shifts by the accuracy, never by more.
    fn nudge(&self, t: f64) -> f64 {
        let d = self.event.threshold;
        if self.forward {
            let r = t + d;
            if r - t > d { r.next_down() } else { r }
        } else {
            let r = t - d;
            if t - r > d { r.next_up() } else { r }
        }
    }

    /// Finds the sign at the start of the integration.
    pub fn begin<const N: usize>(&mut self, i: usize, step: &mut Step<N>, problem: &mut impl Problem<N>) {
        self.t0 = step.t0;
        self.g0 = self.g(i, &(step.t0, step.y0), problem);
        while self.g0 == 0.0 {
            let half = if self.forward { 0.5 } else { -0.5 } * self.event.threshold;
            self.t0 = if self.t0 + half == self.t0 { self.next_after(self.t0) } else { self.t0 + half };
            self.g0 = self.g_at(i, self.t0, step, problem);
        }
        self.positive = self.g0 > 0.0;
    }

    /// Looks for the first event between two states.
    fn search<const N: usize>(&mut self, i: usize, from: &At<N>, to: &At<N>, step: &mut Step<N>, problem: &mut impl Problem<N>) -> Result<bool, Failure> {
        self.pending = None;
        if (to.0 - self.t0).abs() < self.event.threshold { return Ok(false); }
        let mut a = (self.t0, self.g0);
        let mut t = from.0;
        loop {
            let left = to.0 - t;
            let n = ((left.abs() / self.event.max_check).ceil() as i32).max(1);
            let here = if n == 1 { *to } else { step.at(t + left / n as f64, problem) };
            let b = (here.0, self.g(i, &here, problem));
            if b.1 == 0.0 || self.positive != (b.1 > 0.0) {
                if self.locate(i, a, b, step, problem)? { return Ok(true); }
            } else { a = b; }
            if n == 1 { return Ok(false); }
            t = here.0;
        }
    }

    /// Locates a crossing between `a` and `b`; false if the function only touches zero.
    fn locate<const N: usize>(&mut self, i: usize, a: At1, b: At1, step: &mut Step<N>, problem: &mut impl Problem<N>) -> Result<bool, Failure> {
        let mut at = a;
        let mut before = (f64::NAN, f64::NAN);
        let mut after = (a.0, 0.0);
        if a.0 == b.0 {
            before = a;
            after.0 = self.nudge(a.0);
            after.1 = self.g_at(i, after.0, step, problem);
        } else if a.1 != 0.0 && b.1 == 0.0 {
            before = b;
            after.0 = self.nudge(b.0);
            after.1 = self.g_at(i, after.0, step, problem);
        } else if a.1 != 0.0 {
            // the function may differ slightly from the value seen before a restart
            let again = self.g_at(i, a.0, step, problem);
            if (a.1 > 0.0) != (again > 0.0) {
                let t = self.earlier(self.nudge(a.0), b.0);
                let next = (t, self.g_at(i, t, step, problem));
                if (next.1 > 0.0) == self.positive { at = next; } else { (before, after) = ((a.0, again), next); }
            }
        }
        while (after.1 == 0.0 || (after.1 > 0.0) == self.positive) && self.before(after.0, b.0) {
            if at.1 == 0.0 {
                before = at;
                after.0 = self.earlier(self.nudge(at.0), b.0);
                after.1 = self.g_at(i, after.0, step, problem);
            } else {
                let (low, high) = if self.forward { (at.0, b.0) } else { (b.0, at.0) };
                let (accuracy, calls) = (self.event.threshold, self.event.max_calls);
                let (left, right) = bracket_root(|t| self.g_at(i, t, step, problem), low, high, accuracy, calls)
                    .ok_or(Failure::Event(b.0))?;
                (before, after) = if self.forward { (left, right) } else { (right, left) };
            }
            if before.0 == after.0 {
                after.0 = self.next_after(after.0);
                after.1 = self.g_at(i, after.0, step, problem);
            }
            at = after;
        }
        if after.1 == 0.0 || (after.1 > 0.0) == self.positive { return Ok(false); }
        self.pending = Some(Pending { t: before.0, stop: if before.1 == 0.0 { before.0 } else { after.0 }, after, increasing: !self.positive });
        Ok(true)
    }

    /// Moves past a state reached by another event; true if this event turns out to come first.
    fn advance<const N: usize>(&mut self, i: usize, at: &At<N>, step: &mut Step<N>, problem: &mut impl Problem<N>) -> Result<bool, Failure> {
        let mut first = false;
        if !self.before(at.0, self.earliest) {
            let g = self.g(i, at, problem);
            if (g > 0.0) == self.positive { self.g0 = g; } else {
                let old = self.pending.map(|p| p.t);
                first = self.locate(i, (self.t0, self.g0), (at.0, g), step, problem)? && old != self.pending.map(|p| p.t);
            }
        }
        if !first { self.t0 = at.0; }
        Ok(first)
    }
}

/// Handles all events within a step, in order of time. Returns the state to go on from if one of them interrupts it.
pub(super) fn walk<const N: usize>(states: &mut [EventState], step: &mut Step<N>, problem: &mut impl Problem<N>, occurred: &mut Vec<Occurrence>)
    -> Result<Option<(Action, At<N>)>, Failure> {
    let mut from = (step.t0, step.y0);
    let to = (step.t1, step.y1);
    let mut queue = Vec::new();
    for (i, s) in states.iter_mut().enumerate() { if s.search(i, &from, &to, step, problem)? { queue.push(i); } }
    loop {
        'events: while !queue.is_empty() {
            let time = |i: usize| states[i].pending.map_or(f64::INFINITY, |p| if states[i].forward { p.t } else { -p.t });
            let first = (0..queue.len()).min_by(|&a, &b| time(queue[a]).total_cmp(&time(queue[b]))).unwrap();
            let current = queue.remove(first);
            let pending = states[current].pending.unwrap();
            let at = step.at(pending.t, problem);
            for i in 0..states.len() {
                if i != current && states[i].advance(i, &at, step, problem)? {
                    queue.retain(|&q| q != i);
                    queue.extend([i, current]);
                    continue 'events;
                }
            }
            let s = &mut states[current];
            occurred.push(Occurrence { event: current, t: at.0, increasing: pending.increasing == s.forward });
            (s.pending, s.earliest) = (None, pending.after.0);
            ((s.t0, s.g0), s.positive) = (pending.after, pending.increasing);
            match s.event.action {
                Action::Stop => return Ok(Some((Action::Stop, step.at(pending.stop, problem)))),
                Action::ResetDerivatives => return Ok(Some((Action::ResetDerivatives, at))),
                Action::Continue => {}
            }
            from = at;
            if states[current].search(current, &from, &to, step, problem)? { queue.push(current); }
        }
        for (i, s) in states.iter_mut().enumerate() { if s.advance(i, &to, step, problem)? { queue.push(i); } }
        if queue.is_empty() { return Ok(None); }
    }
}
