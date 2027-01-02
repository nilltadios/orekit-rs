//! Dormand-Prince 8(5,3) integration with adaptive steps, output at chosen times and event detection, taking the
//! same steps as Hipparchus. The three stages that only serve output between steps are computed on demand.
use super::dp853::{A, C, D, DENSE_A, DENSE_C, E1, E2};
use super::events::{walk, Action, Event, EventState, Lost, Occurrence, Track};
use crate::errors::{Error, Hipparchus};
use crate::math::fast::pow;

mod adams;
mod bulirsch_stoer;
mod methods;
mod whole;
pub use adams::MOST as MOST_REMEMBERED;
pub use methods::{Adaptive, Even, Scheme};
use methods::Shape;

/// Step size limits (s) and error tolerances for each component.
#[derive(Clone, Copy, Debug)]
pub struct Steps<const N: usize> { pub min: f64, pub max: f64, pub absolute: [f64; N], pub relative: [f64; N] }

#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    /// The tolerances need a step below the minimum; holds both.
    StepTooSmall(f64, f64),
    /// The whole way is too short; holds its length.
    WayTooShort(f64),
    /// More steps of this length than anybody can wait for, which are not taken here.
    TooManySteps(f64),
    /// Not-a-number appeared before this time.
    NotANumber(f64),
    /// The same with steps of one length, with which Orekit goes on.
    Unnoticed(f64),
    /// An event before this time could not be located.
    Event(f64, Error),
    /// Something that the integration asks has no answer, such as a law.
    Because(Error),
    /// More parameters to differentiate for than can be taken.
    TooManyParameters,
    /// A force whose derivatives are not ported.
    NoDerivatives,
    /// Derivatives by the start or the stop of an engine together with those by the middle or the duration, which Orekit refuses.
    Inconsistent,
    /// A manoeuvre in the attitude of the satellite, which no laws give.
    NoAttitude,
    /// A frame in which Orekit does not propagate, or that something here cannot be used in; says why.
    Frame(&'static str),
    /// The variables cannot describe the orbit, or a point near it that integration needs, or no mass is left.
    Singular,
    /// The interval is too short for the first steps of a method that remembers steps; holds their end.
    TooShort(f64),
    /// A method cannot remember this number of steps.
    Remembered(usize),
    /// A force, or the function of one of its detectors, has no value somewhere, as inside a body that hides the Sun.
    NoForce,
}

impl From<Error> for Failure {
    #[cold]
    fn from(why: Error) -> Self { Self::Because(why) }
}

impl From<Failure> for Error {
    #[cold]
    fn from(why: Failure) -> Self {
        match why {
            Failure::StepTooSmall(step, min) => Self::new(Hipparchus::MinimalStepsizeReachedDuringIntegration, [step.into(), min.into()]),
            Failure::WayTooShort(length) => Self::new(Hipparchus::TooSmallIntegrationInterval, [length.into()]),
            Failure::TooManySteps(length) => Self::refused(format!("steps of {length} s are too many")),
            Failure::NotANumber(t) => Self::new(Hipparchus::NanAppearingDuringIntegration, [t.into()]),
            Failure::Unnoticed(t) => Self::refused(format!("something is not a number {t} s after the start")),
            Failure::Event(_, why) | Failure::Because(why) => why,
            Failure::TooManyParameters => Self::refused("more parameters than derivatives can be taken for"),
            Failure::NoDerivatives => Self::refused("a force has no derivatives by this parameter, or none at all"),
            Failure::Inconsistent => Self::refused("the start or the stop of an engine is selected together with the middle or the duration"),
            Failure::NoAttitude => Self::refused("nothing says how the satellite turns, though an engine follows it"),
            Failure::Frame(why) => Self::refused(why),
            Failure::Singular => Self::refused("the variables cannot describe the orbit"),
            Failure::TooShort(_) => Self::new(Hipparchus::MultistepStarterStoppedEarly, []),
            // Hipparchus gives the two numbers in this order
            Failure::Remembered(n) => Self::new(Hipparchus::IntegrationMethodNeedsAtLeastTwoPreviousPoints, [n.into(), 2.into()]),
            Failure::NoForce => Self::refused("a force or the function of a detector has no value"),
        }
    }
}

/// What to integrate: y' = slope(t, y), with functions whose sign changes are events.
pub trait Problem<const N: usize> {
    /// How many components, from the first, decide the size of the steps; the others follow.
    const CONTROLLED: usize = N;
    /// Whether there are numbers beside the motion of which infinite ones and the signs of zeros count too.
    const BESIDE: bool = false;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N];
    fn events(&self) -> Vec<Event> { Vec::new() }
    /// The function of event number `event`.
    fn switch(&mut self, _event: usize, _t: f64, _y: &[f64; N]) -> f64 { f64::NAN }
    /// The same, or another value of which only the sign is right, if that is quicker to find.
    fn sign(&mut self, _event: usize, _t: f64, _y: &[f64; N]) -> Option<f64> { None }
    /// The true value where `sign` gave another one not long ago.
    fn exact(&mut self, _event: usize, _t: f64) -> Option<f64> { None }
    /// Longest interval to the next check of event number `event`, if it depends on the time.
    fn max_check(&mut self, _event: usize, _t: f64, _y: &[f64; N]) -> Option<f64> { None }
    /// Offers the slope of a state before `switch`, `sign`, `max_check` or `respond` is called for it.
    fn show(&mut self, _slope: impl FnOnce() -> [f64; N]) {}
    /// What to do about an event that occurs, given what it asks for.
    fn respond(&mut self, _event: &Occurrence, _y: &[f64; N], action: Action) -> Action { action }
    /// Called with the slope that is interpolated at an event before [`Self::restart`].
    fn meets(&mut self, _slope: impl FnOnce() -> [f64; N]) where Self: Sized {}
    /// Time and state to go on from after an event that asks for a restart.
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) { (event.t, *y) }
    /// Whether `slope` must be called at every point of every step, as in the reference, because it may refuse one.
    /// Points that serve only output or a rejected step are skipped otherwise.
    fn every_point(&self) -> bool { false }
    /// The same for a single step, which has called `slope` at all its points but the last, `y`.
    fn doubts(&mut self, _y: &[f64; N]) -> bool { false }
    /// Whether `slope` may have no value somewhere. The reference then gives up at all points of a step, also of one that it would reject.
    fn may_refuse(&self) -> bool { false }
    /// Called where the integration starts, and where it goes on `again` after an event, with the slope there.
    fn begins(&mut self, _t: f64, _y: &[f64; N], _slope: &[f64; N], _again: bool) {}
    /// Whether the output with this number, if it is wanted exactly at a restart, belongs to the step that ends there, and not to the next one.
    fn shows_end(&self, _wanted: usize) -> bool { false }
    /// Whether output counts as reached once a step ends after its date also on a way back, as where the reference fits orbits.
    fn overdue(&self) -> bool { false }
    /// Whether slopes with a weight of zero count too, as in the reference, where they give no number once they are infinite.
    /// It needs the slope at every point of every step.
    fn whole(&self) -> bool { false }
    /// Whether the motion cannot go on, though no slope says so, which ends the search for events.
    fn is_lost(&self) -> bool { false }
    /// Called instead of `respond` when the search for events gives up at one, after which nothing follows.
    fn give_up(&mut self, _t: f64, _y: &[f64; N]) {}
    /// Called where a method that remembers steps takes its first ones again, for which Orekit gets the forces ready anew.
    fn start_again(&mut self, _t: f64, _y: &[f64; N]) {}
    /// Called with each step that is accepted, before events are looked for in it.
    fn stepped(&mut self, _step: &mut Step<N>) {}
    /// The same after that, before the output inside it.
    fn accepted(&mut self, _step: &mut Step<N>) {}
    /// Whether [`Self::wanted`] is to be called.
    fn tells(&self) -> bool { false }
    /// Called before each output with its number, time, state and slope, and before the response to a later event of the same step.
    fn wanted(&mut self, _index: usize, _t: f64, _y: &[f64; N], _slope: impl FnOnce() -> [f64; N]) {}
}

#[derive(Clone, Debug)]
pub struct Outcome<const N: usize> {
    /// Where integration ended, before the requested end if an event stopped it.
    pub t: f64,
    pub y: [f64; N],
    /// Slope there, as interpolated if an event stopped the integration. Not numbers if it had to end where it started.
    pub slope: [f64; N],
    /// Number of calls to `slope`.
    pub calls: u32,
    pub events: Vec<Occurrence>,
    /// Those events that changed the motion or made the integration start anew, with the state before.
    pub changes: Vec<(Occurrence, [f64; N])>,
}

/// An accepted step.
#[derive(Clone)]
pub struct Step<const N: usize> { pub t0: f64, pub t1: f64, pub y0: [f64; N], pub y1: [f64; N], h: f64, k: [[f64; N]; 16], dense: bool, whole: bool,
    /// [`Problem::BESIDE`]
    beside: bool,
    /// The method that took it. All have the slopes of their stages first and that at the end where the first method has it.
    shape: Shape,
    /// What some methods need beside slopes to interpolate.
    more: Vec<[f64; N]> }

type At<const N: usize> = (f64, [f64; N]);

/// Where a state of the event search comes from, which decides which slope it has in Orekit.
#[derive(Clone, Copy)]
enum Place { Start, End, Inside }

/// An accepted step, seen by the event search.
struct Stretch<'a, const N: usize, P> { step: &'a mut Step<N>, problem: &'a mut P,
    /// The times that are wanted, and how many of them the problem was told.
    wanted: &'a [f64], told: &'a mut usize }

impl<const N: usize, P: Problem<N>> Track for Stretch<'_, N, P> {
    type Time = f64;
    type State = ([f64; N], Place);
    fn at(&mut self, t: f64) -> (f64, Self::State) { let (t, y) = self.step.at(t, self.problem); (t, (y, Place::Inside)) }
    fn switch(&mut self, event: usize, at: &(f64, Self::State)) -> f64 { self.show(at); self.problem.switch(event, at.0, &at.1.0) }
    fn sign(&mut self, event: usize, at: &(f64, Self::State)) -> Option<f64> { self.show(at); self.problem.sign(event, at.0, &at.1.0) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.problem.exact(event, t) }
    fn max_check(&mut self, event: usize, at: &(f64, Self::State)) -> Option<f64> { self.show(at); self.problem.max_check(event, at.0, &at.1.0) }
    fn respond(&mut self, event: usize, at: &(f64, Self::State), increasing: bool, action: Action) -> Action {
        while let Some(&t) = self.wanted.get(*self.told).filter(|&&t| self.problem.tells() && if self.step.h > 0.0 { t < at.0 } else { t > at.0 }) {
            let (inside, y) = self.step.at(t, self.problem);
            self.problem.wanted(*self.told, t, &y, || self.step.rates(inside));
            *self.told += 1;
        }
        self.show(at);
        self.problem.respond(&Occurrence { event, t: at.0, increasing }, &at.1.0, action)
    }
    fn is_lost(&self) -> bool { self.problem.is_lost() }
    fn give_up(&mut self, at: &(f64, Self::State)) { self.problem.give_up(at.0, &at.1.0) }
}

impl<const N: usize, P: Problem<N>> Stretch<'_, N, P> {
    fn show(&mut self, at: &(f64, ([f64; N], Place))) {
        let step = &self.step;
        self.problem.show(|| match at.1.1 { Place::Start => step.k[0], Place::End => step.k[12], Place::Inside => step.rates(at.0) });
    }
}

impl<const N: usize> Step<N> {
    /// Whether what the error is controlled for has no number at the end of the step: the reference adds the slopes after the step with a weight of zero, which only shows if they are no
    /// numbers. The rest may be without a number, as the derivatives of an engine without thrust.
    #[inline(never)]
    fn is_lost(&mut self, controlled: usize) -> bool {
        for i in 0..N { if self.k[12..].iter().any(|k| !k[i].is_finite()) { self.y1[i] = f64::NAN; } }
        self.y1[..controlled].iter().any(|y| y.is_nan())
    }

    /// Computes what `at` needs.
    pub(crate) fn prepare(&mut self, problem: &mut impl Problem<N>) {
        for (s, row) in DENSE_A.iter().enumerate() {
            self.k[13 + s] = problem.slope(self.t0 + self.h * DENSE_C[s], &self.state(row, 13 + s));
        }
        self.dense = true;
    }
    /// The state that the slopes of the first `stages` lead to.
    #[inline(always)]
    fn state(&self, row: &[(usize, f64)], stages: usize) -> [f64; N] {
        weighted(&self.y0, self.h, row, &self.k, stages, if self.whole { 0 } else { self.quiet() })
    }
    /// How many numbers, from the first, do not see slopes without weight inside a step: those of the motion, or all if nothing is beside it.
    #[inline(always)]
    fn quiet(&self) -> usize { if self.beside { MAIN } else { N } }
    /// The slopes at the start and at the end.
    pub(crate) fn slopes(&self) -> [[f64; N]; 2] { [self.k[0], self.k[12]] }
    /// The step of the first numbers alone, prepared if this one is.
    pub(crate) fn of_first<const K: usize>(&self) -> Step<K> {
        let first = |y: &[f64; N]| std::array::from_fn(|i| y[i]);
        Step { t0: self.t0, t1: self.t1, y0: first(&self.y0), y1: first(&self.y1), h: self.h, k: self.k.each_ref().map(first), dense: self.dense, whole: self.whole, beside: false, shape: self.shape, more: self.more.iter().map(first).collect() }
    }
    fn end_slope(&mut self, problem: &mut impl Problem<N>) {
        self.k[12] = problem.slope(self.t0 + self.h * C[11], &self.y1);
        self.dense = false;
    }
    /// State inside the step.
    pub fn at(&mut self, t: f64, problem: &mut impl Problem<N>) -> At<N> {
        if self.is_point() { return (self.t1, self.y1); }
        if !self.dense { self.prepare(problem); }
        self.inside(t)
    }
    /// Whether the step is too short to interpolate.
    pub(crate) fn is_point(&self) -> bool { (self.t1 - self.t0).abs() <= self.t1.abs().next_up() - self.t1.abs() }
    /// State in a step that is prepared or too short to interpolate, also a little beyond it.
    pub(crate) fn kept(&self, t: f64) -> [f64; N] { if self.is_point() { self.y1 } else { self.inside(t).1 } }
    /// The same once the step is prepared, also a little beyond it.
    pub(crate) fn inside(&self, t: f64) -> At<N> {
        let length = self.t1 - self.t0;
        let (since, left) = (t - self.t0, self.t1 - t);
        let theta = since / length;
        if self.shape == Shape::Classical {
            let four = theta * 4.0;
            let (mut y, c) = if theta <= 0.5 {
                let (four, s) = (theta * theta * 4.0, since / 6.0);
                (self.y0, [s * (four - theta * 9.0 + 6.0), s * (theta * 6.0 - four), s * (four - theta * 3.0)])
            } else {
                let s = left / 6.0;
                (self.y1, [s * (theta * (-four + 5.0) - 1.0), s * (theta * (four - 2.0) - 2.0), s * (theta * (-four - 1.0) - 1.0)])
            };
            self.add_four(&mut y, c);
            return (t, y);
        }
        if self.shape != Shape::DormandPrince853 { return (t, self.inside_other(t)); }
        let eta = 1.0 - theta;
        // start from the nearer end
        let (mut y, f) = if theta <= 0.5 {
            let f1 = since * eta;
            let f2 = f1 * theta;
            let f3 = f2 * eta;
            let f4 = f3 * theta;
            let f5 = f4 * eta;
            (self.y0, [since, f1, f2, f3, f4, f5, f5 * theta])
        } else {
            let f1 = left * theta;
            let f2 = f1 * theta;
            let f3 = f2 * eta;
            let f4 = f3 * theta;
            let f5 = f4 * eta;
            (self.y1, [-left, f1, f2, f3, f4, f5, f5 * theta])
        };
        for (s, d) in &D {
            let p = (1..7).fold(f[0] * d[0], |p, j| p + f[j] * d[j]);
            for (y, k) in y.iter_mut().zip(&self.k[*s]) { *y += p * k; }
        }
        // Hipparchus also adds the stages without weight, which shows only at the ends, in the sign of a zero, and where slopes are not finite
        let from = if self.whole || since == 0.0 || left == 0.0 { 0 } else { self.quiet() };
        if N > from { add_nothing(&mut y, from, &self.k[1..5], f[1..].iter().fold(f[0] * 0.0, |p, f| p + f * 0.0)); }
        (t, y)
    }
    /// Adds the slopes of the classical method, of which the two in the middle have the same weight.
    fn add_four(&self, y: &mut [f64; N], [a, b, c]: [f64; 3]) { for (k, w) in self.k.iter().zip([a, b, b, c]) { for (y, k) in y.iter_mut().zip(k) { *y += w * k; } } }
    /// Slope of the interpolated state, once `at` was called for this step.
    pub(crate) fn rates(&self, t: f64) -> [f64; N] {
        if !self.dense || self.is_point() { return self.k[12]; }
        let length = self.t1 - self.t0;
        let theta = (t - self.t0) / length;
        if self.shape == Shape::Classical {
            let (rest, turned) = (1.0 - theta, 1.0 - theta * 2.0);
            let mut rates = [0.0; N];
            self.add_four(&mut rates, [rest * turned, theta * rest * 2.0, -theta * turned]);
            return rates;
        }
        if self.shape != Shape::DormandPrince853 { return self.rates_other(t); }
        let (twice, square) = (2.0 * theta, theta * theta);
        let f = [
            1.0 - twice, theta * (2.0 - 3.0 * theta), twice * (theta * (twice - 3.0) + 1.0), square * (theta * (5.0 * theta - 8.0) + 3.0),
            square * (theta * (theta * (15.0 - 6.0 * theta) - 12.0) + 3.0), square * (theta * (theta * (theta * (18.0 - 7.0 * theta) - 15.0) + 4.0)),
        ];
        let mut rates = [0.0; N];
        for (s, d) in &D {
            let q = (1..7).fold(d[0], |q, j| q + f[j - 1] * d[j]);
            for (r, k) in rates.iter_mut().zip(&self.k[*s]) { *r += q * k; }
        }
        if self.beside { add_nothing(&mut rates, MAIN, &self.k[1..5], 0.0); }
        rates
    }
}

/// The steps of an integration, from which the state at any time can be interpolated later, as Hipparchus'
/// `DenseOutputModel`. An event splits a step into pieces.
#[derive(Clone, Default)]
pub struct Recording<const N: usize> {
    steps: Vec<Step<N>>,
    /// Start, end and number of the step.
    pieces: Vec<(f64, f64, usize)>,
    /// Where the search starts, which decides between pieces that meet.
    near: usize,
    /// Events in the step that is not yet accepted, and whether the last of them ends it.
    marks: Vec<f64>,
    cut: bool,
}

impl<const N: usize> Recording<N> {
    pub(crate) fn event(&mut self, t: f64) { self.marks.push(t); }
    pub(crate) fn cut(&mut self) { self.cut = true; }
    pub(crate) fn accept(&mut self, step: &mut Step<N>, problem: &mut impl Problem<N>) {
        if !step.is_point() && !step.dense { step.prepare(problem); }
        let mut from = step.t0;
        for to in self.marks.drain(..).chain((!std::mem::take(&mut self.cut)).then_some(step.t1)) {
            self.pieces.push((from, to, self.steps.len()));
            from = to;
        }
        self.steps.push(step.clone());
    }
    /// Start and end.
    fn span(&self) -> Option<(f64, f64)> { Some((self.pieces.first()?.0, self.pieces.last()?.1)) }

    /// State and slope at a time, extrapolated outside.
    pub fn at(&self, t: f64) -> Option<([f64; N], [f64; N])> { Some(self.of(self.find(t)?, t)) }
    fn of(&self, piece: usize, t: f64) -> ([f64; N], [f64; N]) {
        let step = &self.steps[self.pieces[piece].2];
        (step.kept(t), step.rates(t))
    }
    /// The number of the step that a piece belongs to.
    pub(crate) fn step_of(&self, piece: usize) -> usize { self.pieces[piece].2 }
    /// Whether a time next to the ends can be extrapolated. A step without length has only the state at its end; Orekit's propagator fails there or never returns.
    pub(crate) fn reaches(&self, t: f64) -> bool { self.find(t).is_some() && self.held(t).is_none() }
    /// The time of the state that Orekit gives for this one, if that is another: the end of a step without length.
    pub(crate) fn held(&self, t: f64) -> Option<f64> { self.find(t).map(|i| &self.steps[self.pieces[i].2]).filter(|step| step.is_point() && t != step.t1).map(|step| step.t1) }
    /// The time of all states of a piece without length.
    pub(crate) fn only(&self, piece: usize) -> Option<f64> { let step = &self.steps[self.pieces[piece].2]; step.is_point().then_some(step.t1) }
    /// The same if the search was somewhere else before, as in Orekit after each question.
    pub(crate) fn at_from(&self, t: f64, near: &mut Option<usize>) -> Option<([f64; N], [f64; N])> {
        self.asked(t, near).map(|piece| self.of(piece, t))
    }
    /// Which piece that is. There are two where an event changed the state.
    pub(crate) fn asked(&self, t: f64, near: &mut Option<usize>) -> Option<usize> {
        *near = Some(self.find_from(near.unwrap_or(self.near), t)?);
        *near
    }

    /// Starts the search as Orekit does, which first asks for the earliest time. `end` is where the integration ended, which may be before the end of its last step.
    pub fn ready(&mut self, earliest: f64, end: f64) {
        if let Some(last) = self.pieces.last_mut() { last.1 = end; }
        self.near = self.pieces.len().saturating_sub(1);
        self.near = self.find(earliest).unwrap_or(self.near);
    }

    /// The piece with a time. Where pieces meet, which one that is depends on the search, so it takes the way of Hipparchus.
    fn find(&self, t: f64) -> Option<usize> { self.find_from(self.near, t) }
    fn find_from(&self, near: usize, t: f64) -> Option<usize> {
        let (start, end) = self.span()?;
        let forward = end >= start;
        let before = |x: f64, y: f64| if forward { x < y } else { x > y };
        let side = |i: usize| { let (a, b, _) = self.pieces[i]; if before(t, a) { -1 } else if before(b, t) { 1 } else { 0 } };
        let middle = |i: usize| 0.5 * (self.pieces[i].0 + self.pieces[i].1);
        let (mut low, mut high) = (0, self.pieces.len() - 1);
        if side(low) <= 0 { return Some(low); }
        if side(high) >= 0 { return Some(high); }
        let (mut t_low, mut t_high) = (middle(low), middle(high));
        let mut i = near;
        while high - low > 5 {
            match side(i) {
                -1 => (high, t_high) = (i, middle(i)),
                1 => (low, t_low) = (i, middle(i)),
                _ => return Some(i),
            }
            let half = (low + high) / 2;
            let t_half = middle(half);
            i = if (t_half - t_low).abs() < 1e-6 || (t_high - t_half).abs() < 1e-6 { half } else {
                // where a parabola through the three times puts this one
                let (d12, d23, d13) = (t_high - t_half, t_half - t_low, t_high - t_low);
                let (dt1, dt2, dt3) = (t - t_high, t - t_half, t - t_low);
                let x = ((dt2 * dt3 * d23) * high as f64 - (dt1 * dt3 * d13) * half as f64 + (dt1 * dt2 * d12) * low as f64) / (d12 * d23 * d13);
                x.round_ties_even() as usize
            };
            // keeps off the ends
            i = i.max((low + 1).max((9 * low + high) / 10)).min((high - 1).min((low + 9 * high) / 10));
        }
        (low..=high).find(|&i| side(i) <= 0)
    }
}

const ORDER: f64 = 8.0;

/// Where a step ends: at its own end, unless an event stops or restarts the integration before.
struct Next<const N: usize> { t: f64, y: [f64; N], slope: [f64; N], until: f64, stop: bool, restarted: bool }

/// Looks for events in a step. `started` tells whether that was done in a step before, and `wanted` which times are wanted and how many of them the problem was told.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn settle<const N: usize, P: Problem<N>>(step: &mut Step<N>, problem: &mut P, (wanted, told): (&[f64], &mut usize), events: &mut [EventState<f64>], started: bool, occurred: &mut Vec<Occurrence>,
    changes: &mut Vec<(Occurrence, [f64; N])>) -> Result<Next<N>, Failure> {
    let mut next = Next { t: step.t1, y: step.y1, slope: step.k[12], until: step.t1, stop: false, restarted: false };
    let lost = |lost: Lost<f64>| Failure::Event(lost.at(), lost.error());
    if !started {
        let from = (step.t0, (step.y0, Place::Start));
        for (i, e) in events.iter_mut().enumerate() { e.begin(i, &from, &mut Stretch { step, problem, wanted, told }).map_err(lost)?; }
    }
    problem.stepped(step);
    if events.is_empty() { return Ok(next); }
    let (from, to) = ((step.t0, (step.y0, Place::Start)), (step.t1, (step.y1, Place::End)));
    let action = walk(events, from, to, &mut Stretch { step, problem, wanted, told }, occurred).map_err(lost)?;
    if let Some((action, (te, (ye, _)))) = action {
        (next.t, next.y, next.until, next.stop, next.restarted) = (te, ye, te, action == Action::Stop, action != Action::Stop);
        if next.stop { next.slope = step.rates(te); }
        if let Some(event) = occurred.last().filter(|_| next.restarted) {
            changes.push((*event, ye));
            problem.meets(|| step.rates(te));
            (next.t, next.y) = problem.restart(event, &ye);
            next.slope = problem.slope(next.t, &next.y);
            problem.begins(next.t, &next.y, &next.slope, true);
        }
    }
    Ok(next)
}

/// Integrates from 0 to `end`. `output` is called with the index and state for each of the times `wanted`, which
/// must be in the order of integration; those beyond the end are skipped. It also gets a function for the slope there, as
/// interpolated.
pub fn integrate<const N: usize, P: Problem<N>>(problem: &mut P, y0: &[f64; N], end: f64, steps: &Steps<N>, wanted: &[f64],
    mut output: impl FnMut(usize, &[f64; N], &dyn Fn() -> [f64; N])) -> Result<Outcome<N>, Failure> {
    let (times, mut told) = (wanted, 0);
    let mut wanted = wanted.iter().copied().enumerate().peekable();
    if end == 0.0 {
        while let Some((i, _)) = wanted.next_if(|w| w.1 == 0.0) { if problem.tells() { problem.wanted(i, 0.0, y0, || [f64::NAN; N]); } output(i, y0, &|| [f64::NAN; N]); }
        return Ok(Outcome { t: 0.0, y: *y0, slope: [f64::NAN; N], calls: 0, events: Vec::new(), changes: Vec::new() });
    }
    let forward = end > 0.0;
    let past_end = |t: f64| if forward { t >= end } else { t <= end };
    let tolerance = |i: usize, scale: f64| steps.absolute[i] + steps.relative[i] * scale;
    let limit = |h: f64| -> Result<f64, Failure> {
        if h.abs() < steps.min { Err(Failure::StepTooSmall(h.abs(), steps.min)) } else { Ok(h.clamp(-steps.max, steps.max)) }
    };
    let growth = |error: f64| 10.0f64.min(0.2f64.max(0.9 * pow(error, -1.0 / ORDER)));

    let mut problem = Counted { problem, calls: 0 };
    let mut events: Vec<EventState<f64>> = problem.events().into_iter().map(|e| EventState::new(e, forward, 0.0)).collect();
    let mut occurred = Vec::new();
    let first = problem.slope(0.0, y0);
    problem.begins(0.0, y0, &first, false);
    let mut step = Step { t0: 0.0, t1: 0.0, y0: *y0, y1: *y0, h: 0.0, k: [[0.0; N]; 16], dense: false, whole: problem.whole(), beside: P::BESIDE, shape: Shape::DormandPrince853, more: Vec::new() };
    step.k[0] = first;
    let mut next = first_step(&mut problem, 0.0, y0, &first, forward, steps, std::array::from_fn(|i| tolerance(i, y0[i].abs())), ORDER);
    if next.is_nan() { return Err(Failure::NotANumber(0.0)); }
    let (mut started, mut changes) = (false, Vec::new());
    let always = problem.every_point() || step.whole;
    let onward = forward || problem.overdue();
    loop {
        // try steps until the error is acceptable
        let mut every_point;
        let error = loop {
            let mut h = next;
            if past_end(step.t0 + h) { h = end - step.t0; }
            step.h = h;
            for (s, row) in A.iter().enumerate() {
                step.y1 = step.state(row, s + 1);
                // the last stage is the slope at the end of the step, only needed if it is accepted
                if s < 11 { step.k[s + 1] = problem.slope(step.t0 + h * C[s], &step.y1); }
            }
            every_point = problem.doubts(&step.y1) || always;
            if every_point {
                step.end_slope(&mut problem);
                step.prepare(&mut problem);
                if P::BESIDE || step.whole && N > MAIN { step.y1 = step.state(A[11], 16); }
            }
            let lost = every_point && step.is_lost(P::CONTROLLED);
            let error = error::<N>(P::CONTROLLED, &step.k, &step.y0, &step.y1, h, tolerance);
            if error.is_nan() || lost { return Err(Failure::NotANumber(step.t0 + h)); }
            if error < 1.0 { break error; }
            if !every_point && problem.may_refuse() {
                step.end_slope(&mut problem);
                step.prepare(&mut problem);
                if step.k[12..].iter().any(|k| k[..P::CONTROLLED].iter().any(|r| r.is_nan())) { return Err(Failure::NotANumber(step.t0 + h)); }
            }
            next = limit(h * growth(error))?;
        };
        step.t1 = step.t0 + step.h;
        if !every_point { step.end_slope(&mut problem); }

        let Next { t, y, slope, until, stop, restarted } = settle(&mut step, &mut problem, (times, &mut told), &mut events, started, &mut occurred, &mut changes)?;
        started = true;
        problem.accepted(&mut step);
        // the state at a restart belongs to the next step, which may start from another one
        while let Some((i, w)) = wanted.next_if(|w| if onward { w.1 < until } else { w.1 > until } || w.1 == until && (!restarted || problem.shows_end(w.0))) {
            let (t, y) = step.at(w, &mut problem);
            if problem.tells() && i >= told { problem.wanted(i, w, &y, || step.rates(t)); told = i + 1; }
            output(i, &y, &|| step.rates(t));
        }
        let reached = !restarted && (t - end).abs() < end.abs().next_up() - end.abs();
        if stop || reached { return Ok(Outcome { t, y, slope, calls: problem.calls, events: occurred, changes }); }
        let scaled = step.h * growth(error);
        next = if past_end(t + scaled) && scaled.abs() < steps.min { scaled } else { limit(scaled)? };
        if past_end(t + next) { next = end - t; }
        (step.t0, step.y0, step.k[0]) = (t, y, slope);
    }
}

/// One step of the classical Runge-Kutta method from the time `t`, with the slope there: the state at its end and all four slopes.
#[inline(always)]
pub(crate) fn classical<const N: usize>(t: f64, y: &[f64; N], h: f64, k0: [f64; N], mut slope: impl FnMut(f64, &[f64; N]) -> [f64; N]) -> ([f64; N], [[f64; N]; 4]) {
    let mut stage = |after: f64, k: &[f64; N], scale: f64| slope(after, &std::array::from_fn(|j| y[j] + h * (k[j] * scale)));
    let k1 = stage(t + h * 0.5, &k0, 0.5);
    let k2 = stage(t + h * 0.5, &k1, 0.5);
    let k3 = stage(t + h, &k2, 1.0);
    (std::array::from_fn(|j| y[j] + h * (1.0 / 6.0 * k0[j] + 1.0 / 3.0 * k1[j] + 1.0 / 3.0 * k2[j] + 1.0 / 6.0 * k3[j])), [k0, k1, k2, k3])
}

/// Integrates from 0 to `end` with the classical Runge-Kutta method in steps of the same length, except for the last one.
pub(crate) fn integrate_evenly<const N: usize, P: Problem<N>>(problem: &mut P, y0: &[f64; N], end: f64, length: f64) -> Result<Outcome<N>, Failure> {
    let ulp = end.abs().next_up() - end.abs();
    // the limit on the number of steps is not in Orekit, which goes on for ever
    let steps = end.abs() / length;
    if end.abs() < 1000.0 * ulp { return Err(Failure::WayTooShort(end.abs())); }
    if steps.is_nan() || steps > 1e8 { return Err(Failure::TooManySteps(length)); }
    let past = |t: f64| if end > 0.0 { t >= end } else { t <= end };
    let mut problem = Counted { problem, calls: 0 };
    let mut step = Step { t0: 0.0, t1: 0.0, y0: *y0, y1: *y0, h: length.copysign(end), k: [[0.0; N]; 16], dense: true, whole: false, beside: P::BESIDE, shape: Shape::Classical, more: Vec::new() };
    if past(step.h) { step.h = end; }
    let mut events: Vec<EventState<f64>> = problem.events().into_iter().map(|e| EventState::new(e, end > 0.0, 0.0)).collect();
    let (mut occurred, mut changes, mut started) = (Vec::new(), Vec::new(), false);
    step.k[0] = problem.slope(0.0, y0);
    problem.begins(0.0, y0, &step.k[0], false);
    loop {
        let (y1, four) = classical(step.t0, &step.y0, step.h, step.k[0], |t, y| problem.slope(t, y));
        step.k[..4].copy_from_slice(&four);
        (step.t1, step.y1) = (step.t0 + step.h, y1);
        if y1.iter().any(|x| x.is_nan()) { return Err(if problem.is_lost() { Failure::Unnoticed(step.t1) } else { Failure::NotANumber(step.t1) }); }
        step.k[12] = problem.slope(step.t1, &y1);
        if problem.is_lost() { return Err(Failure::Unnoticed(step.t1)); }
        let Next { t, y, slope, stop, restarted, .. } = settle(&mut step, &mut problem, (&[], &mut 0), &mut events, started, &mut occurred, &mut changes)?;
        started = true;
        problem.accepted(&mut step);
        if stop || !restarted && (t - end).abs() < ulp { return Ok(Outcome { t, y, slope, calls: problem.calls, events: occurred, changes }); }
        (step.t0, step.y0, step.k[0]) = (t, y, slope);
        if past(step.t0 + step.h) { step.h = end - step.t0; }
    }
}

struct Counted<'a, P> { problem: &'a mut P, calls: u32 }

impl<const N: usize, P: Problem<N>> Problem<N> for Counted<'_, P> {
    const CONTROLLED: usize = P::CONTROLLED;
    const BESIDE: bool = P::BESIDE;
    #[inline(always)]
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] { self.calls += 1; self.problem.slope(t, y) }
    fn events(&self) -> Vec<Event> { self.problem.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.problem.switch(event, t, y) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.problem.sign(event, t, y) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.problem.exact(event, t) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.problem.max_check(event, t, y) }
    fn show(&mut self, slope: impl FnOnce() -> [f64; N]) { self.problem.show(slope) }
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action { self.problem.respond(event, y, action) }
    fn meets(&mut self, slope: impl FnOnce() -> [f64; N]) { self.problem.meets(slope) }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) { self.problem.restart(event, y) }
    fn begins(&mut self, t: f64, y: &[f64; N], slope: &[f64; N], again: bool) { self.problem.begins(t, y, slope, again); }
    fn every_point(&self) -> bool { self.problem.every_point() }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.problem.doubts(y) }
    fn may_refuse(&self) -> bool { self.problem.may_refuse() }
    fn shows_end(&self, wanted: usize) -> bool { self.problem.shows_end(wanted) }
    fn overdue(&self) -> bool { self.problem.overdue() }
    fn whole(&self) -> bool { self.problem.whole() }
    fn is_lost(&self) -> bool { self.problem.is_lost() }
    fn give_up(&mut self, t: f64, y: &[f64; N]) { self.problem.give_up(t, y) }
    fn start_again(&mut self, t: f64, y: &[f64; N]) { self.problem.start_again(t, y) }
    fn stepped(&mut self, step: &mut Step<N>) { self.problem.stepped(step) }
    fn accepted(&mut self, step: &mut Step<N>) { self.problem.accepted(step) }
    fn tells(&self) -> bool { self.problem.tells() }
    fn wanted(&mut self, index: usize, t: f64, y: &[f64; N], slope: impl FnOnce() -> [f64; N]) { self.problem.wanted(index, t, y, slope) }
}

/// How many numbers a motion has. Those beyond are integrated beside it, and many of them are zeros.
const MAIN: usize = 7;

/// Orekit also adds the slopes whose weight is zero. That matters for the sign of a zero and for slopes that are infinite, which is only looked at for the numbers after the first `from`.
#[inline]
fn add_nothing<'k, const N: usize>(sum: &mut [f64; N], from: usize, left: impl IntoIterator<Item = &'k [f64; N]>, weight: f64) {
    for k in left { for (sum, k) in sum[from..].iter_mut().zip(&k[from..]) { *sum += weight * k; } }
}

/// y + h * (weighted sum of slopes), where the method has so many slopes before this one. Those with a weight of zero count for the numbers after the first `from`.
#[inline(always)]
fn weighted<const N: usize>(y: &[f64; N], h: f64, row: &[(usize, f64)], k: &[[f64; N]; 16], stages: usize, from: usize) -> [f64; N] {
    let mut sum = k[row[0].0].map(|v| v * row[0].1);
    for &(s, w) in &row[1..] { for i in 0..N { sum[i] += k[s][i] * w; } }
    if N > from { add_nothing(&mut sum, from, (0..stages).filter(|s| row.iter().all(|r| r.0 != *s)).map(|s| &k[s]), 0.0); }
    std::array::from_fn(|i| y[i] + h * sum[i])
}

#[inline(always)]
fn error<const N: usize>(controlled: usize, k: &[[f64; N]; 16], y0: &[f64; N], y1: &[f64; N], h: f64, tolerance: impl Fn(usize, f64) -> f64) -> f64 {
    let (mut e1, mut e2) = (0.0, 0.0);
    let sum = |e: &[(usize, f64); 8], i: usize| e[1..].iter().fold(e[0].1 * k[0][i], |a, &(s, w)| a + w * k[s][i]);
    for i in 0..controlled {
        let tol = tolerance(i, y0[i].abs().max(y1[i].abs()));
        let (a, b) = (sum(&E1, i) / tol, sum(&E2, i) / tol);
        e1 += a * a;
        e2 += b * b;
    }
    let den = e1 + 0.01 * e2;
    h.abs() * e1 / (controlled as f64 * if den <= 0.0 { 1.0 } else { den }).sqrt()
}

/// First step size of a method of this order, from the sizes of the first and second derivatives relative to the tolerances.
#[allow(clippy::too_many_arguments)]
pub(crate) fn first_step<const N: usize, P: Problem<N>>(problem: &mut P, t: f64, y: &[f64; N], dy: &[f64; N], forward: bool,
    steps: &Steps<N>, scale: [f64; N], order: f64) -> f64 {
    let size = |v: &[f64; N]| (0..P::CONTROLLED).fold(0.0, |a, i| { let r = v[i] / scale[i]; a + r * r });
    let sign = |h: f64| if forward { h } else { -h };
    let (y2, dy2) = (size(y), size(dy));
    let h = if y2 < 1.0e-10 || dy2 < 1.0e-10 { 1.0e-6 } else { 0.01 * (y2 / dy2).sqrt() };
    let h = sign(if h > steps.max { steps.max } else { h });
    let dy1 = problem.slope(t + h, &std::array::from_fn(|i| y[i] + h * dy[i]));
    let ddy = size(&std::array::from_fn(|i| dy1[i] - dy[i])).sqrt() / h;
    // the first trial may end where a force has no value, for example inside a body, and Orekit then gives up
    if ddy.is_nan() { return ddy; }
    let largest = dy2.sqrt().max(ddy);
    let h1 = if largest < 1.0e-15 { 1.0e-6f64.max(0.001 * h.abs()) } else { pow(0.01 / largest, 1.0 / order) };
    sign((100.0 * h.abs()).min(h1).max(1.0e-12 * t.abs()).max(steps.min).min(steps.max))
}
