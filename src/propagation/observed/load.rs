//! Numbers that are integrated beside a motion (`SecondaryODE`). They follow its steps, whose size they do not decide, but they may change how it moves.
use crate::errors::{Error, Orekit};
use super::{accompany, first, Flow, Host, Jump, Pace, Shown, Silent, Turned};
use crate::propagation::{Action, Event, Failure, Occurrence, Outcome, Problem, State, Step};
use crate::propagator::{self, StepHandler, Watch};
use crate::time::Epoch;
use std::sync::Arc;

/// What decides how such numbers change.
pub(crate) trait Load {
    /// At the start of an integration to a time.
    fn begin(&mut self, end: f64, y: &State, x: &[f64]) -> Result<(), Error>;
    /// Writes how the numbers `x` change where the motion is at `y`. That changes by `motion`, to which something can be added. `flow` is there if the motion was asked for it.
    fn slope(&mut self, t: f64, y: &State, motion: &mut State, x: &[f64], out: &mut [f64], flow: Option<Flow>) -> Result<(), Error>;
    /// What becomes of the numbers where matrices jump.
    fn jump(&self, _jump: &Jump, _x: &mut [f64]) {}
    /// The numbers in a new state.
    fn adopt(&self, new: &propagator::State) -> Result<Vec<f64>, Error>;
}

/// Such numbers and their rates at a time in a step that was kept.
pub(crate) trait Stowed: Send + Sync { fn at(&self, step: usize, t: f64) -> [Vec<f64>; 2]; }

/// The numbers at the end of an integration with their rates, and the steps if they are wanted.
#[derive(Default)]
pub(crate) struct Landed { pub x: [Vec<f64>; 2], pub steps: Option<Arc<dyn Stowed>> }

impl Landed { pub fn x(&self) -> [&[f64]; 2] { self.x.each_ref().map(|x| &**x) } }

/// Shows a state with what is integrated beside it: the numbers and their rates.
pub(crate) type Laden<'x> = dyn Fn(f64, &State, &State, Turned, [&[f64]; 2]) -> Result<propagator::State, Error> + 'x;

/// Numbers to take along and what decides about them.
pub(crate) struct Freight<'x> { pub load: &'x mut dyn Load, pub x: Vec<f64> }

/// A motion with numbers beside it, of which there may be fewer than places.
struct Loaded<'x, P, const N: usize> { inner: P, load: &'x mut dyn Load, count: usize, steps: Option<Vec<Step<N>>>, failed: Option<Error>,
    /// The slope at the start, until the integration asks for it.
    ready: Option<[f64; N]> }

impl<P: Host<7>, const N: usize> Problem<N> for Loaded<'_, P, N> {
    const CONTROLLED: usize = 7;
    const BESIDE: bool = true;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        if let Some(known) = self.ready.take() { return known; }
        if self.failed.is_some() { return [f64::NAN; N]; }
        let mut motion = self.inner.slope(t, first(y));
        let mut slope = [0.0; N];
        if !motion.iter().any(|x| x.is_nan()) || self.inner.goes_on() {
            let to = 7 + self.count;
            if let Err(why) = self.load.slope(t, first(y), &mut motion, &y[7..to], &mut slope[7..to], self.inner.flow()) {
                // where the motion is lost already the integrator says so
                if why.is_orekit() || !y[..7].iter().any(|x| x.is_nan()) { self.failed = Some(why); }
                return [f64::NAN; N];
            }
        }
        slope[..7].copy_from_slice(&motion);
        slope
    }
    fn events(&self) -> Vec<Event> { self.inner.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.inner.switch(event, t, first(y)) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.inner.sign(event, t, first(y)) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.inner.exact(event, t) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.inner.max_check(event, t, first(y)) }
    fn show(&mut self, slope: impl FnOnce() -> [f64; N]) { self.inner.show(|| *first(&slope())) }
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action { self.inner.respond(event, first(y), action) }
    fn meets(&mut self, slope: impl FnOnce() -> [f64; N]) { self.inner.meets(|| *first(&slope())); }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let (t, motion) = self.inner.restart(event, first(y));
        let mut all = joined(&motion, &y[7..]);
        let Some((t, jump)) = self.inner.jump(t, &motion) else { return (t, all) };
        self.load.jump(&jump, &mut all[7..7 + self.count]);
        (t, all)
    }
    /// Equations may refuse any point.
    fn every_point(&self) -> bool { true }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.inner.doubts(first(y)) }
    fn may_refuse(&self) -> bool { true }
    fn begins(&mut self, t: f64, y: &[f64; N], slope: &[f64; N], again: bool) { self.inner.begins(t, first(y), first(slope), again); }
    fn start_again(&mut self, t: f64, y: &[f64; N]) { self.inner.start_again(t, first(y)); }
    fn whole(&self) -> bool { self.inner.whole() }
    fn is_lost(&self) -> bool { self.failed.is_some() || self.inner.is_lost() }
    fn stepped(&mut self, step: &mut Step<N>) { self.inner.stepped(&mut step.of_first()); }
    fn accepted(&mut self, step: &mut Step<N>) {
        self.inner.accepted(&mut step.of_first());
        if let Some(steps) = &mut self.steps { steps.push(step.clone()); }
    }
}

impl<P: Host<7>, const N: usize> Host<N> for Loaded<'_, P, N> {
    fn noted(&mut self, t: f64) { self.inner.noted(t); }
    fn adopt(&mut self, new: &propagator::State) -> Result<[f64; N], Error> {
        let motion = self.inner.adopt(new)?;
        self.load.adopt(new).map(|x| joined(&motion, &x)).inspect_err(|why| self.failed = Some(why.clone()))
    }
    fn resumed(&mut self, t: f64, y: &[f64; N]) { self.inner.resumed(t, first(y)); }
    fn is_over(&self) -> bool { self.failed.is_some() || self.inner.is_over() }
    fn gives_state(&self, event: usize) -> bool { self.inner.gives_state(event) }
    fn renews(&self, event: usize) -> bool { self.inner.renews(event) }
    fn lacks_terms(&self) -> bool { self.inner.lacks_terms() }
    fn goes_on(&self) -> bool { self.inner.goes_on() }
    fn looks_at_rates(&self, event: usize) -> bool { self.inner.looks_at_rates(event) }
}

/// The motion and then the numbers, as many as there are.
fn joined<const N: usize>(motion: &State, x: &[f64]) -> [f64; N] {
    let mut all = [0.0; N];
    all[..7].copy_from_slice(motion);
    all[7..7 + x.len()].copy_from_slice(x);
    all
}

struct Steps<const N: usize> { steps: Vec<Step<N>>, count: usize }

impl<const N: usize> Stowed for Steps<N> {
    fn at(&self, step: usize, t: f64) -> [Vec<f64>; 2] {
        let step = &self.steps[step];
        [step.kept(t), step.rates(t)].map(|all| all[7..7 + self.count].to_vec())
    }
}

/// [`accompany`] with numbers beside the motion or without. What is left of these comes at the end; their steps are kept if `keep` says so.
#[allow(clippy::too_many_arguments)]
pub(crate) fn carry<P: Host<7>>(problem: P, freight: Option<Freight>, show: &Laden, handler: Option<&mut (dyn StepHandler + '_)>, watch: Option<&mut Watch>, start: Epoch, y: &State, end: f64, pace: Pace<7>, keep: bool)
    -> Result<(Result<Outcome<7>, Failure>, P, Landed), Error> {
    let Some(Freight { load, x }) = freight else {
        let (done, problem) = accompany(problem, &|t, y, slope, turned| show(t, y, slope, turned, [&[]; 2]), handler, watch, start, y, end, pace)?;
        return Ok((done, problem, Landed::default()));
    };
    load.begin(end, y, &x)?;
    if end.is_infinite() { return Err(Orekit::CannotStartPropagationFromInfinity.into()); }
    // the number of places is one of a few sizes; those that are left over stay zero
    macro_rules! with { ($places:literal) => { carried::<P, { 7 + $places }>(problem, load, &x, show, handler, watch, start, y, end, pace, keep) } }
    match x.len() { 0..=12 => with!(12), 13..=60 => with!(60), 61..=MOST => with!(240), n => Err(Error::refused(format!("{n} numbers beside the motion are too many"))) }
}

/// How many numbers can go along.
const MOST: usize = 240;

#[allow(clippy::too_many_arguments)]
fn carried<P: Host<7>, const N: usize>(problem: P, load: &mut dyn Load, x: &[f64], show: &Laden, handler: Option<&mut (dyn StepHandler + '_)>, watch: Option<&mut Watch>, start: Epoch, y: &State, end: f64, pace: Pace<7>, keep: bool)
    -> Result<(Result<Outcome<7>, Failure>, P, Landed), Error> {
    let count = x.len();
    let beside = |y: &[f64; N]| y[7..7 + count].to_vec();
    let all: &Shown<N> = &|t, y, slope, turned| show(t, first(y), first(slope), turned, [&y[7..7 + count], &slope[7..7 + count]]);
    let mut loaded = Loaded::<P, N> { inner: problem, load, count, steps: keep.then(Vec::new), failed: None, ready: None };
    // equations that fail at the start do so before detectors and handlers hear of it
    let y = joined(y, x);
    loaded.ready = Some(loaded.slope(0.0, &y));
    if let Some(why) = loaded.failed { return Err(why); }
    let wide;
    let pace = match pace { Pace::By(scheme) => { wide = scheme.widened::<N>(); Pace::By(&wide) } Pace::Even(length) => Pace::Even(length) };
    let mut silent = Silent;
    let (done, loaded) = accompany(loaded, all, Some(handler.unwrap_or(&mut silent)), watch, start, &y, end, pace)?;
    if let Some(why) = loaded.failed { return Err(why); }
    let mut landed = Landed { x: Default::default(), steps: loaded.steps.map(|steps| Arc::new(Steps { steps, count }) as _) };
    let done = done.map(|done| {
        landed.x = [beside(&done.y), beside(&done.slope)];
        Outcome { t: done.t, y: *first(&done.y), slope: *first(&done.slope), calls: done.calls, events: done.events, changes: done.changes.into_iter().map(|(event, y)| (event, *first(&y))).collect() }
    });
    Ok((done, loaded.inner, landed))
}
