//! The other integrators of Hipparchus: Runge-Kutta methods with steps of the same length or with error control, and the shapes of their steps, from which states inside are interpolated.
use super::{first_step, settle, Counted, Failure, Next, Outcome, Problem, Step, Steps};
use super::super::dp853;
use super::super::events::{EventState, Occurrence};
use crate::frames::heap::apart;
use crate::math::fast::pow;
use std::array::from_fn;

/// Methods whose steps all have the same length, except for the last one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Even { Euler, Midpoint, ClassicalRungeKutta, Gill, ThreeEighths, Luther }

/// Methods that choose their steps by their errors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Adaptive {
    DormandPrince853, DormandPrince54, HighamHall54, GraggBulirschStoer,
    /// With how many steps are remembered, from 2 to [`super::adams::MOST`]. Each start and each restart after an event takes steps of [`Self::DormandPrince853`] first.
    AdamsBashforth(usize), AdamsMoulton(usize),
}

/// An integrator with its settings.
#[derive(Clone, Copy, Debug)]
pub enum Scheme<const N: usize> { Adaptive(Adaptive, Steps<N>), /** With the length of the steps (s). */ Even(Even, f64) }

impl<const N: usize> From<Steps<N>> for Scheme<N> { fn from(steps: Steps<N>) -> Self { Self::Adaptive(Adaptive::DormandPrince853, steps) } }

impl Scheme<7> {
    /// The same for more numbers, which have no tolerances.
    pub(crate) fn widened<const N: usize>(&self) -> Scheme<N> {
        match self { Self::Adaptive(method, steps) => Scheme::Adaptive(*method, super::super::partials::widened(steps)), Self::Even(method, length) => Scheme::Even(*method, *length) }
    }
}

impl<const N: usize> Scheme<N> {
    /// Integrates from 0 to `end`, without output on the way.
    pub fn integrate(&self, problem: &mut impl Problem<N>, y: &[f64; N], end: f64) -> Result<Outcome<N>, Failure> {
        match self {
            // these two in functions of their own, or their steps would take stack beside those of the other methods
            Self::Adaptive(Adaptive::DormandPrince853, steps) => apart(|| super::integrate(problem, y, end, steps, &[], |_, _, _| ())),
            Self::Even(Even::ClassicalRungeKutta, length) => apart(|| super::integrate_evenly(problem, y, end, length.abs())),
            _ if end == 0.0 => Ok(Outcome { t: 0.0, y: *y, slope: [f64::NAN; N], calls: 0, events: Vec::new(), changes: Vec::new() }),
            Self::Even(method, length) => evenly(problem, y, end, *method, length.abs()),
            Self::Adaptive(Adaptive::GraggBulirschStoer, steps) => super::bulirsch_stoer::integrate(problem, y, end, steps),
            Self::Adaptive(Adaptive::AdamsBashforth(n), steps) => super::adams::integrate(problem, y, end, steps, *n, false),
            Self::Adaptive(Adaptive::AdamsMoulton(n), steps) => super::adams::integrate(problem, y, end, steps, *n, true),
            Self::Adaptive(Adaptive::DormandPrince54, steps) => embedded(problem, y, end, steps, Shape::DormandPrince54),
            Self::Adaptive(Adaptive::HighamHall54, steps) => embedded(problem, y, end, steps, Shape::HighamHall54),
        }
    }
}

/// How the state inside a step is found, which each method does in its own way.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in super::super) enum Shape { DormandPrince853, Classical, Euler, Midpoint, Gill, ThreeEighths, Luther, DormandPrince54, HighamHall54, /** A polynomial, in `Step::more`. */ Polynomial, /** A Taylor series about the end, in `Step::more`. */ Nordsieck }

/// Whether two times are the same for an integrator that has to end at `end`.
pub(super) fn ulp(x: f64) -> f64 { x.abs().next_up() - x.abs() }

/// Orekit's integrators refuse to go only a little way.
pub(super) fn far_enough(t: f64, end: f64) -> Result<(), Failure> { if (t - end).abs() < 1000.0 * ulp(t.abs().max(end.abs())) { Err(Failure::WayTooShort((t - end).abs())) } else { Ok(()) } }

/// An integration under way: its problem, the events and the current step.
pub(super) struct Run<'p, P, const N: usize> { pub problem: Counted<'p, P>, events: Vec<EventState<f64>>, occurred: Vec<Occurrence>, changes: Vec<(Occurrence, [f64; N])>, started: bool, pub end: f64, pub step: Step<N> }

/// Whether the integration has ended, and whether it goes on from another state than that at the end of the step.
pub(super) struct Accepted { pub done: bool, pub restarted: bool }

impl<'p, P: Problem<N>, const N: usize> Run<'p, P, N> {
    pub fn new(problem: &'p mut P, y: &[f64; N], end: f64, shape: Shape) -> Result<Self, Failure> {
        far_enough(0.0, end)?;
        let mut problem = Counted { problem, calls: 0 };
        let events = problem.events().into_iter().map(|e| EventState::new(e, end > 0.0, 0.0)).collect();
        let mut step = Step { t0: 0.0, t1: 0.0, y0: *y, y1: *y, h: 0.0, k: [[0.0; N]; 16], dense: true, whole: false, beside: P::BESIDE, shape, more: Vec::new() };
        step.k[0] = whole(problem.slope(0.0, y), 0.0, P::CONTROLLED)?;
        problem.begins(0.0, y, &step.k[0], false);
        Ok(Self { problem, events, occurred: Vec::new(), changes: Vec::new(), started: false, end, step })
    }
    pub fn forward(&self) -> bool { self.end > 0.0 }
    /// Whether a time is at the end or beyond.
    pub fn past(&self, t: f64) -> bool { if self.forward() { t >= self.end } else { t <= self.end } }
    /// A step that does not go beyond the end.
    pub fn fitting(&self, h: f64) -> f64 { if self.past(self.step.t0 + h) { self.end - self.step.t0 } else { h } }
    pub fn slope(&mut self, t: f64, y: &[f64; N]) -> Result<[f64; N], Failure> { whole(self.problem.slope(t, y), t, P::CONTROLLED) }

    /// Takes the step, of which all is known, and goes to where the next one starts. `last` says that it was meant to be the last one, which holds unless there was an event.
    pub fn accept(&mut self, last: bool) -> Result<Accepted, Failure> {
        let before = self.occurred.len();
        let Next { t, y, slope, stop, restarted, .. } = settle(&mut self.step, &mut self.problem, (&[], &mut 0), &mut self.events, self.started, &mut self.occurred, &mut self.changes)?;
        self.started = true;
        self.problem.accepted(&mut self.step);
        (self.step.t0, self.step.y0, self.step.k[0]) = (t, y, slope);
        let reached = last && self.occurred.len() == before || (t - self.end).abs() < ulp(self.end);
        Ok(Accepted { done: stop || !restarted && reached, restarted })
    }
    pub fn outcome(self) -> Outcome<N> { Outcome { t: self.step.t0, y: self.step.y0, slope: self.step.k[0], calls: self.problem.calls, events: self.occurred, changes: self.changes } }
}

/// The slope, or an error where a force has none. What goes along beside the first `controlled` numbers may be no numbers, as where Orekit loses its matrices.
fn whole<const N: usize>(slope: [f64; N], t: f64, controlled: usize) -> Result<[f64; N], Failure> { if slope[..controlled].iter().any(|x| x.is_nan()) { Err(Failure::NotANumber(t)) } else { Ok(slope) } }

impl<const N: usize> Steps<N> {
    pub(super) fn tolerance(&self, i: usize, scale: f64) -> f64 { self.absolute[i] + self.relative[i] * scale }
    /// Keeps a step within the limits. One that is too small is an error, unless it may be small: then it is the least one.
    pub(super) fn filter(&self, h: f64, forward: bool, small: bool) -> Result<f64, Failure> {
        if h.abs() < self.min && !small { return Err(Failure::StepTooSmall(h.abs(), self.min)); }
        let h = if h.abs() >= self.min || h.is_nan() { h } else if forward { self.min } else { -self.min };
        Ok(if h > self.max { self.max } else if h < -self.max { -self.max } else { h })
    }
    /// The step after one with this length and error, which is known to begin at `t`.
    pub(super) fn after(&self, h: f64, t: f64, end: f64) -> Result<f64, Failure> {
        let past = |t: f64| if end > 0.0 { t >= end } else { t <= end };
        let h = self.filter(h, end > 0.0, past(t + h))?;
        Ok(if past(t + h) { end - t } else { h })
    }
}

/// The square mean of what a function gives for each controlled component.
pub(super) fn mean_square<P: Problem<N>, const N: usize>(mut ratio: impl FnMut(usize) -> f64) -> f64 { ((0..P::CONTROLLED).fold(0.0, |sum, i| { let r = ratio(i); sum + r * r }) / P::CONTROLLED as f64).sqrt() }

/// The coefficients of an explicit Runge-Kutta method: when its stages are, how each comes from those before, and how all make the step.
struct Tableau { c: Vec<f64>, a: Vec<Vec<f64>>, b: Vec<f64> }

impl Tableau {
    fn of(shape: Shape) -> Self {
        let new = |c: &[f64], a: &[&[f64]], b: &[f64]| Self { c: c.to_vec(), a: a.iter().map(|row| row.to_vec()).collect(), b: b.to_vec() };
        let (r, q) = (2.0f64.sqrt(), 21.0f64.sqrt());
        match shape {
            Shape::Midpoint => new(&[1.0 / 2.0], &[&[1.0 / 2.0]], &[0.0, 1.0]),
            Shape::Gill => new(&[1.0 / 2.0, 1.0 / 2.0, 1.0], &[&[1.0 / 2.0], &[(r - 1.0) / 2.0, (2.0 - r) / 2.0], &[0.0, -r / 2.0, (2.0 + r) / 2.0]], &[1.0 / 6.0, (2.0 - r) / 6.0, (2.0 + r) / 6.0, 1.0 / 6.0]),
            Shape::ThreeEighths => new(&[1.0 / 3.0, 2.0 / 3.0, 1.0], &[&[1.0 / 3.0], &[-1.0 / 3.0, 1.0], &[1.0, -1.0, 1.0]], &[1.0 / 8.0, 3.0 / 8.0, 3.0 / 8.0, 1.0 / 8.0]),
            Shape::Luther => new(&[1.0, 1.0 / 2.0, 2.0 / 3.0, (7.0 - q) / 14.0, (7.0 + q) / 14.0, 1.0], &[
                &[1.0], &[3.0 / 8.0, 1.0 / 8.0], &[8.0 / 27.0, 2.0 / 27.0, 8.0 / 27.0],
                &[(-21.0 + 9.0 * q) / 392.0, (-56.0 + 8.0 * q) / 392.0, (336.0 - 48.0 * q) / 392.0, (-63.0 + 3.0 * q) / 392.0],
                &[(-1155.0 - 255.0 * q) / 1960.0, (-280.0 - 40.0 * q) / 1960.0, (0.0 - 320.0 * q) / 1960.0, (63.0 + 363.0 * q) / 1960.0, (2352.0 + 392.0 * q) / 1960.0],
                &[(330.0 + 105.0 * q) / 180.0, (120.0 + 0.0 * q) / 180.0, (-200.0 + 280.0 * q) / 180.0, (126.0 - 189.0 * q) / 180.0, (-686.0 - 126.0 * q) / 180.0, (490.0 - 70.0 * q) / 180.0],
            ], &[1.0 / 20.0, 0.0, 16.0 / 45.0, 0.0, 49.0 / 180.0, 49.0 / 180.0, 1.0 / 20.0]),
            Shape::DormandPrince54 => new(&[1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0], &[
                &[1.0 / 5.0], &[3.0 / 40.0, 9.0 / 40.0], &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0], &[19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0],
                &[9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0], &[35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
            ], &[35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0, 0.0]),
            Shape::HighamHall54 => new(&[2.0 / 9.0, 1.0 / 3.0, 1.0 / 2.0, 3.0 / 5.0, 1.0, 1.0], &[
                &[2.0 / 9.0], &[1.0 / 12.0, 1.0 / 4.0], &[1.0 / 8.0, 0.0, 3.0 / 8.0], &[91.0 / 500.0, -27.0 / 100.0, 78.0 / 125.0, 8.0 / 125.0],
                &[-11.0 / 20.0, 27.0 / 20.0, 12.0 / 5.0, -36.0 / 5.0, 5.0], &[1.0 / 12.0, 0.0, 27.0 / 32.0, -4.0 / 3.0, 125.0 / 96.0, 5.0 / 48.0],
            ], &[1.0 / 12.0, 0.0, 27.0 / 32.0, -4.0 / 3.0, 125.0 / 96.0, 5.0 / 48.0, 0.0]),
            // only Euler's method is left; the others have formulas of their own
            _ => new(&[], &[], &[1.0]),
        }
    }

    /// Computes the slopes of all stages after the first one and the state at the end of the step.
    fn stages<P: Problem<N>, const N: usize>(&self, run: &mut Run<P, N>) -> Result<(), Failure> {
        let (t, y, h) = (run.step.t0, run.step.y0, run.step.h);
        for (s, (c, row)) in self.c.iter().zip(&self.a).enumerate() {
            let at = moved(&y, h, row, &run.step.k);
            run.step.k[s + 1] = run.slope(t + h * c, &at)?;
        }
        (run.step.t1, run.step.y1) = (t + h, moved(&y, h, &self.b, &run.step.k));
        Ok(())
    }
}

/// y + h * (weighted sum of slopes).
fn moved<const N: usize>(y: &[f64; N], h: f64, weights: &[f64], k: &[[f64; N]; 16]) -> [f64; N] { from_fn(|i| y[i] + h * (1..weights.len()).fold(k[0][i] * weights[0], |sum, l| sum + k[l][i] * weights[l])) }

/// Integrates in steps of the same length.
fn evenly<const N: usize, P: Problem<N>>(problem: &mut P, y: &[f64; N], end: f64, method: Even, length: f64) -> Result<Outcome<N>, Failure> {
    // the limit on the number of steps is not in Orekit, which goes on for ever
    let steps = end.abs() / length;
    if steps.is_nan() || steps > 1e8 { return Err(Failure::TooManySteps(length)); }
    let shape = match method { Even::Midpoint => Shape::Midpoint, Even::Gill => Shape::Gill, Even::ThreeEighths => Shape::ThreeEighths, Even::Luther => Shape::Luther, Even::Euler | Even::ClassicalRungeKutta => Shape::Euler };
    let first = length.copysign(end);
    let mut run = Run::new(problem, y, end, shape).map_err(|why| at_end(why, if first.abs() < end.abs() { first } else { end }))?;
    let tableau = Tableau::of(shape);
    run.step.h = run.fitting(first);
    loop {
        tableau.stages(&mut run).map_err(|why| at_end(why, run.step.t0 + run.step.h))?;
        if run.step.y1.iter().any(|x| x.is_nan()) { return Err(Failure::NotANumber(run.step.t1)); }
        run.step.k[12] = run.slope(run.step.t1, &{ run.step.y1 }).map_err(|why| at_end(why, run.step.t1 + run.step.h))?;
        if run.accept(false)?.done { return Ok(run.outcome()); }
        run.step.h = run.fitting(run.step.h);
    }
}

/// Weights of the slopes in the errors, by the number of the slope, for methods of order 5.
fn error_weights(shape: Shape) -> Vec<(usize, f64)> {
    if shape == Shape::DormandPrince54 { return vec![(0, 71.0 / 57600.0), (2, -71.0 / 16695.0), (3, 71.0 / 1920.0), (4, -17253.0 / 339200.0), (5, 22.0 / 525.0), (6, -1.0 / 40.0)]; }
    [-1.0 / 20.0, 0.0, 81.0 / 160.0, -6.0 / 5.0, 25.0 / 32.0, 1.0 / 16.0, -1.0 / 10.0].into_iter().enumerate().collect()
}

/// Hipparchus looks at the numbers only at the end of a step.
pub(super) fn at_end(why: Failure, t: f64) -> Failure { if let Failure::NotANumber(_) = why { Failure::NotANumber(t) } else { why } }

fn growth(error: f64, order: f64) -> f64 { 10.0f64.min(0.2f64.max(0.9 * pow(error, -1.0 / order))) }

/// Integrates with one of the two methods of order 5 with an estimate of order 4.
fn embedded<const N: usize, P: Problem<N>>(problem: &mut P, y: &[f64; N], end: f64, steps: &Steps<N>, shape: Shape) -> Result<Outcome<N>, Failure> {
    // without a slope at the start there is no length for the first step
    let mut run = Run::new(problem, y, end, shape).map_err(|why| at_end(why, f64::NAN))?;
    let (tableau, weights) = (Tableau::of(shape), error_weights(shape));
    let mut h = first_step(&mut run.problem, 0.0, y, &{ run.step.k[0] }, end > 0.0, steps, from_fn(|i| steps.tolerance(i, y[i].abs())), 5.0);
    loop {
        let error = loop {
            run.step.h = run.fitting(h);
            tableau.stages(&mut run).map_err(|why| at_end(why, run.step.t0 + run.step.h))?;
            let Step { k, y0, y1, h: tried, .. } = &run.step;
            let error = mean_square::<P, N>(|i| {
                let sum = weights[1..].iter().fold(weights[0].1 * k[0][i], |sum, (s, w)| sum + w * k[*s][i]);
                tried * sum / steps.tolerance(i, y0[i].abs().max(y1[i].abs()))
            });
            if error.is_nan() { return Err(Failure::NotANumber(run.step.t1)); }
            if error < 1.0 { break error; }
            h = steps.filter(run.step.h * growth(error, 5.0), end > 0.0, false)?;
        };
        // the last stage of one of them is the slope at the end
        run.step.k[12] = if shape == Shape::DormandPrince54 { run.step.k[6] } else { run.slope(run.step.t1, &{ run.step.y1 })? };
        if run.accept(false)?.done { return Ok(run.outcome()); }
        h = steps.after(run.step.h * growth(error, 5.0), run.step.t0, end)?;
    }
}

/// The first steps of Dormand and Prince's method of order 8 from a time on, for the methods that remember steps: times, states and slopes. Events are not looked for.
pub(super) fn starting<P: Problem<N>, const N: usize>(run: &mut Run<P, N>, count: usize, steps: &Steps<N>) -> Result<Vec<(f64, [f64; N], [f64; N])>, Failure> {
    let (mut t, mut y, end) = (run.step.t0, run.step.y0, run.end);
    far_enough(t, end)?;
    let mut k = [[0.0; N]; 16];
    k[0] = run.slope(t, &y).map_err(|why| at_end(why, f64::NAN))?;
    let mut h = first_step(&mut run.problem, t, &y, &k[0], end > 0.0, steps, from_fn(|i| steps.tolerance(i, y[i].abs())), 8.0);
    let mut found = vec![(t, y, k[0])];
    loop {
        let (next, error) = loop {
            if run.past(t + h) { h = end - t; }
            let mut next = y;
            for (s, row) in dp853::A.iter().enumerate() {
                next = super::weighted(&y, h, row, &k, s + 1, super::MAIN);
                if s < 11 { k[s + 1] = run.slope(t + h * dp853::C[s], &next).map_err(|why| at_end(why, t + h))?; }
            }
            k[12] = run.slope(t + h * dp853::C[11], &next).map_err(|why| at_end(why, t + h))?;
            // these serve nothing here, but a force may refuse the points, and Hipparchus adds the slopes with a weight of zero, which shows if they are no numbers
            if run.problem.every_point() { for (s, (row, c)) in dp853::DENSE_A.iter().zip(&dp853::DENSE_C).enumerate() { k[13 + s] = run.slope(t + h * c, &super::weighted(&y, h, row, &k, 13 + s, super::MAIN))?; } }
            let error = super::error::<N>(P::CONTROLLED, &k, &y, &next, h, |i, scale| steps.tolerance(i, scale));
            if error.is_nan() || k[13..].iter().any(|k| k[..P::CONTROLLED].iter().any(|r| !r.is_finite())) { return Err(Failure::NotANumber(t + h)); }
            if error < 1.0 { break (next, error); }
            h = steps.filter(h * growth(error, 8.0), end > 0.0, false)?;
        };
        (t, y, k[0]) = (t + h, next, k[12]);
        found.push((t, y, k[0]));
        if found.len() == count { return Ok(found); }
        if (t - end).abs() < ulp(end) { return Err(Failure::TooShort(t)); }
        h = steps.after(h * growth(error, 8.0), t, end)?;
    }
}

impl<const N: usize> Step<N> {
    /// The state inside the step for the methods of this file.
    pub(super) fn inside_other(&self, t: f64) -> [f64; N] {
        let (since, left) = (t - self.t0, self.t1 - t);
        let theta = since / (self.t1 - self.t0);
        match self.shape {
            Shape::Polynomial => return self.polynomial(since, theta).0,
            Shape::Nordsieck => return self.taylor(t).0,
            _ => (),
        }
        let first = theta <= 0.5;
        let mut y = if first { self.y0 } else { self.y1 };
        self.add_slopes(&mut y, &state_weights(self.shape, theta, since, left, first));
        y
    }
    /// The slope inside the step for the methods of this file.
    pub(super) fn rates_other(&self, t: f64) -> [f64; N] {
        let since = t - self.t0;
        let theta = since / (self.t1 - self.t0);
        match self.shape {
            Shape::Polynomial => return self.polynomial(since, theta).1,
            Shape::Nordsieck => return self.taylor(t).1,
            _ => (),
        }
        let mut rates = [0.0; N];
        self.add_slopes(&mut rates, &slope_weights(self.shape, theta));
        rates
    }
    fn add_slopes(&self, y: &mut [f64; N], weights: &([f64; 7], usize)) { for (k, w) in self.k.iter().zip(&weights.0[..weights.1]) { for (y, k) in y.iter_mut().zip(k) { *y += w * k; } } }
}

/// Fills up with zeros, and says how many weights there are.
fn weights<const M: usize>(w: [f64; M]) -> ([f64; 7], usize) { (from_fn(|i| w.get(i).copied().unwrap_or(0.0)), M) }

/// Weights of the slopes in the state, which is counted from the nearer end of the step.
fn state_weights(shape: Shape, theta: f64, since: f64, left: f64, first: bool) -> ([f64; 7], usize) {
    let less = 1.0 - 0.5f64.sqrt();
    let more = 1.0 + 0.5f64.sqrt();
    match (shape, first) {
        (Shape::Midpoint, true) => weights([theta * left, theta * since]),
        (Shape::Midpoint, false) => weights([left * theta, -left * (1.0 + theta)]),
        (Shape::Gill, _) => {
            let twice = 2.0 * theta;
            let four = twice * twice;
            let (s, middle, one, last) = if first {
                let s = since / 6.0;
                (s, s * (6.0 * theta - four), s * (6.0 - 9.0 * theta + four), -3.0 * theta + four)
            } else {
                let s = left / -6.0;
                (s, s * (2.0 + twice - four), s * (1.0 - 5.0 * theta + four), 1.0 + theta + four)
            };
            weights([one, middle * less, middle * more, s * last])
        }
        (Shape::ThreeEighths, _) => {
            let four = 4.0 * theta * theta;
            if first {
                let s = since / 8.0;
                weights([s * (8.0 - 15.0 * theta + 2.0 * four), 3.0 * s * (5.0 * theta - four), 3.0 * s * theta, s * (-3.0 * theta + four)])
            } else {
                let s = left / -8.0;
                weights([s * (1.0 - 7.0 * theta + 2.0 * four), 3.0 * s * (1.0 + theta - four), 3.0 * s * (1.0 + theta), s * (1.0 + theta + four)])
            }
        }
        (Shape::Luther, _) => {
            let (x, q) = (theta, 21.0f64.sqrt());
            if first {
                weights([
                    1.0 + x * (-27.0 / 5.0 + x * (12.0 + x * (-47.0 / 4.0 + x * 21.0 / 5.0))),
                    0.0,
                    x * (-104.0 / 15.0 + x * (320.0 / 9.0 + x * (-152.0 / 3.0 + x * 112.0 / 5.0))),
                    x * (162.0 / 25.0 + x * (-162.0 / 5.0 + x * (243.0 / 5.0 + x * -567.0 / 25.0))),
                    x * ((833.0 + 343.0 * q) / 300.0 + x * ((-637.0 - 357.0 * q) / 90.0 + x * ((392.0 + 287.0 * q) / 60.0 + x * (-49.0 - 49.0 * q) / 25.0))),
                    x * ((833.0 - 343.0 * q) / 300.0 + x * ((-637.0 + 357.0 * q) / 90.0 + x * ((392.0 - 287.0 * q) / 60.0 + x * (-49.0 + 49.0 * q) / 25.0))),
                    x * (3.0 / 10.0 + x * (-1.0 + x * (3.0 / 4.0))),
                ].map(|w| since * w))
            } else {
                weights([
                    -1.0 / 20.0 + x * (19.0 / 20.0 + x * (-89.0 / 20.0 + x * (151.0 / 20.0 + x * -21.0 / 5.0))),
                    0.0,
                    -16.0 / 45.0 + x * (-16.0 / 45.0 + x * (-328.0 / 45.0 + x * (424.0 / 15.0 + x * -112.0 / 5.0))),
                    x * (x * (162.0 / 25.0 + x * (-648.0 / 25.0 + x * 567.0 / 25.0))),
                    -49.0 / 180.0 + x * (-49.0 / 180.0 + x * ((2254.0 + 1029.0 * q) / 900.0 + x * ((-1372.0 - 847.0 * q) / 300.0 + x * (49.0 + 49.0 * q) / 25.0))),
                    -49.0 / 180.0 + x * (-49.0 / 180.0 + x * ((2254.0 - 1029.0 * q) / 900.0 + x * ((-1372.0 + 847.0 * q) / 300.0 + x * (49.0 - 49.0 * q) / 25.0))),
                    -1.0 / 20.0 + x * (-1.0 / 20.0 + x * (1.0 / 4.0 + x * (-3.0 / 4.0))),
                ].map(|w| left * w))
            }
        }
        (Shape::HighamHall54, true) => weights([
            since * (1.0 + theta * (-15.0 / 4.0 + theta * (16.0 / 3.0 - 5.0 / 2.0 * theta))),
            0.0,
            since * (theta * (459.0 / 32.0 + theta * (-243.0 / 8.0 + theta * 135.0 / 8.0))),
            since * (theta * (-22.0 + theta * (152.0 / 3.0 + theta * -30.0))),
            since * (theta * (375.0 / 32.0 + theta * (-625.0 / 24.0 + theta * 125.0 / 8.0))),
            since * (theta * (-5.0 / 16.0 + theta * 5.0 / 12.0)),
        ]),
        (Shape::HighamHall54, false) => {
            let (square, h) = (theta * theta, since / theta);
            weights([
                h * (-1.0 / 12.0 + theta * (1.0 + theta * (-15.0 / 4.0 + theta * (16.0 / 3.0 + theta * -5.0 / 2.0)))),
                0.0,
                h * (-27.0 / 32.0 + square * (459.0 / 32.0 + theta * (-243.0 / 8.0 + theta * 135.0 / 8.0))),
                h * (4.0 / 3.0 + square * (-22.0 + theta * (152.0 / 3.0 + theta * -30.0))),
                h * (-125.0 / 96.0 + square * (375.0 / 32.0 + theta * (-625.0 / 24.0 + theta * 125.0 / 8.0))),
                h * (-5.0 / 48.0 + square * (-5.0 / 16.0 + theta * 5.0 / 12.0)),
            ])
        }
        (Shape::DormandPrince54, _) => {
            let f1 = if first { since } else { -left };
            let f2 = if first { f1 * (1.0 - theta) } else { left * theta };
            let f3 = f2 * theta;
            quintic(f1, f2, f3, f3 * (1.0 - theta))
        }
        (_, true) => weights([since]),
        (_, false) => weights([-left]),
    }
}

/// Weights of the slopes in the interpolated slope.
fn slope_weights(shape: Shape, theta: f64) -> ([f64; 7], usize) {
    let twice = 2.0 * theta;
    match shape {
        Shape::Midpoint => weights([1.0 - twice, twice]),
        Shape::Gill => {
            let middle = twice * (1.0 - theta);
            weights([theta * (twice - 3.0) + 1.0, middle * (1.0 - 0.5f64.sqrt()), middle * (1.0 + 0.5f64.sqrt()), theta * (twice - 1.0)])
        }
        Shape::ThreeEighths => {
            let third = 0.75 * theta;
            weights([third * (4.0 * theta - 5.0) + 1.0, third * (5.0 - 6.0 * theta), third, third * (2.0 * theta - 1.0)])
        }
        Shape::Luther => {
            let (x, q) = (theta, 21.0f64.sqrt());
            weights([
                1.0 + x * (-54.0 / 5.0 + x * (36.0 + x * (-47.0 + x * 21.0))),
                0.0,
                x * (-208.0 / 15.0 + x * (320.0 / 3.0 + x * (-608.0 / 3.0 + x * 112.0))),
                x * (324.0 / 25.0 + x * (-486.0 / 5.0 + x * (972.0 / 5.0 + x * -567.0 / 5.0))),
                x * ((833.0 + 343.0 * q) / 150.0 + x * ((-637.0 - 357.0 * q) / 30.0 + x * ((392.0 + 287.0 * q) / 15.0 + x * (-49.0 - 49.0 * q) / 5.0))),
                x * ((833.0 - 343.0 * q) / 150.0 + x * ((-637.0 + 357.0 * q) / 30.0 + x * ((392.0 - 287.0 * q) / 15.0 + x * (-49.0 + 49.0 * q) / 5.0))),
                x * (3.0 / 5.0 + x * (-3.0 + x * 3.0)),
            ])
        }
        Shape::HighamHall54 => weights([
            1.0 + theta * (-15.0 / 2.0 + theta * (16.0 - 10.0 * theta)),
            0.0,
            theta * (459.0 / 16.0 + theta * (-729.0 / 8.0 + 135.0 / 2.0 * theta)),
            theta * (-44.0 + theta * (152.0 - 120.0 * theta)),
            theta * (375.0 / 16.0 + theta * (-625.0 / 8.0 + 125.0 / 2.0 * theta)),
            theta * 5.0 / 8.0 * (2.0 * theta - 1.0),
        ]),
        Shape::DormandPrince54 => quintic(1.0, 1.0 - twice, theta * (2.0 - 3.0 * theta), twice * (1.0 + theta * (twice - 3.0))),
        _ => weights([1.0]),
    }
}

/// Dormand and Prince's interpolation of order 5, with four functions of the time for the state or their derivatives for the slope.
fn quintic(f1: f64, f2: f64, f3: f64, f4: f64) -> ([f64; 7], usize) {
    const A: [f64; 6] = [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0];
    const D: [f64; 7] = [-12715105075.0 / 11282082432.0, 0.0, 87487479700.0 / 32700410799.0, -10690763975.0 / 1880347072.0, 701980252875.0 / 199316789632.0, -1453857185.0 / 822651844.0, 69997945.0 / 29380423.0];
    (from_fn(|i| match i {
        0 => f1 * A[0] - f2 * (A[0] - 1.0) + f3 * (2.0 * A[0] - 1.0) + f4 * D[0],
        1 => 0.0,
        6 => f4 * D[6] - f3,
        _ => f1 * A[i] - f2 * A[i] + f3 * (2.0 * A[i]) + f4 * D[i],
    }), 7)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mass on a spring.
    struct Spring;
    impl Problem<2> for Spring { fn slope(&mut self, _t: f64, y: &[f64; 2]) -> [f64; 2] { [y[1], -y[0]] } }

    /// A spring that notes when it is asked, wherever the points are if `everywhere`.
    struct Noting { everywhere: bool, times: Vec<f64> }
    impl Problem<2> for Noting {
        fn slope(&mut self, t: f64, y: &[f64; 2]) -> [f64; 2] {
            // all points are near the motion, also those that serve nothing; the first step is tried with Euler's method
            assert!(self.times.len() < 2 || (y[0] - t.cos()).abs() < 0.02, "{t} {y:?}");
            self.times.push(t);
            [y[1], -y[0]]
        }
        fn every_point(&self) -> bool { self.everywhere }
    }

    #[test]
    fn first_steps_ask_at_every_point_if_that_is_wanted() {
        let steps = Steps { min: 1e-6, max: 1.0, absolute: [1e-9; 2], relative: [1e-9; 2] };
        let [some, all] = [false, true].map(|everywhere| {
            let mut problem = Noting { everywhere, times: Vec::new() };
            let y = Scheme::Adaptive(Adaptive::AdamsBashforth(4), steps).integrate(&mut problem, &[1.0, 0.0], 5.0).unwrap().y;
            (y, problem.times)
        });
        assert_eq!(some.0, all.0);
        // three more for each of the two first steps, which may be tried again
        let more = all.1.len() - some.1.len();
        assert!(more >= 6 && more.is_multiple_of(3), "{more}");
    }

    #[test]
    fn all_methods_follow_a_spring() {
        let steps = Steps { min: 1e-6, max: 1.0, absolute: [1e-9; 2], relative: [1e-9; 2] };
        let adaptive = [Adaptive::DormandPrince853, Adaptive::DormandPrince54, Adaptive::HighamHall54, Adaptive::GraggBulirschStoer, Adaptive::AdamsBashforth(4), Adaptive::AdamsMoulton(5)];
        let even = [(Even::Euler, 0.2), (Even::Midpoint, 1e-3), (Even::ClassicalRungeKutta, 1e-6), (Even::Gill, 1e-6), (Even::ThreeEighths, 1e-6), (Even::Luther, 1e-9)];
        let schemes = adaptive.map(|m| (Scheme::Adaptive(m, steps), 1e-6)).into_iter().chain(even.map(|(m, off)| (Scheme::Even(m, 0.02), off)));
        for (scheme, off) in schemes {
            for end in [5.0f64, -5.0] {
                let done = scheme.integrate(&mut Spring, &[1.0, 0.0], end).unwrap();
                assert!((done.y[0] - end.cos()).abs() < off && (done.y[1] + end.sin()).abs() < off, "{scheme:?} {:?}", done.y);
                assert_eq!(done.t, end);
            }
        }
    }
}
