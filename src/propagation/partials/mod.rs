//! State transition matrix and derivatives with respect to parameters of the forces, integrated along with the orbit.
//!
//! They follow the steps chosen for the orbit alone, as in Orekit, so asking for them does not change the orbit.
mod forces;
pub(super) use forces::Along;
use forces::Partials;

use super::{integrate, Event, Failure, Forces, Motion, Occurrence, Outcome, Problem, State, Steps, Variables, Work};
use crate::time::Epoch;

pub const IDENTITY: [[f64; 6]; 6] = {
    let mut m = [[0.0; 6]; 6];
    let mut i = 0;
    while i < 6 { m[i][i] = 1.0; i += 1; }
    m
};

/// A parameter to differentiate with respect to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameter {
    /// Of the central body: of the Newtonian attraction, the gravity field, the tides and relativity together.
    CentralAttraction,
    DragCoefficient,
    ReflectionCoefficient,
    /// Thrust (N) of the burn with this number, for a constant rate of change of the mass.
    Thrust(usize),
}

/// Derivatives at one date: how the Cartesian state (m, m/s) changes with the start and with the parameters.
#[derive(Clone, Copy, Debug)]
pub struct Tangent<'a>(&'a [f64]);

impl Tangent<'_> {
    /// Rows for x, y, z, vx, vy, vz; one column for each starting value.
    pub fn matrix(&self) -> [[f64; 6]; 6] { std::array::from_fn(|i| std::array::from_fn(|j| self.0[6 * i + j])) }
    /// Derivative with respect to parameter `k`.
    pub fn column(&self, k: usize) -> [f64; 6] { std::array::from_fn(|i| self.0[36 + 6 * k + i]) }
}

/// Orbit, then the matrix by rows, then the columns of the parameters.
struct Variation<'a> { motion: Motion<'a>, partials: Partials<'a> }

const fn size(parameters: usize) -> usize { 7 + 36 + 6 * parameters }

fn orbit<const N: usize>(y: &[f64; N]) -> &State { y.first_chunk().expect("the orbit comes first") }

impl<const N: usize> Problem<N> for Variation<'_> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        let mut slope = [0.0; N];
        slope[..7].copy_from_slice(&motion);
        let factor = &self.partials.factor;
        let (matrix, columns) = slope[7..].split_at_mut(36);
        let (m, c) = y[7..].split_at(36);
        multiply::<6>(factor, m, matrix);
        for ((c, slope), extra) in c.chunks_exact(6).zip(columns.chunks_exact_mut(6)).zip(&self.partials.columns) {
            multiply::<1>(factor, c, slope);
            for i in 0..3 { slope[3 + i] += extra[i]; }
        }
        slope
    }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.motion.switch(event, t, orbit(y)) }
    fn max_check(&self, event: usize, t: f64) -> Option<f64> { self.motion.max_check(event, t) }
    /// The derivatives go on as they were, as in Orekit: an impulse changes them only through later forces.
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let (t, state) = self.motion.restart(event, orbit(y));
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        (t, y)
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
}

/// Rate of change of `W` columns of derivatives, given those of the acceleration.
#[inline(always)]
fn multiply<const W: usize>(factor: &[[f64; 6]; 3], x: &[f64], out: &mut [f64]) {
    let (x, out) = (&x[..6 * W], &mut out[..6 * W]);
    out[..3 * W].copy_from_slice(&x[3 * W..]);
    for (f, out) in factor.iter().zip(out[3 * W..].chunks_exact_mut(W)) {
        let mut sum = [0.0; W];
        for j in 0..W { sum[j] = f[0] * x[j]; }
        for k in 1..6 { for j in 0..W { sum[j] += f[k] * x[k * W + j]; } }
        out.copy_from_slice(&sum);
    }
}

/// [`super::propagate`] with derivatives. `first` holds those of the Cartesian state at the start with respect to the
/// variables wanted: the identity for derivatives with respect to that state itself. `output` also gets the derivatives, as
/// does `last` at the end. At most 16 parameters.
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_partials(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &[[f64; 6]; 6], parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    let work = Work { firing: forces.maneuvers.map_or(Vec::new(), |m| m.firing(start, forward)), ..Work::default() };
    let motion = Motion { forces, variables, start, forward, work, left_range: false };
    let variation = Variation { motion, partials: Partials::new(parameters) };
    let span = end.since(start);
    // the number of parameters is rounded up to one of a few sizes; the columns left over stay zero
    match parameters.len() {
        0 => run::<{ size(0) }>(variation, state, first, span, steps, &wanted, output, last),
        1 => run::<{ size(1) }>(variation, state, first, span, steps, &wanted, output, last),
        2 => run::<{ size(2) }>(variation, state, first, span, steps, &wanted, output, last),
        3 | 4 => run::<{ size(4) }>(variation, state, first, span, steps, &wanted, output, last),
        5..=8 => run::<{ size(8) }>(variation, state, first, span, steps, &wanted, output, last),
        9..=16 => run::<{ size(16) }>(variation, state, first, span, steps, &wanted, output, last),
        _ => Err(Failure::TooManyParameters),
    }
}

#[allow(clippy::too_many_arguments)]
fn run<const N: usize>(mut variation: Variation, state: &State, first: &[[f64; 6]; 6], end: f64, steps: &Steps<7>, wanted: &[f64],
    mut output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let mut y = [0.0; N];
    y[..7].copy_from_slice(state);
    y[7..43].copy_from_slice(first.as_flattened());
    let mut limits = Steps { min: steps.min, max: steps.max, absolute: [0.0; N], relative: [0.0; N] };
    limits.absolute[..7].copy_from_slice(&steps.absolute);
    limits.relative[..7].copy_from_slice(&steps.relative);
    let outcome = integrate(&mut variation, &y, end, &limits, wanted, |i, y| output(i, orbit(y), Tangent(&y[7..])));
    if variation.motion.left_range { return Err(Failure::Singular); }
    let Outcome { t, y, calls, events } = outcome?;
    last(orbit(&y), Tangent(&y[7..]));
    Ok(Outcome { t, y: *orbit(&y), calls, events })
}
