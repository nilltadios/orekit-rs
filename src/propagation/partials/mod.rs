//! State transition matrix and derivatives with respect to parameters of the forces, integrated along with the orbit.
//!
//! They follow the steps chosen for the orbit alone, as in Orekit, so asking for them does not change the orbit.
mod forces;
mod pointing;
pub(super) use forces::Along;
use forces::Partials;

use super::{integrate, Event, Failure, Forces, Motion, Occurrence, Outcome, Problem, State, Steps, Sunlight, Variables};
use crate::bodies::{Body, Moment};
use crate::math::gradient::{Gradient, Triple};
use crate::math::matrix::{Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::time::Epoch;

/// A parameter to differentiate with respect to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameter {
    /// Of the central body: of the Newtonian attraction, the gravity field, the tides and relativity together.
    CentralAttraction,
    DragCoefficient,
    ReflectionCoefficient,
    /// Gravitational coefficient of the pull with this number, for [`super::Pull::Absolute`] and [`super::Pull::Relative`].
    Attraction(usize),
    /// Thrust (N) of the burn with this number, for a constant rate of change of the mass.
    Thrust(usize),
}

/// Derivatives at one date: how the variables that are integrated change with the start and with the parameters.
#[derive(Clone, Copy, Debug)]
pub struct Tangent<'a>(&'a [f64]);

impl Tangent<'_> {
    /// One row for each variable, one column for each starting value.
    pub fn matrix(&self) -> Matrix6 { std::array::from_fn(|i| std::array::from_fn(|j| self.0[6 * i + j])) }
    /// Derivative with respect to parameter `k`.
    pub fn column(&self, k: usize) -> [f64; 6] { std::array::from_fn(|i| self.0[36 + 6 * k + i]) }
}

/// Orbit, then the matrix by rows, then the columns of the parameters.
struct Variation<'a> { motion: Motion<'a, 'a>, partials: Partials<'a> }

const fn size(parameters: usize) -> usize { 7 + 36 + 6 * parameters }

/// Where the matrix and each parameter start, and how many columns they have.
fn columns<const N: usize>() -> impl Iterator<Item = (usize, usize)> { std::iter::once((7, 6)).chain((43..N).step_by(6).map(|c| (c, 1))) }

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
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.motion.max_check(event, t, orbit(y)) }
    /// The derivatives change at the edges of the Earth's shadow only. They go on as they were through an impulse, as in
    /// Orekit, though its direction may depend on the state.
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let (mut t, state) = self.motion.restart(event, orbit(y));
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        if let Some(edge) = self.shadow_edge(event.event) {
            let date = self.motion.start.shifted(t);
            // Orekit goes on from the date
            t = date.since(self.motion.start);
            if let Some((jump, gradient)) = self.motion.jump(edge, date, &state) {
                let old = y;
                for (from, width) in columns::<N>() {
                    for (i, jump) in jump.iter().enumerate() {
                        for j in 0..width {
                            y[from + (3 + i) * width + j] += (0..6).fold(0.0, |sum, k| sum + jump * gradient[k] * old[from + k * width + j]);
                        }
                    }
                }
            }
        }
        (t, y)
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
}

impl Variation<'_> {
    /// Which edge of the shadow an event is, if any: 0 for the umbra or 1 for the penumbra.
    fn shadow_edge(&self, event: usize) -> Option<usize> {
        self.motion.forces.sunlight.as_ref()?;
        event.checked_sub(self.motion.forces.maneuvers.map_or(0, |m| m.impulses.len())).filter(|&i| i < Sunlight::EVENTS.len())
    }
}

impl Motion<'_, '_> {
    /// What happens to the derivatives where an edge of the shadow is crossed, since a change of the start also changes when
    /// that is: the change of the acceleration, and how much sooner the edge comes for a change of the state (s/m).
    ///
    /// Orekit takes the first over twice the accuracy of the date on both sides, so it is not zero though the force has no
    /// jump there.
    fn jump(&mut self, edge: usize, date: Epoch, y: &State) -> Option<([f64; 3], [f64; 6])> {
        // Orekit looks for the edge with derivatives by its value, which is another one here (NEW-5), and leaves the derivatives as they are if there is none
        if self.free.is_some() { return None; }
        let forces = self.forces;
        let y = self.variables.to_cartesian(y, forces.mu)?;
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let twice = Sunlight::EVENTS[edge].threshold * 2.0;
        let dt = if self.forward { -twice } else { twice };
        let [before, after] = [dt, -dt].map(|dt| {
            let p = p + v.scale(dt);
            forces.derivative_along(date.shifted(dt), &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], &mut self.work, &mut ())
        });
        let (light, ephemeris, earth) = forces.sunlight.as_ref()?;
        let spin = forces.to_earth_fixed(earth, date, &mut self.work);
        // derivatives with respect to the position and to time
        let fixed = |(p, dp): (Vector3, Vector3), axes: [Vector3; 3]| {
            let part = |of: fn(Vector3) -> f64| Gradient::<4> { v: of(p), d: [of(axes[0]), of(axes[1]), of(axes[2]), of(dp)] };
            Triple([part(|v| v.x), part(|v| v.y), part(|v| v.z)])
        };
        let axes = [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K].map(|e| spin.position(e));
        let (sun, moving) = ephemeris.position_velocity(Body::Sun, Moment::new(date));
        let angles = light.angles_of(fixed(spin.position_velocity(p, v), axes), fixed(spin.position_velocity(sun, moving), [Vector3::ZERO; 3]));
        let g = angles.separation - angles.earth;
        let [x, y, z, t] = if edge == 0 { g + angles.sun } else { g - angles.sun }.d;
        Some((std::array::from_fn(|i| after[3 + i] - before[3 + i]), [x, y, z, 0.0, 0.0, 0.0].map(|d| d * (1.0 / t))))
    }
}

/// Orbit, then the matrix by rows, then the derivatives with respect to the date of the start.
pub(super) struct EpochVariation<'a> { motion: Motion<'a, 'a>, partials: Partials<'a> }

impl<'a> EpochVariation<'a> { pub fn new(motion: Motion<'a, 'a>) -> Self { Self { motion, partials: Partials::new(&[], true) } } }

impl Problem<49> for EpochVariation<'_> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; 49]) -> [f64; 49] {
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        let mut slope = [0.0; 49];
        slope[..7].copy_from_slice(&motion);
        multiply::<6>(&self.partials.factor, &y[7..], &mut slope[7..]);
        let c = &y[43..];
        slope[43..46].copy_from_slice(&c[3..]);
        for i in 0..3 { slope[46 + i] = (0..6).fold(self.partials.epoch[i], |sum, k| sum + self.partials.factor[i][k] * c[k]); }
        slope
    }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; 49]) -> f64 { self.motion.switch(event, t, orbit(y)) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; 49]) -> Option<f64> { self.motion.max_check(event, t, orbit(y)) }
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
/// starting values wanted: the inverse of [`Variables::jacobian`] for those of the variables themselves. `output` also gets the derivatives, as
/// does `last` at the end. At most 16 parameters.
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_partials(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Matrix6, parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    if forces.more.is_some() { return Err(Failure::NoDerivatives); }
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    run_sized(Motion::new(forces, variables, start, forward, None)?, state, first, parameters, end.since(start), steps, &wanted, output, last)
}

/// The same for a motion without a central body.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_free<'a>(motion: Motion<'a, 'a>, state: &State, parameters: &'a [Parameter], span: f64, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(motion.start)).collect();
    run_sized(motion, state, &IDENTITY, parameters, span, steps, &wanted, output, last)
}

#[allow(clippy::too_many_arguments)]
fn run_sized<'a>(motion: Motion<'a, 'a>, state: &State, first: &Matrix6, parameters: &'a [Parameter], span: f64, steps: &Steps<7>, wanted: &[f64],
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let variation = Variation { partials: Partials::new(parameters, motion.free.is_some()), motion };
    // the number of parameters is rounded up to one of a few sizes; the columns left over stay zero
    match parameters.len() {
        0 => run::<{ size(0) }>(variation, state, first, span, steps, wanted, output, last),
        1 => run::<{ size(1) }>(variation, state, first, span, steps, wanted, output, last),
        2 => run::<{ size(2) }>(variation, state, first, span, steps, wanted, output, last),
        3 | 4 => run::<{ size(4) }>(variation, state, first, span, steps, wanted, output, last),
        5..=8 => run::<{ size(8) }>(variation, state, first, span, steps, wanted, output, last),
        9..=16 => run::<{ size(16) }>(variation, state, first, span, steps, wanted, output, last),
        _ => Err(Failure::TooManyParameters),
    }
}

#[allow(clippy::too_many_arguments)]
fn run<const N: usize>(mut variation: Variation, state: &State, first: &Matrix6, end: f64, steps: &Steps<7>, wanted: &[f64],
    mut output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    // Cartesian derivatives are integrated whatever the variables
    let (variables, mu) = (variation.motion.variables, variation.motion.forces.mu);
    let mut outside = false;
    let outcome = integrate(&mut variation, &with_derivatives(state, first), end, &widened::<N>(steps), wanted, |i, y, _| match in_variables(variables, mu, y) {
        Some(y) => output(i, orbit(&y), Tangent(&y[7..])),
        None => outside = true,
    });
    if outside { return Err(Failure::Singular); }
    if variation.motion.left_range { return Err(Failure::Singular); }
    let Outcome { t, y, slope, calls, events } = outcome?;
    let y = in_variables(variables, mu, &y).ok_or(Failure::Singular)?;
    last(orbit(&y), Tangent(&y[7..]));
    Ok(Outcome { t, y: *orbit(&y), slope: *orbit(&slope), calls, events })
}

/// Values and their rates of change: position, velocity and mass, and the derivatives.
pub(crate) struct Snapshot<'a> { pub state: &'a State, pub slope: &'a State, pub tangent: Tangent<'a>, pub tangent_slope: Tangent<'a> }

/// An orbit in Cartesian coordinates with its derivatives, which can be followed in several parts.
struct Course<'a, const N: usize> { forces: &'a Forces<'a>, parameters: &'a [Parameter], limits: Steps<N>, date: Epoch, y: [f64; N], slope: [f64; N] }

impl<'a, const N: usize> Course<'a, N> {
    fn new(forces: &'a Forces<'a>, parameters: &'a [Parameter], date: Epoch, state: &State, steps: &Steps<7>) -> Self {
        Self { forces, parameters, limits: widened(steps), date, y: with_derivatives(state, &IDENTITY), slope: [0.0; N] }
    }

    /// Goes on to `end`, starting with the first step anew as Orekit does.
    fn follow(&mut self, end: Epoch, wanted: &[Epoch], mut output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
        let start = self.date;
        if start == end { return Ok(()); }
        if self.forces.more.is_some() { return Err(Failure::NoDerivatives); }
        let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
        let forward = end >= start;
        let motion = Motion::new(self.forces, Variables::Cartesian, start, forward, None)?;
        let mut variation = Variation { motion, partials: Partials::new(self.parameters, false) };
        let span = end.since(start);
        let outcome = integrate(&mut variation, &self.y, span, &self.limits, &wanted, |i, y, slope| {
            let slope = slope();
            output(i, start.shifted(wanted[i]), Snapshot { state: orbit(y), slope: orbit(&slope), tangent: Tangent(&y[7..]), tangent_slope: Tangent(&slope[7..]) });
        });
        if variation.motion.left_range { return Err(Failure::Singular); }
        let Outcome { t, y, slope, .. } = outcome?;
        self.date = if t == span { end } else { start.shifted(t) };
        (self.y, self.slope) = (y, slope);
        Ok(())
    }

    fn reach(mut self, end: Epoch, output: impl FnOnce(Epoch, Snapshot)) -> Result<(), Failure> {
        self.follow(end, &[], |_, _, _| {})?;
        output(self.date, Snapshot { state: orbit(&self.y), slope: orbit(&self.slope), tangent: Tangent(&self.y[7..]), tangent_slope: Tangent(&self.slope[7..]) });
        Ok(())
    }
}

/// Follows an orbit from `start` over all dates `wanted`, for which it goes to `from` first and then to `to`. `output` gets the date by
/// which Orekit calls the state at each of them, and derivatives for the Cartesian state at the start and at most four parameters.
#[allow(clippy::too_many_arguments)]
pub(crate) fn follow(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, [from, to]: [Epoch; 2], steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
    match parameters.len() {
        0 => follow_with::<{ size(0) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        1 => follow_with::<{ size(1) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        2 => follow_with::<{ size(2) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        3 => follow_with::<{ size(3) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        4 => follow_with::<{ size(4) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        _ => Err(Failure::TooManyParameters),
    }
}

#[allow(clippy::too_many_arguments)]
fn follow_with<const N: usize>(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, [from, to]: [Epoch; 2], steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
    let mut course = Course::<N>::new(forces, parameters, start, state, steps);
    course.follow(from, &[], |_, _, _| {})?;
    course.follow(to, wanted, output)
}

/// Follows an orbit from `start` to `end` and gives `output` the same as [`follow`]. If they are equal, the rates are zero.
#[allow(clippy::too_many_arguments)]
pub(crate) fn reach(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, output: impl FnOnce(Epoch, Snapshot)) -> Result<(), Failure> {
    match parameters.len() {
        0 => Course::<{ size(0) }>::new(forces, parameters, start, state, steps).reach(end, output),
        1 => Course::<{ size(1) }>::new(forces, parameters, start, state, steps).reach(end, output),
        2 => Course::<{ size(2) }>::new(forces, parameters, start, state, steps).reach(end, output),
        3 => Course::<{ size(3) }>::new(forces, parameters, start, state, steps).reach(end, output),
        4 => Course::<{ size(4) }>::new(forces, parameters, start, state, steps).reach(end, output),
        _ => Err(Failure::TooManyParameters),
    }
}

/// The state, the matrix and zeros for the parameters.
fn with_derivatives<const N: usize>(state: &State, matrix: &Matrix6) -> [f64; N] {
    let mut y = [0.0; N];
    y[..7].copy_from_slice(state);
    y[7..43].copy_from_slice(matrix.as_flattened());
    y
}

/// The derivatives have no tolerances.
fn widened<const N: usize>(steps: &Steps<7>) -> Steps<N> {
    let mut limits = Steps { min: steps.min, max: steps.max, absolute: [0.0; N], relative: [0.0; N] };
    limits.absolute[..7].copy_from_slice(&steps.absolute);
    limits.relative[..7].copy_from_slice(&steps.relative);
    limits
}

/// Turns derivatives of Cartesian coordinates into those of the variables.
fn in_variables<const N: usize>(variables: Variables, mu: f64, y: &[f64; N]) -> Option<[f64; N]> {
    if variables == Variables::Cartesian { return Some(*y); }
    let jacobian = variables.jacobian(orbit(y), mu)?;
    let mut out = *y;
    for (from, width) in columns::<N>() {
        for (i, row) in jacobian.iter().enumerate() {
            for j in 0..width { out[from + i * width + j] = (0..6).fold(0.0, |sum, k| sum + row[k] * y[from + k * width + j]); }
        }
    }
    Some(out)
}
