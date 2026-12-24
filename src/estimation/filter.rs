//! Extended Kalman filter, as `KalmanEstimator`.
use super::smoother::{unscaled, Predicted, Step};
use super::timings::Timings;
use super::{rounded, Guess, Model, Noise, Observation, Unfit};
use crate::covariance::Place;
use crate::math::matrix::{by_transposed, dot, dot_by_four, identity, product, solve, transposed};
use crate::math::Vector3;
use crate::propagation::{reach, State};
use crate::time::Epoch;

pub(super) type Matrix = Vec<Vec<f64>>;

/// The orbit after the last measurement, and how well it is known.
pub struct Filter<'a> {
    pub(super) model: &'a Model<'a>,
    pub(super) date: Epoch, pub(super) state: State,
    /// Coefficients, thrusts and numbers of the observations.
    pub(super) parameters: Vec<f64>,
    /// First guesses and scales; those of the orbit follow it.
    pub(super) unknowns: Vec<Guess>,
    /// Scaled unknowns, the covariance of their errors, and what a step adds to it before it is scaled.
    pub(super) point: Vec<f64>, pub(super) covariance: Matrix, pub(super) noise: Noise<'a>,
    pub(super) count: usize,
    pub(super) steps: Option<Vec<Step>>,
    timings: Timings,
}

/// What a filter makes of a measurement.
#[derive(Clone, Copy, Debug)]
pub struct Filtered {
    /// What the measurement should have been, by the orbit before and after the correction.
    pub predicted: [f64; 6], pub corrected: [f64; 6],
    /// Whether it was left out as an outlier.
    pub left_out: bool,
}

impl<'a> Filter<'a> {
    /// Starts from an orbit in GCRF with its mass. `covariance` is that of position, velocity, parameters of the forces and numbers of the observations, and `noise` what
    /// each measurement adds to it at its date.
    pub fn new(model: &'a Model<'a>, date: Epoch, state: State, covariance: &[Vec<f64>], noise: Noise<'a>) -> Self {
        let unknowns = model.unknowns(&state);
        let covariance = scaled(covariance, &unknowns);
        Self { model, date, state, parameters: unknowns[6..].iter().map(|u| u.at(u.start)).collect(), point: unknowns.iter().map(|u| u.start).collect(), unknowns, covariance, noise, count: 0, steps: None, timings: Timings::new(model.forces, model.parameters) }
    }

    pub fn date(&self) -> Epoch { self.date }
    /// Position, velocity and mass.
    pub fn state(&self) -> &State { &self.state }
    /// Parameters of the forces and numbers of the observations, as far as they are looked for.
    pub fn parameters(&self) -> &[f64] { &self.parameters }
    /// Covariance of the position, velocity and parameters.
    pub fn covariance(&self) -> Matrix { unscaled(&self.covariance, &self.unknowns) }

    /// Adds to the covariance of a prediction what has come since the last measurement.
    pub(super) fn add_noise(&self, covariance: &mut Matrix, date: Epoch, state: &State, slope: &State) {
        let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
        let place = Place { position: part(state, 0), velocity: part(state, 3), acceleration: part(slope, 3) };
        let noise = self.noise.after(date.since(self.date), &place, self.model.forces.mu, None);
        add(covariance, &scaled(&noise, &self.unknowns));
    }

    /// Goes on to the date of a measurement and corrects the orbit and the parameters by it. After an error, the filter is as before.
    pub fn update(&mut self, o: &Observation) -> Result<Filtered, Unfit> {
        let model = self.model;
        let changed = model.changed(&self.parameters, &self.timings);
        let (coefficients, forces, others) = (model.parameters, model.forces(&changed), &self.parameters[model.parameters.len()..]);
        let width = o.quantity.width();
        // how the errors of the unknowns grow, and what the measurement tells about them
        let mut transition = identity(self.unknowns.len());
        let mut sight: Matrix = Vec::new();
        let mut found = None;
        reach(&forces, coefficients, self.date, &self.state, o.date, &model.steps(&self.state), |date, at| {
            let matrix = at.tangent.matrix();
            for (i, row) in transition.iter_mut().enumerate().take(6) {
                row[..6].copy_from_slice(&matrix[i]);
                for k in 0..coefficients.len() { row[6 + k] = at.tangent.column(k)[i]; }
            }
            let Some(estimate) = model.estimate(o, date, at.state, at.slope, others) else { return };
            sight = (0..width).map(|j| self.unknowns.iter().enumerate().map(|(c, u)| {
                let partial = if c < 6 { estimate.slopes[j][c] } else { estimate.by_parameter(o, j, c - 6, coefficients.len(), &at) };
                partial / o.sigma[j] * u.scale
            }).collect()).collect();
            found = Some((date, *at.state, *at.slope, estimate.value));
        }).map_err(Unfit::Propagation)?;
        let (date, mut state, slope, predicted) = found.ok_or(Unfit::Measurement(self.count))?;
        for (row, a) in transition.iter_mut().zip(&self.unknowns) { for (x, b) in row.iter_mut().zip(&self.unknowns) { *x = *x * b.scale / a.scale; } }

        // covariances of the prediction and of its difference from the measurement
        let cross = by_transposed(&self.covariance, &transition, dot);
        let mut covariance = product(&transition, &cross);
        self.add_noise(&mut covariance, date, &state, &slope);
        let mut before = None;
        if self.steps.is_some() {
            let point: Vec<f64> = self.point.iter().enumerate().map(|(i, x)| if i < 6 { 0.0 } else { *x }).collect();
            before = Some(Predicted::new(&point, &covariance, transposed(&cross))?);
        }
        let change = o.correct(&predicted, &sight, &mut covariance, self.count + 1)?;
        let left_out = change.is_none();
        let change = change.unwrap_or(vec![0.0; self.unknowns.len()]);

        for i in 0..6 {
            self.unknowns[i].value = state[i];
            self.point[i] = 0.0;
        }
        let known = 6 + coefficients.len();
        let (mut values, mut first) = (Vec::with_capacity(self.point.len()), Vec::with_capacity(self.point.len()));
        for (i, ((x, u), c)) in self.point.iter_mut().zip(&self.unknowns).zip(change).enumerate() {
            let moved = *x + c;
            first.push(u.at(moved));
            *x = rounded(moved, u);
            // Orekit rounds once more when it makes a propagator
            values.push(u.at(if i < known { *x } else { moved }));
        }
        for tried in [&first, &values] { self.timings.set(coefficients, &tried[6..]); }
        state[..6].copy_from_slice(&values[..6]);
        self.parameters = values.split_off(6);
        self.covariance = covariance;
        (self.date, self.state, self.count) = (date, state, self.count + 1);
        self.record(before, left_out, if left_out { dot } else { dot_by_four });
        let corrected = model.estimate(o, date, &state, &[0.0; 7], &self.parameters[coefficients.len()..]).map_or([f64::NAN; 6], |e| e.value);
        Ok(Filtered { predicted, corrected, left_out })
    }
}

impl Observation<'_> {
    /// How much the scaled unknowns change by measurement number `count`, given how it depends on them, `sight`, and the covariance of the prediction, which becomes that after the correction.
    /// `None` if it is an outlier.
    pub(super) fn correct(&self, predicted: &[f64; 6], sight: &Matrix, covariance: &mut Matrix, count: usize) -> Result<Option<Vec<f64>>, Unfit> {
        let width = self.quantity.width();
        let mut difference = product(sight, &by_transposed(covariance, sight, dot));
        for (i, row) in difference.iter_mut().enumerate() { row[i] += 1.0; }
        let expected: Vec<f64> = (0..width).map(|j| difference[j][j].sqrt()).collect();
        if self.is_outlier(predicted, count, None) || self.is_outlier(predicted, count, Some(&expected)) { return Ok(None); }

        let mut gain = product(sight, covariance);
        if !solve(&mut transposed(&difference), &mut gain, SINGULAR) { return Err(Unfit::Singular); }
        let gain = transposed(&gain);
        let innovation: Vec<f64> = (0..width).map(|j| (self.value[j] - predicted[j]) / self.sigma[j]).collect();
        let mut rest = product(&gain, sight);
        for (i, row) in rest.iter_mut().enumerate() {
            for x in &mut *row { *x = -*x; }
            row[i] += 1.0;
        }
        *covariance = by_transposed(&product(&rest, covariance), &rest, dot_by_four);
        add(covariance, &by_transposed(&gain, &gain, dot_by_four));
        Ok(Some(gain.iter().map(|row| dot_by_four(row, &innovation)).collect()))
    }
}

fn scaled(m: &[Vec<f64>], unknowns: &[Guess]) -> Matrix {
    m.iter().zip(unknowns).map(|(row, a)| row.iter().zip(unknowns).map(|(c, b)| c / (a.scale * b.scale)).collect()).collect()
}

pub(super) fn add(a: &mut Matrix, b: &Matrix) { for (a, b) in a.iter_mut().zip(b) { for (a, b) in a.iter_mut().zip(b) { *a += b; } } }

/// The difference between prediction and measurement tells nothing below this.
pub(super) const SINGULAR: f64 = 1e-15;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::{Quantity, Spread};
    use crate::frames::{Earth, Eop};
    use crate::measurements::Clock;
    use crate::propagation::{propagate, Forces, Steps, Variables};
    use crate::time::Utc;

    #[test]
    fn positions_correct_the_orbit() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, forces, start) = (Earth { utc, eop: Eop::EMPTY }, Forces { mu: 3.986004415e14, ..Forces::default() }, Epoch::J2000);
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-3, scale: 10.0, parameters: &[], others: &[] };
        let truth = [7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3, 500.0];
        let guess = std::array::from_fn(|i| truth[i] + [90.0, -50.0, 70.0, 0.05, -0.08, 0.03, 0.0][i]);
        let diagonal = |p: f64, v: f64| (0..6).map(|i| (0..6).map(|j| if i != j { 0.0 } else if i < 3 { p * p } else { v * v }).collect()).collect::<Vec<Vec<f64>>>();
        let noise = diagonal(1e-3, 1e-6);
        for spread in [None, Some(Spread::julier(6, 0.0))] {
            let mut filter = Filter::new(&model, start, guess, &diagonal(100.0, 0.1), Noise::Constant(&noise));
            filter.remember();
            let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
            for i in 1..20 {
                let date = start.shifted(300.0 * i as f64);
                let state = propagate(&forces, Variables::Cartesian, start, &truth, date, &steps, &[], |_, _| {}).unwrap().y;
                let observation = Observation { quantity: Quantity::Position, date, value: std::array::from_fn(|i| state[i]), sigma: [1.0; 6], weight: [1.0; 6], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None };
                if let Some(s) = &spread { filter.update_unscented(&observation, s) } else { filter.update(&observation) }.unwrap();
                assert_eq!(filter.date(), date);
                if i > 10 { for j in 0..6 { assert!((filter.state()[j] - state[j]).abs() < [0.5, 5e-4][j / 3], "{i} {j}"); } }
            }
            let covariance = filter.covariance();
            assert!((0..6).all(|i| covariance[i][i] > 0.0 && covariance[i][i] < [1.0, 1e-5][i / 3]));
            // the first guess was up to 90 m off
            let first = &filter.smoothed()[0];
            assert!(first.date == start && (0..6).all(|i| (first.values[i] - truth[i]).abs() < [0.5, 5e-4][i / 3]));
        }
    }
}
