//! Better orbits at all measurements after the last one, by the method of Rauch, Tung and Striebel, as `RtsSmoother`.
use super::filter::{Filter, Matrix, SINGULAR};
use super::{singular, Guess};
use crate::errors::{Error, Hipparchus};
use crate::math::matrix::{by_transposed, dot_in_blocks, dot_in_pieces, solve_any, transposed};
use crate::time::Epoch;

/// What a filter remembers of the start and of each measurement.
pub(super) struct Step { date: Epoch, unknowns: Vec<Guess>, point: Vec<f64>, covariance: Matrix, before: Option<Predicted>, in_blocks: bool }

/// The prediction before a correction, and how what is learned later about it changes the step before.
pub(super) struct Predicted { pub point: Vec<f64>, pub covariance: Matrix, pub gain: Matrix }

/// Position, velocity and parameters at a measurement, and the covariance of their errors.
#[derive(Clone, Debug)]
pub struct Smoothed { pub date: Epoch, pub values: Vec<f64>, pub covariance: Matrix }

impl Predicted {
    /// `cross` is the covariance between the prediction, by rows, and the state it was made from.
    pub fn new(point: &[f64], covariance: &Matrix, mut cross: Matrix) -> Result<Self, Error> {
        if !solve_any(&mut transposed(covariance), &mut cross, SINGULAR) { return Err(singular()); }
        Ok(Self { point: point.to_vec(), covariance: covariance.clone(), gain: transposed(&cross) })
    }
}

impl Filter<'_> {
    /// From now on, remembers what [`Self::smoothed`] needs. A correction then also fails if the covariance of its prediction is singular.
    pub fn remember(&mut self) { self.steps = Some(vec![self.step(None)]); }

    /// Keeps the present state if this is wanted.
    pub(super) fn record(&mut self, mut before: Option<Predicted>, left_out: bool) {
        if self.steps.is_none() { return; }
        // Orekit rounds the prediction too if it stays as it is
        if let (true, Some(b)) = (left_out, &mut before) { b.point.clone_from(&self.point); }
        let step = self.step(before);
        if let Some(steps) = &mut self.steps { steps.push(step); }
    }

    fn step(&self, before: Option<Predicted>) -> Step {
        Step { date: self.dates[0], unknowns: self.unknowns.clone(), point: self.point.clone(), covariance: self.covariance.clone(), before, in_blocks: self.in_blocks }
    }

    /// The states since [`Self::remember`], each by all measurements until now, of which there must be one: first where the filter was then, and then after each measurement.
    pub fn smoothed(&self) -> Result<Vec<Smoothed>, Error> {
        let steps = self.steps.as_deref().unwrap_or(&[]);
        if steps.len() < 2 { return Err(Hipparchus::ProcessAtLeastOneMeasurement.into()); }
        let mut all: Vec<Smoothed> = Vec::with_capacity(steps.len());
        let mut later: Option<(Vec<f64>, Matrix, &Predicted, bool)> = None;
        for step in steps.iter().rev() {
            let (mut point, mut covariance) = (step.point.clone(), step.covariance.clone());
            if let Some((x, c, predicted, in_blocks)) = later {
                let change: Vec<f64> = x.iter().zip(&predicted.point).map(|(a, b)| a - b).collect();
                for (x, row) in point.iter_mut().zip(&predicted.gain) { *x += dot_in_blocks(row, &change); }
                let change: Matrix = c.iter().zip(&predicted.covariance).map(|(a, b)| a.iter().zip(b).map(|(a, b)| a - b).collect()).collect();
                let change = by_transposed(&by_transposed(&predicted.gain, &transposed(&change), if in_blocks { dot_in_blocks } else { dot_in_pieces }), &predicted.gain, dot_in_blocks);
                for (row, change) in covariance.iter_mut().zip(change) { for (c, d) in row.iter_mut().zip(change) { *c += d; } }
            }
            all.push(Smoothed { date: step.date, values: point.iter().zip(&step.unknowns).map(|(x, u)| u.at(*x)).collect(), covariance: unscaled(&covariance, &step.unknowns) });
            later = step.before.as_ref().map(|b| (point, covariance, b, step.in_blocks));
        }
        all.reverse();
        Ok(all)
    }
}

/// The covariance of the unknowns themselves.
pub(super) fn unscaled(covariance: &Matrix, unknowns: &[Guess]) -> Matrix {
    covariance.iter().zip(unknowns).map(|(row, a)| row.iter().zip(unknowns).map(|(c, b)| c * a.scale * b.scale).collect()).collect()
}
