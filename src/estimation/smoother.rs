//! Better orbits at all measurements after the last one, by the method of Rauch, Tung and Striebel, as `RtsSmoother`.
use super::filter::{Filter, Matrix, SINGULAR};
use super::{Guess, Unfit};
use crate::math::matrix::{by_transposed, dot, dot_by_four, solve, transposed};
use crate::time::Epoch;

type Dot = fn(&[f64], &[f64]) -> f64;

/// What a filter remembers of the start and of each measurement.
pub(super) struct Step { date: Epoch, unknowns: Vec<Guess>, point: Vec<f64>, covariance: Matrix, before: Option<Predicted>,
    /// How to sum up the products with this covariance: Hipparchus has two kinds of matrices.
    dot: Dot }

/// The prediction before a correction, and how what is learned later about it changes the step before.
pub(super) struct Predicted { pub point: Vec<f64>, pub covariance: Matrix, pub gain: Matrix }

/// Position, velocity and parameters at a measurement, and the covariance of their errors.
#[derive(Clone, Debug)]
pub struct Smoothed { pub date: Epoch, pub values: Vec<f64>, pub covariance: Matrix }

impl Predicted {
    /// `cross` is the covariance between the prediction, by rows, and the state it was made from.
    pub fn new(point: &[f64], covariance: &Matrix, mut cross: Matrix) -> Result<Self, Unfit> {
        if !solve(&mut transposed(covariance), &mut cross, SINGULAR) { return Err(Unfit::Singular); }
        Ok(Self { point: point.to_vec(), covariance: covariance.clone(), gain: transposed(&cross) })
    }
}

impl Filter<'_> {
    /// From now on, remembers what [`Self::smoothed`] needs. A correction then also fails if the covariance of its prediction is singular.
    pub fn remember(&mut self) { self.steps = Some(vec![self.step(None, dot)]); }

    /// Keeps the present state if this is wanted.
    pub(super) fn record(&mut self, mut before: Option<Predicted>, left_out: bool, dot: Dot) {
        if self.steps.is_none() { return; }
        // Orekit rounds the prediction too if it stays as it is
        if let (true, Some(b)) = (left_out, &mut before) { b.point.clone_from(&self.point); }
        let step = self.step(before, dot);
        if let Some(steps) = &mut self.steps { steps.push(step); }
    }

    fn step(&self, before: Option<Predicted>, dot: Dot) -> Step {
        Step { date: self.date, unknowns: self.unknowns.clone(), point: self.point.clone(), covariance: self.covariance.clone(), before, dot }
    }

    /// The states since [`Self::remember`], each by all measurements until now: first where the filter was then, and then after each measurement.
    pub fn smoothed(&self) -> Vec<Smoothed> {
        let steps = self.steps.as_deref().unwrap_or(&[]);
        let mut all: Vec<Smoothed> = Vec::with_capacity(steps.len());
        let mut later: Option<(Vec<f64>, Matrix, &Predicted, Dot)> = None;
        for step in steps.iter().rev() {
            let (mut point, mut covariance) = (step.point.clone(), step.covariance.clone());
            if let Some((x, c, predicted, dot)) = later {
                let change: Vec<f64> = x.iter().zip(&predicted.point).map(|(a, b)| a - b).collect();
                for (x, row) in point.iter_mut().zip(&predicted.gain) { *x += dot_by_four(row, &change); }
                let change: Matrix = c.iter().zip(&predicted.covariance).map(|(a, b)| a.iter().zip(b).map(|(a, b)| a - b).collect()).collect();
                let change = by_transposed(&by_transposed(&predicted.gain, &transposed(&change), dot), &predicted.gain, dot_by_four);
                for (row, change) in covariance.iter_mut().zip(change) { for (c, d) in row.iter_mut().zip(change) { *c += d; } }
            }
            all.push(Smoothed { date: step.date, values: point.iter().zip(&step.unknowns).map(|(x, u)| u.value + u.scale * x).collect(), covariance: unscaled(&covariance, &step.unknowns) });
            later = step.before.as_ref().map(|b| (point, covariance, b, step.dot));
        }
        all.reverse();
        all
    }
}

/// The covariance of the unknowns themselves.
pub(super) fn unscaled(covariance: &Matrix, unknowns: &[Guess]) -> Matrix {
    covariance.iter().zip(unknowns).map(|(row, a)| row.iter().zip(unknowns).map(|(c, b)| c * a.scale * b.scale).collect()).collect()
}
