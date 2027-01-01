//! The methods of Adams with steps of varying length, which remember the steps before as scaled derivatives (a Nordsieck vector). Dormand and Prince's method of order 8 takes the first steps.
use super::methods::{mean_square, starting, Run, Shape};
use super::whole::{self, Whole};
use super::{Failure, Outcome, Problem, Step, Steps};
use crate::math::fast::{max, min, pow, powi};
use crate::math::matrix;
use std::array::from_fn;

/// How many steps can be remembered. Hipparchus has no limit, but with more the numbers behind its coefficients leave the range of `f64`.
pub const MOST: usize = 30;

/// How the remembered derivatives change with a step.
struct Transformer { update: Vec<Vec<f64>>, c1: Vec<f64> }

impl Transformer {
    /// For methods that remember `n` steps. As in Hipparchus the equations have whole numbers of 32 bits, which overflow for ten steps and more (F458 in docs/UPSTREAM-FINDINGS.md).
    fn new(n: usize) -> Option<Self> {
        let rows = n as i32 - 1;
        let p = |i: i32| (1..=rows).map(move |j| Whole::from((-i).wrapping_pow(j as u32).wrapping_mul(j + 1)));
        // P x = [1, P with its rows moved down by one]
        let all = whole::solve((1..=rows).map(|i| p(i).chain([1.into()]).chain(p(i - 1)).collect()).collect())?;
        Some(Self { update: all.iter().map(|row| row[1..].to_vec()).collect(), c1: all.iter().map(|row| row[0]).collect() })
    }

    /// The derivatives at the end of a step, but for what the slope there says.
    fn moved<const N: usize>(&self, high: &[[f64; N]]) -> Vec<[f64; N]> { self.update.iter().map(|row| from_fn(|i| row.iter().zip(high).fold(0.0, |sum, (u, h)| sum + u * h[i]))).collect() }

    fn correct<const N: usize>(&self, start: &[f64; N], end: &[f64; N], high: &mut [[f64; N]]) { for (row, c) in high.iter_mut().zip(&self.c1) { for i in 0..N { row[i] += c * (start[i] - end[i]); } } }
}

/// Derivatives at the first of some states, scaled for the step `h`.
fn derivatives<const N: usize>(n: usize, h: f64, points: &[(f64, [f64; N], [f64; N])]) -> Option<Vec<[f64; N]>> {
    let (t0, y0, slope0) = &points[0];
    // `columns` holds the matrix turned over
    let (mut columns, mut b) = (vec![vec![0.0; n]; n], vec![[0.0; N]; n]);
    for (i, (t, y, slope)) in points.iter().enumerate().skip(1) {
        let (state, rate) = (2 * i - 2, 2 * i - 1);
        let since = t - t0;
        let (ratio, mut power) = (since / h, 1.0 / h);
        for (j, column) in columns.iter_mut().enumerate() {
            power *= ratio;
            column[state] = since * power;
            if rate < n { column[rate] = (j + 2) as f64 * power; }
        }
        b[state] = from_fn(|j| y[j] - y0[j] - since * slope0[j]);
        if rate < n { b[rate] = from_fn(|j| slope[j] - slope0[j]); }
    }
    if !matrix::solve(&mut columns, &mut b, 0.0) { return None; }
    b.pop();
    Some(b)
}

/// State and slope from a Taylor series about a point.
fn taylor<const N: usize>(t: f64, about: f64, y: &[f64; N], h: f64, scaled: &[f64; N], high: &[[f64; N]]) -> ([f64; N], [f64; N]) {
    let since = t - about;
    let x = since / h;
    let (mut change, mut slope) = ([0.0; N], [0.0; N]);
    for (i, row) in high.iter().enumerate().rev() {
        let (order, power) = (i + 2, powi(x, i as i64 + 2));
        for j in 0..N {
            let d = row[j] * power;
            change[j] += d;
            slope[j] += d * order as f64;
        }
    }
    (from_fn(|j| y[j] + (change[j] + scaled[j] * x)), from_fn(|j| (slope[j] + scaled[j] * x) / since))
}

impl<const N: usize> Step<N> {
    /// State and slope from the series about the end of the step.
    pub(super) fn taylor(&self, t: f64) -> ([f64; N], [f64; N]) { taylor(t, self.t1, &self.y1, self.h, &self.more[0], &self.more[1..]) }
}

/// The derivatives at the start of the step, for its length.
struct Memory<const N: usize> { scaled: [f64; N], high: Vec<[f64; N]> }

impl<const N: usize> Memory<N> {
    /// Takes the first steps from where the integration is.
    fn begin<P: Problem<N>>(run: &mut Run<P, N>, steps: &Steps<N>, n: usize) -> Result<Self, Failure> {
        run.problem.start_again(run.step.t0, &{ run.step.y0 });
        let points = starting(run, n.div_ceil(2) + 1, steps)?;
        let mean = (points[points.len() - 1].0 - points[0].0) / (points.len() - 1) as f64;
        run.step.h = steps.filter(mean, mean >= 0.0, true)?;
        run.step.k[0] = points[0].2;
        Ok(Self { scaled: points[0].2.map(|x| x * run.step.h), high: derivatives(n, run.step.h, &points).ok_or(Failure::Singular)? })
    }
    fn rescale(&mut self, step: &mut Step<N>, h: f64) {
        let ratio = h / step.h;
        for x in &mut self.scaled { *x *= ratio; }
        let mut power = ratio;
        for row in &mut self.high { power *= ratio; for x in row { *x *= power; } }
        step.h = h;
    }
}

/// Integrates with the method of Adams and Bashforth, or that of Adams and Moulton if the prediction is corrected.
pub(super) fn integrate<const N: usize, P: Problem<N>>(problem: &mut P, y: &[f64; N], end: f64, steps: &Steps<N>, n: usize, corrected: bool) -> Result<Outcome<N>, Failure> {
    let forward = end > 0.0;
    let Some(transformer) = (2..=MOST).contains(&n).then(|| Transformer::new(n)).flatten() else { return Err(Failure::Remembered(n)) };
    let exponent = -1.0 / if corrected { n + 1 } else { n } as f64;
    let growth = |error: f64| min(pow(2.0, -exponent), max(0.2, 0.9 * pow(error, exponent)));
    let mut run = Run::new(problem, y, end, Shape::Nordsieck)?;
    let mut memory = Memory::begin(&mut run, steps, n)?;
    loop {
        // tries steps until the error is acceptable
        let error = loop {
            run.step.t1 = run.step.t0 + run.step.h;
            let (predicted, slope) = taylor(run.step.t1, run.step.t0, &run.step.y0, run.step.h, &memory.scaled, &memory.high);
            (run.step.y1, run.step.k[12]) = (predicted, slope);
            let scaled = run.slope(run.step.t1, &predicted)?.map(|x| run.step.h * x);
            let mut high = transformer.moved(&memory.high);
            transformer.correct(&memory.scaled, &scaled, &mut high);
            let before = &run.step.y0;
            let error = if corrected {
                let sum = high.iter().enumerate().fold([0.0; N], |sum, (k, row)| from_fn(|i| if k % 2 == 0 { sum[i] - row[i] } else { sum[i] + row[i] }));
                let after: [f64; N] = from_fn(|i| sum[i] + (before[i] + scaled[i]));
                run.step.y1 = after;
                mean_square::<P, N>(|i| (after[i] - predicted[i]) / steps.tolerance(i, max(before[i].abs(), after[i].abs())))
            } else {
                mean_square::<P, N>(|i| {
                    let signed = high.iter().enumerate().rev().fold(0.0, |sum, (k, row)| if k % 2 == 0 { sum + row[i] } else { sum - row[i] });
                    (predicted[i] - before[i] + (signed - scaled[i])) / steps.tolerance(i, predicted[i].abs())
                })
            };
            if error.is_nan() { return Err(Failure::NotANumber(run.step.t1)); }
            if error < 1.0 {
                memory.high = high;
                memory.scaled = scaled;
                break error;
            }
            let h = steps.filter(run.step.h * growth(error), forward, false)?;
            memory.rescale(&mut run.step, h);
        };
        if corrected {
            run.step.k[12] = run.slope(run.step.t1, &{ run.step.y1 })?;
            let scaled = run.step.k[12].map(|x| run.step.h * x);
            transformer.correct(&memory.scaled, &scaled, &mut memory.high);
            memory.scaled = scaled;
        }
        run.step.more.clear();
        run.step.more.push(memory.scaled);
        run.step.more.extend_from_slice(&memory.high);
        let accepted = run.accept(false)?;
        if accepted.done { return Ok(run.outcome()); }
        let h = if accepted.restarted {
            memory = Memory::begin(&mut run, steps, n)?;
            run.fitting(run.step.h)
        } else { steps.after(run.step.h * growth(error), run.step.t0, end)? };
        memory.rescale(&mut run.step, h);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_numbers_of_steps_have_coefficients() {
        for n in 2..=MOST { assert!(Transformer::new(n).is_some(), "{n}"); }
        // for two steps the one derivative does not change by itself
        let two = Transformer::new(2).unwrap();
        assert_eq!((two.update, two.c1), (vec![vec![0.0]], vec![-0.5]));
    }

    /// The remembered derivatives change by what the slope changed.
    #[test]
    fn corrections_follow_the_change_of_the_slope() {
        let mut high = [[1.0, 2.0]];
        Transformer::new(2).unwrap().correct(&[3.0, 1.0], &[1.0, 1.0], &mut high);
        assert_eq!(high, [[0.0, 2.0]]);
    }
}
