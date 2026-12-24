//! Unscented Kalman filter, as `UnscentedKalmanEstimator`: instead of derivatives, it follows some orbits spread around the best one.
use super::filter::{Filter, Filtered, Matrix, SINGULAR};
use super::smoother::Predicted;
use super::{rounded, Observation, Unfit};
use crate::math::matrix::{by_transposed, dot, dot_by_four, product, solve, transposed};
use crate::propagation::{propagate, Failure, Parameter, Variables};

/// How far the orbits are spread, and with which weights they count. There are two for each unknown and one in the middle.
#[derive(Clone, Copy, Debug)]
pub struct Spread { factor: f64, middle: f64, middle_covariance: f64 }

impl Spread {
    /// As `JulierUnscentedTransform`, usually with `kappa` 0.
    pub fn julier(unknowns: usize, kappa: f64) -> Self {
        let factor = unknowns as f64 + kappa;
        Self { factor, middle: kappa / factor, middle_covariance: kappa / factor }
    }

    /// As `MerweUnscentedTransform`, usually with 0.5, 2 and 0.
    pub fn merwe(unknowns: usize, alpha: f64, beta: f64, kappa: f64) -> Self {
        let n = unknowns as f64;
        let lambda = alpha * alpha * (n + kappa) - n;
        let factor = n + lambda;
        Self { factor, middle: lambda / factor, middle_covariance: lambda / factor + (1.0 - alpha * alpha + beta) }
    }

    fn others(&self) -> f64 { 1.0 / (2.0 * self.factor) }

    /// Points with this mean and covariance. `None` if the covariance is negative.
    pub(super) fn points(&self, mean: &[f64], covariance: &Matrix) -> Option<Matrix> {
        let columns = transposed(&root(covariance, self.factor)?);
        let moved = |sign: f64| columns.iter().map(move |c| mean.iter().zip(c).map(|(m, x)| m + sign * x).collect());
        Some([mean.to_vec()].into_iter().chain(moved(1.0)).chain(moved(-1.0)).collect())
    }

    pub(super) fn mean(&self, points: &Matrix) -> Vec<f64> {
        (0..points[0].len()).map(|j| points.iter().enumerate().fold(0.0, |sum, (i, p)| sum + p[j] * if i == 0 { self.middle } else { self.others() })).collect()
    }

    /// Covariance between two sets of points with these means.
    pub(super) fn covariance(&self, (a, mean_a): (&Matrix, &[f64]), (b, mean_b): (&Matrix, &[f64])) -> Matrix {
        let weight = |i: usize| if i == 0 { self.middle_covariance } else { self.others() };
        (0..mean_a.len()).map(|j| (0..mean_b.len()).map(|k| a.iter().zip(b).enumerate()
            .fold(0.0, |sum, (i, (a, b))| sum + (a[j] - mean_a[j]) * (b[k] - mean_b[k]) * weight(i))).collect()).collect()
    }

    /// Corrects a prediction, given `points` around it, what each should give, with the mean and the covariance of these, and how far the measurement is from that.
    pub(super) fn correct(&self, points: &Matrix, (mean, covariance): (&mut [f64], &mut Matrix), (estimates, expected, difference): (&Matrix, &[f64], &Matrix), innovation: &[f64]) -> Result<(), Unfit> {
        let mut gain = transposed(&self.covariance((points, mean), (estimates, expected)));
        if !solve(&mut transposed(difference), &mut gain, SINGULAR) { return Err(Unfit::Singular); }
        let gain = transposed(&gain);
        for (x, row) in mean.iter_mut().zip(&gain) { *x += dot_by_four(row, innovation); }
        let known_better = by_transposed(&product(&gain, difference), &gain, dot_by_four);
        for (row, better) in covariance.iter_mut().zip(known_better) { for (c, b) in row.iter_mut().zip(better) { *c -= b; } }
        Ok(())
    }
}

/// The lower triangle L with L L^T = `factor` m, by Cholesky. `None` if `m` is negative.
fn root(m: &Matrix, factor: f64) -> Option<Matrix> {
    let mut l = vec![vec![0.0; m.len()]; m.len()];
    for i in 0..m.len() {
        for j in 0..=i {
            let s = (0..j).fold(m[i][j] * factor, |s, k| s - l[i][k] * l[j][k]);
            l[i][j] = if j < i { if l[j][j] > f64::EPSILON { s / l[j][j] } else { 0.0 } }
                else if s < -ZERO { return None } else if s < ZERO { 0.0 } else { s.sqrt() };
        }
    }
    Some(l)
}

/// Squares below this count as zero.
const ZERO: f64 = 1e-15;

impl Filter<'_> {
    /// Like [`Filter::update`], by a spread of orbits.
    pub fn update_unscented(&mut self, o: &Observation, spread: &Spread) -> Result<Filtered, Unfit> {
        let model = self.model;
        // each orbit of the spread would move the dates of burns
        if model.parameters.iter().any(|p| matches!(p, Parameter::Timing(..))) { return Err(Unfit::Propagation(Failure::NoDerivatives)); }
        let (known, width) = (6 + model.parameters.len(), o.quantity.width());
        let mut points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        let prior = points.clone();
        // Orekit burns the propellant once for each orbit, as the mass after one of them is that before the next (F100 in docs/UPSTREAM-FINDINGS.md)
        let mut mass = self.state[6];
        for point in points.iter_mut().rev() {
            let (mut state, parameters) = self.values(point, known);
            state[6] = mass;
            let changed = model.changed(&parameters, &Default::default());
            let end = propagate(&model.forces(&changed), Variables::Cartesian, self.date, &state, o.date, &model.steps(&state), &[], |_, _| {}).map_err(Unfit::Propagation)?.y;
            mass = end[6];
            for ((x, y), u) in point.iter_mut().zip(end).zip(&self.unknowns).take(6) { *x = (y - u.value) / u.scale; }
        }
        // from now on the orbit in the middle is the reference
        let mut unknowns = self.unknowns.clone();
        let (middle, others) = points.split_at_mut(1);
        for (i, (u, x)) in unknowns.iter_mut().zip(&mut middle[0]).enumerate().take(6) {
            u.value += u.scale * *x;
            for point in &mut *others { point[i] -= *x; }
            *x = 0.0;
        }
        let before = std::mem::replace(&mut self.unknowns, unknowns);
        let corrected = self.correct(o, spread, &prior, &points, known, width);
        if corrected.is_err() { self.unknowns = before; } else { self.state[6] = mass; }
        corrected
    }

    /// Corrects by the measurement what was predicted by `points`, which were at `prior` before.
    fn correct(&mut self, o: &Observation, spread: &Spread, prior: &Matrix, points: &Matrix, known: usize, width: usize) -> Result<Filtered, Unfit> {
        let model = self.model;
        let mut mean = spread.mean(points);
        let mut covariance = spread.covariance((points, &mean), (points, &mean));
        let state = self.values(&mut mean.clone(), known).0;
        self.add_noise(&mut covariance, o.date, &state, &[0.0; 7]);
        let before = match self.steps { None => None, _ => Some(Predicted::new(&mean, &covariance, transposed(&spread.covariance((prior, &spread.mean(prior)), (points, &mean))))?) };

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let mut last = [f64::NAN; 6];
        let estimates = points.iter().map(|point| {
            let (state, parameters) = self.values(&mut point.clone(), known);
            last = model.value(o, &state, &parameters[known - 6..])?;
            Some((0..width).map(|j| last[j] / o.sigma[j]).collect())
        }).collect::<Option<Matrix>>().ok_or(Unfit::Measurement(self.count))?;
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        for (i, row) in difference.iter_mut().enumerate() { row[i] += 1.0; }
        let mut predicted = [f64::NAN; 6];
        for (j, x) in expected.iter().enumerate() { predicted[j] = x * o.sigma[j]; }

        // Orekit compares with the last of the orbits, not with the prediction (F96 in docs/UPSTREAM-FINDINGS.md)
        let deviations: Vec<f64> = (0..width).map(|j| difference[j][j].sqrt()).collect();
        let left_out = o.is_outlier(&last, self.count + 1, None) || o.is_outlier(&predicted, self.count + 1, Some(&deviations));
        if !left_out {
            let innovation: Vec<f64> = (0..width).map(|j| (o.value[j] - predicted[j]) / o.sigma[j]).collect();
            spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
        }

        let (state, parameters) = self.values(&mut mean, known);
        let corrected = model.value(o, &state, &parameters[known - 6..]).unwrap_or([f64::NAN; 6]);
        (self.point, self.covariance, self.state, self.parameters) = (mean, covariance, state, parameters);
        (self.date, self.count) = (o.date, self.count + 1);
        self.record(before, left_out, dot);
        Ok(Filtered { predicted, corrected, left_out })
    }

    /// The state and the parameters for scaled unknowns, which are rounded. Of the parameters, the first `known` - 6 are of the forces.
    fn values(&self, point: &mut [f64], known: usize) -> ([f64; 7], Vec<f64>) {
        let mut values: Vec<f64> = point.iter_mut().zip(&self.unknowns).enumerate().map(|(i, (x, u))| {
            let given = *x;
            *x = rounded(given, u);
            // Orekit rounds once more when it makes a propagator
            u.at(if i < known { *x } else { given })
        }).collect();
        let parameters = values.split_off(6);
        let mut state = self.state;
        state[..6].copy_from_slice(&values);
        (state, parameters)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_have_the_mean_and_covariance() {
        let (mean, covariance) = (vec![1.0, -2.0, 0.5], vec![vec![4.0, 1.0, 0.0], vec![1.0, 2.0, 0.3], vec![0.0, 0.3, 1.0]]);
        for spread in [Spread::julier(3, 0.0), Spread::julier(3, 1.5), Spread::merwe(3, 0.5, 2.0, 0.0)] {
            let points = spread.points(&mean, &covariance).unwrap();
            let found = spread.mean(&points);
            let around = spread.covariance((&points, &found), (&points, &found));
            for i in 0..3 {
                assert!((found[i] - mean[i]).abs() < 1e-14);
                for j in 0..3 { assert!((around[i][j] - covariance[i][j]).abs() < 1e-14); }
            }
        }
        assert!(root(&vec![vec![1.0, 2.0], vec![2.0, 1.0]], 1.0).is_none());
    }
}
