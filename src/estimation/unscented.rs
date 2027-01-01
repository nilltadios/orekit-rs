//! Unscented Kalman filter, as `UnscentedKalmanEstimator`: instead of derivatives, it follows some orbits spread around the best one.
use super::filter::{add, Filter, Filtered, Matrices, Matrix, SINGULAR};
use super::smoother::Predicted;
use super::{rounded, Measurement, Unfit};
use crate::math::matrix::{by_transposed, dot_in_blocks, dot_in_pieces, solve_any, transposed};
use crate::propagation::{propagate, Failure, Parameter, State, Variables};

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

    /// Corrects a prediction, given `points` around it, what each should give, with the mean and the covariance of these, and how far the measurement is from that. Returns the gain.
    pub(super) fn correct(&self, points: &Matrix, (mean, covariance): (&mut [f64], &mut Matrix), (estimates, expected, difference): (&Matrix, &[f64], &Matrix), innovation: &[f64]) -> Result<Matrix, Unfit> {
        let mut gain = transposed(&self.covariance((points, mean), (estimates, expected)));
        if !solve_any(&mut transposed(difference), &mut gain, SINGULAR) { return Err(Unfit::Singular); }
        let gain = transposed(&gain);
        for (x, row) in mean.iter_mut().zip(&gain) { *x += dot_in_blocks(row, innovation); }
        let known_better = by_transposed(&by_transposed(&gain, &transposed(difference), dot_in_pieces), &gain, dot_in_blocks);
        for (row, better) in covariance.iter_mut().zip(known_better) { for (c, b) in row.iter_mut().zip(better) { *c -= b; } }
        Ok(gain)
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
    pub fn update_unscented(&mut self, m: &Measurement, spread: &Spread) -> Result<Vec<Filtered>, Unfit> {
        self.places.have(&[*m])?;
        // each orbit of the spread would move the dates of burns
        if self.places.sought.iter().flat_map(|s| s.model.parameters).any(|p| matches!(p, Parameter::Timing(..))) { return Err(Unfit::Propagation(Failure::NoDerivatives)); }
        let mut points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        let prior = points.clone();
        // Orekit burns the propellant once for each orbit, as the mass after one of them is that before the next (F100 in docs/UPSTREAM-FINDINGS.md)
        let mut ends = self.states.clone();
        for point in points.iter_mut().rev() {
            let values = self.values(point);
            for (k, s) in self.places.sought.iter().enumerate() {
                let (mut state, coefficients) = (self.places.state(k, &values, self.states[k]), self.places.coefficients(k, &values));
                state[6] = ends[k][6];
                let changed = s.model.changed(&coefficients, k, &Default::default());
                ends[k] = propagate(&changed.forces(), Variables::Cartesian, self.dates[k], &state, m.date(), &s.model.steps(&state, self.places.attraction(k, &values[self.places.orbits..])), &[], |_, _| {}).map_err(Unfit::Propagation)?.y;
                for (c, i) in self.places.coordinates(k) { point[i] = (ends[k][c] - self.unknowns[i].value) / self.unknowns[i].scale; }
            }
        }
        // from now on the orbits in the middle are the reference, also for what is known of them
        let mut unknowns = self.unknowns.clone();
        let (middle, others) = points.split_at_mut(1);
        for (i, (u, x)) in unknowns.iter_mut().zip(&mut middle[0]).enumerate().take(self.places.orbits) {
            u.value += u.scale * *x;
            for point in &mut *others { point[i] -= *x; }
            *x = 0.0;
        }
        let before = (std::mem::replace(&mut self.unknowns, unknowns), std::mem::replace(&mut self.states, ends));
        let corrected = self.correct(m, spread, &prior, &points);
        if corrected.is_err() { (self.unknowns, self.states) = before; }
        corrected
    }

    /// Corrects by the measurement what was predicted by `points`, which were at `prior` before.
    fn correct(&mut self, m: &Measurement, spread: &Spread, prior: &Matrix, points: &Matrix) -> Result<Vec<Filtered>, Unfit> {
        let (numbers, orbits) = (m.numbers(), self.places.orbits);
        let states = |filter: &Self, values: &[f64]| -> Vec<State> { filter.states.iter().enumerate().map(|(k, s)| filter.places.state(k, values, *s)).collect() };
        let mut mean = spread.mean(points);
        let mut covariance = spread.covariance((points, &mean), (points, &mean));
        let values = self.values(&mut mean.clone());
        let predicted = states(self, &values);
        self.add_noise(&mut covariance, |k| (m.date(), &predicted[k], &[0.0; 7], self.places.attraction(k, &values[orbits..])));
        let before = match self.steps { None => None, _ => Some(Predicted::new(&mean, &covariance, transposed(&spread.covariance((prior, &spread.mean(prior)), (points, &mean))))?) };

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let mut last = Vec::new();
        let estimates = points.iter().map(|point| {
            let values = self.values(&mut point.clone());
            let parts = self.places.values(m, &values, &states(self, &values))?;
            last = m.rows().map(|(p, j)| parts[p][j]).collect();
            Some(last.iter().zip(&numbers.sigma).map(|(x, sigma)| x / sigma).collect())
        }).collect::<Option<Matrix>>().ok_or(Unfit::Measurement(self.count))?;
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        add(&mut difference, &numbers.noise);
        let predicted: Vec<f64> = expected.iter().zip(&numbers.sigma).map(|(x, sigma)| x * sigma).collect();

        // Orekit compares with the last of the orbits, not with the prediction (F96 in docs/UPSTREAM-FINDINGS.md)
        let deviations: Vec<f64> = difference.iter().enumerate().map(|(j, row)| row[j].sqrt()).collect();
        let left_out = numbers.is_outlier(&last, self.count + 1, None) || numbers.is_outlier(&predicted, self.count + 1, Some(&deviations));
        let mut told = None;
        if !left_out {
            let innovation: Vec<f64> = numbers.observed.iter().zip(&predicted).zip(&numbers.sigma).map(|((o, p), sigma)| (o - p) / sigma).collect();
            let gain = spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
            told = Some((Matrices { transition: None, sight: None, difference, gain }, numbers.sigma));
        }

        let mut values = self.values(&mut mean);
        let states = states(self, &values);
        // Orekit ends with an exception where the corrected orbits cannot be measured any more
        let corrected = self.places.values(m, &values, &states).ok_or(Unfit::Measurement(self.count))?;
        (self.states, self.last) = (states, told);
        (self.point, self.covariance, self.parameters) = (mean, covariance, values.split_off(orbits));
        self.dates.fill(m.date());
        self.count += 1;
        self.record(before, left_out);
        self.make_again();
        let mut parts: Vec<Filtered> = corrected.into_iter().map(|corrected| Filtered { predicted: [f64::NAN; 6], corrected, left_out }).collect();
        for ((p, j), x) in m.rows().zip(predicted) { parts[p].predicted[j] = x; }
        Ok(parts)
    }

    /// The unknowns for scaled ones, which are rounded.
    fn values(&self, point: &mut [f64]) -> Vec<f64> {
        point.iter_mut().zip(&self.unknowns).enumerate().map(|(i, (x, u))| {
            let given = *x;
            *x = rounded(given, u);
            // Orekit rounds once more when it makes a propagator
            u.at(if i < self.places.known { *x } else { given })
        }).collect()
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
