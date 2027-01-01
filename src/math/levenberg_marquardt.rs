//! Least squares by the method of Levenberg and Marquardt, with the rounding of Hipparchus' `LevenbergMarquardtOptimizer` and its usual settings.
use super::fast::{max, min};
use super::polynomial::Polynomial;
use crate::errors::{Error, Hipparchus};

/// Residuals at a point, and the derivatives of what was subtracted with respect to each unknown; also anything that belongs to them.
#[derive(Clone, Debug)]
pub struct Sample<T> { pub point: Vec<f64>, pub residuals: Vec<f64>, pub columns: Vec<Vec<f64>>, pub more: T }

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Stopped {
    /// More than this.
    TooManyIterations(usize), TooManyEvaluations(usize),
    /// Something is not a number, or there is nothing to fit.
    NotFinite,
    /// Derivatives, of so many residuals by so many unknowns, are not numbers.
    Derivatives(usize, usize),
    /// The numbers do not allow the accuracy that is asked for, which this message is about.
    Tolerance(Hipparchus),
}

impl From<Stopped> for Error {
    fn from(why: Stopped) -> Self {
        match why {
            Stopped::TooManyIterations(most) | Stopped::TooManyEvaluations(most) => Self::new(Hipparchus::MaxCountExceeded, [most.into()]),
            Stopped::NotFinite => Self::unchecked("numbers that do not fit together, or none"),
            Stopped::Derivatives(rows, columns) => Self::new(Hipparchus::UnableToPerformQrDecompositionOnJacobian, [rows.into(), columns.into()]),
            Stopped::Tolerance(message) => Self::new(message, [TOLERANCE.into()]),
        }
    }
}

pub struct Optimum<T> { pub sample: Sample<T>, pub iterations: usize }

/// When to give up.
#[derive(Clone, Copy, Debug)]
pub struct Rule {
    pub iterations: usize, pub evaluations: usize,
    /// Whether the derivatives of a point that is rejected replace those of the last good one, as in Orekit's orbit
    /// determination, which has only one matrix for them (F95 in docs/UPSTREAM-FINDINGS.md).
    pub one_matrix: bool,
}

const FIRST_STEP: f64 = 100.0;
const TOLERANCE: f64 = 1e-10;
/// Orthogonal columns shorter than this do not count.
const RANK: f64 = f64::MIN_POSITIVE;

/// Coefficients of the polynomial of a degree closest to `values` at `times`. There must be at least one.
pub fn fit_polynomial(times: &[f64], values: &[f64], degree: usize) -> Result<Vec<f64>, Stopped> {
    if times.is_empty() || times.len() != values.len() { return Err(Stopped::NotFinite); }
    let Some(terms) = degree.checked_add(1) else { return Err(Stopped::NotFinite); };
    let powers: Vec<Vec<f64>> = std::iter::successors(Some(vec![1.0; times.len()]), |last| Some(last.iter().zip(times).map(|(p, t)| p * t).collect())).take(terms).collect();
    let sample = |_, p: &[f64]| {
        let curve = Polynomial::new(p.to_vec());
        let residuals = values.iter().zip(times).map(|(v, &t)| v - curve.value(t)).collect();
        Ok(Sample { point: p.to_vec(), residuals, columns: powers.clone(), more: () })
    };
    minimize(&vec![0.0; terms], Rule { iterations: usize::MAX, evaluations: usize::MAX, one_matrix: false }, sample, |_, _| false).map(|o| o.sample.point)
}

/// The Jacobian, made triangular by `decompose`; its rows are not permuted, but the columns are to be taken in the order `order`.
struct Triangle { columns: Vec<Vec<f64>>, order: Vec<usize>, rank: usize, diagonal: Vec<f64>, norms: Vec<f64>, beta: Vec<f64> }

/// Starts from `start`. `evaluate` gets the number of the iteration and a point, and may move that a little. `converged` decides from the last two samples.
pub fn minimize<T, E: From<Stopped>>(start: &[f64], rule: Rule, mut evaluate: impl FnMut(usize, &[f64]) -> Result<Sample<T>, E>,
    converged: impl Fn(&Sample<T>, &Sample<T>) -> bool) -> Result<Optimum<T>, E> {
    let width = start.len();
    if width == 0 { return Err(Stopped::NotFinite.into()); }
    let mut evaluations = 0;
    let mut sample = |iteration, point: &[f64]| {
        evaluations += 1;
        if evaluations > rule.evaluations { Err(Stopped::TooManyEvaluations(rule.evaluations).into()) } else { evaluate(iteration, point) }
    };
    let cost = |s: &Sample<T>| s.residuals.iter().fold(0.0, |sum, r| sum + r * r).sqrt();
    let mut current = sample(0, start)?;
    if current.point.len() != width || current.columns.len() != width || current.columns.iter().any(|c| c.len() != current.residuals.len()) { return Err(Stopped::NotFinite.into()); }
    let solved = width.min(current.residuals.len());
    let (mut parameter, mut radius, mut norm, mut scale) = (0.0, 0.0, 0.0, vec![0.0; width]);
    let mut direction = vec![0.0; width];
    let mut first = true;
    for iterations in 1.. {
        if iterations > rule.iterations { return Err(Stopped::TooManyIterations(rule.iterations).into()); }
        let mut triangle = Triangle::decompose(&current.columns, solved)?;
        let mut projected = current.residuals.clone();
        triangle.project(&mut projected);
        for k in 0..solved { let pk = triangle.order[k]; triangle.columns[pk][k] = triangle.diagonal[pk]; }

        let current_cost = cost(&current);
        if first {
            let mut sum = 0.0;
            for k in 0..width {
                scale[k] = if triangle.norms[k] == 0.0 { 1.0 } else { triangle.norms[k] };
                let x = scale[k] * current.point[k];
                sum += x * x;
            }
            norm = f64::sqrt(sum);
            radius = if norm == 0.0 { FIRST_STEP } else { FIRST_STEP * norm };
        }
        let mut cosine = 0.0;
        if current_cost != 0.0 {
            for (j, &pj) in triangle.order.iter().enumerate().take(solved) {
                if triangle.norms[pj] == 0.0 { continue; }
                let sum = (0..=j).fold(0.0, |sum, i| sum + triangle.columns[pj][i] * projected[i]);
                cosine = max(cosine, sum.abs() / (triangle.norms[pj] * current_cost));
            }
        }
        if cosine <= TOLERANCE { return Ok(Optimum { sample: current, iterations }); }
        for (s, n) in scale.iter_mut().zip(&triangle.norms) { *s = max(*s, *n); }

        // steps within a radius that follows how well the last one did
        loop {
            parameter = triangle.parameter(&projected, radius, &scale, solved, &mut direction, parameter);
            let mut point = current.point.clone();
            let mut sum = 0.0;
            for &pj in &triangle.order[..solved] {
                direction[pj] = -direction[pj];
                point[pj] = current.point[pj] + direction[pj];
                let s = scale[pj] * direction[pj];
                sum += s * s;
            }
            let length = sum.sqrt();
            if first { radius = min(radius, length); }
            let mut next = sample(iterations, &point)?;
            if next.point.len() != width || next.residuals.len() != current.residuals.len() || next.columns.len() != width || next.columns.iter().any(|c| c.len() != next.residuals.len()) {
                return Err(Stopped::NotFinite.into());
            }
            let next_cost = cost(&next);
            let actual = if 0.1 * next_cost < current_cost { let r = next_cost / current_cost; 1.0 - r * r } else { -1.0 };

            let mut change = vec![0.0; solved];
            for (j, &pj) in triangle.order.iter().enumerate().take(solved) { for i in 0..=j { change[i] += triangle.columns[pj][i] * direction[pj]; } }
            let square = current_cost * current_cost;
            let linear = change.iter().fold(0.0, |sum, c| sum + c * c) / square;
            let damped = parameter * length * length / square;
            let predicted = linear + 2.0 * damped;
            let slope = -(linear + damped);
            let ratio = if predicted == 0.0 { 0.0 } else { actual / predicted };
            if ratio <= 0.25 {
                let factor = if actual < 0.0 { 0.5 * slope / (slope + 0.5 * actual) } else { 0.5 };
                let factor = if 0.1 * next_cost >= current_cost || factor < 0.1 { 0.1 } else { factor };
                radius = factor * min(radius, 10.0 * length);
                parameter /= factor;
            } else if parameter == 0.0 || ratio >= 0.75 {
                radius = 2.0 * length;
                parameter *= 0.5;
            }

            let accepted = ratio >= 1.0e-4;
            if accepted {
                first = false;
                norm = next.point.iter().zip(&scale).fold(0.0, |sum, (x, s)| { let x = s * x; sum + x * x }).sqrt();
                if converged(&current, &next) { return Ok(Optimum { sample: next, iterations }); }
                std::mem::swap(&mut current, &mut next);
            }
            if !accepted && rule.one_matrix { current.columns = next.columns; }
            if actual.abs() <= TOLERANCE && predicted <= TOLERANCE && ratio <= 2.0 || radius <= TOLERANCE * norm { return Ok(Optimum { sample: current, iterations }); }
            let least = 2.0 * (f64::EPSILON / 2.0);
            let reached = if actual.abs() <= least && predicted <= least && ratio <= 2.0 { Some(Hipparchus::TooSmallCostRelativeTolerance) }
                else if radius <= least * norm { Some(Hipparchus::TooSmallParametersRelativeTolerance) }
                else if cosine <= least { Some(Hipparchus::TooSmallOrthogonalityTolerance) } else { None };
            if let Some(message) = reached { return Err(Stopped::Tolerance(message).into()); }
            // also if the ratio is not a number
            if !(ratio < 1.0e-4) { break; }
        }
    }
    unreachable!()
}

impl Triangle {
    fn decompose(jacobian: &[Vec<f64>], solved: usize) -> Result<Self, Stopped> {
        let width = jacobian.len();
        let mut columns: Vec<Vec<f64>> = jacobian.iter().map(|c| c.iter().map(|x| -x).collect()).collect();
        let height = columns[0].len();
        let square = |c: &[f64]| c.iter().fold(0.0, |sum, x| sum + x * x);
        let norms = columns.iter().map(|c| square(c).sqrt()).collect();
        let mut order: Vec<usize> = (0..width).collect();
        let (mut diagonal, mut beta) = (vec![0.0; width], vec![0.0; width]);
        let mut rank = solved;
        for k in 0..width {
            // the longest of the columns that are left
            let (mut next, mut longest) = (k, f64::NEG_INFINITY);
            for i in k..width {
                let s = square(&columns[order[i]][k.min(height)..]);
                if !s.is_finite() { return Err(Stopped::Derivatives(height, width)); }
                if s > longest { (next, longest) = (i, s); }
            }
            if longest <= RANK { rank = k; break; }
            order.swap(k, next);
            let pk = order[k];
            let x = columns[pk][k];
            let alpha = if x > 0.0 { -longest.sqrt() } else { longest.sqrt() };
            (beta[pk], diagonal[pk]) = (1.0 / (longest - x * alpha), alpha);
            columns[pk][k] -= alpha;
            let own = std::mem::take(&mut columns[pk]);
            for &other in order[k + 1..].iter().rev() {
                let column = &mut columns[other];
                let gamma = (k..height).fold(0.0, |sum, j| sum + own[j] * column[j]) * beta[pk];
                for j in k..height { column[j] -= gamma * own[j]; }
            }
            columns[pk] = own;
        }
        Ok(Self { columns, order, rank, diagonal, norms, beta })
    }

    /// Turns `y` as the columns were turned.
    fn project(&self, y: &mut [f64]) {
        for (k, &pk) in self.order.iter().enumerate() {
            let column = &self.columns[pk];
            let gamma = (k..y.len()).fold(0.0, |sum, i| sum + column[i] * y[i]) * self.beta[pk];
            for i in k..y.len() { y[i] -= gamma * column[i]; }
        }
    }

    /// The Levenberg-Marquardt parameter for a step of about the length `radius`, and that step.
    fn parameter(&mut self, y: &[f64], radius: f64, scale: &[f64], solved: usize, step: &mut [f64], mut parameter: f64) -> f64 {
        let order = self.order.clone();
        let mut work = vec![0.0; order.len()];
        // the step of Gauss and Newton
        for (j, &pj) in order.iter().enumerate() { step[pj] = if j < self.rank { y[j] } else { 0.0 }; }
        for k in (0..self.rank).rev() {
            let pk = order[k];
            let x = step[pk] / self.diagonal[pk];
            for i in 0..k { step[order[i]] -= x * self.columns[pk][i]; }
            step[pk] = x;
        }
        let scaled = |step: &[f64], work: &mut [f64]| order[..solved].iter().fold(0.0, |sum, &pj| {
            work[pj] = scale[pj] * step[pj];
            sum + work[pj] * work[pj]
        }).sqrt();
        let mut length = scaled(step, &mut work);
        let mut excess = length - radius;
        if excess <= 0.1 * radius { return 0.0; }

        let mut low = 0.0;
        if self.rank == solved {
            for &pj in &order[..solved] { work[pj] *= scale[pj] / length; }
            let mut sum2 = 0.0;
            for (j, &pj) in order.iter().enumerate().take(solved) {
                let sum = (0..j).fold(0.0, |sum, i| sum + self.columns[pj][i] * work[order[i]]);
                let s = (work[pj] - sum) / self.diagonal[pj];
                work[pj] = s;
                sum2 += s * s;
            }
            low = excess / (radius * sum2);
        }
        let sum2 = order.iter().enumerate().take(solved).fold(0.0, |sum2, (j, &pj)| {
            let sum = (0..=j).fold(0.0, |sum, i| sum + self.columns[pj][i] * y[i]) / scale[pj];
            sum2 + sum * sum
        });
        let gradient = f64::sqrt(sum2);
        let mut high = gradient / radius;
        if high == 0.0 { high = RANK / min(radius, 0.1); }
        parameter = min(high, max(parameter, low));
        if parameter == 0.0 { parameter = gradient / length; }

        for _ in 0..11 {
            if parameter == 0.0 { parameter = max(RANK, 0.001 * high); }
            let root = parameter.sqrt();
            for &pj in &order[..solved] { work[pj] = root * scale[pj]; }
            let damped = self.direction(y, &work, solved, step);
            let mut own = vec![0.0; order.len()];
            length = scaled(step, &mut own);
            let before = excess;
            excess = length - radius;
            if excess.abs() <= 0.1 * radius || low == 0.0 && excess <= before && before < 0.0 { return parameter; }
            for &pj in &order[..solved] { work[pj] = own[pj] * scale[pj] / length; }
            for j in 0..solved {
                let pj = order[j];
                work[pj] /= damped[j];
                let x = work[pj];
                for i in j + 1..solved { work[order[i]] -= self.columns[pj][i] * x; }
            }
            let sum2 = order[..solved].iter().fold(0.0, |sum, &pj| sum + work[pj] * work[pj]);
            let correction = excess / (radius * sum2);
            if excess > 0.0 { low = max(low, parameter); } else if excess < 0.0 { high = min(high, parameter); }
            // not a number once a step is so short that its square vanishes, and then the next point is none either
            parameter = max(low, parameter + correction);
        }
        parameter
    }

    /// Solves with `extra` as further rows, a diagonal matrix, and leaves the triangle of that below the diagonal, whose elements are returned.
    fn direction(&mut self, y: &[f64], extra: &[f64], solved: usize, step: &mut [f64]) -> Vec<f64> {
        let (order, columns) = (&self.order, &mut self.columns);
        let mut diagonal = vec![0.0; step.len()];
        let mut work = vec![0.0; step.len()];
        for j in 0..solved {
            for i in j + 1..solved { columns[order[j]][i] = columns[order[i]][j]; }
            work[j] = y[j];
        }
        for j in 0..solved {
            let own = extra[order[j]];
            if own != 0.0 { diagonal[j + 1..].fill(0.0); }
            diagonal[j] = own;
            let mut rest = 0.0;
            for k in j..solved {
                if diagonal[k] == 0.0 { continue; }
                let column = &mut columns[order[k]];
                let x = column[k];
                let (sin, cos) = if x.abs() < diagonal[k].abs() {
                    let cotangent = x / diagonal[k];
                    let sin = 1.0 / (1.0 + cotangent * cotangent).sqrt();
                    (sin, sin * cotangent)
                } else {
                    let tangent = diagonal[k] / x;
                    let cos = 1.0 / (1.0 + tangent * tangent).sqrt();
                    (cos * tangent, cos)
                };
                column[k] = cos * x + sin * diagonal[k];
                (work[k], rest) = (cos * work[k] + sin * rest, -sin * work[k] + cos * rest);
                for i in k + 1..solved {
                    let x = column[i];
                    column[i] = cos * x + sin * diagonal[i];
                    diagonal[i] = -sin * x + cos * diagonal[i];
                }
            }
            let pj = order[j];
            diagonal[j] = columns[pj][j];
            columns[pj][j] = self.diagonal[pj];
        }
        let regular = diagonal[..solved].iter().position(|&d| d == 0.0).unwrap_or(solved);
        work[regular..solved].fill(0.0);
        for j in (0..regular).rev() {
            let sum = (j + 1..regular).fold(0.0, |sum, i| sum + columns[order[j]][i] * work[i]);
            work[j] = (work[j] - sum) / diagonal[j];
        }
        for (&pj, w) in order.iter().zip(&work) { step[pj] = *w; }
        diagonal
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve(max_iterations: usize) -> Result<Optimum<()>, Stopped> {
        // y = a exp(b t), seen without error
        let evaluate = |_, p: &[f64]| {
            let at = |t: f64| (p[1] * t).exp();
            let times = [0.0f64, 1.0, 2.0, 3.0];
            Ok(Sample { point: p.to_vec(), residuals: times.iter().map(|&t| 2.0 * f64::exp(-0.5 * t) - p[0] * at(t)).collect(), columns: vec![times.map(at).to_vec(), times.map(|t| p[0] * t * at(t)).to_vec()], more: () })
        };
        minimize(&[1.0, 0.3], Rule { iterations: max_iterations, evaluations: 1000, one_matrix: true }, evaluate, |_, _| false)
    }

    #[test]
    fn finds_a_curve() {
        let p = curve(100).unwrap().sample.point;
        assert!((p[0] - 2.0).abs() < 1e-9 && (p[1] + 0.5).abs() < 1e-9);
        assert_eq!(curve(2).err(), Some(Stopped::TooManyIterations(2)));
    }

    /// A misfit that jumps lets every step fail until its square is too small for a number.
    #[test]
    fn steps_that_vanish_end_at_no_number() {
        let mut last = 0.0;
        let sample = |_, p: &[f64]| {
            last = p[0];
            if last.is_nan() { return Err(Stopped::NotFinite); }
            Ok(Sample { point: p.to_vec(), residuals: vec![if p[0] == 0.0 { 1.0 } else { 2.0 }, 2.0], columns: vec![vec![1.0, 0.0]], more: () })
        };
        let rule = Rule { iterations: 1, evaluations: 10_000, one_matrix: false };
        assert_eq!(minimize(&[0.0], rule, sample, |_, _| false).err(), Some(Stopped::NotFinite));
        assert!(last.is_nan());
    }

    #[test]
    fn rejects_invalid_inputs() {
        assert_eq!(fit_polynomial(&[], &[], 1), Err(Stopped::NotFinite));
        assert_eq!(fit_polynomial(&[0.0], &[1.0, 2.0], 1), Err(Stopped::NotFinite));
        assert_eq!(fit_polynomial(&[0.0], &[1.0], usize::MAX), Err(Stopped::NotFinite));
        let rule = Rule { iterations: 10, evaluations: 10, one_matrix: false };
        let empty = |_, _: &[f64]| Ok(Sample { point: vec![], residuals: vec![], columns: vec![], more: () });
        assert_eq!(minimize(&[], rule, empty, |_, _| false).err(), Some(Stopped::NotFinite));
        let mismatch = |_, p: &[f64]| Ok(Sample { point: p.to_vec(), residuals: vec![1.0, 2.0], columns: vec![vec![1.0]], more: () });
        assert_eq!(minimize(&[0.0], rule, mismatch, |_, _| false).err(), Some(Stopped::NotFinite));
    }
}
