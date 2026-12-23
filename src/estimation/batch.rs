//! Batch least squares with a Gauss-Newton optimizer, as `BatchLSEstimator`.
use super::{rounded, Guess, Model, Observation, Unfit};
use crate::math::matrix::{dot, dot_by_four, identity, least_squares, solve};
use crate::propagation::{follow, Parameter, State};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub struct Fit {
    /// Position, velocity and mass at the date of the first guess.
    pub state: State,
    /// Drag coefficient, reflection coefficient and biases, as far as they were looked for.
    pub parameters: Vec<f64>,
    pub iterations: usize,
    /// What each observation should have been, and that less what was observed, over the standard deviation and times the weight.
    pub estimates: Vec<[f64; 6]>, pub residuals: Vec<[f64; 6]>,
    /// Root mean square of the residuals.
    pub rms: f64,
    /// Covariance of the position, velocity and parameters; `None` if the measurements do not determine them all.
    pub covariance: Option<Vec<Vec<f64>>>,
}

/// Columns depend on each other below this.
const SINGULAR: f64 = 1e-11;

/// Finds the orbit in GCRF that fits the observations best, starting from a first guess. Ends when no scaled unknown changes by
/// more than `threshold`.
pub fn fit(model: &Model, start: Epoch, guess: &State, observations: &[Observation], threshold: f64, max_iterations: usize) -> Result<Fit, Unfit> {
    let mut order: Vec<usize> = (0..observations.len()).collect();
    order.sort_by_key(|&i| observations[i].date);
    let (&first, &last) = order.first().zip(order.last()).ok_or(Unfit::NoMeasurements)?;
    let distance = |i: usize| start.since(observations[i].date).abs();
    let forward = distance(first) <= distance(last);
    let unknowns = model.unknowns(guess);
    let mut point = vec![0.0; unknowns.len()];
    let mut batch = Batch { model, start, mass: guess[6], observations, coefficients: model.coefficients(), unknowns, forward, order, light: vec![0.0; observations.len()] };
    let mut previous: Option<Vec<f64>> = None;
    for iterations in 1..=max_iterations {
        // Orekit turns scaled values into real ones, back, and once more
        for (p, u) in point.iter_mut().zip(&batch.unknowns) { *p = rounded(*p, u); }
        let values: Vec<f64> = point.iter().zip(&batch.unknowns).map(|(p, u)| u.value + u.scale * p).collect();
        let mut evaluation = batch.evaluate(&values)?;
        if previous.is_some_and(|before| point.iter().zip(before).fold(0.0, |max: f64, (a, b)| max.max((a - b).abs())) <= threshold) {
            return Ok(batch.finish(values, evaluation, iterations));
        }
        previous = Some(point.clone());
        let mut step = vec![0.0; point.len()];
        if !least_squares(&mut evaluation.columns, &mut evaluation.residuals, &mut step, SINGULAR) { return Err(Unfit::Singular); }
        for (p, d) in point.iter_mut().zip(step) { *p += d; }
    }
    Err(Unfit::TooManyIterations)
}

struct Batch<'a> {
    model: &'a Model<'a>, start: Epoch, mass: f64, observations: &'a [Observation],
    coefficients: Vec<Parameter>, unknowns: Vec<Guess>,
    forward: bool,
    /// The observations by their date.
    order: Vec<usize>,
    /// How long before each observation the signal was at the satellite (s), by the last evaluation.
    light: Vec<f64>,
}

/// Residuals, and minus their derivatives with respect to each scaled unknown, in the order in which the observations are met.
struct Evaluation { rows: Vec<(usize, usize)>, residuals: Vec<f64>, columns: Vec<Vec<f64>>, estimates: Vec<[f64; 6]> }

impl Batch<'_> {
    fn state(&self, values: &[f64]) -> State { std::array::from_fn(|i| if i < 6 { values[i] } else { self.mass }) }

    fn evaluate(&mut self, values: &[f64]) -> Result<Evaluation, Unfit> {
        // the orbit is wanted when the signals were at the satellite, as far as that is known
        let mut next: Vec<(Epoch, usize)> = self.order.iter().map(|&i| (self.observations[i].date.shifted(-self.light[i]), i)).collect();
        next.sort_by_key(|n| n.0);
        let ends = [next[0].0.shifted(-1.0), next[next.len() - 1].0.shifted(1.0)];
        let ends = if self.forward { ends } else { next.reverse(); [ends[1], ends[0]] };

        let (state, (coefficients, biases)) = (self.state(values), values[6..].split_at(self.coefficients.len()));
        let forces = self.model.forces(coefficients);
        let mut e = Evaluation { rows: Vec::new(), residuals: Vec::new(), columns: vec![Vec::new(); values.len()], estimates: vec![[f64::NAN; 6]; self.observations.len()] };
        let mut lost = None;
        let dates: Vec<Epoch> = next.iter().map(|n| n.0).collect();
        follow(&forces, &self.coefficients, self.start, &state, ends, &self.model.steps(&state), &dates, |k, date, at| {
            let i = next[k].1;
            let o = &self.observations[i];
            let Some(estimate) = self.model.estimate(o, date, at.state, at.slope, biases) else { lost = lost.or(Some(i)); return };
            self.light[i] = o.date.since(date.shifted(estimate.dt));
            let (matrix, slope) = (at.tangent.matrix(), at.tangent_slope.matrix());
            for (j, value) in estimate.value.into_iter().enumerate().take(o.quantity.width()) {
                e.estimates[i][j] = value;
                e.rows.push((i, j));
                e.residuals.push(0.0 - o.weight[j] * (value - o.value[j]) / o.sigma[j]);
                for (c, (column, unknown)) in e.columns.iter_mut().zip(&self.unknowns).enumerate() {
                    let partial = if c < 6 { estimate.along(j, matrix.map(|row| row[c]), slope.map(|row| row[c])) }
                        else { estimate.by_parameter(o, j, c - 6, coefficients.len(), &at) };
                    column.push(o.weight[j] * partial / o.sigma[j] * unknown.scale);
                }
            }
        }).map_err(Unfit::Propagation)?;
        lost.map_or(Ok(e), |i| Err(Unfit::Measurement(i)))
    }

    fn finish(&self, values: Vec<f64>, e: Evaluation, iterations: usize) -> Fit {
        let mut residuals = vec![[f64::NAN; 6]; self.observations.len()];
        for (&(i, j), r) in e.rows.iter().zip(&e.residuals) { residuals[i][j] = -r; }
        let sum = e.residuals.iter().fold(0.0, |sum, r| sum + r * r);
        let mut covariance = identity(values.len());
        let determined = solve(&mut normal(&e.columns), &mut covariance, SINGULAR);
        for (row, a) in covariance.iter_mut().zip(&self.unknowns) { for (c, b) in row.iter_mut().zip(&self.unknowns) { *c *= a.scale * b.scale; } }
        Fit { state: self.state(&values), parameters: values[6..].to_vec(), iterations, estimates: e.estimates, residuals,
            rms: (sum / e.residuals.len() as f64).sqrt(), covariance: determined.then_some(covariance) }
    }
}

/// Products of the columns with each other. The order of the sum depends on their length, as in Hipparchus.
fn normal(columns: &[Vec<f64>]) -> Vec<Vec<f64>> {
    const BLOCK: usize = 52;
    let large = columns[0].len() * columns.len() > 4096;
    columns.iter().map(|a| columns.iter().map(|b| {
        if large { a.chunks(BLOCK).zip(b.chunks(BLOCK)).fold(0.0, |total, (a, b)| total + dot_by_four(a, b)) } else { dot(a, b) }
    }).collect()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::Quantity;
    use crate::frames::Earth;
    use crate::math::Vector3;
    use crate::measurements::{measure, Kind, Observer, Satellite};
    use crate::propagation::{Forces, Steps};
    use crate::ellipsoid::Ellipsoid;
    use crate::frames::Eop;
    use crate::propagation::{propagate, Variables};
    use crate::time::Utc;

    const MU: f64 = 3.986004415e14;
    const TRUE: State = [7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3, 500.0];

    fn try_fit(measurements: usize) -> Result<Fit, Unfit> {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, forces, start) = (Earth { utc, eop: Eop::EMPTY }, Forces { mu: MU, ..Forces::default() }, Epoch::J2000);
        let wgs84 = Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257223563 };
        let dates: Vec<Epoch> = (0..measurements).map(|i| start.shifted(200.0 * i as f64 - 700.0)).collect();
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
        let observations: Vec<Observation> = dates.iter().enumerate().map(|(i, &date)| {
            let state = propagate(&forces, Variables::Cartesian, start, &TRUE, date, &steps, &[], |_, _| {}).unwrap().y;
            let (kind, sigma) = if i % 3 == 0 { (Kind::AzimuthElevation { near: 0.0 }, 1e-5) } else { (Kind::Range { two_way: i % 2 == 0 }, 1.0) };
            let satellite = Satellite { date, position: Vector3::new(state[0], state[1], state[2]), velocity: Vector3::new(state[3], state[4], state[5]), acceleration: Vector3::ZERO, mu: MU };
            let observer = Observer::new(wgs84, 0.5, i as f64, 100.0);
            let [a, b] = measure(kind, &earth, &observer, &satellite, date).unwrap();
            Observation { quantity: Quantity::FromStation(kind, observer), date, value: [a, b, 0.0, 0.0, 0.0, 0.0], sigma: [sigma; 6], weight: [1.0; 6], bias: [None; 6] }
        }).collect();
        let guess = std::array::from_fn(|i| TRUE[i] + [900.0, -500.0, 700.0, 0.5, -0.8, 0.3, 0.0][i]);
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, scale: 10.0, drag_coefficient: false, reflection_coefficient: false, biases: &[] };
        fit(&model, start, &guess, &observations, 1e-6, 9)
    }

    #[test]
    fn finds_the_orbit_that_was_observed() {
        let fit = try_fit(20).unwrap();
        for i in 0..6 { assert!((fit.state[i] - TRUE[i]).abs() < [1e-2, 1e-5][i / 3], "{:?}", fit.state); }
        assert!(fit.rms < 1e-2);
        let covariance = fit.covariance.unwrap();
        assert!((0..6).all(|i| covariance[i][i] > 0.0));
    }

    #[test]
    fn nothing_observed() { assert!(matches!(try_fit(0), Err(Unfit::NoMeasurements))); }
}
