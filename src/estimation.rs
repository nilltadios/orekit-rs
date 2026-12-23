//! Orbit determination by batch least squares: the orbit that fits measurements best, as by Orekit's `BatchLSEstimator` with a
//! numerical propagator in Cartesian coordinates and a Gauss-Newton optimizer.
use crate::atmosphere::Drag;
use crate::frames::Earth;
use crate::math::matrix::{invert, least_squares};
use crate::math::Vector3;
use crate::measurements::{estimate, Kind, Observer, Satellite};
use crate::propagation::{follow, Failure, Forces, Parameter, State, Steps, Sunlight};
use crate::time::Epoch;

/// A measurement that was made. Ranges and their rates only use the first number of each pair.
#[derive(Clone, Copy, Debug)]
pub struct Observation {
    pub kind: Kind, pub observer: Observer, pub date: Epoch, pub value: [f64; 2], pub sigma: [f64; 2], pub weight: [f64; 2],
    /// Number of the bias in each value, if one is to be found.
    pub bias: [Option<usize>; 2],
}

impl Observation { fn width(&self) -> usize { if matches!(self.kind, Kind::Range { .. } | Kind::RangeRate { .. }) { 1 } else { 2 } } }

/// A first guess of a parameter, and the size of a small change of it.
#[derive(Clone, Copy, Debug)]
pub struct Guess { pub value: f64, pub scale: f64 }

/// What to look for and how.
#[derive(Clone, Copy, Debug)]
pub struct Search<'a> {
    /// Find these coefficients too, starting from those of the forces.
    pub drag_coefficient: bool, pub reflection_coefficient: bool,
    /// What observations show too much.
    pub biases: &'a [Guess],
    /// Size of a small change of the position (m), by which the coordinates are scaled.
    pub scale: f64,
    /// Limits of the integration step (s), and the error of the position allowed in one (m).
    pub min_step: f64, pub max_step: f64, pub tolerance: f64,
    /// Ends when no scaled unknown changes by more than this.
    pub threshold: f64,
    pub max_iterations: usize,
}

#[derive(Clone, Debug)]
pub struct Fit {
    /// Position, velocity and mass at the date of the first guess.
    pub state: State,
    /// Drag coefficient, reflection coefficient and biases, as far as they were looked for.
    pub parameters: Vec<f64>,
    pub iterations: usize,
    /// What each observation should have been, and that less what was observed, over the standard deviation and times the weight.
    pub estimates: Vec<[f64; 2]>, pub residuals: Vec<[f64; 2]>,
    /// Root mean square of the residuals.
    pub rms: f64,
    /// Covariance of the position, velocity and parameters; `None` if the measurements do not determine them all.
    pub covariance: Option<Vec<Vec<f64>>>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Unfit {
    Propagation(Failure),
    /// A signal cannot be followed: the orbit is far off.
    Measurement(usize),
    /// The measurements do not determine the orbit.
    Singular,
    /// The largest number of iterations was reached.
    TooManyIterations,
    NoMeasurements,
}

/// Columns depend on each other below this.
const SINGULAR: f64 = 1e-11;

/// Finds the orbit in GCRF that fits the observations best, starting from a first guess.
pub fn fit(forces: &Forces, earth: &Earth, start: Epoch, guess: &State, observations: &[Observation], search: &Search) -> Result<Fit, Unfit> {
    let mut order: Vec<usize> = (0..observations.len()).collect();
    order.sort_by_key(|&i| observations[i].date);
    let (&first, &last) = order.first().zip(order.last()).ok_or(Unfit::NoMeasurements)?;
    let distance = |i: usize| start.since(observations[i].date).abs();
    let mut unknowns: Vec<Guess> = guess.iter().zip(scales(guess, forces.mu, search.scale)).map(|(&value, scale)| Guess { value, scale }).collect();
    let mut coefficients = Vec::new();
    if search.drag_coefficient {
        coefficients.push(Parameter::DragCoefficient);
        unknowns.push(Guess { value: forces.drag.map_or(0.0, |d| d.coefficient), scale: COEFFICIENT });
    }
    if search.reflection_coefficient {
        coefficients.push(Parameter::ReflectionCoefficient);
        unknowns.push(Guess { value: forces.sunlight.map_or(0.0, |s| s.0.reflection), scale: COEFFICIENT });
    }
    unknowns.extend(search.biases);
    let mut model = Model { forces, earth, start, mass: guess[6], observations, search, coefficients, unknowns, forward: distance(first) <= distance(last), order, light: vec![0.0; observations.len()] };
    let mut point = vec![0.0; model.unknowns.len()];
    let mut previous: Option<Vec<f64>> = None;
    for iterations in 1..=search.max_iterations {
        // Orekit turns scaled values into real ones, back, and once more
        for (p, u) in point.iter_mut().zip(&model.unknowns) { *p = (u.value + u.scale * *p - u.value) / u.scale; }
        let values: Vec<f64> = point.iter().zip(&model.unknowns).map(|(p, u)| u.value + u.scale * p).collect();
        let mut evaluation = model.evaluate(&values)?;
        if previous.is_some_and(|before| point.iter().zip(before).fold(0.0, |max: f64, (a, b)| max.max((a - b).abs())) <= search.threshold) {
            return Ok(model.finish(values, evaluation, iterations));
        }
        previous = Some(point.clone());
        let mut step = vec![0.0; point.len()];
        if !least_squares(&mut evaluation.columns, &mut evaluation.residuals, &mut step, SINGULAR) { return Err(Unfit::Singular); }
        for (p, d) in point.iter_mut().zip(step) { *p += d; }
    }
    Err(Unfit::TooManyIterations)
}

/// Small change of a drag or reflection coefficient.
const COEFFICIENT: f64 = 0.125;

/// Sizes of small changes of the coordinates.
fn scales(state: &State, mu: f64, position: f64) -> [f64; 6] {
    let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
    let speed = mu * position / (v.norm() * p.norm_sq());
    [position, position, position, speed, speed, speed]
}

struct Model<'a> {
    forces: &'a Forces<'a>, earth: &'a Earth, start: Epoch, mass: f64, observations: &'a [Observation], search: &'a Search<'a>,
    /// Of the forces, to be found.
    coefficients: Vec<Parameter>,
    /// Position, velocity, coefficients, biases.
    unknowns: Vec<Guess>,
    forward: bool,
    /// The observations by their date.
    order: Vec<usize>,
    /// How long before each observation the signal was at the satellite (s), by the last evaluation.
    light: Vec<f64>,
}

/// Residuals, and minus their derivatives with respect to each scaled unknown, in the order in which the observations are met.
struct Evaluation { rows: Vec<(usize, usize)>, residuals: Vec<f64>, columns: Vec<Vec<f64>>, estimates: Vec<[f64; 2]> }

impl Model<'_> {
    fn state(&self, values: &[f64]) -> State { std::array::from_fn(|i| if i < 6 { values[i] } else { self.mass }) }

    fn evaluate(&mut self, values: &[f64]) -> Result<Evaluation, Unfit> {
        // the orbit is wanted when the signals were at the satellite, as far as that is known
        let mut next: Vec<(Epoch, usize)> = self.order.iter().map(|&i| (self.observations[i].date.shifted(-self.light[i]), i)).collect();
        next.sort_by_key(|n| n.0);
        let ends = [next[0].0.shifted(-1.0), next[next.len() - 1].0.shifted(1.0)];
        let ends = if self.forward { ends } else { next.reverse(); [ends[1], ends[0]] };

        let state = self.state(values);
        let [_, _, _, speed, ..] = scales(&state, self.forces.mu, self.search.tolerance);
        let relative = self.search.tolerance / Vector3::new(state[0], state[1], state[2]).norm();
        let steps = Steps { min: self.search.min_step, max: self.search.max_step, relative: [relative; 7],
            absolute: std::array::from_fn(|i| match i { 0..3 => self.search.tolerance, 3..6 => speed, _ => 1e-6 }) };
        let found = |parameter: Parameter| self.coefficients.iter().position(|&c| c == parameter).map(|i| values[6 + i]);
        let forces = Forces {
            drag: self.forces.drag.map(|d| Drag { coefficient: found(Parameter::DragCoefficient).unwrap_or(d.coefficient), ..d }),
            sunlight: self.forces.sunlight.map(|(s, e, earth)| (Sunlight { reflection: found(Parameter::ReflectionCoefficient).unwrap_or(s.reflection), ..s }, e, earth)),
            ..*self.forces
        };

        let rows = next.len() * 2;
        let mut e = Evaluation { rows: Vec::with_capacity(rows), residuals: Vec::with_capacity(rows), columns: self.unknowns.iter().map(|_| Vec::with_capacity(rows)).collect(),
            estimates: vec![[f64::NAN; 2]; self.observations.len()] };
        let mut lost = None;
        let dates: Vec<Epoch> = next.iter().map(|n| n.0).collect();
        let first_bias = 6 + self.coefficients.len();
        follow(&forces, &self.coefficients, self.start, &state, ends, &steps, &dates, |k, date, at| {
            let i = next[k].1;
            let o = &self.observations[i];
            let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
            let satellite = Satellite { date, position: part(at.state, 0), velocity: part(at.state, 3), acceleration: part(at.slope, 3), mu: self.forces.mu };
            let Some((estimated, dt)) = estimate(o.kind, self.earth, &o.observer, &satellite, o.date) else { lost = lost.or(Some(i)); return };
            self.light[i] = o.date.since(date.shifted(dt));
            let (matrix, slope) = (at.tangent.matrix(), at.tangent_slope.matrix());
            for (j, [value, slopes @ ..]) in estimated.iter().enumerate().take(o.width()) {
                let value = o.bias[j].map_or(*value, |b| value + values[first_bias + b]);
                e.estimates[i][j] = value;
                e.rows.push((i, j));
                e.residuals.push(0.0 - o.weight[j] * (value - o.value[j]) / o.sigma[j]);
                for (c, (column, unknown)) in e.columns.iter_mut().zip(&self.unknowns).enumerate() {
                    let along = |state: [f64; 6], rate: [f64; 6]| (0..6).fold(0.0, |sum, r| sum + slopes[r] * (state[r] + dt * rate[r]));
                    let partial = if c < 6 { along(matrix.map(|row| row[c]), slope.map(|row| row[c])) }
                        else if c < first_bias { along(at.tangent.column(c - 6), at.tangent_slope.column(c - 6)) }
                        else { shows(&o.bias[..o.width()], j, c - first_bias) };
                    column.push(o.weight[j] * partial / o.sigma[j] * unknown.scale);
                }
            }
        }).map_err(Unfit::Propagation)?;
        lost.map_or(Ok(e), |i| Err(Unfit::Measurement(i)))
    }

    fn finish(&self, values: Vec<f64>, e: Evaluation, iterations: usize) -> Fit {
        let mut residuals = vec![[f64::NAN; 2]; self.observations.len()];
        for (&(i, j), r) in e.rows.iter().zip(&e.residuals) { residuals[i][j] = -r; }
        let sum = e.residuals.iter().fold(0.0, |sum, r| sum + r * r);
        let n = values.len();
        let mut covariance: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        let determined = invert(&mut normal(&e.columns), &mut covariance, SINGULAR);
        for (row, a) in covariance.iter_mut().zip(&self.unknowns) { for (c, b) in row.iter_mut().zip(&self.unknowns) { *c *= a.scale * b.scale; } }
        Fit { state: self.state(&values), parameters: values[6..].to_vec(), iterations, estimates: e.estimates, residuals,
            rms: (sum / e.residuals.len() as f64).sqrt(), covariance: determined.then_some(covariance) }
    }
}

/// Derivative of number `j` of an observation with respect to a bias. If only the second number has one, Orekit takes it for the
/// first (NEW-2 in `docs/UPSTREAM-FINDINGS.md`).
fn shows(biases: &[Option<usize>], j: usize, bias: usize) -> f64 {
    if biases.iter().flatten().nth(j) == Some(&bias) { 1.0 } else { 0.0 }
}

/// Products of the columns with each other. The order of the sum depends on their length, as in Hipparchus.
fn normal(columns: &[Vec<f64>]) -> Vec<Vec<f64>> {
    const BLOCK: usize = 52;
    let large = columns[0].len() * columns.len() > 4096;
    columns.iter().map(|a| columns.iter().map(|b| {
        if !large { return a.iter().zip(b).fold(0.0, |sum, (a, b)| sum + a * b); }
        a.chunks(BLOCK).zip(b.chunks(BLOCK)).fold(0.0, |total, (a, b)| {
            let (fours, rest) = (a.chunks_exact(4).zip(b.chunks_exact(4)), a.len() / 4 * 4);
            let sum = fours.fold(0.0, |sum, (a, b)| sum + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]));
            total + (rest..a.len()).fold(sum, |sum, k| sum + a[k] * b[k])
        })
    }).collect()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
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
            Observation { kind, observer, date, value: crate::measurements::measure(kind, &earth, &observer, &satellite, date).unwrap(), sigma: [sigma; 2], weight: [1.0; 2], bias: [None; 2] }
        }).collect();
        let guess = std::array::from_fn(|i| TRUE[i] + [900.0, -500.0, 700.0, 0.5, -0.8, 0.3, 0.0][i]);
        fit(&forces, &earth, start, &guess, &observations, &Search { drag_coefficient: false, reflection_coefficient: false, biases: &[], scale: 10.0, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, threshold: 1e-6, max_iterations: 9 })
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
