//! Orbit determination by batch least squares: the orbit that fits measurements best, as by Orekit's `BatchLSEstimator` with a
//! numerical propagator in Cartesian coordinates and a Gauss-Newton optimizer.
use crate::frames::Earth;
use crate::math::matrix::{inverse, least_squares, Matrix6};
use crate::math::Vector3;
use crate::measurements::{estimate, Kind, Observer, Satellite};
use crate::propagation::{Course, Failure, Forces, State, Steps};
use crate::time::Epoch;

/// A measurement that was made. Ranges and their rates only use the first number of each pair.
#[derive(Clone, Copy, Debug)]
pub struct Observation { pub kind: Kind, pub observer: Observer, pub date: Epoch, pub value: [f64; 2], pub sigma: [f64; 2], pub weight: [f64; 2] }

impl Observation { fn width(&self) -> usize { if matches!(self.kind, Kind::Range { .. } | Kind::RangeRate { .. }) { 1 } else { 2 } } }

/// How to look for the orbit.
#[derive(Clone, Copy, Debug)]
pub struct Search {
    /// Size of a small change of the position (m), by which the coordinates are scaled.
    pub scale: f64,
    /// Limits of the integration step (s), and the error of the position allowed in one (m).
    pub min_step: f64, pub max_step: f64, pub tolerance: f64,
    /// Ends when no scaled coordinate changes by more than this.
    pub threshold: f64,
    pub max_iterations: usize,
}

#[derive(Clone, Debug)]
pub struct Fit {
    /// Position, velocity and mass at the date of the first guess.
    pub state: State,
    pub iterations: usize,
    /// What each observation should have been, and that less what was observed, over the standard deviation and times the weight.
    pub estimates: Vec<[f64; 2]>, pub residuals: Vec<[f64; 2]>,
    /// Root mean square of the residuals.
    pub rms: f64,
    /// Covariance of the position and velocity; `None` if the measurements do not determine them all.
    pub covariance: Option<Matrix6>,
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
    let mut model = Model { forces, earth, start, guess, observations, search, scales: scales(guess, forces.mu, search.scale), forward: distance(first) <= distance(last), order, light: vec![0.0; observations.len()] };
    let mut point = [0.0; 6];
    let mut previous: Option<[f64; 6]> = None;
    for iterations in 1..=search.max_iterations {
        // the scaled coordinates that the rounded ones stand for
        point = std::array::from_fn(|i| (model.coordinate(i, point[i]) - guess[i]) / model.scales[i]);
        let evaluation = model.evaluate(&point)?;
        if previous.is_some_and(|p| (0..6).fold(0.0, |max: f64, i| max.max((point[i] - p[i]).abs())) <= search.threshold) {
            return Ok(model.finish(&point, evaluation, iterations));
        }
        previous = Some(point);
        let step = least_squares(evaluation.columns, evaluation.residuals, SINGULAR).ok_or(Unfit::Singular)?;
        for (p, d) in point.iter_mut().zip(step) { *p += d; }
    }
    Err(Unfit::TooManyIterations)
}

/// Sizes of small changes of the coordinates.
fn scales(state: &State, mu: f64, position: f64) -> [f64; 6] {
    let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
    let speed = mu * position / (v.norm() * p.norm_sq());
    [position, position, position, speed, speed, speed]
}

struct Model<'a> {
    forces: &'a Forces<'a>, earth: &'a Earth, start: Epoch, guess: &'a State, observations: &'a [Observation], search: &'a Search, scales: [f64; 6],
    forward: bool,
    /// The observations by their date.
    order: Vec<usize>,
    /// How long before each observation the signal was at the satellite (s), by the last evaluation.
    light: Vec<f64>,
}

/// Residuals, and minus their derivatives with respect to each scaled coordinate, in the order in which the observations are met.
struct Evaluation { rows: Vec<(usize, usize)>, residuals: Vec<f64>, columns: [Vec<f64>; 6], estimates: Vec<[f64; 2]> }

impl Model<'_> {
    fn coordinate(&self, i: usize, scaled: f64) -> f64 { self.guess[i] + self.scales[i] * scaled }

    fn state(&self, point: &[f64; 6]) -> State { std::array::from_fn(|i| if i < 6 { self.coordinate(i, point[i]) } else { self.guess[6] }) }

    fn evaluate(&mut self, point: &[f64; 6]) -> Result<Evaluation, Unfit> {
        // the orbit is wanted when the signals were at the satellite, as far as that is known
        let mut next: Vec<(Epoch, usize)> = self.order.iter().map(|&i| (self.observations[i].date.shifted(-self.light[i]), i)).collect();
        next.sort_by_key(|n| n.0);
        let ends = [next[0].0.shifted(-1.0), next[next.len() - 1].0.shifted(1.0)];
        let [from, to] = if self.forward { ends } else { next.reverse(); [ends[1], ends[0]] };

        let state = self.state(point);
        let [_, _, _, speed, ..] = scales(&state, self.forces.mu, self.search.tolerance);
        let relative = self.search.tolerance / Vector3::new(state[0], state[1], state[2]).norm();
        let steps = Steps { min: self.search.min_step, max: self.search.max_step, relative: [relative; 7],
            absolute: std::array::from_fn(|i| match i { 0..3 => self.search.tolerance, 3..6 => speed, _ => 1e-6 }) };
        let mut course = Course::new(self.start, state);
        course.follow(self.forces, from, &steps, &[], |_, _, _| {}).map_err(Unfit::Propagation)?;

        let rows = next.len() * 2;
        let mut e = Evaluation { rows: Vec::with_capacity(rows), residuals: Vec::with_capacity(rows), columns: std::array::from_fn(|_| Vec::with_capacity(rows)),
            estimates: vec![[f64::NAN; 2]; self.observations.len()] };
        let mut lost = None;
        let dates: Vec<Epoch> = next.iter().map(|n| n.0).collect();
        course.follow(self.forces, to, &steps, &dates, |k, date, at| {
            let i = next[k].1;
            let o = &self.observations[i];
            let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
            let satellite = Satellite { date, position: part(at.state, 0), velocity: part(at.state, 3), acceleration: part(at.slope, 3), mu: self.forces.mu };
            let Some((values, dt)) = estimate(o.kind, self.earth, &o.observer, &satellite, o.date) else { lost = lost.or(Some(i)); return };
            self.light[i] = o.date.since(date.shifted(dt));
            let (matrix, slope) = (at.matrix.matrix(), at.matrix_slope.matrix());
            for (j, [value, slopes @ ..]) in values.iter().enumerate().take(o.width()) {
                e.estimates[i][j] = *value;
                e.rows.push((i, j));
                e.residuals.push(0.0 - o.weight[j] * (value - o.value[j]) / o.sigma[j]);
                for (c, column) in e.columns.iter_mut().enumerate() {
                    let partial = (0..6).fold(0.0, |sum, r| sum + slopes[r] * (matrix[r][c] + dt * slope[r][c]));
                    column.push(o.weight[j] * partial / o.sigma[j] * self.scales[c]);
                }
            }
        }).map_err(Unfit::Propagation)?;
        lost.map_or(Ok(e), |i| Err(Unfit::Measurement(i)))
    }

    fn finish(&self, point: &[f64; 6], e: Evaluation, iterations: usize) -> Fit {
        let mut residuals = vec![[f64::NAN; 2]; self.observations.len()];
        for (&(i, j), r) in e.rows.iter().zip(&e.residuals) { residuals[i][j] = -r; }
        let sum = e.residuals.iter().fold(0.0, |sum, r| sum + r * r);
        let covariance = inverse(&normal(&e.columns), SINGULAR).map(|c| std::array::from_fn(|i| std::array::from_fn(|j| self.scales[i] * self.scales[j] * c[i][j])));
        Fit { state: self.state(point), iterations, estimates: e.estimates, residuals, rms: (sum / e.residuals.len() as f64).sqrt(), covariance }
    }
}

/// Products of the columns with each other. The order of the sum depends on their length, as in Hipparchus.
fn normal(columns: &[Vec<f64>; 6]) -> Matrix6 {
    const BLOCK: usize = 52;
    let large = columns[0].len() * 6 > 4096;
    std::array::from_fn(|i| std::array::from_fn(|j| {
        let (a, b) = (&columns[i], &columns[j]);
        if !large { return a.iter().zip(b).fold(0.0, |sum, (a, b)| sum + a * b); }
        a.chunks(BLOCK).zip(b.chunks(BLOCK)).fold(0.0, |total, (a, b)| {
            let (fours, rest) = (a.chunks_exact(4).zip(b.chunks_exact(4)), a.len() / 4 * 4);
            let sum = fours.fold(0.0, |sum, (a, b)| sum + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]));
            total + (rest..a.len()).fold(sum, |sum, k| sum + a[k] * b[k])
        })
    }))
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
            Observation { kind, observer, date, value: crate::measurements::measure(kind, &earth, &observer, &satellite, date).unwrap(), sigma: [sigma; 2], weight: [1.0; 2] }
        }).collect();
        let guess = std::array::from_fn(|i| TRUE[i] + [900.0, -500.0, 700.0, 0.5, -0.8, 0.3, 0.0][i]);
        fit(&forces, &earth, start, &guess, &observations, &Search { scale: 10.0, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, threshold: 1e-6, max_iterations: 9 })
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
