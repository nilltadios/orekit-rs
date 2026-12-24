//! Batch least squares, as `BatchLSEstimator`.
use super::timings::Timings;
use super::{rounded, Estimate, Guess, Model, Observation, Unfit};
use crate::math::levenberg_marquardt::{minimize, Rule, Sample};
use crate::math::matrix::{dot, dot_by_four, identity, least_squares, solve, Matrix6};
use crate::propagation::{follow, Failure, Snapshot, State};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub struct Fit {
    /// Position, velocity and mass at the date of the first guess, or elements and mass.
    pub state: State,
    /// Parameters of the forces and numbers of the observations, as far as they were looked for.
    pub parameters: Vec<f64>,
    pub iterations: usize,
    /// What each observation should have been, and that less what was observed, over the standard deviation and times the weight.
    pub estimates: Vec<[f64; 6]>, pub residuals: Vec<[f64; 6]>,
    /// Which observations are left out as outliers.
    pub left_out: Vec<bool>,
    /// Root mean square of the residuals of the others. As in Orekit their number is that of the orbit that was tried last, even if the one before was better (F288 in docs/UPSTREAM-FINDINGS.md).
    pub rms: f64,
    /// Covariance of the position and velocity or the elements, and of the parameters; `None` if the measurements do not determine them all.
    pub covariance: Option<Vec<Vec<f64>>>,
}

/// How to go from one orbit to a better one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method { GaussNewton,
    /// Better from far away.
    LevenbergMarquardt }

/// When to end: when no scaled unknown changes by more than `threshold`; or else in vain.
#[derive(Clone, Copy, Debug)]
pub struct Limits { pub threshold: f64, pub iterations: usize, pub evaluations: usize }

/// Columns depend on each other below this.
const SINGULAR: f64 = 1e-11;

/// Finds the orbit in GCRF that fits the observations best, starting from a first guess.
pub fn fit(model: &Model, start: Epoch, guess: &State, observations: &[Observation], method: Method, limits: Limits) -> Result<Fit, Unfit> {
    search(Numerical { model, timings: Timings::new(model.forces, model.parameters) }, start, guess, observations, method, limits)
}

/// How to propagate orbits past the observations.
pub(super) trait Way {
    /// The orbit, the parameters of the forces and the numbers of the observations.
    fn unknowns(&self, guess: &State) -> Vec<Guess>;
    /// How many parameters of the forces are to be found.
    fn coefficients(&self) -> usize;
    /// Notes that these parameters of the forces are tried, before they are rounded for the propagation.
    fn try_first(&mut self, _coefficients: &[f64]) {}
    /// Goes from `start` to the first of the `ends` and then to the other, and shows the satellite at each of the `dates`.
    fn follow(&mut self, state: &State, coefficients: &[f64], start: Epoch, ends: [Epoch; 2], dates: &[Epoch], see: &mut dyn FnMut(usize, &dyn Sight)) -> Result<(), Failure>;
}

/// The satellite at some date.
pub(super) trait Sight {
    fn date(&self) -> Epoch;
    /// What should be observed, with derivatives with respect to numbers whose [`Self::change`] is known. `None` if the signal cannot be followed.
    fn estimate(&self, o: &Observation, others: &[f64]) -> Option<Estimate>;
    /// How these numbers change with unknown `c`, a parameter of the forces after the first six, and the rate of that.
    fn change(&self, c: usize) -> [[f64; 6]; 2];
}

struct Seen<'s> { model: &'s Model<'s>, date: Epoch, at: Snapshot<'s>, changes: [Matrix6; 2] }

impl Sight for Seen<'_> {
    fn date(&self) -> Epoch { self.date }
    fn estimate(&self, o: &Observation, others: &[f64]) -> Option<Estimate> { self.model.estimate(o, self.date, self.at.state, self.at.slope, others) }
    fn change(&self, c: usize) -> [[f64; 6]; 2] { if c < 6 { self.changes.map(|m| m.map(|row| row[c])) } else { [self.at.tangent.column(c - 6), self.at.tangent_slope.column(c - 6)] } }
}

/// By numerical propagation.
struct Numerical<'a> { model: &'a Model<'a>, timings: Timings }

impl Way for Numerical<'_> {
    fn unknowns(&self, guess: &State) -> Vec<Guess> { self.model.unknowns(guess) }
    fn coefficients(&self) -> usize { self.model.parameters.len() }
    fn try_first(&mut self, coefficients: &[f64]) { self.timings.set(self.model.parameters, coefficients); }
    fn follow(&mut self, state: &State, coefficients: &[f64], start: Epoch, ends: [Epoch; 2], dates: &[Epoch], see: &mut dyn FnMut(usize, &dyn Sight)) -> Result<(), Failure> {
        self.timings.set(self.model.parameters, coefficients);
        let model = self.model;
        let changed = model.changed(coefficients, &self.timings);
        follow(&model.forces(&changed), model.parameters, start, state, ends, &model.steps(state), dates,
            |k, date, at| see(k, &Seen { model, date, changes: [at.tangent.matrix(), at.tangent_slope.matrix()], at }))
    }
}

/// See [`fit`].
pub(super) fn search<W: Way>(way: W, start: Epoch, guess: &State, observations: &[Observation], method: Method, limits: Limits) -> Result<Fit, Unfit> {
    let mut order: Vec<usize> = (0..observations.len()).collect();
    order.sort_by_key(|&i| observations[i].date);
    let (&first, &last) = order.first().zip(order.last()).ok_or(Unfit::NoMeasurements)?;
    let distance = |i: usize| start.since(observations[i].date).abs();
    let forward = distance(first) <= distance(last);
    let unknowns = way.unknowns(guess);
    let mut point: Vec<f64> = unknowns.iter().map(|u| u.start).collect();
    let mut batch = Batch { way, start, mass: guess[6], observations, unknowns, forward, order, light: vec![0.0; observations.len()], used: 0 };
    let converged = |before: &[f64], now: &[f64]| now.iter().zip(before).fold(0.0, |max: f64, (a, b)| max.max((a - b).abs())) <= limits.threshold;
    if method == Method::LevenbergMarquardt {
        let optimum = minimize(&point, Rule { iterations: limits.iterations, evaluations: limits.evaluations, one_matrix: true }, |iteration, point| batch.evaluate(iteration, point), |a, b| converged(&a.point, &b.point))?;
        return Ok(batch.finish(optimum.sample, optimum.iterations));
    }
    let mut previous: Option<Vec<f64>> = None;
    for iterations in 1..=limits.iterations.min(limits.evaluations) {
        let mut evaluation = batch.evaluate(iterations, &point)?;
        point.copy_from_slice(&evaluation.point);
        if previous.is_some_and(|before| converged(&before, &point)) { return Ok(batch.finish(evaluation, iterations)); }
        previous = Some(point.clone());
        let mut step = vec![0.0; point.len()];
        if !least_squares(&mut evaluation.columns, &mut evaluation.residuals, &mut step, SINGULAR) { return Err(Unfit::Singular); }
        for (p, d) in point.iter_mut().zip(step) { *p += d; }
    }
    Err(Unfit::TooManyIterations)
}

struct Batch<'a, W> {
    way: W, start: Epoch, mass: f64, observations: &'a [Observation<'a>],
    unknowns: Vec<Guess>,
    forward: bool,
    /// The observations by their date.
    order: Vec<usize>,
    /// How long before each observation the signal was at the satellite (s), by the last evaluation.
    light: Vec<f64>,
    /// How many numbers of observations the last evaluation did not leave out.
    used: usize,
}

/// Which value of which observation each residual belongs to, in the order in which they are met; which observations are left out; and what they should be.
struct Notes { rows: Vec<(usize, usize)>, left_out: Vec<bool>, estimates: Vec<[f64; 6]> }
type Evaluation = Sample<Notes>;

impl<W: Way> Batch<'_, W> {
    fn values(&self, point: &[f64]) -> Vec<f64> { point.iter().zip(&self.unknowns).map(|(p, u)| u.at(*p)).collect() }
    fn state(&self, values: &[f64]) -> State { std::array::from_fn(|i| if i < 6 { values[i] } else { self.mass }) }

    fn evaluate(&mut self, iteration: usize, scaled: &[f64]) -> Result<Evaluation, Unfit> {
        // Orekit turns scaled values into real ones, back, and once more
        let point: Vec<f64> = scaled.iter().zip(&self.unknowns).map(|(p, u)| rounded(*p, u)).collect();
        let coefficients = 6..6 + self.way.coefficients();
        let first: Vec<f64> = scaled[coefficients.clone()].iter().zip(&self.unknowns[coefficients]).map(|(p, u)| u.at(*p)).collect();
        self.way.try_first(&first);
        let values = self.values(&point);

        // the orbit is wanted when the signals were at the satellite, as far as that is known
        let mut next: Vec<(Epoch, usize)> = self.order.iter().map(|&i| (self.observations[i].date.shifted(-self.light[i]), i)).collect();
        next.sort_by_key(|n| n.0);
        let ends = [next[0].0.shifted(-1.0), next[next.len() - 1].0.shifted(1.0)];
        let ends = if self.forward { ends } else { next.reverse(); [ends[1], ends[0]] };

        let (state, (coefficients, others)) = (self.state(&values), values[6..].split_at(self.way.coefficients()));
        let count = self.observations.len();
        let notes = Notes { rows: Vec::new(), left_out: vec![false; count], estimates: vec![[f64::NAN; 6]; count] };
        let mut e = Evaluation { residuals: Vec::new(), columns: vec![Vec::new(); values.len()], point, more: notes };
        let mut lost = None;
        let dates: Vec<Epoch> = next.iter().map(|n| n.0).collect();
        let Self { way, observations, unknowns, light, .. } = self;
        way.follow(&state, coefficients, self.start, ends, &dates, &mut |k, at| {
            let i = next[k].1;
            let o = &observations[i];
            let Some(estimate) = at.estimate(o, others) else { lost = lost.or(Some(i)); return };
            light[i] = o.date.since(estimate.when(at.date()));
            let out = o.is_outlier(&estimate.value, iteration, None);
            e.more.left_out[i] = out;
            let changes: Vec<_> = (0..if out { 0 } else { 6 + coefficients.len() }).map(|c| at.change(c)).collect();
            for (j, value) in estimate.value.into_iter().enumerate().take(o.quantity.width()) {
                e.more.estimates[i][j] = value;
                e.more.rows.push((i, j));
                if out {
                    e.residuals.push(0.0);
                    for column in &mut e.columns { column.push(0.0); }
                    continue;
                }
                e.residuals.push(0.0 - o.weight[j] * (value - o.value[j]) / o.sigma[j]);
                for (c, (column, unknown)) in e.columns.iter_mut().zip(&*unknowns).enumerate() {
                    let partial = if let Some(&[change, rate]) = changes.get(c) { estimate.along(j, change, rate) } else { estimate.by_other(o, j, c - changes.len()) };
                    column.push(o.weight[j] * partial / o.sigma[j] * unknown.scale);
                }
            }
        }).map_err(Unfit::Propagation)?;
        self.used = e.more.rows.iter().filter(|r| !e.more.left_out[r.0]).count();
        lost.map_or(Ok(e), |i| Err(Unfit::Measurement(i)))
    }

    fn finish(&self, e: Evaluation, iterations: usize) -> Fit {
        let values = self.values(&e.point);
        let Notes { rows, left_out, estimates } = e.more;
        let mut residuals = vec![[f64::NAN; 6]; self.observations.len()];
        for (&(i, j), r) in rows.iter().zip(&e.residuals) { residuals[i][j] = if left_out[i] { f64::NAN } else { 0.0 - r }; }
        let sum = e.residuals.iter().fold(0.0, |sum, r| sum + r * r);
        let mut covariance = identity(values.len());
        let determined = solve(&mut normal(&e.columns), &mut covariance, SINGULAR);
        for (row, a) in covariance.iter_mut().zip(&self.unknowns) { for (c, b) in row.iter_mut().zip(&self.unknowns) { *c *= a.scale * b.scale; } }
        Fit { state: self.state(&values), parameters: values[6..].to_vec(), iterations, estimates, residuals,
            rms: (sum / self.used as f64).sqrt(), left_out, covariance: determined.then_some(covariance) }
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
    use crate::measurements::{measure, Clock, Kind, Observer, Satellite};
    use crate::propagation::{Forces, Steps};
    use crate::ellipsoid::Ellipsoid;
    use crate::frames::Eop;
    use crate::propagation::{propagate, Variables};
    use crate::time::Utc;

    const MU: f64 = 3.986004415e14;
    const TRUE: State = [7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3, 500.0];

    fn try_fit(measurements: usize, method: Method) -> Result<Fit, Unfit> {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, forces, start) = (Earth { utc, eop: Eop::EMPTY }, Forces { mu: MU, ..Forces::default() }, Epoch::J2000);
        let wgs84 = Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257223563 };
        let dates: Vec<Epoch> = (0..measurements).map(|i| start.shifted(200.0 * i as f64 - 700.0)).collect();
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
        let observations: Vec<Observation> = dates.iter().enumerate().map(|(i, &date)| {
            let state = propagate(&forces, Variables::Cartesian, start, &TRUE, date, &steps, &[], |_, _| {}).unwrap().y;
            let (kind, sigma) = if i % 3 == 0 { (Kind::AzimuthElevation { near: 0.0 }, 1e-5) } else { (Kind::Range { two_way: i % 2 == 0 }, 1.0) };
            let satellite = Satellite { date, position: Vector3::new(state[0], state[1], state[2]), velocity: Vector3::new(state[3], state[4], state[5]), acceleration: Vector3::ZERO, mu: MU, clock: Clock::PERFECT, elements: None };
            let observer = Observer::new(wgs84, 0.5, i as f64, 100.0);
            let [a, b] = measure(kind, &earth, &observer, &satellite, date).unwrap();
            Observation { quantity: Quantity::FromStation(kind, observer), date, value: [a, b, 0.0, 0.0, 0.0, 0.0], sigma: [sigma; 6], weight: [1.0; 6], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let guess = std::array::from_fn(|i| TRUE[i] + [900.0, -500.0, 700.0, 0.5, -0.8, 0.3, 0.0][i]);
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, scale: 10.0, parameters: &[], others: &[] };
        fit(&model, start, &guess, &observations, method, Limits { threshold: 1e-6, iterations: 9, evaluations: 30 })
    }

    #[test]
    fn finds_the_orbit_that_was_observed() {
        for method in [Method::GaussNewton, Method::LevenbergMarquardt] {
            let fit = try_fit(20, method).unwrap();
            for i in 0..6 { assert!((fit.state[i] - TRUE[i]).abs() < [1e-2, 1e-5][i / 3], "{:?}", fit.state); }
            assert!(fit.rms < 1e-2);
            let covariance = fit.covariance.unwrap();
            assert!((0..6).all(|i| covariance[i][i] > 0.0));
        }
    }

    #[test]
    fn finds_when_a_burn_starts_and_stops() {
        use crate::attitude::Attitude;
        use crate::events::Limit;
        use crate::math::Rotation;
        use crate::propagation::{Burn, Burner, Cost, Maneuvers, Parameter};
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, start) = (Earth { utc, eop: Eop::EMPTY }, Epoch::J2000);
        let plan = |from: f64, to: f64| Maneuvers { burns: vec![Burn::new(start.shifted(from), to - from, 100.0, 300.0, Vector3::new(1.0, 1.0, 0.0), Cost::Norm, Attitude::Fixed(Rotation::IDENTITY))], impulses: vec![], earth: &earth };
        let (planned, real) = (plan(1000.0, 1200.0), plan(1003.0, 1198.0));
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
        let observations: Vec<Observation> = (1..30).map(|i| {
            let date = start.shifted(150.0 * i as f64);
            let state = propagate(&Forces { mu: MU, maneuvers: Some(&real), ..Forces::default() }, Variables::Cartesian, start, &TRUE, date, &steps, &[], |_, _| {}).unwrap().y;
            Observation { quantity: Quantity::Position, date, value: std::array::from_fn(|i| state[i]), sigma: [1.0; 6], weight: [1.0; 6], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let parameters = [Limit::Start, Limit::Stop].map(|limit| Parameter::Timing(Burner::Burn(0), limit));
        let forces = Forces { mu: MU, maneuvers: Some(&planned), ..Forces::default() };
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, scale: 10.0, parameters: &parameters, others: &[] };
        let found = fit(&model, start, &TRUE, &observations, Method::GaussNewton, Limits { threshold: 1e-6, iterations: 20, evaluations: 30 }).unwrap();
        for (x, real) in found.parameters.iter().zip([3.0, -2.0]) { assert!((x - real).abs() < 1e-3, "{:?}", found.parameters); }
    }

    #[test]
    fn nothing_observed() { assert!(matches!(try_fit(0, Method::GaussNewton), Err(Unfit::NoMeasurements))); }
}
