//! Batch least squares, as `BatchLSEstimator`.
use super::several::{about, no_measurements, Picture, Places};
use super::timings::Timings;
use super::{rounded, singular, Guess, Measurement, Sought};
use crate::errors::{Error, Hipparchus};
use crate::math::levenberg_marquardt::{minimize, Rule, Sample, Stopped};
use crate::math::matrix::{dot, dot_by_four, identity, least_squares, solve, transposed};
use crate::propagation::{follow, State};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub struct Fit {
    /// Position, velocity and mass of each satellite at the date of its first guess, or elements and mass.
    pub states: Vec<State>,
    /// Parameters of the forces in the order in which they first appear, and numbers of the observations, as far as they were looked for.
    pub parameters: Vec<f64>,
    pub iterations: usize,
    /// What each observation should have been, and that less what was observed, over the standard deviation and times the weight.
    pub estimates: Vec<[f64; 6]>, pub residuals: Vec<[f64; 6]>,
    /// Which observations are left out as outliers.
    pub left_out: Vec<bool>,
    /// Root mean square of the residuals of the others. As in Orekit their number is that of the orbits that were tried last, even if the ones before were better (F288 in docs/UPSTREAM-FINDINGS.md).
    pub rms: f64,
    /// Covariance of the coordinates or elements that were looked for and the parameters, unless the measurements do not determine them all.
    pub covariance: Result<Vec<Vec<f64>>, Error>,
    /// What the measurements, and all that was known before, say about the scaled unknowns.
    pub known: Known,
}

/// How to go from one orbit to a better one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method<'a> { GaussNewton,
    /// Gauss-Newton with what is known already, as `SequentialBatchLSEstimator`. As in Hipparchus, this holds each step back but does not pull towards what was found before (F480 in docs/UPSTREAM-FINDINGS.md).
    Sequential(&'a Known),
    /// Better from far away.
    LevenbergMarquardt }

/// Equations about scaled unknowns: a column for each unknown, and what they should give.
#[derive(Clone, Debug, PartialEq)]
pub struct Known { columns: Vec<Vec<f64>>, residuals: Vec<f64> }

impl Known {
    /// From the covariance of the scaled unknowns (`withAPrioriData`). It must have an inverse, in which the numbers on both sides of the diagonal differ by at most `symmetry` of them, and
    /// all pivots must be larger than `least`; Orekit takes 1e-15 and 1e-10 if nothing else is said.
    pub fn from_covariance(covariance: &[Vec<f64>], symmetry: f64, least: f64) -> Result<Self, Error> {
        let n = covariance.len();
        let mut inverse = identity(n);
        if !solve(&mut transposed(covariance), &mut inverse, SINGULAR) { return Err(singular()); }
        let mut columns = transposed(&inverse);
        let uneven = |&(i, j): &(usize, usize)| { let (a, b) = (columns[j][i], columns[i][j]); (a - b).abs() > symmetry * a.abs().max(b.abs()) };
        if let Some((i, j)) = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).find(uneven) { return Err(Error::new(Hipparchus::NonSymmetricMatrix, [i.into(), j.into(), symmetry.into()])); }
        // the triangle R with R^T R = the inverse, by its columns
        for i in 0..n {
            for x in &mut columns[i][i + 1..] { *x = 0.0; }
            if columns[i][i] <= least { return Err(Hipparchus::NotPositiveDefiniteMatrix.into()); }
            columns[i][i] = columns[i][i].sqrt();
            let inverse = 1.0 / columns[i][i];
            for q in (i + 1..n).rev() {
                columns[q][i] *= inverse;
                for p in q..n { let x = columns[q][i] * columns[p][i]; columns[p][q] -= x; }
            }
        }
        Ok(Self { columns, residuals: vec![0.0; n] })
    }

    /// These equations, and then others.
    fn and(&self, columns: &[Vec<f64>], residuals: &[f64]) -> Self {
        Self { columns: self.columns.iter().zip(columns).map(|(a, b)| [a.as_slice(), b].concat()).collect(), residuals: [self.residuals.as_slice(), residuals].concat() }
    }
}

/// What must change little from one iteration to the next to have found the orbits.
#[derive(Clone, Copy, Debug)]
pub enum Threshold { /// Each scaled unknown.
    Unknowns(f64),
    /// The root mean square of all residuals, relatively (`RMSConvergenceChecker`).
    Rms(f64) }

impl Threshold {
    fn reached<T>(self, before: &Sample<T>, now: &Sample<T>) -> bool {
        match self {
            Self::Unknowns(most) => now.point.iter().zip(&before.point).fold(0.0, |largest, (a, b)| crate::math::fast::max(largest, (a - b).abs())) <= most,
            Self::Rms(most) => {
                let rms = |s: &Sample<T>| (s.residuals.iter().fold(0.0, |sum, r| sum + r * r) / s.residuals.len() as f64).sqrt();
                (1.0 - rms(now) / rms(before)).abs() < most.abs()
            }
        }
    }
}

/// When to end: when little changes; or else in vain.
#[derive(Clone, Copy, Debug)]
pub struct Limits { pub threshold: Threshold, pub iterations: usize, pub evaluations: usize }

/// Columns depend on each other below this.
const SINGULAR: f64 = 1e-11;

/// Finds the orbits in GCRF that fit the measurements best, starting from first guesses.
pub fn fit(sought: &[Sought], measurements: &[Measurement], method: Method, limits: Limits) -> Result<Fit, Error> {
    let (places, unknowns) = Places::new(sought);
    places.have(measurements)?;
    let timings = Timings::new(sought, true);
    search(Several { places, measurements, timings }, unknowns, sought[0].start, measurements, method, limits)
}

/// How to propagate orbits past the measurements.
pub(super) trait Way {
    /// Goes from the start to the first of the `ends` and then to the other, and shows the measurements in this order, with the dates when the signals were at the satellites. Shows why instead where a signal cannot be followed.
    fn follow(&mut self, values: &[f64], ends: [Epoch; 2], next: &[(Epoch, usize)], see: &mut dyn FnMut(usize, Result<Sight, Error>)) -> Result<(), Error>;
    /// The orbits and the other numbers among the values of the unknowns.
    fn split(&self, values: Vec<f64>) -> (Vec<State>, Vec<f64>);
}

/// What the parts of a measurement should be.
pub(super) struct Sight<'s> {
    /// When the signal was at the first satellite.
    pub when: Epoch,
    pub values: Vec<[f64; 6]>,
    /// Calls its last argument with the derivatives of a number of a part with respect to unknowns, all of which count if one comes twice.
    pub partials: &'s dyn Fn(usize, usize, &mut dyn FnMut(usize, f64)),
}

/// Satellites with numerical propagation. Each goes its own way, so one can follow them one after the other.
struct Several<'a> { places: Places<'a>, measurements: &'a [Measurement<'a>], timings: Timings }

impl Way for Several<'_> {
    fn follow(&mut self, values: &[f64], ends: [Epoch; 2], next: &[(Epoch, usize)], see: &mut dyn FnMut(usize, Result<Sight, Error>)) -> Result<(), Error> {
        let (places, others) = (&self.places, &values[self.places.known..]);
        let involved: Vec<Vec<usize>> = next.iter().map(|n| self.measurements[n.1].satellites()).collect();
        let mut pictures = Vec::with_capacity(places.sought.len());
        // measurements before the end of a propagation that fails come first, and may fail themselves
        let mut broken = None;
        for (k, s) in places.sought.iter().enumerate() {
            let dates: Vec<Epoch> = next.iter().zip(&involved).filter(|(_, of)| of.contains(&k)).map(|(n, _)| n.0).collect();
            let mut seen = Vec::with_capacity(dates.len());
            let coefficients = places.coefficients(k, values);
            self.timings.set(k, s.model.parameters, &coefficients);
            if !dates.is_empty() {
                let state = places.state(k, values, s.state);
                let changed = s.model.changed(&coefficients, k, &self.timings);
                let followed = follow(&changed.forces(), s.model.parameters, s.start, &state, ends, &s.model.steps(&state, places.attraction(k, &values[places.orbits..])), &dates, |_, date, at| seen.push(Picture::new(date, &at, coefficients.len())));
                if let Err(e) = followed { broken.get_or_insert(e.into()); }
            }
            pictures.push(seen.into_iter());
        }
        for (n, (&(_, i), of)) in next.iter().zip(&involved).enumerate() {
            let m = &self.measurements[i];
            let at: Vec<(usize, Picture)> = of.iter().filter_map(|&k| Some((k, pictures[k].next()?))).collect();
            if at.len() < of.len() && let Some(e) = broken { return Err(e); }
            let of = |k: usize| at.iter().find(|p| p.0 == k).map(|(_, p)| (p.date, &p.state, &p.slope, places.attraction(k, &values[places.orbits..]))).expect("each satellite of a measurement is followed to its date");
            let estimates = match places.estimates(m, others, of) { Ok(all) => all, Err(e) => { see(n, Err(e)); continue } };
            let partials = |p: usize, j: usize, tell: &mut dyn FnMut(usize, f64)| {
                let (o, estimate) = (&m.parts()[p], &estimates[p]);
                for (k, picture) in &at {
                    let Some(estimate) = about(o, estimate, *k) else { continue };
                    for (c, i) in places.coordinates(*k) { tell(i, estimate.along(j, picture.matrix.map(|row| row[c]), picture.rate.map(|row| row[c]))); }
                    for (place, column) in places.parameters(*k).iter().zip(&picture.columns) { tell(place.value, estimate.along(j, column[0], column[1])); }
                }
                for i in places.known..places.count { tell(i, estimate.0.by_number(o, j, i - places.known)); }
            };
            see(n, Ok(Sight { when: estimates[0].0.when(at[0].1.date), values: estimates.iter().map(|e| e.0.value).collect(), partials: &partials }));
        }
        broken.map_or(Ok(()), Err)
    }

    fn split(&self, mut values: Vec<f64>) -> (Vec<State>, Vec<f64>) {
        let states = self.places.sought.iter().enumerate().map(|(k, s)| self.places.state(k, &values, s.state)).collect();
        (states, values.split_off(self.places.orbits))
    }
}

/// See [`fit`]; `start` is the date of the first orbit.
pub(super) fn search<W: Way>(way: W, unknowns: Vec<Guess>, start: Epoch, measurements: &[Measurement], method: Method, limits: Limits) -> Result<Fit, Error> {
    let mut order: Vec<usize> = (0..measurements.len()).collect();
    order.sort_by_key(|&i| measurements[i].date());
    let (&earliest, &latest) = order.first().zip(order.last()).ok_or_else(no_measurements)?;
    let distance = |i: usize| start.since(measurements[i].date()).abs();
    let forward = distance(earliest) <= distance(latest);
    let mut point: Vec<f64> = unknowns.iter().map(|u| u.start).collect();
    let mut first = vec![0];
    for m in measurements { first.push(first[first.len() - 1] + m.parts().len()); }
    let mut batch = Batch { way, measurements, first, unknowns, forward, order, light: vec![0.0; measurements.len()], used: 0 };
    if method == Method::LevenbergMarquardt {
        let optimum = minimize(&point, Rule { iterations: limits.iterations, evaluations: limits.evaluations, one_matrix: true }, |iteration, point| batch.evaluate(iteration, point), |before, now| limits.threshold.reached(before, now))?;
        return Ok(batch.finish(optimum.sample, optimum.iterations, None));
    }
    let known = if let Method::Sequential(known) = method { Some(known) } else { None };
    if let Some(k) = known && k.columns.len() != point.len() { return Err(Error::new(Hipparchus::DimensionsMismatch, [point.len().into(), k.columns.len().into()])); }
    let mut previous: Option<Evaluation> = None;
    for iterations in 1..=limits.iterations.min(limits.evaluations) {
        let mut evaluation = batch.evaluate(iterations, &point)?;
        point.copy_from_slice(&evaluation.point);
        if previous.is_some_and(|before| limits.threshold.reached(&before, &evaluation)) { return Ok(batch.finish(evaluation, iterations, known)); }
        let (columns, residuals) = (std::mem::take(&mut evaluation.columns), evaluation.residuals.clone());
        let mut equations = match known { Some(known) => known.and(&columns, &residuals), None => Known { columns, residuals } };
        let mut step = vec![0.0; point.len()];
        if !least_squares(&mut equations.columns, &mut equations.residuals, &mut step, SINGULAR) {
            // then it holds what Hipparchus compares with the limit, which passes if it is no number: the next evaluation tells what is wrong
            let known = equations.residuals.len().min(step.len());
            if step[..known].iter().any(|d| d.abs() <= SINGULAR) { return Err(Hipparchus::UnableToSolveSingularProblem.into()); }
            step.fill(f64::NAN);
        }
        previous = Some(evaluation);
        for (p, d) in point.iter_mut().zip(step) { *p += d; }
    }
    // an iteration is counted before its evaluation
    Err(if limits.iterations <= limits.evaluations { Stopped::TooManyIterations(limits.iterations) } else { Stopped::TooManyEvaluations(limits.evaluations) }.into())
}

struct Batch<'a, W> {
    way: W, measurements: &'a [Measurement<'a>],
    /// How many observations there are before each measurement.
    first: Vec<usize>,
    unknowns: Vec<Guess>,
    forward: bool,
    /// The measurements by their date.
    order: Vec<usize>,
    /// How long before each measurement the signal was at its first satellite (s), by the last evaluation.
    light: Vec<f64>,
    /// How many numbers of observations the last evaluation did not leave out.
    used: usize,
}

/// Which value of which observation each residual belongs to, in the order in which they are met; which observations are left out; and what they should be.
struct Notes { rows: Vec<(usize, usize)>, left_out: Vec<bool>, estimates: Vec<[f64; 6]> }
type Evaluation = Sample<Notes>;

impl<W: Way> Batch<'_, W> {
    fn values(&self, point: &[f64]) -> Vec<f64> { point.iter().zip(&self.unknowns).map(|(p, u)| u.at(*p)).collect() }

    fn evaluate(&mut self, iteration: usize, scaled: &[f64]) -> Result<Evaluation, Error> {
        // Orekit turns scaled values into real ones, back, and once more
        let point: Vec<f64> = scaled.iter().zip(&self.unknowns).map(|(p, u)| rounded(*p, u)).collect();
        let values = self.values(&point);
        let Self { way, measurements, first, unknowns, light, .. } = self;

        // the orbits are wanted when the signals were at the satellites, as far as that is known
        let mut next: Vec<(Epoch, usize)> = self.order.iter().map(|&i| (measurements[i].date().shifted(-light[i]), i)).collect();
        next.sort_by_key(|n| n.0);
        let ends = [next[0].0.shifted(-1.0), next[next.len() - 1].0.shifted(1.0)];
        let ends = if self.forward { ends } else { next.reverse(); [ends[1], ends[0]] };

        let count = first[measurements.len()];
        let notes = Notes { rows: Vec::new(), left_out: vec![false; count], estimates: vec![[f64::NAN; 6]; count] };
        let mut e = Evaluation { residuals: Vec::new(), columns: vec![Vec::new(); values.len()], point, more: notes };
        let mut lost = None;
        let followed = way.follow(&values, ends, &next, &mut |n, sight| {
            let i = next[n].1;
            let (m, first) = (&measurements[i], first[i]);
            let sight = match sight { Ok(s) => s, Err(e) => { lost.get_or_insert(e); return } };
            light[i] = m.date().since(sight.when);
            let numbers = m.numbers();
            let value: Vec<f64> = m.rows().map(|(p, j)| sight.values[p][j]).collect();
            let out = numbers.is_outlier(&value, iteration, None);
            for (row, (p, j)) in m.rows().enumerate() {
                e.more.left_out[first + p] = out;
                e.more.estimates[first + p][j] = value[row];
                e.more.rows.push((first + p, j));
                for column in &mut e.columns { column.push(0.0); }
                if out {
                    e.residuals.push(0.0);
                    continue;
                }
                let (weight, sigma, last) = (m.parts()[p].weight[j], numbers.sigma[row], e.residuals.len());
                e.residuals.push(0.0 - weight * (value[row] - numbers.observed[row]) / sigma);
                (sight.partials)(p, j, &mut |i, partial| e.columns[i][last] += weight * partial / sigma * unknowns[i].scale);
            }
        });
        if let Some(e) = lost { return Err(e); }
        followed?;
        self.used = e.more.rows.iter().filter(|r| !e.more.left_out[r.0]).count();
        Ok(e)
    }

    fn finish(&self, e: Evaluation, iterations: usize, before: Option<&Known>) -> Fit {
        let values = self.values(&e.point);
        let Notes { rows, left_out, estimates } = e.more;
        let mut residuals = vec![[f64::NAN; 6]; left_out.len()];
        for (&(i, j), r) in rows.iter().zip(&e.residuals) { residuals[i][j] = if left_out[i] { f64::NAN } else { 0.0 - r }; }
        let known = match before { Some(known) => known.and(&e.columns, &e.residuals), None => Known { columns: e.columns, residuals: e.residuals } };
        let sum = known.residuals.iter().fold(0.0, |sum, r| sum + r * r);
        let mut covariance = identity(values.len());
        let determined = solve(&mut normal(&known.columns), &mut covariance, SINGULAR);
        for (row, a) in covariance.iter_mut().zip(&self.unknowns) { for (c, b) in row.iter_mut().zip(&self.unknowns) { *c *= a.scale * b.scale; } }
        let (states, parameters) = self.way.split(values);
        Fit { states, parameters, iterations, estimates, residuals,
            rms: (sum / self.used as f64).sqrt(), left_out, covariance: if determined { Ok(covariance) } else { Err(singular()) }, known }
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
    use crate::estimation::{Model, Observation, Quantity};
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

    #[test]
    fn non_finite_change_does_not_mean_convergence() {
        let sample = |x| Sample { point: vec![x], residuals: vec![], columns: vec![], more: () };
        let threshold = Threshold::Unknowns(0.0);
        assert!(threshold.reached(&sample(0.0), &sample(0.0)));
        assert!(!threshold.reached(&sample(0.0), &sample(f64::NAN)));
        assert!(!threshold.reached(&sample(f64::INFINITY), &sample(f64::INFINITY)));
    }

    fn try_fit(measurements: usize, method: Method) -> Result<Fit, Error> {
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
            Observation { quantity: Quantity::FromStation(kind, observer), date, value: [a, b, 0.0, 0.0, 0.0, 0.0], sigma: [sigma; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let guess = std::array::from_fn(|i| TRUE[i] + [900.0, -500.0, 700.0, 0.5, -0.8, 0.3, 0.0][i]);
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, scale: 10.0, parameters: &[], others: &[] };
        fit(&[Sought::alone(&model, start, guess)], &observations.iter().map(Measurement::One).collect::<Vec<_>>(), method, Limits { threshold: Threshold::Unknowns(1e-6), iterations: 9, evaluations: 30 })
    }

    #[test]
    fn finds_the_orbit_that_was_observed() {
        for method in [Method::GaussNewton, Method::LevenbergMarquardt] {
            let fit = try_fit(20, method).unwrap();
            for i in 0..6 { assert!((fit.states[0][i] - TRUE[i]).abs() < [1e-2, 1e-5][i / 3], "{:?}", fit.states); }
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
        let plan = |from: f64, to: f64| Maneuvers { burns: vec![Burn::new(start.shifted(from), to - from, 100.0, 300.0, Vector3::new(1.0, 1.0, 0.0), Cost::Norm, Attitude::Fixed(Rotation::IDENTITY))], names: vec![], impulses: vec![], earth: &earth };
        let (planned, real) = (plan(1000.0, 1200.0), plan(1003.0, 1198.0));
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
        let observations: Vec<Observation> = (1..30).map(|i| {
            let date = start.shifted(150.0 * i as f64);
            let state = propagate(&Forces { mu: MU, maneuvers: Some(&real), ..Forces::default() }, Variables::Cartesian, start, &TRUE, date, &steps, &[], |_, _| {}).unwrap().y;
            Observation { quantity: Quantity::Position, date, value: std::array::from_fn(|i| state[i]), sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let parameters = [Limit::Start, Limit::Stop].map(|limit| Parameter::Timing(Burner::Burn(0), limit));
        let forces = Forces { mu: MU, maneuvers: Some(&planned), ..Forces::default() };
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-4, scale: 10.0, parameters: &parameters, others: &[] };
        let found = fit(&[Sought::alone(&model, start, TRUE)], &observations.iter().map(Measurement::One).collect::<Vec<_>>(), Method::GaussNewton, Limits { threshold: Threshold::Unknowns(1e-6), iterations: 20, evaluations: 30 }).unwrap();
        for (x, real) in found.parameters.iter().zip([3.0, -2.0]) { assert!((x - real).abs() < 1e-3, "{:?}", found.parameters); }
    }

    #[test]
    fn nothing_observed() { assert!(matches!(try_fit(0, Method::GaussNewton), Err(e) if e == no_measurements())); }

    #[test]
    fn threshold_unknowns_rejects_nan() {
        let sample = |point: Vec<f64>| Sample { point, residuals: vec![0.0], columns: vec![], more: () };
        assert!(!Threshold::Unknowns(1.0).reached(&sample(vec![1.0, 2.0]), &sample(vec![1.0, f64::NAN])));
        assert!(!Threshold::Unknowns(1.0).reached(&sample(vec![f64::NAN]), &sample(vec![0.0])));
        assert!(Threshold::Unknowns(1.0).reached(&sample(vec![1.0, 2.0]), &sample(vec![1.5, 2.5])));
    }
}
