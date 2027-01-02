//! Extended Kalman filter, as `KalmanEstimator`.
use super::noise::is_square;
use super::smoother::{unscaled, Predicted, Step};
use super::several::{about, At, Numbers, Picture, Places};
use super::timings::Timings;
use super::{rounded, Guess, Measurement, Noise, Observation, Sought, Unfit};
use crate::covariance::Place;
use crate::math::matrix::{by_transposed, dot, dot_in_blocks, dot_in_pieces, identity, product, solve_any, transposed};
use crate::math::Vector3;
use crate::propagation::{reach, State};
use crate::time::Epoch;

pub(super) type Matrix = Vec<Vec<f64>>;

/// The orbits after the last measurement, and how well they are known.
pub struct Filter<'a> {
    pub(super) places: Places<'a>, errors: &'a [Errors<'a>], others: Option<Errors<'a>>,
    /// Where each satellite is, with its mass.
    pub(super) dates: Vec<Epoch>, pub(super) states: Vec<State>,
    /// The same as Orekit tells it, rounded once more.
    shown: Vec<State>,
    /// Coefficients, thrusts and numbers of the observations.
    pub(super) parameters: Vec<f64>,
    /// First guesses and scales; those of the orbits follow them.
    pub(super) unknowns: Vec<Guess>,
    /// Scaled unknowns and the covariance of their errors.
    pub(super) point: Vec<f64>, pub(super) covariance: Matrix,
    pub(super) count: usize,
    /// Hipparchus has two kinds of matrices, which sum up products differently: this is whether the covariance is a `BlockRealMatrix`.
    pub(super) in_blocks: bool,
    pub(super) steps: Option<Vec<Step>>,
    timings: Timings,
    /// Those of the last measurement, scaled, with its standard deviations.
    pub(super) last: Option<(Matrices, Vec<f64>)>,
}

/// How the last measurement has corrected a filter, where all is as it is without scales.
#[derive(Clone, Debug)]
pub struct Matrices {
    /// How the unknowns have changed with those before, and the measurement with them. An unscented filter has neither.
    pub transition: Option<Vec<Vec<f64>>>, pub sight: Option<Vec<Vec<f64>>>,
    /// The covariance of the difference between the measurement and its prediction, and how much each unknown moves with that difference.
    pub difference: Vec<Vec<f64>>, pub gain: Vec<Vec<f64>>,
}

impl Matrices {
    pub(super) fn unscaled(&self, scales: &[f64], sigma: &[f64]) -> Self {
        let each = |m: &Matrix, x: &[f64], y: &[f64], f: fn(f64, f64, f64) -> f64| m.iter().zip(x).map(|(row, x)| row.iter().zip(y).map(|(m, y)| f(*m, *x, *y)).collect()).collect();
        let by = |m, x, y| each(m, x, y, |m, x, y| m * x / y);
        Self { transition: self.transition.as_ref().map(|m| by(m, scales, scales)), sight: self.sight.as_ref().map(|m| by(m, sigma, scales)),
            difference: each(&self.difference, sigma, sigma, |m, x, y| m * x * y), gain: by(&self.gain, scales, sigma) }
    }
}

/// The covariance of a first guess, and what each measurement adds to it at its date. The rows are the coordinates of a satellite that are looked for, the parameters of its forces and the numbers of the observations.
#[derive(Clone, Copy)]
pub struct Errors<'a> { pub covariance: &'a [Vec<f64>], pub noise: Noise<'a> }

/// What a filter makes of a measurement.
#[derive(Clone, Copy, Debug)]
pub struct Filtered {
    /// What the measurement should have been, by the orbit before and after the correction. The latter is not a number if it cannot be measured any more, where Orekit ends with an exception.
    pub predicted: [f64; 6], pub corrected: [f64; 6],
    /// Whether it was left out as an outlier.
    pub left_out: bool,
}

impl<'a> Filter<'a> {
    /// Starts from orbits in GCRF. There are errors for each satellite; `others` has those of the numbers of the observations if the first ones are not about them. With matrices of another size than
    /// there are unknowns, each measurement gives [`Unfit::Stuck`].
    pub fn new(sought: &'a [Sought<'a>], errors: &'a [Errors<'a>], others: Option<Errors<'a>>) -> Self {
        let (places, unknowns) = Places::new(sought);
        let covariance = scaled(&places.together(|k| errors[k].covariance.to_vec(), others.map(|o| o.covariance)), &unknowns);
        let mut timings = Timings::new(sought, false);
        // satellites with a parameter in common start from the first guess of the first of them, which moves the burns of the others
        let start: Vec<f64> = unknowns.iter().map(|u| u.at(u.start)).collect();
        for (k, s) in sought.iter().enumerate() { timings.set(k, s.model.parameters, &places.coefficients(k, &start)); }
        Self { errors, others, dates: sought.iter().map(|s| s.start).collect(), states: sought.iter().map(|s| s.state).collect(), shown: sought.iter().map(|s| s.state).collect(), parameters: start[places.orbits..].to_vec(),
            point: unknowns.iter().map(|u| u.start).collect(), places, unknowns, covariance, count: 0, in_blocks: false, steps: None,
            timings, last: None }
    }

    /// When each satellite is where it is: after a measurement, at the date of that.
    pub fn dates(&self) -> &[Epoch] { &self.dates }
    /// Position, velocity and mass of each satellite.
    pub fn states(&self) -> &[State] { &self.shown }
    /// Parameters of the forces in the order in which they first appear, and numbers of the observations, as far as they are looked for.
    pub fn parameters(&self) -> &[f64] { &self.parameters }
    /// Covariance of the coordinates and parameters. As in Orekit, those of the forces are in the order of their names here.
    pub fn covariance(&self) -> Matrix { unscaled(&self.covariance, &self.unknowns) }

    /// What the last measurement did. `None` before the first one and after an outlier.
    pub fn matrices(&self) -> Option<Matrices> {
        let scales: Vec<f64> = self.unknowns.iter().map(|u| u.scale).collect();
        self.last.as_ref().map(|(m, sigma)| m.unscaled(&scales, sigma))
    }

    /// Whether this can be measured, and the errors have a row and a column for each unknown.
    pub(super) fn check(&self, m: &Measurement) -> Result<(), Unfit> {
        self.places.have(&[*m])?;
        let fits = |errors: &Errors, n: usize| is_square(errors.covariance, n) && errors.noise.size() == Some(n);
        let others = self.places.count - self.places.known;
        let each = self.errors.iter().zip(self.places.sought).all(|(errors, s)| s.own() == 0 || fits(errors, s.own() + if self.others.is_some() { 0 } else { others }));
        if each && self.others.is_none_or(|o| fits(&o, others)) { Ok(()) } else { Err(Unfit::Stuck) }
    }

    /// Adds to the covariance of a prediction what has come since the last measurement. `at` tells where each satellite is.
    pub(super) fn add_noise<'b>(&self, covariance: &mut Matrix, at: impl Fn(usize) -> At<'b>) {
        let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
        let after = |noise: &Noise, k: usize| {
            let (date, state, slope, mu) = at(k);
            let place = Place { position: part(state, 0), velocity: part(state, 3), acceleration: part(slope, 3) };
            noise.after(date.since(self.dates[k]), &place, mu, None)
        };
        let others = self.others.map(|o| after(&o.noise, self.dates.len() - 1));
        add(covariance, &scaled(&self.places.together(|k| after(&self.errors[k].noise, k), others.as_deref()), &self.unknowns));
    }

    /// Orekit makes propagators a second time after each measurement, to return them, which rounds what is looked for again: the forces have these values from then on, while the orbit
    /// from which the next propagation starts was made before.
    pub(super) fn make_again(&mut self) {
        let (places, unknowns) = (&self.places, &self.unknowns);
        let again = |value: f64, i: usize| unknowns[i].at((value - unknowns[i].value) / unknowns[i].scale);
        self.shown.clone_from(&self.states);
        for (k, state) in self.shown.iter_mut().enumerate() { for (c, i) in places.coordinates(k) { state[c] = again(state[c], i); } }
        for i in places.orbits..places.known { self.parameters[i - places.orbits] = again(self.parameters[i - places.orbits], i); }
        let values: Vec<f64> = std::iter::repeat_n(0.0, places.orbits).chain(self.parameters.iter().copied()).collect();
        for (k, s) in places.sought.iter().enumerate() { self.timings.set(k, s.model.parameters, &places.coefficients(k, &values)); }
    }

    /// Goes on to the date of a measurement and corrects the orbits and the parameters by it. Gives the result for each part. After an error, the filter is as before.
    pub fn update(&mut self, m: &Measurement) -> Result<Vec<Filtered>, Unfit> {
        self.check(m)?;
        let (places, unknowns) = (&self.places, &self.unknowns);
        let others = &self.parameters[places.known - places.orbits..];
        // how the errors of the unknowns grow
        let mut transition = identity(places.count);
        let mut pictures = Vec::with_capacity(places.sought.len());
        for (k, s) in places.sought.iter().enumerate() {
            let coefficients: Vec<f64> = places.parameters(k).iter().map(|p| self.parameters[p.value - places.orbits]).collect();
            let changed = s.model.changed(&coefficients, k, &self.timings);
            let mut picture = None;
            reach(&changed.forces(), s.model.parameters, self.dates[k], &self.states[k], m.date(), &s.model.steps(&self.states[k], changed.forces().mu), |date, at| picture = Some(Picture::new(date, &at, coefficients.len())))
                .map_err(Unfit::Propagation)?;
            let picture = picture.ok_or(Unfit::Stuck)?;
            let width = places.coordinates(k).count();
            for (r, row) in places.coordinates(k) {
                // Orekit takes only as many coordinates into account as are looked for, counted from the first one (F89 in docs/UPSTREAM-FINDINGS.md)
                for (c, column) in places.coordinates(k).filter(|p| p.0 < width) { transition[row][column] = picture.matrix[r][c]; }
                for (p, by) in places.parameters(k).iter().zip(&picture.columns) { transition[row][p.column] = by[0][r]; }
            }
            pictures.push(picture);
        }
        for (row, a) in transition.iter_mut().zip(unknowns) { for (x, b) in row.iter_mut().zip(unknowns) { *x = *x * b.scale / a.scale; } }

        // what the measurement tells about them
        let at = |k: usize| { let p: &Picture = &pictures[k]; (p.date, &p.state, &p.slope, places.attraction(k, &self.parameters)) };
        let estimates = places.estimates(m, others, at).ok_or(Unfit::Measurement(self.count))?;
        let (numbers, satellites) = (m.numbers(), m.satellites());
        let sight: Matrix = m.rows().zip(&numbers.sigma).map(|((p, j), sigma)| {
            let (o, estimate, mut row) = (&m.parts()[p], &estimates[p], vec![0.0; places.count]);
            for &k in &satellites {
                let e = about(o, estimate, k);
                if let Some(e) = e { for (c, i) in places.coordinates(k) { row[i] = e.slopes[j][c] / sigma * unknowns[i].scale; } }
                // Orekit replaces what another satellite with the same parameter has told, instead of adding to it (F313 in docs/UPSTREAM-FINDINGS.md)
                for (p, by) in places.parameters(k).iter().zip(&pictures[k].columns) { row[p.column] = e.map_or(0.0, |e| e.along(j, by[0], by[1])) / sigma * unknowns[p.value].scale; }
            }
            for i in places.known..places.count { row[i] = estimate.0.by_number(o, j, i - places.known) / sigma * unknowns[i].scale; }
            row
        }).collect();
        let predicted: Vec<f64> = m.rows().map(|(p, j)| estimates[p].0.value[j]).collect();

        // covariances of the prediction and of its difference from the measurement
        let cross = by_transposed(&self.covariance, &transition, if self.in_blocks { dot_in_pieces } else { dot });
        let mut covariance = product(&transition, &cross);
        self.add_noise(&mut covariance, at);
        let mut before = None;
        if self.steps.is_some() {
            let point: Vec<f64> = self.point.iter().enumerate().map(|(i, x)| if i < places.orbits { 0.0 } else { *x }).collect();
            before = Some(Predicted::new(&point, &covariance, transposed(&cross))?);
        }
        let change = numbers.correct(&predicted, &sight, &mut covariance, self.count + 1)?;
        let left_out = change.is_none();
        let (change, difference, gain) = change.unwrap_or_else(|| (vec![0.0; places.count], Vec::new(), Vec::new()));
        self.last = (!left_out).then_some((Matrices { transition: Some(transition), sight: Some(sight), difference, gain }, numbers.sigma));

        for (k, picture) in pictures.iter().enumerate() { for (c, i) in places.coordinates(k) {
            self.unknowns[i].value = picture.state[c];
            self.point[i] = 0.0;
        } }
        let mut values = Vec::with_capacity(self.point.len());
        for (i, ((x, u), c)) in self.point.iter_mut().zip(&self.unknowns).zip(change).enumerate() {
            let moved = *x + c;
            *x = rounded(moved, u);
            // Orekit rounds once more when it makes a propagator
            values.push(u.at(if i < places.known { *x } else { moved }));
        }
        for (k, picture) in pictures.iter().enumerate() { (self.dates[k], self.states[k]) = (picture.date, places.state(k, &values, picture.state)); }
        for (k, s) in places.sought.iter().enumerate() { self.timings.set(k, s.model.parameters, &places.coefficients(k, &values)); }
        self.parameters = values.split_off(places.orbits);
        self.covariance = covariance;
        self.count += 1;
        self.in_blocks = !left_out;
        self.record(before, left_out);
        let places = &self.places;
        let corrected = places.estimates(m, &self.parameters[places.known - places.orbits..], |k| (self.dates[k], &self.states[k], &[0.0; 7], places.attraction(k, &self.parameters)));
        let corrected = corrected.map(|c| c.iter().map(|e| e.0.value).collect::<Vec<_>>());
        self.make_again();
        Ok(estimates.iter().enumerate().map(|(p, e)| Filtered { predicted: e.0.value, corrected: corrected.as_ref().map_or([f64::NAN; 6], |c| c[p]), left_out }).collect())
    }
}

impl Observation<'_> {
    /// See [`Numbers::correct`].
    pub(super) fn correct(&self, predicted: &[f64; 6], sight: &Matrix, covariance: &mut Matrix, count: usize) -> Result<Option<Correction>, Unfit> { Measurement::One(self).numbers().correct(predicted, sight, covariance, count) }
}

/// How much the scaled unknowns change, the covariance of the difference between measurement and prediction, and the gain.
pub(super) type Correction = (Vec<f64>, Matrix, Matrix);

impl Numbers {
    /// How much the scaled unknowns change by measurement number `count`, given how it depends on them, `sight`, and the covariance of the prediction, which becomes that after the correction.
    /// `None` if it is an outlier.
    pub(super) fn correct(&self, predicted: &[f64], sight: &Matrix, covariance: &mut Matrix, count: usize) -> Result<Option<Correction>, Unfit> {
        let mut difference = product(sight, &by_transposed(covariance, sight, dot));
        add(&mut difference, &self.noise);
        let expected: Vec<f64> = difference.iter().enumerate().map(|(j, row)| row[j].sqrt()).collect();
        if self.is_outlier(predicted, count, None) || self.is_outlier(predicted, count, Some(&expected)) { return Ok(None); }

        let mut gain = product(sight, covariance);
        if !solve_any(&mut transposed(&difference), &mut gain, SINGULAR) { return Err(Unfit::Singular); }
        let gain = transposed(&gain);
        let innovation: Vec<f64> = self.observed.iter().zip(predicted).zip(&self.sigma).map(|((o, p), s)| (o - p) / s).collect();
        let mut rest = by_transposed(&gain, &transposed(sight), dot_in_pieces);
        for (i, row) in rest.iter_mut().enumerate() {
            for x in &mut *row { *x = -*x; }
            row[i] += 1.0;
        }
        *covariance = by_transposed(&by_transposed(&rest, &transposed(covariance), dot_in_pieces), &rest, dot_in_blocks);
        add(covariance, &by_transposed(&by_transposed(&gain, &transposed(&self.noise), dot_in_pieces), &gain, dot_in_blocks));
        Ok(Some((gain.iter().map(|row| dot_in_blocks(row, &innovation)).collect(), difference, gain)))
    }
}

fn scaled(m: &[Vec<f64>], unknowns: &[Guess]) -> Matrix {
    m.iter().zip(unknowns).map(|(row, a)| row.iter().zip(unknowns).map(|(c, b)| c / (a.scale * b.scale)).collect()).collect()
}

pub(super) fn add(a: &mut Matrix, b: &Matrix) { for (a, b) in a.iter_mut().zip(b) { for (a, b) in a.iter_mut().zip(b) { *a += b; } } }

/// The difference between prediction and measurement tells nothing below this.
pub(super) const SINGULAR: f64 = 1e-15;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::{Model, Quantity, Spread};
    use crate::frames::{Earth, Eop};
    use crate::measurements::Clock;
    use crate::propagation::{propagate, Forces, Steps, Variables};
    use crate::time::Utc;

    #[test]
    fn positions_correct_the_orbit() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, forces, start) = (Earth { utc, eop: Eop::EMPTY }, Forces { mu: 3.986004415e14, ..Forces::default() }, Epoch::J2000);
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-3, scale: 10.0, parameters: &[], others: &[] };
        let truth = [7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3, 500.0];
        let guess = std::array::from_fn(|i| truth[i] + [90.0, -50.0, 70.0, 0.05, -0.08, 0.03, 0.0][i]);
        let diagonal = |p: f64, v: f64| (0..6).map(|i| (0..6).map(|j| if i != j { 0.0 } else if i < 3 { p * p } else { v * v }).collect()).collect::<Vec<Vec<f64>>>();
        let noise = diagonal(1e-3, 1e-6);
        for spread in [None, Some(Spread::julier(6, 0.0))] {
            let (sought, first) = ([Sought::alone(&model, start, guess)], diagonal(100.0, 0.1));
            let errors = [Errors { covariance: &first, noise: Noise::Constant(&noise) }];
            let mut filter = Filter::new(&sought, &errors, None);
            filter.remember();
            let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
            for i in 1..20 {
                let date = start.shifted(300.0 * i as f64);
                let state = propagate(&forces, Variables::Cartesian, start, &truth, date, &steps, &[], |_, _| {}).unwrap().y;
                let observation = Observation { quantity: Quantity::Position, date, value: std::array::from_fn(|i| state[i]), sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None };
                let m = Measurement::One(&observation);
                if let Some(s) = &spread { filter.update_unscented(&m, s) } else { filter.update(&m) }.unwrap();
                assert_eq!(filter.dates(), [date]);
                if i > 10 { for j in 0..6 { assert!((filter.states()[0][j] - state[j]).abs() < [0.5, 5e-4][j / 3], "{i} {j}"); } }
            }
            let covariance = filter.covariance();
            assert!((0..6).all(|i| covariance[i][i] > 0.0 && covariance[i][i] < [1.0, 1e-5][i / 3]));
            // the first guess was up to 90 m off
            let first = &filter.smoothed()[0];
            assert!(first.date == start && (0..6).all(|i| (first.values[i] - truth[i]).abs() < [0.5, 5e-4][i / 3]));
            // matrices of another size are refused, whichever it is
            let (good, small, large) = (diagonal(100.0, 0.1), vec![vec![1.0; 5]; 5], vec![vec![1.0; 7]; 7]);
            let observation = Observation { quantity: Quantity::Position, date: start, value: truth[..6].try_into().unwrap(), sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None };
            for (covariance, noise, right) in [(&good, &good, true), (&small, &good, false), (&large, &good, false), (&good, &small, false), (&good, &large, false)] {
                let errors = [Errors { covariance, noise: Noise::Constant(noise) }];
                let mut filter = Filter::new(&sought, &errors, None);
                let m = Measurement::One(&observation);
                let done = if let Some(s) = &spread { filter.update_unscented(&m, s) } else { filter.update(&m) };
                assert!(if right { done.is_ok() } else { matches!(done, Err(Unfit::Stuck)) });
            }
        }
    }
}
