//! Kalman filters over mean elements, as `SemiAnalyticalKalmanEstimator` and `SemiAnalyticalUnscentedKalmanEstimator`. The mean orbit is that of the first guess at all times; the filters look for its error.
use super::filter::{add, Filtered, Matrix};
use super::{Noise, Observation, Spread, Unfit};
use crate::covariance::Place;
use crate::dsst::{matrix, Elements, Forces, Kind, Mean, Orbit, State};
use crate::frames::Earth;
use crate::math::fast::powi;
use crate::math::matrix::{by_transposed, dot, identity, inverse, multiply, product, Matrix6};
use crate::measurements::Satellite;
use crate::orbits::{Anomaly, Elements as _, Equinoctial};
use crate::propagation::{Failure, Steps};
use crate::time::Epoch;

/// What is known before the measurements: how mean elements change, the elements (mean or osculating) and mass at some date, the covariance of the mean elements, and what each measurement adds to it.
/// The noise that grows is about elements with the mean longitude.
#[derive(Clone, Copy)]
pub struct MeanModel<'a> { pub earth: &'a Earth, pub forces: Forces<'a>, pub steps: Steps<7>, pub start: Epoch, pub kind: Kind, pub state: State, pub covariance: &'a [Vec<f64>], pub noise: Noise<'a>,
    /// Size of a small change of the position (m), which decides about the last digits of the result.
    pub scale: f64 }

/// After a measurement.
#[derive(Clone, Debug)]
pub struct MeanFiltered {
    /// Osculating.
    pub elements: Elements,
    /// Correction of the mean elements, and the covariance of its errors.
    pub correction: Vec<f64>, pub covariance: Matrix,
    pub values: Filtered,
}

/// The mean orbit at some date with its rates, and how much larger its osculating elements are.
struct Nominal { date: Epoch, elements: Elements, rates: Elements, terms: Elements, change: Option<Change> }

/// Derivatives of the mean elements with respect to those at the start, and of the short-period terms with respect to the mean elements.
struct Change { transition: Matrix6, terms: Matrix6 }

/// What the filters have in common.
struct MeanFilter<'a> { model: &'a MeanModel<'a>, scales: Elements,
    /// Correction of the elements and its covariance; the extended filter divides them by the scales.
    point: Vec<f64>, covariance: Matrix, count: usize,
    /// Date and semi-major axis of the mean orbit at the measurement before.
    last: (Epoch, f64),
    way: Way<'a> }

#[allow(clippy::large_enum_variant)] // each filter has one
enum Way<'a> { Unscented(&'a Spread),
    /// Holds the inverse of the transition from the start to the measurement before.
    Extended(Matrix6) }

impl MeanModel<'_> {
    /// Corrects by all measurements in the order of time, and gives the mean elements at the last one. Without `spread`, the filter is extended instead of unscented, and works with the attraction of bodies only. `output` gets each correction.
    pub fn filter(&self, observations: &[Observation], spread: Option<&Spread>, output: impl FnMut(usize, MeanFiltered)) -> Result<(Epoch, Elements), Unfit> {
        if spread.is_none() && (self.forces.sunlight.is_some() || self.forces.drag.is_some()) { return Err(Unfit::Propagation(Failure::NoDerivatives)); }
        let scales = self.scales();
        let (way, covariance) = match spread { Some(s) => (Way::Unscented(s), self.covariance.to_vec()), None => (Way::Extended(identity6()), scaled(self.covariance, &scales)) };
        let filter = MeanFilter { model: self, scales, point: vec![0.0; 6], covariance, count: 0, last: (self.start, f64::NAN), way };
        if spread.is_some() { filter.run::<7>(observations, output) } else { filter.run::<43>(observations, output) }
    }

    /// How much each element changes with the position and a velocity that fits.
    fn scales(&self) -> Elements {
        let (orbit, mu) = (Equinoctial::new(first_six(&self.state), Anomaly::Mean), self.forces.mu);
        let (p, v) = orbit.position_velocity(mu);
        let speed = mu * self.scale / (v.norm() * p.norm_sq());
        orbit.jacobian(Anomaly::True, mu, p, v).matrix().map(|row| row.iter().enumerate().fold(0.0, |sum, (i, x)| sum + x.abs() * if i < 3 { self.scale } else { speed }))
    }
}

fn first_six<const N: usize>(y: &[f64; N]) -> Elements { std::array::from_fn(|i| y[i]) }

/// Orekit keeps the semi-major axis and the components of the eccentricity within these limits.
fn limited(element: usize, x: f64) -> f64 {
    let (least, most) = [(0.0, f64::INFINITY), (-1.0, 1.0), (-1.0, 1.0)].get(element).copied().unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
    if x > most { most } else if x < least { least } else { x }
}

fn identity6() -> Matrix6 { std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 })) }

fn scaled(m: &[Vec<f64>], scales: &Elements) -> Matrix { m.iter().zip(scales).map(|(row, a)| row.iter().zip(scales).map(|(c, b)| c / (a * b)).collect()).collect() }

impl MeanFilter<'_> {
    /// With `N` numbers for the mean orbit, as for `Mean`.
    fn run<const N: usize>(mut self, observations: &[Observation], mut output: impl FnMut(usize, MeanFiltered)) -> Result<(Epoch, Elements), Unfit> {
        let model = self.model;
        let mut order: Vec<usize> = (0..observations.len()).collect();
        order.sort_by_key(|&i| observations[i].date);
        let (Some(&first), Some(&last)) = (order.first(), order.last()) else { return Err(Unfit::NoMeasurements) };
        let [first, last] = [first, last].map(|i| observations[i].date);

        let mut mean = Mean::<N>::new(model.forces, model.kind, model.start, &model.state).map_err(Unfit::Propagation)?;
        self.last.1 = mean.state()[0];
        mean.advance(first, &model.steps).map_err(Unfit::Propagation)?;
        let (mut order, mut failed, scales) = (order.into_iter().peekable(), None, self.scales);
        let (mut date, mut nominal, mut found) = (model.start, first_six(&model.state), first_six(&model.state));
        mean.walk(first.shifted(last.since(first).next_up()), &model.steps, |step| {
            let (end, short) = (step.end, step.terms());
            let mut changing = None;
            while let Some(i) = order.next_if(|&i| observations[i].date < end) {
                let (y, slope);
                (date, y, slope) = step.at(observations[i].date);
                (nominal, found) = (first_six(&y), first_six(&y));
                let state = std::array::from_fn(|i| y[i]);
                let change = matrix(&y).map(|transition| Change {
                    transition,
                    terms: if date < end { changing.get_or_insert_with(|| step.changing_terms()).partials(date, &state) } else { step.changing_terms_at_end().partials(date, &state) },
                });
                let now = Nominal { date, elements: nominal, rates: first_six(&slope), terms: short.differences(date, &Orbit::mean(&state)), change };
                match self.update(&observations[i], &now) { Ok(f) => output(i, f), Err(e) => { failed = Some(e); return false } }
            }
            // Orekit does so after each step, thus once more after a step without measurements at the end (F217 in docs/UPSTREAM-FINDINGS.md)
            for (i, x) in found.iter_mut().enumerate() {
                *x = limited(i, match self.way { Way::Unscented(_) => *x + self.point[i], Way::Extended(_) => nominal[i] + scales[i] * ((*x - nominal[i]) / scales[i] + self.point[i]) });
            }
            true
        }).map_err(Unfit::Propagation)?;
        // Orekit scales the difference and back
        failed.map_or(Ok((date, std::array::from_fn(|i| limited(i, nominal[i] + scales[i] * ((found[i] - nominal[i]) / scales[i]))))), Err)
    }

    fn update(&mut self, o: &Observation, nominal: &Nominal) -> Result<MeanFiltered, Unfit> {
        let filtered = match (&self.way, &nominal.change) {
            (&Way::Unscented(spread), _) => self.unscented(o, nominal, spread)?,
            (&Way::Extended(back), Some(change)) => {
                self.way = Way::Extended(inverse(&change.transition, 0.0).ok_or(Unfit::Singular)?);
                self.extended(o, nominal, change, &back)?
            }
            _ => return Err(Unfit::Propagation(Failure::NoDerivatives)),
        };
        (self.last, self.count) = ((nominal.date, nominal.elements[0]), self.count + 1);
        Ok(filtered)
    }

    /// `back` leads from the measurement before to the start.
    fn extended(&mut self, o: &Observation, nominal: &Nominal, change: &Change, back: &Matrix6) -> Result<MeanFiltered, Unfit> {
        let (MeanModel { earth, forces: Forces { mu, .. }, .. }, scales, width) = (*self.model, self.scales, o.quantity.width());
        let transition: Matrix = multiply(&change.transition, back).iter().zip(scales).map(|(row, a)| row.iter().zip(scales).map(|(x, b)| x * b / a).collect()).collect();
        let point: Vec<f64> = transition.iter().map(|row| dot(row, &self.point)).collect();
        let osculating = |point: &[f64]| {
            let correction: Elements = std::array::from_fn(|i| point[i] * scales[i]);
            self.ellipse(std::array::from_fn(|i| nominal.elements[i] + correction[i] + nominal.terms[i] + dot(&change.terms[i], &correction)))
        };
        let measured = |orbit: Equinoctial| o.quantity.estimate(earth, &Satellite::on(orbit, o.date, mu, o.clock), o.date, o.corrections, 0).ok_or(Unfit::Measurement(self.count));
        let orbit = osculating(&point)?;
        let estimate = measured(orbit)?;
        // Orekit takes the derivatives where the satellite was when it sent or returned the signal (F218 in docs/UPSTREAM-FINDINGS.md)
        let there = estimate.steps.iter().fold(orbit, |o, &dt| o.shifted(mu, dt));
        let (p, v) = there.position_velocity(mu);
        let by_elements = inverse(&there.jacobian(Anomaly::Mean, mu, p, v).matrix(), 0.0).ok_or(Unfit::Singular)?;
        let rows = |m: &Matrix6| m.iter().map(|r| r.to_vec()).collect::<Matrix>();
        let whole: Matrix6 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 } + change.terms[i][j]));
        let mut sight = product(&product(&rows(&estimate.slopes)[..width], &rows(&by_elements)), &rows(&whole));
        for (row, sigma) in sight.iter_mut().zip(o.sigma) { for (x, scale) in row.iter_mut().zip(scales) { *x = *x / sigma * scale; } }

        let mut covariance = product(&transition, &by_transposed(&self.covariance, &transition, dot));
        add(&mut covariance, &scaled(&self.noise(nominal), &scales));
        let correction = o.correct(&estimate.value, &sight, &mut covariance, self.count + 1)?;
        let left_out = correction.is_none();
        let point: Vec<f64> = correction.map_or(point.clone(), |c| point.iter().zip(c).map(|(x, c)| x + c).collect());
        let orbit = osculating(&point)?;
        let corrected = measured(orbit)?.value;
        let values = Filtered { predicted: o.biased(estimate.value, &[]), corrected: o.biased(corrected, &[]), left_out };
        (self.point, self.covariance) = (point, covariance);
        let correction = self.point.iter().zip(scales).map(|(x, s)| x * s).collect();
        let covariance = self.covariance.iter().zip(scales).map(|(row, a)| row.iter().zip(scales).map(|(c, b)| c * a * b).collect()).collect();
        Ok(MeanFiltered { elements: orbit.elements(), correction, covariance, values })
    }

    fn unscented(&mut self, o: &Observation, nominal: &Nominal, spread: &Spread) -> Result<MeanFiltered, Unfit> {
        let width = o.quantity.width();
        let points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        // Orekit lets only the longitude follow the semi-major axis
        let mut transition = identity(6);
        transition[5][0] = -1.5 * o.date.since(self.last.0) * (self.model.forces.mu / powi(self.last.1, 5)).sqrt();
        let points = points.iter().map(|p| transition.iter().map(|row| dot(row, p)).collect()).collect();
        let mut mean = spread.mean(&points);
        let mut covariance = spread.covariance((&points, &mean), (&points, &mean));
        add(&mut covariance, &self.noise(nominal));

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let measured = |orbit: Equinoctial| o.value(self.model.earth, &[], |clock| Satellite::on(orbit, o.date, self.model.forces.mu, clock)).ok_or(Unfit::Measurement(self.count));
        let estimates = points.iter().map(|p| Ok(measured(self.orbit(nominal, p)?)?[..width].to_vec())).collect::<Result<Matrix, Unfit>>()?;
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        for (j, row) in difference.iter_mut().enumerate() { row[j] += o.sigma[j] * o.sigma[j]; }
        let predicted = std::array::from_fn(|j| expected.get(j).copied().unwrap_or(f64::NAN));
        measured(self.orbit(nominal, &mean)?)?;

        // Orekit ignores an `OutlierFilter`, and for a `DynamicOutlierFilter` multiplies by the standard deviation of the measurement once more
        let deviations: Vec<f64> = (0..width).map(|j| difference[j][j].sqrt()).collect();
        let left_out = o.is_outlier(&predicted, self.count + 1, Some(&deviations));
        if !left_out {
            let innovation: Vec<f64> = (0..width).map(|j| o.value[j] - predicted[j]).collect();
            spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
        }
        let orbit = self.orbit(nominal, &mean)?;
        let corrected = measured(orbit)?;
        (self.point, self.covariance) = (mean, covariance);
        Ok(MeanFiltered { elements: orbit.elements(), correction: self.point.clone(), covariance: self.covariance.clone(), values: Filtered { predicted, corrected, left_out } })
    }

    /// The osculating orbit for a correction of the mean one.
    fn orbit(&self, nominal: &Nominal, correction: &[f64]) -> Result<Equinoctial, Unfit> {
        self.ellipse(std::array::from_fn(|i| nominal.elements[i] + correction[i] + nominal.terms[i]))
    }

    fn ellipse(&self, elements: Elements) -> Result<Equinoctial, Unfit> {
        if elements[1] * elements[1] + elements[2] * elements[2] >= 1.0 { return Err(Unfit::Measurement(self.count)); }
        Ok(Equinoctial::new(elements, Anomaly::Mean))
    }

    /// What has come to the covariance since the measurement before.
    fn noise(&self, nominal: &Nominal) -> Matrix {
        let (orbit, mu) = (Equinoctial::new(nominal.elements, Anomaly::Mean), self.model.forces.mu);
        let (position, velocity) = orbit.position_velocity(mu);
        let place = Place { position, velocity, acceleration: orbit.acceleration(mu, &nominal.rates) };
        self.model.noise.after(nominal.date.since(self.last.0), &place, mu, Some(&orbit.jacobian(Anomaly::Mean, mu, position, velocity).matrix()))
    }
}
