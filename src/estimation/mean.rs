//! Kalman filters over mean elements, as `SemiAnalyticalUnscentedKalmanEstimator`. The mean orbit is that of the first guess at all times; the filters look for its error.
use super::filter::{add, Filtered, Matrix};
use super::{Noise, Observation, Spread, Unfit};
use crate::covariance::Place;
use crate::dsst::{Elements, Forces, Kind, Mean, Orbit, State};
use crate::frames::Earth;
use crate::math::fast::powi;
use crate::math::matrix::{dot, identity};
use crate::measurements::Satellite;
use crate::orbits::{Anomaly, Elements as _, Equinoctial};
use crate::propagation::Steps;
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
struct Nominal { date: Epoch, elements: Elements, rates: Elements, terms: Elements }

/// A filter on its way.
pub struct MeanFilter<'a> { model: &'a MeanModel<'a>, spread: &'a Spread, point: Vec<f64>, covariance: Matrix, count: usize,
    /// Date and semi-major axis of the mean orbit at the measurement before.
    last: (Epoch, f64) }

impl MeanModel<'_> {
    /// Corrects by all measurements in the order of time, and gives the mean elements at the last one. `output` gets each correction.
    pub fn filter(&self, observations: &[Observation], spread: &Spread, mut output: impl FnMut(usize, MeanFiltered)) -> Result<(Epoch, Elements), Unfit> {
        let mut order: Vec<usize> = (0..observations.len()).collect();
        order.sort_by_key(|&i| observations[i].date);
        let (Some(&first), Some(&last)) = (order.first(), order.last()) else { return Err(Unfit::NoMeasurements) };
        let [first, last] = [first, last].map(|i| observations[i].date);

        let mut mean = Mean::new(self.forces, self.kind, self.start, &self.state).map_err(Unfit::Propagation)?;
        let mut filter = MeanFilter { model: self, spread, point: vec![0.0; 6], covariance: self.covariance.to_vec(), count: 0, last: (self.start, mean.state()[0]) };
        mean.advance(first, &self.steps).map_err(Unfit::Propagation)?;
        let (mut order, mut failed, scales) = (order.into_iter().peekable(), None, self.scales());
        let (mut date, mut nominal, mut found) = (self.start, first_six(&self.state), first_six(&self.state));
        mean.walk(first.shifted(last.since(first).next_up()), &self.steps, |end, short, at| {
            while let Some(i) = order.next_if(|&i| observations[i].date < end) {
                let (y, slope);
                (date, y, slope) = at(observations[i].date);
                (nominal, found) = (first_six(&y), first_six(&y));
                let now = Nominal { date, elements: nominal, rates: first_six(&slope), terms: short.differences(date, &Orbit::mean(&y)) };
                match filter.update(&observations[i], &now) { Ok(f) => output(i, f), Err(e) => { failed = Some(e); return false } }
            }
            // Orekit does so after each step, thus once more after a step without measurements at the end (NEW-5 in docs/UPSTREAM-FINDINGS.md)
            for (x, correction) in found.iter_mut().zip(&filter.point) { *x += correction; }
            true
        }).map_err(Unfit::Propagation)?;
        // Orekit scales the difference and back
        failed.map_or(Ok((date, std::array::from_fn(|i| nominal[i] + scales[i] * ((found[i] - nominal[i]) / scales[i])))), Err)
    }

    /// How much each element changes with the position and a velocity that fits.
    fn scales(&self) -> Elements {
        let (orbit, mu) = (Equinoctial::new(first_six(&self.state), Anomaly::Mean), self.forces.mu);
        let (p, v) = orbit.position_velocity(mu);
        let speed = mu * self.scale / (v.norm() * p.norm_sq());
        orbit.jacobian(Anomaly::True, mu, p, v).matrix().map(|row| row.iter().enumerate().fold(0.0, |sum, (i, x)| sum + x.abs() * if i < 3 { self.scale } else { speed }))
    }
}

fn first_six(y: &State) -> Elements { std::array::from_fn(|i| y[i]) }

impl MeanFilter<'_> {
    fn update(&mut self, o: &Observation, nominal: &Nominal) -> Result<MeanFiltered, Unfit> {
        let (spread, width) = (self.spread, o.quantity.width());
        let points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        // Orekit lets only the longitude follow the semi-major axis
        let mut transition = identity(6);
        transition[5][0] = -1.5 * o.date.since(self.last.0) * (self.model.forces.mu / powi(self.last.1, 5)).sqrt();
        let points = points.iter().map(|p| transition.iter().map(|row| dot(row, p)).collect()).collect();
        let mut mean = spread.mean(&points);
        let mut covariance = spread.covariance((&points, &mean), (&points, &mean));
        add(&mut covariance, &self.noise(nominal));

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let measured = |point: &[f64]| o.value(self.model.earth, &[], |clock| Satellite::on(self.orbit(nominal, point), o.date, self.model.forces.mu, clock));
        let estimates = points.iter().map(|p| Some(measured(p)?[..width].to_vec())).collect::<Option<Matrix>>().ok_or(Unfit::Measurement(self.count))?;
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        for (j, row) in difference.iter_mut().enumerate() { row[j] += o.sigma[j] * o.sigma[j]; }
        let predicted = std::array::from_fn(|j| expected.get(j).copied().unwrap_or(f64::NAN));
        measured(&mean).ok_or(Unfit::Measurement(self.count))?;

        // Orekit ignores an `OutlierFilter`, and for a `DynamicOutlierFilter` multiplies by the standard deviation of the measurement once more
        let deviations: Vec<f64> = (0..width).map(|j| difference[j][j].sqrt()).collect();
        let left_out = o.is_outlier(&predicted, self.count + 1, Some(&deviations));
        if !left_out {
            let innovation: Vec<f64> = (0..width).map(|j| o.value[j] - predicted[j]).collect();
            spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
        }
        let elements = self.orbit(nominal, &mean).elements();
        let corrected = o.value(self.model.earth, &[], |clock| Satellite::on(self.orbit(nominal, &mean), o.date, self.model.forces.mu, clock)).ok_or(Unfit::Measurement(self.count))?;
        (self.point, self.covariance, self.last, self.count) = (mean, covariance, (nominal.date, nominal.elements[0]), self.count + 1);
        Ok(MeanFiltered { elements, correction: self.point.clone(), covariance: self.covariance.clone(), values: Filtered { predicted, corrected, left_out } })
    }

    /// The osculating orbit for a correction of the mean one.
    fn orbit(&self, nominal: &Nominal, correction: &[f64]) -> Equinoctial {
        Equinoctial::new(std::array::from_fn(|i| nominal.elements[i] + correction[i] + nominal.terms[i]), Anomaly::Mean)
    }

    /// What has come to the covariance since the measurement before.
    fn noise(&self, nominal: &Nominal) -> Matrix {
        let (orbit, mu) = (Equinoctial::new(nominal.elements, Anomaly::Mean), self.model.forces.mu);
        let (position, velocity) = orbit.position_velocity(mu);
        let place = Place { position, velocity, acceleration: orbit.acceleration(mu, &nominal.rates) };
        self.model.noise.after(nominal.date.since(self.last.0), &place, mu, Some(&orbit.jacobian(Anomaly::Mean, mu, position, velocity).matrix()))
    }
}
