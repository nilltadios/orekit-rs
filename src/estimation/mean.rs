//! Kalman filters over mean elements, as `SemiAnalyticalKalmanEstimator` and `SemiAnalyticalUnscentedKalmanEstimator`. The mean orbit is that of the first guess at all times; the filters look for its error.
use super::filter::{add, Filtered, Matrices, Matrix};
use super::noise::padded;
use super::{Guess, Noise, Observation, Spread, Unfit};
use crate::covariance::Place;
use crate::dsst::{changes, Elements, Forces, Kind, Mean, Named, Orbit, Partials, State, FIXED};
use crate::frames::Earth;
use crate::math::fast::powi;
use crate::math::matrix::{by_transposed, dot, identity, inverse, multiply, product, Matrix6};
use crate::measurements::Satellite;
use crate::orbits::{Anomaly, Elements as _, Equinoctial};
use crate::propagation::{Failure, Parameter, Steps};
use crate::time::Epoch;

/// What is known before the measurements: how mean elements change, the elements (mean or osculating) and mass at some date, the covariance of the mean elements, the parameters and then the numbers of the observations, and what each measurement adds to it.
/// The noise that grows is about elements with the mean longitude.
#[derive(Clone, Copy)]
pub struct MeanModel<'a> { pub earth: &'a Earth, pub forces: Forces<'a>, pub steps: Steps<7>, pub start: Epoch, pub kind: Kind, pub state: State, pub covariance: &'a [Vec<f64>], pub noise: Noise<'a>,
    /// Size of a small change of the position (m), which decides about the last digits of the result.
    pub scale: f64,
    /// Find these parameters of the forces too, starting from their values. Orekit takes them in the order of their names. As there, each step of the propagation, many hours
    /// long, adds the correction once more, so that they are right only if the measurements fit in one step (F283 in docs/UPSTREAM-FINDINGS.md), and parameters that change the short-period
    /// terms much, as those of sunlight do, can lead astray (F285). With any, the unscented filter gives [`Unfit::Stuck`] at its first measurement (F284).
    pub parameters: &'a [Parameter],
    /// Find these numbers of the observations too, see [`super::Model::others`]. Each step adds their correction once more as well (F216), and the unscented filter cannot find them either.
    pub others: &'a [Guess] }

/// After a measurement.
#[derive(Clone, Debug)]
pub struct MeanFiltered {
    /// Osculating.
    pub elements: Elements,
    /// Correction of the mean elements, the parameters and the numbers of the observations, and the covariance of its errors.
    pub correction: Vec<f64>, pub covariance: Matrix,
    pub values: Filtered,
    /// `None` for an outlier.
    pub matrices: Option<Matrices>,
}

/// The mean orbit at some date with its rates, and how much larger its osculating elements are.
struct Nominal { date: Epoch, elements: Elements, rates: Elements, terms: Elements, change: Option<Change>,
    /// Attraction of the Earth, which may be one of the parameters.
    mu: f64 }

/// Derivatives of the mean elements with respect to those at the start, of the short-period terms with respect to the mean elements, and of both with respect to the parameters.
struct Change { transition: Partials, terms: Partials }

/// What the filters have in common.
struct MeanFilter<'a> { model: &'a MeanModel<'a>, scales: Vec<f64>,
    /// Correction of the elements, the parameters and the numbers of the observations and its covariance; the extended filter divides them by the scales.
    point: Vec<f64>, covariance: Matrix, count: usize,
    /// Date and semi-major axis of the mean orbit at the measurement before.
    last: (Epoch, f64),
    way: Way<'a> }

#[allow(clippy::large_enum_variant)] // each filter has one
enum Way<'a> { Unscented(&'a Spread),
    /// Holds the inverse of the transition from the start to the measurement before, and how the elements there change with the parameters.
    Extended(Matrix6, Vec<Elements>) }

impl MeanModel<'_> {
    /// Corrects by all measurements in the order of time, and gives the mean elements at the last one, the parameters and the numbers of the observations. Without `spread`, the filter is extended instead of unscented, and needs forces with derivatives. `output` gets each correction.
    pub fn filter(&self, observations: &[Observation], spread: Option<&Spread>, output: impl FnMut(usize, MeanFiltered)) -> Result<(Epoch, Elements, Vec<f64>), Unfit> {
        let mut named = Named::of_orbits(self.forces);
        named.join();
        let known: Option<Vec<Guess>> = self.parameters.iter().map(|&p| guess(&named, p)).collect();
        let Some(known) = known.filter(|_| spread.is_some() || self.forces.have_derivatives(self.parameters)) else { return Err(Unfit::Propagation(Failure::NoDerivatives)) };
        // Orekit's builder sets each value from the scaled one, which can round it
        for (&p, g) in self.parameters.iter().zip(&known) { if let Some(d) = named.find(p) { named.set(&d.name, g.at(g.start)); } }
        let scales: Vec<f64> = scales(&self.state, self.forces.mu, self.scale).into_iter().chain(known.iter().chain(self.others).map(|g| g.scale)).collect();
        // as in Orekit, unknowns without a row have no errors (NEW-3 in docs/UPSTREAM-FINDINGS.md)
        let (Some(given), true) = (padded(self.covariance, scales.len()), self.noise.size().is_some_and(|n| n <= scales.len())) else { return Err(Unfit::Stuck) };
        let (way, covariance) = match spread {
            Some(s) => (Way::Unscented(s), given),
            None => (Way::Extended(identity6(), vec![[0.0; 6]; known.len()]), scaled(&given, &scales)),
        };
        let model = MeanModel { forces: named.forces(), ..*self };
        let filter = MeanFilter { model: &model, point: vec![0.0; scales.len()], scales, covariance, count: 0, last: (self.start, f64::NAN), way };
        let unknowns: Vec<Guess> = known.iter().chain(self.others).copied().collect();
        macro_rules! with { ($count:expr) => { filter.run::<{ FIXED + 6 * $count }>(&unknowns, observations, output) } }
        if spread.is_some() { return filter.run::<7>(&unknowns, observations, output); }
        match known.len() { 0 => with!(0), 1 => with!(1), 2 => with!(2), 3 => with!(3), 4 => with!(4), 5..=8 => with!(8), _ => with!(16) }
    }
}

/// How much each element changes with the position, by `position` (m), and a velocity that fits.
pub(super) fn scales(state: &State, mu: f64, position: f64) -> Elements {
    let orbit = Equinoctial::new(first_six(state), Anomaly::Mean);
    let (p, v) = orbit.position_velocity(mu);
    let speed = mu * position / (v.norm() * p.norm_sq());
    orbit.jacobian(Anomaly::True, mu, p, v).matrix().map(|row| row.iter().enumerate().fold(0.0, |sum, (i, x)| sum + x.abs() * if i < 3 { position } else { speed }))
}

/// The first guess of a parameter: its value. `None` if no force depends on it. The forces have one attraction of the Earth, that of the last one that has any; Orekit then keeps the elements of the orbit (F286 in
/// docs/UPSTREAM-FINDINGS.md).
pub(super) fn guess(forces: &Named, parameter: Parameter) -> Option<Guess> { forces.find(parameter).map(|d| Guess::from(&d)) }

fn first_six<const N: usize>(y: &[f64; N]) -> Elements { std::array::from_fn(|i| y[i]) }

/// Orekit keeps the semi-major axis from becoming negative (F289 in docs/UPSTREAM-FINDINGS.md). It also keeps the eccentricity's components within 1, but refuses such orbits.
fn kept(mut elements: Elements) -> Elements {
    if elements[0] < 0.0 { elements[0] = 0.0; }
    elements
}

fn identity6() -> Matrix6 { std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 })) }

pub(super) fn scaled(m: &[Vec<f64>], scales: &[f64]) -> Matrix { m.iter().zip(scales).map(|(row, a)| row.iter().zip(scales).map(|(c, b)| c / (a * b)).collect()).collect() }

impl MeanFilter<'_> {
    /// With `N` numbers for the mean orbit, as for `Mean`.
    fn run<const N: usize>(mut self, known: &[Guess], observations: &[Observation], mut output: impl FnMut(usize, MeanFiltered)) -> Result<(Epoch, Elements, Vec<f64>), Unfit> {
        let model = self.model;
        let mut order: Vec<usize> = (0..observations.len()).collect();
        order.sort_by_key(|&i| observations[i].date);
        let (Some(&first), Some(&last)) = (order.first(), order.last()) else { return Err(Unfit::NoMeasurements) };
        let [first, last] = [first, last].map(|i| observations[i].date);

        if model.forces.seen.is_some() { return Err(Unfit::Propagation(Failure::Frame("orbits are determined in GCRF only"))); }
        let mut mean = Mean::<N>::new(model.forces, model.parameters, model.kind, model.start, &model.state).map_err(Unfit::Propagation)?;
        self.last.1 = mean.state()[0];
        mean.advance(first, &model.steps).map_err(Unfit::Propagation)?;
        let (mut order, mut failed, scales) = (order.into_iter().peekable(), None, self.scales.clone());
        // of the parameters, now and in the step before
        let mut values: Vec<f64> = known.iter().map(|g| g.at(g.start)).collect();
        let count = model.parameters.len();
        let (mut before, attraction) = (values[..count].to_vec(), model.parameters.iter().position(|&p| p == Parameter::CentralAttraction));
        let (mut date, mut nominal, mut found) = (model.start, first_six(&model.state), first_six(&model.state));
        mean.walk(first.shifted(last.since(first).next_up()), &model.steps, |step| {
            let (end, short) = (step.end, step.terms());
            let (mut changing, mut last) = (None, None);
            while let Some(i) = order.next_if(|&i| observations[i].date < end) {
                let (y, slope);
                (date, y, slope) = step.at(observations[i].date);
                (nominal, found) = (first_six(&y), first_six(&y));
                let state = std::array::from_fn(|i| y[i]);
                let change = (N > 7).then(|| Change { transition: changes(&y, count), terms: match date < end {
                    true => changing.get_or_insert_with(|| step.changing_terms([&before, &values[..count]])),
                    false => last.get_or_insert_with(|| step.last_changing_terms()),
                }.partials(date, &state) });
                let mu = attraction.map_or(model.forces.mu, |k| values[k]);
                let now = Nominal { date, elements: nominal, rates: first_six(&slope), terms: short.differences(date, &Orbit::mean(&state)), change, mu };
                match self.update(&observations[i], &now, &values[count..]) { Ok(f) => output(i, f), Err(e) => { failed = Some(e); return false } }
            }
            // Orekit does so after each step, thus once more after a step without measurements at the end (F217 in docs/UPSTREAM-FINDINGS.md)
            for (i, x) in found.iter_mut().enumerate() {
                *x = match self.way { Way::Unscented(_) => *x + self.point[i], Way::Extended(..) => nominal[i] + scales[i] * ((*x - nominal[i]) / scales[i] + self.point[i]) };
            }
            found = kept(found);
            before.copy_from_slice(&values[..count]);
            for ((x, g), change) in values.iter_mut().zip(known).zip(&self.point[6..]) {
                *x = g.at((*x - g.value) / g.scale + change);
            }
            step.set(&values[..count]);
            true
        }).map_err(Unfit::Propagation)?;
        if let Some(e) = failed { return Err(e); }
        // Orekit scales the difference and back; parameters have scales that are powers of two and stay as they are
        let found = kept(std::array::from_fn(|i| nominal[i] + scales[i] * ((found[i] - nominal[i]) / scales[i])));
        self.ellipse(found).map(|_| (date, found, values))
    }

    fn update(&mut self, o: &Observation, nominal: &Nominal, others: &[f64]) -> Result<MeanFiltered, Unfit> {
        let filtered = match (&mut self.way, &nominal.change) {
            (Way::Unscented(_), _) if self.point.len() > 6 => return Err(Unfit::Stuck),
            (&mut Way::Unscented(spread), _) => self.unscented(o, nominal, spread)?,
            (Way::Extended(back, columns), Some(change)) => {
                let back = std::mem::replace(back, inverse(&change.transition.elements, 0.0).ok_or(Unfit::Singular)?);
                let columns = std::mem::replace(columns, change.transition.parameters.clone());
                self.extended(o, nominal, change, (&back, &columns), others)?
            }
            _ => return Err(Unfit::Propagation(Failure::NoDerivatives)),
        };
        (self.last, self.count) = ((nominal.date, nominal.elements[0]), self.count + 1);
        Ok(filtered)
    }

    /// `back` leads from the measurement before to the start, and `columns` belong to that measurement.
    fn extended(&mut self, o: &Observation, nominal: &Nominal, change: &Change, (back, columns): (&Matrix6, &[Elements]), others: &[f64]) -> Result<MeanFiltered, Unfit> {
        let (earth, mu, scales, width) = (self.model.earth, nominal.mu, &self.scales, o.quantity.width());
        let mut transition = identity(scales.len());
        for ((row, by_elements), i) in transition.iter_mut().zip(multiply(&change.transition.elements, back)).zip(0..) {
            row[..6].copy_from_slice(&by_elements);
            for ((x, now), before) in row[6..].iter_mut().zip(&change.transition.parameters).zip(columns) { *x = now[i] - dot(&by_elements, before); }
        }
        for (row, a) in transition.iter_mut().zip(scales) { for (x, b) in row.iter_mut().zip(scales) { *x = *x * b / a; } }
        let point: Vec<f64> = transition.iter().map(|row| dot(row, &self.point)).collect();
        let osculating = |point: &[f64]| {
            let correction: Elements = std::array::from_fn(|i| point[i] * scales[i]);
            self.placed(std::array::from_fn(|i| nominal.elements[i] + correction[i] + nominal.terms[i] + dot(&change.terms.elements[i], &correction)))
        };
        let measured = |orbit: Equinoctial| o.estimate(earth, others, |_, clock| Satellite::on(orbit, o.date, mu, clock)).map(|e| e.0).ok_or(Unfit::Measurement(self.count));
        let orbit = osculating(&point)?;
        let estimate = measured(orbit)?;
        // Orekit takes the derivatives where the satellite was when it sent or returned the signal (F218 in docs/UPSTREAM-FINDINGS.md)
        let there = estimate.steps.iter().fold(orbit, |o, &dt| o.shifted_by_number(mu, dt));
        let (p, v) = there.position_velocity(mu);
        let by_elements = inverse(&there.jacobian(Anomaly::Mean, mu, p, v).matrix(), 0.0).ok_or(Unfit::Singular)?;
        let rows = |m: &Matrix6| m.iter().map(|r| r.to_vec()).collect::<Matrix>();
        let whole: Matrix = (0..6).map(|i| (0..6).map(|j| if i == j { 1.0 } else { 0.0 } + change.terms.elements[i][j]).chain(change.terms.parameters.iter().map(|p| p[i])).collect()).collect();
        let mut sight = product(&product(&rows(&estimate.slopes)[..width], &rows(&by_elements)), &whole);
        for (j, row) in sight.iter_mut().enumerate() { row.extend((0..others.len()).map(|i| estimate.by_number(o, j, i))); }
        for (row, sigma) in sight.iter_mut().zip(o.sigma) { for (x, scale) in row.iter_mut().zip(scales) { *x = *x / sigma * scale; } }

        let mut covariance = product(&transition, &by_transposed(&self.covariance, &transition, dot));
        add(&mut covariance, &scaled(&self.noise(nominal), scales));
        let corrected = o.correct(&estimate.value, &sight, &mut covariance, self.count + 1)?;
        let left_out = corrected.is_none();
        let (point, matrices) = match corrected {
            None => (point, None),
            Some((c, difference, gain)) => (point.iter().zip(c).map(|(x, c)| x + c).collect::<Vec<f64>>(), Some(Matrices { transition: Some(transition), sight: Some(sight), difference, gain }.unscaled(scales, &o.sigma[..width]))),
        };
        let orbit = osculating(&point)?;
        let corrected = measured(orbit)?.value;
        let values = Filtered { predicted: estimate.value, corrected, left_out };
        let correction = point.iter().zip(scales).map(|(x, s)| x * s).collect();
        let unscaled = covariance.iter().zip(scales).map(|(row, a)| row.iter().zip(scales).map(|(c, b)| c * a * b).collect()).collect();
        (self.point, self.covariance) = (point, covariance);
        Ok(MeanFiltered { elements: orbit.elements(), correction, covariance: unscaled, values, matrices })
    }

    fn unscented(&mut self, o: &Observation, nominal: &Nominal, spread: &Spread) -> Result<MeanFiltered, Unfit> {
        let width = o.quantity.width();
        let points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        // Orekit lets only the longitude follow the semi-major axis
        let mut transition = identity(6);
        transition[5][0] = -1.5 * o.date.since(self.last.0) * (nominal.mu / powi(self.last.1, 5)).sqrt();
        let points = points.iter().map(|p| transition.iter().map(|row| dot(row, p)).collect()).collect();
        let mut mean = spread.mean(&points);
        let mut covariance = spread.covariance((&points, &mean), (&points, &mean));
        add(&mut covariance, &self.noise(nominal));

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let measured = |orbit: Equinoctial| o.value(self.model.earth, &[], |clock| Satellite::on(orbit, o.date, nominal.mu, clock)).ok_or(Unfit::Measurement(self.count));
        let estimates = points.iter().map(|p| Ok(measured(self.orbit(nominal, p)?)?[..width].to_vec())).collect::<Result<Matrix, Unfit>>()?;
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        for (j, row) in difference.iter_mut().enumerate() { match o.covariance { None => row[j] += o.sigma[j] * o.sigma[j], Some(c) => for (x, c) in row.iter_mut().zip(c[j]) { *x += c; } } }
        let predicted = std::array::from_fn(|j| expected.get(j).copied().unwrap_or(f64::NAN));
        measured(self.orbit(nominal, &mean)?)?;

        // Orekit ignores an `OutlierFilter`, and for a `DynamicOutlierFilter` multiplies by the standard deviation of the measurement once more
        let deviations: Vec<f64> = (0..width).map(|j| difference[j][j].sqrt()).collect();
        let left_out = o.is_outlier(&predicted, self.count + 1, Some(&deviations));
        let mut matrices = None;
        if !left_out {
            let innovation: Vec<f64> = (0..width).map(|j| o.value[j] - predicted[j]).collect();
            let gain = spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
            matrices = Some(Matrices { transition: None, sight: None, difference, gain });
        }
        let orbit = self.orbit(nominal, &mean)?;
        let corrected = measured(orbit)?;
        (self.point, self.covariance) = (mean, covariance);
        Ok(MeanFiltered { elements: orbit.elements(), correction: self.point.clone(), covariance: self.covariance.clone(), values: Filtered { predicted, corrected, left_out }, matrices })
    }

    /// The osculating orbit for a correction of the mean one.
    fn orbit(&self, nominal: &Nominal, correction: &[f64]) -> Result<Equinoctial, Unfit> {
        self.placed(std::array::from_fn(|i| nominal.elements[i] + correction[i] + nominal.terms[i]))
    }

    /// One whose place exists: Orekit does not find the eccentric longitude of elements that are not numbers.
    fn placed(&self, elements: Elements) -> Result<Equinoctial, Unfit> {
        self.ellipse(elements).and_then(|o| if o.angle(Anomaly::Eccentric).is_nan() { Err(Unfit::Measurement(self.count)) } else { Ok(o) })
    }

    fn ellipse(&self, elements: Elements) -> Result<Equinoctial, Unfit> {
        if elements[1] * elements[1] + elements[2] * elements[2] >= 1.0 { return Err(Unfit::Measurement(self.count)); }
        Ok(Equinoctial::new(elements, Anomaly::Mean))
    }

    /// What has come to the covariance since the measurement before.
    fn noise(&self, nominal: &Nominal) -> Matrix {
        let (orbit, mu) = (Equinoctial::new(nominal.elements, Anomaly::Mean), nominal.mu);
        let (position, velocity) = orbit.position_velocity(mu);
        let place = Place { position, velocity, acceleration: orbit.acceleration(mu, &nominal.rates) };
        let noise = self.model.noise.after(nominal.date.since(self.last.0), &place, mu, Some(&orbit.jacobian(Anomaly::Mean, mu, position, velocity).matrix()));
        padded(&noise, self.scales.len()).unwrap_or(noise)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::{Quantity, Spread};
    use crate::frames::Eop;
    use crate::measurements::Clock;
    use crate::time::Utc;

    #[test]
    fn positions_show_the_attraction() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, mu, start) = (Earth { utc, eop: Eop::EMPTY }, 3.986004415e14, Epoch::J2000);
        let forces = Forces { mu: mu * (1.0 + 1e-6), zonal: None, tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let state = [4.2e7, 1e-3, 1e-3, 0.3, 0.2, 0.0, 500.0];
        let diagonal: Matrix = (0..7).map(|i| (0..7).map(|j| if i != j { 0.0 } else { [100.0, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12, 1e18][i] }).collect()).collect();
        let none = vec![vec![0.0; 7]; 7];
        let model = MeanModel { earth: &earth, forces, steps: Steps { min: 86400.0, max: 86400.0, absolute: [1.0; 7], relative: [0.0; 7] }, start, kind: Kind::Mean, state,
            covariance: &diagonal, noise: Noise::Constant(&none), scale: 1.0, parameters: &[Parameter::CentralAttraction], others: &[] };
        let observations: Vec<Observation> = (0..50).map(|i| {
            let dt = 800.0 * i as f64;
            let p = Equinoctial::new(first_six(&state), Anomaly::Mean).shifted(mu, dt).position_velocity(mu).0;
            Observation { quantity: Quantity::Position, date: start.shifted(dt), value: [p.x, p.y, p.z, 0.0, 0.0, 0.0], sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let (date, elements, values) = model.filter(&observations, None, |_, _| {}).unwrap();
        assert_eq!(date, observations[49].date);
        assert!((elements[0] - state[0]).abs() < 0.1 && (values[0] / mu - 1.0).abs() < 1e-9, "{elements:?} {values:?}");
        assert!(matches!(model.filter(&observations, Some(&Spread::julier(7, 0.0)), |_, _| {}), Err(Unfit::Stuck)));
        // without a row, the attraction is as good as known; matrices cannot be larger
        let six: Matrix = diagonal[..6].iter().map(|row| row[..6].to_vec()).collect();
        let zeros: Matrix = (0..7).map(|i| (0..7).map(|j| if i < 6 && j < 6 { six[i][j] } else { 0.0 }).collect()).collect();
        let found = |covariance: &Matrix, noise: &Matrix| MeanModel { covariance, noise: Noise::Constant(noise), ..model }.filter(&observations, None, |_, _| {});
        assert_eq!(found(&six, &six).unwrap(), found(&zeros, &zeros).unwrap());
        let eight = vec![vec![0.0; 8]; 8];
        assert!(matches!(found(&eight, &none), Err(Unfit::Stuck)) && matches!(found(&diagonal, &eight), Err(Unfit::Stuck)));
    }
}
