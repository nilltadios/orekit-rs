//! What is looked for of several satellites at once, where each unknown is, and what measurements tell about them.
use crate::errors::{Error, Orekit};
use super::{scales, Estimate, Estimates, Guess, Model, Observation, Outlier};
use crate::math::matrix::Matrix6;
use crate::propagation::{Parameter, Snapshot, State};
use crate::time::Epoch;

/// A satellite whose orbit is looked for, like others with their own forces and dates.
#[derive(Clone, Copy)]
pub struct Sought<'a> {
    pub model: &'a Model<'a>, pub start: Epoch,
    /// First guess of position and velocity in GCRF, and the mass.
    pub state: State,
    /// Which of the coordinates to find; the others are known.
    pub found: [bool; 6],
    /// Rank of the name of each of [`Model::parameters`] among those of all satellites. What has the same name has the same value, for which the first satellite gives the first guess.
    pub names: &'a [usize],
}

impl<'a> Sought<'a> {
    /// The only one, of which the whole orbit is to be found.
    pub fn alone(model: &'a Model<'a>, start: Epoch, state: State) -> Self {
        const NAMES: [usize; 64] = { let mut all = [0; 64]; let mut i = 0; while i < 64 { all[i] = i; i += 1; } all };
        Self { model, start, state, found: [true; 6], names: &NAMES[..model.parameters.len()] }
    }

    /// How many of the unknowns are of its orbit and its forces.
    fn own(&self) -> usize { self.found.iter().filter(|f| **f).count() + self.model.parameters.len() }
}

/// What an estimator takes at once: an observation, or several as in `MultiplexedMeasurement`, which are all taken at the date of the first one. In Orekit, these are left out together or not at all, whatever
/// their own [`Observation::outlier`].
#[derive(Clone, Copy)]
pub enum Measurement<'a> { One(&'a Observation<'a>), Together(&'a [Observation<'a>], Option<Outlier>) }

impl<'a> Measurement<'a> {
    pub fn parts(&self) -> &'a [Observation<'a>] { match *self { Self::One(o) => std::slice::from_ref(o), Self::Together(all, _) => all } }
    /// Of the first part, if there is one.
    pub(super) fn date(&self) -> Epoch { self.parts().first().map_or(Epoch::J2000, |o| o.date) }

    /// All satellites with something to do with it, in the order in which they come.
    pub(super) fn satellites(&self) -> Vec<usize> {
        let mut all = Vec::with_capacity(2);
        for &k in self.parts().iter().flat_map(Observation::satellites) { if !all.contains(&k) { all.push(k); } }
        all
    }

    /// Each number, by its part and place there.
    pub(super) fn rows(&self) -> impl Iterator<Item = (usize, usize)> + use<'a> { self.parts().iter().enumerate().flat_map(|(i, o)| (0..o.quantity.width()).map(move |j| (i, j))) }

    pub(super) fn numbers(&self) -> Numbers {
        let mut all = Numbers { observed: Vec::new(), sigma: Vec::new(), noise: Vec::new(), outlier: match self { Self::One(o) => o.outlier, Self::Together(_, outlier) => *outlier } };
        for (i, j) in self.rows() {
            let o = &self.parts()[i];
            all.observed.push(o.value[j]);
            // Orekit goes by the variances of several, but the root of a square is the same number again
            all.sigma.push(o.sigma[j]);
        }
        let mut first = 0;
        for o in self.parts() {
            let width = o.quantity.width();
            for i in 0..width {
                let mut row = vec![0.0; all.sigma.len()];
                match o.covariance { None => row[first + i] = 1.0, Some(c) => for j in 0..width { row[first + j] = c[i][j] / (o.sigma[i] * o.sigma[j]); } }
                all.noise.push(row);
            }
            first += width;
        }
        all
    }
}

/// All numbers of a measurement, their standard deviations and how their errors correlate.
pub(super) struct Numbers { pub observed: Vec<f64>, pub sigma: Vec<f64>, pub noise: Vec<Vec<f64>>, pub outlier: Option<Outlier> }

impl Numbers {
    /// See [`Outlier::finds`].
    pub fn is_outlier(&self, estimate: &[f64], count: usize, expected: Option<&[f64]>) -> bool {
        self.outlier.is_some_and(|f| f.finds(self.observed.iter().zip(estimate).zip(&self.sigma).map(|((o, e), s)| (o - e, *s)), count, expected))
    }
}

/// Where the unknowns are: first the coordinates of each satellite, then the parameters of the forces in the order in which they first appear, then the numbers of the observations.
pub(super) struct Places<'a> {
    pub sought: &'a [Sought<'a>],
    /// The first coordinate of each satellite, and how many there are of all.
    first: Vec<usize>, pub orbits: usize,
    /// For each satellite, where its parameters are.
    parameters: Vec<Vec<Place>>,
    /// Where the numbers of the observations begin.
    pub known: usize, pub count: usize,
    /// The central attraction for each satellite, unless it is looked for.
    attraction: Vec<f64>,
}

/// Where a satellite is: the date, the state, how that changes, and the central attraction.
pub(super) type At<'a> = (Epoch, &'a State, &'a State, f64);

/// Where a parameter is among the unknowns and, by the order of the names, in the matrices of a filter.
///
/// Orekit takes both for the same (F310 in docs/UPSTREAM-FINDINGS.md).
#[derive(Clone, Copy)]
pub(super) struct Place { pub value: usize, pub column: usize }

impl<'a> Places<'a> {
    /// Also the first guesses.
    pub fn new(sought: &'a [Sought<'a>]) -> (Self, Vec<Guess>) {
        let (mut guesses, mut first) = (Vec::new(), Vec::with_capacity(sought.len()));
        for s in sought {
            first.push(guesses.len());
            guesses.extend(scales(&s.state, s.model.forces.mu, s.model.scale).into_iter().enumerate().filter(|(c, _)| s.found[*c]).map(|(c, scale)| Guess::new(s.state[c], scale)));
        }
        let (orbits, mut names) = (guesses.len(), Vec::new());
        for s in sought { for (&p, name) in s.model.parameters.iter().zip(s.names) {
            if names.contains(name) { continue; }
            names.push(*name);
            guesses.push(s.model.guess(p).unwrap_or(Guess::new(0.0, 1.0)));
        } }
        let place = |name: &usize| Place { value: orbits + names.iter().take_while(|n| *n != name).count(), column: orbits + names.iter().filter(|n| *n < name).count() };
        let parameters = sought.iter().map(|s| s.names.iter().take(s.model.parameters.len()).map(place).collect()).collect();
        let known = guesses.len();
        guesses.extend(sought.first().into_iter().flat_map(|s| s.model.others));
        let attraction = sought.iter().map(|s| s.model.attraction()).collect();
        (Self { sought, first, orbits, parameters, known, count: guesses.len(), attraction }, guesses)
    }

    /// Which coordinates of satellite `k` are looked for, and where they are.
    pub fn coordinates(&self, k: usize) -> impl Iterator<Item = (usize, usize)> + '_ { (0..6).filter(move |&c| self.sought[k].found[c]).zip(self.first[k]..) }
    pub fn parameters(&self, k: usize) -> &[Place] { &self.parameters[k] }

    /// The state of satellite `k` with the coordinates that are looked for.
    pub fn state(&self, k: usize, values: &[f64], mut state: State) -> State {
        for (c, i) in self.coordinates(k) { state[c] = values[i]; }
        state
    }

    /// Parameters of the forces of satellite `k`.
    pub fn coefficients(&self, k: usize, values: &[f64]) -> Vec<f64> { self.parameters[k].iter().map(|p| values[p.value]).collect() }

    /// The central attraction for satellite `k`, given the parameters, which are all unknowns but the coordinates.
    pub fn attraction(&self, k: usize, parameters: &[f64]) -> f64 {
        self.sought[k].model.parameters.iter().position(|&p| p == Parameter::CentralAttraction).map_or(self.attraction[k], |i| parameters[self.parameters[k][i].value - self.orbits])
    }

    /// Puts together what a matrix for each satellite has about its unknowns and the numbers of the observations. The later ones replace what they have in common with those before.
    /// `others` is about the numbers of the observations only, if this is given on its own. Otherwise Orekit asks nothing about a satellite of which nothing is looked for, and takes
    /// zeros instead (F311 in docs/UPSTREAM-FINDINGS.md).
    pub fn together(&self, each: impl Fn(usize) -> Result<Vec<Vec<f64>>, Error>, others: Option<&[Vec<f64>]>) -> Result<Vec<Vec<f64>>, Error> {
        let mut all = vec![vec![0.0; self.count]; self.count];
        for (k, s) in self.sought.iter().enumerate() {
            let own = s.own();
            let part = if own > 0 { each(k)? } else { Vec::new() };
            let numbers = self.count - self.known;
            let wanted = own + if others.is_none() { numbers } else { 0 };
            if own > 0 && part.len() != wanted { return Err(other_size(wanted, part.len())); }
            if let Some(others) = others && others.len() != numbers { return Err(Error::new(Orekit::WrongMeasurementCovarianceDimension, [numbers.into(), others.len().into()])); }
            let at: Vec<usize> = self.coordinates(k).map(|(_, i)| i).chain(self.parameters[k].iter().map(|p| p.column)).chain(self.known..self.count).collect();
            for (i, &row) in at.iter().enumerate() { for (j, &column) in at.iter().enumerate() {
                all[row][column] = match others {
                    Some(others) if i >= own && j >= own => others[i - own][j - own],
                    Some(_) if i >= own || j >= own => 0.0,
                    _ => part.get(i).map_or(0.0, |row| row[j]),
                };
            } }
        }
        Ok(all)
    }

    /// What the parts of a measurement should be, given where each satellite is.
    pub fn estimates<'b>(&self, m: &Measurement, others: &[f64], at: impl Fn(usize) -> At<'b>) -> Result<Vec<Estimates>, Error> {
        let parts = m.parts();
        let mut all = parts.iter().map(|o| o.estimate(self.sought[0].model.earth, others, |i, clock| {
            let (date, state, slope, mu) = at(o.of[i]);
            self.sought[o.of[i]].model.satellite(date, state, slope, mu, clock)
        })).collect::<Result<Vec<_>, Error>>()?;
        if let Measurement::Together(..) = m {
            // Orekit remembers only when the signal of the last part was at each satellite, and takes that for all (F316 in docs/UPSTREAM-FINDINGS.md)
            for k in m.satellites() {
                let Some(steps) = parts.iter().zip(&all).rev().find_map(|(o, e)| about(o, e, k)).map(|e| e.steps) else { continue };
                for (o, e) in parts.iter().zip(&mut all) {
                    if o.of[0] == k { e.0.steps = steps; } else if let (true, Some(second)) = (o.of[1] == k, &mut e.1) { second.steps = steps; }
                }
            }
        }
        Ok(all)
    }

    /// Only the values, from states at the date of the measurement, given the values of all unknowns.
    pub fn values(&self, m: &Measurement, values: &[f64], states: &[State]) -> Result<Vec<[f64; 6]>, Error> {
        let (of, date) = (m.satellites(), m.date());
        // Orekit picks the states out twice, which gives other satellites or none (F312 in docs/UPSTREAM-FINDINGS.md); if it finds none, this takes the right ones
        let twice = of.iter().all(|&k| k < of.len());
        let used = |k: usize| if twice { of.iter().position(|&x| x == k).map_or(k, |i| of[of[i]]) } else { k };
        m.parts().iter().map(|o| o.value_between(self.sought[0].model.earth, &values[self.known..], |i, clock| {
            let k = used(o.of[i]);
            self.sought[o.of[i]].model.satellite(date, &states[k], &[0.0; 7], self.attraction(k, &values[self.orbits..]), clock)
        })).collect()
    }

    /// Whether all measurements are of satellites that there are, and have parts.
    pub fn have(&self, measurements: &[Measurement]) -> Result<(), Error> {
        let good = |m: &Measurement| !m.parts().is_empty() && m.satellites().iter().all(|&k| k < self.sought.len());
        if measurements.is_empty() { return Err(no_measurements()); }
        if !measurements.iter().all(good) { return Err(no_parts()); }
        // stations and signals are followed in GCRF
        if self.sought.iter().any(|s| s.model.forces.seen.is_some_and(|seen| seen.in_tree())) { return Err(Error::refused("orbits are determined in GCRF only")); }
        Ok(())
    }
}

/// Orekit looks for the first of them in vain.
/// A covariance, or what is added to it, is not about the `wanted` number of unknowns.
#[cold]
pub(super) fn other_size(wanted: usize, given: usize) -> Error { Error::new(Orekit::WrongProcessCovarianceDimension, [wanted.into(), given.into()]) }

#[cold]
pub(super) fn no_measurements() -> Error { Error::unchecked("there are no measurements") }

#[cold]
pub(super) fn no_parts() -> Error { Error::unchecked("a measurement has no parts, or is of a satellite that is not looked for") }

/// The part of an estimate that has the derivatives for satellite `k`.
pub(super) fn about<'a>(o: &Observation, e: &'a Estimates, k: usize) -> Option<&'a Estimate> { if o.of[0] == k { Some(&e.0) } else { e.1.as_ref().filter(|_| o.of[1] == k) } }

/// A satellite at some date: its state, how that changes, and the derivatives of both by the start and by each parameter.
pub(super) struct Picture { pub date: Epoch, pub state: State, pub slope: State, pub matrix: Matrix6, pub rate: Matrix6, pub columns: Vec<[[f64; 6]; 2]> }

impl Picture {
    pub fn new(date: Epoch, at: &Snapshot, parameters: usize) -> Self {
        Self { date, state: *at.state, slope: *at.slope, matrix: at.tangent.matrix(), rate: at.tangent_slope.matrix(), columns: (0..parameters).map(|k| [at.tangent.column(k), at.tangent_slope.column(k)]).collect() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::{fit, Errors, Filter, Limits, Method, Noise, Quantity};
    use crate::frames::{Earth, Eop};
    use crate::math::Vector3;
    use crate::measurements::{measure_link, Clock, Link, Satellite, PARAMETERS};
    use crate::propagation::{propagate, Forces, Steps, Variables};
    use crate::time::Utc;

    /// Positions of one satellite and ranges from it to another one show both orbits.
    #[test]
    fn a_satellite_shows_the_orbit_of_another_one() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, forces, start) = (Earth { utc, eop: Eop::EMPTY }, Forces { mu: 3.986004415e14, ..Forces::default() }, Epoch::J2000);
        let truth: [State; 2] = [[7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3, 500.0], [1e5, 7.8e6, 2e5, -5.2e3, 1e2, 4.9e3, 300.0]];
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-6; 7], relative: [1e-13; 7] };
        let link = Link::Range { two_way: true };
        let pairs: Vec<[Observation; 2]> = (1..40).map(|i| {
            let date = start.shifted(200.0 * i as f64);
            let [a, b] = truth.map(|y| {
                let y = propagate(&forces, Variables::Cartesian, start, &y, date, &steps, &[], |_, _| {}).unwrap().y;
                Satellite { date, position: Vector3::new(y[0], y[1], y[2]), velocity: Vector3::new(y[3], y[4], y[5]), acceleration: Vector3::ZERO, mu: forces.mu, clock: Clock::PERFECT, elements: None }
            });
            let observation = |quantity, value, of| Observation { quantity, date, value, sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of, clock: Clock::PERFECT, bias: [None; 6], found: [None; PARAMETERS], corrections: Default::default(), outlier: None };
            // the position comes last, as otherwise a fit takes it for that of the date when the signal was sent (F317 in docs/UPSTREAM-FINDINGS.md)
            [observation(Quantity::Between(link, Clock::PERFECT), [measure_link(link, [&a, &b], date).unwrap(), 0.0, 0.0, 0.0, 0.0, 0.0], [0, 1]),
                observation(Quantity::Position, [a.position.x, a.position.y, a.position.z, 0.0, 0.0, 0.0], [0; 2])]
        }).collect();
        let model = Model { forces: &forces, earth: &earth, min_step: 1e-3, max_step: 300.0, tolerance: 1e-3, scale: 1.0, parameters: &[], others: &[] };
        let guesses = truth.map(|y| std::array::from_fn(|i| y[i] + [40.0, -50.0, 30.0, 0.03, -0.04, 0.02, 0.0][i]));
        let sought = guesses.map(|guess| Sought::alone(&model, start, guess));
        let near = |found: &[State], truth: &[State], by: f64| found.iter().zip(truth).all(|(a, b)| (0..6).all(|i| (a[i] - b[i]).abs() < [by, by * 1e-3][i / 3]));

        let apart: Vec<Measurement> = pairs.iter().flatten().map(Measurement::One).collect();
        let together: Vec<Measurement> = pairs.iter().map(|p| Measurement::Together(p, None)).collect();
        for all in [&apart, &together] {
            let found = fit(&sought, all, Method::GaussNewton, Limits { threshold: crate::estimation::Threshold::Unknowns(1e-3), iterations: 20, evaluations: 20 }).unwrap();
            assert!(near(&found.states, &truth, 0.1), "{:?}", found.states);
            assert_eq!((found.estimates.len(), found.covariance.unwrap().len()), (78, 12));
        }

        let diagonal = |p: f64, v: f64| (0..6).map(|i| (0..6).map(|j| if i != j { 0.0 } else if i < 3 { p * p } else { v * v }).collect()).collect::<Vec<Vec<f64>>>();
        let (first, noise) = (diagonal(100.0, 0.1), diagonal(1e-3, 1e-6));
        let errors = [Errors { covariance: &first, noise: Noise::Constant(&noise) }; 2];
        let mut filter = Filter::new(&sought, &errors, None).unwrap();
        for m in &together { filter.update(m).unwrap(); }
        let last = truth.map(|y| propagate(&forces, Variables::Cartesian, start, &y, start.shifted(7800.0), &steps, &[], |_, _| {}).unwrap().y);
        assert!(near(filter.states(), &last, 1.0), "{:?} {last:?}", filter.states());
        assert!(matches!(fit(&sought[..1], &apart, Method::GaussNewton, Limits { threshold: crate::estimation::Threshold::Unknowns(1e-3), iterations: 2, evaluations: 2 }), Err(e) if e == no_parts()));
    }
}
