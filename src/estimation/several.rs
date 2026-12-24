//! What is looked for of several satellites at once, where each unknown is, and what measurements tell about them.
use super::{scales, Estimate, Estimates, Guess, Model, Observation, Outlier, Unfit};
use crate::math::matrix::Matrix6;
use crate::propagation::{Snapshot, State};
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
        const NAMES: [usize; 16] = { let mut all = [0; 16]; let mut i = 0; while i < 16 { all[i] = i; i += 1; } all };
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
        let (mut all, together) = (Numbers { observed: Vec::new(), sigma: Vec::new(), variance: Vec::new(), outlier: None }, matches!(self, Self::Together(..)));
        all.outlier = match self { Self::One(o) => o.outlier, Self::Together(_, outlier) => *outlier };
        for (i, j) in self.rows() {
            let o = &self.parts()[i];
            // Orekit goes by the variances of several
            let square = o.sigma[j] * o.sigma[j];
            let sigma = if together { square.sqrt() } else { o.sigma[j] };
            all.observed.push(o.value[j]);
            all.sigma.push(sigma);
            all.variance.push(if together { square / (sigma * sigma) } else { 1.0 });
        }
        all
    }
}

/// All numbers of a measurement, their standard deviations, and their variances over the squares of these, which are 1 but for rounding.
pub(super) struct Numbers { pub observed: Vec<f64>, pub sigma: Vec<f64>, pub variance: Vec<f64>, pub outlier: Option<Outlier> }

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
}

/// Where a parameter is among the unknowns and, by the order of the names, in the matrices of a filter.
///
/// Orekit takes both for the same (NEW-1 in docs/UPSTREAM-FINDINGS.md).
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
        (Self { sought, first, orbits, parameters, known, count: guesses.len() }, guesses)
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

    /// Puts together what a matrix for each satellite has about its unknowns and the numbers of the observations. The later ones replace what they have in common with those before.
    /// `others` is about the numbers of the observations only, if this is given on its own. Otherwise Orekit asks nothing about a satellite of which nothing is looked for, and takes
    /// zeros instead (NEW-2 in docs/UPSTREAM-FINDINGS.md).
    pub fn together(&self, each: impl Fn(usize) -> Vec<Vec<f64>>, others: Option<&[Vec<f64>]>) -> Vec<Vec<f64>> {
        let mut all = vec![vec![0.0; self.count]; self.count];
        for (k, s) in self.sought.iter().enumerate() {
            let own = s.own();
            let part = if own > 0 { each(k) } else { Vec::new() };
            let at: Vec<usize> = self.coordinates(k).map(|(_, i)| i).chain(self.parameters[k].iter().map(|p| p.column)).chain(self.known..self.count).collect();
            for (i, &row) in at.iter().enumerate() { for (j, &column) in at.iter().enumerate() {
                all[row][column] = match others {
                    Some(others) if i >= own && j >= own => others[i - own][j - own],
                    Some(_) if i >= own || j >= own => 0.0,
                    _ => part.get(i).map_or(0.0, |row| row[j]),
                };
            } }
        }
        all
    }

    /// What the parts of a measurement should be, given the date of each satellite, its state and how that changes. `None` if a signal cannot be followed.
    pub fn estimates<'b>(&self, m: &Measurement, others: &[f64], at: impl Fn(usize) -> (Epoch, &'b State, &'b State)) -> Option<Vec<Estimates>> {
        let parts = m.parts();
        let mut all = parts.iter().map(|o| o.estimate(self.sought[0].model.earth, others, |i, clock| {
            let (date, state, slope) = at(o.of[i]);
            self.sought[o.of[i]].model.satellite(date, state, slope, clock)
        })).collect::<Option<Vec<_>>>()?;
        if let Measurement::Together(..) = m {
            // Orekit remembers only when the signal of the last part was at each satellite, and takes that for all
            for k in m.satellites() {
                let Some(steps) = parts.iter().zip(&all).rev().find_map(|(o, e)| about(o, e, k)).map(|e| e.steps) else { continue };
                for (o, e) in parts.iter().zip(&mut all) {
                    if o.of[0] == k { e.0.steps = steps; } else if let (true, Some(second)) = (o.of[1] == k, &mut e.1) { second.steps = steps; }
                }
            }
        }
        Some(all)
    }

    /// Only the values, from states at the date of the measurement.
    pub fn values(&self, m: &Measurement, others: &[f64], states: &[State]) -> Option<Vec<[f64; 6]>> {
        let (of, date) = (m.satellites(), m.date());
        // Orekit picks the states out twice, which gives other satellites or none (NEW-3 in docs/UPSTREAM-FINDINGS.md); if it finds none, this takes the right ones
        let twice = of.iter().all(|&k| k < of.len());
        let used = |k: usize| if twice { of.iter().position(|&x| x == k).map_or(k, |i| of[of[i]]) } else { k };
        m.parts().iter().map(|o| o.value_between(self.sought[0].model.earth, others, |i, clock| self.sought[o.of[i]].model.satellite(date, &states[used(o.of[i])], &[0.0; 7], clock))).collect()
    }

    /// Whether all measurements are of satellites that there are, and have parts.
    pub fn have(&self, measurements: &[Measurement]) -> Result<(), Unfit> {
        let good = |m: &Measurement| !m.parts().is_empty() && m.satellites().iter().all(|&k| k < self.sought.len());
        if measurements.is_empty() || !measurements.iter().all(good) { return Err(Unfit::NoMeasurements); }
        Ok(())
    }
}

/// The part of an estimate that has the derivatives for satellite `k`.
pub(super) fn about<'a>(o: &Observation, e: &'a Estimates, k: usize) -> Option<&'a Estimate> { if o.of[0] == k { Some(&e.0) } else { e.1.as_ref().filter(|_| o.of[1] == k) } }

/// A satellite at some date: its state, how that changes, and the derivatives of both by the start and by each parameter.
pub(super) struct Picture { pub date: Epoch, pub state: State, pub slope: State, pub matrix: Matrix6, pub rate: Matrix6, pub columns: Vec<[[f64; 6]; 2]> }

impl Picture {
    pub fn new(date: Epoch, at: &Snapshot, parameters: usize) -> Self {
        Self { date, state: *at.state, slope: *at.slope, matrix: at.tangent.matrix(), rate: at.tangent_slope.matrix(), columns: (0..parameters).map(|k| [at.tangent.column(k), at.tangent_slope.column(k)]).collect() }
    }
}
