//! Detectors in numerical propagation.
use super::live::Live;
use super::varied::{Path, Sieve, Varying};
use super::scene::{Broken, Frame, Place, Scene, Sky, View};
use super::{Change, Detector, Effect};
use crate::analytical::flight;
use crate::errors::Error;
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::propagation::{Action, Event, Seen, State};
use crate::time::Epoch;

/// What to watch while one satellite is propagated. Times are in seconds from the start.
pub struct Watching<'a> {
    scene: &'a Scene<'a>,
    /// With interpolated frames, for finding signs quickly.
    rough: Option<&'a Scene<'a>>,
    detectors: &'a [Detector],
    /// The detector, date and change of each event so far.
    pub found: Vec<(usize, Epoch, Change)>,
    /// Whether the detectors themselves increased then; filters can tell their handlers otherwise.
    pub(crate) increased: Vec<bool>,
    mu: f64, start: Epoch, forward: bool,
    /// When the propagation is to end, if that is known. An event can lead to a state beyond that, from where it is behind.
    end: f64,
    /// The frame of the states, and what gives the attitude if there is no central body.
    own: Frame, seen: Option<Seen<'a>>,
    /// Whether the states are orbits, which some check intervals depend on.
    orbits: bool,
    /// Whether the latest event stops the propagation.
    stopping: bool,
    live: Vec<Live<'a>>,
    /// Where each was asked only for its sign lately, for the values in an error.
    rough_at: Vec<[Option<(f64, State, Option<f64>)>; 3]>,
    /// What the filters of each remember of values with derivatives.
    sieves: Vec<Vec<Sieve>>,
    /// Optional limit on consecutive zeros, for the same stopping rule as FreeEventParity.patient.
    zeros: Option<(usize, Vec<usize>)>,
    /// The latest dates.
    skies: [[Sky; 2]; 3], oldest: usize,
    broken: Broken,
    /// The same while looking for signs, which is of no consequence.
    ignored: Broken,
    /// The attitude of the state that is shown next, if it is not that of the scene.
    pub(crate) turned: Option<Rotation>,
    /// Its position, if it is another one without the velocity.
    pub(crate) alone: Option<Vector3>,
}

impl<'a> Watching<'a> {
    /// Fails if a detector needs more than position and velocity: shifted events and position angles are not found in
    /// numerical propagation. `rough` is the same scene with interpolated frames, which spares exact ones except around
    /// events; the results are the same without it.
    pub fn new(scene: &'a Scene<'a>, rough: Option<&'a Scene<'a>>, detectors: &'a [Detector]) -> Result<Self, Error> {
        for d in detectors { d.check(false)?; }
        Ok(Self { scene, rough, detectors, found: Vec::new(), increased: Vec::new(), mu: f64::NAN, start: Epoch::J2000, forward: true, end: f64::INFINITY, own: Frame::Gcrf, seen: None, orbits: true, stopping: false, live: Vec::new(), rough_at: Vec::new(), sieves: Vec::new(), zeros: None,
            skies: [Epoch::J2000; 3].map(|d| [Sky::new(d), Sky::new(d)]), oldest: 0, broken: Broken::new(), ignored: Broken::new(), turned: None, alone: None })
    }

    /// Prepares for a satellite in another frame or without a central body, which then has no orbit.
    pub(crate) fn within(&mut self, seen: Seen<'a>, orbits: bool) -> Result<(), Error> {
        (self.own, self.orbits) = (seen.own(), orbits);
        if !orbits && self.detectors.iter().any(|d| d.interval.needs_orbit()) { return Err(Error::refused("the check interval requires an orbit")); }
        if self.own != Frame::Gcrf {
            if self.scene.ephemeris.is_none() && !seen.in_tree() { return Err(Error::refused("another frame than GCRF needs an ephemeris")); }
            if self.detectors.iter().any(|d| d.measure.glides()) { return Err(Error::refused("extrema of latitude, longitude and angular separation need GCRF")); }
            self.rough = None;
        }
        let rated = !seen.in_tree() || !self.detectors.iter().any(|d| d.measure.turns() && !d.measure.frozen());
        if !(seen.fits(&self.scene.attitude) && (rated || seen.fits_with_rate(&self.scene.attitude))) { return Err(Error::refused("the attitude does not fit its frame")); }
        self.seen = Some(seen);
        Ok(())
    }

    pub(crate) fn begin(&mut self, mu: f64, start: Epoch, forward: bool) {
        // without an orbit no interval depends on its period
        (self.mu, self.start, self.forward, self.stopping) = (if self.orbits { mu } else { f64::NAN }, start, forward, false);
        self.end = if forward { f64::INFINITY } else { f64::NEG_INFINITY };
        self.live = self.detectors.iter().map(|d| Live::new(&d.measure, forward, None)).collect();
        self.sieves = self.detectors.iter().map(|d| Sieve::around(&d.measure, forward)).collect();
        self.rough_at = vec![[None; 3]; self.detectors.len()];
        self.found.clear();
        self.increased.clear();
        self.broken.take();
    }

    /// Whether a detector sees an attitude without rate.
    pub(crate) fn frozen(&self, k: usize) -> bool { self.detectors[k].measure.frozen() }
    pub(crate) fn len(&self) -> usize { self.detectors.len() }
    /// Whether a detector met something that Orekit refuses.
    pub(crate) fn broken(&self) -> bool { self.broken.get().is_some() }
    /// And what that was.
    pub(crate) fn why(&self) -> Option<&Error> { self.broken.get().map(|b| &b.1) }

    pub(crate) fn events(&self) -> impl Iterator<Item = Event> + '_ {
        self.detectors.iter().map(|d| Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::Continue })
    }

    /// Position, velocity and mass in GCRF, with the semi-major axis if elements are integrated.
    fn view(&mut self, date: Epoch, y: &State, a: Option<f64>, rough: Option<&'a Scene<'a>>) -> (View<'_>, &mut [Live<'a>]) {
        let k = self.skies.iter().position(|s| s[0].date == date).unwrap_or_else(|| {
            let k = self.oldest;
            self.skies[k] = [Sky::new(date), Sky::new(date)];
            self.oldest = (k + 1) % self.skies.len();
            k
        });
        let at = Place { p: Vector3::new(y[0], y[1], y[2]), v: Vector3::new(y[3], y[4], y[5]), a, orbit: None, paired: None };
        let (scene, broken) = rough.map_or((self.scene, &self.broken), |scene| (scene, &self.ignored));
        (View { scene, sky: &self.skies[k][rough.is_some() as usize], date, own: self.own, seen: self.seen.as_ref(), mu: self.mu, at, facing: None, whole: None, frozen: false, turned: self.turned, alone: self.alone, rough: rough.is_some(), broken }, &mut self.live)
    }

    pub(crate) fn limit_zeros(&mut self, limit: usize) {
        self.zeros = Some((limit, vec![0; self.detectors.len()]));
    }

    pub(crate) fn switch(&mut self, k: usize, t: f64, y: &State, a: Option<f64>) -> f64 {
        let g = self.value(k, self.start.shifted(t), y, a);
        if let Some((limit, counts)) = &mut self.zeros {
            counts[k] = if g == 0.0 { counts[k] + 1 } else { 0 };
            if counts[k] >= *limit {
                let date = self.start.shifted(t);
                self.broken.get_or_init(|| (date, Error::refused("a detector is zero again and again")));
                return f64::NAN;
            }
        }
        g
    }

    pub(crate) fn value(&mut self, k: usize, date: Epoch, y: &State, a: Option<f64>) -> f64 {
        let frozen = self.frozen(k);
        let (view, live) = self.view(date, y, a, None);
        live[k].value(&View { frozen, ..view })
    }

    /// Gets detector `k` ready to be looked at with derivatives, see [`Live::stand`].
    pub(crate) fn stand(&mut self, k: usize) { self.live[k].stand(&mut self.sieves[k]); }

    /// The value of detector `k` with derivatives on a path, whose place now is `y`.
    pub(crate) fn varying(&mut self, k: usize, date: Epoch, y: &State, a: Option<f64>, path: &Path) -> Varying {
        let (frozen, mut sieves) = (self.frozen(k), std::mem::take(&mut self.sieves[k]));
        let (view, live) = self.view(date, y, a, None);
        let g = live[k].varying(&mut sieves, &View { frozen, ..view }, path);
        self.sieves[k] = sieves;
        g
    }

    /// The accuracy of the dates of detector `k` (s).
    pub(crate) fn threshold(&self, k: usize) -> f64 { self.detectors[k].threshold }

    /// At a state that a propagation starts from, or an integrator that remembers steps starts again from, whose attitude comes with its rate. If that is not known, the attitude alone, which differs by rounding.
    pub(crate) fn at_start(&mut self, k: usize, t: f64, y: &State, a: Option<f64>) -> f64 {
        let frozen = self.seen.as_ref().is_some_and(|seen| !seen.fits_with_rate(&self.scene.attitude));
        let (view, live) = self.view(self.start.shifted(t), y, a, None);
        live[k].value(&View { frozen, ..view })
    }

    pub(crate) fn sign(&mut self, k: usize, t: f64, y: &State, a: Option<f64>) -> Option<f64> {
        let rough = Some(self.rough?);
        let frozen = self.frozen(k);
        self.ignored.take();
        let (view, live) = self.view(self.start.shifted(t), y, a, rough);
        let g = live[k].value(&View { frozen, ..view });
        if g.abs() > 0.0 && self.ignored.get().is_none() {
            if let Some((_, counts)) = &mut self.zeros { counts[k] = 0; }
            let [_, older, old] = self.rough_at[k];
            self.rough_at[k] = [older, old, Some((t, *y, a))];
            Some(g)
        } else { None }
    }

    /// The true value where `sign` gave another one lately.
    pub(crate) fn exact(&mut self, k: usize, t: f64) -> Option<f64> {
        let (t, y, a) = self.rough_at.get(k)?.iter().rev().flatten().find(|asked| asked.0 == t).copied()?;
        Some(self.value(k, self.start.shifted(t), &y, a))
    }

    pub(crate) fn max_check(&mut self, k: usize, t: f64, y: &State, a: Option<f64>, variables: crate::propagation::Variables, state: &State) -> f64 {
        let (interval, forward) = (&self.detectors[k].interval, self.end >= t);
        if let Some(limit) = interval.constant() { return limit; }
        let (mut view, _) = self.view(self.start.shifted(t), y, a, None);
        if a.is_some() && interval.needs_orbit() {
            let values = std::array::from_fn(|i| state[i]);
            let orbit = crate::orbits::Orbit::accept(variables, values, [0.0; 6], view.mu);
            view.whole = Some(&orbit);
            return interval.at(&view, forward);
        }
        interval.at(&view, forward)
    }

    pub(crate) fn respond(&mut self, k: usize, t: f64, increasing: bool) -> Action {
        self.increased.push(increasing);
        let (date, increasing) = self.live[k].told(self.start.shifted(t), increasing);
        self.found.push((k, date, if increasing { Change::Increasing } else { Change::Decreasing }));
        let action = self.detectors[k].response.to(increasing);
        self.stopping = action == Action::Stop;
        action
    }

    /// The state after an event, for a position and velocity with the orbit that they belong to.
    pub(crate) fn changed(&mut self, effect: &Effect, t: f64, y: &State, orbit: Orbit, mass: f64) -> Result<flight::State, Error> {
        let (a, forward) = (orbit.values[0], self.forward);
        let (view, _) = self.view(self.start.shifted(t), y, Some(a), None);
        effect.applied(&flight::State { date: view.date, orbit, mass }, &view, forward)
    }

    /// After an answer to the latest event that lets the propagation continue anyway.
    pub(crate) fn go_on(&mut self) { self.stopping = false; }

    /// Tells when the propagation is to end.
    pub(crate) fn until(&mut self, end: f64) { self.end = end; }

    /// After a change of the forces or the state, from where the propagation goes on at this time.
    pub(crate) fn restart(&mut self, t: f64) {
        for l in &mut self.live { l.restart(self.end >= t); }
        self.rough_at.fill([None; 3]);
    }

    /// Notes where the propagation ended if an event stopped it.
    pub(crate) fn end(&mut self, t: f64) {
        if let Some(&(k, ..)) = self.found.last().filter(|_| self.stopping) { self.found.push((k, self.start.shifted(t), Change::Stopped)); }
    }
}
