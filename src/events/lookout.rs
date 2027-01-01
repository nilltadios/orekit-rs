//! Detectors that look at whole states, for all propagators behind one interface.
use super::live::Live;
use super::scene::{Broken, Frame, Place, Scene, Sky, View};
use super::{Detector, Effect};
use crate::analytical::flight;
use crate::attitude::Attitude;
use crate::errors::Error;
use crate::orbits::Orbit;
use crate::propagation::{Action, Event};
use crate::propagator::{Path, State};
use crate::time::Epoch;

/// Detectors at work during one propagation, with what they remember.
pub(crate) struct Lookout<'c> {
    scene: &'c Scene<'c>,
    detectors: &'c [Detector],
    live: Vec<Live<'c>>,
    /// The frame of the states.
    own: Frame,
    forward: bool,
    /// Where the propagation is to end. An event can lead to a state beyond that, from where it is behind.
    target: Epoch,
    /// The latest dates.
    skies: [Sky; 3], oldest: usize,
    /// Where a detector had no value.
    broken: Broken,
}

impl<'c> Lookout<'c> {
    /// `orbits` tells whether the states are orbits. The reason if these detectors cannot look at them.
    pub fn new(scene: &'c Scene<'c>, detectors: &'c [Detector], own: Frame, orbits: bool, forward: bool) -> Result<Self, Error> {
        for d in detectors {
            d.measure.check(orbits)?;
            if !orbits && d.interval.needs_orbit() { return Err(Error::refused("the check interval requires an orbit")); }
            if matches!(own, Frame::Of(_)) && d.measure.glides() { return Err(Error::refused("extrema of latitude, longitude and angular separation need GCRF")); }
        }
        if matches!(own, Frame::Of(_)) && scene.ephemeris.is_none() { return Err(Error::refused("another frame than GCRF needs an ephemeris")); }
        Ok(Self { scene, detectors, live: Vec::new(), own, forward, target: if forward { Epoch::FUTURE_INFINITY } else { Epoch::PAST_INFINITY }, skies: [Epoch::J2000; 3].map(Sky::new), oldest: 0, broken: Broken::new() })
    }

    /// Prepares the next detector.
    pub fn begin(&mut self, start: &State, target: Epoch) {
        self.target = target;
        let live = self.look(start, |view| Live::new(&self.detectors[self.live.len()].measure, self.forward, Some(view)));
        self.live.push(live);
    }

    /// Prepares what depends on the date alone.
    fn see(&mut self, date: Epoch) {
        if self.skies.iter().any(|s| s.date == date) { return; }
        self.skies[self.oldest] = Sky::new(date);
        self.oldest = (self.oldest + 1) % self.skies.len();
    }

    pub(super) fn look<T>(&self, s: &State, ask: impl FnOnce(&View) -> T) -> T {
        let new;
        let sky = match self.skies.iter().find(|sky| sky.date == s.date) { Some(sky) => sky, None => { new = Sky::new(s.date); &new } };
        let orbit = s.orbit();
        let (at, mu) = orbit.map_or_else(|| (Place { p: s.position(), v: s.velocity(), a: None, orbit: None, paired: None }, f64::NAN), |o| (Place::from(o), o.mu));
        ask(&View { scene: self.scene, sky, date: s.date, own: self.own, seen: None, mu, at, facing: None, whole: orbit.filter(|o| o.is_whole()), frozen: false, turned: Some(s.attitude.rotation), alone: None, rough: false, broken: &self.broken })
    }

    pub fn len(&self) -> usize { self.detectors.len() }
    pub fn events(&self) -> impl Iterator<Item = Event> + use<'c> {
        self.detectors.iter().map(|d| Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::Continue })
    }
    /// Whether the detector looks at the attitude, and then whether at one with its rate.
    pub fn turns(&self, k: usize) -> Option<bool> { let m = &self.detectors[k].measure; m.turns().then(|| !m.frozen()) }
    /// Whether Orekit shows it an attitude with its rate, even if it does not look at that.
    pub fn sees_rates(&self, k: usize) -> bool { !self.detectors[k].measure.frozen() }
    pub fn broken(&self) -> bool { self.broken.get().is_some() }
    /// Why it had none.
    pub fn why(&self) -> Option<Error> { self.broken.get().map(|b| b.1.clone()) }

    pub fn value(&mut self, k: usize, s: &State) -> f64 {
        self.see(s.date);
        let mut live = std::mem::take(&mut self.live);
        // Orekit shifts the numbers with the orbit
        let g = self.look(s, |view| if self.detectors[k].measure.shifts() && !s.numbers_shift() { view.fails(Error::refused("the numbers of the state cannot be shifted")) } else { live[k].value(view) });
        self.live = live;
        g
    }

    /// The longest interval to the next check, if that is always the same.
    pub fn interval(&self, k: usize) -> Option<f64> { self.detectors[k].interval.constant() }
    pub fn interval_at(&mut self, k: usize, s: &State) -> f64 {
        self.see(s.date);
        self.look(s, |view| self.detectors[k].interval.at(view, self.target >= s.date))
    }

    /// The state and the direction that the handler of the innermost filtered detector is told; `None` if the state cannot be shifted.
    pub fn told(&self, k: usize, s: &State, increasing: bool) -> Result<(State, bool), Error> { self.live[k].told_as(s.clone(), increasing, &State::shifted) }

    /// After an event that changed the motion, which goes on from this date.
    pub fn restart(&mut self, date: Epoch) { for l in &mut self.live { l.restart(self.target >= date); } }

    /// Whether an impulse can go by this attitude.
    pub fn fits(&self, law: &Attitude) -> bool { !matches!((self.own, law), (Frame::Of(_), Attitude::Nadir(_) | Attitude::Centre(_))) }

    /// The state after an event with the same attitude, further numbers and rates, of which nobody asks for the rates.
    pub fn changed(&self, effect: &Effect, s: &State) -> Result<State, Error> {
        let (path, mass) = self.look(s, |view| match &s.path {
            Path::Orbit(orbit) => effect.applied(&flight::State { date: s.date, orbit: *orbit, mass: s.mass }, view, self.forward).map(|new| (Path::Orbit(new.orbit), new.mass)),
            Path::Free(free) => {
                let mut new = *free;
                let mass = match effect {
                    Effect::Restart => return Ok((s.path, s.mass)),
                    Effect::Add { position, velocity, mass } => { (new.position, new.velocity) = (new.position + *position, new.velocity + *velocity); s.mass + mass }
                    Effect::Impulse { attitude, .. } => { let (kick, mass) = effect.kick(view.turned_by(*attitude, || Ok(view.at))?, view, None, s.mass, self.forward)?; new.velocity = new.velocity + kick; mass }
                };
                Ok((Path::Free(new), mass))
            }
        })?;
        Ok(State { path, mass, ..s.clone() })
    }
}

impl Orbit {
    /// Whether its position and velocity, or its Keplerian elements, do not say everything about it.
    pub(super) fn is_whole(&self) -> bool { use crate::propagation::Variables::*; self.is_more() || matches!(self.variables, Circular(_) | Equinoctial(_)) }
}
