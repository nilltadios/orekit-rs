//! Propagation of mean elements (`DSSTPropagator`).
use super::integrated::{state, with_equations, Arrived, Dynamics, Integrated, Leg};
use super::kept::Kept;
use super::{Error, State, World};
use crate::attitude::Law;
use crate::dsst::{self, made, travel, Averaged, Kind, Orbit, Way};
use crate::frames::Tree;
use crate::orbits::Anomaly;
use crate::propagation::observed::Turned;
use crate::propagation::{Steps, Variables};
use crate::time::Epoch;

/// Mean elements under averaged forces, with states in GCRF. Osculating states on the way get the short-period terms; the state at the end of a propagation is the initial state of the next
/// one and of the kind that is wanted, whatever the first one was. As in Orekit, what the forces have decided about bodies, sunlight and drag at first stays for all propagations.
pub struct Averaging<'a> { forces: dsst::Forces<'a>, steps: Steps<7>, equations: Option<Averaged<'a>>,
    /// Which elements the next initial state has, and which ones are wanted. A new state changes neither, so say here what it is if it is another kind.
    pub given: Kind, pub wanted: Kind }

impl<'a> Averaging<'a> {
    pub fn new(forces: dsst::Forces<'a>, steps: Steps<7>, given: Kind, wanted: Kind) -> Self { Self { forces, steps, equations: None, given, wanted } }
}

impl<'a> Integrated<'a, Averaging<'a>> {
    pub fn mean(world: World<'a>, averaging: Averaging<'a>, law: Law) -> Self { Self::of(world, Tree::GCRF, averaging, law) }
}

const ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);

impl<'a> Dynamics<'a> for Averaging<'a> {
    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or(Error::Path) }

    fn begins(&mut self, from: &State) { if let Some(first) = from.orbit().and_then(Orbit::of) { made(&mut self.equations, self.forces, from.date, &first, from.mass); } }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
        let about = Some((ELEMENTS, self.forces.mu));
        let see = |date: Epoch, y: &dsst::State, slope: &dsst::State, turned: Turned, beside: [&[f64]; 2]| state(common, about, date, y, slope, turned, beside);
        let osculating = [self.given, self.wanted].map(|k| k == Kind::Osculating);
        let way = Way { forces: self.forces, averaged: &mut self.equations, from: from.date, target, steps: &self.steps, osculating, keep };
        let (t, last, all, landed) = with_equations(common, about, &from, |freight| travel(way, from.orbit().ok_or(Error::Path)?, from.mass, freight, &see, handler, watch))?;
        Ok((last, all.map(|(r, short)| Kept::new(from.date, t, target, about, r, short).with(landed))))
    }

    fn arrived(&mut self) { self.given = self.wanted; }
}
