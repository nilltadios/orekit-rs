//! Propagation of mean elements (`DSSTPropagator`).
use super::integrated::{state, Arrived, Dynamics, Integrated, Leg};
use super::kept::Kept;
use super::{Error, State, World};
use crate::attitude::Law;
use crate::dsst::{self, made, travel, Averaged, Kind, Orbit, Way};
use crate::frames::Tree;
use crate::orbits::Anomaly;
use crate::propagation::observed::Turned;
use crate::propagation::{Scheme, Variables};
use crate::time::Epoch;

/// Mean elements under averaged forces, with states in GCRF. Osculating states on the way get the short-period terms; the state at the end of a propagation is the initial state of the next
/// one and of the kind that is wanted, whatever the first one was. As in Orekit, what the forces have decided about bodies, sunlight and drag at first stays for all propagations.
pub struct Averaging<'a> { forces: dsst::Forces<'a>, steps: Scheme<7>, equations: Option<Averaged<'a>>,
    /// Which elements the next initial state has, and which ones are wanted. A new state changes neither, so say here what it is if it is another kind.
    pub given: Kind, pub wanted: Kind,
    /// The attraction of the Earth in all forces but that of the centre, and those of the bodies, if these are not what the forces say.
    attractions: Option<(f64, Vec<f64>)> }

impl<'a> Averaging<'a> {
    /// `steps` are those of any integrator; tolerances alone are for the method of Dormand and Prince of order 8.
    pub fn new(forces: dsst::Forces<'a>, steps: impl Into<Scheme<7>>, given: Kind, wanted: Kind) -> Self { Self { forces, steps: steps.into(), equations: None, given, wanted, attractions: None } }
    /// With other attractions of the centre and of the bodies, in their order. That of `forces` then counts for all other forces, and for the gravity fields too.
    pub(crate) fn attracted(mut self, mu: f64, bodies: Vec<f64>) -> Self { let others = std::mem::replace(&mut self.forces.mu, mu); Self { attractions: Some((others, bodies)), ..self } }
}

impl<'a> Integrated<'a, Averaging<'a>> {
    pub fn mean(world: World<'a>, averaging: Averaging<'a>, law: Law) -> Self { Self::of(world, Tree::GCRF, averaging, law) }
}

const ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);

impl<'a> Dynamics<'a> for Averaging<'a> {
    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or(Error::Path) }

    fn begins(&mut self, from: &State) {
        let Some(first) = from.orbit().and_then(Orbit::of) else { return };
        if self.equations.is_none() && let Some((others, bodies)) = &self.attractions {
            let y = first.state(from.mass);
            let central = dsst::Central { zonal: Some(*others), tesseral: Some(*others), newtonian: Some(self.forces.mu), ..Default::default() };
            self.equations = Some(Averaged::with(dsst::Forces { mu: *others, central, ..self.forces }, from.date, &y).attracted(bodies, from.date, &y));
        }
        made(&mut self.equations, self.forces, from.date, &first, from.mass);
    }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
        let about = Some((ELEMENTS, self.forces.mu));
        let see = |date: Epoch, y: &dsst::State, slope: &dsst::State, turned: Turned| {
            // methods that remember steps make up a rate of the mass
            let mut slope = *slope;
            slope[6] = 0.0;
            state(common, about, date, y, &slope, turned)
        };
        let osculating = [self.given, self.wanted].map(|k| k == Kind::Osculating);
        let way = Way { forces: self.forces, averaged: &mut self.equations, from: from.date, target, steps: &self.steps, osculating, keep };
        let (t, last, all) = travel(way, from.orbit().ok_or(Error::Path)?, from.mass, &see, handler, watch)?;
        Ok((last, all.map(|(r, short)| Kept::new(from.date, t, target, about, r, short).steady())))
    }

    fn arrived(&mut self) { self.given = self.wanted; }
}
