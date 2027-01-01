//! Propagation of mean elements (`DSSTPropagator`).
use crate::errors::{Error, Hipparchus, Orekit};
use super::integrated::{state, with_equations, Arrived, Dynamics, Integrated, Leg};
use super::matrices::{self, Harvester, Wanted};
use super::kept::{path, Kept};
use super::{Path, State, World, no_numbers, no_start, nowhere};
use crate::attitude::Law;
use crate::dsst::{self, averaged, high_enough, made, travel, Averaged, ChangingTerms, Kind, Orbit, Partials, Way};
use crate::frames::Tree;
use crate::math::matrix::Matrix6;
use crate::orbits::Anomaly;
use crate::propagation::observed::Turned;
use crate::propagation::{Failure, Parameter, Scheme, Variables};
use crate::time::Epoch;
use std::sync::{Arc, Mutex};

/// The averaged equations once they are made. What reads the matrices takes the short-period terms from them.
type Shared<'a> = Arc<Mutex<Option<Averaged<'a>>>>;

fn taken<'a>(shared: &Shared<'a>) -> Option<Averaged<'a>> { shared.lock().unwrap_or_else(|e| e.into_inner()).take() }
fn put<'a>(shared: &Shared<'a>, equations: Option<Averaged<'a>>) { *shared.lock().unwrap_or_else(|e| e.into_inner()) = equations; }

/// Mean elements under averaged forces, with states in GCRF. Osculating states on the way get the short-period terms; the state at the end of a propagation is the initial state of the next
/// one and of the kind that is wanted, whatever the first one was. As in Orekit, what the forces have decided about bodies, sunlight and drag at first stays for all propagations.
pub struct Averaging<'a> { forces: dsst::Forces<'a>, steps: Scheme<7>, equations: Shared<'a>,
    /// Which elements the next initial state has, and which ones are wanted. A new state changes neither, so say here what it is if it is another kind.
    pub given: Kind, pub wanted: Kind,
    /// The attraction of the Earth in all forces but that of the centre, and those of the bodies, if these are not what the forces say.
    attractions: Option<(f64, Vec<f64>)> }

impl<'a> Averaging<'a> {
    /// `steps` are those of any integrator; tolerances alone are for the method of Dormand and Prince of order 8.
    pub fn new(forces: dsst::Forces<'a>, steps: impl Into<Scheme<7>>, given: Kind, wanted: Kind) -> Self { Self { forces, steps: steps.into(), equations: Shared::default(), given, wanted, attractions: None } }
    /// With other attractions of the centre and of the bodies, in their order. That of `forces` then counts for all other forces, and for the gravity fields too.
    pub(crate) fn attracted(mut self, mu: f64, bodies: Vec<f64>) -> Self { let others = std::mem::replace(&mut self.forces.mu, mu); Self { attractions: Some((others, bodies)), ..self } }
    /// The equations are made for the first state, if there are none.
    fn make<'p>(&self, equations: &'p mut Option<Averaged<'a>>, date: Epoch, first: &Orbit, mass: f64) -> &'p mut Averaged<'a> {
        if equations.is_none() && let Some((others, bodies)) = &self.attractions {
            let y = first.state(mass);
            let central = dsst::Central { zonal: Some(*others), tesseral: Some(*others), newtonian: Some(self.forces.mu), ..Default::default() };
            *equations = Some(Averaged::with(dsst::Forces { mu: *others, central, ..self.forces }, date, &y).attracted(bodies, date, &y));
        }
        made(equations, self.forces, date, first, mass)
    }
}

impl<'a> Integrated<'a, Averaging<'a>> {
    pub fn mean(world: World<'a>, averaging: Averaging<'a>, law: Law) -> Self { Self::of(world, Tree::GCRF, averaging, law) }
}

const ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);

impl<'a> Dynamics<'a> for Averaging<'a> {
    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or_else(|| Error::from(Orekit::UndefinedOrbit)) }
    fn variables(&self) -> Option<Variables> { Some(ELEMENTS) }

    fn begins(&mut self, from: &State, whole: bool) {
        // Orekit looks for the numbers when it has the mean elements, for which it asks the forces if it was given osculating ones
        if !whole && self.given == Kind::Mean { return; }
        let Some(Ok(first)) = from.orbit().map(Orbit::of) else { return };
        let mut equations = taken(&self.equations);
        self.make(&mut equations, from.date, &first, from.mass);
        put(&self.equations, equations);
    }

    fn converts(&self) -> bool { self.given == Kind::Osculating }

    /// Orekit looks for the matrix in the mean elements, and what the forces decide for these stays.
    fn looks(&mut self, from: &State) -> Result<(), Error> {
        if self.given == Kind::Mean { return Ok(()); }
        let orbit = from.orbit().ok_or(Orekit::UndefinedOrbit)?;
        high_enough(orbit)?;
        let first = Orbit::of(orbit)?;
        let mut equations = taken(&self.equations);
        let mean = averaged(self.make(&mut equations, from.date, &first, from.mass), from.date, orbit, from.mass);
        put(&self.equations, equations);
        mean.map(|_| ())
    }

    fn harvester(&self, wanted: &Wanted) -> Result<Box<dyn Harvester + 'a>, Error> {
        let parameters = wanted.forces()?;
        Ok(Box::new(Averagely { name: wanted.name.as_str().into(), names: wanted.names(), parameters, osculating: self.wanted == Kind::Osculating, forces: self.forces, equations: self.equations.clone(), terms: None, reference: Reference::None }))
    }

    /// By equinoctial elements, which never keep a satellite exactly above a pole. Mean ones that are still to be found are not far from the osculating ones.
    fn first(&self, from: &State) -> Result<Path, Error> {
        if self.converts() && let Some(orbit) = from.orbit() { high_enough(orbit)?; }
        from.orbit().ok_or_else(|| Error::from(Orekit::UndefinedOrbit)).and_then(Orbit::of).and_then(|o| path(Some((ELEMENTS, self.forces.mu)), &o.state(from.mass), None)).or_else(|_| from.path.without_rates())
    }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
        let about = Some((ELEMENTS, self.forces.mu));
        let see = |date: Epoch, y: &dsst::State, slope: &dsst::State, turned: Turned, beside: [&[f64]; 2]| {
            // without an orbit or its short-period terms there is no state, and what detectors see has a law that does not turn: it stays (F465)
            if y[0].is_nan() {
                common.still.set(turned != Turned::Whole);
                return Err(nowhere(date));
            }
            state(common, about, date, y, slope, turned, beside)
        };
        let osculating = [self.given, self.wanted].map(|k| k == Kind::Osculating);
        let mut equations = taken(&self.equations);
        let gone = with_equations(common, about, &from, false, |freight, parameters| {
            if parameters.is_some_and(|p| !self.forces.have_derivatives(p)) { return Err(Failure::NoDerivatives.into()); }
            let way = Way { forces: self.forces, averaged: &mut equations, from: from.date, target, steps: &self.steps, osculating, keep, parameters };
            travel(way, from.orbit().ok_or(Orekit::UndefinedOrbit)?, from.mass, freight, &see, handler, watch)
        });
        put(&self.equations, equations);
        let (t, last, all, landed) = gone?;
        Ok((last, all.map(|(r, short)| Kept::new(from.date, t, target, about, r, short).steady().with(landed))))
    }

    fn arrived(&mut self) { self.given = self.wanted; }
}

/// The matrices of mean elements, with those of the short-period terms added if states are osculating (`DSSTHarvester`).
struct Averagely<'a> { name: Arc<str>, names: Vec<String>, parameters: Vec<Parameter>, osculating: bool, forces: dsst::Forces<'a>, equations: Shared<'a>, 
    /// The short-period terms and, if there are any, from when on they are known.
    terms: Option<(Option<Epoch>, ChangingTerms<'a>)>, reference: Reference }

/// What the matrices take from the short-period terms.
enum Reference { /// No state was given.
    None, /// The terms were not known for it. Orekit then adds nothing for the state, and cannot add up the columns.
    Unknown,
    /// Those of some forces alone, and whether columns can be added up all the same.
    Part(Partials, bool), At(Partials) }

impl Averagely<'_> {
    /// The elements as the orbit itself gives them, whatever its variables.
    fn mean(state: &State) -> Result<dsst::State, Error> {
        let orbit = state.orbit().ok_or(Orekit::UndefinedOrbit)?;
        let [a, ex, ey, hx, hy, _, mass] = Orbit::of(orbit)?.state(state.mass);
        Ok([a, ex, ey, hx, hy, orbit.mean_longitude()?, mass])
    }
}

impl Harvester for Averagely<'_> {
    fn name(&self) -> &str { &self.name }
    fn names(&self) -> Vec<String> { self.names.clone() }

    fn renew(&mut self, mean: &State) -> Result<(), Error> {
        if !self.osculating { return Ok(()); }
        let first = Orbit::of(mean.orbit().ok_or(Orekit::UndefinedOrbit)?)?;
        let mut equations = self.equations.lock().unwrap_or_else(|e| e.into_inner());
        // even before the first propagation this decides how many terms count for other bodies
        let equations = made(&mut equations, self.forces, mean.date, &first, mean.mass);
        let here = Self::mean(mean)?;
        self.terms = None;
        equations.restart(mean.date, &here, true)?;
        self.terms = Some((equations.is_periodic().then_some(mean.date), equations.changing_terms(mean.date, &here, &self.parameters)));
        Ok(())
    }

    fn refer_to(&mut self, mean: &State) -> Result<(), Error> {
        self.reference = Reference::Unknown;
        let here = Self::mean(mean)?;
        let (new, whole) = match &self.terms {
            Some((start, _)) if start.is_some_and(|start| mean.date < start) => return Err(Hipparchus::EmptyInterpolationSample.into()),
            Some((_, terms)) => {
                // Orekit takes the terms by the Earth's gravity for the pairs in use now, which another orbit may have changed since (F405)
                let now = self.equations.lock().unwrap_or_else(|e| e.into_inner()).as_ref().and_then(Averaged::angles);
                terms.partials_for(mean.date, &here, now.as_deref())
            }
            None => (Partials::nothing(self.parameters.len(), 0.0), true),
        };
        if new.elements[0][0].is_nan() { return Err(nowhere(mean.date)); }
        if !whole {
            // the forces before that one know the attraction of the central body alone
            let columns = self.forces.zonal.is_some() && self.parameters.iter().all(|p| *p == Parameter::CentralAttraction);
            self.reference = Reference::Part(new, columns);
            return Err(nowhere(mean.date));
        }
        self.reference = Reference::At(new);
        Ok(())
    }

    /// As in Orekit the sum of both, though the terms change with the mean elements at their date and not with those at the start.
    fn matrix(&self, state: &State) -> Result<Option<Matrix6>, Error> {
        let Some(mut all) = matrices::stored(state, &self.name)? else { return if self.osculating { Err(no_numbers(&self.name)) } else { Ok(None) } };
        if let (true, Reference::At(own) | Reference::Part(own, _)) = (self.osculating, &self.reference) { for (s, t) in all.as_flattened_mut().iter_mut().zip(own.elements.as_flattened()) { *s += t; } }
        Ok(Some(all))
    }

    fn columns(&self, state: &State) -> Result<Option<Vec<[f64; 6]>>, Error> {
        if self.names.is_empty() { return Ok(None); }
        // unlike those of numerical propagation Orekit takes no longer ones
        let only = |name: &String| if state.data.get(name).is_some_and(|c| c.len() > 6) { Err(no_numbers(name)) } else { matrices::column(state, name) };
        let mut all: Vec<[f64; 6]> = self.names.iter().map(only).collect::<Result<_, _>>()?;
        if self.osculating {
            let (Reference::At(own) | Reference::Part(own, true)) = &self.reference else { return Err(no_start()) };
            for (s, t) in all.as_flattened_mut().iter_mut().zip(own.parameters.as_flattened()) { *s += t; }
        }
        Ok(Some(all))
    }
}
