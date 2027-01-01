//! Propagators that integrate: the counterpart of `AbstractIntegratedPropagator`.
use crate::errors::{Error, Orekit};
use crate::analytical::flight::no_matrices;
use super::common::Common;
use super::equations::{numbers as beside, parameters, Companion, Company, Equations};
use super::kept::{path, Kept};
use super::matrices::{column_by_place, matrix_by_place, By, Column, Harvester, Numerically, Wanted};
use super::{Along, Analytical, Bounded, Path, Propagator, Provided, State, StepHandler, Watch, World, no_way};
use crate::attitude::{Attitude, Guidance, Law, Motion, Target, Yaw};
use crate::ellipsoid::Ellipsoid;
use crate::lof::Axes;
use crate::events::{Fleet, Scene};
use crate::frames::{Frame, Tree};
use crate::math::matrix::{Matrix6, IDENTITY};
use crate::math::Rotation;
use crate::propagation::observed::{numbers, travel, Beside, Freight, Turned};
use crate::propagation::Parameter;
use crate::propagation::{Failure, Forces, Free, Maneuvers, Scheme, Variables};
use crate::time::{Epoch, TimeOffset};
use std::sync::Arc;

/// One propagation of [`Dynamics`], from a state to a date.
pub struct Leg<'x, 'a, 'h> { pub(super) common: &'x Common<'a>, pub from: State, pub target: Epoch, pub steps: Option<&'x mut (dyn StepHandler + 'h)>, pub(crate) watch: Option<&'x mut Watch<'h>>, pub keep: bool,
    /// Whether this only leads to the start of a propagation. Detectors do not look then, and impulses rest.
    pub ahead: bool }

/// Where a [`Leg`] ended, and all of it if that is wanted.
pub type Arrived<'a> = (State, Option<Kept<'a>>);

/// For an integration that would have to start at an infinite date. Orekit sets out for it, and fails on the way.
pub(crate) fn without_end() -> Error { Error::refused("an integration that first goes to a date without end; Orekit sets out for it") }

/// How a satellite moves under forces, for [`Integrated`].
pub trait Dynamics<'a>: Send {
    /// Whether this is Orekit's `NumericalPropagator`: its forces see an attitude without its rate, and its states have the rate of the mass.
    const NUMERICAL: bool = false;
    /// Whether a motion can start with this state.
    fn accepts(&self, state: &State) -> Result<(), Error>;
    /// What the forces decide about the first state from which a motion is tried, even if the law of the propagator then fails.
    /// `whole` if that state has all numbers that are integrated.
    fn begins(&mut self, _from: &State, _whole: bool) {}
    /// Whether it first looks for other elements, for which Orekit asks the law, and for the numbers beside the motion after that.
    fn converts(&self) -> bool { false }
    /// Where the satellite is at first, as the law sees it.
    fn first(&self, from: &State) -> Result<Path, Error> { from.path.without_rates() }
    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error>;
    /// What is told of the state after a propagation to a date from wherever the satellite is.
    fn told(&self, _world: World<'a>, state: State) -> Result<State, Error> { Ok(state) }
    /// In which variables it integrates, or in none for a motion without a central body.
    fn variables(&self) -> Option<Variables> { None }
    /// What happens before each propagation with matrices, even one that ends where it begins.
    fn looks(&mut self, _from: &State) -> Result<(), Error> { Ok(()) }
    /// Makes what reads the matrices of this motion.
    fn harvester(&self, _wanted: &Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Err(no_matrices()) }
    /// The first matrix, or a column, as it is integrated.
    fn first_matrix(&self, _from: &State, first: &Matrix6) -> Result<Matrix6, Error> { Ok(*first) }
    fn first_column(&self, _from: &State, first: &[f64; 6]) -> Result<[f64; 6], Error> { Ok(*first) }
    /// The state where the last one ended is the initial state from now on.
    fn arrived(&mut self) {}
}

/// A propagator that integrates. It starts without a state, and after a propagation it goes on from the end of that.
pub struct Integrated<'a, D> {
    common: Common<'a>,
    dynamics: D,
    /// Whether propagations begin at the same initial state again and again (`setResetAtEnd(false)`).
    pub stays: bool,
    kept: Option<Kept<'a>>,
}

impl<'a, D: Dynamics<'a>> Integrated<'a, D> {
    /// In the frame of its motion.
    pub(crate) fn of(world: World<'a>, frame: Frame, dynamics: D, law: Law) -> Self {
        let mut common = Common::new(world, frame, law);
        common.mass_rates = D::NUMERICAL;
        Self { common, dynamics, stays: false, kept: None }
    }
    pub fn dynamics(&self) -> &D { &self.dynamics }
    pub fn dynamics_mut(&mut self) -> &mut D { &mut self.dynamics }

    /// Integrates the matrices that are wanted from now on, and puts the first ones into the initial state unless it has them already.
    fn prepare(&mut self) -> Result<(), Error> {
        let Some(wanted) = self.common.wanted.clone() else { return Ok(()) };
        let matrix: Arc<str> = wanted.name.as_str().into();
        if !self.common.integrated.iter().any(|e| matches!(e, Companion::Matrix(name) if *name == matrix)) { self.common.integrate(Companion::Matrix(matrix.clone()))?; }
        let mut first = self.common.initial()?;
        self.dynamics.looks(&first)?;
        if first.data.get(&matrix).is_none() {
            let new = self.dynamics.first_matrix(&first, wanted.first.as_ref().unwrap_or(&IDENTITY))?;
            first.data.put(matrix.clone(), new.as_flattened());
            self.common.set(first);
        }
        for Column { name, by, first } in &wanted.columns {
            let By::Force(parameter) = by else { return Err(no_matrices()) };
            let name: Arc<str> = name.as_str().into();
            if !self.common.integrated.iter().any(|e| matches!(e, Companion::Column { name: other, .. } if *other == name)) {
                self.common.integrate(Companion::Column { name: name.clone(), parameter: *parameter })?;
            }
            let mut state = self.common.initial()?;
            if state.data.get(&name).is_some() { continue; }
            let new = self.dynamics.first_column(&state, &first.unwrap_or_default())?;
            state.data.put(name, new);
            self.common.set(state);
        }
        Ok(())
    }

    fn leg(&mut self, target: Epoch, along: Along, ahead: bool) -> Result<State, Error> {
        let Along { steps, events, keep } = along;
        self.common.begin();
        let from = self.common.initial()?;
        let changed = |s: &State| self.common.change(s);
        // for as long as the detectors are at work
        let steps = steps.map(|handler| handler as &mut dyn StepHandler);
        let mut watch = events.map(|e| Watch::new(e.lent(), &self.common, &from, target > from.date)).transpose()?.map(|w| w.telling(&changed));
        if from.date == target {
            // the detectors hear only of the end
            if let Some(watch) = &mut watch { watch.finish(&from)?; }
            return Ok(from);
        }
        if from.mass <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [from.mass.into()])); }
        let numbers = beside(&self.common.integrated, &from);
        self.dynamics.begins(&from, numbers.is_ok());
        if !self.dynamics.converts() { numbers.as_ref().map_err(Error::clone)?; }
        // the law must turn the satellite from the first moment on, even if nothing else asks how
        let path = self.dynamics.first(&from)?;
        if self.common.still.get() { self.common.rotation_alone(from.date, path)?; } else { self.common.attitude_alone(from.date, path)?; }
        if numbers.is_err() { self.dynamics.looks(&from)?; }
        numbers?;
        self.common.fault.take();
        let gone = self.dynamics.go(Leg { common: &self.common, from, target, steps, watch: watch.as_mut(), keep, ahead });
        if let (true, Some(why @ (Failure::Singular | Failure::NoAttitude | Failure::NoForce | Failure::Because(_)))) = (D::NUMERICAL, self.common.fault.take()) { self.common.still.set(why != Failure::NoForce); }
        let (end, kept) = gone?;
        self.kept = kept;
        let heard = watch.map_or(Ok(()), |mut w| w.finish(&end));
        if ahead || !self.stays {
            self.common.set(end.clone());
            self.dynamics.arrived();
        }
        heard?;
        Ok(end)
    }
}

impl<'a, D: Dynamics<'a>> Propagator<'a> for Integrated<'a, D> {
    fn world(&self) -> World<'a> { self.common.world }
    fn frame(&self) -> Frame { self.common.frame }
    fn law(&self) -> &Law { &self.common.law }
    fn set_law(&mut self, law: Law) { self.common.law = law; self.common.still.set(false); }
    fn initial(&self) -> Result<State, Error> { self.common.initial() }
    fn start(&self) -> Option<Epoch> { self.common.start }
    fn provided(&self) -> &[Provided<'a>] { &self.common.provided }
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> { if let Provided::Change(_) = new { Err(Error::refused("the states of an integration cannot be changed on the way")) } else { self.common.provide(new) } }
    fn withdraw(&mut self, name: &str) { self.common.provided.retain(|p| p.name() != name); }
    fn integrate(&mut self, new: Arc<dyn Equations + 'a>) -> Result<(), Error> { self.common.integrate(Companion::Own(new)) }
    fn integrated(&self) -> Vec<(&str, usize)> { self.common.integrated.iter().map(|e| (e.name(), e.dimension())).collect() }
    fn matrices(&mut self, wanted: Wanted) -> Result<Box<dyn Harvester + 'a>, Error> {
        let wanted = wanted.sorted();
        wanted.forces()?;
        let harvester = self.dynamics.harvester(&wanted)?;
        self.common.wanted = Some(Arc::new(wanted));
        Ok(harvester)
    }

    fn reset(&mut self, state: &State) -> Result<(), Error> {
        self.common.accepts(state)?;
        self.dynamics.accepts(state)?;
        self.common.set(state.clone());
        Ok(())
    }

    /// First goes to the start, without company, and that is the initial state then. There is nothing to see if both dates are that of the initial state.
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error> {
        // the way before is forgotten, whatever comes of this one
        self.kept = None;
        self.common.initial()?;
        self.prepare()?;
        self.common.announce(target)?;
        let first = self.common.initial()?.date;
        if [TimeOffset::NEG_INFINITY, TimeOffset::POS_INFINITY].contains(&start.0) {
            // which is noticed once the equations have begun
            if self.common.integrated.is_empty() { self.common.begin(); } else { self.leg(start, Along::default(), true)?; }
            return Err(without_end());
        }
        if first != start { self.leg(start, Along::default(), true)?; }
        self.leg(target, along, false)
    }

    fn go(&mut self, target: Epoch, along: Along) -> Result<State, Error> {
        let start = self.start().ok_or_else(|| self.common.no_start())?;
        let end = self.run(start, target, along)?;
        self.dynamics.told(self.common.world, end)
    }

    fn numbering(&mut self) -> Option<super::Numbering<'a>> {
        // matrices join what is integrated only now; what goes wrong there goes wrong again in the propagation
        let _ = self.prepare();
        let (variables, integrated) = (self.dynamics.variables(), self.common.integrated.clone());
        Some(Box::new(move |state| {
            let mut y = numbers(state, variables).ok()?.to_vec();
            // without a central body, and for the mass, Orekit gives no rates
            let mut slope = vec![0.0; 7];
            if let Some(variables) = variables {
                let orbit = state.orbit()?.convert(variables).ok()?;
                slope[..6].copy_from_slice(&orbit.rates);
                if let Some(kind) = variables.angle() { slope[5] = orbit.angle(kind).ok()?.1; }
            }
            y.extend(beside(&integrated, state).ok()?);
            for e in &integrated { slope.extend(state.rates.get(e.name())?); }
            Some([y, slope])
        }))
    }

    /// As in Orekit, all but the way is that of the moment when this is asked: the law, what is computed, and also the numbers of the initial state, though that is another one than before the propagation (F400).
    fn ephemeris(&self) -> Result<Box<dyn Bounded<'a> + 'a>, Error> {
        let kept = self.kept.clone().ok_or_else(no_way)?;
        Ok(Box::new(Analytical::kept(&self.common, kept, &self.common.initial()?.data)?))
    }
}

/// The state that goes with what is integrated, also beside the motion.
pub(super) fn state(common: &Common, about: Option<(Variables, f64)>, date: Epoch, y: &[f64; 7], slope: &[f64; 7], turned: Turned, beside: [&[f64]; 2]) -> Result<State, Error> {
    let state = alone(common, about, date, y, Some(slope), turned);
    common.still.set(state.is_err() && turned != Turned::Whole);
    let state = state?;
    // detectors do not look at more numbers
    if turned == Turned::Whole { common.whole(state, beside) } else { Ok(state) }
}

/// Farther away than this (m) the derivatives of an orbit can overflow or vanish.
const FAR: f64 = 1.0e30;

/// With an equinoctial element of the plane larger than this, a step far too long for the motion, they can depend on each other.
const TILTED: f64 = 1.0e6;

/// The same without any further numbers, and without rates where these are not known.
pub(super) fn alone(common: &Common, about: Option<(Variables, f64)>, date: Epoch, y: &[f64; 7], slope: Option<&[f64; 7]>, turned: Turned) -> Result<State, Error> {
    if y[6] <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [y[6].into()])); }
    let path = path(about, y, slope)?;
    let attitude = match turned { Turned::Whole => common.attitude_alone(date, path)?, Turned::Still => Motion::still(common.rotation_alone(date, path)?), Turned::Not => {
            // Orekit asks the law all the same, which can fail that far away or tilted because there is no acceleration for such an orbit
            let tilted = matches!(about, Some((Variables::Equinoctial(_), _))) && (y[3].abs() > TILTED || y[4].abs() > TILTED);
            if path.position().norm_sq() > FAR * FAR || tilted { common.rotation_alone(date, path)?; }
            Motion::still(Rotation::IDENTITY)
        }
    };
    Ok(State { mass_rate: slope.filter(|_| common.mass_rates).map_or(0.0, |s| s[6]), ..State::new(date, common.frame, path, attitude, y[6]) })
}

/// Integrates with the equations of a propagator beside the motion, if it has some, from a state. `about` is what is integrated.
pub(super) fn with_equations<T>(common: &Common, about: Option<(Variables, f64)>, from: &State, still: bool, integrate: impl FnOnce(Option<Freight>, Option<&[Parameter]>) -> Result<T, Error>) -> Result<T, Error> {
    if common.integrated.is_empty() { return integrate(None, None); }
    let start = from.date;
    let see = |t: f64, y: &[f64; 7], slope: Option<&[f64; 7]>, turned: Turned| alone(common, about, start.shifted(t), y, slope, turned);
    let parameters = parameters(&common.integrated);
    let matrices = common.integrated.iter().any(|e| matches!(e, Companion::Matrix(_)));
    integrate(Some(Freight { x: beside(&common.integrated, from)?, load: &mut Company { common, start, see: &see, parameters: &parameters, still } }), matrices.then_some(&*parameters))
}

/// Goes along a leg by numerical integration.
fn integrate<'a>(leg: Leg<'_, 'a, '_>, forces: &Forces, free: Option<&Free>, about: Option<(Variables, f64)>, y: &[f64; 7], steps: &Scheme<7>, laws: Option<(&Guidance, &Scene)>) -> Result<Arrived<'a>, Error> {
    let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
    let (start, end) = (from.date, target.since(from.date));
    let show = |t: f64, y: &[f64; 7], slope: &[f64; 7], turned: Turned, beside: [&[f64]; 2]| state(common, about, start.shifted(t), y, slope, turned, beside);
    let unasked = |date, elements| common.fails_nowhere(date, about, elements);
    let (done, recording, landed) = with_equations(common, about, &from, true, |freight, parameters|
        travel(forces, free, about.map_or(Variables::Cartesian, |a| a.0), start, y, end, steps, Beside { laws, unasked: &unasked, show: &show, handler, watch, keep, freight, fault: &common.fault, parameters }))?;
    let last = state(common, about, if done.t == end { target } else { start.shifted(done.t) }, &done.y, &done.slope, Turned::Whole, landed.x())?;
    Ok((last, recording.map(|r| Kept::new(start, done.t, target, about, r, None).with(landed))))
}

/// Numerical propagation about a central body (`NumericalPropagator`), with states in GCRF. The attraction of the central body is that of the forces, whatever orbits say. The attitude law
/// of the propagator also turns the satellite for all forces that depend on that, instead of what comes with them.
pub struct Numerical<'a> { pub forces: Forces<'a>, pub variables: Variables, pub steps: Scheme<7> }

impl<'a> Integrated<'a, Numerical<'a>> {
    /// `steps` are those of any integrator; tolerances alone are for the method of Dormand and Prince of order 8.
    pub fn numerical(world: World<'a>, forces: Forces<'a>, variables: Variables, steps: impl Into<Scheme<7>>, law: Law) -> Self { Self::of(world, Tree::GCRF, Numerical { forces, variables, steps: steps.into() }, law) }
}

/// What a numerical propagator says of its start and its matrices, whoever owns its forces.
impl<'a> Numerical<'a> {
    /// By the elements that are integrated: only Cartesian ones keep a satellite exactly above a pole.
    pub(crate) fn first_of(about: (Variables, f64), from: &State) -> Result<Path, Error> {
        numbers(from, Some(about.0)).and_then(|y| path(Some(about), &y, None)).or_else(|_| from.path.without_rates())
    }
    pub(crate) fn harvester_of(variables: Variables, wanted: &Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Ok(Box::new(Numerically { name: wanted.name.as_str().into(), names: wanted.names(), variables: Some(variables) })) }
    pub(crate) fn first_matrix_of(variables: Variables, from: &State, first: &Matrix6) -> Result<Matrix6, Error> { matrix_by_place(from, Some(variables), first) }
    pub(crate) fn first_column_of(variables: Variables, from: &State, first: &[f64; 6]) -> Result<[f64; 6], Error> { column_by_place(from, Some(variables), first) }
}

impl<'a> Dynamics<'a> for Numerical<'a> {
    const NUMERICAL: bool = true;

    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or_else(|| Orekit::UndefinedOrbit.into()) }

    fn harvester(&self, wanted: &Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Self::harvester_of(self.variables, wanted) }
    fn variables(&self) -> Option<Variables> { Some(self.variables) }
    fn first_matrix(&self, from: &State, first: &Matrix6) -> Result<Matrix6, Error> { Self::first_matrix_of(self.variables, from, first) }
    fn first_column(&self, from: &State, first: &[f64; 6]) -> Result<[f64; 6], Error> { Self::first_column_of(self.variables, from, first) }

    fn first(&self, from: &State) -> Result<Path, Error> { Self::first_of((self.variables, self.forces.mu), from) }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> { leg.by(&self.forces, self.variables, &self.steps) }
}

impl<'a> Leg<'_, 'a, '_> {
    /// Goes along under these forces about a central body.
    pub(crate) fn by(self, forces: &Forces, variables: Variables, steps: &Scheme<7>) -> Result<Arrived<'a>, Error> {
        let leg = self;
        let (common, from) = (leg.common, leg.from.clone());
        let y = numbers(&from, Some(variables))?;
        // the law also has a say where forces look at it, and where it changes to another one by itself
        let matters = matches!(common.law, Law::Joined(_)) || forces.more.is_some_and(|m| m.oriented() || m.burns()) || forces.maneuvers.is_some_and(|m| m.follow_the_satellite() || m.impulses.iter().any(|i| i.own));
        // Orekit then differentiates the law, which is known for those that come with the forces alone
        let matrices = common.integrated.iter().any(|e| matches!(e, Companion::Matrix(_)));
        if matters && matrices && !follows(&common.law, forces) { return Err(Failure::NoDerivatives.into()); }
        let plan = if matters { Some(Guidance::new(vec![common.law.clone()], 0, Vec::new())?) } else { None };
        let still = forces.maneuvers.filter(|m| leg.ahead && !m.impulses.is_empty()).map(|m| Maneuvers { impulses: Vec::new(), ..m.clone() });
        let forces = &Forces { maneuvers: still.as_ref().or(forces.maneuvers), ..*forces };
        let own = Scene { earth: common.world.earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: common.world.ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
        integrate(leg, forces, None, Some((variables, forces.mu)), &y, steps, plan.as_ref().map(|plan| (plan, forces.more.map_or(&own, |m| &m.scene))))
    }
}

/// Whether what comes with the forces turns the satellite as a law does, for all forces that ask how.
fn follows(law: &Law, forces: &Forces) -> bool {
    // two of the axes have two names
    let named = |axes: Axes| match axes { Axes::Lvlh => Axes::Qsw, Axes::Vvlh => Axes::LvlhCcsds, one => one };
    let same = |of: &Attitude| match (law, of) { (Law::Fixed(a), Attitude::Fixed(b)) => a == b, (Law::Local(a, by), Attitude::Local(b, other)) => named(a.axes) == named(b.axes) && by == other,
        (Law::Towards(Target::Nadir(a), Yaw::Free), Attitude::Nadir(b)) | (Law::Towards(Target::Centre(a), Yaw::Free), Attitude::Centre(b)) => a == b, _ => false };
    forces.more.is_none_or(|m| m.guidance.is_none() && same(&m.scene.attitude)) && forces.maneuvers.is_none_or(|m| m.burns.iter().map(|b| (&b.attitude, b.own)).chain(m.impulses.iter().map(|i| (&i.attitude, i.own))).all(|(a, own)| a.as_ref().is_some_and(|law| !own || same(law))))
}

/// Motion without a central body, or in the frame of any body (`NumericalPropagator` without an orbit type). Forces turn the satellite as they say themselves, so what they say must be
/// the law of the propagator.
pub struct Coasting<'a> { pub free: Free<'a>, pub steps: Scheme<7> }

impl<'a> Integrated<'a, Coasting<'a>> {
    /// `frame` is the one in which the motion is described.
    pub fn free(world: World<'a>, frame: Frame, free: Free<'a>, steps: impl Into<Scheme<7>>, law: Law) -> Self { Self::of(world, frame, Coasting { free, steps: steps.into() }, law) }
}

impl<'a> Dynamics<'a> for Coasting<'a> {
    const NUMERICAL: bool = true;

    fn accepts(&self, state: &State) -> Result<(), Error> { match state.path { Path::Free(_) => Ok(()), Path::Orbit(_) => Err(Orekit::UndefinedOrbit.into()) } }

    fn harvester(&self, wanted: &Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Ok(Box::new(Numerically { name: wanted.name.as_str().into(), names: wanted.names(), variables: None })) }
    fn first_column(&self, from: &State, first: &[f64; 6]) -> Result<[f64; 6], Error> { column_by_place(from, None, first) }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let y = leg.from.row();
        // the plane is a detector, which does not look on the way to the start
        let stop = self.free.stop.take_if(|_| leg.ahead);
        let done = integrate(leg, self.free.others(), Some(&self.free), None, &y, &self.steps, None);
        self.free.stop = self.free.stop.or(stop);
        done
    }
}
