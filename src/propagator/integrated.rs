//! Propagators that integrate: the counterpart of `AbstractIntegratedPropagator`.
use super::common::Common;
use super::equations::{numbers as beside, Company, Equations};
use super::kept::{path, Kept};
use super::{Along, Analytical, Bounded, Error, Path, Propagator, Provided, State, StepHandler, Watch, World};
use crate::attitude::{Attitude, Guidance, Law, Motion};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Fleet, Scene};
use crate::frames::{Frame, Tree};
use crate::math::Rotation;
use crate::propagation::observed::{numbers, travel, Beside, Freight, Turned};
use crate::propagation::{Forces, Free, Maneuvers, Steps, Variables};
use crate::time::{Epoch, TimeOffset};
use std::sync::Arc;

/// One propagation of [`Dynamics`], from a state to a date.
pub struct Leg<'x, 'a, 'h> { pub(super) common: &'x Common<'a>, pub from: State, pub target: Epoch, pub steps: Option<&'x mut (dyn StepHandler + 'h)>, pub(crate) watch: Option<&'x mut Watch<'h>>, pub keep: bool,
    /// Whether this only leads to the start of a propagation. Detectors do not look then, and impulses rest.
    pub ahead: bool }

/// Where a [`Leg`] ended, and all of it if that is wanted.
pub type Arrived<'a> = (State, Option<Kept<'a>>);

/// How a satellite moves under forces, for [`Integrated`].
pub trait Dynamics<'a>: Send {
    /// Whether a motion can start with this state.
    fn accepts(&self, state: &State) -> Result<(), Error>;
    /// What the forces decide about the first state from which a motion is tried, even if the law of the propagator then fails.
    fn begins(&mut self, _from: &State) {}
    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error>;
    /// What is told of the state after a propagation to a date from wherever the satellite is.
    fn told(&self, _world: World<'a>, state: State) -> Result<State, Error> { Ok(state) }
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
    pub(super) fn of(world: World<'a>, frame: Frame, dynamics: D, law: Law) -> Self { Self { common: Common::new(world, frame, law), dynamics, stays: false, kept: None } }
    pub fn dynamics(&self) -> &D { &self.dynamics }
    pub fn dynamics_mut(&mut self) -> &mut D { &mut self.dynamics }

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
        if from.mass <= 0.0 { return Err(Error::Mass(from.mass)); }
        self.dynamics.begins(&from);
        // the law must turn the satellite from the first moment on, even if nothing else asks how
        self.common.attitude_alone(from.date, from.path)?;
        let (end, kept) = self.dynamics.go(Leg { common: &self.common, from, target, steps, watch: watch.as_mut(), keep, ahead })?;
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
    fn set_law(&mut self, law: Law) { self.common.law = law; }
    fn initial(&self) -> Option<State> { self.common.initial().ok() }
    fn start(&self) -> Option<Epoch> { self.common.start }
    fn provided(&self) -> &[Provided<'a>] { &self.common.provided }
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> { if let Provided::Change(_) = new { Err(Error::Change) } else { self.common.provide(new) } }
    fn withdraw(&mut self, name: &str) { self.common.provided.retain(|p| p.name() != name); }
    fn integrate(&mut self, new: Arc<dyn Equations + 'a>) -> Result<(), Error> { self.common.integrate(new) }
    fn integrated(&self) -> &[Arc<dyn Equations + 'a>] { &self.common.integrated }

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
        let first = self.common.initial()?.date;
        self.common.announce(target)?;
        if [TimeOffset::NEG_INFINITY, TimeOffset::POS_INFINITY].contains(&start.0) {
            self.common.begin();
            return Err(Error::Infinite);
        }
        if first != start { self.leg(start, Along::default(), true)?; }
        self.leg(target, along, false)
    }

    fn go(&mut self, target: Epoch, along: Along) -> Result<State, Error> {
        let start = self.start().ok_or(Error::NoState)?;
        let end = self.run(start, target, along)?;
        self.dynamics.told(self.common.world, end)
    }

    /// As in Orekit, all but the way is that of the moment when this is asked: the law, what is computed, and also the numbers of the initial state, though that is another one than before the propagation (NEW-8).
    fn ephemeris(&self) -> Option<Box<dyn Bounded<'a> + 'a>> { Some(Box::new(Analytical::kept(&self.common, self.kept.clone()?, &self.common.initial().ok()?.data).ok()?)) }
}

/// The state that goes with what is integrated, also beside the motion.
pub(super) fn state(common: &Common, about: Option<(Variables, f64)>, date: Epoch, y: &[f64; 7], slope: &[f64; 7], turned: Turned, beside: [&[f64]; 2]) -> Result<State, Error> {
    let state = alone(common, about, date, y, Some(slope), turned)?;
    // detectors do not look at more numbers
    if turned == Turned::Whole { common.whole(state, beside) } else { Ok(state) }
}

/// The same without any further numbers, and without rates where these are not known.
pub(super) fn alone(common: &Common, about: Option<(Variables, f64)>, date: Epoch, y: &[f64; 7], slope: Option<&[f64; 7]>, turned: Turned) -> Result<State, Error> {
    if y[6] <= 0.0 { return Err(Error::Mass(y[6])); }
    let path = path(about, y, slope).ok_or(Error::Model(date))?;
    let attitude = match turned { Turned::Whole => common.attitude_alone(date, path)?, Turned::Still => Motion::still(common.rotation_alone(date, path)?), Turned::Not => Motion::still(Rotation::IDENTITY) };
    Ok(State { mass_rate: slope.map_or(0.0, |s| s[6]), ..State::new(date, common.frame, path, attitude, y[6]) })
}

/// Integrates with the equations of a propagator beside the motion, if it has some, from a state. `about` is what is integrated.
pub(super) fn with_equations<T>(common: &Common, about: Option<(Variables, f64)>, from: &State, integrate: impl FnOnce(Option<Freight>) -> Result<T, Error>) -> Result<T, Error> {
    if common.integrated.is_empty() { return integrate(None); }
    let start = from.date;
    let see = |t: f64, y: &[f64; 7], slope: Option<&[f64; 7]>| alone(common, about, start.shifted(t), y, slope, Turned::Whole);
    integrate(Some(Freight { x: beside(&common.integrated, from)?, load: &mut Company { common, start, see: &see } }))
}

/// Goes along a leg by numerical integration.
fn integrate<'a>(leg: Leg<'_, 'a, '_>, forces: &Forces, free: Option<&Free>, about: Option<(Variables, f64)>, y: &[f64; 7], steps: &Steps<7>, laws: Option<(&Guidance, &Scene)>) -> Result<Arrived<'a>, Error> {
    let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
    let (start, end) = (from.date, target.since(from.date));
    let show = |t: f64, y: &[f64; 7], slope: &[f64; 7], turned: Turned, beside: [&[f64]; 2]| state(common, about, start.shifted(t), y, slope, turned, beside);
    let (done, recording, landed) = with_equations(common, about, &from, |freight|
        travel(forces, free, about.map_or(Variables::Cartesian, |a| a.0), start, y, end, steps, Beside { laws, show: &show, handler, watch, keep, freight }))?;
    let last = state(common, about, if done.t == end { target } else { start.shifted(done.t) }, &done.y, &done.slope, Turned::Whole, landed.x())?;
    Ok((last, recording.map(|r| Kept::new(start, done.t, target, about, r, None).with(landed))))
}

/// Numerical propagation about a central body (`NumericalPropagator`), with states in GCRF. The attraction of the central body is that of the forces, whatever orbits say. The attitude law
/// of the propagator also turns the satellite for all forces that depend on that, instead of what comes with them.
pub struct Numerical<'a> { pub forces: Forces<'a>, pub variables: Variables, pub steps: Steps<7> }

impl<'a> Integrated<'a, Numerical<'a>> {
    pub fn numerical(world: World<'a>, forces: Forces<'a>, variables: Variables, steps: Steps<7>, law: Law) -> Self { Self::of(world, Tree::GCRF, Numerical { forces, variables, steps }, law) }
}

impl<'a> Dynamics<'a> for Numerical<'a> {
    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or(Error::Path) }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let Self { forces, variables, steps } = &*self;
        let (common, from) = (leg.common, leg.from.clone());
        let y = numbers(&from, Some(*variables)).ok_or(Error::Model(from.date))?;
        // the law also has a say where forces look at it, and where it changes to another one by itself
        let matters = matches!(common.law, Law::Joined(_)) || forces.more.is_some_and(|m| m.oriented() || m.burns()) || forces.maneuvers.is_some_and(|m| m.follow_the_satellite());
        let plan = if matters { Some(Guidance::new(vec![common.law.clone()], 0, Vec::new()).ok_or(Error::Attitude(from.date))?) } else { None };
        let still = forces.maneuvers.filter(|m| leg.ahead && !m.impulses.is_empty()).map(|m| Maneuvers { impulses: Vec::new(), ..m.clone() });
        let forces = &Forces { maneuvers: still.as_ref().or(forces.maneuvers), ..*forces };
        let own = Scene { earth: common.world.earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: common.world.ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
        integrate(leg, forces, None, Some((*variables, forces.mu)), &y, steps, plan.as_ref().map(|plan| (plan, forces.more.map_or(&own, |m| &m.scene))))
    }
}

/// Motion without a central body, or in the frame of any body (`NumericalPropagator` without an orbit type). Forces turn the satellite as they say themselves, so what they say must be
/// the law of the propagator.
pub struct Coasting<'a> { pub free: Free<'a>, pub steps: Steps<7> }

impl<'a> Integrated<'a, Coasting<'a>> {
    /// `frame` is the one in which the motion is described.
    pub fn free(world: World<'a>, frame: Frame, free: Free<'a>, steps: Steps<7>, law: Law) -> Self { Self::of(world, frame, Coasting { free, steps }, law) }
}

impl<'a> Dynamics<'a> for Coasting<'a> {
    fn accepts(&self, state: &State) -> Result<(), Error> { match state.path { Path::Free(_) => Ok(()), Path::Orbit(_) => Err(Error::Path) } }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let y = leg.from.row();
        // the plane is a detector, which does not look on the way to the start
        let stop = self.free.stop.take_if(|_| leg.ahead);
        let done = integrate(leg, self.free.others(), Some(&self.free), None, &y, &self.steps, None);
        self.free.stop = self.free.stop.or(stop);
        done
    }
}
