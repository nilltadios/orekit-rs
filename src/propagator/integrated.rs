//! Propagators that integrate: the counterpart of `AbstractIntegratedPropagator`.
use super::common::Common;
use super::kept::{path, Kept};
use super::{Along, Analytical, Bounded, Error, Path, Propagator, State, StepHandler, World};
use crate::attitude::{Attitude, Guidance, Law};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Fleet, Scene};
use crate::frames::{Frame, Tree};
use crate::propagation::observed::{travel, Beside};
use crate::propagation::{Forces, Free, Maneuvers, Steps, Variables};
use crate::time::{Epoch, TimeOffset};

/// One propagation of [`Dynamics`], from a state to a date.
pub struct Leg<'x, 'a, 'h> { pub(super) common: &'x Common<'a>, pub from: State, pub target: Epoch, pub steps: Option<&'x mut (dyn StepHandler + 'h)>, pub keep: bool,
    /// Whether this only leads to the start of a propagation. Detectors do not look then, and impulses rest.
    pub ahead: bool }

/// Where a [`Leg`] ended, and all of it if that is wanted.
pub type Arrived<'a> = (State, Option<Box<dyn Bounded<'a> + 'a>>);

/// How a satellite moves under forces, for [`Integrated`].
pub trait Dynamics<'a>: Send {
    /// Whether a motion can start with this state.
    fn accepts(&self, state: &State) -> Result<(), Error>;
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
    kept: Option<Box<dyn Bounded<'a> + 'a>>,
}

impl<'a, D: Dynamics<'a>> Integrated<'a, D> {
    /// In the frame of its motion.
    pub(super) fn of(world: World<'a>, frame: Frame, dynamics: D, law: Law) -> Self { Self { common: Common::new(world, frame, law), dynamics, stays: false, kept: None } }
    pub fn dynamics(&self) -> &D { &self.dynamics }
    pub fn dynamics_mut(&mut self) -> &mut D { &mut self.dynamics }

    fn leg(&mut self, target: Epoch, along: Along, ahead: bool) -> Result<State, Error> {
        self.common.begin();
        let from = self.common.initial().ok_or(Error::NoState)?;
        if from.date == target { return Ok(from); }
        if from.mass <= 0.0 { return Err(Error::Mass(from.mass)); }
        // the law must turn the satellite from the first moment on, even if nothing else asks how
        self.common.attitude_alone(from.date, from.path)?;
        let (end, kept) = self.dynamics.go(Leg { common: &self.common, from, target, steps: along.steps, keep: along.keep, ahead })?;
        self.kept = kept;
        if ahead || !self.stays {
            self.common.set(end.clone());
            self.dynamics.arrived();
        }
        Ok(end)
    }
}

impl<'a, D: Dynamics<'a>> Propagator<'a> for Integrated<'a, D> {
    fn world(&self) -> World<'a> { self.common.world }
    fn frame(&self) -> Frame { self.common.frame }
    fn law(&self) -> &Law { &self.common.law }
    fn set_law(&mut self, law: Law) { self.common.law = law; }
    fn initial(&self) -> Option<State> { self.common.initial() }
    fn start(&self) -> Option<Epoch> { self.common.start }

    fn reset(&mut self, state: &State) -> Result<(), Error> {
        self.common.accepts(state)?;
        self.dynamics.accepts(state)?;
        self.common.set(state.clone());
        Ok(())
    }

    /// First goes to the start, without company, and that is the initial state then. There is nothing to see if both dates are that of the initial state.
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error> {
        let first = self.common.initial.as_ref().ok_or(Error::NoState)?.date;
        if [TimeOffset::NEG_INFINITY, TimeOffset::POS_INFINITY].contains(&start.0) {
            self.common.begin();
            return Err(Error::Infinite);
        }
        if first != start { self.leg(start, Along::default(), true)?; }
        self.kept = None;
        self.leg(target, along, false)
    }

    fn go(&mut self, target: Epoch, along: Along) -> Result<State, Error> {
        let start = self.start().ok_or(Error::NoState)?;
        let end = self.run(start, target, along)?;
        self.dynamics.told(self.common.world, end)
    }

    fn ephemeris(&self) -> Option<Box<dyn Bounded<'a> + 'a>> { self.kept.as_ref().map(|k| k.copy()) }
}

/// The state that goes with what is integrated.
pub(super) fn state(common: &Common, about: Option<(Variables, f64)>, date: Epoch, y: &[f64; 7], slope: &[f64; 7]) -> Result<State, Error> {
    if y[6] <= 0.0 { return Err(Error::Mass(y[6])); }
    let path = path(about, y, slope).ok_or(Error::Model(date))?;
    let attitude = common.attitude_alone(date, path)?;
    Ok(common.complete(State { mass_rate: slope[6], ..State::new(date, common.frame, path, attitude, y[6]) }))
}

/// Goes along a leg by numerical integration.
fn integrate<'a>(leg: Leg<'_, 'a, '_>, forces: &Forces, free: Option<&Free>, about: Option<(Variables, f64)>, y: &[f64; 7], steps: &Steps<7>, laws: Option<(&Guidance, &Scene)>) -> Result<Arrived<'a>, Error> {
    let Leg { common, from, target, steps: handler, keep, .. } = leg;
    let (start, end) = (from.date, target.since(from.date));
    let show = |t: f64, y: &[f64; 7], slope: &[f64; 7]| state(common, about, start.shifted(t), y, slope);
    let (done, recording) = travel(forces, free, about.map_or(Variables::Cartesian, |a| a.0), start, y, end, steps, Beside { laws, show: &show, handler, keep })?;
    let last = state(common, about, if done.t == end { target } else { start.shifted(done.t) }, &done.y, &done.slope)?;
    let kept = recording.map(|r| Analytical::kept(common.world, common.frame, common.law.clone(), Kept::new(start, done.t, target, about, r, None), &from.data)).transpose()?;
    Ok((last, kept.map(|k| Box::new(k) as _)))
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
        let fails = || Error::Model(from.date);
        let orbit = from.orbit().ok_or(Error::Path)?.convert(*variables).ok_or_else(fails)?;
        let [a, b, c, d, e, last] = orbit.values;
        let f = match variables.angle() { Some(kind) => orbit.angle_alone(kind).ok_or_else(fails)?, None => last };
        // the law also has a say where forces look at it, and where it changes to another one by itself
        let matters = matches!(common.law, Law::Joined(_)) || forces.more.is_some_and(|m| m.oriented() || m.burns()) || forces.maneuvers.is_some_and(|m| m.follow_the_satellite());
        let plan = if matters { Some(Guidance::new(vec![common.law.clone()], 0, Vec::new()).ok_or(Error::Attitude(from.date))?) } else { None };
        let still = forces.maneuvers.filter(|m| leg.ahead && !m.impulses.is_empty()).map(|m| Maneuvers { impulses: Vec::new(), ..m.clone() });
        let forces = &Forces { maneuvers: still.as_ref().or(forces.maneuvers), ..*forces };
        let own = Scene { earth: common.world.earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: common.world.ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(crate::math::Rotation::IDENTITY), magnetic: [None; 2] };
        integrate(leg, forces, None, Some((*variables, forces.mu)), &[a, b, c, d, e, f, from.mass], steps, plan.as_ref().map(|plan| (plan, forces.more.map_or(&own, |m| &m.scene))))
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
        let (p, v, mass) = (leg.from.position(), leg.from.velocity(), leg.from.mass);
        // the plane is a detector, which does not look on the way to the start
        let stop = self.free.stop.take_if(|_| leg.ahead);
        let done = integrate(leg, self.free.others(), Some(&self.free), None, &[p.x, p.y, p.z, v.x, v.y, v.z, mass], &self.steps, None);
        self.free.stop = self.free.stop.or(stop);
        done
    }
}
