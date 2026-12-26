//! What all propagators keep, as `AbstractPropagator` does.
use super::provided::{fill, Provided};
use super::{Error, Path, State, World};
use crate::analytical::flight::Spans;
use crate::attitude::{self, Around, Law, Motion};
use crate::bodies::{Body, Moment};
use crate::frames::{Frame, Spin, Transform, Tree};
use crate::math::Rotation;
use crate::orbits::Orbit;
use crate::time::Epoch;
use std::cell::RefCell;
use std::sync::Arc;

#[derive(Clone)]
pub(super) struct Common<'a> {
    pub world: World<'a>,
    pub frame: Frame,
    pub law: Law,
    pub initial: Option<State>,
    pub start: Option<Epoch>,
    /// Numbers that came with the initial state and that nothing computes: they stay as they are until an event changes them. As in Orekit they are taken at the
    /// start of a propagation, so that a new initial state shows its own only after the next one (finding NEW-2).
    kept: RefCell<Vec<(Arc<str>, Spans<Vec<f64>>)>>,
    /// What is computed for each state.
    pub provided: Vec<Provided<'a>>,
}

impl<'a> Common<'a> {
    pub fn new(world: World<'a>, frame: Frame, law: Law) -> Self { Self { world, frame, law, initial: None, start: None, kept: RefCell::default(), provided: Vec::new() } }

    /// The same frame, law and computed numbers from this state on, without the numbers that are kept.
    pub fn anew(&self, initial: Option<State>) -> Self { Self { start: initial.as_ref().map(|s| s.date), initial, provided: self.provided.clone(), ..Self::new(self.world, self.frame, self.law.clone()) } }

    /// States must be in the frame of the propagator.
    pub fn accepts(&self, state: &State) -> Result<(), Error> { if state.frame == self.frame { Ok(()) } else { Err(Error::OtherFrame(self.world.tree.name(self.frame).into())) } }

    pub fn set(&mut self, state: State) {
        self.start = Some(state.date);
        self.initial = Some(state);
    }

    /// The initial state with all numbers.
    pub fn initial(&self) -> Result<State, Error> { self.complete(self.initial.clone().ok_or(Error::NoState)?) }

    /// Another name for something that is computed.
    pub fn provide(&mut self, new: Provided<'a>) -> Result<(), Error> {
        if self.provided.iter().any(|p| p.name() == new.name()) { return Err(Error::Name(new.name().into())); }
        self.provided.push(new);
        Ok(())
    }
    /// Tells what is computed that a propagation begins.
    pub fn announce(&self, target: Epoch) -> Result<(), Error> {
        let first = self.initial.as_ref().ok_or(Error::NoState)?;
        self.provided.iter().try_for_each(|p| match p { Provided::Numbers(p) => p.begin(first, target), Provided::Change(_) => Ok(()) })
    }

    /// At the start of a propagation.
    pub fn begin(&mut self) {
        let kept = self.kept.get_mut();
        kept.clear();
        if let Some(state) = &self.initial { kept.extend(state.data.others(&self.provided).map(|(name, values)| (name.clone(), Spans::new(values.to_vec())))); }
    }

    /// After an event: numbers that nothing computes have other values from there on, or before it. Orekit goes by the start of the propagator for that, which is that of the propagation after this one.
    pub fn change(&self, state: &State) {
        let forward = self.start.is_none_or(|start| state.date.since(start) >= 0.0);
        for (name, values) in self.kept.borrow_mut().iter_mut() { if let Some(new) = state.data.get(name) { values.change(state.date, new.to_vec(), forward); } }
    }

    /// Adds the numbers that nothing computes, and then those that are computed.
    pub fn complete(&self, mut state: State) -> Result<State, Error> {
        for (name, values) in self.kept.borrow().iter() { state.data.put(name.clone(), values.at(state.date).clone()); }
        fill(&self.provided, state)
    }

    /// The attitude for a path that the law gets by itself.
    pub fn attitude_alone(&self, date: Epoch, path: Path) -> Result<Motion, Error> { self.attitude(date, &path.alone().ok_or(Error::Model(date))?) }
    /// The same without its rate, which Orekit rounds in another way.
    pub fn rotation_alone(&self, date: Epoch, path: Path) -> Result<Rotation, Error> {
        let path = path.alone().ok_or(Error::Model(date))?;
        self.law.rotation(date, &mut Here { world: self.world, frame: self.frame, date, path: &path }).ok_or(Error::Attitude(date))
    }
    pub fn attitude(&self, date: Epoch, path: &Path) -> Result<Motion, Error> { attitude(&self.law, self.world, self.frame, date, path) }
}

/// A state on an orbit in a frame, turned as the law says.
pub(crate) fn placed(law: &Law, world: World, frame: Frame, date: Epoch, orbit: &Orbit, mass: f64) -> Result<State, Error> {
    let path = Path::Orbit(*orbit);
    Ok(State::new(date, frame, path, attitude(law, world, frame, date, &path.alone().ok_or(Error::Model(date))?)?, mass))
}

/// The attitude that a law gives in a frame to a satellite that is on this path at this date.
fn attitude(law: &Law, world: World, frame: Frame, date: Epoch, path: &Path) -> Result<Motion, Error> {
    law.motion(date, &mut Here { world, frame, date, path }).ok_or(Error::Attitude(date))
}

struct Here<'x, 'a> { world: World<'a>, frame: Frame, date: Epoch, path: &'x Path }

impl Around for Here<'_, '_> {
    fn satellite(&mut self) -> Option<attitude::State> { self.path.motion() }
    fn earth(&mut self) -> Spin { self.world.tree.transform::<Transform>(self.frame, self.world.ground, self.date).spin }
    /// These laws do all their work in GCRF, and what comes out is turned into the frame of the satellite.
    fn elsewhere(&mut self, law: &Law, date: Epoch) -> Option<Option<Motion>> {
        if self.frame == Tree::GCRF { return None; }
        let Self { world, frame, date: now, path } = *self;
        let seen = || {
            let s = path.motion()?;
            let [position, velocity, acceleration] = world.tree.state(frame, Tree::GCRF, now, [s.position, s.velocity, s.acceleration]);
            let there = Path::Free(attitude::State { position, velocity, acceleration });
            Some(world.tree.attitude(law.motion(date, &mut Here { world, frame: Tree::GCRF, date: now, path: &there })?, Tree::GCRF, frame, now))
        };
        Some(seen())
    }
    fn body(&mut self, body: Body) -> Option<attitude::State> {
        let ephemeris = self.world.ephemeris?;
        let [position, velocity, acceleration] = self.world.tree.state(Tree::GCRF, self.frame, self.date, ephemeris.motion(body, Moment::new(self.date)));
        Some(attitude::State { position, velocity, acceleration })
    }
}
