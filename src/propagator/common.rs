//! What all propagators keep, as `AbstractPropagator` does.
use super::provided::{fill, Provided};
use super::{Error, Path, State, World};
use crate::analytical::flight::Spans;
use crate::attitude::{self, Around, Law, Motion};
use crate::bodies::{Body, Moment};
use crate::frames::{Frame, FullTransform, Spin, Transform, Tree};
use crate::math::Rotation;
use crate::orbits::Orbit;
use crate::time::Epoch;
use std::cell::{Cell, RefCell};
use std::sync::Arc;

/// The latest transforms between a frame and that of the Earth. A propagation begins where the one before ended, so that these are asked for again.
#[derive(Clone, Default)]
pub(super) struct Latest { from_ground: Cell<Option<((Frame, Epoch), FullTransform)>>, spin: Cell<Option<((Frame, Epoch), Spin)>> }

fn latest<T: Copy>(kept: &Cell<Option<((Frame, Epoch), T)>>, key: (Frame, Epoch), make: impl FnOnce() -> T) -> T {
    if let Some((_, it)) = kept.get().filter(|(of, _)| *of == key) { return it; }
    let it = make();
    kept.set(Some((key, it)));
    it
}

/// Where a formula works.
#[derive(Clone, Copy)]
pub struct Site<'x, 'a> { pub world: World<'a>, pub frame: Frame, latest: &'x Latest }

impl Site<'_, '_> {
    /// From the frame of the Earth to that of the propagator.
    pub fn from_ground(&self, date: Epoch) -> FullTransform { latest(&self.latest.from_ground, (self.frame, date), || self.world.tree.transform(self.world.ground, self.frame, date)) }
}

#[derive(Clone)]
pub(super) struct Common<'a> {
    pub world: World<'a>,
    pub frame: Frame,
    pub law: Law,
    pub initial: Option<State>,
    pub start: Option<Epoch>,
    /// Numbers that came with the initial state and that nothing computes: they stay as they are until an event changes them. As in Orekit they are taken at the
    /// start of a propagation, so that a new initial state shows its own only after the next one (finding F394).
    kept: RefCell<Vec<(Arc<str>, Spans<Vec<f64>>)>>,
    /// What is computed for each state.
    pub provided: Vec<Provided<'a>>,
    latest: Latest,
}

impl<'a> Common<'a> {
    pub fn new(world: World<'a>, frame: Frame, law: Law) -> Self { Self { world, frame, law, initial: None, start: None, kept: RefCell::default(), provided: Vec::new(), latest: Latest::default() } }

    pub fn site(&self) -> Site<'_, 'a> { Site { world: self.world, frame: self.frame, latest: &self.latest } }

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
        self.law.rotation(date, &mut Here { site: self.site(), date, path: &path }).ok_or(Error::Attitude(date))
    }
    pub fn attitude(&self, date: Epoch, path: &Path) -> Result<Motion, Error> { attitude(&self.law, self.site(), date, path) }
}

/// A state on an orbit in a frame, turned as the law says.
pub(crate) fn placed(law: &Law, world: World, frame: Frame, date: Epoch, orbit: &Orbit, mass: f64) -> Result<State, Error> {
    let path = Path::Orbit(*orbit);
    let latest = Latest::default();
    Ok(State::new(date, frame, path, attitude(law, Site { world, frame, latest: &latest }, date, &path.alone().ok_or(Error::Model(date))?)?, mass))
}

/// The attitude that a law gives in a frame to a satellite that is on this path at this date.
fn attitude(law: &Law, site: Site, date: Epoch, path: &Path) -> Result<Motion, Error> {
    law.motion(date, &mut Here { site, date, path }).ok_or(Error::Attitude(date))
}

struct Here<'x, 'a> { site: Site<'x, 'a>, date: Epoch, path: &'x Path }

impl Around for Here<'_, '_> {
    fn satellite(&mut self) -> Option<attitude::State> { self.path.motion() }
    fn earth(&mut self) -> Spin {
        let Site { world, frame, latest: kept } = self.site;
        latest(&kept.spin, (frame, self.date), || world.tree.transform::<Transform>(frame, world.ground, self.date).spin)
    }
    /// These laws do all their work in GCRF, and what comes out is turned into the frame of the satellite.
    fn elsewhere(&mut self, law: &Law, date: Epoch) -> Option<Option<Motion>> {
        if self.site.frame == Tree::GCRF { return None; }
        let Self { site, date: now, path } = *self;
        let Site { world, frame, .. } = site;
        let seen = || {
            let s = path.motion()?;
            let [position, velocity, acceleration] = world.tree.state(frame, Tree::GCRF, now, [s.position, s.velocity, s.acceleration]);
            let there = Path::Free(attitude::State { position, velocity, acceleration });
            Some(world.tree.attitude(law.motion(date, &mut Here { site: Site { frame: Tree::GCRF, ..site }, date: now, path: &there })?, Tree::GCRF, frame, now))
        };
        Some(seen())
    }
    fn body(&mut self, body: Body) -> Option<attitude::State> {
        let Site { world, frame, .. } = self.site;
        let ephemeris = world.ephemeris?;
        let [position, velocity, acceleration] = if frame == Tree::GCRF { ephemeris.motion(body, Moment::new(self.date)) } else { world.tree.center(ephemeris, body.into(), frame, self.date) };
        Some(attitude::State { position, velocity, acceleration })
    }
}
