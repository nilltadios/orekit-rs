//! Propagators made of others.
use super::common::Site;
use super::formula::{Adopted, After, Analytical, Formula, Point};
use super::kept::Limited;
use super::{Bounded, Error, Numbers, Path, Propagator, State, World};
use crate::attitude::Law;
use crate::frames::Frame;
use crate::math::Vector3;
use crate::stored::J2Effect;
use crate::time::Epoch;
use std::sync::{Arc, Mutex, MutexGuard};

/// A propagator that several others use, as in Orekit: what one of them does with it moves its start for all.
type Shared<P> = Arc<Mutex<Box<P>>>;
fn lock<P: ?Sized>(shared: &Shared<P>) -> MutexGuard<'_, Box<P>> { shared.lock().unwrap_or_else(|poisoned| poisoned.into_inner()) }

/// All that a state says.
fn whole(state: State) -> Point { Point { mass_rate: state.mass_rate, attitude: Some(state.attitude), data: state.data, rates: state.rates, ..Point::new(state.path, state.mass) } }

/// Propagators for spans of time, one after the other (`AggregateBoundedPropagator`). Each is used from its first date until that of the next one, with its own law until all get another one.
#[derive(Clone)]
pub struct Joined<'a> { parts: Vec<(Epoch, Shared<dyn Bounded<'a> + 'a>)>, last: Epoch, turned: bool }

impl<'a> Joined<'a> {
    /// Dates before the first part go to that one.
    fn part(&self, date: Epoch) -> MutexGuard<'_, Box<dyn Bounded<'a> + 'a>> { lock(&self.parts[self.parts.partition_point(|p| p.0 <= date).saturating_sub(1)].1) }
}

impl<'a> Formula for Joined<'a> {
    type Memory = ();
    const SEARCHES: bool = true;
    fn start(&self) -> Epoch { self.parts[0].0 }
    fn at(&self, date: Epoch, _: Site, _: &mut ()) -> Result<Point, Error> {
        let there = whole(self.part(date).propagate(date)?);
        Ok(if self.turned { Point { attitude: None, mass_rate: 0.0, ..there } } else { there })
    }
    fn initial(&self) -> Option<Option<State>> { Some(lock(&self.parts[0].1).initial()) }
    fn aside(&self, date: Epoch, frame: Frame, moving: bool) -> Option<Result<(Vector3, Vector3), Error>> {
        let mut part = self.part(date);
        // Orekit takes different ways for these
        Some(if moving { part.position_velocity(date, frame) } else { part.propagate(date).map(|s| (s.position_in(part.world().tree, frame), Vector3::ZERO)) })
    }
    fn turned(&mut self) { self.turned = true; }
}

impl Limited for Joined<'_> { fn span(&self) -> [Epoch; 2] { [self.start(), self.last] } }

impl<'a> Analytical<'a, Joined<'a>> {
    /// Of two parts with the same first date the later one in the list counts. All must have the same frame, and there must be one at least.
    pub fn joined(world: World<'a>, all: impl IntoIterator<Item = Box<dyn Bounded<'a> + 'a>>) -> Result<Self, Error> {
        let mut parts: Vec<(Epoch, Box<dyn Bounded<'a> + 'a>)> = Vec::new();
        for part in all {
            let start = part.span()[0];
            let i = parts.partition_point(|p| p.0 < start);
            if parts.get(i).is_some_and(|p| p.0 == start) { parts[i].1 = part; } else { parts.insert(i, (start, part)); }
        }
        let (Some((_, first)), Some((_, last))) = (parts.first(), parts.last()) else { return Err(Error::NoState) };
        let (frame, last) = (first.frame(), last.span()[1]);
        if parts.iter().any(|p| p.1.frame() != frame) { return Err(Error::OtherFrame(world.tree.name(frame).into())); }
        let law = Law::Joined(parts.iter().map(|(start, part)| (*start, part.law().clone())).collect());
        let parts = parts.into_iter().map(|(start, part)| (start, Arc::new(Mutex::new(part)))).collect();
        Self::with_numbers(world, frame, Joined { parts, last, turned: false }, law, &Numbers::default())
    }
}

/// Changes a state (`AdapterPropagator.DifferentialEffect`).
pub type Effect<'a> = Arc<dyn Fn(State) -> Result<State, Error> + Send + Sync + 'a>;

impl J2Effect {
    /// As an effect on any propagator. As in Orekit the mass is constant then, and other numbers come from the propagator again.
    pub fn on_states<'a>(self) -> Effect<'a> {
        Arc::new(move |state: State| {
            if state.date <= self.date() && !self.before() { return Ok(state); }
            let orbit = self.apply(state.date, state.orbit().ok_or(Error::Path)?).ok_or(Error::Model(state.date))?;
            Ok(State::new(state.date, state.frame, Path::Orbit(orbit), state.attitude, state.mass))
        })
    }
}

/// Any propagator with effects, one after the other (`AdapterPropagator`). It has the initial state of the propagator, and new states go there.
#[derive(Clone)]
pub struct Adapted<'a> { reference: Shared<dyn Propagator<'a> + 'a>, effects: Vec<Effect<'a>>, start: Epoch }

impl Formula for Adapted<'_> {
    type Memory = ();
    const SEARCHES: bool = true;
    fn start(&self) -> Epoch { self.start }
    fn at(&self, date: Epoch, _: Site, _: &mut ()) -> Result<Point, Error> {
        let before = lock(&self.reference).propagate(date)?;
        let mut after = self.effects.iter().try_fold(before.clone(), |state, effect| effect(state))?;
        // numbers that an effect has forgotten
        for (name, values) in before.data.iter() { if after.data.get(name).is_none() { after.data.put(name.clone(), values); } }
        for (name, values) in before.rates.iter() { if after.data.get(name).is_none() { after.rates.put(name.clone(), values); } }
        Ok(whole(after))
    }
    fn initial(&self) -> Option<Option<State>> { Some(lock(&self.reference).initial()) }
    fn reset(&mut self, state: &State, _: World) -> (Adopted, Result<(), Error>) { (Adopted::Former, lock(&self.reference).reset(state)) }
    /// The propagator keeps the numbers.
    fn reset_from(&mut self, state: &State, forward: bool, _: World) -> Result<After, Error> { lock(&self.reference).reset_from(state, forward).map(|()| After::Nothing) }
}

impl<'a> Analytical<'a, Adapted<'a>> {
    pub fn adapted(reference: Box<dyn Propagator<'a> + 'a>, effects: Vec<Effect<'a>>) -> Result<Self, Error> {
        let (world, frame, law) = (reference.world(), reference.frame(), reference.law().clone());
        let start = reference.initial().ok_or(Error::NoState)?.date;
        Self::with_numbers(world, frame, Adapted { reference: Arc::new(Mutex::new(reference)), effects, start }, law, &Numbers::default())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::attitude::{Law, Motion};
    use crate::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
    use crate::math::Rotation;
    use crate::orbits::{Anomaly, Orbit};
    use crate::propagation::{Forces, Steps, Variables};
    use crate::propagator::common::Common;
    use crate::propagator::{Along, Computed, Integrated, Path, Provided};
    use crate::time::Utc;

    const MU: f64 = 3.986004415e14;
    const DATE: Epoch = Epoch::J2000;

    fn earth() -> Earth {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) }
    }
    fn orbit() -> Orbit { Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.0e6, 0.01, 0.9, 2.2, 3.6, 0.5], MU).unwrap() }
    fn state() -> State { State::new(DATE, Tree::GCRF, Path::Orbit(orbit()), Motion::still(Rotation::IDENTITY), 1000.0) }

    /// The first part says when all begins, and nothing has a rate of change of the mass by itself.
    #[test]
    fn parts_follow_each_other() {
        let earth = earth();
        let mut tree = Tree::new(&earth.utc);
        let ground = tree.earth(&earth, EarthFrame::Itrf);
        let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
        let mut one = Analytical::kepler(world, Tree::GCRF, DATE, &orbit(), MU, Law::Fixed(Rotation::IDENTITY), 1000.0).unwrap();
        assert_eq!(one.initial().unwrap().mass_rate, 0.0);
        let parts: Vec<_> = [100.0, 200.0].into_iter().map(|t| { one.go(DATE.shifted(t), Along { keep: true, ..Along::default() }).unwrap(); let kept = one.ephemeris().unwrap(); let end = one.propagate(DATE.shifted(t)).unwrap(); one.reset(&end).unwrap(); kept }).collect();
        let spans: Vec<_> = parts.iter().map(|p| p.span()).collect();
        let all = Analytical::joined(world, parts).unwrap();
        assert_eq!(all.formula().span(), [spans[0][0], spans[1][1]]);
        assert!(spans[0][0] < spans[1][0]);
    }

    /// What is taken away is no longer in the states, and all else is.
    #[test]
    fn numbers_come_and_go() {
        let earth = earth();
        let mut tree = Tree::new(&earth.utc);
        let ground = tree.earth(&earth, EarthFrame::Itrf);
        let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-2; 7], relative: [1e-9; 7] };
        let mut p = Integrated::numerical(world, Forces { mu: MU, ..Forces::default() }, Variables::Cartesian, steps, Law::Fixed(Rotation::IDENTITY));
        for (name, value) in [("a", 1.0), ("b", 2.0)] { p.provide(Provided::numbers(Computed { name: name.into(), needs: Vec::new(), of: move |_: &State| Ok(vec![value]) })).unwrap(); }
        p.withdraw("a");
        assert_eq!(p.provided().iter().map(|x| x.name()).collect::<Vec<_>>(), ["b"]);
    }

    /// An event soon after the start changes what comes later, and one before it what was earlier.
    #[test]
    fn numbers_change_at_events() {
        let earth = earth();
        let mut tree = Tree::new(&earth.utc);
        let ground = tree.earth(&earth, EarthFrame::Itrf);
        let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
        for (t, wanted) in [(0.5, [1.0, 2.0]), (-0.5, [2.0, 1.0])] {
            let mut common = Common::new(world, Tree::GCRF, Law::Fixed(Rotation::IDENTITY));
            common.set(state().with("x", [1.0]));
            common.start = Some(DATE);
            common.begin();
            common.change(&State { date: DATE.shifted(t), ..state().with("x", [2.0]) });
            let at = |t: f64| common.complete(State { date: DATE.shifted(t), ..state() }).unwrap().data.get("x").unwrap()[0];
            assert_eq!([at(t - 10.0), at(t + 10.0)], wanted);
        }
    }
}
