//! Propagation of satellites on analytical models whose state changes at events, such as by impulses: Orekit's
//! `AbstractAnalyticalPropagator.propagate` with handlers that ask for `RESET_STATE`.
use super::live::Live;
use super::scene::{Broken, Frame, Place, Scene, Sky, View};
use super::search::Halt;
use super::{Change, Detector, Found, Response};
use crate::analytical::flight::{Flight, State, Theory, ToInertial};
use crate::attitude::{Attitude, Framed, Motion};
use crate::control::{Aim, Site};
use crate::errors::Error;
use crate::forces::corners;
use crate::frames::{on_orbit, Frame as Seen, Mover, Path, Spin};
use crate::gnss::partials::Inertial;
use crate::math::fast::exp;
use crate::math::{Rotation, Vector3};
use crate::orbits::smooth::{no_argument, Origin};
use crate::orbits::{Keplerian, Orbit};
use crate::propagation::events::{walk, At, EventState, Lost, Occurrence, Track};
use crate::propagation::{Action, Cost, Event, Variables, G0};
use crate::time::Epoch;
use crate::tle::ResonanceCursor;
use std::cell::RefCell;
use std::ops::Range;

/// What an event does to the state.
#[derive(Clone, Copy, Debug)]
pub enum Effect {
    /// The satellite goes on from the state it has, which the models still take as a new one (`RESET_DERIVATIVES`).
    Restart,
    /// Adds to the position (m), velocity (m/s) and mass (kg), in the inertial frame. Where a shifted detector does not keep the date, this
    /// starts from the state at the date that it tells, and the propagation goes on from there, as in Orekit.
    Add { position: Vector3, velocity: Vector3, mass: f64 },
    /// Changes the velocity by what `aim` says in the satellite frame (`ImpulseManeuver`); a propagation backwards undoes a fixed change. The
    /// satellite is turned as [`Scene::attitude`] says, unless the impulse has its own `attitude`.
    Impulse { aim: Aim, isp: f64, cost: Cost, attitude: Option<Attitude> },
}

/// A detector and what happens where it would stop the propagation, which goes on then; `None` lets it stop.
#[derive(Clone, Debug)]
pub struct Watch { pub detector: Detector, pub effect: Option<Effect> }

/// The events in the order they were met, and the state at the end; and for those that had an effect the number of the detector and the state before.
#[derive(Clone, Debug)]
pub struct Flown { pub found: Vec<Found>, pub end: State, pub changes: Vec<(usize, State)> }

/// An attitude law that works in any frames of a tree, for a flight whose states are in the `frame`: GCRF, or TEME for two-line elements. It is used in place of
/// [`Scene::attitude`].
pub struct Facing<'a> {
    pub sky: &'a crate::attitude::Sky<'a>,
    pub law: Framed,
    pub frame: Seen,
    /// The laws of single impulses, by the numbers of their detectors.
    pub impulses: Vec<(usize, Framed)>,
}

/// The way of a satellite as an attitude law sees it.
struct Way<'a> { flight: &'a Flight, scene: &'a Scene<'a>, cursor: RefCell<ResonanceCursor> }

impl Way<'_> {
    fn seen(&self, date: Epoch) -> Result<[Vector3; 3], Error> {
        let sky = Sky::new(date);
        let orbit = self.flight.faced(date, &mut self.cursor.borrow_mut(), ToInertial::Moving(&|frame| to_inertial(frame, &sky, self.scene, date)))?;
        Ok([orbit.position, orbit.velocity, orbit.acceleration()?])
    }
}

impl Path for Way<'_> {
    fn motion(&self, date: Epoch) -> [Vector3; 3] { self.seen(date).unwrap_or([Place::NOWHERE.p; 3]) }
    fn fault(&self, date: Epoch) -> Option<Error> { self.seen(date).err() }
    // several flights one after the other tell their position alone
    fn moves_whole(&self) -> bool { !matches!(self.flight.theory(), Theory::Joined(_)) }
}

fn to_inertial(frame: Inertial, sky: &Sky, scene: &Scene, date: Epoch) -> Spin { if frame == Inertial::Gcrf { sky.itrf(scene).inverse() } else { frame.from_earth(scene.earth, date) } }

/// A date with what was computed for it. `turned` is the attitude by a law that works in any frame.
struct Instant { date: Epoch, state: Option<State>, facing: Option<(Vector3, Vector3)>, turned: Option<Motion>, sky: Sky }

struct Course<'a> {
    flight: &'a mut Flight,
    scene: &'a Scene<'a>,
    /// With interpolated frames, for finding signs quickly; the results are the same without it.
    rough: Option<&'a Scene<'a>>,
    /// The law, if it works in any frame.
    law: Option<&'a Facing<'a>>,
    watches: &'a [Watch],
    live: Vec<Live<'a>>,
    forward: bool,
    to: Epoch,
    cursor: ResonanceCursor,
    recent: [Option<Instant>; 4],
    rough_skies: [Option<Sky>; 4],
    oldest: usize,
    /// Where the motion model or a detector stopped working, and the same while looking for signs, which is of no consequence.
    broken: Broken, ignored: Broken,
    found: Vec<Found>,
    changes: Vec<(usize, State)>,
    number: usize,
    /// Whether it matters how often and in which order the law is asked. Then it is asked once for every state that Orekit makes, and the attitudes of the latest ones are kept here.
    remembers: bool, turns: Vec<Motion>,
}

impl<'a> Course<'a> {
    /// The attitude at a date by the law that works in any frame.
    fn turned(&self, date: Epoch) -> Result<Motion, Error> {
        let Facing { sky, law, frame, .. } = self.law.expect("only asked with one");
        law.motion(sky, &Mover { frame: *frame, path: Way { flight: self.flight, scene: self.scene, cursor: RefCell::default() } }, date, *frame)
    }

    /// The attitude of another state at a date, as often as Orekit asks for it.
    fn turn(&mut self, date: Epoch) -> Result<Motion, Error> {
        if self.flight.has_effects() {
            // for each state the flight without the effects goes from where it is to the date
            for date in [self.flight.below, date] { self.turned(date)?; }
            self.flight.below = date;
        }
        self.turned(date)
    }

    /// The place of a state among the latest ones, with its own attitude.
    fn seen(&mut self, &(date, turn): &At<Epoch, usize>) -> usize {
        let k = self.instant(date);
        if self.remembers && let Some(r) = &mut self.recent[k] { r.turned = self.turns.get(turn).copied(); }
        k
    }

    /// The place of a date among the latest ones, with the state there.
    fn instant(&mut self, date: Epoch) -> usize {
        if let Some(k) = self.recent.iter().position(|r| r.as_ref().is_some_and(|r| r.date == date)) { return k; }
        let (sky, scene) = (Sky::new(date), self.scene);
        let place = self.flight.place(date, &mut self.cursor, ToInertial::Moving(&|frame| to_inertial(frame, &sky, scene, date)));
        let (state, facing) = match place {
            Ok(p) => (Some(p.state), p.facing),
            Err(why) => { self.broken.get_or_init(|| (date, why)); (None, None) }
        };
        let turned = if state.is_some() && !self.remembers && self.law.is_some() { self.turned(date).map_err(|why| self.broken.get_or_init(|| (date, why)).0).ok() } else { None };
        let k = self.oldest;
        (self.recent[k], self.rough_skies[k]) = (Some(Instant { date, state, facing: facing.map(|o| (o.position, o.velocity)), turned, sky }), self.rough.map(|_| Sky::new(date)));
        self.oldest = (k + 1) % self.recent.len();
        // Orekit computes the attitude of every state, even if no event needs one
        let view = self.look(k, false);
        let (p, v) = view.facing.unwrap_or_else(|| view.at.motion());
        let turns = if self.law.is_some() { self.remembers || turned.is_some() } else { scene.attitude.is_defined(p, v) };
        if !turns { self.broken.get_or_init(|| (date, crate::attitude::no_axes())); }
        k
    }

    fn look(&self, k: usize, rough: bool) -> View<'_> {
        let Some(Instant { date, state, facing, turned, sky }) = &self.recent[k] else { unreachable!() };
        let own = if self.flight.in_teme() { Frame::Teme } else { Frame::Gcrf };
        let (at, mu) = state.map_or((Place::NOWHERE, f64::NAN), |s| (Place::from(&s.orbit), s.orbit.mu));
        let plain = View { scene: self.scene, sky, date: *date, own, seen: None, mu, at, facing: *facing, whole: state.as_ref().map(|s| &s.orbit).filter(|o| o.is_more()), frozen: false, turned: turned.map(|m| m.rotation), alone: None, rough: false, broken: &self.broken };
        match (self.rough, &self.rough_skies[k]) {
            (Some(scene), Some(sky)) if rough => View { scene, sky, rough, broken: &self.ignored, ..plain },
            _ => plain,
        }
    }

    /// Whether Kepler's equation in circular or equinoctial elements has no solution, so that Orekit gives no position.
    fn lacks_place(&self, k: usize) -> bool {
        let state = self.recent[k].as_ref().and_then(|r| r.state.as_ref());
        state.is_some_and(|s| matches!(s.orbit.variables, Variables::Circular(_) | Variables::Equinoctial(_)) && s.orbit.position.x.is_nan())
    }

    #[cold]
    fn no_place(&self, k: usize) -> Error {
        let orbit = self.recent[k].as_ref().and_then(|r| r.state.as_ref()).map(|s| s.orbit);
        orbit.and_then(|o| o.shifted(0.0).err()).unwrap_or_else(|| {
            let equinoctial = orbit.is_some_and(|o| matches!(o.variables, Variables::Equinoctial(_)));
            no_argument(if equinoctial { Origin::Longitude } else { Origin::Latitude })
        })
    }

    /// Changes the state at an event that has just occurred, and returns the date from which it holds.
    fn change(&mut self, &Occurrence { event, increasing, .. }: &Occurrence<Epoch>, at: &At<Epoch, usize>, effect: &Effect) -> Result<Epoch, Error> {
        let k = self.seen(at);
        let mut old = self.recent[k].as_ref().and_then(|r| r.state).ok_or_else(|| self.broken.get().map_or_else(|| crate::propagator::nowhere(at.0), |b| b.1.clone()))?;
        if let Effect::Add { .. } = effect { old = self.live[event].told_state(old, increasing)?; }
        self.changes.push((event, old));
        let mut view = self.look(k, false);
        if let Some((f, (_, law))) = self.law.and_then(|f| Some((f, f.impulses.iter().find(|l| l.0 == event)?))) {
            view.turned = Some(law.rotation(f.sky, &on_orbit(f.frame, old.orbit, old.date), old.date, f.frame)?);
        }
        let new = effect.applied(&old, &view, self.forward)?;
        self.flight.reset_from(&new, self.forward, Some(self.scene.earth))?;
        self.recent = [const { None }; 4];
        for l in &mut self.live { l.restart(self.to >= new.date); }
        Ok(new.date)
    }
}

impl Place {
    pub(super) const NOWHERE: Self = { let nan = Vector3::new(f64::NAN, f64::NAN, f64::NAN); Self { p: nan, v: nan, a: None, orbit: None, paired: None } };
}

impl From<&Orbit> for Place {
    fn from(orbit: &Orbit) -> Self {
        let (p, v) = (orbit.position, orbit.velocity);
        let plain = Self { p, v, a: None, orbit: None, paired: None };
        if orbit.variables == Variables::Cartesian { return plain; }
        // the same orbit made from its elements, which can fail for orbits that are nearly straight lines
        let from_elements = orbit.shifted(0.0).map_or(Self::NOWHERE.p, |o| o.position);
        let [a, e, i, perigee, node, anomaly] = orbit.values;
        let elements = if let Variables::Keplerian(kind) = orbit.variables { Some(Keplerian { a, e, i, perigee, node, anomaly, kind }) } else { None };
        Self { p: from_elements, a: Some(a), orbit: elements, paired: (from_elements != p).then_some(p), ..plain }
    }
}

impl Effect {
    /// The state after it; `None` if the variables of the orbit cannot describe that.
    pub(super) fn applied(&self, old: &State, view: &View, forward: bool) -> Result<State, Error> {
        let orbit = &old.orbit;
        match *self {
            Self::Restart | Self::Impulse { aim: Aim::Chaser { .. }, .. } => Ok(*old),
            Self::Add { position, velocity, mass } => {
                let orbit = Orbit::from_motion(Variables::Cartesian, orbit.position + position, orbit.velocity + velocity, Vector3::ZERO, orbit.mu)?;
                Ok(State { orbit, mass: old.mass + mass, ..*old })
            }
            Self::Impulse { attitude, .. } => {
                // Orekit shifts the orbit to its own date, which can fail for a hyperbola, and then asks for all of its motion
                let now = || { let o = orbit.shifted(0.0)?; o.acceleration()?; Ok(Place::from(&o)) };
                let (delta_v, mass) = self.kick(view.turned_by(attitude, now)?, view, Some(orbit.mu), old.mass, forward)?;
                Ok(State { orbit: orbit.after_impulse(delta_v)?, mass, ..*old })
            }
        }
    }

    /// The change of the velocity by an impulse of a satellite that is turned like this, and the mass after it.
    /// `mu` is that of its orbit, if it has one.
    pub(super) fn kick(&self, rotation: Rotation, view: &View, mu: Option<f64>, mass: f64, forward: bool) -> Result<(Vector3, f64), Error> {
        let Self::Impulse { aim, isp, cost, .. } = *self else { return Err(Error::unchecked("this is no impulse")) };
        // the theories of mean elements know these frames only
        if matches!(aim, Aim::MeanSemiMajorAxis { .. }) && !matches!(view.own, Frame::Gcrf | Frame::Teme) { return Err(Error::refused("mean elements are known in GCRF and TEME only")); }
        let (p, v) = view.at.motion();
        let site = Site { date: view.date, position: view.at.p, motion: [p, v], mu, earth: view.scene.earth, in_teme: view.own == Frame::Teme };
        let (delta_v, sign) = (aim.at(&site, forward)?, if forward { 1.0 } else { -1.0 });
        Ok((rotation.apply_inverse(delta_v), mass * exp(-sign * cost.of(delta_v) / (G0 * isp))))
    }
}

impl View<'_> {
    /// The rotation of the satellite, or that by another law for a satellite at some place; `None` where the axes of this law do not exist, since Orekit fails there.
    pub(super) fn turned_by(&self, attitude: Option<Attitude>, at: impl FnOnce() -> Result<Place, Error>) -> Result<Rotation, Error> {
        Ok(match attitude {
            Some(Attitude::Fixed(rotation)) => rotation,
            Some(attitude) => {
                let at = at()?;
                let (p, v) = at.motion();
                if !attitude.is_defined(p, v) { return Err(crate::attitude::no_axes()); }
                View { scene: &Scene { attitude, ..*self.scene }, frozen: true, facing: None, turned: None, at, ..*self }.attitude()
            }
            None => self.attitude(),
        })
    }
}

impl Track for Course<'_> {
    type Time = Epoch;
    /// States are found when a function asks for them, except for the attitude by a law that remembers: this is its place among [`Course::turns`].
    type State = usize;
    fn at(&mut self, t: Epoch) -> At<Epoch, usize> {
        if self.remembers {
            match self.turn(t) { Ok(turn) => self.turns.push(turn), Err(why) => { self.broken.get_or_init(|| (t, why)); } }
        }
        (t, self.turns.len().wrapping_sub(1))
    }
    fn switch(&mut self, event: usize, at: &At<Epoch, usize>) -> f64 {
        let k = self.seen(at);
        let mut live = std::mem::take(&mut self.live);
        let g = live[event].value(&self.look(k, false));
        self.live = live;
        if g.is_nan() && self.lacks_place(k) { self.broken.get_or_init(|| (at.0, self.no_place(k))); }
        g
    }
    fn sign(&mut self, event: usize, at: &At<Epoch, usize>) -> Option<f64> {
        self.rough?;
        let k = self.seen(at);
        self.ignored.take();
        let mut live = std::mem::take(&mut self.live);
        let g = live[event].value(&self.look(k, true));
        self.live = live;
        (g.abs() > 0.0 && self.ignored.get().is_none()).then_some(g)
    }
    fn max_check(&mut self, event: usize, at: &At<Epoch, usize>) -> Option<f64> {
        let interval = &self.watches[event].detector.interval;
        Some(interval.constant().unwrap_or_else(|| { let k = self.seen(at); interval.at(&self.look(k, false), self.to >= at.0) }))
    }
    fn is_lost(&self) -> bool { self.broken.get().is_some() }
    fn respond(&mut self, event: usize, at: &At<Epoch, usize>, increasing: bool, _: Action) -> Action {
        let (date, increasing) = self.live[event].told(at.0, increasing);
        self.found.push(Found { satellite: self.number, detector: event, date, change: if increasing { Change::Increasing } else { Change::Decreasing } });
        let action = self.watches[event].detector.response.to(increasing);
        if action == Action::Stop && self.watches[event].effect.is_some() { Action::ResetDerivatives } else { action }
    }
}

/// How often the state may change in one propagation. Orekit has no limit and never ends if an event comes back at once each time.
const MOST_CHANGES: usize = 100_000;

/// Whether these detectors can be used for a flight as it is now; the reason otherwise.
fn check(flight: &Flight, watches: &[Watch]) -> Result<(), Error> {
    if flight.in_eme2000() && !watches.is_empty() { return Err(Error::refused("events of navigation satellites need states in GCRF")); }
    watches.iter().try_for_each(|w| w.detector.check(flight.shifts()))
}

/// Propagates satellite `number` to a date, which may be earlier, and changes its state at events. After a failure, whose date is
/// returned, the changes up to there remain, and the next propagation starts where this one did.
pub fn fly(flight: &mut Flight, scene: &Scene, rough: Option<&Scene>, watches: &[Watch], from: Option<Epoch>, to: Epoch, number: usize) -> Result<Flown, Halt> {
    Ok(run(flight, scene, rough, None, watches, from, to, number)?.0)
}

/// The same with a law that works in any frame, and the attitude at the end, seen from the frame of the flight. Not possible are laws that follow each other at events, laws
/// that follow each other by themselves for a flight with small effects or made of several ones, and models whose accelerations are not known: only two-body motion and two-line elements have them.
#[allow(clippy::too_many_arguments)]
pub fn fly_facing(flight: &mut Flight, scene: &Scene, rough: Option<&Scene>, facing: &Facing, watches: &[Watch], from: Option<Epoch>, to: Epoch, number: usize) -> Result<(Flown, Motion), Halt> {
    let start = from.unwrap_or(flight.start);
    let possible = !matches!(facing.law, Framed::Switching(_)) && std::iter::once(&facing.law).chain(facing.impulses.iter().map(|l| &l.1)).all(|l| l.check(facing.sky.tree).is_ok());
    let refused = |why: &'static str| Halt { date: start, why: Error::refused(why) };
    if !possible { return Err(refused("a law does not fit its frame, or laws follow each other at events")); }
    if !flight.accelerates() { return Err(refused("the accelerations of this model are not known")); }
    let whole = |(flown, attitude): (Flown, Option<Motion>)| Some((flown, attitude?));
    let nothing = || Halt { date: to, why: Error::refused("there is no attitude at the end") };
    let Framed::Joined(laws) = &facing.law else { return whole(run(flight, scene, rough, Some(facing), watches, from, to, number)?).ok_or_else(nothing) };
    // there Orekit also changes the flight below, each time that it asks it for a state
    if flight.has_effects() || matches!(flight.theory(), Theory::Joined(_)) { return Err(refused("laws that follow each other do not go with a flight of this kind")); }
    // Orekit takes the state anew where one law follows the other, before it looks at the other detectors
    let mut dates: Vec<Epoch> = laws.iter().map(|l| l.0).collect();
    dates.dedup();
    let mut all = vec![Watch { detector: Detector { response: Response::Restart, ..corners(&dates).map_err(|why| Halt { date: start, why })? }, effect: Some(Effect::Restart) }];
    all.extend_from_slice(watches);
    let moved = Facing { law: facing.law.clone(), impulses: facing.impulses.iter().map(|(i, l)| (i + 1, l.clone())).collect(), ..*facing };
    let (mut flown, attitude) = run(flight, scene, rough, Some(&moved), &all, from, to, number)?;
    flown.found.retain(|f| f.detector > 0);
    for f in &mut flown.found { f.detector -= 1; }
    whole((flown, attitude)).ok_or_else(nothing)
}

#[allow(clippy::too_many_arguments)]
fn run(flight: &mut Flight, scene: &Scene, rough: Option<&Scene>, law: Option<&Facing>, watches: &[Watch], from: Option<Epoch>, to: Epoch, number: usize) -> Result<(Flown, Option<Motion>), Halt> {
    let from = from.unwrap_or(flight.start);
    check(flight, watches).map_err(|why| Halt { date: from, why })?;
    let forward = to >= from;
    let mut course = Course { flight, scene, rough, law, watches, live: Vec::new(), forward, to, cursor: ResonanceCursor::default(), recent: [const { None }; 4],
        rough_skies: [const { None }; 4], oldest: 0, broken: Broken::new(), ignored: Broken::new(), found: Vec::new(), changes: Vec::new(), number,
        remembers: law.is_some_and(|f| f.sky.tree.remembers() || std::iter::once(&f.law).chain(f.impulses.iter().map(|l| &l.1)).any(Framed::remembers)), turns: Vec::new() };
    // Orekit also needs the attitude where the flight without the effects was left; later that is always a date that was asked before
    if law.is_some() && course.flight.has_effects() && !course.remembers { course.turned(course.flight.below).map_err(|why| Halt { date: from, why })?; }
    let start = course.at(from);
    let k = course.seen(&start);
    course.live = watches.iter().map(|w| Live::new(&w.detector.measure, forward, Some(&course.look(k, false)))).collect();
    let end = course.run(start, to)?;
    // Orekit makes the last state again
    let end = course.at(end);
    let k = course.seen(&end);
    let (state, attitude) = course.recent[k].as_ref().map_or((None, None), |r| (r.state, r.turned));
    if let Some(broken) = course.broken.get() { return Err(broken.into()); }
    let Some(end) = state else { return Err(Halt { date: end.0, why: crate::propagator::nowhere(end.0) }) };
    let (found, changes) = (course.found, course.changes);
    (flight.start, flight.below) = (end.date, end.date);
    Ok((Flown { found, end, changes }, attitude))
}

impl Course<'_> {
    /// Returns where the propagation ends.
    fn run(&mut self, mut from: At<Epoch, usize>, to: Epoch) -> Result<Epoch, Halt> {
        let watches = self.watches;
        let mut states: Vec<_> = watches.iter().map(|Watch { detector: d, .. }| EventState::new(
            Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::Continue }, self.forward, from.0)).collect();
        for changes in 0..MOST_CHANGES {
            // Orekit computes the states at both ends first and gives up without them, even if an event would come before
            let end = self.at(to);
            for at in [&from, &end] { self.seen(at); }
            if let Some(broken) = self.broken.get() { return Err(broken.into()); }
            if changes == 0 { for (i, s) in states.iter_mut().enumerate() { s.begin(i, &from, self).map_err(|lost| self.halt(lost))?; } }
            let mut occurred = Vec::new();
            let gone = walk(&mut states, from, end, self, &mut occurred).map_err(|lost| self.halt(lost))?;
            let Some((action, at)) = gone else { return Ok(to) };
            let date = at.0;
            let last = occurred.last().expect("what has happened");
            if action == Action::Stop {
                self.found.push(Found { satellite: self.number, detector: last.event, date, change: Change::Stopped });
                return Ok(date);
            }
            // after a failure to get here the state is not the one of Orekit
            if let Some(broken) = self.broken.get() { return Err(broken.into()); }
            let effect = watches[last.event].effect.as_ref().expect("nothing else changes the state");
            let date = self.change(last, &at, effect).map_err(|why| Halt { date, why })?;
            self.turns.clear();
            from = self.at(date);
        }
        Err(Halt { date: from.0, why: Error::endless("an event comes back at once each time") })
    }

    /// What was asked on the way knows better why the search ends, except where there is no root.
    #[cold]
    fn halt(&self, lost: Lost<Epoch>) -> Halt { match self.broken.get() { Some(broken) if !lost.is_root() => broken.into(), _ => lost.into() } }
}

/// The same for many satellites, each with its own watches (`owned` gives their places) and its own date to go to.
#[allow(clippy::too_many_arguments)]
pub fn fly_all(flights: &mut [Flight], scene: &Scene, rough: Option<&Scene>, watches: &[Watch], owned: &[Range<usize>], from: Option<&[Epoch]>, to: &[Epoch], threads: usize)
    -> Vec<Result<Flown, Halt>> {
    let mut out: Vec<Option<Result<Flown, Halt>>> = vec![None; flights.len()];
    let share = flights.len().div_ceil(threads.max(1)).max(1);
    let work = |first: usize, flights: &mut [Flight], out: &mut [Option<Result<Flown, Halt>>]| for (k, (flight, out)) in flights.iter_mut().zip(out).enumerate() {
        let i = first + k;
        *out = Some(fly(flight, scene, rough, &watches[owned[i].clone()], from.map(|f| f[i]), to[i], i));
    };
    std::thread::scope(|s| {
        let mut parts = flights.chunks_mut(share).zip(out.chunks_mut(share)).enumerate();
        let mine = parts.next();
        for (n, (flights, out)) in parts { let work = &work; s.spawn(move || work(n * share, flights, out)); }
        if let Some((_, (flights, out))) = mine { work(0, flights, out); }
    });
    out.into_iter().flatten().collect()
}
