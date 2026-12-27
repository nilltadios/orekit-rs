//! Propagation of satellites on analytical models whose state changes at events, such as by impulses: Orekit's
//! `AbstractAnalyticalPropagator.propagate` with handlers that ask for `RESET_STATE`.
use super::live::Live;
use super::scene::{Frame, Place, Scene, Sky, View};
use super::{Change, Detector, Found};
use crate::analytical::flight::{ToInertial, Flight, State};
use crate::attitude::Attitude;
use crate::control::{Aim, Site};
use crate::gnss::partials::Inertial;
use crate::math::fast::exp;
use crate::math::{Rotation, Vector3};
use crate::orbits::{Keplerian, Orbit};
use crate::propagation::events::{walk, At, EventState, Lost, Occurrence, Track};
use crate::propagation::{Action, Cost, Event, Variables, G0};
use crate::time::Epoch;
use crate::tle::ResonanceCursor;
use std::cell::Cell;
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

/// A date with what was computed for it.
struct Instant { date: Epoch, state: Option<State>, facing: Option<(Vector3, Vector3)>, sky: Sky }

struct Course<'a> {
    flight: &'a mut Flight,
    scene: &'a Scene<'a>,
    /// With interpolated frames, for finding signs quickly; the results are the same without it.
    rough: Option<&'a Scene<'a>>,
    watches: &'a [Watch],
    live: Vec<Live<'a>>,
    forward: bool,
    to: Epoch,
    cursor: ResonanceCursor,
    recent: [Option<Instant>; 4],
    rough_skies: [Option<Sky>; 4],
    oldest: usize,
    /// Where the motion model or a detector stopped working, and the same while looking for signs, which is of no consequence.
    broken: Cell<Option<Epoch>>, ignored: Cell<Option<Epoch>>,
    found: Vec<Found>,
    changes: Vec<(usize, State)>,
    number: usize,
}

impl<'a> Course<'a> {
    /// The place of a date among the latest ones, with the state there.
    fn instant(&mut self, date: Epoch) -> usize {
        if let Some(k) = self.recent.iter().position(|r| r.as_ref().is_some_and(|r| r.date == date)) { return k; }
        let (sky, scene) = (Sky::new(date), self.scene);
        let place = self.flight.place(date, &mut self.cursor, ToInertial::Moving(&|frame| if frame == Inertial::Gcrf { sky.itrf(scene).inverse() } else { frame.from_earth(scene.earth, date) }));
        let (state, facing) = place.map_or((None, None), |p| (Some(p.state), p.facing));
        if state.is_none() && self.broken.get().is_none() { self.broken.set(Some(date)); }
        let k = self.oldest;
        (self.recent[k], self.rough_skies[k]) = (Some(Instant { date, state, facing: facing.map(|o| (o.position, o.velocity)), sky }), self.rough.map(|_| Sky::new(date)));
        self.oldest = (k + 1) % self.recent.len();
        // Orekit computes the attitude of every state, even if no event needs one
        let view = self.look(k, false);
        let (p, v) = view.facing.unwrap_or_else(|| view.at.motion());
        if self.broken.get().is_none() && !scene.attitude.is_defined(p, v) { self.broken.set(Some(date)); }
        k
    }

    fn look(&self, k: usize, rough: bool) -> View<'_> {
        let Some(Instant { date, state, facing, sky }) = &self.recent[k] else { unreachable!() };
        let own = if self.flight.in_teme() { Frame::Teme } else { Frame::Gcrf };
        let (at, mu) = state.map_or((Place::NOWHERE, f64::NAN), |s| (Place::from(&s.orbit), s.orbit.mu));
        let plain = View { scene: self.scene, sky, date: *date, own, seen: None, mu, at, facing: *facing, whole: state.as_ref().map(|s| &s.orbit).filter(|o| o.is_more()), frozen: false, turned: None, alone: None, rough: false, broken: &self.broken };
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

    /// Changes the state at an event that has just occurred, and returns the date from which it holds.
    fn change(&mut self, &Occurrence { event, t: date, increasing }: &Occurrence<Epoch>, effect: &Effect) -> Option<Epoch> {
        let k = self.instant(date);
        let mut old = self.recent[k].as_ref()?.state?;
        if let Effect::Add { .. } = effect { old = self.live[event].told_state(old, increasing)?; }
        self.changes.push((event, old));
        let new = effect.applied(&old, &self.look(k, false), self.forward)?;
        self.flight.reset_from(&new, self.forward, Some(self.scene.earth)).ok()?;
        self.recent = [const { None }; 4];
        for l in &mut self.live { l.restart(); }
        Some(new.date)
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
    pub(super) fn applied(&self, old: &State, view: &View, forward: bool) -> Option<State> {
        let orbit = &old.orbit;
        match *self {
            Self::Restart | Self::Impulse { aim: Aim::Chaser { .. }, .. } => Some(*old),
            Self::Add { position, velocity, mass } => {
                let orbit = Orbit::from_motion(Variables::Cartesian, orbit.position + position, orbit.velocity + velocity, Vector3::ZERO, orbit.mu)?;
                Some(State { orbit, mass: old.mass + mass, ..*old })
            }
            Self::Impulse { attitude, .. } => {
                // Orekit shifts the orbit to its own date, which can fail for a hyperbola, and then asks for all of its motion
                let now = || { let o = orbit.shifted(0.0)?; o.acceleration()?; Some(Place::from(&o)) };
                let (delta_v, mass) = self.kick(view.turned_by(attitude, now)?, view, Some(orbit.mu), old.mass, forward)?;
                Some(State { orbit: orbit.after_impulse(delta_v)?, mass, ..*old })
            }
        }
    }

    /// The change of the velocity by an impulse of a satellite that is turned like this, and the mass after it.
    /// `mu` is that of its orbit, if it has one.
    pub(super) fn kick(&self, rotation: Rotation, view: &View, mu: Option<f64>, mass: f64, forward: bool) -> Option<(Vector3, f64)> {
        let Self::Impulse { aim, isp, cost, .. } = *self else { return None };
        // the theories of mean elements know these frames only
        if matches!(aim, Aim::MeanSemiMajorAxis { .. }) && !matches!(view.own, Frame::Gcrf | Frame::Teme) { return None; }
        let (p, v) = view.at.motion();
        let site = Site { date: view.date, position: view.at.p, motion: [p, v], mu, earth: view.scene.earth, in_teme: view.own == Frame::Teme };
        let (delta_v, sign) = (aim.at(&site, forward)?, if forward { 1.0 } else { -1.0 });
        Some((rotation.apply_inverse(delta_v), mass * exp(-sign * cost.of(delta_v) / (G0 * isp))))
    }
}

impl View<'_> {
    /// The rotation of the satellite, or that by another law for a satellite at some place.
    pub(super) fn turned_by(&self, attitude: Option<Attitude>, at: impl FnOnce() -> Option<Place>) -> Option<Rotation> {
        Some(match attitude {
            Some(Attitude::Fixed(rotation)) => rotation,
            Some(attitude) => View { scene: &Scene { attitude, ..*self.scene }, frozen: true, facing: None, turned: None, at: at()?, ..*self }.attitude(),
            None => self.attitude(),
        })
    }
}

impl Track for Course<'_> {
    type Time = Epoch;
    /// States are found when a function asks for them.
    type State = ();
    fn at(&mut self, t: Epoch) -> At<Epoch, ()> { (t, ()) }
    fn switch(&mut self, event: usize, at: &At<Epoch, ()>) -> f64 {
        let k = self.instant(at.0);
        let mut live = std::mem::take(&mut self.live);
        let g = live[event].value(&self.look(k, false));
        self.live = live;
        if g.is_nan() && self.lacks_place(k) && self.broken.get().is_none() { self.broken.set(Some(at.0)); }
        g
    }
    fn sign(&mut self, event: usize, at: &At<Epoch, ()>) -> Option<f64> {
        self.rough?;
        let k = self.instant(at.0);
        self.ignored.set(None);
        let mut live = std::mem::take(&mut self.live);
        let g = live[event].value(&self.look(k, true));
        self.live = live;
        (g.abs() > 0.0 && self.ignored.get().is_none()).then_some(g)
    }
    fn max_check(&mut self, event: usize, at: &At<Epoch, ()>) -> Option<f64> {
        let interval = &self.watches[event].detector.interval;
        Some(interval.constant().unwrap_or_else(|| { let k = self.instant(at.0); interval.at(&self.look(k, false), self.to >= at.0) }))
    }
    fn is_lost(&self) -> bool { self.broken.get().is_some() }
    fn respond(&mut self, event: usize, at: &At<Epoch, ()>, increasing: bool, _: Action) -> Action {
        let (date, increasing) = self.live[event].told(at.0, increasing);
        self.found.push(Found { satellite: self.number, detector: event, date, change: if increasing { Change::Increasing } else { Change::Decreasing } });
        let action = self.watches[event].detector.response.to(increasing);
        if action == Action::Stop && self.watches[event].effect.is_some() { Action::ResetDerivatives } else { action }
    }
}

/// How often the state may change in one propagation. Orekit has no limit and never ends if an event comes back at once each time.
const MOST_CHANGES: usize = 100_000;

/// Whether these detectors can be used for a flight as it is now; the reason otherwise.
fn check(flight: &Flight, watches: &[Watch]) -> Result<(), &'static str> {
    if flight.in_eme2000() && !watches.is_empty() { return Err("events of navigation satellites need states in GCRF"); }
    watches.iter().try_for_each(|w| w.detector.measure.check(flight.shifts()))
}

/// Propagates satellite `number` to a date, which may be earlier, and changes its state at events. After a failure, whose date is
/// returned, the changes up to there remain, and the next propagation starts where this one did.
pub fn fly(flight: &mut Flight, scene: &Scene, rough: Option<&Scene>, watches: &[Watch], from: Option<Epoch>, to: Epoch, number: usize) -> Result<Flown, Epoch> {
    let from = from.unwrap_or(flight.start);
    check(flight, watches).map_err(|_| from)?;
    let forward = to >= from;
    let mut course = Course { flight, scene, rough, watches, live: Vec::new(), forward, to, cursor: ResonanceCursor::default(), recent: [const { None }; 4],
        rough_skies: [const { None }; 4], oldest: 0, broken: Cell::new(None), ignored: Cell::new(None), found: Vec::new(), changes: Vec::new(), number };
    let k = course.instant(from);
    course.live = watches.iter().map(|w| Live::new(&w.detector.measure, forward, Some(&course.look(k, false)))).collect();
    let end = course.run(from, to).map_err(|Lost(date)| course.broken.get().unwrap_or(date))?;
    let k = course.instant(end);
    let state = course.recent[k].as_ref().and_then(|r| r.state);
    let (Some(end), None) = (state, course.broken.get()) else { return Err(course.broken.get().unwrap_or(end)) };
    let (found, changes) = (course.found, course.changes);
    flight.start = end.date;
    Ok(Flown { found, end, changes })
}

impl Course<'_> {
    /// Returns where the propagation ends.
    fn run(&mut self, mut from: Epoch, to: Epoch) -> Result<Epoch, Lost<Epoch>> {
        let watches = self.watches;
        let mut states: Vec<_> = watches.iter().map(|Watch { detector: d, .. }| EventState::new(
            Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::Continue }, self.forward, from)).collect();
        for (i, s) in states.iter_mut().enumerate() { s.begin(i, &(from, ()), self)?; }
        for _ in 0..MOST_CHANGES {
            // Orekit computes the states at both ends first and gives up without them, even if an event would come before
            for date in [from, to] { self.instant(date); }
            if let Some(date) = self.broken.get() { return Err(Lost(date)); }
            let mut occurred = Vec::new();
            let Some((action, (date, ()))) = walk(&mut states, (from, ()), (to, ()), self, &mut occurred)? else { return Ok(to) };
            let Some(last) = occurred.last() else { return Err(Lost(date)) };
            if action == Action::Stop {
                self.found.push(Found { satellite: self.number, detector: last.event, date, change: Change::Stopped });
                return Ok(date);
            }
            // after a failure to get here the state is not the one of Orekit
            let (None, Some(effect)) = (self.broken.get(), &watches[last.event].effect) else { return Err(Lost(date)) };
            from = self.change(last, effect).ok_or(Lost(date))?;
        }
        Err(Lost(from))
    }
}

/// The same for many satellites, each with its own watches (`owned` gives their places) and its own date to go to.
#[allow(clippy::too_many_arguments)]
pub fn fly_all(flights: &mut [Flight], scene: &Scene, rough: Option<&Scene>, watches: &[Watch], owned: &[Range<usize>], from: Option<&[Epoch]>, to: &[Epoch], threads: usize)
    -> Vec<Result<Flown, Epoch>> {
    let mut out: Vec<Option<Result<Flown, Epoch>>> = vec![None; flights.len()];
    let share = flights.len().div_ceil(threads.max(1)).max(1);
    let work = |first: usize, flights: &mut [Flight], out: &mut [Option<Result<Flown, Epoch>>]| for (k, (flight, out)) in flights.iter_mut().zip(out).enumerate() {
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
