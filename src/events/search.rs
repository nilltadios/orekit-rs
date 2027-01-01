//! Finding the events of satellites that move by formula. Orekit's analytical propagators go from start to end in a
//! single step, which the detectors check at intervals.
use super::live::Live;
use super::scene::{Broken, Fleet, Place, Scene, Sky, View};
use super::{Change, Detector, Interval, Measure, Response};
use crate::errors::Error;
use crate::frames::{Conventions, Earth, NutationGrid, TemeGrid};
use crate::math::Vector3;
use crate::orbits::Keplerian;
use crate::propagation::events::{next_check, walk, At, EventState, Lost, Track};
use crate::propagation::{Action, Event, Occurrence};
use crate::time::Epoch;
use crate::tle::ResonanceCursor;
use std::slice;
use std::sync::atomic::{AtomicUsize, Ordering};

pub struct Search<'a> {
    pub fleet: Fleet<'a>,
    pub detectors: &'a [Detector],
    pub scene: Scene<'a>,
    /// The search runs backward if `to` is before `from`.
    pub from: Epoch,
    pub to: Epoch,
    /// Watch everything during one propagation per satellite, as if all detectors were added to one propagator; else
    /// use one propagation per satellite and detector. As in Orekit, times then differ within the threshold, and an event
    /// of one detector can reveal a short excursion of another that its own checks step over.
    pub together: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found { pub satellite: usize, pub detector: usize, pub date: Epoch, pub change: Change }

/// A propagation that could not be completed; `detector` is the first one it was for, `date` where it broke down.
#[derive(Clone, Debug, PartialEq)]
pub struct Failed { pub satellite: usize, pub detector: usize, pub date: Epoch, pub why: Error }

/// Where the motion of one satellite breaks down, and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Halt { pub date: Epoch, pub why: Error }

impl From<Halt> for Error { fn from(halt: Halt) -> Self { halt.why } }
impl From<Lost<Epoch>> for Halt { #[cold] fn from(lost: Lost<Epoch>) -> Self { Self { date: lost.at(), why: lost.error() } } }
impl From<&(Epoch, Error)> for Halt { #[cold] fn from((date, why): &(Epoch, Error)) -> Self { Self { date: *date, why: why.clone() } } }

/// Dates that propagations have in common: those checked before anything happens. Each part of a sky is computed once, by
/// the first thread that wants it.
struct Shared { dates: Vec<Epoch>, skies: Vec<Sky>, /// With interpolated frames, empty if they are not used.
    rough: Vec<Sky> }

/// Limits the memory for very long searches.
const MAX_SHARED: usize = 100_000;

impl Interval {
    /// If it is the same for all satellites.
    pub(super) fn constant(&self) -> Option<f64> {
        match self {
            Self::Constant(x) => Some(*x),
            Self::Shortest(all) => all.iter().try_fold(f64::INFINITY, |a, i| Some(a.min(i.constant()?))),
            _ => None,
        }
    }
}

impl Shared {
    fn new(search: &Search) -> Self {
        let mut intervals: Vec<f64> = search.detectors.iter().filter_map(|d| d.interval.constant()).collect();
        intervals.sort_by(f64::total_cmp);
        intervals.dedup();
        let mut dates = vec![search.from, search.to];
        for max_check in intervals {
            let next = |&t: &Epoch| next_check(t, search.to, max_check);
            dates.extend(std::iter::successors(next(&search.from), next).take(MAX_SHARED.saturating_sub(dates.len())));
        }
        dates.sort();
        dates.dedup();
        Self { skies: dates.iter().map(|&d| Sky::new(d)).collect(), rough: Vec::new(), dates }
    }
}

/// A satellite at one date; the sky is kept here unless it is shared.
struct Instant { date: Epoch, shared: Option<usize>, place: Place, sky: Option<[Sky; 2]> }

/// One satellite as seen by one thread. Remembers its positions at the shared dates and everything at the latest dates.
struct Satellite<'a> {
    search: &'a Search<'a>,
    shared: &'a Shared,
    /// With interpolated frames, for finding signs quickly.
    rough: Option<&'a Scene<'a>>,
    index: usize,
    cursor: ResonanceCursor,
    places: Vec<Option<Place>>,
    /// The orbits from which the motion goes on, each from its date.
    restarts: Vec<(Epoch, Keplerian)>,
    recent: [Option<Instant>; 4],
    oldest: usize,
    /// Where the motion model or a detector stopped working.
    broken: Broken,
    /// The same while looking for signs, which is of no consequence.
    ignored: Broken,
}

impl<'a> Satellite<'a> {
    fn new(search: &'a Search<'a>, shared: &'a Shared, rough: Option<&'a Scene<'a>>) -> Self {
        Self { search, shared, rough, index: usize::MAX, cursor: ResonanceCursor::default(), places: vec![None; shared.dates.len()], restarts: Vec::new(),
            recent: [const { None }; 4], oldest: 0, broken: Broken::new(), ignored: Broken::new() }
    }

    fn select(&mut self, index: usize) {
        if self.index == index { return; }
        self.places.fill(None);
        (self.index, self.cursor) = (index, ResonanceCursor::default());
    }

    /// Goes on from the orbit at a date, if the motion is Keplerian. Others are not changed by a restart.
    fn restart(&mut self, date: Epoch) {
        let place = self.view(date).at;
        let (Some(orbit), Fleet::Kepler { .. }) = (place.orbit, &self.search.fleet) else { return };
        self.restarts.push((date, orbit));
        self.places.fill(None);
        self.recent = [const { None }; 4];
    }

    fn compute(&mut self, date: Epoch) -> Place {
        let (fleet, forward) = (&self.search.fleet, self.search.to >= self.search.from);
        let known = self.restarts.iter().rev().find(|r| if forward { r.0 <= date } else { date < r.0 });
        let place = match known { Some(from) => Fleet::Kepler { orbits: slice::from_ref(from), mu: fleet.mu() }.at(0, date, &mut self.cursor), None => fleet.at(self.index, date, &mut self.cursor) };
        place.unwrap_or_else(|| {
            self.broken.get_or_init(|| (date, Error::told("there is no state at this date")));
            let nan = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
            Place { p: nan, v: nan, a: None, orbit: None, paired: None }
        })
    }

    /// The satellite as detectors see it at a date.
    fn view(&mut self, date: Epoch) -> View<'_> {
        let k = self.instant(date);
        self.look(k, false)
    }
    /// The same with interpolated frames, if they are used.
    fn rough(&mut self, date: Epoch) -> Option<View<'_>> {
        self.rough?;
        let k = self.instant(date);
        Some(self.look(k, true))
    }

    /// Finds a date among the latest ones, or puts it there.
    fn instant(&mut self, date: Epoch) -> usize {
        let known = self.recent.iter().position(|r| r.as_ref().is_some_and(|r| r.date == date));
        known.unwrap_or_else(|| {
            let shared = self.shared.dates.binary_search(&date).ok();
            let place = shared.and_then(|k| self.places[k]).unwrap_or_else(|| self.compute(date));
            // failures are met again by the next propagation
            if let Some(k) = shared.filter(|_| !place.p.x.is_nan()) { self.places[k] = Some(place); }
            let k = self.oldest;
            self.recent[k] = Some(Instant { date, shared, place, sky: if shared.is_some() { None } else { Some([Sky::new(date), Sky::new(date)]) } });
            self.oldest = (k + 1) % self.recent.len();
            k
        })
    }

    fn look(&self, k: usize, rough: bool) -> View<'_> {
        let Some(Instant { date, shared, place, sky }) = &self.recent[k] else { unreachable!() };
        let skies = if rough { &self.shared.rough } else { &self.shared.skies };
        let sky = sky.as_ref().map(|s| &s[rough as usize]).or_else(|| shared.map(|k| &skies[k]));
        let Some(sky) = sky else { unreachable!() };
        let fleet = &self.search.fleet;
        let (scene, broken) = match self.rough.filter(|_| rough) { Some(scene) => (scene, &self.ignored), None => (&self.search.scene, &self.broken) };
        View { scene, sky, date: *date, own: fleet.moves_in(), seen: None, mu: fleet.mu(), at: *place, facing: None, whole: None, frozen: false, turned: None, alone: None, rough, broken }
    }
}

/// One propagation of a satellite.
struct Flight<'s, 'a> {
    satellite: &'s mut Satellite<'a>,
    /// Number of the first detector.
    first: usize,
    live: Vec<Live<'a>>,
    found: &'s mut Vec<Found>,
}

impl Track for Flight<'_, '_> {
    type Time = Epoch;
    /// Positions are found when a function asks for them.
    type State = ();
    fn at(&mut self, t: Epoch) -> At<Epoch, ()> { (t, ()) }
    fn switch(&mut self, event: usize, at: &At<Epoch, ()>) -> f64 { self.live[event].value(&self.satellite.view(at.0)) }
    fn sign(&mut self, event: usize, at: &At<Epoch, ()>) -> Option<f64> {
        self.satellite.ignored.set(None);
        let g = self.live[event].value(&self.satellite.rough(at.0)?);
        (g.abs() > 0.0 && self.satellite.ignored.get().is_none()).then_some(g)
    }
    fn max_check(&mut self, event: usize, at: &At<Epoch, ()>) -> Option<f64> {
        let search = self.satellite.search;
        let interval = &search.detectors[self.first + event].interval;
        Some(interval.constant().unwrap_or_else(|| interval.at(&self.satellite.view(at.0), search.to >= search.from)))
    }
    fn is_lost(&self) -> bool { self.satellite.broken.get().is_some() }
    fn respond(&mut self, event: usize, at: &At<Epoch, ()>, increasing: bool, _: Action) -> Action {
        let detector = self.first + event;
        let (date, increasing) = self.live[event].told(at.0, increasing);
        self.found.push(Found { satellite: self.satellite.index, detector, date, change: if increasing { Change::Increasing } else { Change::Decreasing } });
        self.satellite.search.detectors[detector].response.to(increasing)
    }
}

impl Response {
    /// What to do about an event of this direction.
    pub(crate) fn to(self, increasing: bool) -> Action {
        match self {
            Self::Stop => Action::Stop,
            Self::StopIncreasing | Self::StopIncreasingElseRestart if increasing => Action::Stop,
            Self::StopDecreasing | Self::StopDecreasingElseRestart if !increasing => Action::Stop,
            Self::Restart | Self::StopIncreasingElseRestart | Self::StopDecreasingElseRestart => Action::ResetDerivatives,
            _ => Action::Continue,
        }
    }
}

impl Search<'_> {
    /// Initial value and check interval of each detector for a single satellite.
    pub fn sample(&self) -> Option<Vec<[f64; 2]>> {
        if self.fleet.len() != 1 { return None; }
        let shared = Shared { dates: Vec::new(), skies: Vec::new(), rough: Vec::new() };
        let mut satellite = Satellite::new(self, &shared, None);
        satellite.select(0);
        let view = satellite.view(self.from);
        let forward = self.to >= self.from;
        let values = self.detectors.iter().map(|d| {
            let mut live = Live::new(&d.measure, forward, Some(&view));
            [live.value(&view), d.interval.at(&view, forward)]
        }).collect();
        view.broken.get().is_none().then_some(values)
    }

    /// Finds all events, sorted by satellite and, unless they are searched together, by detector. Within that they are in
    /// the order of the search. Fails if a detector cannot be used for these satellites.
    pub fn run(&self, threads: usize) -> Result<(Vec<Found>, Vec<Failed>), &'static str> {
        let shifts = matches!(self.fleet, Fleet::Tle(_) | Fleet::Kepler { .. });
        for d in self.detectors { d.measure.check(shifts)?; }
        let (satellites, detectors, threads) = (self.fleet.len(), self.detectors.len(), threads.max(1));
        if satellites * detectors == 0 { return Ok((Vec::new(), Vec::new())); }
        // few satellites are shared out by detector
        let share = if self.together { detectors } else { (satellites * detectors).div_ceil(4 * threads).clamp(1, detectors) };
        let parts = detectors.div_ceil(share);
        let (mut shared, next) = (Shared::new(self), AtomicUsize::new(0));
        let scene = &self.scene;
        let worthwhile = scene.grids.is_none() && Self::quick(scene.earth, shared.dates.len(), self.to.since(self.from));
        let grids = worthwhile.then(|| (NutationGrid::new(self.from, self.to), TemeGrid::new(self.from, self.to)));
        let rough = grids.as_ref().map(|g| Scene { grids: Some(g), ..*scene });
        if worthwhile { shared.rough = shared.dates.iter().map(|&d| Sky::new(d)).collect(); }
        let (shared, rough) = (&shared, rough.as_ref());
        let work = || {
            let mut satellite = Satellite::new(self, shared, rough);
            let (mut found, mut failed) = (Vec::new(), Vec::new());
            loop {
                let task = next.fetch_add(1, Ordering::Relaxed);
                if task >= satellites * parts { return (found, failed); }
                satellite.select(task / parts);
                let first = task % parts * share;
                let last = detectors.min(first + share);
                for first in (first..last).step_by(if self.together { detectors } else { 1 }) {
                    let before = found.len();
                    if let Err(Halt { date, why }) = self.follow(&mut satellite, first..if self.together { last } else { first + 1 }, &mut found, &mut Vec::new()) {
                        found.truncate(before);
                        failed.push(Failed { satellite: satellite.index, detector: first, date, why });
                    }
                }
            }
        };
        let (mut found, mut failed) = std::thread::scope(|s| {
            let others: Vec<_> = (1..threads.min(satellites * parts)).map(|_| s.spawn(work)).collect();
            others.into_iter().fold(work(), |mut a, j| { let b = j.join().unwrap(); a.0.extend(b.0); a.1.extend(b.1); a })
        });
        found.sort_by_key(|f| (f.satellite, if self.together { 0 } else { f.detector }));
        failed.sort_by_key(|f| (f.satellite, f.detector));
        Ok((found, failed))
    }

    /// Whether tables of the frames, ten dates and then one for every three hours, save more than they cost.
    pub(crate) fn quick(earth: &Earth, dates: usize, span: f64) -> bool {
        earth.eop.conventions == Conventions::Iers2010 && dates as f64 > 30.0 + span.abs() / 5000.0
    }

    /// What happens to the first satellite if everything is watched together, as the detectors themselves see it: with the date where the
    /// event is found and the change of the filtered measure. Fails with the date where that breaks down.
    pub(crate) fn occurrences(&self) -> Result<Vec<Occurrence<Epoch>>, Halt> {
        let shared = Shared::new(self);
        let mut satellite = Satellite::new(self, &shared, None);
        satellite.select(0);
        let mut occurred = Vec::new();
        self.follow(&mut satellite, 0..self.detectors.len(), &mut Vec::new(), &mut occurred)?;
        Ok(occurred)
    }

    /// One propagation.
    fn follow<'a>(&'a self, satellite: &mut Satellite<'a>, detectors: std::ops::Range<usize>, found: &mut Vec<Found>, occurred: &mut Vec<Occurrence<Epoch>>)
        -> Result<(), Halt> {
        satellite.broken.take();
        satellite.recent = [const { None }; 4];
        if !satellite.restarts.is_empty() { satellite.places.fill(None); }
        satellite.restarts.clear();
        let (forward, first) = (self.to >= self.from, detectors.start);
        let used = &self.detectors[detectors];
        let live = used.iter().map(|d| Live::new(&d.measure, forward, Some(&satellite.view(self.from)))).collect();
        let mut states: Vec<_> = used.iter().map(|d| EventState::new(
            Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::Continue }, forward, self.from)).collect();
        let (from, to) = ((self.from, ()), (self.to, ()));
        let mut flight = Flight { satellite, first, live, found };
        let begun = states.iter_mut().enumerate().try_for_each(|(i, s)| s.begin(i, &from, &mut flight));
        let end = begun.and_then(|()| {
            let mut from = from;
            loop {
                match walk(&mut states, from, to, &mut flight, occurred)? {
                    Some((Action::ResetDerivatives, at)) => {
                        flight.satellite.restart(at.0);
                        for l in &mut flight.live { l.restart(self.to >= at.0); }
                        from = at;
                    }
                    end => return Ok(end),
                }
            }
        });
        let Flight { satellite, found, .. } = flight;
        if let Some(broken) = satellite.broken.get() { return Err(match &end { Err(lost) if lost.is_root() => Halt { date: lost.at(), why: lost.error() }, _ => broken.into() }); }
        if let (Some((_, (date, ()))), Some(&last)) = (end?, found.last()) { found.push(Found { date, change: Change::Stopped, ..last }); }
        Ok(())
    }
}

impl Measure {
    /// Whether it can be used; `shifts` tells if the motion around a date is Keplerian.
    pub(crate) fn check(&self, shifts: bool) -> Result<(), &'static str> {
        match self {
            Self::Not(m) | Self::Slope { of: m, .. } => m.check(shifts),
            Self::Enabled { of, when } => of.check(shifts).and(when.check(shifts)),
            Self::All(m) | Self::Any(m) => m.iter().try_for_each(|m| m.check(shifts)),
            Self::Shifted { .. } | Self::Angle(_) if !shifts => Err("shifted events and position angles need two-line elements or Keplerian orbits"),
            Self::Shifted { of, .. } => if of.turns() { Err("events of the attitude cannot be shifted") } else { of.check(shifts) },
            _ => Ok(()),
        }
    }

    /// Whether it needs the frame of the satellite to turn into the Earth-fixed one with its rate, as derivatives give that.
    pub(super) fn glides(&self) -> bool {
        match self {
            Self::Not(m) | Self::Slope { of: m, .. } | Self::Shifted { of: m, .. } => m.glides(),
            Self::Enabled { of, when } => of.glides() || when.glides(),
            Self::All(m) | Self::Any(m) => m.iter().any(Self::glides),
            _ => matches!(self, Self::LatitudeRate | Self::LongitudeRate | Self::SeparationRate { .. }),
        }
    }

    /// Whether Orekit's integrators show it states whose attitude has no rate. A predicate is taken to be one that does not say
    /// what it depends on, which is the default.
    pub(super) fn frozen(&self) -> bool {
        match self {
            Self::Enabled { .. } => false,
            Self::Not(m) | Self::Slope { of: m, .. } | Self::Shifted { of: m, .. } => m.frozen(),
            Self::All(m) | Self::Any(m) => m.iter().all(Self::frozen),
            _ => true,
        }
    }

    /// Whether it looks at states that are shifted.
    pub(super) fn shifts(&self) -> bool {
        match self {
            Self::Shifted { .. } => true,
            Self::Not(m) | Self::Slope { of: m, .. } => m.shifts(),
            Self::Enabled { of, when } => of.shifts() || when.shifts(),
            Self::All(m) | Self::Any(m) => m.iter().any(Self::shifts),
            _ => false,
        }
    }

    /// Whether it depends on the attitude.
    pub(crate) fn turns(&self) -> bool {
        match self {
            Self::InView { .. } | Self::Footprint(_) => true,
            Self::Not(m) | Self::Slope { of: m, .. } | Self::Shifted { of: m, .. } => m.turns(),
            Self::Enabled { of, when } => of.turns() || when.turns(),
            Self::All(m) | Self::Any(m) => m.iter().any(Self::turns),
            _ => false,
        }
    }
}
