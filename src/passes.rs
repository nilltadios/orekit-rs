//! Times when satellites rise and set, enter and leave the Earth's shadow, or cross a plane, for motion on two-line
//! elements or Keplerian orbits. Results are those of Orekit's `ElevationDetector` (constant minimum, no refraction),
//! `EclipseDetector` and `NodeDetector`, with handlers that let the propagation continue.
//!
//! Orekit's analytical propagators go from start to end in a single step, which the detectors check at intervals.
use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::frames::{teme_to_gcrf_static, Earth, NutationGrid, TemeGrid};
use crate::ground::Station;
use crate::math::{Convention, Rotation, Vector3};
use crate::orbits::{Elements, Keplerian};
use crate::propagation::events::{next_check, walk, At, EventState, Lost, Track};
use crate::propagation::{Action, Event, Occurrence, Sunlight};
use crate::time::Epoch;
use crate::tle::{ResonanceCursor, Sgp4};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

/// Satellites that move in TEME, or on Keplerian orbits in GCRF, each with the date of its elements.
#[derive(Clone, Copy)]
pub enum Fleet<'a> { Tle(&'a [Sgp4]), Kepler { orbits: &'a [(Epoch, Keplerian)], mu: f64 } }

impl Fleet<'_> {
    fn len(&self) -> usize { match self { Self::Tle(t) => t.len(), Self::Kepler { orbits, .. } => orbits.len() } }
}

/// Frames whose xy plane can be crossed; `Own` is the one the satellites move in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plane { Own, Gcrf, Itrf }

/// A function whose sign changes are wanted.
#[derive(Clone, Copy, Debug)]
pub enum Target {
    /// Elevation above a station, less a minimum (rad).
    Elevation(Station, f64),
    /// Negative in full shadow; the number is a margin (rad).
    Umbra(f64),
    /// Negative in partial or full shadow.
    Penumbra(f64),
    /// Distance from a plane.
    Node(Plane),
}

#[derive(Clone, Copy, Debug)]
pub struct Watch {
    pub target: Target,
    /// Longest interval between checks (s): a shorter pass may be missed.
    pub max_check: f64,
    /// Accuracy of the time (s).
    pub threshold: f64,
    pub max_calls: u32,
}

pub struct Search<'a> {
    pub fleet: Fleet<'a>,
    pub watches: &'a [Watch],
    pub earth: &'a Earth,
    /// Speed up the frames; `None` for results bit-identical to Orekit's exact frames.
    pub grids: Option<&'a (NutationGrid, TemeGrid)>,
    pub ellipsoid: Ellipsoid,
    /// Needed for shadows.
    pub ephemeris: Option<&'a Ephemeris>,
    /// The search runs backward if `to` is before `from`.
    pub from: Epoch,
    pub to: Epoch,
    /// Watch everything during one propagation per satellite, as if all detectors were added to one propagator; else
    /// use one propagation per satellite and watch. As in Orekit, times then differ within the threshold, and an event
    /// of one watch can reveal a short excursion of another that its own checks step over.
    pub together: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found { pub satellite: usize, pub watch: usize, pub date: Epoch, pub increasing: bool }

/// A propagation that could not be completed; `watch` is the first one it was for, `date` where it broke down.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Failed { pub satellite: usize, pub watch: usize, pub date: Epoch }

/// What depends on the date only.
#[derive(Clone, Copy)]
struct Sky {
    /// TEME to GCRF, for satellites that move in TEME.
    teme: Option<Rotation>,
    itrf: Rotation,
    /// The Sun in the Earth-fixed frame.
    sun: Option<Vector3>,
}

/// Dates that propagations have in common: those checked before anything happens. Each sky is computed once, by the
/// first thread that wants it.
struct Shared { dates: Vec<Epoch>, skies: Vec<OnceLock<Sky>> }

/// Limits the memory for very long searches.
const MAX_SHARED: usize = 100_000;

impl Shared {
    fn new(search: &Search) -> Self {
        let mut intervals: Vec<f64> = search.watches.iter().map(|w| w.max_check).collect();
        intervals.sort_by(f64::total_cmp);
        intervals.dedup();
        let mut dates = vec![search.from, search.to];
        for max_check in intervals {
            let next = |&t: &Epoch| next_check(t, search.to, max_check);
            dates.extend(std::iter::successors(next(&search.from), next).take(MAX_SHARED.saturating_sub(dates.len())));
        }
        dates.sort();
        dates.dedup();
        Self { skies: dates.iter().map(|_| OnceLock::new()).collect(), dates }
    }
}

/// A satellite at one date.
#[derive(Clone, Copy)]
struct Instant { date: Epoch, shared: Option<usize>, position: Vector3, sky: Option<Sky> }

/// One satellite as seen by one thread. Remembers its positions at the shared dates and everything at the latest dates.
struct Satellite<'a> {
    search: &'a Search<'a>,
    shared: &'a Shared,
    index: usize,
    /// First of the watches in the present propagation.
    first: usize,
    cursor: ResonanceCursor,
    positions: Vec<Option<Vector3>>,
    recent: [Option<Instant>; 4],
    oldest: usize,
    /// Where the motion model stopped working.
    broken: Option<Epoch>,
}

impl<'a> Satellite<'a> {
    fn new(search: &'a Search<'a>, shared: &'a Shared) -> Self {
        Self { search, shared, index: usize::MAX, first: 0, cursor: ResonanceCursor::default(), positions: vec![None; shared.dates.len()],
            recent: [None; 4], oldest: 0, broken: None }
    }

    fn select(&mut self, index: usize) {
        if self.index == index { return; }
        self.positions.fill(None);
        (self.index, self.cursor) = (index, ResonanceCursor::default());
    }

    fn position(&mut self, date: Epoch) -> Vector3 {
        match self.search.fleet {
            Fleet::Tle(models) => {
                let model = &models[self.index];
                // decaying orbits can also give NaN without an error, which Orekit passes on to the detectors
                model.at_minutes(date.since(model.tle().epoch) / 60.0, &mut self.cursor).map_or_else(|_| {
                    self.broken.get_or_insert(date);
                    Vector3::new(f64::NAN, f64::NAN, f64::NAN)
                }, |s| s.0)
            }
            Fleet::Kepler { orbits, mu } => {
                let (start, orbit) = &orbits[self.index];
                orbit.shifted(mu, date.since(*start)).position_velocity(mu).0
            }
        }
    }

    /// Place in `recent` of the satellite's state at a date.
    fn instant(&mut self, date: Epoch) -> usize {
        if let Some(k) = self.recent.iter().position(|r| r.is_some_and(|r| r.date == date)) { return k; }
        let shared = self.shared.dates.binary_search(&date).ok();
        let position = shared.and_then(|k| self.positions[k]).unwrap_or_else(|| self.position(date));
        // failures are met again by the next propagation
        if let Some(k) = shared.filter(|_| !position.x.is_nan()) { self.positions[k] = Some(position); }
        let k = self.oldest;
        self.recent[k] = Some(Instant { date, shared, position, sky: None });
        self.oldest = (k + 1) % self.recent.len();
        k
    }

    fn sky(&mut self, k: usize) -> Sky {
        let Some(instant) = &mut self.recent[k] else { unreachable!() };
        *instant.sky.get_or_insert_with(|| match instant.shared {
            Some(k) => *self.shared.skies[k].get_or_init(|| self.search.sky(instant.date)),
            None => self.search.sky(instant.date),
        })
    }
}

impl Track for Satellite<'_> {
    type Time = Epoch;
    /// Positions are found when a function asks for them.
    type State = ();
    fn at(&mut self, t: Epoch) -> At<Epoch, ()> { (t, ()) }
    fn switch(&mut self, event: usize, at: &At<Epoch, ()>) -> f64 {
        let k = self.instant(at.0);
        let position = self.recent[k].map_or(Vector3::ZERO, |r| r.position);
        match self.search.watches[self.first + event].target {
            Target::Node(Plane::Own) => position.z,
            Target::Node(Plane::Gcrf) if matches!(self.search.fleet, Fleet::Kepler { .. }) => position.z,
            target => self.search.value(&target, position, &self.sky(k)),
        }
    }
}

impl Search<'_> {
    fn sky(&self, date: Epoch) -> Sky {
        let itrf = self.earth.gcrf_to_itrf(date, self.grids.map(|g| &g.0)).rotation;
        let shadows = self.watches.iter().any(|w| matches!(w.target, Target::Umbra(_) | Target::Penumbra(_)));
        Sky { teme: matches!(self.fleet, Fleet::Tle(_)).then(|| self.grids.map_or_else(|| teme_to_gcrf_static(date), |g| g.1.at(date))), itrf,
            sun: self.ephemeris.filter(|_| shadows).map(|e| itrf.apply(e.position(Body::Sun, Moment::new(date)))) }
    }

    fn value(&self, target: &Target, position: Vector3, sky: &Sky) -> f64 {
        let fixed = || sky.teme.map_or(sky.itrf, |q| q.compose(sky.itrf, Convention::FrameTransform)).apply(position);
        let angles = || {
            let light = Sunlight { area: 0.0, reflection: 0.0, radius: self.ellipsoid.radius, flattening: self.ellipsoid.flattening };
            light.angles(fixed(), sky.sun.unwrap_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN)))
        };
        match target {
            Target::Elevation(station, minimum) => {
                let station = station.after(sky.itrf);
                sky.teme.map_or(station, |q| station.after(q)).elevation(position) - minimum
            }
            Target::Umbra(margin) => { let a = angles(); a.separation - a.earth + a.sun + margin }
            Target::Penumbra(margin) => { let a = angles(); a.separation - a.earth - a.sun + margin }
            Target::Node(Plane::Itrf) => fixed().z,
            Target::Node(_) => sky.teme.map_or(position, |q| q.apply(position)).z,
        }
    }

    /// Finds all events, sorted by satellite and, unless they are searched together, by watch. Within that they are in
    /// the order of the search; the order of events at the same instant is not specified.
    pub fn run(&self, threads: usize) -> (Vec<Found>, Vec<Failed>) {
        let (satellites, watches, threads) = (self.fleet.len(), self.watches.len(), threads.max(1));
        if satellites * watches == 0 { return (Vec::new(), Vec::new()); }
        // few satellites are shared out by watch
        let share = if self.together { watches } else { (satellites * watches).div_ceil(4 * threads).clamp(1, watches) };
        let parts = watches.div_ceil(share);
        let (shared, next) = (Shared::new(self), AtomicUsize::new(0));
        let work = || {
            let mut satellite = Satellite::new(self, &shared);
            let (mut found, mut failed) = (Vec::new(), Vec::new());
            let (mut states, mut occurred) = (Vec::new(), Vec::new());
            loop {
                let task = next.fetch_add(1, Ordering::Relaxed);
                if task >= satellites * parts { return (found, failed); }
                satellite.select(task / parts);
                let first = task % parts * share;
                let last = watches.min(first + share);
                for first in (first..last).step_by(if self.together { watches } else { 1 }) {
                    let last = if self.together { last } else { first + 1 };
                    match self.follow(&mut satellite, first..last, &mut states, &mut occurred) {
                        Ok(()) => found.extend(occurred.iter().map(|o| Found { satellite: satellite.index, watch: first + o.event, date: o.t, increasing: o.increasing })),
                        Err(Lost(date)) => failed.push(Failed { satellite: satellite.index, watch: first, date }),
                    }
                }
            }
        };
        let (mut found, mut failed) = std::thread::scope(|s| {
            let others: Vec<_> = (1..threads.min(satellites * parts)).map(|_| s.spawn(work)).collect();
            others.into_iter().fold(work(), |mut a, j| { let b = j.join().unwrap(); a.0.extend(b.0); a.1.extend(b.1); a })
        });
        found.sort_by_key(|f| (f.satellite, if self.together { 0 } else { f.watch }));
        failed.sort_by_key(|f| (f.satellite, f.watch));
        (found, failed)
    }

    /// One propagation.
    fn follow(&self, satellite: &mut Satellite, watches: std::ops::Range<usize>, states: &mut Vec<EventState<Epoch>>,
        occurred: &mut Vec<Occurrence<Epoch>>) -> Result<(), Lost<Epoch>> {
        (satellite.first, satellite.broken, satellite.recent) = (watches.start, None, [None; 4]);
        occurred.clear();
        states.clear();
        states.extend(self.watches[watches].iter().map(|w| EventState::new(
            Event { max_check: w.max_check, threshold: w.threshold, max_calls: w.max_calls, action: Action::Continue }, self.to >= self.from, self.from)));
        let (from, to) = ((self.from, ()), (self.to, ()));
        for (i, s) in states.iter_mut().enumerate() { s.begin(i, &from, satellite); }
        let end = walk(states, from, to, satellite, occurred);
        satellite.broken.map_or(end.map(|_| ()), |date| Err(Lost(date)))
    }
}
