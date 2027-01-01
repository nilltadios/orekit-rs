//! Events. Detectors arrive as a list of 64-bit integers, in which a double stands as its bits, a date as seconds and
//! attoseconds, and a choice as its number in the order of the `match` that reads it.
use super::analytical::Models;
use super::maneuvers::{attitude, propagate_maneuvers, Maneuver};
use super::partials::Derivatives;
use super::{Context, Job, Settings};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Angle, Cap, Dates, Detector, Driven, Ellipse, Field, Fleet, Footprint, Frame, Interval, Limit, Mask, Measure, Object, Polygon, Refraction, Response, Scene, Search, Site, Turn, Watching, Zone};
use crate::frames::{Earth, EarthFrame, NutationGrid, TemeGrid};
use crate::magnetic::MagneticModels;
use crate::math::sphere::{Point, Region};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::propagation::Failure;
use crate::time::{Epoch, TimeOffset};
use crate::tle::Sgp4;
use super::slice;
use std::sync::Mutex;

/// What is still to be read; every method gives `None` if it makes no sense.
pub(super) struct Reader<'a> { rest: std::slice::Iter<'a, i64>, ellipsoid: Ellipsoid, ephemeris: Option<&'a Ephemeris>, place: Option<&'a super::tree::Place<'a>> }

impl<'a> Reader<'a> {
    pub fn new(code: &'a [i64], ellipsoid: Ellipsoid) -> Self { Self { rest: code.iter(), ellipsoid, ephemeris: None, place: None } }
    /// The same with an ephemeris, for frames of two bodies.
    pub fn with(self, ephemeris: Option<&'a Ephemeris>) -> Self { Self { ephemeris, ..self } }
    /// The same in a tree of frames.
    pub fn within(self, place: Option<&'a super::tree::Place<'a>>) -> Self { Self { place, ..self } }
    pub fn at_end(&self) -> bool { self.rest.as_slice().is_empty() }
    pub fn int(&mut self) -> Option<i64> { self.rest.next().copied() }
    pub fn peek(&self) -> Option<i64> { self.rest.as_slice().first().copied() }
    pub fn flag(&mut self) -> Option<bool> { Some(self.int()? != 0) }
    pub fn double(&mut self) -> Option<f64> { Some(f64::from_bits(self.int()? as u64)) }
    pub fn date(&mut self) -> Option<Epoch> { Some(Epoch(TimeOffset { seconds: self.int()?, attos: self.int()? })) }
    /// A text: how many bytes of UTF-8 it has, and then eight of them in each number.
    pub fn text(&mut self) -> Option<String> {
        let n = usize::try_from(self.int()?).ok()?;
        let mut bytes = Vec::new();
        while bytes.len() < n { bytes.extend(self.int()?.to_le_bytes()); }
        bytes.truncate(n);
        String::from_utf8(bytes).ok()
    }
    pub fn vector(&mut self) -> Option<Vector3> { Some(Vector3::new(self.double()?, self.double()?, self.double()?)) }

    pub fn list<T>(&mut self, mut item: impl FnMut(&mut Self) -> Option<T>) -> Option<Vec<T>> { (0..self.int()?).map(|_| item(self)).collect() }

    fn station(&mut self) -> Option<Site> {
        let Vector3 { x: latitude, y: longitude, z: altitude } = self.vector()?;
        Some(Site::new(&self.ellipsoid, latitude, longitude, altitude))
    }
    fn frame(&mut self) -> Option<Frame> {
        Some(match self.int()? {
            0 => Frame::Own, 1 => Frame::Gcrf, 2 => Frame::Teme, 3 => Frame::Itrf, 4 => Frame::Moon,
            // the frame of a body as the caller describes it
            -1 => {
                let numbers = [(); 8].map(|()| self.int());
                let f = unsafe { std::mem::transmute::<[i64; 8], super::bodies::FrameOf>(numbers.into_iter().collect::<Option<Vec<_>>>()?.try_into().ok()?) };
                Frame::Of(super::bodies::frame(self.ephemeris?, f)?)
            }
            // the frame of a tree by its number there
            -2 => Frame::Tree(self.place?.frame(self.int()?)?),
            id => Frame::Earth(EarthFrame::from_id(i32::try_from(id).ok()?.checked_sub(5)?)?),
        })
    }
    fn object(&mut self) -> Option<Object> {
        Some(match self.int()? {
            0 => Object::Body(*Body::ALL.get(usize::try_from(self.int()?).ok()?)?),
            1 => Object::Station(self.station()?),
            2 => Object::Other(usize::try_from(self.int()?).ok()?),
            _ => return None,
        })
    }
    fn provider(&mut self) -> Option<crate::events::Provider> {
        use crate::events::Provider;
        Some(match self.int()? {
            0 => Provider::Body(*Body::ALL.get(usize::try_from(self.int()?).ok()?)?),
            1 => {
                let p = self.vector()?;
                Provider::station(&self.ellipsoid, p.x, p.y, p.z)
            }
            _ => return None,
        })
    }
    fn air(&mut self) -> Option<Option<Refraction>> {
        Some(match self.int()? {
            0 => None,
            1 => Some(Refraction::new(self.double()?, self.double()?)),
            2 => Some(Refraction::itu_p834(self.double()?)),
            _ => return None,
        })
    }
    pub fn field(&mut self) -> Option<Field> {
        Some(match self.int()? {
            0 => Field::Circle { centre: self.vector()?, half: self.double()?, margin: self.double()? },
            1 => {
                let (centre, meridian, radius) = (self.vector()?, self.vector()?, self.double()?);
                let (sides, inside, margin) = (usize::try_from(self.int()?).ok()?, self.flag()?, self.double()?);
                Field::Polygon { shape: Polygon::regular(centre, meridian, radius, sides, inside).ok()?, margin }
            }
            3 => {
                let margin = self.double()?;
                let (region, cap) = self.region()?;
                let cap = crate::math::sphere::Cap { center: cap.centre, radius: cap.radius, support: Vec::new() };
                Field::Region(Box::new(crate::events::FieldOfView::with_cap(&region, cap, margin).ok()?))
            }
            2 => Field::Ellipse { shape: Ellipse::new(self.vector()?, self.vector()?, [self.double()?, self.double()?]).ok()?, margin: self.double()? },
            _ => return None,
        })
    }

    pub fn interval(&mut self, depth: u32) -> Option<Interval> {
        if depth == 0 { return None; }
        Some(match self.int()? {
            0 => Interval::Constant(self.double()?),
            1 => Interval::Period { limit: self.double()?, share: self.double()? },
            2 => Interval::Dates { gap: self.double()?, dates: self.list(Self::date)? },
            4 => Interval::Apside(match self.int()? {
                0 => crate::events::Apside::Either, 1 => crate::events::Apside::Periapsis, 2 => crate::events::Apside::Apoapsis, _ => return None,
            }),
            5 => Interval::Elevation { station: self.station()?.station, lower: self.double()?, upper: self.double()?, fine: self.double()? },
            3 => Interval::Shortest(self.list(|r| r.interval(depth - 1))?),
            6 => Interval::half_gap(&self.list(Self::date)?),
            7 => Interval::next_of(&self.list(Self::date)?),
            8 => Interval::near_horizon(self.station()?.station, self.double()?),
            _ => return None,
        })
    }

    fn measure(&mut self, depth: u32) -> Option<Measure> {
        if depth == 0 { return None; }
        let part = |r: &mut Self| r.measure(depth - 1);
        let boxed = |r: &mut Self| Some(Box::new(part(r)?));
        Some(match self.int()? {
            0 => Measure::Apside,
            1 => Measure::Node(self.frame()?),
            2 => Measure::Plane(self.frame()?, self.vector()?),
            3 => Measure::Altitude(self.double()?),
            4 => Measure::Latitude(self.double()?),
            5 => Measure::Longitude(self.double()?),
            6 => Measure::LongitudeCrossing(self.double()?),
            7 => Measure::LatitudeRange(self.double()?, self.double()?),
            8 => Measure::LongitudeRange(self.double()?, self.double()?),
            9 => Measure::Date(self.date()?),
            10 => { let gap = self.double()?; Measure::Dates(Dates::new(&self.list(Self::date)?, gap).ok()?) }
            11 => Measure::Between(self.date()?, self.date()?),
            12 => Measure::Elevation { station: self.station()?, minimum: self.double()?, air: self.air()? },
            13 => {
                let (station, air) = (self.station()?, self.air()?);
                let points = self.list(|r| Some([r.double()?, r.double()?]))?;
                Measure::Masked { station, mask: Mask::new(&points).ok()?, air }
            }
            14 => Measure::Culmination(self.station()?),
            15 => Measure::Night { station: self.station()?, sun: self.object()?, dusk: self.double()?, air: self.air()? },
            16 => Measure::Eclipse { light: self.object()?, radius: self.double()?, by: self.frame()?,
                body: Ellipsoid { radius: self.double()?, flattening: self.double()? }, umbra: self.flag()?, margin: self.double()? },
            17 => Measure::Cylinder { sun: self.object()?, radius: self.double()? },
            18 => Measure::Beta { sun: self.object()?, frame: self.frame()?, limit: self.double()? },
            19 => Measure::Alignment { with: self.object()?, angle: self.double()? },
            20 => Measure::Separation { beacon: self.object()?, observer: self.object()?, angle: self.double()? },
            39 => Measure::SeparationRate { beacon: self.provider()?, observer: self.provider()? },
            21 => Measure::SeparationSeen { objects: [self.object()?, self.object()?], angle: self.double()? },
            22 => Measure::Distance(self.object()?, self.double()?),
            23 => Measure::Approach(self.object()?),
            24 => Measure::DirectView(self.object()?, self.double()?),
            25 => Measure::InView { object: self.object()?, radius: self.double()?, wholly: self.flag()?, field: self.field()? },
            26 => Measure::Seen { from: if self.flag()? { Some(self.station()?.station) } else { None }, field: self.field()? },
            27 => Measure::Angle(Turn {
                angle: *[Angle::Anomaly, Angle::Latitude, Angle::Longitude].get(usize::try_from(self.int()?).ok()?)?,
                kind: Anomaly::from_id(i32::try_from(self.int()?).ok()?)?,
                value: self.double()?, threshold: self.double()?, max_calls: u32::try_from(self.int()?).ok()?,
            }),
            28 => Measure::Not(boxed(self)?),
            29 => Measure::All(self.list(part)?),
            30 => Measure::Any(self.list(part)?),
            31 => Measure::Shifted { increasing: self.double()?, decreasing: self.double()?, keep_date: self.flag()?, of: boxed(self)? },
            32 => Measure::Slope { increasing: self.flag()?, of: boxed(self)? },
            33 => Measure::Enabled { of: boxed(self)?, when: boxed(self)? },
            34 => Measure::LatitudeRate,
            35 => Measure::LongitudeRate,
            36 => Measure::Magnetic { model: usize::try_from(self.int()?).ok()?, below: self.flag()?, limit: self.double()? },
            37 => { let (margin, (region, cap)) = (self.double()?, self.region()?); Measure::Zone(Box::new(Zone::new(&region, cap, margin).ok()?)) }
            38 => {
                let body = Ellipsoid { radius: self.double()?, flattening: self.double()? };
                let (step, field, (region, cap)) = (self.double()?, self.field()?, self.region()?);
                Measure::Footprint(Box::new(Footprint::new(body, &region, cap, step, field).ok()?))
            }
            _ => return None,
        })
    }

    /// A region on the unit sphere and the smallest cap around it.
    fn region(&mut self) -> Option<(Region, Cap)> {
        let tolerance = self.double()?;
        let centre = Point { theta: self.double()?, phi: self.double()?, vector: self.vector()? };
        let radius = self.double()?;
        Some((Region::from_numbers(&self.list(Self::double)?, tolerance)?, Cap { centre, radius }))
    }

    fn response(&mut self) -> Option<Response> {
        use Response::*;
        [Continue, Stop, StopIncreasing, StopDecreasing, Restart, StopIncreasingElseRestart, StopDecreasingElseRestart]
            .get(usize::try_from(self.int()?).ok()?).copied()
    }

    pub fn detector(&mut self) -> Option<Detector> {
        const DEPTH: u32 = 50;
        Some(Detector { threshold: self.double()?, max_calls: u32::try_from(self.int()?).ok()?,
            response: self.response()?,
            interval: self.interval(DEPTH)?, measure: self.measure(DEPTH)? })
    }

    /// An interval by its limits, or its middle and duration, and what is done to it: a number from 0 to 3 is set, or selected or not.
    fn driven(&mut self) -> Option<Driven> {
        let mut driven = if self.flag()? { Driven::around(self.date()?, self.double()?) } else { Driven::new(self.date()?, self.date()?) };
        self.list(|r| {
            let limit = *[Limit::Start, Limit::Stop, Limit::Median, Limit::Duration].get(usize::try_from(r.int()?).ok()?)?;
            if r.flag()? { let value = r.double()?; driven.set(limit, value); Some(()) } else { let on = r.flag()?; driven.select(limit, on).then_some(()) }
        })?;
        Some(driven)
    }
}

/// Describes an interval as its start, its stop, the seconds by which these and the middle have moved from their first dates and the
/// duration, with the settings of its detector: accuracy (s), number of calls and shortest gap (s). Returns 1 if it makes no sense or something
/// is selected that Orekit refuses.
/// # Safety
/// `code` must point to `length` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_driven_interval(length: usize, code: *const i64, dates: &mut [Epoch; 2], values: &mut [f64; 4], settings: &mut [f64; 3]) -> i32 {
    let mut reader = Reader::new(unsafe { slice::from_raw_parts(code, length) }, Ellipsoid { radius: 0.0, flattening: 0.0 });
    let Some(driven) = reader.driven().filter(|_| reader.at_end()) else { return 1 };
    let detector = driven.detector();
    *dates = driven.dates();
    *values = [Limit::Start, Limit::Stop, Limit::Median, Limit::Duration].map(|l| driven.value(l));
    *settings = [detector.threshold, detector.max_calls.into(), if let Interval::Dates { gap, .. } = detector.interval { gap } else { f64::NAN }];
    0
}

/// All detectors in a list that starts with their number, or `None` if it makes no sense.
fn detectors<'a>(code: &'a [i64], ellipsoid: Ellipsoid, ephemeris: Option<&'a Ephemeris>, place: Option<&'a super::tree::Place<'a>>) -> Option<Vec<Detector>> {
    let mut reader = Reader::new(code, ellipsoid).with(ephemeris).within(place);
    let detectors = reader.list(Reader::detector)?;
    reader.at_end().then_some(detectors)
}

/// Satellites: `kind` is 0 for two-line elements and 1 for analytical models, both behind `models`, or 2 for `n` Keplerian
/// orbits in GCRF, with mean anomaly at `starts`. `mu` is the central attraction, except for two-line elements.
#[repr(C)]
pub struct Moving { kind: i64, models: *const std::ffi::c_void, pub(super) mu: f64, n: usize, elements: *const [f64; 6], starts: *const Epoch }

pub(super) type Orbits = Vec<(Epoch, Keplerian)>;

impl Moving {
    pub(super) unsafe fn orbits(&self) -> Orbits {
        if self.kind != 2 || self.n == 0 { return Vec::new(); }
        let (elements, starts) = unsafe { (slice::from_raw_parts(self.elements, self.n), slice::from_raw_parts(self.starts, self.n)) };
        starts.iter().zip(elements).map(|(&d, &e)| (d, Keplerian::new(e, Anomaly::Mean))).collect()
    }
    pub(super) unsafe fn fleet<'a>(&self, orbits: &'a Orbits) -> Fleet<'a> {
        let mu = self.mu;
        match self.kind {
            0 => Fleet::Tle(unsafe { &*self.models.cast::<Vec<Sgp4>>() }),
            1 => match unsafe { &*self.models.cast::<Models>() } {
                Models::BrouwerLyddane(models) => Fleet::BrouwerLyddane { models, mu },
                Models::EcksteinHechler(models) => Fleet::EcksteinHechler { models, mu },
            },
            _ => Fleet::Kepler { orbits, mu },
        }
    }
}

/// Initial values and check intervals, one pair per detector.
/// # Safety
/// The same inputs as for `orekit_rs_events_find`, with one satellite and space for `count` pairs.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_events_sample(ctx: &Context, watcher: &Watcher, fleet: &Moving, span: &[Epoch; 2],
    count: usize, out: *mut [f64; 2]) -> i32 {
    let orbits = unsafe { [fleet.orbits(), watcher.others.orbits()] };
    let Some((detectors, scene)) = (unsafe { watcher.read(&ctx.earth, &None, &orbits[1]) }) else { return -1 };
    if detectors.len() != count { return -1; }
    let search = Search { fleet: unsafe { fleet.fleet(&orbits[0]) }, detectors: &detectors, scene, from: span[0], to: span[1], together: true };
    let Some(values) = search.sample() else { return 1 };
    unsafe { std::ptr::copy_nonoverlapping(values.as_ptr(), out, count) };
    0
}

/// Detectors in `code` and what they need: the shape of the Earth, bodies, the satellites that they compare the watched ones with,
/// and the attitude of those that they watch.
#[repr(C)]
pub struct Watcher<'a> { radius: f64, flattening: f64, ephemeris: Option<&'a Ephemeris>, pub(super) others: &'a Moving, attitude: i64, axes: [f64; 4],
    magnetic: [Option<&'a MagneticModels>; 2], length: usize, code: *const i64 }

pub(super) type Grids = Option<(NutationGrid, TemeGrid)>;

impl<'a> Watcher<'a> {
    /// `orbits` are those of the others.
    pub(super) unsafe fn read(&self, earth: &'a Earth, grids: &'a Grids, orbits: &'a Orbits) -> Option<(Vec<Detector>, Scene<'a>)> { unsafe { self.read_in(None, earth, grids, orbits) } }
    /// The same with frames of a tree.
    pub(super) unsafe fn read_in(&self, place: Option<&'a super::tree::Place<'a>>, earth: &'a Earth, grids: &'a Grids, orbits: &'a Orbits) -> Option<(Vec<Detector>, Scene<'a>)> {
        let (code, scene) = unsafe { self.scene(earth, grids, orbits) }?;
        Some((detectors(code, scene.ellipsoid, scene.ephemeris, place)?, scene))
    }

    /// The scene, and the list of what to watch as it is.
    pub(super) unsafe fn scene(&self, earth: &'a Earth, grids: &'a Grids, orbits: &'a Orbits) -> Option<(&'a [i64], Scene<'a>)> {
        let ellipsoid = Ellipsoid { radius: self.radius, flattening: self.flattening };
        let attitude = attitude(i32::try_from(self.attitude).ok()?, &self.axes, ellipsoid)?;
        let others = unsafe { self.others.fleet(orbits) };
        Some((unsafe { slice::from_raw_parts(self.code, self.length) },
            Scene { earth, grids: grids.as_ref(), ellipsoid, ephemeris: self.ephemeris, others, attitude, magnetic: self.magnetic }))
    }
}

pub(super) fn grids(fast: bool, from: Epoch, to: Epoch) -> Grids { fast.then(|| (NutationGrid::new(from, to), TemeGrid::new(from, to))) }

/// `change` is 1 if the measure increases, 0 if it decreases, 2 at the end of a propagation that the event before has
/// stopped and -1 if the propagation failed, at that date if it is known, else at the start.
#[repr(C)]
pub struct EventRow { pub(super) satellite: i64, pub(super) detector: i64, pub(super) date: Epoch, pub(super) change: i64 }

pub(super) fn hand_over(rows: Vec<EventRow>, count: &mut i64) -> *mut EventRow {
    *count = rows.len() as i64;
    Box::into_raw(rows.into_boxed_slice()) as *mut EventRow
}

/// Record the occurrences and summarize those of one detector. The first word of the summary is the returned length.
/// # Safety
/// `code` must hold `length` words and `summary` must have room for seven.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_events_log(length: usize, code: *const i64, summary: &mut [i64; 7]) -> *mut EventRow {
    use crate::events::{Change, EventsLogger, Found};
    let mut r = Reader::new(unsafe { slice::from_raw_parts(code, length) }, Ellipsoid { radius: 0.0, flattening: 0.0 });
    let mut read = || {
        let responses = r.list(Reader::response)?;
        let (satellite, detector, start) = (r.int()? as usize, r.int()? as usize, r.int()? as i32);
        let found = r.list(|r| Some(Found { satellite: r.int()? as usize, detector: r.int()? as usize, date: r.date()?,
            change: *[Change::Decreasing, Change::Increasing, Change::Stopped].get(r.int()? as usize)? }))?;
        Some((responses, satellite, detector, start, found))
    };
    let Some((responses, satellite, detector, start, found)) = read() else { return std::ptr::null_mut() };
    let mut log = EventsLogger::default();
    log.record(&found);
    let selected = |e: &Found| e.satellite == satellite && e.detector == detector;
    summary[1] = Response::together(&responses) as i64;
    summary[2] = log.count(start, selected) as i64;
    summary[3] = log.count(start, |e| selected(e) && e.change == Change::Increasing) as i64;
    if let Some(date) = log.last(satellite, detector) {
        summary[4] = 1;
        summary[5] = date.0.seconds;
        summary[6] = date.0.attos;
    } else { summary[4] = 0; }
    hand_over(log.events().iter().map(|e| EventRow { satellite: e.satellite as i64, detector: e.detector as i64,
        date: e.date, change: e.change as i64 }).collect(), &mut summary[0])
}

/// Finds events for many satellites that move by formula, from `span[0]` to `span[1]`. `together` watches everything
/// during one propagation per satellite; `fast` interpolates the slow motions of the frames. Writes the number of rows to
/// `count` and returns them, to be freed with `orekit_rs_events_free`. Null if the detectors or the attitude are not
/// understood or cannot be used with these satellites.
/// # Safety
/// The pointers in `watcher` and `fleet` must point to what the numbers next to them say, `span` to two dates.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_events_find(ctx: &Context, watcher: &Watcher, fleet: &Moving, span: &[Epoch; 2], together: i32, fast: i32,
    threads: i32, count: &mut i64) -> *mut EventRow {
    let orbits = unsafe { [fleet.orbits(), watcher.others.orbits()] };
    let grids = grids(fast != 0, span[0], span[1]);
    let Some((detectors, scene)) = (unsafe { watcher.read(&ctx.earth, &grids, &orbits[1]) }) else { return std::ptr::null_mut() };
    let search = Search { fleet: unsafe { fleet.fleet(&orbits[0]) }, detectors: &detectors, scene, from: span[0], to: span[1], together: together != 0 };
    let Ok((found, failed)) = search.run(threads.max(1) as usize) else { return std::ptr::null_mut() };
    let row = |satellite, detector, date, change| EventRow { satellite: satellite as i64, detector: detector as i64, date, change };
    super::errors::forget();
    for f in &failed { super::errors::note(f.satellite, f.why.clone()); }
    hand_over(found.iter().map(|f| row(f.satellite, f.detector, f.date, f.change as i64))
        .chain(failed.iter().map(|f| row(f.satellite, f.detector, f.date, -1))).collect(), count)
}

/// Detectors that watch a batch of numerical propagations.
pub(super) struct Watched<'a> { pub detectors: Vec<Detector>, pub scene: Scene<'a>, pub rough: Option<Scene<'a>>, pub rows: Mutex<Vec<EventRow>>,
    /// The satellites that were lost, and why.
    lost: Mutex<Vec<(usize, crate::errors::Error)>> }

impl<'a> Watched<'a> {
    pub fn new(detectors: Vec<Detector>, scene: Scene<'a>, rough: Option<Scene<'a>>) -> Self { Self { detectors, scene, rough, rows: Mutex::default(), lost: Mutex::default() } }

    /// The events of all satellites; the errors of those that were lost are noted.
    pub fn told(self) -> Vec<EventRow> {
        super::errors::forget();
        for (satellite, why) in self.lost.into_inner().unwrap() { super::errors::note(satellite, why); }
        self.rows.into_inner().unwrap()
    }

    /// Runs the propagation of one satellite and keeps its events.
    pub fn follow<'b, T>(&'b self, satellite: usize, start: Epoch, run: impl FnOnce(Option<&mut Watching<'b>>) -> Result<T, Failure>) -> Result<T, Failure> {
        let mut watching = Watching::new(&self.scene, self.rough.as_ref(), &self.detectors).map_err(|_| Failure::Singular)?;
        let outcome = run(Some(&mut watching));
        let row = |detector, date, change| EventRow { satellite: satellite as i64, detector, date, change };
        let mut rows = self.rows.lock().unwrap();
        if outcome.is_ok() { rows.extend(watching.found.iter().map(|&(k, date, change)| row(k as i64, date, change as i64))); } else { rows.push(row(0, start, -1)); }
        if let Err(why) = &outcome { self.lost.lock().unwrap().push((satellite, why.clone().into())); }
        outcome
    }
}

/// Propagates like `orekit_rs_propagate_maneuvers` while the detectors in `watcher` look for events, which may stop a satellite: its
/// job then holds the state there. Returns the events by satellite, in the order they were met, to be freed with
/// `orekit_rs_events_free`; null if something is not understood or a detector cannot be used in numerical propagation. Unless `tangents` is null, it gets the derivatives of
/// `orekit_rs_propagate_partials` for `wanted` parameters.
/// # Safety
/// As for `orekit_rs_propagate_partials` and `orekit_rs_events_find`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_events(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, maneuvers: usize, plan: *const Maneuver, watcher: &Watcher, count: &mut i64, wanted: usize, parameters: *const i32, tangents: *mut f64) -> *mut EventRow {
    let Some(parameters) = (unsafe { super::partials::read(wanted, parameters) }) else { return std::ptr::null_mut() };
    let span = super::span(unsafe { slice::from_raw_parts(jobs, n) });
    let (orbits, grids) = (unsafe { watcher.others.orbits() }, span.and_then(|(a, b)| grids(set.fast != 0, a, b)));
    let Some((detectors, scene)) = (unsafe { watcher.read_in(set.place, &ctx.earth, &grids, &orbits) }) else { return std::ptr::null_mut() };
    if Watching::new(&scene, None, &detectors).is_err() { return std::ptr::null_mut(); }
    // usually hundreds of dates are checked for each satellite and day
    let quick = span.filter(|&(a, b)| scene.grids.is_none() && Search::quick(&ctx.earth, 100 * n, b.since(a)));
    let tables = quick.and_then(|(a, b)| self::grids(true, a, b));
    let rough = tables.as_ref().map(|g| Scene { grids: Some(g), ..scene });
    let watch = Watched::new(detectors, scene, rough);
    let derivatives = (!tangents.is_null()).then(|| unsafe { Derivatives::new(&parameters, n, dates, tangents) });
    let failed = unsafe { propagate_maneuvers(ctx, set, n, jobs, dates, epochs, out, calls, maneuvers, plan, derivatives, Some(&watch)) };
    if failed < 0 { *count = failed; return std::ptr::null_mut(); }
    let mut rows = watch.told();
    rows.sort_by_key(|r| r.satellite);
    hand_over(rows, count)
}

/// # Safety
/// `rows` and `count` must come from one call of `orekit_rs_events_find` or `orekit_rs_propagate_events` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_events_free(rows: *mut EventRow, count: i64) {
    if !rows.is_null() && count >= 0 { drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(rows, count as usize)) }); }
}
