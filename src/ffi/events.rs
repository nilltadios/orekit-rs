//! Events. Detectors arrive as a list of 64-bit integers, in which a double stands as its bits, a date as seconds and
//! attoseconds, and a choice as its number in the order of the `match` that reads it.
use super::{analytical::Models, maneuvers::attitude, Context};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Angle, Dates, Detector, Field, Fleet, Frame, Interval, Mask, Measure, Object, Refraction, Response, Scene, Search, Turn};
use crate::frames::{EarthFrame, NutationGrid, TemeGrid};
use crate::ground::Station;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::{Epoch, TimeOffset};
use crate::tle::Sgp4;
use std::slice;

/// What is still to be read; every method gives `None` if it makes no sense.
struct Reader<'a> { rest: std::slice::Iter<'a, i64>, ellipsoid: Ellipsoid }

impl Reader<'_> {
    fn int(&mut self) -> Option<i64> { self.rest.next().copied() }
    fn flag(&mut self) -> Option<bool> { Some(self.int()? != 0) }
    fn double(&mut self) -> Option<f64> { Some(f64::from_bits(self.int()? as u64)) }
    fn date(&mut self) -> Option<Epoch> { Some(Epoch(TimeOffset { seconds: self.int()?, attos: self.int()? })) }
    fn vector(&mut self) -> Option<Vector3> { Some(Vector3::new(self.double()?, self.double()?, self.double()?)) }

    fn list<T>(&mut self, mut item: impl FnMut(&mut Self) -> Option<T>) -> Option<Vec<T>> { (0..self.int()?).map(|_| item(self)).collect() }

    fn station(&mut self) -> Option<Station> {
        let Vector3 { x: latitude, y: longitude, z: altitude } = self.vector()?;
        Some(Station::new(&self.ellipsoid, latitude, longitude, altitude))
    }
    fn frame(&mut self) -> Option<Frame> {
        Some(match self.int()? {
            0 => Frame::Own, 1 => Frame::Gcrf, 2 => Frame::Teme, 3 => Frame::Itrf, 4 => Frame::Moon,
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
    fn air(&mut self) -> Option<Option<Refraction>> {
        Some(if self.flag()? { Some(Refraction::new(self.double()?, self.double()?)) } else { None })
    }
    fn field(&mut self) -> Option<Field> {
        Some(match self.int()? {
            0 => Field::Circle { centre: self.vector()?, half: self.double()?, margin: self.double()? },
            _ => return None,
        })
    }

    fn interval(&mut self, depth: u32) -> Option<Interval> {
        if depth == 0 { return None; }
        Some(match self.int()? {
            0 => Interval::Constant(self.double()?),
            1 => Interval::Period { limit: self.double()?, share: self.double()? },
            2 => Interval::Dates { gap: self.double()?, dates: self.list(Self::date)? },
            3 => Interval::Shortest(self.list(|r| r.interval(depth - 1))?),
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
            10 => { let gap = self.double()?; Measure::Dates(Dates::new(&self.list(Self::date)?, gap)?) }
            11 => Measure::Between(self.date()?, self.date()?),
            12 => Measure::Elevation { station: self.station()?, minimum: self.double()?, air: self.air()? },
            13 => {
                let (station, air) = (self.station()?, self.air()?);
                let points = self.list(|r| Some([r.double()?, r.double()?]))?;
                Measure::Masked { station, mask: Mask::new(&points)?, air }
            }
            14 => Measure::Culmination(self.station()?),
            15 => Measure::Night { station: self.station()?, sun: self.object()?, dusk: self.double()?, air: self.air()? },
            16 => Measure::Eclipse { light: self.object()?, radius: self.double()?, by: self.frame()?,
                body: Ellipsoid { radius: self.double()?, flattening: self.double()? }, umbra: self.flag()?, margin: self.double()? },
            17 => Measure::Cylinder { sun: self.object()?, radius: self.double()? },
            18 => Measure::Beta { sun: self.object()?, frame: self.frame()?, limit: self.double()? },
            19 => Measure::Alignment { with: self.object()?, angle: self.double()? },
            20 => Measure::Separation { beacon: self.object()?, observer: self.object()?, angle: self.double()? },
            21 => Measure::SeparationSeen { objects: [self.object()?, self.object()?], angle: self.double()? },
            22 => Measure::Distance(self.object()?, self.double()?),
            23 => Measure::Approach(self.object()?),
            24 => Measure::DirectView(self.object()?, self.double()?),
            25 => Measure::InView { object: self.object()?, radius: self.double()?, wholly: self.flag()?, field: self.field()? },
            26 => Measure::Seen { from: if self.flag()? { Some(self.station()?) } else { None }, field: self.field()? },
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
            _ => return None,
        })
    }

    fn detector(&mut self) -> Option<Detector> {
        const DEPTH: u32 = 50;
        Some(Detector { threshold: self.double()?, max_calls: u32::try_from(self.int()?).ok()?,
            response: *[Response::Continue, Response::Stop, Response::StopIncreasing, Response::StopDecreasing].get(usize::try_from(self.int()?).ok()?)?,
            interval: self.interval(DEPTH)?, measure: self.measure(DEPTH)? })
    }
}

/// All detectors in a list that starts with their number, or `None` if it makes no sense.
pub(super) fn detectors(code: &[i64], ellipsoid: Ellipsoid) -> Option<Vec<Detector>> {
    let mut reader = Reader { rest: code.iter(), ellipsoid };
    let detectors = reader.list(Reader::detector)?;
    reader.rest.as_slice().is_empty().then_some(detectors)
}

/// Satellites: `kind` is 0 for two-line elements and 1 for analytical models, both behind `models`, or 2 for `n` Keplerian
/// orbits in GCRF, with mean anomaly at `starts`. `mu` is the central attraction, except for two-line elements.
#[repr(C)]
pub struct Moving { kind: i64, models: *const std::ffi::c_void, mu: f64, n: usize, elements: *const [f64; 6], starts: *const Epoch }

type Orbits = Vec<(Epoch, Keplerian)>;

impl Moving {
    unsafe fn orbits(&self) -> Orbits {
        if self.kind != 2 || self.n == 0 { return Vec::new(); }
        let (elements, starts) = unsafe { (slice::from_raw_parts(self.elements, self.n), slice::from_raw_parts(self.starts, self.n)) };
        starts.iter().zip(elements).map(|(&d, &e)| (d, Keplerian::new(e, Anomaly::Mean))).collect()
    }
    unsafe fn fleet<'a>(&self, orbits: &'a Orbits) -> Fleet<'a> {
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

/// `change` is 1 if the measure increases, 0 if it decreases, 2 at the end of a propagation that the event before has
/// stopped and -1 if the propagation failed at that date.
#[repr(C)]
pub struct EventRow { satellite: i64, detector: i64, date: Epoch, change: i64 }

/// Finds events for many satellites. `others` are those that detectors compare them with. `together` watches everything
/// during one propagation per satellite; `fast` interpolates the slow motions of the frames. Writes the number of rows to
/// `count` and returns them, to be freed with `orekit_rs_events_free`. Null if the detectors in `code` or the attitude are not
/// understood or cannot be used with these satellites.
/// # Safety
/// `code` must point to `length` integers, `span` to two dates, and the pointers in `fleet` and `others` to what `kind` says.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_events_find(ctx: &Context, radius: f64, flattening: f64, ephemeris: Option<&Ephemeris>, fleet: &Moving, others: &Moving,
    attitude_id: i32, axes: &[f64; 4], length: usize, code: *const i64, span: &[Epoch; 2], together: i32, fast: i32, threads: i32, count: &mut i64) -> *mut EventRow {
    let ellipsoid = Ellipsoid { radius, flattening };
    let detectors = detectors(unsafe { slice::from_raw_parts(code, length) }, ellipsoid);
    let (Some(detectors), Some(attitude)) = (detectors, attitude(attitude_id, axes, ellipsoid)) else { return std::ptr::null_mut() };
    let orbits = unsafe { [fleet.orbits(), others.orbits()] };
    let grids = (fast != 0).then(|| (NutationGrid::new(span[0], span[1]), TemeGrid::new(span[0], span[1])));
    let scene = Scene { earth: &ctx.earth, grids: grids.as_ref(), ellipsoid, ephemeris, others: unsafe { others.fleet(&orbits[1]) }, attitude };
    let search = Search { fleet: unsafe { fleet.fleet(&orbits[0]) }, detectors: &detectors, scene, from: span[0], to: span[1], together: together != 0 };
    let Ok((found, failed)) = search.run(threads.max(1) as usize) else { return std::ptr::null_mut() };
    let row = |satellite, detector, date, change| EventRow { satellite: satellite as i64, detector: detector as i64, date, change };
    let rows: Box<[EventRow]> = found.iter().map(|f| row(f.satellite, f.detector, f.date, f.change as i64))
        .chain(failed.iter().map(|f| row(f.satellite, f.detector, f.date, -1))).collect();
    *count = rows.len() as i64;
    Box::into_raw(rows) as *mut EventRow
}

/// # Safety
/// `rows` and `count` must come from one call of `orekit_rs_events_find` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_events_free(rows: *mut EventRow, count: i64) {
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(rows, count as usize)) });
}
