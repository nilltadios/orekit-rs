//! Ephemerides made of states that are known, not read from a file, as Orekit's `OrekitEphemerisFile` and `OrekitAttitudeEphemerisFile`. The first can be asked and written like any other
//! [`EphemerisFile`].
use super::{EphemerisFile, Frame, Point, Satellite, Segment};
use crate::attitude::{Motion, Table};
use crate::errors::{Error, Orekit};
use crate::frames;
use crate::time::Epoch;

/// How many points are used for one interpolation unless there is a reason for others.
pub const USUAL_SAMPLES: usize = 2;

fn check(points: usize, samples: i64) -> Result<(), Error> {
    if points == 0 { return Err(Error::new(Orekit::NullArgument, ["states".into()])); }
    if samples < 2 { return Err(Error::new(Orekit::NotEnoughData, [samples.into()])); }
    Ok(())
}

impl EphemerisFile {
    /// A satellite without segments, in place of the one that had this name. Returns its number.
    pub fn add_satellite(&mut self, id: &str) -> usize {
        let new = Satellite { id: id.into(), segments: Vec::new() };
        if let Some(i) = self.satellites.iter().position(|s| s.id == id) { self.satellites[i] = new; return i; }
        self.satellites.push(new);
        self.satellites.len() - 1
    }

    /// Consecutive states of a satellite, between which positions and velocities are interpolated through `samples` of them. Returns the number of the segment. Whether there are enough states
    /// shows only when it is asked, as in Orekit.
    pub fn add_segment(&mut self, satellite: usize, frame: Frame, samples: i64, points: Vec<Point>) -> Result<usize, Error> {
        check(points.len(), samples)?;
        let of = self.satellites.get_mut(satellite).ok_or_else(|| Error::unchecked("no such satellite"))?;
        of.segments.push(self.segments.len());
        self.segments.push(Segment::new(frame, [points[0].date, points[points.len() - 1].date], samples, 1, points));
        Ok(self.segments.len() - 1)
    }

    /// The first start and the last end of the segments of a satellite.
    pub fn dates(&self, satellite: usize) -> Option<[Epoch; 2]> { span(self.satellites.get(satellite)?.segments.iter().map(|&i| [self.segments[i].start, self.segments[i].stop])) }
}

fn span(all: impl Iterator<Item = [Epoch; 2]>) -> Option<[Epoch; 2]> { all.reduce(|[a, b], [start, stop]| [if start < a { start } else { a }, if stop > b { stop } else { b }]) }

/// Attitudes of satellites, by their names.
#[derive(Clone, Debug, Default)]
pub struct AttitudeFile { satellites: Vec<(String, Vec<AttitudeSegment>)> }

/// Consecutive attitudes of a satellite.
#[derive(Clone, Debug)]
pub struct AttitudeSegment {
    /// The frame relative to which the satellite is turned.
    pub frame: frames::Frame,
    /// How a message made of this says that it is interpolated.
    pub method: String,
    /// How many attitudes are used for one interpolation: only their rotations, also their rates, or also their accelerations if `conditions` is 1, 2 or 3.
    pub samples: i64,
    pub conditions: usize,
    pub points: Vec<(Epoch, Motion)>,
}

impl AttitudeSegment {
    /// Panics without points, which `add_segment` refuses.
    pub fn start(&self) -> Epoch { self.points[0].0 }
    /// Panics without points, which `add_segment` refuses.
    pub fn stop(&self) -> Epoch { self.points[self.points.len() - 1].0 }

    /// The attitudes in between; `None` if there are too few of them.
    pub fn table(&self) -> Option<Table> { Table::new(self.points.clone(), usize::try_from(self.samples).ok()?, self.conditions).ok() }
}

impl AttitudeFile {
    /// A satellite without segments, in place of the one that had this name.
    pub fn add_satellite(&mut self, id: &str) {
        self.satellites.retain(|s| s.0 != id);
        self.satellites.push((id.into(), Vec::new()));
    }

    pub fn add_segment(&mut self, id: &str, segment: AttitudeSegment) -> Result<(), Error> {
        check(segment.points.len(), segment.samples)?;
        self.satellites.iter_mut().find(|s| s.0 == id).ok_or_else(|| Error::unchecked("no such satellite"))?.1.push(segment);
        Ok(())
    }

    pub fn satellites(&self) -> impl Iterator<Item = &str> { self.satellites.iter().map(|s| s.0.as_str()) }
    pub fn segments(&self, id: &str) -> Option<&[AttitudeSegment]> { self.satellites.iter().find(|s| s.0 == id).map(|s| s.1.as_slice()) }

    /// The first start and the last end of the segments of a satellite.
    pub fn dates(&self, id: &str) -> Option<[Epoch; 2]> { span(self.segments(id)?.iter().map(|s| [s.start(), s.stop()])) }

    /// The attitude of a satellite by the last of its segments that has started, or else by the first, and the frame to which it refers. `None` outside of the segment.
    pub fn attitude(&self, id: &str, date: Epoch) -> Option<(frames::Frame, Motion)> {
        // of two segments with the same start, the later one counts
        let started = |s: &&AttitudeSegment| s.start() <= date;
        let last = |a: &'_ AttitudeSegment, b: &'_ AttitudeSegment| a.start() > b.start();
        let segments = self.segments(id)?;
        let mut found: Option<&AttitudeSegment> = None;
        for s in segments.iter().filter(started) { if found.is_none_or(|f| !last(f, s)) { found = Some(s); } }
        if found.is_none() { for s in segments { if found.is_none_or(|f| !last(s, f)) { found = Some(s); } } }
        let segment = found?;
        Some((segment.frame, segment.table()?.at(date).ok()?))
    }
}
