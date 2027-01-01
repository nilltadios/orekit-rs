//! Ephemeris files: orbits given as tables of positions, read and interpolated with the results of Orekit.
//!
//! [`Oem`] reads CCSDS orbit ephemeris messages, [`Cpf`] laser-ranging predictions, [`Stk`] STK `.e` files and [`Iirv`] interrange vectors. Damaged
//! files give what Orekit makes of them; the start of each source file says what is left out.
mod cpf;
mod decimal;
mod frames;
mod iirv;
pub mod made;
mod oem;
pub(crate) mod oem_writer;
mod stk;
pub(crate) use decimal::{decimal, push_fixed, push_number};
pub use cpf::{Cpf, CpfHeader, CpfWriter};
pub use crate::ccsds::Header;
pub use frames::{Placed, Points, Sources, Sp3Track};
pub use iirv::{Body, Iirv, Settings, Vector};
pub use oem::{Covariance, Metadata, Oem};
pub use stk::Stk;

use crate::ccsds::token::words;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{gcrf_to_eme2000, teme_to_gcrf, Earth, Spin};
use crate::math::hermite::Hermite;
use crate::math::{Rotation, Vector3};
use crate::reading::Reading;
use crate::time::Epoch;
use std::cell::Cell;

/// Most values, velocities and accelerations included, used for one interpolation.
const MAX_CONDITIONS: usize = 512;

/// Position (m), velocity and acceleration; zero where the file has none.
pub type State = [[f64; 3]; 3];

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Point { pub date: Epoch, pub state: State }

/// What the coordinates refer to.
#[derive(Clone, Debug, PartialEq)]
pub enum Frame {
    Gcrf,
    Eme2000,
    Teme,
    /// The ITRF of the Earth orientation data in use, whichever its version.
    Itrf,
    /// Mean of date, true of date, and Greenwich true of date.
    Mod, Tod, Gtod,
    /// The equator of the Sun, around it.
    Sun,
    /// A frame, by its name, that needs more to be converted, see [`crate::ccsds::Names`], or that Orekit has not.
    Other(String),
    /// A coordinate system of an IIRV, by its number and name, that Orekit has no frame for.
    Unmapped(i32, &'static str),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Target { File, Gcrf, Itrf }

/// Consecutive points between which a satellite can be interpolated.
#[derive(Clone, Debug)]
pub struct Segment {
    pub frame: Frame,
    /// First and last date for which the file is meant.
    pub start: Epoch,
    pub stop: Epoch,
    /// Number of points used for one interpolation.
    pub samples: i64,
    /// Derivatives of the position used for interpolation: 0, 1 or 2.
    pub derivatives: usize,
    /// In the order of the file.
    pub points: Vec<Point>,
    /// The points by date, if the file has them in another order.
    sorted: Option<Vec<Point>>,
}

/// A satellite and the numbers of its segments.
#[derive(Clone, Debug)]
pub struct Satellite { pub id: String, pub segments: Vec<usize> }

#[derive(Clone, Debug, Default)]
pub struct EphemerisFile { pub segments: Vec<Segment>, pub satellites: Vec<Satellite> }

/// One satellite over all its segments, each valid from its start to that of the next one.
pub struct Track<'a> {
    segments: &'a [Segment],
    /// The start of each segment in use, and its number.
    spans: Vec<(Epoch, usize)>,
    /// Segments that start together with a later one, so that nothing comes from them.
    hidden: Vec<usize>,
    /// Whether it is one segment on its own.
    alone: bool,
}

impl Frame {
    /// Change to another frame; None if this port cannot do it.
    pub fn change(&self, target: Target, earth: &Earth, date: Epoch) -> Option<Spin> {
        let still = |rotation| Spin { rotation, rate: Vector3::ZERO };
        Some(match (self, target) {
            (_, Target::File) | (Self::Gcrf, Target::Gcrf) | (Self::Itrf, Target::Itrf) => still(Rotation::IDENTITY),
            (Self::Eme2000, Target::Gcrf) => still(gcrf_to_eme2000().revert()),
            (Self::Teme, Target::Gcrf) => teme_to_gcrf(date),
            (Self::Itrf, Target::Gcrf) => earth.gcrf_to_itrf(date, None).inverse(),
            (Self::Gcrf, Target::Itrf) => earth.gcrf_to_itrf(date, None),
            (Self::Eme2000, Target::Itrf) => earth.gcrf_to_itrf(date, None).after(gcrf_to_eme2000().revert()),
            (Self::Teme, Target::Itrf) => teme_to_gcrf(date).then(&earth.gcrf_to_itrf(date, None)),
            _ => return None,
        })
    }
}

impl std::fmt::Display for Frame {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self { Self::Other(name) => f.write_str(name), Self::Unmapped(_, name) => f.write_str(name), _ => f.write_str(&format!("{self:?}").to_uppercase()) }
    }
}

impl Segment {
    pub(crate) fn new(frame: Frame, [start, stop]: [Epoch; 2], samples: i64, derivatives: usize, points: Vec<Point>) -> Self {
        let sorted = (!points.is_sorted_by_key(|p| p.date.chronological())).then(|| {
            let mut sorted = points.clone();
            sorted.sort_by_key(|p| p.date.chronological());
            sorted
        });
        Self { frame, start, stop, samples, derivatives, points, sorted }
    }

    /// Whether the segment can be interpolated at all.
    pub fn check(&self) -> Result<(), Error> {
        enough(self.points.len(), self.samples)?;
        if self.samples as usize * (self.derivatives + 1) > MAX_CONDITIONS { return Err(Error::refused(format!("interpolation through {} points is not supported", self.samples))); }
        Ok(())
    }

    /// Interpolated state in the frame of the file. An error before the first point, after the last one, or where two of the
    /// points used have the same date.
    pub fn state(&self, date: Epoch) -> Result<State, Error> {
        self.check()?;
        let all = self.sorted.as_ref().unwrap_or(&self.points);
        let points = window(all, self.samples as usize, date, |p| p.date).ok_or_else(|| missed(all, self.samples as usize, date, |p| p.date))?;
        let rows = self.derivatives + 1;
        match points.len() * rows {
            ..=16 => dispatch::<16>(points, date, rows),
            ..=32 => dispatch::<32>(points, date, rows),
            ..=96 => dispatch::<96>(points, date, rows),
            _ => dispatch::<MAX_CONDITIONS>(points, date, rows),
        }
    }
}

/// Whether a number of points can be taken from a segment, in the order in which Orekit looks.
pub(crate) fn enough(points: usize, samples: i64) -> Result<(), Error> {
    if samples > points as i64 { return Err(Error::new(Orekit::NotEnoughCachedNeighbors, [points.into(), samples.into()])); }
    if samples < 1 { return Err(Error::new(Hipparchus::NumberTooSmall, [samples.into(), 1.into()])); }
    Ok(())
}

fn dispatch<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Result<State, Error> {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        #[target_feature(enable = "avx2")]
        fn avx2<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Result<State, Error> { interpolate::<N>(points, date, rows) }
        // SAFETY: AVX2 was detected
        return unsafe { avx2::<N>(points, date, rows) };
    }
    interpolate::<N>(points, date, rows)
}

#[inline(always)]
fn interpolate<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Result<State, Error> {
    // the fourth lane is padding
    let mut h = Hermite::<N, 4>::new();
    let mut last = f64::NAN;
    for p in points {
        let x = p.date.since(date);
        if x == last { return Err(twice(x)); }
        last = x;
        let scaled = |k: usize, f: f64| { let [a, b, c] = p.state[k]; [f * a, f * b, f * c, 0.0] };
        h.add(x, &[scaled(0, 1.0), scaled(1, 1.0), scaled(2, 0.5)][..rows]);
    }
    Ok(h.at_zero::<3>().map(|[x, y, z, _]| [x, y, z]))
}

#[cold]
fn twice(x: f64) -> Error { Error::new(Hipparchus::DuplicatedAbscissaDivisionByZero, [x.into()]) }

/// Why [`window`] has no points.
#[cold]
pub(crate) fn missed<T>(points: &[T], samples: usize, date: Epoch, at: impl Fn(&T) -> Epoch) -> Error {
    let (Some(first), Some(last)) = (points.first().map(&at), points.last().map(&at)) else { return Error::new(Orekit::NotEnoughData, [0.into()]) };
    if points.len() < samples { return Error::new(Orekit::NotEnoughData, [points.len().into()]); }
    if date < first { return Error::new(Orekit::UnableToGenerateNewDataBefore, [first.into(), date.into(), first.since(date).into()]); }
    Error::new(Orekit::UnableToGenerateNewDataAfter, [last.into(), date.into(), date.since(last).into()])
}

/// The `samples` points nearest to a date, among points sorted by date. None outside of them or if there are too few.
pub(crate) fn window<T>(points: &[T], samples: usize, date: Epoch, at: impl Fn(&T) -> Epoch) -> Option<&[T]> {
    let n = points.len();
    let (first, last) = (at(points.first()?), at(points.last()?));
    if n < samples { return None; }
    let i = if date.0.is_nan() || last.0.is_nan() { unknown(points, date, at)? } else {
        if date < first || date > last { return None; }
        // the last point not after the date: a guess, right for evenly spaced points, then a search
        let guess = (date.since(first) / last.since(first) * (n - 1) as f64) as usize;
        let found = |&i: &usize| i < n && at(&points[i]) <= date && (i + 1 == n || at(&points[i + 1]) > date);
        [guess, guess + 1, guess.saturating_sub(1)].into_iter().find(found)
            .unwrap_or_else(|| points.partition_point(|p| at(p) <= date) - 1)
    };
    let end = (i.saturating_sub((samples - 1) / 2) + samples).min(n);
    Some(&points[end - samples..end])
}

/// Where Orekit's search ends if the date or some of the points, which are the last ones, are no numbers: before the last one, unless a later one has a date.
fn unknown<T>(points: &[T], date: Epoch, at: impl Fn(&T) -> Epoch) -> Option<usize> {
    let after = if date.0.is_nan() { None } else { points.iter().position(|p| !at(p).0.is_nan() && at(p) > date) };
    after.map_or(Some(points.len().saturating_sub(2)), |i| i.checked_sub(1))
}

impl EphemerisFile {
    /// Fails where Orekit cannot build the satellite's propagator, apart from unknown frames.
    pub fn track(&self, satellite: usize) -> Result<Track<'_>, Error> {
        let satellite = self.satellites.get(satellite).ok_or_else(|| Error::unchecked("no such satellite"))?;
        let (mut spans, mut hidden): (Vec<(Epoch, usize)>, _) = (Vec::with_capacity(satellite.segments.len()), Vec::new());
        for &number in &satellite.segments {
            let segment = &self.segments[number];
            segment.check()?;
            // of two segments with the same start, the later one counts
            match spans.binary_search_by_key(&segment.start, |s| s.0) {
                Ok(i) => hidden.push(std::mem::replace(&mut spans[i].1, number)),
                Err(i) => spans.insert(i, (segment.start, number)),
            }
        }
        let &(start, first) = spans.first().ok_or(Orekit::NotEnoughPropagators)?;
        self.segments[first].state(start)?;
        Ok(Track { segments: &self.segments, spans, hidden, alone: false })
    }

    /// A single segment on its own.
    pub fn only(&self, segment: usize) -> Result<Track<'_>, Error> {
        let found = self.segments.get(segment).ok_or_else(|| Error::unchecked("no such segment"))?;
        found.check()?;
        Ok(Track { segments: &self.segments, spans: vec![(found.start, segment)], hidden: Vec::new(), alone: true })
    }
}

impl<'a> Track<'a> {
    /// The segment used at a date.
    pub fn segment(&self, date: Epoch) -> &'a Segment { &self.segments[self.spans[self.span(date)].1] }

    fn span(&self, date: Epoch) -> usize { self.spans.partition_point(|s| s.0 <= date).saturating_sub(1) }

    /// Interpolated state in the frame of the file, an error in gaps and outside the data.
    pub fn state(&self, date: Epoch) -> Result<State, Error> { self.segment(date).state(date) }

    /// The state in another frame, where the acceleration is not computed (NaN).
    pub fn state_in(&self, target: Target, earth: &Earth, date: Epoch) -> Result<State, Error> {
        let segment = self.segment(date);
        if target == Target::File { return segment.state(date); }
        if !matches!(segment.frame, Frame::Gcrf | Frame::Eme2000 | Frame::Teme | Frame::Itrf) { return Err(Error::refused(format!("cannot convert from frame {}", segment.frame))); }
        let [p, v, _] = segment.state(date)?;
        let [p, v] = [p, v].map(|[x, y, z]| Vector3::new(x, y, z));
        let (p, v) = match (&segment.frame, target) {
            (Frame::Gcrf, Target::Gcrf) | (Frame::Itrf, Target::Itrf) => (p, v),
            (frame, _) => frame.change(target, earth, date).ok_or_else(|| Error::refused(format!("cannot convert from frame {frame}")))?.position_velocity(p, v),
        };
        Ok([[p.x, p.y, p.z], [v.x, v.y, v.z], [f64::NAN; 3]])
    }
}

/// Reads a number as Java does: "NaN" and "Infinity" in this spelling only, and an optional type suffix.
pub(crate) fn number(text: &str) -> Option<f64> {
    let text = text.trim_matches(|c| c <= ' ');
    match text.trim_start_matches(['+', '-']) {
        "NaN" | "Infinity" => text.parse().ok(),
        t if t.starts_with(|c: char| c.is_ascii_digit() || c == '.') => text.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(text).parse().ok(),
        _ => None,
    }
}

/// Three coordinates times a unit.
fn vector(fields: &[&str], unit: f64) -> Option<[f64; 3]> {
    let [x, y, z] = fields else { return None };
    Some([number(x)? * unit, number(y)? * unit, number(z)? * unit])
}

/// The words of a line by their numbers, and whether one was asked for that is not there: Java fails then, and does not say which line it was.
#[derive(Default)]
pub(crate) struct Fields<'a> { pub words: Vec<&'a str>, short: Cell<bool> }

impl<'a> Fields<'a> {
    pub fn of(line: &'a str) -> Self { Self { words: words(line).collect(), short: Cell::new(false) } }

    /// Goes to another line.
    pub fn read(&mut self, line: &'a str) { self.words.clear(); self.words.extend(words(line)); }

    pub fn text(&self, i: usize) -> Option<&'a str> {
        let word = self.words.get(i).copied();
        if word.is_none() { self.short.set(true); }
        word
    }

    pub fn number(&self, i: usize) -> Option<f64> { number(self.text(i)?) }
    pub fn whole(&self, i: usize) -> Option<i32> { self.text(i)?.parse().ok() }

    pub fn vector(&self, first: usize, unit: f64) -> Option<[f64; 3]> { Some([self.number(first)? * unit, self.number(first + 1)? * unit, self.number(first + 2)? * unit]) }

    /// The error of the line, of which something could not be read.
    #[cold]
    pub fn error(&self, how: &mut Reading, line: usize, text: &str) -> Error { if self.short.get() { Error::unchecked(format!("line {line} is too short")) } else { how.error(line, text) } }
}
