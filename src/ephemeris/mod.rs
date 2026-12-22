//! Ephemeris files: orbits given as tables of positions, read and interpolated with the results of Orekit.
//!
//! [`Oem`] reads CCSDS orbit ephemeris messages, [`Cpf`] laser-ranging predictions and [`Stk`] STK `.e` files. Files
//! from which Orekit silently drops or invents data are refused here; `bridge/` lists those cases.
mod cpf;
mod oem;
mod oem_writer;
mod stk;
pub use cpf::{Cpf, CpfHeader};
pub use crate::ccsds::Header;
pub use oem::{Covariance, Metadata, Oem};
pub use stk::Stk;

use crate::frames::{gcrf_to_eme2000, teme_to_gcrf, Earth, Spin};
use crate::math::hermite::Hermite;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use std::fmt::Write;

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
    /// A frame, by its name, that cannot be converted: another version of ITRF, or one centred on another body.
    Other(String),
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
pub struct Track<'a> { spans: Vec<(Epoch, &'a Segment)> }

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
            (Self::Other(_), _) => return None,
        })
    }
}

impl Segment {
    fn new(frame: Frame, [start, stop]: [Epoch; 2], samples: i64, derivatives: usize, points: Vec<Point>) -> Self {
        let sorted = (!points.is_sorted_by_key(|p| p.date)).then(|| {
            let mut sorted = points.clone();
            sorted.sort_by_key(|p| p.date);
            sorted
        });
        Self { frame, start, stop, samples, derivatives, points, sorted }
    }

    /// Whether the segment can be interpolated at all.
    pub fn check(&self) -> Result<(), String> {
        let n = self.points.len();
        if self.samples < 1 || self.samples > n as i64 { return Err(format!("interpolation through {} points in a segment of {n}", self.samples)); }
        if self.samples as usize * (self.derivatives + 1) > MAX_CONDITIONS { return Err(format!("interpolation through {} points is not supported", self.samples)); }
        Ok(())
    }

    /// Interpolated state in the frame of the file. None before the first point, after the last one, or where two of the
    /// points used have the same date.
    pub fn state(&self, date: Epoch) -> Option<State> {
        self.check().ok()?;
        let points = window(self.sorted.as_ref().unwrap_or(&self.points), self.samples as usize, date, |p| p.date)?;
        let rows = self.derivatives + 1;
        match points.len() * rows {
            ..=16 => dispatch::<16>(points, date, rows),
            ..=32 => dispatch::<32>(points, date, rows),
            ..=96 => dispatch::<96>(points, date, rows),
            _ => dispatch::<MAX_CONDITIONS>(points, date, rows),
        }
    }
}

fn dispatch<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Option<State> {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        #[target_feature(enable = "avx2")]
        fn avx2<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Option<State> { interpolate::<N>(points, date, rows) }
        // SAFETY: AVX2 was detected
        return unsafe { avx2::<N>(points, date, rows) };
    }
    interpolate::<N>(points, date, rows)
}

#[inline(always)]
fn interpolate<const N: usize>(points: &[Point], date: Epoch, rows: usize) -> Option<State> {
    // the fourth lane is padding
    let mut h = Hermite::<N, 4>::new();
    let mut last = f64::NAN;
    for p in points {
        let x = p.date.since(date);
        if x == last { return None; }
        last = x;
        let scaled = |k: usize, f: f64| { let [a, b, c] = p.state[k]; [f * a, f * b, f * c, 0.0] };
        h.add(x, &[scaled(0, 1.0), scaled(1, 1.0), scaled(2, 0.5)][..rows]);
    }
    Some(h.at_zero::<3>().map(|[x, y, z, _]| [x, y, z]))
}

/// The `samples` points nearest to a date, among points sorted by date. None outside of them or if there are too few.
pub(crate) fn window<T>(points: &[T], samples: usize, date: Epoch, at: impl Fn(&T) -> Epoch) -> Option<&[T]> {
    let n = points.len();
    let (first, last) = (at(points.first()?), at(points.last()?));
    if date < first || date > last || n < samples { return None; }
    // the last point not after the date: a guess, right for evenly spaced points, then a search
    let guess = (date.since(first) / last.since(first) * (n - 1) as f64) as usize;
    let found = |&i: &usize| i < n && at(&points[i]) <= date && (i + 1 == n || at(&points[i + 1]) > date);
    let i = [guess, guess + 1, guess.saturating_sub(1)].into_iter().find(found)
        .unwrap_or_else(|| points.partition_point(|p| at(p) <= date) - 1);
    let end = (i.saturating_sub((samples - 1) / 2) + samples).min(n);
    Some(&points[end - samples..end])
}

impl EphemerisFile {
    /// Fails where Orekit cannot build the satellite's propagator, apart from unknown frames.
    pub fn track(&self, satellite: usize) -> Result<Track<'_>, String> {
        let satellite = self.satellites.get(satellite).ok_or("no such satellite")?;
        let mut spans: Vec<(Epoch, &Segment)> = Vec::with_capacity(satellite.segments.len());
        for segment in satellite.segments.iter().map(|&i| &self.segments[i]) {
            segment.check()?;
            // of two segments with the same start, the later one counts
            match spans.binary_search_by_key(&segment.start, |s| s.0) {
                Ok(i) => spans[i].1 = segment,
                Err(i) => spans.insert(i, (segment.start, segment)),
            }
        }
        let (start, first) = spans.first().ok_or("satellite without data")?;
        first.state(*start).ok_or_else(|| format!("no data at the start of satellite {}", satellite.id))?;
        Ok(Track { spans })
    }

    /// A single segment on its own.
    pub fn only(&self, segment: usize) -> Result<Track<'_>, String> {
        let segment = self.segments.get(segment).ok_or("no such segment")?;
        segment.check()?;
        Ok(Track { spans: vec![(segment.start, segment)] })
    }
}

impl<'a> Track<'a> {
    /// The segment used at a date.
    pub fn segment(&self, date: Epoch) -> &'a Segment {
        self.spans[self.spans.partition_point(|s| s.0 <= date).saturating_sub(1)].1
    }

    /// Interpolated state in the frame of the file, None in gaps and outside the data.
    pub fn state(&self, date: Epoch) -> Option<State> { self.segment(date).state(date) }

    /// The state in another frame, where the acceleration is not computed (NaN). Fails if the frame of the file cannot be
    /// converted.
    pub fn state_in(&self, target: Target, earth: &Earth, date: Epoch) -> Result<Option<State>, String> {
        let segment = self.segment(date);
        if target == Target::File { return Ok(segment.state(date)); }
        if let Frame::Other(name) = &segment.frame { return Err(format!("cannot convert from frame {name}")); }
        Ok(segment.state(date).and_then(|[p, v, _]| {
            let [p, v] = [p, v].map(|[x, y, z]| Vector3::new(x, y, z));
            let (p, v) = match (&segment.frame, target) {
                (Frame::Gcrf, Target::Gcrf) | (Frame::Itrf, Target::Itrf) => (p, v),
                (frame, _) => frame.change(target, earth, date)?.position_velocity(p, v),
            };
            Some([[p.x, p.y, p.z], [v.x, v.y, v.z], [f64::NAN; 3]])
        }))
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

/// Appends a number as Java writes it: the fewest digits that identify it, with an exponent below 1e-3 and from 1e7 on.
pub(crate) fn push_number(out: &mut String, value: f64) {
    if value.is_nan() { return out.push_str("NaN"); }
    if value.is_infinite() { return out.push_str(if value > 0.0 { "Infinity" } else { "-Infinity" }); }
    let start = out.len();
    if value == 0.0 || (1.0e-3..1.0e7).contains(&value.abs()) {
        let _ = write!(out, "{value}");
        if !out[start..].contains('.') { out.push_str(".0"); }
        return;
    }
    let _ = write!(out, "{value:E}");
    if !out[start..].contains('.') {
        // at least two digits
        out.truncate(start);
        let _ = write!(out, "{value:.1E}");
    }
}

/// Three coordinates times a unit.
fn vector(fields: &[&str], unit: f64) -> Option<[f64; 3]> {
    let [x, y, z] = fields else { return None };
    Some([number(x)? * unit, number(y)? * unit, number(z)? * unit])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_written_like_in_java() {
        for (value, text) in [(0.0, "0.0"), (-0.0, "-0.0"), (12.0, "12.0"), (1.0e-3, "0.001"), (9.0e-4, "9.0E-4"), (1.25e-7, "1.25E-7"), (9999999.5, "9999999.5"),
            (1.0e7, "1.0E7"), (-1.2345678e22, "-1.2345678E22"), (4.9e-324, "4.9E-324"), (f64::MAX, "1.7976931348623157E308"), (f64::NAN, "NaN")] {
            let mut out = String::new();
            push_number(&mut out, value);
            assert_eq!(out, text);
        }
    }
}
