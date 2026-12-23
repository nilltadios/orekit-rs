//! Delay of signals in the ionosphere: Klobuchar's model, maps of the electron content and NeQuick.
mod ionex;
mod klobuchar;
mod nequick;
mod tables;
mod vtec;
pub use ionex::{Interpolation, Ionex};
pub use klobuchar::Klobuchar;
pub use nequick::{Day, NeQuick, Version};

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ground::Station;
use crate::math::roots::solve;
use crate::math::Vector3;

/// A signal between two points, seen from a place below its path, usually the receiver: that place, and the points
/// from there (m; east, north and up). A point at the place itself adds no delay.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Path { pub base: Geodetic, pub ends: [Vector3; 2] }

impl Path {
    /// Between two positions in the Earth-fixed frame, with the base where the way is lowest. `None` if that is not found.
    pub fn between(earth: &Ellipsoid, ends: [Vector3; 2]) -> Option<Self> {
        let base = lowest(earth, ends)?;
        // there and back, as Orekit has it
        let axes = ToEarth::new(earth, &base).0.inverse();
        Some(Self { base, ends: ends.map(|p| axes.local(p)) })
    }

    /// Whether there is a delay from the base to one of the ends, seen at some elevation.
    fn counts(&self, end: Vector3, elevation: f64) -> bool {
        let level = |p: Vector3| p.z.abs() < 1.0e-5;
        let above = elevation > 1.0e-7 && end.norm() > 1.0;
        let grazing = elevation.abs() < 1.0e-5 && self.ends.into_iter().all(level) && self.base.altitude > -1.0e-6;
        above ^ grazing
    }

    /// Sum of the delays from the base to each end, given a function of the end and its elevation.
    fn delay(&self, f: impl Fn(Vector3, f64) -> f64) -> f64 {
        let [a, b] = self.ends.map(|p| { let elevation = p.delta(); if self.counts(p, elevation) { f(p, elevation) } else { 0.0 } });
        a + b
    }
}

/// The lowest point of a straight way.
fn lowest(earth: &Ellipsoid, ends: [Vector3; 2]) -> Option<Geodetic> {
    let along = ends[1] - ends[0];
    let at = |x: f64| earth.geodetic(Vector3::combine([1.0 - x, x], ends));
    let climb = |g: &Geodetic| along.dot(g.zenith());
    let (first, last) = (at(0.0), at(1.0));
    if climb(&first) >= 0.0 { return Some(first); }
    if climb(&last) <= 0.0 { return Some(last); }
    solve(|x| climb(&at(x)), 0.0, 1.0, 1.0e-14, 1000).map(at)
}

/// From positions around a base to the Earth-fixed frame; the same for all signals of a receiver.
pub struct ToEarth(Station);

impl ToEarth {
    pub fn new(earth: &Ellipsoid, base: &Geodetic) -> Self {
        Self(Station::new(earth, base.latitude, base.longitude, base.altitude).inverse())
    }

    fn position(&self, local: Vector3) -> Vector3 { self.0.local(local) }
}

/// Fields of a line, separated by blanks.
fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// A finite number.
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|v: &f64| v.is_finite()) }
