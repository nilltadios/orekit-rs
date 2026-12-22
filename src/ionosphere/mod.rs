//! Delay of signals in the ionosphere: Klobuchar's model, maps of the electron content and NeQuick.
mod ionex;
mod klobuchar;
mod nequick;
mod tables;
pub use ionex::{Interpolation, Ionex};
pub use klobuchar::Klobuchar;
pub use nequick::{Day, NeQuick, Version};

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ground::Station;
use crate::math::Vector3;

/// A signal between two points, seen from a place below its path, usually the receiver: that place, and the points
/// from there (m; east, north and up). A point at the place itself adds no delay.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Path { pub base: Geodetic, pub ends: [Vector3; 2] }

impl Path {
    /// Sum of the delays from the base to each end, given a function of the end and its elevation.
    fn delay(&self, f: impl Fn(Vector3, f64) -> f64) -> f64 {
        let level = |p: Vector3| p.z.abs() < 1.0e-5;
        let [a, b] = self.ends.map(|p| {
            let elevation = p.delta();
            let above = elevation > 1.0e-7 && p.norm() > 1.0;
            let grazing = elevation.abs() < 1.0e-5 && self.ends.into_iter().all(level) && self.base.altitude > -1.0e-6;
            if above ^ grazing { f(p, elevation) } else { 0.0 }
        });
        a + b
    }
}

/// From positions around a base to the Earth-fixed frame; the same for all signals of a receiver.
pub struct ToEarth(Station);

impl ToEarth {
    pub fn new(earth: &Ellipsoid, base: &Geodetic) -> Self {
        let s = Station::new(earth, base.latitude, base.longitude, base.altitude);
        Self(Station { offset: -s.rotation.apply(s.offset), rotation: s.rotation.revert() })
    }

    fn position(&self, local: Vector3) -> Vector3 { self.0.local(local) }
}

/// Fields of a line, separated by blanks.
fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// A plain number, unlike `parse`, which also takes "inf" and "nan".
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|_| s.bytes().all(|c| matches!(c, b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E'))) }
