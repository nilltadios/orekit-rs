//! Delay of signals in the ionosphere: Klobuchar's model, maps of the electron content and NeQuick.
mod ionex;
mod klobuchar;
mod nequick;
mod partials;
mod tables;
mod vtec;
pub use ionex::{Interpolation, Ionex};
pub use klobuchar::Klobuchar;
pub use nequick::{Day, NeQuick, Version};
pub use partials::Source;

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ground::Station;
use crate::math::fast::sin;
use crate::math::Vector3;
use std::f64::consts::PI;

/// A signal between two points, seen from a place below its path, usually the receiver: that place, and the points
/// from there (m; east, north and up). A point at the place itself adds no delay.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Path { pub base: Geodetic, pub ends: [Vector3; 2] }

impl Path {
    /// Sum of the delays from the base to each end, given a function of the end and its elevation.
    fn delay(&self, f: impl Fn(Vector3, f64) -> f64) -> f64 {
        let [a, b] = self.passes();
        let of = |p: Vector3, passes: bool| if passes { f(p, p.delta()) } else { 0.0 };
        of(self.ends[0], a) + of(self.ends[1], b)
    }

    /// Whether the part of the path to each end adds a delay.
    fn passes(&self) -> [bool; 2] {
        let level = |p: Vector3| p.z.abs() < 1.0e-5;
        self.ends.map(|p| {
            let elevation = p.delta();
            let above = elevation > 1.0e-7 && p.norm() > 1.0;
            let grazing = elevation.abs() < 1.0e-5 && self.ends.into_iter().all(level) && self.base.altitude > -1.0e-6;
            above ^ grazing
        })
    }
}

/// From positions around a base to the Earth-fixed frame; the same for all signals of a receiver.
pub struct ToEarth(Station);

impl ToEarth {
    pub fn new(earth: &Ellipsoid, base: &Geodetic) -> Self {
        let s = Station::at(earth, base);
        Self(s.inverse())
    }

    fn position(&self, local: Vector3) -> Vector3 { self.0.local(local) }
}

/// Ratio of the content along a line of sight to that at zenith, for a layer at some height above a sphere.
fn slant(elevation: f64, radius: f64, height: f64) -> f64 {
    let k = sin((0.5 * PI - elevation).abs()) * (radius / (radius + height));
    1.0 / (1.0 - k * k).sqrt()
}

/// Fields of a line, separated by blanks.
fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// A finite number.
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|v: &f64| v.is_finite()) }
