//! Delay of signals in the ionosphere: Klobuchar's model, maps of the electron content and NeQuick. Functions named `field_...` are for numbers with any derivatives, and round as Orekit does with these.
mod ionex;
mod klobuchar;
mod nequick;
mod partials;
mod tables;
mod vtec;
pub use ionex::{Interpolation, Ionex};
pub use klobuchar::Klobuchar;
pub use nequick::{Day, NeQuick, Version};
pub(crate) use partials::azimuth;
pub use partials::{field_slant, Source};

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::FieldStaticTransform;
use crate::ground::Station;
use crate::math::fast::sin;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use std::f64::consts::PI;

/// A signal between two points, seen from a place below its path, usually the receiver: that place, and the points
/// from there (m; east, north and up). A point at the place itself adds no delay.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Path { pub base: Geodetic, pub ends: [Vector3; 2] }

impl Path {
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

    /// The same for both ends.
    fn passes(&self) -> [bool; 2] { self.ends.map(|p| self.counts(p, p.delta())) }
}

/// From positions around a base to the Earth-fixed frame; the same for all signals of a receiver.
pub struct ToEarth(Station);

impl ToEarth {
    pub fn new(earth: &Ellipsoid, base: &Geodetic) -> Self {
        Self(Station::at(earth, base).inverse())
    }

    fn position(&self, local: Vector3) -> Vector3 { self.0.local(local) }
    fn frame<T: Scalar>(&self) -> FieldStaticTransform<T> { FieldStaticTransform::fixed(&self.0.frame()) }
}

/// Ratio of the content along a line of sight to that at zenith, for a layer at some height above a sphere.
fn slant(elevation: f64, radius: f64, height: f64) -> f64 {
    let k = sin((0.5 * PI - elevation).abs()) * (radius / (radius + height));
    1.0 / (1.0 - k * k).sqrt()
}

/// The larger of a constant and a number, which is also taken if both are equal.
fn larger<T: Scalar>(c: f64, x: T) -> T { if x.value() < c { c.into() } else { x } }

/// Fields of a line, separated by blanks.
fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// A finite number.
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|v: &f64| v.is_finite()) }
