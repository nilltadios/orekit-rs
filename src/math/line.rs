//! Straight lines in space.
use super::Vector3;
use crate::errors::Hipparchus;

/// A line with a unit direction; `origin` is its point closest to the origin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line { pub origin: Vector3, pub direction: Vector3 }

impl Line {
    /// The line through a point along a direction of any length but zero.
    pub fn along(point: Vector3, direction: Vector3) -> Self {
        let square = direction.norm_sq();
        Self { origin: Vector3::combine([1.0, -point.dot(direction) / square], [point, direction]), direction: direction.scale(1.0 / square.sqrt()) }
    }
    /// From one point to another, which must not be the same.
    pub fn through(a: Vector3, b: Vector3) -> Result<Self, Hipparchus> { if (b - a).norm_sq() == 0.0 { Err(Hipparchus::ZeroNorm) } else { Ok(Self::along(a, b - a)) } }
    /// Distance of the projection of a point from the origin of the line, along it.
    pub fn abscissa(&self, point: Vector3) -> f64 { (point - self.origin).dot(self.direction) }
    pub fn at(&self, abscissa: f64) -> Vector3 { Vector3::combine([1.0, abscissa], [self.origin, self.direction]) }
}
