//! Straight lines through points with derivatives, rounded as Hipparchus' `FieldLine`.
use super::gradient::Triple;
use super::scalar::Scalar;
use crate::errors::Hipparchus;

/// A line with a unit direction; `origin` is its point closest to the origin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldLine<T> { pub origin: Triple<T>, pub direction: Triple<T> }

impl<T: Scalar> FieldLine<T> {
    /// The line from one point to another, which must not be the same.
    pub fn through(a: Triple<T>, b: Triple<T>) -> Result<Self, Hipparchus> {
        let way = b - a;
        let square = way.norm_sq();
        if square.value() == 0.0 { return Err(Hipparchus::ZeroNorm); }
        Ok(Self { direction: way.by(square.sqrt().inverse()), origin: Triple::sum([T::ONE, -a.dot(way) / square], [a, way]) })
    }

    /// Distance of the projection of a point from the origin of the line, along it.
    pub fn abscissa(&self, point: Triple<T>) -> T { (point - self.origin).dot(self.direction) }
    pub fn at(&self, abscissa: T) -> Triple<T> { Triple::sum([T::ONE, abscissa], [self.origin, self.direction]) }
    /// The same for a distance without derivatives.
    pub fn at_fixed(&self, abscissa: f64) -> Triple<T> { Triple::sum_of([1.0, abscissa], [self.origin, self.direction]) }
}
