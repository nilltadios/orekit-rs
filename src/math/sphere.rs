//! Regions on the unit sphere bounded by arcs of great circles, as Hipparchus describes them: a tree of circles that cut the
//! sphere into convex cells, each inside or outside.
mod arcs;
mod boundary;
mod cap;
mod cells;
mod outline;
mod polygon;
mod tree;
pub(crate) use arcs::{closest_end, holds};
pub use boundary::{Boundary, Edge};
pub use cap::Cap;
pub use tree::Region;

use crate::errors::{Error, Hipparchus, HIPPARCHUS};
use crate::math::fast::{atan2, normalize_angle, sin_cos, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::{FRAC_PI_2, PI};

/// Where Hipparchus gives up: vertices that do not define a circle, a boundary that does not close, or cells too thin for it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Unresolved {
    /// A tree of circles that misses something.
    Tree,
    /// A boundary that is not closed.
    Open,
    /// A boundary with less than the smallest thickness.
    Thin(f64),
    /// Two directions, or a middle, that cancel each other.
    Nowhere,
    /// Three points nearly on a line.
    Flat,
    /// Four points in a plane, or three on a line.
    NoBall,
    /// The smallest ball becomes smaller with more points, or a cell has several boundaries.
    Impossible,
    /// More vertices left out than there are.
    Reversed(usize, usize),
}

impl From<Unresolved> for Error {
    #[cold]
    fn from(why: Unresolved) -> Self {
        match why {
            Unresolved::Tree => Self::unchecked("a region of the sphere that cannot be resolved with its tolerance"),
            Unresolved::Open => Hipparchus::OutlineBoundaryLoopOpen.into(),
            Unresolved::Thin(tolerance) => Self::new(Hipparchus::TooSmallTolerance, [tolerance.into(), "Sphere2D.SMALLEST_TOLERANCE".into(), SMALLEST_TOLERANCE.into()]),
            Unresolved::Nowhere => Hipparchus::CannotNormalizeAZeroNormVector.into(),
            Unresolved::Flat => Hipparchus::ZeroNorm.into(),
            Unresolved::NoBall => Hipparchus::ZeroDenominator.into(),
            Unresolved::Impossible => Self::new(Hipparchus::InternalError, [HIPPARCHUS.into()]),
            Unresolved::Reversed(a, b) => Self::new(Hipparchus::LowerEndpointAboveUpperEndpoint, [(a as i32).into(), (b as i32).into()]),
        }
    }
}

/// Smallest thickness of a boundary that Hipparchus accepts (rad).
pub(crate) const SMALLEST_TOLERANCE: f64 = TWO_PI.next_up() - TWO_PI;

/// A point by its azimuth `theta` and its angle `phi` from the z axis, with the unit vector to it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Point { pub theta: f64, pub phi: f64, pub vector: Vector3 }

/// Where a point is with respect to a region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Place { Inside, Outside, Boundary }

impl Point {
    pub fn new(theta: f64, phi: f64) -> Self {
        let ((st, ct), (sp, cp)) = (sin_cos(theta), sin_cos(phi));
        Self { theta, phi, vector: Vector3::new(ct * sp, st * sp, cp) }
    }
    /// In the direction of a vector of any length.
    pub fn along(v: Vector3) -> Self { Self { theta: atan2(v.y, v.x), phi: Vector3::PLUS_K.angle(v), vector: v.normalize() } }
    /// On the other side of the sphere.
    pub fn opposite(&self) -> Self { Self { theta: PI + self.theta, phi: PI - self.phi, vector: -self.vector } }
}

/// A great circle, with the interior on the side of its pole.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Circle { pub pole: Vector3, x: Vector3, y: Vector3 }

/// Arcs of a circle, each from a phase to a larger one.
pub(crate) type Arcs = Vec<[f64; 2]>;

impl Circle {
    /// The pole can have any length but zero.
    pub fn around(pole: Vector3) -> Result<Self, Unresolved> {
        let norm = pole.norm();
        if norm == 0.0 { return Err(Unresolved::Nowhere); }
        if 0.6 * norm == 0.0 { return Err(Unresolved::Flat); }
        let x = pole.orthogonal();
        Ok(Self { pole: pole.normalize(), x, y: pole.cross(x).normalize() })
    }
    pub fn with_axes([pole, x, y]: [Vector3; 3]) -> Self { Self { pole, x, y } }
    pub fn axes(&self) -> [Vector3; 3] { [self.pole, self.x, self.y] }
    pub fn through(a: Vector3, b: Vector3) -> Result<Self, Unresolved> { Self::around(a.cross(b)) }
    fn reverse(self) -> Self { Self { pole: -self.pole, y: -self.y, ..self } }
    pub fn phase(&self, direction: Vector3) -> f64 { PI + atan2(-direction.dot(self.y), -direction.dot(self.x)) }
    pub fn at(&self, phase: f64) -> Vector3 { let (s, c) = sin_cos(phase); Vector3::combine([c, s], [self.x, self.y]) }
    /// Angle from the circle, negative on the side of the interior.
    pub fn offset(&self, direction: Vector3) -> f64 { self.pole.angle(direction) - FRAC_PI_2 }

    /// Start and length of the half of this circle that is inside another one.
    pub fn half_inside(&self, other: &Self) -> [f64; 2] {
        let middle = self.phase(other.pole);
        let width = (middle + FRAC_PI_2) - (middle - FRAC_PI_2);
        let low = normalize_angle(middle - FRAC_PI_2, PI);
        [low, (low + width) - low]
    }

    /// The parts of some arcs of this circle outside and inside another one (`SubCircle.split`), `None` if the two are the same.
    pub fn split(&self, arcs: &Arcs, by: &Self, tolerance: f64) -> Option<[Option<Arcs>; 2]> {
        let angle = self.pole.angle(by.pole);
        if angle < tolerance || angle > PI - tolerance { return None; }
        let [low, length] = self.half_inside(by);
        let reference = PI + low;
        let (mut inside, mut outside) = (Vec::new(), Vec::new());
        for &[from, to] in arcs {
            let start = normalize_angle(from, reference) - low;
            let offset = from - start;
            let end = to - offset;
            // the limits of the arc, starting inside or outside, and where it crosses from one to the other
            let (mut here, mut there, mut next) = if start < length { (&mut inside, &mut outside, length) } else { (&mut outside, &mut inside, TWO_PI) };
            here.push(from);
            for after in [if start < length { TWO_PI } else { TWO_PI + length }, f64::INFINITY] {
                if end <= next { break; }
                let limit = next + offset;
                here.push(limit);
                there.push(limit);
                std::mem::swap(&mut here, &mut there);
                next = after;
            }
            here.push(to);
        }
        Some([outside, inside].map(|limits| gather(limits, tolerance)))
    }
}

/// Arcs from their limits, leaving out those that are too short (`ArcsSet.createSplitPart`).
fn gather(mut limits: Vec<f64>, tolerance: f64) -> Option<Arcs> {
    let mut i = 0;
    while i < limits.len() {
        let j = (i + 1) % limits.len();
        let a = limits[i];
        if (normalize_angle(limits[j], a) - a).abs() > tolerance { i += 1; continue; }
        if j > 0 {
            limits.drain(i..=j);
        } else {
            let end = limits.pop()?;
            if limits.is_empty() { return None; }
            let start = limits.remove(0);
            if limits.is_empty() { return (end - start > PI).then(|| vec![[0.0, TWO_PI]]); }
            let first = limits.remove(0);
            limits.push(first + TWO_PI);
            i += 1;
        }
    }
    let mut arcs: Arcs = limits.as_chunks::<2>().0.iter().map(|p| {
        let [from, to] = p.map(|a| normalize_angle(a, PI));
        [from, if to < from { to + TWO_PI } else { to }]
    }).collect();
    arcs.sort_by(|a, b| a[0].total_cmp(&b[0]));
    (!arcs.is_empty()).then_some(arcs)
}
