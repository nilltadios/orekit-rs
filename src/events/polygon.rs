//! Fields of view with straight edges. Hipparchus describes them by a tree of great circles, each cut where it meets the
//! others; for a regular polygon that is a list, in which every edge comes out as an arc of its circle.
use crate::errors::{Error, Hipparchus};
use crate::math::fast::{atan, cos, normalize_angle, sin_cos, tan, TWO_PI};
use crate::math::sphere::{closest_end, holds, Circle, SMALLEST_TOLERANCE};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::{FRAC_PI_2, PI};

/// The part of a circle that is an edge.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Edge { circle: Circle, from: f64, to: f64 }

/// A regular polygon on the sphere of directions.
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon { edges: Vec<Edge>, tolerance: f64, centre: Vector3, /// Of the cone through the vertices.
    radius: f64 }

#[cold]
fn odd() -> Error { Error::refused("a field of view whose sides are cut by others") }

/// The vertices of a regular polygon, the first one as Orekit gives it to Hipparchus, and the half aperture of the cone through them.
pub(super) struct Corners { pub vertices: Vec<Vector3>, pub vertex: Vector3, pub cone: f64 }

impl Corners {
    pub fn regular(centre: Vector3, meridian: Vector3, radius: f64, n: usize, inside: bool) -> Result<Self, Error> {
        if centre.cross(meridian).norm() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        let turn = PI / n as f64;
        let cone = if inside { atan(tan(radius) / cos(turn)) } else { radius };
        let (sin, cos) = sin_cos(cone);
        let z = centre.normalize();
        let y = centre.cross(meridian).normalize();
        let x = y.cross(z);
        let vertex = if inside {
            let (sin_turn, cos_turn) = sin_cos(turn);
            Vector3::combine([sin * cos_turn, sin * sin_turn, cos], [x, y, z])
        } else { Vector3::combine([sin, cos], [x, z]) };
        let next = Rotation::from_axis_angle(centre, TWO_PI / n as f64, Convention::VectorOperator);
        let first = Rotation::from_axis_angle(centre.cross(vertex), cone, Convention::VectorOperator).apply(centre).normalize();
        Ok(Self { vertices: std::iter::successors(Some(first), |v| Some(next.apply(*v).normalize())).take(n).collect(), vertex, cone })
    }
}

impl Polygon {
    /// With `n` sides around `centre` and a vertex in the direction of `meridian` from it, or the middle of a side if the cone of
    /// half aperture `radius` is to touch the sides (`inside`) instead of the vertices. An error for a polygon that is too
    /// small for Hipparchus or not smaller than a hemisphere, or with more than 10,000 sides.
    pub fn regular(centre: Vector3, meridian: Vector3, radius: f64, n: usize, inside: bool) -> Result<Self, Error> {
        if !(3..=10_000).contains(&n) { return Err(Error::refused("a field of view with less than 3 or more than 10,000 sides")); }
        if !(radius > 0.0 && radius < FRAC_PI_2) { return Err(Error::refused("a field of view that is empty or not smaller than a hemisphere")); }
        let Corners { vertices, vertex, cone } = Corners::regular(centre, meridian, radius, n, inside)?;
        let tolerance = 1.0e-12 * cone;
        if tolerance < SMALLEST_TOLERANCE { return Err(Error::new(Hipparchus::TooSmallTolerance, [tolerance.into(), "Sphere2D.SMALLEST_TOLERANCE".into(), SMALLEST_TOLERANCE.into()])); }
        let circles: Vec<Circle> = (0..n).map(|i| Circle::through(vertices[(i + n - 1) % n], vertices[i])).collect::<Result<_, _>>().map_err(|_| Error::refused("a field of view without directions"))?;
        // Hipparchus would cut an edge that is not on the inner side of all others
        let straight = |c: &Circle| vertices.iter().all(|&v| c.offset(v) < tolerance);
        if !circles.iter().all(straight) { return Err(odd()); }
        let edges = (0..n).map(|i| {
            let own = &circles[i];
            let mut arcs = vec![[0.0, TWO_PI]];
            for by in circles[..i].iter().rev() { let [_, inner] = own.split(&arcs, by, tolerance)?; arcs = inner?; }
            for by in &circles[i + 1..] { if let [Some(_), inner] = own.split(&arcs, by, tolerance)? { arcs = inner?; } }
            let [[from, to]] = arcs[..] else { return None };
            Some(Edge { circle: *own, from, to })
        }).collect::<Option<_>>().ok_or_else(odd)?;
        Ok(Self { edges, tolerance, centre: centre.normalize(), radius: centre.angle(vertex) })
    }

    /// Angle from the boundary, negative inside; far outside, at least `far` more than the cone through the vertices, from that cone.
    pub(super) fn offset(&self, sight: Vector3, far: f64) -> f64 {
        let sight = sight.normalize();
        let crude = self.centre.angle(sight) - self.radius;
        if crude > far { return crude; }
        let mut closest = f64::INFINITY;
        let mut meet = |e: &Edge, offset: f64| if offset.abs() < closest {
            let phase = normalize_angle(e.circle.phase(sight), PI);
            if holds(&[[e.from, e.to]], phase, self.tolerance) { closest = offset.abs(); return; }
            let end = closest_end(&[[e.from, e.to]], phase).unwrap_or(e.from);
            let distance = sight.angle(e.circle.at(normalize_angle(end, PI)).normalize());
            if distance < closest { closest = distance; }
        };
        // Hipparchus meets the edges that see the direction outside first, then the others from the last one on
        let mut outside = false;
        for e in &self.edges { let d = e.circle.offset(sight); if d.is_nan() || d > 0.0 { outside = true; meet(e, d); } }
        for e in self.edges.iter().rev() { let d = e.circle.offset(sight); if d <= 0.0 { meet(e, d); } }
        if outside { closest } else { -closest }
    }
}
