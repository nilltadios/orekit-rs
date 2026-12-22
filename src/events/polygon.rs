//! Fields of view with straight edges. Hipparchus describes them by a tree of great circles, each cut where it meets the
//! others; for a regular polygon that is a list, in which every edge comes out as an arc of its circle.
use crate::math::fast::{atan, atan2, cos, normalize_angle, sin_cos, tan, TWO_PI};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::{FRAC_PI_2, PI};

/// A great circle, with the interior on the side of its pole, and the part of it that is an edge.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Edge { pole: Vector3, x: Vector3, y: Vector3, from: f64, to: f64 }

/// A regular polygon on the sphere of directions.
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon { edges: Vec<Edge>, tolerance: f64, centre: Vector3, /// Of the cone through the vertices.
    radius: f64 }

/// Arcs of a circle, each from a phase to a larger one.
type Arcs = Vec<[f64; 2]>;

impl Edge {
    fn between(a: Vector3, b: Vector3) -> Self {
        let pole = a.cross(b);
        let x = pole.orthogonal();
        Self { pole: pole.normalize(), x, y: pole.cross(x).normalize(), from: 0.0, to: TWO_PI }
    }
    fn phase(&self, direction: Vector3) -> f64 { PI + atan2(-direction.dot(self.y), -direction.dot(self.x)) }
    /// Angle from the circle, negative on the side of the interior.
    fn offset(&self, direction: Vector3) -> f64 { self.pole.angle(direction) - FRAC_PI_2 }

    /// The parts of some arcs of this circle outside and inside another one (`SubCircle.split`).
    fn split(&self, arcs: &Arcs, by: &Self, tolerance: f64) -> Option<[Option<Arcs>; 2]> {
        let angle = self.pole.angle(by.pole);
        if angle < tolerance || angle > PI - tolerance { return None; }
        let middle = self.phase(by.pole);
        let width = (middle + FRAC_PI_2) - (middle - FRAC_PI_2);
        let low = normalize_angle(middle - FRAC_PI_2, PI);
        let (length, reference) = ((low + width) - low, PI + low);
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

    /// Whether a phase is on the edge.
    fn holds(&self, phase: f64, tolerance: f64) -> bool {
        let near = |limit: f64| (phase - limit).abs() < tolerance;
        if self.to <= TWO_PI { near(self.from) || phase >= self.from && (near(self.to) || phase <= self.to) } else {
            let to = self.to - TWO_PI;
            near(self.from) || phase >= self.from || near(to) || phase <= to
        }
    }

    /// Phase of the end of the edge that is closest to a phase outside it (`ArcsSet.projectToBoundary`).
    fn end(&self, phase: f64) -> f64 {
        let (before, after) = if phase < self.from { (phase - (self.to - TWO_PI), self.from - phase) }
            else if phase <= self.to { return if self.from - phase < phase - self.to { self.to } else { self.from } }
            else { (phase - self.to, self.from + TWO_PI - phase) };
        if before < after { self.to } else { self.from }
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
    let mut arcs: Arcs = limits.chunks_exact(2).map(|p| {
        let [from, to] = [p[0], p[1]].map(|a| normalize_angle(a, PI));
        [from, if to < from { to + TWO_PI } else { to }]
    }).collect();
    arcs.sort_by(|a, b| a[0].total_cmp(&b[0]));
    (!arcs.is_empty()).then_some(arcs)
}

impl Polygon {
    /// With `n` sides around `centre` and a vertex in the direction of `meridian` from it, or the middle of a side if the cone of
    /// half aperture `radius` is to touch the sides (`inside`) instead of the vertices. `None` for a polygon that is too
    /// small for Hipparchus or not smaller than a hemisphere, or with more than 10,000 sides.
    pub fn regular(centre: Vector3, meridian: Vector3, radius: f64, n: usize, inside: bool) -> Option<Self> {
        if !(3..=10_000).contains(&n) || !(radius > 0.0 && radius < FRAC_PI_2) { return None; }
        let turn = PI / n as f64;
        let cone = if inside { atan(tan(radius) / cos(turn)) } else { radius };
        let tolerance = 1.0e-12 * cone;
        if tolerance < TWO_PI.next_up() - TWO_PI { return None; }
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
        let vertices: Vec<Vector3> = std::iter::successors(Some(first), |v| Some(next.apply(*v).normalize())).take(n).collect();
        let circles: Vec<Edge> = (0..n).map(|i| Edge::between(vertices[(i + n - 1) % n], vertices[i])).collect();
        // Hipparchus would cut an edge that is not on the inner side of all others
        let straight = |c: &Edge| vertices.iter().all(|&v| c.offset(v) < tolerance);
        if !circles.iter().all(straight) { return None; }
        let edges = (0..n).map(|i| {
            let own = &circles[i];
            let mut arcs = vec![[0.0, TWO_PI]];
            for by in circles[..i].iter().rev() { let [_, inner] = own.split(&arcs, by, tolerance)?; arcs = inner?; }
            for by in &circles[i + 1..] { if let [Some(_), inner] = own.split(&arcs, by, tolerance)? { arcs = inner?; } }
            let [[from, to]] = arcs[..] else { return None };
            Some(Edge { from, to, ..*own })
        }).collect::<Option<_>>()?;
        Some(Self { edges, tolerance, centre: z, radius: centre.angle(vertex) })
    }

    /// Angle from the boundary, negative inside; far outside, at least `far` more than the cone through the vertices, from that cone.
    pub(super) fn offset(&self, sight: Vector3, far: f64) -> f64 {
        let sight = sight.normalize();
        let crude = self.centre.angle(sight) - self.radius;
        if crude > far { return crude; }
        let mut closest = f64::INFINITY;
        let mut meet = |e: &Edge, offset: f64| if offset.abs() < closest {
            let phase = normalize_angle(e.phase(sight), PI);
            if e.holds(phase, self.tolerance) { closest = offset.abs(); return; }
            let (sin, cos) = sin_cos(normalize_angle(e.end(phase), PI));
            let distance = sight.angle(Vector3::combine([cos, sin], [e.x, e.y]).normalize());
            if distance < closest { closest = distance; }
        };
        // Hipparchus meets the edges that see the direction outside first, then the others from the last one on
        let mut outside = false;
        for e in &self.edges { let d = e.offset(sight); if d.is_nan() || d > 0.0 { outside = true; meet(e, d); } }
        for e in self.edges.iter().rev() { let d = e.offset(sight); if d <= 0.0 { meet(e, d); } }
        if outside { closest } else { -closest }
    }
}
