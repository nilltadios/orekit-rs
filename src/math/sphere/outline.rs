//! The boundary of a region or of one of its cells, joined from its edges as Hipparchus does.
use super::{Arcs, Circle, Unresolved};
use crate::math::fast::{normalize_angle, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::PI;

/// The end of an edge, or the start of the next one, with the edges joined there.
pub(super) struct Vertex { pub location: Vector3, incoming: bool, outgoing: Option<usize> }

/// A part of the boundary on the circle `side`, with the circles that cut it off at both ends.
pub(super) struct Edge { pub start: usize, pub end: usize, pub circle: Circle, pub length: f64, side: usize, before: Option<usize>, after: Option<usize> }

#[derive(Default)]
pub(super) struct Outline { pub edges: Vec<Edge>, pub vertices: Vec<Vertex> }

/// Angle below which Hipparchus takes two edges for one.
const SAME: f64 = f64::EPSILON / 2.0;

impl Outline {
    /// Adds arcs of a circle, with the interior outside the circle if `reversed`; `nearest` gives the other circle at an end.
    pub fn add(&mut self, circle: &Circle, arcs: &Arcs, reversed: bool, side: usize, nearest: &dyn Fn(Vector3) -> Option<usize>) {
        for [from, to] in arcs {
            let (from, to) = if from == to || to - from >= TWO_PI { (0.0, TWO_PI) } else { let low = normalize_angle(*from, PI); (low, low + (to - from)) };
            let ends = [from, to].map(|phase| circle.at(normalize_angle(phase, PI)).normalize());
            let [a, b] = if reversed { [ends[1], ends[0]] } else { ends };
            let start = self.vertices.len();
            self.vertices.push(Vertex { location: a, incoming: false, outgoing: Some(self.edges.len()) });
            self.vertices.push(Vertex { location: b, incoming: true, outgoing: None });
            let circle = if reversed { circle.reverse() } else { *circle };
            self.edges.push(Edge { start, end: start + 1, circle, length: to - from, side, before: nearest(a), after: nearest(b) });
        }
    }

    /// Joins every edge to the one after it: first by the circles where they meet, only then by distance.
    pub fn connect(&mut self, tolerance: f64) -> Result<(), Unresolved> {
        let Self { edges, vertices } = self;
        let follows = |a: &Edge, b: &Edge| a.after == Some(b.side) && b.before == Some(a.side);
        let resumes = |a: &Edge, b: &Edge| a.side == b.side && a.after == b.before;
        for pass in 0..3 {
            for i in 0..edges.len() {
                let end = edges[i].end;
                if vertices[end].outgoing.is_some() { continue; }
                let here = vertices[end].location;
                let mut free = (0..edges.len()).filter(|&k| !vertices[edges[k].start].incoming);
                let next = if pass < 2 {
                    let fits: &dyn Fn(&Edge, &Edge) -> bool = if pass == 0 { &follows } else { &resumes };
                    free.find(|&k| fits(&edges[i], &edges[k]) && here.dot(vertices[edges[k].start].location) > 0.0)
                } else {
                    let distances = free.map(|k| (k, here.distance(vertices[edges[k].start].location)));
                    distances.fold(None, |best: Option<(usize, f64)>, new| if best.is_none_or(|b| new.1 < b.1) { Some(new) } else { best }).filter(|b| b.1 <= tolerance).map(|b| b.0)
                };
                if let Some(k) = next { edges[i].end = edges[k].start; vertices[edges[k].start].incoming = true; }
            }
        }
        if edges.iter().all(|e| vertices[e.end].outgoing.is_some()) { Ok(()) } else { Err(Unresolved) }
    }

    fn after(&self, i: usize) -> Result<usize, Unresolved> { self.vertices[self.edges[i].end].outgoing.ok_or(Unresolved) }

    /// Goes once around from an edge, whose number and those of the others are given to `visit`; edges that go on in the same direction become one.
    pub fn follow(&mut self, first: usize, visit: &mut dyn FnMut(usize)) -> Result<(), Unresolved> {
        visit(first);
        let (mut previous, mut next) = (first, self.after(first)?);
        while next != first {
            visit(next);
            if self.edges[previous].circle.pole.angle(self.edges[next].circle.pole) <= SAME {
                self.edges[previous].end = self.edges[self.after(next)?].start;
                self.edges[previous].length += self.edges[next].length;
            }
            previous = next;
            next = self.after(next)?;
        }
        Ok(())
    }

    /// The first edge of each closed line, after [`Self::follow`] around it.
    pub fn loops(&mut self) -> Result<Vec<usize>, Unresolved> {
        let mut done = vec![false; self.edges.len()];
        let mut firsts = Vec::new();
        while let Some(first) = done.iter().position(|d| !d) {
            firsts.push(first);
            self.follow(first, &mut |i| done[i] = true)?;
        }
        Ok(firsts)
    }

    /// The edges in order from one of them on.
    pub fn ring(&self, first: usize) -> Result<Vec<usize>, Unresolved> {
        let mut order = vec![first];
        let mut next = self.after(first)?;
        while next != first { order.push(next); next = self.after(next)?; }
        Ok(order)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_whole_circle_starts_at_its_first_phase() {
        let circle = Circle::around(Vector3::PLUS_K).unwrap();
        let mut outline = Outline::default();
        outline.add(&circle, &vec![[1.0, 1.0 + TWO_PI], [2.0, 2.0]], false, 0, &|_| None);
        for edge in &outline.edges { assert_eq!((outline.vertices[edge.start].location.distance(circle.at(0.0)), edge.length), (0.0, TWO_PI)); }
    }
}
