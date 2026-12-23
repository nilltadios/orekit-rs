//! A point well inside a region: the middle of the vertices of a cell, found by following the boundary of the cell as Hipparchus does.
use super::tree::{Cut, Tree};
use super::{Circle, Place, Point, Region, Unresolved};
use crate::math::fast::{normalize_angle, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::PI;

/// A circle that bounds a cell, by its number in the tree of the region; the cell is on the `plus` side or on the other.
struct Side { cut: Cut, plus: bool }

/// The end of an edge, or the start of the next one, with the edges joined there.
struct Vertex { location: Vector3, incoming: bool, outgoing: Option<usize> }

/// A part of the boundary on the circle `side`, with the circles that cut it off at both ends.
struct Edge { start: usize, end: usize, pole: Vector3, side: usize, before: Option<usize>, after: Option<usize> }

/// Angle below which Hipparchus takes two edges for one.
const SAME: f64 = f64::EPSILON / 2.0;

/// The circles around a cell from the first cut on, each reduced to its part between those above it.
fn sides(tree: &Tree, leaf: usize) -> Vec<Side> {
    let mut around: Vec<(Circle, bool)> = Vec::new();
    let mut n = leaf;
    while let Some(parent) = tree.nodes[n].parent {
        if let Some(cut) = &tree.nodes[parent].cut { around.push((cut.circle, n == tree.nodes[parent].plus)); }
        n = parent;
    }
    around.reverse();
    (0..around.len()).map(|i| {
        let mut cut = Some(Cut::whole(around[i].0));
        for (by, plus) in around[..i].iter().rev() { cut = cut.and_then(|c| { let [p, m] = c.split(by, tree.tolerance); if *plus { p } else { m } }); }
        Side { cut: cut.unwrap_or(Cut { circle: around[i].0, arcs: Vec::new() }), plus: around[i].1 }
    }).collect()
}

/// The edges of a cell and their vertices, in the order in which Hipparchus walks through the tree.
fn edges(sides: &[Side], tolerance: f64) -> Result<(Vec<Edge>, Vec<Vertex>), Unresolved> {
    let (mut edges, mut vertices): (Vec<Edge>, Vec<Vertex>) = Default::default();
    let numbers = 0..sides.len();
    for i in numbers.clone().filter(|&i| sides[i].plus).chain(numbers.rev().filter(|&i| !sides[i].plus)) {
        let Side { cut, plus } = &sides[i];
        if cut.arcs.is_empty() && !plus { continue; }
        // what the circles below leave of this one, and those that cut something off
        let (mut part, mut splitters) = (cut.clone(), Vec::new());
        for (j, below) in sides.iter().enumerate().skip(i + 1) {
            let [p, m] = part.split(&below.cut.circle, tolerance);
            let cuts = p.is_some() && m.is_some();
            if p.is_none() && m.is_none() { return Err(Unresolved); }
            if cuts { splitters.push(j); }
            let Some(kept) = (if below.plus { p } else { m }) else { part.arcs.clear(); break };
            if cuts { part = kept; }
        }
        splitters.extend((0..i).rev());
        let nearest = |v: Vector3| {
            let offsets = splitters.iter().map(|&j| (j, sides[j].cut.circle.offset(v).abs()));
            offsets.fold((None, f64::INFINITY), |best, (j, d)| if d < best.1 { (Some(j), d) } else { best }).0.filter(|&j| sides[j].cut.circle.offset(v).abs() <= tolerance)
        };
        for [from, to] in &part.arcs {
            let (from, to) = if from == to || to - from >= TWO_PI { (0.0, TWO_PI) } else { let low = normalize_angle(*from, PI); (low, low + (to - from)) };
            let ends = [from, to].map(|phase| part.circle.at(normalize_angle(phase, PI)).normalize());
            let [a, b] = if *plus { [ends[1], ends[0]] } else { ends };
            let start = vertices.len();
            vertices.push(Vertex { location: a, incoming: false, outgoing: Some(edges.len()) });
            vertices.push(Vertex { location: b, incoming: true, outgoing: None });
            let pole = if *plus { -part.circle.pole } else { part.circle.pole };
            edges.push(Edge { start, end: start + 1, pole, side: i, before: nearest(a), after: nearest(b) });
        }
    }
    Ok((edges, vertices))
}

/// Joins every edge to the one after it: first by the circles where they meet, only then by distance.
fn connect(edges: &mut [Edge], vertices: &mut [Vertex], tolerance: f64) -> Result<(), Unresolved> {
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

/// The middle of the vertices of a cell.
fn middle(tree: &Tree, leaf: usize) -> Result<Point, Unresolved> {
    let (mut edges, mut vertices) = edges(&sides(tree, leaf), tree.tolerance)?;
    if edges.is_empty() { return Err(Unresolved); }
    connect(&mut edges, &mut vertices, tree.tolerance)?;
    let after = |edges: &[Edge], i: usize| vertices[edges[i].end].outgoing.ok_or(Unresolved);
    // edges that go on in the same direction become one
    let (mut previous, mut next) = (0, after(&edges, 0)?);
    while next != 0 {
        if edges[previous].pole.angle(edges[next].pole) <= SAME { edges[previous].end = edges[after(&edges, next)?].start; }
        previous = next;
        next = after(&edges, next)?;
    }
    let (mut sum, mut count, mut i) = (Vector3::ZERO, 0, 0);
    while count == 0 || i != 0 {
        sum = sum + vertices[edges[i].start].location + vertices[edges[i].end].location;
        count += 1;
        i = after(&edges, i)?;
    }
    let mean = sum.scale(1.0 / (2 * count) as f64);
    // the two corners of a cell between two half circles can cancel each other
    if mean.norm() == 0.0 { Err(Unresolved) } else { Ok(Point::along(mean.normalize())) }
}

impl Region {
    /// The middle of one of the cells inside, `None` for an empty region. The point of a very thin cell can turn out to be outside.
    pub(crate) fn inside_point(&self) -> Result<Option<Point>, Unresolved> {
        let mut doubtful = None;
        let mut waiting = vec![self.root];
        while let Some(n) = waiting.pop() {
            let node = &self.tree.nodes[n];
            if node.cut.is_some() { waiting.extend([node.plus, node.minus]); continue; }
            if !node.inside.ok_or(Unresolved)? { continue; }
            let point = middle(&self.tree, n)?;
            if self.place(&point)? == Place::Inside { return Ok(Some(point)); }
            doubtful = Some(point);
        }
        Ok(doubtful)
    }
}
