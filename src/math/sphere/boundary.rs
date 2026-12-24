//! The boundary of a region: its edges one after the other, and the way to it from any point.
use super::tree::{Cut, Tree};
use super::{closest_end, holds, join, Circle, Region, Unresolved};
use crate::math::fast::{normalize_angle, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::PI;

/// Part of a great circle from its start, with the region on the side of the pole.
#[derive(Clone, Copy, Debug)]
pub struct Edge { pub start: Vector3, pub length: f64, circle: Circle, end: Vector3 }

impl Edge {
    /// The point at an angle from the start.
    pub fn at(&self, angle: f64) -> Vector3 { self.circle.at(angle + self.circle.phase(self.start)) }
}

/// The parts of a cut that have the region on one side only: on the inner side, or on the outer side. With the cuts that meet them.
#[derive(Clone, Debug, Default)]
struct Border { inner: Option<Cut>, outer: Option<Cut>, crossed: Vec<usize> }

/// What of a cut touches cells in the region (1) and others (0), and the cuts that divide it.
#[derive(Default)]
struct Touch { parts: [Option<Cut>; 2], cuts: [Vec<usize>; 2] }

fn insert(list: &mut Vec<usize>, more: &[usize]) { for &n in more { if !list.contains(&n) { list.push(n); } } }

impl Touch {
    fn of(tree: &Tree, n: usize, cut: &Cut) -> Result<Self, Unresolved> {
        let mut touch = Self::default();
        touch.visit(tree, n, cut.clone(), &mut Vec::new())?;
        for part in &mut touch.parts { if part.as_ref().is_some_and(|c| c.arcs.is_empty()) { *part = None; } }
        Ok(touch)
    }
    fn visit(&mut self, tree: &Tree, n: usize, part: Cut, cuts: &mut Vec<usize>) -> Result<(), Unresolved> {
        let node = &tree.nodes[n];
        let Some(cut) = &node.cut else {
            let side = usize::from(node.inside.ok_or(Unresolved)?);
            match &mut self.parts[side] { None => self.parts[side] = Some(part), Some(known) => known.arcs = join(&known.arcs, &part.arcs, tree.tolerance) }
            insert(&mut self.cuts[side], cuts);
            return Ok(());
        };
        match part.split(&cut.circle, tree.tolerance) {
            [Some(outer), Some(inner)] => {
                cuts.push(n);
                self.visit(tree, node.plus, outer, cuts)?;
                self.visit(tree, node.minus, inner, cuts)?;
                cuts.pop();
                Ok(())
            }
            [Some(_), None] => self.visit(tree, node.plus, part, cuts),
            [None, Some(_)] => self.visit(tree, node.minus, part, cuts),
            [None, None] => Err(Unresolved),
        }
    }
}

/// The edges of a region, for each cut of its tree.
#[derive(Clone, Debug)]
pub struct Boundary { region: Region, borders: Vec<Border> }

impl Region {
    pub fn boundary(&self) -> Result<Boundary, Unresolved> {
        let tree = &self.tree;
        let mut borders = vec![Border::default(); tree.nodes.len()];
        let mut waiting = vec![self.root];
        while let Some(n) = waiting.pop() {
            let node = &tree.nodes[n];
            let Some(cut) = &node.cut else { node.inside.ok_or(Unresolved)?; continue };
            waiting.extend([node.plus, node.minus]);
            let border = &mut borders[n];
            let beyond = Touch::of(tree, node.plus, cut)?;
            for side in 0..2 {
                let Some(part) = &beyond.parts[side] else { continue };
                let mut near = Touch::of(tree, node.minus, part)?;
                let Some(part) = near.parts[1 - side].take() else { continue };
                insert(&mut border.crossed, &near.cuts[1 - side]);
                insert(&mut border.crossed, &beyond.cuts[side]);
                *(if side == 0 { &mut border.inner } else { &mut border.outer }) = Some(part);
            }
            if border.inner.is_none() && border.outer.is_none() { continue; }
            let above: Vec<_> = std::iter::successors(node.parent, |&n| tree.nodes[n].parent).collect();
            insert(&mut border.crossed, &above);
        }
        Ok(Boundary { region: self.clone(), borders })
    }
}

/// An edge while the edges are put together: the cut on which it lies and those on which its start and end are.
struct Loose { edge: Edge, cut: usize, ends: [Option<usize>; 2], next: Option<usize>, taken: bool, seen: bool }

impl Boundary {
    /// Angle from the boundary, negative inside the region (`projectToBoundary`); infinite if there is no boundary.
    pub fn offset(&self, p: Vector3) -> f64 {
        let mut nearest = f64::INFINITY;
        let mut inside = None;
        self.approach(self.region.root, p, &mut nearest, &mut inside);
        if inside == Some(true) { -nearest } else { nearest }
    }

    fn approach(&self, n: usize, p: Vector3, nearest: &mut f64, inside: &mut Option<bool>) {
        let node = &self.region.tree.nodes[n];
        let Some(Cut { circle, .. }) = &node.cut else { *inside = inside.or(node.inside); return };
        let offset = circle.offset(p);
        let (near, far) = if offset <= 0.0 { (node.minus, node.plus) } else { (node.plus, node.minus) };
        self.approach(near, p, nearest, inside);
        if offset.abs() < *nearest {
            let foot = circle.at(normalize_angle(circle.phase(p), PI)).normalize();
            let phase = normalize_angle(circle.phase(foot), PI);
            let Border { inner, outer, .. } = &self.borders[n];
            let parts = || [outer, inner].into_iter().flatten();
            if parts().any(|c| c.arcs.iter().any(|&a| holds(a, phase, self.region.tree.tolerance))) { *nearest = offset.abs(); } else {
                for part in parts() {
                    let Some(end) = closest_end(&part.arcs, phase) else { continue };
                    let distance = p.angle(circle.at(normalize_angle(end, PI)).normalize());
                    if distance < *nearest { *nearest = distance; }
                }
            }
        }
        self.approach(far, p, nearest, inside);
    }

    /// The edges of each closed line of the boundary, one after the other (`getBoundaryLoops`).
    pub fn loops(&self) -> Result<Vec<Vec<Edge>>, Unresolved> {
        let mut edges = Vec::new();
        self.collect(self.region.root, &mut edges);
        // Hipparchus tries edges that meet at the crossing of two cuts first, then parts of one cut, then the closest ends
        let follows = |a: &Loose, b: &Loose| a.ends[1] == Some(b.cut) && b.ends[0] == Some(a.cut);
        let continues = |a: &Loose, b: &Loose| a.cut == b.cut && a.ends[1] == b.ends[0];
        for rule in [&follows as &dyn Fn(&Loose, &Loose) -> bool, &continues] {
            for i in 0..edges.len() {
                if edges[i].next.is_some() { continue; }
                let next = edges.iter().position(|b| !b.taken && rule(&edges[i], b) && edges[i].edge.end.dot(b.edge.start) > 0.0);
                if let Some(k) = next { (edges[i].next, edges[k].taken) = (next, true); }
            }
        }
        for i in 0..edges.len() {
            if edges[i].next.is_some() { continue; }
            let mut closest = (None, f64::INFINITY);
            for (k, b) in edges.iter().enumerate().filter(|e| !e.1.taken) {
                let distance = edges[i].edge.end.distance(b.edge.start);
                if distance < closest.1 { closest = (Some(k), distance); }
            }
            let Some(k) = closest.0.filter(|_| closest.1 <= self.region.tolerance()) else { return Err(Unresolved) };
            (edges[i].next, edges[k].taken) = (Some(k), true);
        }
        let after = |edges: &[Loose], i: usize| edges[i].next.ok_or(Unresolved);
        let mut loops = Vec::new();
        while let Some(first) = edges.iter().position(|e| !e.seen) {
            edges[first].seen = true;
            // edges that go on in the same direction become one
            let (mut previous, mut next) = (first, after(&edges, first)?);
            while next != first {
                edges[next].seen = true;
                let own = edges[next].edge;
                if edges[previous].edge.circle.pole.angle(own.circle.pole) <= f64::EPSILON / 2.0 {
                    edges[previous].next = edges[next].next;
                    edges[previous].edge.length += own.length;
                }
                previous = next;
                next = after(&edges, next)?;
            }
            loops.push(first);
        }
        loops.into_iter().map(|first| {
            let (mut line, mut at) = (Vec::new(), first);
            loop {
                line.push(edges[at].edge);
                at = after(&edges, at)?;
                if at == first { return Ok(line); }
                if line.len() > edges.len() { return Err(Unresolved); }
            }
        }).collect()
    }

    fn collect(&self, n: usize, edges: &mut Vec<Loose>) {
        let node = &self.region.tree.nodes[n];
        if node.cut.is_none() { return; }
        self.collect(node.minus, edges);
        let border = &self.borders[n];
        for (part, reversed) in [(&border.inner, false), (&border.outer, true)] {
            let Some(Cut { circle, arcs }) = part else { continue };
            for &[from, to] in arcs {
                let [from, to] = if from == to || to - from >= TWO_PI { [0.0, TWO_PI] } else { let low = normalize_angle(from, PI); [low, low + (to - from)] };
                let points = [from, to].map(|phase| circle.at(normalize_angle(phase, PI)).normalize());
                let cuts = points.map(|p| self.cut_at(&border.crossed, p));
                let (points, ends, circle) = if reversed { ([points[1], points[0]], [cuts[1], cuts[0]], circle.reverse()) } else { (points, cuts, *circle) };
                edges.push(Loose { edge: Edge { start: points[0], end: points[1], length: to - from, circle }, cut: n, ends, next: None, taken: false, seen: false });
            }
        }
        self.collect(node.plus, edges);
    }

    /// The cut on which a point is, the closest if there are several.
    fn cut_at(&self, cuts: &[usize], p: Vector3) -> Option<usize> {
        let mut closest = (None, f64::INFINITY);
        for &n in cuts {
            let Some(cut) = &self.region.tree.nodes[n].cut else { continue };
            let distance = cut.circle.offset(p).abs();
            if distance < closest.1 { closest = (Some(n), distance); }
        }
        closest.0.filter(|_| closest.1 <= self.region.tolerance())
    }
}
