//! The boundary of any region, of which several parts can lie on the circle of one cut: its edges one after the other, and the way
//! to it from any point.
use super::arcs::{closest_end, holds, unite};
use super::cells::nearest;
use super::outline::Outline;
use super::tree::{Cut, Side, Tree};
use super::{Arcs, Circle, Region, Unresolved};
use crate::math::fast::normalize_angle;
use crate::math::Vector3;
use std::f64::consts::PI;

/// Part of a great circle from its start, with the region on the side of the pole.
#[derive(Clone, Copy, Debug)]
pub struct Edge { pub start: Vector3, pub length: f64, circle: Circle, phase: f64 }

impl Edge {
    fn new(start: Vector3, length: f64, circle: Circle) -> Self { Self { start, length, circle, phase: circle.phase(start) } }

    /// The point at an angle from the start.
    pub fn at(&self, angle: f64) -> Vector3 { self.circle.at(angle + self.phase) }
}

/// The parts of a cut that touch cells outside or inside, and the nodes that split it on the way there.
#[derive(Default)]
struct Touching { arcs: Option<Arcs>, splitters: Vec<usize> }

/// The boundary on a cut, by whether the interior is on the plus side, and the nodes that end it.
#[derive(Clone, Debug, Default)]
struct Part { sides: [Option<Arcs>; 2], splitters: Vec<usize> }

/// The closest point on a boundary, in its direction, and the angle from it, negative inside; no point and infinite if there is no boundary.
pub(super) struct Projection { pub point: Option<Vector3>, pub offset: f64 }

fn add(to: &mut Vec<usize>, nodes: impl IntoIterator<Item = usize>) { for n in nodes { if !to.contains(&n) { to.push(n); } } }

impl Touching { fn some(&self) -> Option<&Arcs> { self.arcs.as_ref().filter(|a| !a.is_empty()) } }

impl Tree {
    /// Shares out a cut between what is outside and inside below a node.
    fn characterize(&self, n: usize, cut: Cut, path: &mut Vec<usize>, found: &mut [Touching; 2]) -> Result<(), Unresolved> {
        let node = &self.nodes[n];
        let Some(own) = &node.cut else {
            let touching = &mut found[usize::from(node.inside.ok_or(Unresolved::Tree)?)];
            touching.arcs = Some(match &touching.arcs { Some(arcs) => unite(arcs, &cut.arcs, self.tolerance), None => cut.arcs });
            add(&mut touching.splitters, path.iter().copied());
            return Ok(());
        };
        match cut.side(&own.circle, self.tolerance) {
            Side::Plus => self.characterize(node.plus, cut, path, found),
            Side::Minus => self.characterize(node.minus, cut, path, found),
            Side::Both(plus, minus) => {
                path.push(n);
                self.characterize(node.plus, plus, path, found)?;
                self.characterize(node.minus, minus, path, found)?;
                path.pop();
                Ok(())
            }
            Side::Same => Err(Unresolved::Tree),
        }
    }

    fn part(&self, n: usize, cut: &Cut) -> Result<Part, Unresolved> {
        let node = &self.nodes[n];
        let touching = |child: usize, arcs: Arcs| {
            let mut found = <[Touching; 2]>::default();
            self.characterize(child, Cut { circle: cut.circle, arcs }, &mut Vec::new(), &mut found)?;
            Ok(found)
        };
        let beyond = touching(node.plus, cut.arcs.clone())?;
        let mut part = Part::default();
        for (side, plus) in beyond.iter().enumerate() {
            let Some(arcs) = plus.some() else { continue };
            let minus = &touching(node.minus, arcs.clone())?[1 - side];
            let Some(arcs) = minus.some() else { continue };
            part.sides[side] = Some(arcs.clone());
            add(&mut part.splitters, minus.splitters.iter().chain(&plus.splitters).copied());
        }
        if part.sides.iter().any(Option::is_some) { add(&mut part.splitters, std::iter::successors(node.parent, |&p| self.nodes[p].parent)); }
        Ok(part)
    }
}

/// The edges of a region, for each cut of its tree.
#[derive(Clone, Debug)]
pub struct Boundary { region: Region, parts: Vec<Part> }

impl Region {
    pub fn boundary(&self) -> Result<Boundary, Unresolved> {
        let tree = &self.tree;
        let mut parts = vec![Part::default(); tree.nodes.len()];
        let mut waiting = vec![self.root];
        while let Some(n) = waiting.pop() {
            let node = &tree.nodes[n];
            let Some(cut) = &node.cut else { node.inside.ok_or(Unresolved::Tree)?; continue };
            waiting.extend([node.plus, node.minus]);
            parts[n] = tree.part(n, cut)?;
        }
        Ok(Boundary { region: self.clone(), parts })
    }
}

impl Boundary {
    pub fn region(&self) -> &Region { &self.region }

    /// The direction on the boundary that is closest to another one, if there is a boundary.
    pub fn closest(&self, p: Vector3) -> Option<Vector3> { Some(self.project(p).point?.normalize()) }

    /// Angle from the boundary, negative inside the region (`projectToBoundary`); infinite if there is no boundary.
    pub fn offset(&self, p: Vector3) -> f64 { self.project(p).offset }

    pub(super) fn project(&self, p: Vector3) -> Projection {
        let (mut closest, mut inside) = (Projection { point: None, offset: f64::INFINITY }, None);
        self.approach(self.region.root, p, &mut closest, &mut inside);
        if inside == Some(true) { closest.offset = -closest.offset; }
        closest
    }

    /// Meets the cuts in an order that starts in the cell of the point, whose side is that of the whole region.
    fn approach(&self, n: usize, p: Vector3, closest: &mut Projection, inside: &mut Option<bool>) {
        let node = &self.region.tree.nodes[n];
        let Some(Cut { circle, .. }) = &node.cut else { *inside = inside.or(node.inside); return };
        let offset = circle.offset(p);
        let (near, far) = if offset <= 0.0 { (node.minus, node.plus) } else { (node.plus, node.minus) };
        self.approach(near, p, closest, inside);
        if offset.abs() < closest.offset {
            let at = |phase: f64| circle.at(normalize_angle(phase, PI));
            let foot = at(circle.phase(p));
            let phase = normalize_angle(circle.phase(foot.normalize()), PI);
            let [outer, inner] = &self.parts[n].sides;
            let parts = || [inner, outer].into_iter().flatten();
            if parts().any(|a| holds(a, phase, self.region.tree.tolerance)) { *closest = Projection { point: Some(foot), offset: offset.abs() }; } else {
                for end in parts().filter_map(|a| closest_end(a, phase)).map(at) {
                    let distance = p.angle(end.normalize());
                    if distance < closest.offset { *closest = Projection { point: Some(end), offset: distance }; }
                }
            }
        }
        self.approach(far, p, closest, inside);
    }

    /// The edges of each closed line of the boundary, one after the other (`getBoundaryLoops`).
    pub fn loops(&self) -> Result<Vec<Vec<Edge>>, Unresolved> {
        let mut outline = Outline::default();
        self.collect(self.region.root, &mut outline);
        outline.connect(self.region.tolerance())?;
        let edge = |outline: &Outline, i: usize| { let e = &outline.edges[i]; Edge::new(outline.vertices[e.start].location, e.length, e.circle) };
        outline.loops()?.into_iter().map(|first| Ok(outline.ring(first)?.into_iter().map(|i| edge(&outline, i)).collect())).collect()
    }

    fn collect(&self, n: usize, outline: &mut Outline) {
        let tree = &self.region.tree;
        let node = &tree.nodes[n];
        let Some(cut) = &node.cut else { return };
        self.collect(node.minus, outline);
        let Part { sides, splitters } = &self.parts[n];
        let circles = || splitters.iter().filter_map(|&s| Some((s, &tree.nodes[s].cut.as_ref()?.circle)));
        for (side, arcs) in sides.iter().enumerate() {
            if let Some(arcs) = arcs { outline.add(&cut.circle, arcs, side == 1, n, &|v| nearest(v, circles(), tree.tolerance)); }
        }
        self.collect(node.plus, outline);
    }
}
