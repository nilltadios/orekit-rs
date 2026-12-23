//! The boundary of any region, of which several parts can lie on the circle of one cut.
use super::arcs::{closest_end, holds, unite};
use super::cells::nearest;
use super::outline::Outline;
use super::tree::{Cut, Side, Tree};
use super::{Arcs, Point, Region, Unresolved};
use crate::math::fast::normalize_angle;
use crate::math::Vector3;
use std::f64::consts::PI;

/// The parts of a cut that touch cells outside or inside, and the nodes that split it on the way there.
#[derive(Default)]
struct Touching { arcs: Option<Arcs>, splitters: Vec<usize> }

/// The boundary on a cut, by whether the interior is on the plus side, and the nodes that end it.
struct Part { sides: [Option<Arcs>; 2], splitters: Vec<usize> }

/// The closest point on a boundary, and the angle from it, negative inside.
pub(super) struct Projection { pub point: Option<Point>, pub offset: f64 }

fn add(to: &mut Vec<usize>, nodes: impl IntoIterator<Item = usize>) { for n in nodes { if !to.contains(&n) { to.push(n); } } }

impl Touching { fn some(&self) -> Option<&Arcs> { self.arcs.as_ref().filter(|a| !a.is_empty()) } }

impl Tree {
    /// Shares out a cut between what is outside and inside below a node.
    fn characterize(&self, n: usize, cut: Cut, path: &mut Vec<usize>, found: &mut [Touching; 2]) -> Result<(), Unresolved> {
        let node = &self.nodes[n];
        let Some(own) = &node.cut else {
            let touching = &mut found[usize::from(node.inside.ok_or(Unresolved)?)];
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
            Side::Same => Err(Unresolved),
        }
    }

    fn part(&self, n: usize) -> Result<Option<Part>, Unresolved> {
        let node = &self.nodes[n];
        let Some(cut) = &node.cut else { return Ok(None) };
        let touching = |child: usize, arcs: Arcs| {
            let mut found = <[Touching; 2]>::default();
            self.characterize(child, Cut { circle: cut.circle, arcs }, &mut Vec::new(), &mut found)?;
            Ok(found)
        };
        let beyond = touching(node.plus, cut.arcs.clone())?;
        let mut part = Part { sides: [None, None], splitters: Vec::new() };
        for (side, plus) in beyond.iter().enumerate() {
            let Some(arcs) = plus.some() else { continue };
            let minus = &touching(node.minus, arcs.clone())?[1 - side];
            let Some(arcs) = minus.some() else { continue };
            part.sides[side] = Some(arcs.clone());
            add(&mut part.splitters, minus.splitters.iter().chain(&plus.splitters).copied());
        }
        if part.sides.iter().any(Option::is_some) { add(&mut part.splitters, std::iter::successors(node.parent, |&p| self.nodes[p].parent)); }
        Ok(Some(part))
    }
}

impl Region {
    /// The nodes in an order that depends on the side of each cut that comes first.
    fn walk(&self, minus_first: &dyn Fn(&Cut) -> bool, visit: &mut dyn FnMut(usize)) {
        fn step(tree: &Tree, n: usize, minus_first: &dyn Fn(&Cut) -> bool, visit: &mut dyn FnMut(usize)) {
            let node = &tree.nodes[n];
            let Some(cut) = &node.cut else { return visit(n) };
            let [first, last] = if minus_first(cut) { [node.minus, node.plus] } else { [node.plus, node.minus] };
            step(tree, first, minus_first, visit);
            visit(n);
            step(tree, last, minus_first, visit);
        }
        step(&self.tree, self.root, minus_first, visit);
    }

    /// The corners along every closed line of the boundary.
    pub(super) fn corners(&self) -> Result<Vec<Vector3>, Unresolved> {
        let (tree, mut outline) = (&self.tree, Outline::default());
        let mut nodes = Vec::new();
        self.walk(&|_| true, &mut |n| nodes.push(n));
        for n in nodes {
            let (Some(Part { sides, splitters }), Some(cut)) = (tree.part(n)?, &tree.nodes[n].cut) else { continue };
            let circles = || splitters.iter().filter_map(|&s| Some((s, &tree.nodes[s].cut.as_ref()?.circle)));
            for (side, arcs) in sides.iter().enumerate() {
                if let Some(arcs) = arcs { outline.add(&cut.circle, arcs, side == 1, n, &|v| nearest(v, circles(), tree.tolerance)); }
            }
        }
        outline.connect(tree.tolerance)?;
        let mut corners = Vec::new();
        for first in outline.loops()? { corners.extend(outline.ring(first)?.into_iter().map(|i| outline.vertices[outline.edges[i].start].location)); }
        Ok(corners)
    }

    /// The closest points of the boundary to some points (`projectToBoundary`).
    pub(super) fn projections(&self, points: &[Point]) -> Result<Vec<Projection>, Unresolved> {
        let tree = &self.tree;
        let parts = (0..tree.nodes.len()).map(|n| tree.part(n)).collect::<Result<Vec<_>, _>>()?;
        points.iter().map(|p| {
            let (mut leaf, mut closest) = (None, Projection { point: None, offset: f64::INFINITY });
            self.walk(&|cut| cut.circle.offset(p.vector) <= 0.0, &mut |n| {
                let (Some(Part { sides, .. }), Some(cut)) = (&parts[n], &tree.nodes[n].cut) else { leaf.get_or_insert(n); return };
                let circle = &cut.circle;
                let offset = circle.offset(p.vector).abs();
                if !(offset < closest.offset) { return; }
                let phase = |v: Vector3| normalize_angle(circle.phase(v), PI);
                let at = |phase: f64| Point::along(circle.at(normalize_angle(phase, PI)));
                let regular = at(phase(p.vector));
                let phase = phase(regular.vector);
                let arcs = || [&sides[1], &sides[0]].into_iter().flatten();
                if arcs().any(|a| holds(a, phase, tree.tolerance)) { closest = Projection { point: Some(regular), offset }; return; }
                for end in arcs().filter_map(|a| closest_end(a, phase)).map(at) {
                    let distance = p.vector.angle(end.vector);
                    if distance < closest.offset { closest = Projection { point: Some(end), offset: distance }; }
                }
            });
            let inside = leaf.and_then(|n: usize| tree.nodes[n].inside).ok_or(Unresolved)?;
            Ok(Projection { offset: closest.offset.copysign(if inside { -1.0 } else { 1.0 }), ..closest })
        }).collect()
    }
}
