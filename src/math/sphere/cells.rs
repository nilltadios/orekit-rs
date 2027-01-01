//! Points well inside a region: the middle of the vertices of a cell, found by following the boundary of the cell as Hipparchus does.
use super::outline::Outline;
use super::tree::{Cut, Tree};
use super::{Circle, Place, Point, Region, Unresolved};
use crate::math::Vector3;

/// A circle that bounds a cell, by its number in the tree of the region; the cell is on the `plus` side or on the other.
struct Side { cut: Cut, plus: bool }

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

/// The boundary of a cell, with the edges in the order in which Hipparchus walks through the tree.
fn outline(sides: &[Side], tolerance: f64) -> Result<Outline, Unresolved> {
    let mut outline = Outline::default();
    let numbers = 0..sides.len();
    for i in numbers.clone().filter(|&i| sides[i].plus).chain(numbers.rev().filter(|&i| !sides[i].plus)) {
        let Side { cut, plus } = &sides[i];
        if cut.arcs.is_empty() && !plus { continue; }
        // what the circles below leave of this one, and those that cut something off
        let (mut part, mut splitters) = (cut.clone(), Vec::new());
        for (j, below) in sides.iter().enumerate().skip(i + 1) {
            let [p, m] = part.split(&below.cut.circle, tolerance);
            let cuts = p.is_some() && m.is_some();
            if p.is_none() && m.is_none() { return Err(Unresolved::Tree); }
            if cuts { splitters.push(j); }
            let Some(kept) = (if below.plus { p } else { m }) else { part.arcs.clear(); break };
            if cuts { part = kept; }
        }
        splitters.extend((0..i).rev());
        outline.add(&part.circle, &part.arcs, *plus, i, &|v| nearest(v, splitters.iter().map(|&j| (j, &sides[j].cut.circle)), tolerance));
    }
    Ok(outline)
}

/// The circle that passes a point most closely, if that is within the tolerance.
pub(super) fn nearest<'a>(v: Vector3, circles: impl Iterator<Item = (usize, &'a Circle)>, tolerance: f64) -> Option<usize> {
    let offsets = circles.map(|(j, c)| (j, c.offset(v).abs()));
    let best = offsets.fold((None, f64::INFINITY), |best, (j, d)| if d < best.1 { (Some(j), d) } else { best });
    best.0.filter(|_| best.1 <= tolerance)
}

/// The boundary of a cell in the order in which its edges follow each other, from the first edge on.
fn ring(tree: &Tree, leaf: usize) -> Result<(Outline, Vec<usize>), Unresolved> {
    let mut outline = outline(&sides(tree, leaf), tree.tolerance)?;
    if outline.edges.is_empty() { return Err(Unresolved::Tree); }
    outline.connect(tree.tolerance)?;
    outline.follow(0, &mut |_| {})?;
    let order = outline.ring(0)?;
    Ok((outline, order))
}

/// The middle of the vertices of a cell.
fn middle(tree: &Tree, leaf: usize) -> Result<Point, Unresolved> {
    let (Outline { edges, vertices }, order) = ring(tree, leaf)?;
    let sum = order.iter().fold(Vector3::ZERO, |sum, &i| sum + vertices[edges[i].start].location + vertices[edges[i].end].location);
    let mean = sum.scale(1.0 / (2 * order.len()) as f64);
    // the two corners of a cell between two half circles can cancel each other
    if mean.norm() == 0.0 { Err(Unresolved::Nowhere) } else { Ok(Point::along(mean.normalize())) }
}

/// The middle of the area of a cell, which must have a single boundary.
fn center(tree: &Tree, leaf: usize) -> Result<Vector3, Unresolved> {
    let mut outline = outline(&sides(tree, leaf), tree.tolerance)?;
    outline.connect(tree.tolerance)?;
    let [first] = outline.loops()?[..] else { return Err(Unresolved::Impossible) };
    let order = outline.ring(first)?;
    let sum = order.iter().map(|&i| &outline.edges[i]).fold(Vector3::ZERO, |sum, e| Vector3::combine([1.0, e.length], [sum, e.circle.pole]));
    if sum.norm() == 0.0 { Err(Unresolved::Nowhere) } else { Ok(sum.normalize()) }
}

impl Region {
    /// The middle of one of the cells inside, `None` for an empty region. The point of a very thin cell can turn out to be outside.
    pub(crate) fn inside_point(&self) -> Result<Option<Point>, Unresolved> {
        let mut doubtful = None;
        let mut waiting = vec![self.root];
        while let Some(n) = waiting.pop() {
            let node = &self.tree.nodes[n];
            if node.cut.is_some() { waiting.extend([node.plus, node.minus]); continue; }
            if !node.inside.ok_or(Unresolved::Tree)? { continue; }
            let point = middle(&self.tree, n)?;
            if self.place(&point)? == Place::Inside { return Ok(Some(point)); }
            doubtful = Some(point);
        }
        Ok(doubtful)
    }

    /// The middle of each of the cells inside.
    pub(super) fn centers(&self) -> Result<Vec<Vector3>, Unresolved> {
        let (mut centers, mut waiting) = (Vec::new(), vec![self.root]);
        while let Some(n) = waiting.pop() {
            let node = &self.tree.nodes[n];
            if node.cut.is_some() { waiting.extend([node.plus, node.minus]); continue; }
            if node.inside.ok_or(Unresolved::Tree)? { centers.push(center(&self.tree, n)?); }
        }
        Ok(centers)
    }
}
