//! Regions from their vertices, counterclockwise around the interior.
use super::tree::{Node, Tree};
use super::{Circle, Point, Region, Unresolved, SMALLEST_TOLERANCE};
use crate::math::fast::{normalize_angle, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::PI;

/// A part of the boundary between two directions.
#[derive(Clone, Copy)]
struct Edge { start: Vector3, end: Vector3, length: f64, circle: Circle }

impl Edge {
    fn between(start: Vector3, end: Vector3) -> Result<Self, Unresolved> { Ok(Self { start, end, length: start.angle(end), circle: Circle::through(start, end)? }) }

    /// Shares out the parts that are outside and inside a circle.
    fn split(self, by: &Circle, tolerance: f64, outside: &mut Vec<Self>, inside: &mut Vec<Self>) {
        let Self { circle, length, .. } = self;
        let first = circle.phase(self.start);
        let [low, width] = circle.half_inside(by);
        let entry = normalize_angle(low, first + PI) - first;
        let exit = entry + width;
        let wrapped = exit - TWO_PI;
        if wrapped >= length - tolerance { return inside.push(self); }
        if wrapped < 0.0 && entry >= length - tolerance { return outside.push(self); }
        let (mut start, mut done, mut within) = (self.start, 0.0, wrapped >= 0.0);
        for limit in [wrapped, entry, exit, f64::INFINITY].into_iter().skip(usize::from(!within)) {
            let last = limit >= length - tolerance;
            let (end, to) = if last { (self.end, length) } else { (Point::along(circle.at(first + limit)).vector, limit) };
            if to - done > tolerance {
                (if within { &mut *inside } else { &mut *outside }).push(Self { start, end, length: to - done, circle });
                start = end;
            }
            if last { return; }
            (done, within) = (to, !within);
        }
    }
}

/// Whether some vertices are on the arc from `a` to `b`, which must be shorter than a half circle.
fn straight(a: Point, b: Point, mut between: impl Iterator<Item = Point>, tolerance: f64) -> Result<bool, Unresolved> {
    let circle = Circle::through(a.vector, b.vector)?;
    let from = circle.phase(a.vector);
    let mut to = circle.phase(b.vector);
    if to < from { to += TWO_PI; }
    let (low, high) = if from == to || to - from >= TWO_PI { (0.0, TWO_PI) } else { let low = normalize_angle(from, PI); (low, low + (to - from)) };
    if high - low >= PI { return Ok(false); }
    let middle = 0.5 * (low + high);
    Ok(between.all(|p| {
        let phase = normalize_angle(normalize_angle(circle.phase(p.vector), PI), middle);
        circle.offset(p.vector).abs() <= tolerance && if phase < middle { low - phase } else { phase - high } <= 0.0
    }))
}

/// The last of the numbers from `a` to `b`, `b` excluded, that satisfies a condition which then fails; `a - 1` if there is none.
fn last_before(mut holds: impl FnMut(usize) -> Result<bool, Unresolved>, a: usize, b: usize) -> Result<isize, Unresolved> {
    if a > b { return Err(Unresolved::Reversed(a, b)); }
    if a == b { return Ok(a as isize); }
    if !holds(a)? { return Ok(a as isize - 1); }
    let (mut low, mut end, mut step) = (a, b, 2);
    while a + step < b {
        if holds(a + step)? { low = a + step; } else { end = a + step; break; }
        step *= 2;
    }
    let mut high = end as isize - 1;
    while low as isize <= high {
        let middle = (low + high as usize) / 2;
        if holds(middle)? { low = middle + 1; } else { high = middle as isize - 1; }
    }
    Ok(low as isize - 1)
}

/// Leaves out vertices on straight parts of the boundary.
fn reduced(vertices: &[Point], tolerance: f64) -> Result<Vec<Point>, Unresolved> {
    let n = vertices.len();
    if n <= 3 { return Ok(vertices.to_vec()); }
    let back = last_before(|j| { let i = n - 2 - j; straight(vertices[0], vertices[i], vertices[i + 1..].iter().copied(), tolerance) }, 0, n - 2)?;
    let first = (n as isize - 2 - back) as usize;
    if first <= 1 { return Ok(vertices[..3].to_vec()); }
    let (mut points, mut last, mut j) = (Vec::new(), first, 1);
    loop {
        let on_circle = |i: usize| {
            let end = if last < i { i } else { i + n };
            straight(vertices[last], *vertices.get(i).ok_or(Unresolved::Tree)?, (last + 1..end).map(|k| vertices[k % n]), tolerance)
        };
        let found = last_before(on_circle, j, first + 1)?;
        if found >= first as isize { break; }
        last = usize::try_from(found).map_err(|_| Unresolved::Tree)?;
        points.push(vertices[last]);
        j = last + 2;
    }
    points.push(vertices[first]);
    Ok(points)
}

fn insert(tree: &mut Tree, n: usize, mut edges: Vec<Edge>) {
    let Some(first) = edges.iter().position(|e| tree.insert(n, e.circle)) else {
        tree.nodes[n].inside = Some(tree.nodes[n].parent.is_none_or(|p| n == tree.nodes[p].minus));
        return;
    };
    let by = edges.remove(first).circle;
    let (mut outside, mut inside) = (Vec::new(), Vec::new());
    for e in edges { e.split(&by, tree.tolerance, &mut outside, &mut inside); }
    let Node { plus, minus, .. } = tree.nodes[n];
    insert(tree, plus, outside);
    insert(tree, minus, inside);
}

impl Region {
    /// The polygon with these vertices, whose boundary has a thickness of `tolerance` (rad); the interior is on the left of the edges.
    pub fn polygon(vertices: &[Point], tolerance: f64) -> Result<Self, Unresolved> {
        if vertices.is_empty() || tolerance < SMALLEST_TOLERANCE { return Self::everything(true, tolerance); }
        let vertices = reduced(vertices, tolerance)?;
        let n = vertices.len();
        let edges = (0..n).map(|i| Edge::between(vertices[(i + n - 1) % n].vector, vertices[i].vector)).collect::<Result<_, _>>()?;
        let mut tree = Tree { nodes: Vec::new(), tolerance };
        let root = tree.leaf(None);
        insert(&mut tree, root, edges);
        Ok(Self { tree, root })
    }
}
