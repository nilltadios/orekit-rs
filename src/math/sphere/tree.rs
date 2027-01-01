//! The tree of a region and the operations on it. `BSPTree` and `RegionFactory` move and change nodes in place, which decides how the
//! circles are cut in the end, so the same steps are taken here.
use super::{Arcs, Circle, Place, Point, Unresolved, SMALLEST_TOLERANCE};
use crate::math::fast::{normalize_angle, sin, TWO_PI};
use crate::math::Vector3;
use std::f64::consts::PI;

/// The part of a circle that lies in the cell it cuts.
#[derive(Clone, Debug)]
pub(super) struct Cut { pub circle: Circle, pub arcs: Arcs }

/// A cell: cut in two, or a leaf that is inside or outside.
#[derive(Clone, Debug, Default)]
pub(super) struct Node { pub cut: Option<Cut>, pub plus: usize, pub minus: usize, pub parent: Option<usize>, pub inside: Option<bool> }

/// Nodes refer to each other by number.
#[derive(Clone, Debug)]
pub(super) struct Tree { pub nodes: Vec<Node>, pub tolerance: f64 }

/// A part of the sphere, whose boundary has a thickness.
#[derive(Clone, Debug)]
pub struct Region { pub(super) tree: Tree, pub(super) root: usize }

/// On which sides of a circle something is.
pub(super) enum Side { Plus, Minus, Both(Cut, Cut), Same }

/// What is left to do for [`Tree::split`]: to split a cell, or to put its parts together once those below are split. Those of a cell cut on both sides belong to its circle.
enum Step { Split(usize, Cut), Both { sub: Cut, circle: Circle, parts: [Option<Cut>; 2] }, Side { cut: Cut, circle: Circle, below: bool, other: usize } }

#[derive(Clone, Copy, PartialEq)]
enum Operation { Union, Intersection, Difference }

/// What becomes of cells whose cut vanishes: a given side if in doubt, or what the two regions say.
struct Merging<'a> { operation: Operation, regions: [&'a Region; 2] }

impl Cut {
    pub fn whole(circle: Circle) -> Self { Self { circle, arcs: vec![[0.0, TWO_PI]] } }
    fn none(circle: Circle) -> Self { Self { circle, arcs: Vec::new() } }

    pub fn split(&self, by: &Circle, tolerance: f64) -> [Option<Self>; 2] {
        let parts = self.circle.split(&self.arcs, by, tolerance).unwrap_or_default();
        parts.map(|arcs| Some(Self { circle: self.circle, arcs: arcs? }))
    }
    pub fn side(&self, by: &Circle, tolerance: f64) -> Side {
        match self.split(by, tolerance) { [Some(p), Some(m)] => Side::Both(p, m), [Some(_), None] => Side::Plus, [None, Some(_)] => Side::Minus, _ => Side::Same }
    }
    /// The middle of the longest arc.
    fn middle(&self) -> Option<Point> {
        let mut longest = None;
        let mut length = 0.0;
        for [from, to] in &self.arcs { if to - from > length { (longest, length) = (Some(0.5 * (from + to)), to - from); } }
        longest.map(|phase| Point::along(self.circle.at(normalize_angle(phase, PI))))
    }
}

/// Between two points, at a share of the way.
fn between(a: Point, b: Point, ratio: f64) -> Point {
    let alpha = a.vector.angle(b.vector);
    if alpha == 0.0 { return a; }
    Point::along(Vector3::combine([sin((1.0 - ratio) * alpha), sin(ratio * alpha)], [a.vector, b.vector]))
}

impl Tree {
    pub fn add(&mut self, node: Node) -> usize { self.nodes.push(node); self.nodes.len() - 1 }
    pub fn leaf(&mut self, inside: Option<bool>) -> usize { self.add(Node { inside, ..Node::default() }) }

    pub fn join(&mut self, cut: Cut, plus: usize, minus: usize) -> usize {
        let n = self.add(Node { cut: Some(cut), plus, minus, ..Node::default() });
        (self.nodes[plus].parent, self.nodes[minus].parent) = (Some(n), Some(n));
        n
    }

    /// A copy of what is below a node of this tree or of another one, with what is inside and outside exchanged or not.
    fn copy(&mut self, from: Option<&Self>, n: usize, exchanged: bool) -> usize {
        let Node { cut, plus, minus, inside, .. } = from.unwrap_or(self).nodes[n].clone();
        let Some(cut) = cut else { return self.leaf(inside.map(|i| i != exchanged)) };
        let (plus, minus) = (self.copy(from, plus, exchanged), self.copy(from, minus, exchanged));
        self.join(cut, plus, minus)
    }

    /// The part of something that lies in the cell of a node; cuts of the parent `ignored` do not count.
    pub fn fit(&self, n: usize, mut cut: Cut, ignored: Option<usize>) -> Option<Cut> {
        let mut n = n;
        while let Some(parent) = self.nodes[n].parent {
            if ignored != Some(parent) {
                let above = &self.nodes[parent];
                let [plus, minus] = cut.split(&above.cut.as_ref()?.circle, self.tolerance);
                cut = if n == above.plus { plus } else { minus }?;
            }
            n = parent;
        }
        Some(cut)
    }

    /// Cuts a cell by a circle, or makes it a leaf if the circle does not meet it.
    pub fn insert(&mut self, n: usize, circle: Circle) -> bool {
        let cut = self.fit(n, Cut::whole(circle), None);
        let done = cut.is_some();
        if done {
            let (plus, minus) = (self.leaf(None), self.leaf(None));
            (self.nodes[plus].parent, self.nodes[minus].parent) = (Some(n), Some(n));
            (self.nodes[n].plus, self.nodes[n].minus) = (plus, minus);
        }
        self.nodes[n].cut = cut;
        done
    }

    /// Makes a cell a leaf if both sides of its cut are the same.
    fn condense(&mut self, n: usize) {
        let node = &self.nodes[n];
        if node.cut.is_none() { return; }
        let (plus, minus) = (&self.nodes[node.plus], &self.nodes[node.minus]);
        if plus.cut.is_none() && minus.cut.is_none() && plus.inside == minus.inside {
            let inside = plus.inside;
            (self.nodes[n].cut, self.nodes[n].inside) = (None, inside);
        }
    }

    /// The part of a circle in its cell, anew; false if there is no cut. Not inlined, so that [`Self::fix_cuts`] needs little of the stack.
    #[inline(never)]
    fn fix_cut(&mut self, n: usize) -> bool {
        let Some(Cut { circle, .. }) = self.nodes[n].cut else { return false };
        self.nodes[n].cut = Some(self.fit(n, Cut::whole(circle), None).unwrap_or(Cut::none(circle)));
        true
    }

    pub fn fix_cuts(&mut self, n: usize) {
        if !self.fix_cut(n) { return; }
        let (plus, minus) = (self.nodes[n].plus, self.nodes[n].minus);
        self.fix_cuts(plus);
        self.fix_cuts(minus);
    }

    /// A copy of what is below a node with `sub` as its first cut. Trees can be hundreds of cells deep, too many for calls within calls on a small stack.
    fn split(&mut self, n: usize, sub: Cut) -> usize {
        let mut steps = vec![Step::Split(n, sub)];
        // the roots of the finished copies that are not yet part of others
        let mut done = Vec::new();
        while let Some(step) = steps.pop() {
            let root = match step {
                Step::Split(n, sub) => match self.split_cell(n, sub, &mut steps) { Some(root) => root, None => continue },
                Step::Both { sub, circle, parts: [cut_plus, cut_minus] } => {
                    let (m, p) = (done.pop().unwrap_or(0), done.pop().unwrap_or(0));
                    let split = self.join(sub, p, m);
                    let (inner, outer) = (self.nodes[p].minus, self.nodes[m].plus);
                    (self.nodes[p].minus, self.nodes[outer].parent) = (outer, Some(p));
                    (self.nodes[m].plus, self.nodes[inner].parent) = (inner, Some(m));
                    self.nodes[p].cut = Some(cut_plus.unwrap_or(Cut::none(circle)));
                    self.nodes[m].cut = Some(cut_minus.unwrap_or(Cut::none(circle)));
                    self.condense(p);
                    self.condense(m);
                    split
                }
                Step::Side { cut, circle, below, other } => {
                    let split = done.pop().unwrap_or(0);
                    let to_plus = matches!(cut.side(&circle, self.tolerance), Side::Plus);
                    let child = if to_plus { self.nodes[split].plus } else { self.nodes[split].minus };
                    let other = self.copy(None, other, false);
                    let (p, m) = if below { (child, other) } else { (other, child) };
                    let joined = self.join(cut, p, m);
                    self.condense(joined);
                    self.nodes[joined].parent = Some(split);
                    *(if to_plus { &mut self.nodes[split].plus } else { &mut self.nodes[split].minus }) = joined;
                    split
                }
            };
            done.push(root);
        }
        done.pop().unwrap_or(0)
    }

    /// The copy of a cell if it needs no others; else what is left to do comes on top of the steps.
    fn split_cell(&mut self, n: usize, sub: Cut, steps: &mut Vec<Step>) -> Option<usize> {
        let Node { cut, plus, minus, inside, .. } = self.nodes[n].clone();
        let Some(cut) = cut else {
            let (plus, minus) = (self.leaf(inside), self.leaf(inside));
            return Some(self.join(sub, plus, minus));
        };
        match sub.side(&cut.circle, self.tolerance) {
            Side::Both(sub_plus, sub_minus) => {
                let parts = cut.split(&sub.circle, self.tolerance);
                steps.extend([Step::Both { sub, circle: cut.circle, parts }, Step::Split(minus, sub_minus), Step::Split(plus, sub_plus)]);
                None
            }
            Side::Same => {
                let (plus, minus) = if cut.circle.pole.dot(sub.circle.pole) >= 0.0 { (plus, minus) } else { (minus, plus) };
                let (plus, minus) = (self.copy(None, plus, false), self.copy(None, minus, false));
                Some(self.join(sub, plus, minus))
            }
            // the new cut is on one side of the old one, which becomes a child
            side => {
                let below = matches!(side, Side::Plus);
                let (inner, other) = if below { (plus, minus) } else { (minus, plus) };
                steps.extend([Step::Side { cut, circle: sub.circle, below, other }, Step::Split(inner, sub)]);
                None
            }
        }
    }

    fn attach(&mut self, n: usize, parent: Option<(usize, bool)>) {
        self.nodes[n].parent = parent.map(|p| p.0);
        if let Some((parent, plus)) = parent { *(if plus { &mut self.nodes[parent].plus } else { &mut self.nodes[parent].minus }) = n; }
    }

    fn merge(&mut self, n: usize, other: usize, parent: Option<(usize, bool)>, by: &Merging) -> Result<usize, Unresolved> {
        let Some(cut) = self.nodes[n].cut.clone() else { return self.merge_leaf(n, other, parent, true, by) };
        if self.nodes[other].cut.is_none() { return self.merge_leaf(other, n, parent, false, by); }
        let merged = self.split(other, cut);
        if parent.is_some() { self.attach(merged, parent); }
        self.merge(self.nodes[n].plus, self.nodes[merged].plus, Some((merged, true)), by)?;
        self.merge(self.nodes[n].minus, self.nodes[merged].minus, Some((merged, false)), by)?;
        self.condense(merged);
        if let Some(Cut { circle, .. }) = self.nodes[merged].cut { self.nodes[merged].cut = self.fit(merged, Cut::whole(circle), None); }
        Ok(merged)
    }

    /// Merges a leaf with a tree; `first` tells whether the leaf is from the first region.
    fn merge_leaf(&mut self, leaf: usize, tree: usize, parent: Option<(usize, bool)>, first: bool, by: &Merging) -> Result<usize, Unresolved> {
        let inside = self.nodes[leaf].inside.ok_or(Unresolved)?;
        let (chosen, doubt) = match by.operation {
            Operation::Union => (if inside { leaf } else { tree }, Some(inside)),
            Operation::Intersection => (if inside { tree } else { leaf }, None),
            Operation::Difference if inside => (self.copy(None, if first { tree } else { leaf }, true), None),
            Operation::Difference => (if first { leaf } else { tree }, None),
        };
        self.insert_tree(chosen, parent, &|tree: &Self, n| match doubt {
            Some(inside) => {
                let [plus, minus] = [tree.nodes[n].plus, tree.nodes[n].minus].map(|k| tree.nodes[k].inside);
                Ok(if plus.ok_or(Unresolved)? == minus.unwrap_or(!plus.ok_or(Unresolved)?) { plus == Some(true) } else { inside })
            }
            None => by.at(tree.representative(n)?),
        })?;
        Ok(chosen)
    }

    /// Puts a tree below a node and cuts off what is not in the cell there.
    fn insert_tree(&mut self, n: usize, parent: Option<(usize, bool)>, vanished: &dyn Fn(&Self, usize) -> Result<bool, Unresolved>) -> Result<(), Unresolved> {
        self.attach(n, parent);
        if self.nodes[n].cut.is_none() { return Ok(()); }
        let mut child = n;
        while let Some(above) = self.nodes[child].parent {
            let circle = self.nodes[above].cut.as_ref().ok_or(Unresolved)?.circle;
            let plus = child == self.nodes[above].plus;
            self.chop(n, &circle, plus, vanished, true)?;
            if self.nodes[n].cut.is_none() { break; }
            child = above;
        }
        self.condense(n);
        Ok(())
    }

    /// Keeps one side of a circle; the first cut is mended before those below it, the others after.
    fn chop(&mut self, n: usize, circle: &Circle, plus: bool, vanished: &dyn Fn(&Self, usize) -> Result<bool, Unresolved>, first: bool) -> Result<(), Unresolved> {
        if !self.halve(n, circle, plus) { return Ok(()); }
        if first && !self.mend(n, vanished)? { return Ok(()); }
        self.chop(self.nodes[n].plus, circle, plus, vanished, false)?;
        self.chop(self.nodes[n].minus, circle, plus, vanished, false)?;
        self.mend(n, vanished)?;
        Ok(())
    }

    /// Keeps one side of the cut of a cell; false if it has none. Not inlined, so that [`Self::chop`] needs little of the stack.
    #[inline(never)]
    fn halve(&mut self, n: usize, circle: &Circle, plus: bool) -> bool {
        let Some(cut) = self.nodes[n].cut.take() else { return false };
        let [p, m] = cut.split(circle, self.tolerance);
        self.nodes[n].cut = if plus { p } else { m };
        true
    }

    /// Makes a cell whose cut has vanished a leaf; false if it was one.
    fn mend(&mut self, n: usize, vanished: &dyn Fn(&Self, usize) -> Result<bool, Unresolved>) -> Result<bool, Unresolved> {
        if self.nodes[n].cut.is_some() { return Ok(true); }
        self.nodes[n].inside = Some(vanished(self, n)?);
        Ok(false)
    }

    /// A point of a cell that has almost no room (`BSPTree.getInteriorPoint`).
    fn representative(&self, n: usize) -> Result<Point, Unresolved> {
        let above = |n: usize| self.nodes[n].parent;
        let circle = |n: usize| self.nodes[n].cut.as_ref().map(|c| c.circle).ok_or(Unresolved);
        let mut center: Option<Point> = None;
        let (mut count, mut parent) = (0, above(n));
        while let Some(p) = parent {
            if let Some(point) = self.fit(n, Cut::whole(circle(p)?), Some(p)).and_then(|c| c.middle()) {
                center = Some(match center { None => point, Some(c) => between(point, c, count as f64 / (count + 1) as f64) });
                count += 1;
            }
            parent = above(p);
        }
        match center { Some(c) => Ok(c), None => Ok(Point::along(circle(above(n).ok_or(Unresolved)?)?.pole.orthogonal())) }
    }

    pub fn place(&self, n: usize, point: Vector3) -> Result<Place, Unresolved> {
        let node = &self.nodes[n];
        let Some(cut) = &node.cut else { return Ok(if node.inside.ok_or(Unresolved)? { Place::Inside } else { Place::Outside }) };
        let offset = cut.circle.offset(point);
        if offset.abs() < self.tolerance {
            let (minus, plus) = (self.place(node.minus, point)?, self.place(node.plus, point)?);
            return Ok(if minus == plus { minus } else { Place::Boundary });
        }
        self.place(if offset <= 0.0 { node.minus } else { node.plus }, point)
    }

    fn write(&self, n: usize, to: &mut Vec<f64>) {
        let Node { cut, plus, minus, inside, .. } = &self.nodes[n];
        let Some(Cut { circle, arcs }) = cut else { return to.extend([0.0, inside.map_or(-1.0, |i| f64::from(u8::from(i)))]) };
        to.push(1.0);
        to.extend(circle.axes().into_iter().flat_map(|v| [v.x, v.y, v.z]));
        to.push(arcs.len() as f64);
        to.extend(arcs.as_flattened());
        self.write(*plus, to);
        self.write(*minus, to);
    }

    fn read(&mut self, from: &mut impl Iterator<Item = f64>) -> Option<usize> {
        if from.next()? == 0.0 { let inside = from.next()?; return Some(self.leaf((inside >= 0.0).then_some(inside > 0.0))); }
        let mut vector = || Some(Vector3::new(from.next()?, from.next()?, from.next()?));
        let circle = Circle::with_axes([vector()?, vector()?, vector()?]);
        let arcs = (0..from.next()? as usize).map(|_| Some([from.next()?, from.next()?])).collect::<Option<_>>()?;
        let (plus, minus) = (self.read(from)?, self.read(from)?);
        Some(self.join(Cut { circle, arcs }, plus, minus))
    }

    pub fn all(&self, n: usize, inside: bool) -> Result<bool, Unresolved> {
        let node = &self.nodes[n];
        if node.cut.is_none() { return Ok(node.inside.ok_or(Unresolved)? == inside); }
        Ok(self.all(node.minus, inside)? && self.all(node.plus, inside)?)
    }

    /// Whether some part of an arc is inside.
    fn meets(&self, n: usize, arc: &Cut) -> Result<bool, Unresolved> {
        let node = &self.nodes[n];
        let Some(cut) = &node.cut else { return if arc.arcs.is_empty() { Ok(false) } else { node.inside.ok_or(Unresolved) } };
        match arc.side(&cut.circle, self.tolerance) {
            Side::Plus => self.meets(node.plus, arc),
            Side::Minus => self.meets(node.minus, arc),
            Side::Both(plus, minus) => Ok(self.meets(node.plus, &plus)? || self.meets(node.minus, &minus)?),
            Side::Same => Err(Unresolved),
        }
    }
}

impl Merging<'_> {
    /// Whether a point is inside the result.
    fn at(&self, point: Point) -> Result<bool, Unresolved> {
        let [first, second] = [self.regions[0].place(&point)?, self.regions[1].place(&point)?];
        Ok(if self.operation == Operation::Intersection { first != Place::Outside && second != Place::Outside }
            else { first == Place::Inside && second == Place::Outside })
    }
}

impl Region {
    /// The whole sphere or nothing.
    pub fn everything(inside: bool, tolerance: f64) -> Result<Self, Unresolved> {
        if tolerance < SMALLEST_TOLERANCE { return Err(Unresolved); }
        let mut tree = Tree { nodes: Vec::new(), tolerance };
        let root = tree.leaf(Some(inside));
        Ok(Self { tree, root })
    }

    /// From the numbers that [`Self::numbers`] gives; `None` if they make no sense.
    pub fn from_numbers(numbers: &[f64], tolerance: f64) -> Option<Self> {
        let mut tree = Tree { nodes: Vec::new(), tolerance };
        let mut rest = numbers.iter().copied();
        let root = tree.read(&mut rest)?;
        rest.next().is_none().then_some(Self { tree, root })
    }

    /// Each cell before those it is cut into, first that outside the circle, then that inside. A cell that is cut is a 1, pole and axes
    /// of the circle, the number of arcs and their limits; the others are a 0 and 1 for inside, 0 for outside or -1 for neither.
    pub fn numbers(&self) -> Vec<f64> {
        let mut numbers = Vec::new();
        self.tree.write(self.root, &mut numbers);
        numbers
    }

    /// The hemisphere around a pole.
    pub fn hemisphere(pole: Vector3, tolerance: f64) -> Result<Self, Unresolved> {
        let Self { mut tree, root: outside } = Self::everything(false, tolerance)?;
        let inside = tree.leaf(Some(true));
        let root = tree.join(Cut::whole(Circle::around(pole)?), outside, inside);
        Ok(Self { tree, root })
    }

    /// How far from the boundary points still count as on it (rad).
    pub fn tolerance(&self) -> f64 { self.tree.tolerance }
    pub fn place(&self, point: &Point) -> Result<Place, Unresolved> { self.tree.place(self.root, point.vector) }
    pub fn is_empty(&self) -> Result<bool, Unresolved> { self.tree.all(self.root, false) }
    pub fn is_full(&self) -> Result<bool, Unresolved> { self.tree.all(self.root, true) }

    pub fn union(&self, other: &Self) -> Result<Self, Unresolved> { self.merged(other, Operation::Union) }
    pub fn intersection(&self, other: &Self) -> Result<Self, Unresolved> { self.merged(other, Operation::Intersection) }
    /// What is not in the other region.
    pub fn difference(&self, other: &Self) -> Result<Self, Unresolved> { self.merged(other, Operation::Difference) }
    pub fn complement(&self) -> Self { self.copied(true) }

    /// Only the nodes in use, in a new tree.
    fn copied(&self, exchanged: bool) -> Self {
        let mut tree = Tree { nodes: Vec::new(), tolerance: self.tree.tolerance };
        let root = tree.copy(Some(&self.tree), self.root, exchanged);
        Self { tree, root }
    }

    fn merged(&self, other: &Self, operation: Operation) -> Result<Self, Unresolved> {
        let Self { mut tree, root } = self.copied(false);
        let second = tree.copy(Some(&other.tree), other.root, false);
        let root = tree.merge(root, second, None, &Merging { operation, regions: [self, other] })?;
        tree.fix_cuts(root);
        Ok(Self { tree, root }.copied(false))
    }

    /// Whether the shorter arc between two points has a part inside. Fails if it runs along the boundary of a cell.
    pub(crate) fn meets_arc(&self, from: &Point, to: &Point) -> Result<bool, Unresolved> {
        let circle = Circle::through(from.vector, to.vector)?;
        let [a, b] = [from, to].map(|p| normalize_angle(circle.phase(p.vector), PI));
        let b = normalize_angle(b, a + PI);
        let arcs = if a == b || b - a >= TWO_PI { vec![[0.0, TWO_PI]] } else {
            let low = normalize_angle(a, PI);
            let high = low + (b - a);
            vec![[low, if high <= TWO_PI { normalize_angle(high, PI) } else { normalize_angle(high - TWO_PI, PI) + TWO_PI }]]
        };
        self.tree.meets(self.root, &Cut { circle, arcs })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_between_and_the_smallest_tolerance() {
        let (a, b) = (Point::along(Vector3::PLUS_I), Point::along(Vector3::PLUS_J));
        let c = between(a, b, 0.25).vector;
        assert!((c.angle(a.vector) - std::f64::consts::FRAC_PI_8).abs() < 1e-15 && (c.angle(b.vector) - 3.0 * std::f64::consts::FRAC_PI_8).abs() < 1e-15);
        // not a right angle, whose parts have the same sines from either end
        let d = between(a, Point::along(c), 0.25).vector;
        assert!((d.angle(a.vector) - std::f64::consts::FRAC_PI_8 / 4.0).abs() < 1e-15);
        assert!(Region::everything(true, SMALLEST_TOLERANCE).is_ok() && Region::everything(true, SMALLEST_TOLERANCE.next_down()).is_err());
    }

    /// An arc goes from its first point to its second one, never the other way round.
    #[test]
    fn an_arc_meets_only_what_it_passes() {
        let at = |angle: f64| Point::along(Vector3::new(angle.cos(), angle.sin(), 0.0));
        let half = Region::hemisphere(Vector3::PLUS_I, 1e-10).unwrap();
        let met = |from: f64, to: f64| half.meets_arc(&at(from), &at(to)).unwrap();
        for turn in 0..8 {
            let t = f64::from(turn) * 0.7;
            assert_eq!(met(t, t + 0.3), (0..=100).any(|i| (t + 0.003 * f64::from(i)).cos() > 0.0), "{t}");
            assert_eq!(met(t + 0.3, t), (0..=100).any(|i| (t + 0.003 * f64::from(i)).cos() > 0.0), "{t} back");
        }
    }

    /// A point exactly as far away from a cut as the tolerance is not on it.
    #[test]
    fn the_tolerance_is_a_limit() {
        let mut half = Region::hemisphere(Vector3::PLUS_I, 1e-10).unwrap();
        let (root, point) = (half.root, Vector3::new(0.6, 0.8, 0.0));
        let inside = half.tree.place(root, point).unwrap();
        half.tree.tolerance = half.tree.nodes[root].cut.as_ref().unwrap().circle.offset(point).abs();
        assert!(half.tree.tolerance > 0.5 && half.tree.place(root, point).unwrap() == inside);
        half.tree.tolerance = half.tree.tolerance.next_up();
        assert!(half.tree.place(root, point).unwrap() == Place::Boundary);
    }
}
