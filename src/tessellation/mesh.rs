//! A mesh on the ground whose nodes are numbered along and across the track. Every node is placed from a neighbor, so the order in
//! which they are made matters.
use super::{on_ground, java_map, Aiming, Error, Size, MAX_COUNT, MAX_NODES};
use crate::ellipsoid::{Ellipsoid, Triaxial};
use crate::math::fast::sin_cos;
use crate::math::sphere::{Place, Point, Region, Unresolved};
use crate::math::Vector3;
use std::collections::{HashMap, VecDeque};

pub(super) struct Node { point: Point, position: Vector3, along: Vector3, across: Vector3, inside: bool, index: [i32; 2], enabled: bool }

/// `nodes` are in the order in which they were made.
pub(super) struct Mesh<'a> {
    body: Ellipsoid, zone: &'a Region, aiming: &'a Aiming, step: Size,
    nodes: Vec<Node>, numbers: HashMap<[i32; 2], usize>,
    /// Lowest and highest index along and across of the enabled nodes.
    limits: [[i32; 2]; 2],
    coverage: Option<Region>,
}

/// Steps in the order in which a walk around the mesh tries them.
const TURNS: [[i32; 2]; 4] = [[1, 0], [0, 1], [-1, 0], [0, -1]];

impl<'a> Mesh<'a> {
    pub fn new(body: Ellipsoid, zone: &'a Region, aiming: &'a Aiming, step: Size, start: Point) -> Result<Self, Error> {
        for p in aiming.singular_points() { if zone.place(&p)? != Place::Outside { return Err(Error::Singular); } }
        let mut mesh = Self { body, zone, aiming, step, nodes: Vec::new(), numbers: HashMap::new(), limits: [[0; 2]; 2], coverage: None };
        let n = mesh.store(start, [0, 0])?;
        // even if a very thin zone seems not to contain it
        mesh.nodes[n].inside = true;
        mesh.activate(n);
        Ok(mesh)
    }

    pub fn start(&self) -> usize { 0 }
    pub fn start_point(&self) -> Point { self.nodes[0].point }
    pub fn along(&self) -> [i32; 2] { self.limits[0] }
    pub fn across(&self) -> [i32; 2] { self.limits[1] }
    fn get(&self, along: i32, across: i32) -> Option<usize> { self.numbers.get(&[along, across]).copied() }
    fn enabled(&self, along: i32, across: i32) -> Option<usize> { self.get(along, across).filter(|&n| self.nodes[n].enabled) }
    /// The node if it is inside the zone.
    pub fn inside(&self, along: i32, across: i32) -> Option<&Point> { self.get(along, across).map(|n| &self.nodes[n]).filter(|n| n.inside).map(|n| &n.point) }

    /// Lowest and highest index along the track in some rows.
    pub fn along_between(&self, [first, last]: [i32; 2]) -> [i32; 2] {
        let [low, high] = self.along();
        (first..=last).fold([high + 1, low - 1], |[a, b], c| {
            let on = |l: &i32| self.enabled(*l, c).is_some();
            [a.min((low..=high).find(on).unwrap_or(high + 1)), b.max((low..=high).rev().find(on).unwrap_or(low - 1))]
        })
    }

    fn store(&mut self, point: Point, index: [i32; 2]) -> Result<usize, Error> {
        // Orekit takes nodes further apart than this for the same
        if self.nodes.len() >= MAX_NODES || i16::try_from(index[1]).is_err() { return Err(Error::TooMany); }
        let ground = on_ground(&point);
        let position = self.body.position(&ground);
        let along = self.aiming.direction(position, &ground);
        if along.x.is_nan() && matches!(self.aiming, Aiming::Own(_)) { return Err(Error::Singular); }
        let inside = self.zone.place(&point)? != Place::Outside;
        self.nodes.push(Node { point, position, along, across: position.cross(along).normalize(), inside, index, enabled: false });
        self.numbers.insert(index, self.nodes.len() - 1);
        self.coverage = None;
        Ok(self.nodes.len() - 1)
    }

    fn activate(&mut self, n: usize) {
        let Self { nodes, limits, .. } = self;
        nodes[n].enabled = true;
        for ([low, high], i) in limits.iter_mut().zip(nodes[n].index) { (*low, *high) = ((*low).min(i), (*high).max(i)); }
    }

    /// The node with these indices, made with all that are missing on the way to it: first along the track, then across.
    pub fn add(&mut self, along: i32, across: i32) -> Result<usize, Error> {
        let (mut l, mut c) = (along, across);
        let mut n = loop {
            if let Some(n) = self.get(l, c) { break n; }
            if c != 0 { c -= c.signum(); } else { l -= l.signum(); }
        };
        while [l, c] != [along, across] {
            let node = &self.nodes[n];
            let motion = if l != along {
                let step = (along - l).signum();
                l += step;
                node.along.scale(f64::from(step) * self.step.length)
            } else {
                let step = (across - c).signum();
                c += step;
                node.across.scale(f64::from(step) * self.step.width)
            };
            n = self.store(self.moved(n, motion)?, [l, c])?;
        }
        Ok(n)
    }

    pub fn enable(&mut self, along: i32, across: i32) -> Result<(), Error> { let n = self.add(along, across)?; self.activate(n); Ok(()) }

    /// Enables a node and notes it if it was not enabled before.
    fn visit(&mut self, along: i32, across: i32, new: &mut impl Extend<usize>) -> Result<(), Error> {
        let n = self.add(along, across)?;
        if !self.nodes[n].enabled { self.activate(n); new.extend([n]); }
        Ok(())
    }

    /// The point at some distance on the ground, along a circle with the curvature there.
    fn moved(&self, n: usize, motion: Vector3) -> Result<Point, Unresolved> {
        let Node { point, position, .. } = self.nodes[n];
        if motion.norm() < f64::EPSILON / 2.0 * position.norm() { return Ok(point); }
        let section = Triaxial::from(self.body).plane_section(position, position.cross(motion)).ok_or(Unresolved)?;
        let center = section.to_space(section.center_of_curvature(section.to_plane(position)));
        let radius = position - center;
        let angle = motion.norm() / radius.norm();
        let (s, c) = sin_cos(angle);
        let ground = self.body.geodetic(Vector3::combine([1.0, c, s / angle], [center, radius, motion]));
        Ok(Point::new(ground.longitude, 0.5 * std::f64::consts::PI - ground.latitude))
    }

    /// The point at some distances from a node in the directions of another one.
    pub fn moved_by(&self, n: usize, directions: usize, along: f64, across: f64) -> Result<Point, Unresolved> {
        let Node { along: l, across: c, .. } = self.nodes[directions];
        self.moved(n, Vector3::combine([along, across], [l, c]))
    }

    fn visit_neighbors(&mut self, n: usize, new: &mut VecDeque<usize>) -> Result<(), Error> {
        let [l, c] = self.nodes[n].index;
        for i in -1..=1 { for j in -1..=1 { if [i, j] != [0, 0] { self.visit(l + i, c + j, new)?; } } }
        Ok(())
    }

    /// Adds nodes until those inside the zone have all their neighbors and the boundary of the mesh does not cross the zone.
    pub fn surround(&mut self, seeds: Vec<usize>) -> Result<(), Error> {
        let mut new = VecDeque::from(seeds);
        for _ in 0..MAX_COUNT {
            while let Some(n) = new.pop_front() { if self.nodes[n].inside { self.visit_neighbors(n, &mut new)?; } }
            let boundary = self.boundary(false);
            let mut expanding = false;
            if boundary.len() > 1 {
                let mut previous = boundary[boundary.len() - 1];
                for n in boundary {
                    if self.zone.meets_arc(&self.nodes[previous].point, &self.nodes[n].point)? {
                        self.visit_neighbors(previous, &mut new)?;
                        self.visit_neighbors(n, &mut new)?;
                        expanding = true;
                    }
                    previous = n;
                }
            }
            if !expanding { return Ok(()); }
        }
        Err(Error::TooMany)
    }

    /// The enabled nodes around the mesh, counterclockwise from the first row; `simplified` leaves out those on straight lines.
    fn boundary(&self, simplified: bool) -> Vec<usize> {
        let mut around = Vec::new();
        let ([l0, l1], [c0, c1]) = (self.along(), self.across());
        let corner = (l0..=l1).find_map(|l| (c0..=c1).find_map(|c| self.enabled(l, c))).unwrap_or(0);
        if self.nodes.len() < 2 { around.push(0); } else {
            let (mut n, mut turn) = (corner, 3);
            loop {
                around.push(n);
                let [l, c] = self.nodes[n].index;
                // a mesh with a single enabled node has no neighbors to go to
                let Some((k, next)) = (1..=4).find_map(|k| { let [i, j] = TURNS[(turn + k) % 4]; Some((turn + k, self.enabled(l + i, c + j)?)) }) else { break };
                (n, turn) = (next, (k + 2) % 4);
                if n == corner { break; }
            }
        }
        // spikes without any width
        while around.len() > 1 {
            let n = around.len();
            let Some(i) = (0..n).find(|&i| around[(i + n - 1) % n] == around[(i + 1) % n]) else { break };
            let next = (i + 1) % n;
            around.remove(i.max(next));
            around.remove(i.min(next));
        }
        let mut i = 0;
        while simplified && i < around.len() {
            let n = around.len();
            let [a, b, c] = [(i + n - 1) % n, i, (i + 1) % n].map(|k| self.nodes[around[k]].index);
            if (0..2).any(|k| a[k] == b[k] && b[k] == c[k]) { around.remove(i); } else { i += 1; }
        }
        around
    }

    /// The part of the sphere inside the boundary.
    pub fn coverage(&mut self) -> Result<&Region, Unresolved> {
        let coverage = match self.coverage.take() {
            Some(c) => c,
            None => Region::polygon(&self.boundary(true).into_iter().map(|n| self.nodes[n].point).collect::<Vec<_>>(), self.zone.tolerance())?,
        };
        Ok(self.coverage.insert(coverage))
    }

    /// Nodes in the order in which Java walks through them.
    fn in_java_order(&self) -> Vec<usize> { java_map::order(self.nodes.iter().map(|n| i64::from(n.index[0]) << 32 | i64::from(n.index[1]) & 0xffff)) }

    /// The node closest to a position; the order decides between equal distances only.
    fn closest(&self, position: Vector3) -> usize {
        let distances: Vec<f64> = self.nodes.iter().map(|n| position.distance(n.position)).collect();
        let min = distances.iter().copied().fold(f64::INFINITY, f64::min);
        let mut equal = (0..distances.len()).filter(|&n| distances[n] == min);
        match (equal.next(), equal.next()) {
            (Some(n), None) => n,
            _ => self.in_java_order().into_iter().find(|&n| distances[n] == min).unwrap_or(0),
        }
    }

    /// The larger one of two meshes, extended to the nodes of the other that are inside the zone, with the nodes that are new in it.
    pub fn merged(self, other: Self) -> Result<(Self, Vec<usize>), Error> {
        let (mut larger, smaller) = if self.nodes.len() >= other.nodes.len() { (self, other) } else { (other, self) };
        let mut seeds = Vec::new();
        for n in smaller.in_java_order() {
            if !smaller.nodes[n].inside { continue; }
            let target = smaller.nodes[n].position;
            let mut n = larger.closest(target);
            for k in 0..2 {
                let gap = if k == 0 { larger.step.length } else { larger.step.width };
                for sign in [1, -1] {
                    while f64::from(sign) * larger.distance(n, k, target) > gap {
                        let mut index = larger.nodes[n].index;
                        index[k] += sign;
                        n = larger.add(index[0], index[1])?;
                    }
                }
            }
            let [l, c] = larger.nodes[n].index;
            let [l2, c2] = [(0, l), (1, c)].map(|(k, i)| if larger.distance(n, k, target) < 0.0 { i - 1 } else { i + 1 });
            for [l, c] in [[l, c], [l, c2], [l2, c], [l2, c2]] { larger.visit(l, c, &mut seeds)?; }
        }
        Ok((larger, seeds))
    }

    /// How far a position is from a node, along or across the track.
    fn distance(&self, n: usize, k: usize, position: Vector3) -> f64 {
        let node = &self.nodes[n];
        (if k == 0 { node.along } else { node.across }).dot(position - node.position)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nodes_by_their_order_and_their_distance() {
        let node = |index: [i32; 2], x: f64| {
            let point = crate::math::sphere::Point::along(Vector3::new(1.0, x, 0.0));
            Node { point, position: Vector3::new(x, 2.0 * x, 3.0 * x), along: Vector3::PLUS_I, across: Vector3::PLUS_J, inside: true, index, enabled: true }
        };
        let zone = Region::everything(true, 1e-10).unwrap();
        let aiming = Aiming::own(Vec::new(), |_, g| Some(g.north()));
        let mesh = Mesh { body: Ellipsoid::WGS84, zone: &zone, aiming: &aiming, step: Size { width: 1.0, length: 1.0 }, nodes: vec![node([2, 1], 1.0), node([1, 3], 2.0)], numbers: HashMap::new(), limits: [[0; 2]; 2], coverage: None };
        // Java goes by the numbers 2 ^ 1 and 1 ^ 3
        assert_eq!(mesh.in_java_order(), [1, 0]);
        assert_eq!((mesh.closest(Vector3::new(2.0, 4.0, 5.0)), mesh.closest(Vector3::new(f64::NAN, 0.0, 0.0))), (1, 0));
        assert_eq!((mesh.distance(1, 0, Vector3::new(7.0, 7.0, 7.0)), mesh.distance(1, 1, Vector3::new(7.0, 7.0, 7.0))), (5.0, 3.0));
        assert_eq!(format!("{:?}", mesh.start_point().vector), format!("{:?}", mesh.nodes[0].point.vector));
    }
}
