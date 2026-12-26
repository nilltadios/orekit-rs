//! Tiles and points that cover zones on the ground, as `EllipsoidTessellator` makes them: a mesh grows from a point inside until it
//! surrounds a zone, and its nodes are the corners of the tiles.
mod aiming;
pub(crate) mod java_map;
mod mesh;
pub use aiming::{Aiming, HalfTrack};
use mesh::Mesh;

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::fast::sin;
use crate::math::sphere::{Point, Region, Unresolved};
use crate::math::Vector3;
use std::f64::consts::PI;

/// Corners in order around the tile: first along the track, then across it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Tile { pub corners: [Geodetic; 4] }

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The tiles have no direction at a point of the zone, like a pole.
    Singular,
    /// More than 1000 separate meshes or steps of one of them, or a mesh of more than 4 million nodes. Close to a pole a mesh can grow without an end
    /// in sight, which Orekit does not limit (F178 in docs/UPSTREAM-FINDINGS.md).
    TooMany,
    /// The zone cannot be resolved with its tolerance.
    Unresolved,
}

/// Sizes along and across the track (m).
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Size { pub width: f64, pub length: f64 }

/// How to cover zones.
#[derive(Clone, Copy, Debug)]
pub struct Tessellator<'a> {
    pub body: Ellipsoid,
    pub aiming: &'a Aiming,
    /// Steps of the mesh for each tile: the more, the better tiles fit the zone.
    pub quantization: i32,
}

const MAX_COUNT: usize = 1000;
const MAX_NODES: usize = 1 << 22;

impl From<Unresolved> for Error { fn from(_: Unresolved) -> Self { Self::Unresolved } }

/// The point of the unit sphere with the same latitude and longitude.
pub fn on_sphere(g: &Geodetic) -> Point { Point::new(g.longitude, 0.5 * PI - g.latitude) }
fn on_ground(p: &Point) -> Geodetic { Geodetic::normalized(0.5 * PI - p.phi, p.theta, 0.0) }

/// A zone from its corners, counterclockwise.
pub fn zone(corners: &[Geodetic], tolerance: f64) -> Result<Region, Unresolved> {
    Region::polygon(&corners.iter().map(on_sphere).collect::<Vec<_>>(), tolerance)
}

impl Tile {
    /// The point at a share `u` of the way along the track and `v` across it.
    pub fn at(&self, u: f64, v: f64) -> Geodetic {
        let [a, b, c, d] = self.corners;
        let near = between(a.zenith(), b.zenith(), u);
        let far = between(d.zenith(), c.zenith(), u);
        let p = between(near, far, v);
        let (low, high) = (b.altitude * u + a.altitude * (1.0 - u), c.altitude * u + d.altitude * (1.0 - u));
        Geodetic::normalized(p.delta(), p.alpha(), high * v + low * (1.0 - v))
    }
    pub fn center(&self) -> Geodetic { self.at(0.5, 0.5) }
}

fn between(a: Vector3, b: Vector3, ratio: f64) -> Vector3 {
    let angle = a.angle(b);
    let whole = sin(angle);
    Vector3::combine([sin((1.0 - ratio) * angle) / whole, sin(ratio * angle) / whole], [a, b])
}

impl Tessellator<'_> {
    /// Tiles of a size, each with an overlap, one list for each separate part of the zone; Orekit gives the lists in no particular order.
    /// If the last row or column is not truncated, the tiles are centered on the zone.
    pub fn tiles(&self, zone: &Region, size: Size, overlap: Size, truncate: [bool; 2]) -> Result<Vec<Vec<Tile>>, Error> {
        let step = Size { width: (size.width - overlap.width) / f64::from(self.quantization), length: (size.length - overlap.length) / f64::from(self.quantization) };
        self.cover(zone, step, |mesh| self.extract_tiles(mesh, zone, overlap, truncate))
    }

    /// Points inside the zone at these distances, one list for each separate part of it.
    pub fn sample(&self, zone: &Region, distances: Size) -> Result<Vec<Vec<Geodetic>>, Error> {
        let quantization = f64::from(self.quantization);
        self.cover(zone, Size { width: distances.width / quantization, length: distances.length / quantization }, |mesh| Ok(self.extract_sample(mesh)))
    }

    /// Covers the zone by meshes that do not overlap and extracts something from each.
    fn cover<T>(&self, zone: &Region, step: Size, extract: impl Fn(&mut Mesh) -> Result<Vec<T>, Error>) -> Result<Vec<Vec<T>>, Error> {
        let mut done: Vec<(Mesh, Vec<T>)> = Vec::new();
        let mut remaining = zone.clone();
        for _ in 0..MAX_COUNT {
            let Some(inside) = remaining.inside_point()? else { return Ok(done.into_iter().map(|d| d.1).collect()) };
            let mut mesh = Mesh::new(self.body, zone, self.aiming, step, inside)?;
            let mut seeds = vec![mesh.start()];
            let mut extracted = Vec::new();
            while !seeds.is_empty() {
                mesh.surround(std::mem::take(&mut seeds))?;
                extracted = extract(&mut mesh)?;
                for i in 0..done.len() {
                    if mesh.coverage()?.intersection(done[i].0.coverage()?)?.is_empty()? { continue; }
                    let (other, _) = done.remove(i);
                    (mesh, seeds) = mesh.merged(other)?;
                    break;
                }
            }
            remaining = remaining.difference(mesh.coverage()?)?;
            done.push((mesh, extracted));
        }
        if remaining.inside_point()?.is_none() { Ok(done.into_iter().map(|d| d.1).collect()) } else { Err(Error::TooMany) }
    }

    /// First and last steps of the tiles between two steps.
    fn ranges(&self, low: i32, high: i32, truncate: bool) -> impl Iterator<Item = [i32; 2]> + use<> {
        let q = self.quantization;
        let extra = (high - low + q - 1) / q * q - (high - low);
        let first = if truncate { low } else { low - (extra + 1) / 2 };
        std::iter::successors(Some(first), move |k| Some(k + q)).take_while(move |&k| k < high).map(move |k| [k, if truncate { high.min(k + q) } else { k + q }])
    }

    fn extract_tiles(&self, mesh: &mut Mesh, zone: &Region, overlap: Size, [truncate_width, truncate_length]: [bool; 2]) -> Result<Vec<Tile>, Error> {
        let (mut tiles, mut used) = (Vec::new(), Vec::new());
        let [first, last] = mesh.across();
        for across in self.ranges(first, last, truncate_width) {
            let [low, high] = mesh.along_between(across);
            for along in self.ranges(low, high, truncate_length) {
                let nodes = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(l, c)| mesh.add(along[l], across[c]));
                // Orekit moves the last corner along the directions of the third (F177 in docs/UPSTREAM-FINDINGS.md)
                let [mut a, mut b, mut c, mut d] = [mesh.start_point(); 4];
                for (corner, node, directions, l, w) in [(&mut a, 0, 0, -0.5, -0.5), (&mut b, 1, 1, 0.5, -0.5), (&mut c, 2, 2, 0.5, 0.5), (&mut d, 3, 2, -0.5, 0.5)] {
                    *corner = mesh.moved_by(nodes[node]?, nodes[directions]?, l * overlap.length, w * overlap.width)?;
                }
                let corners = [a, b, c, d];
                if zone.intersection(&Region::polygon(&corners, zone.tolerance())?)?.is_empty()? { continue; }
                tiles.push(Tile { corners: corners.map(|p| on_ground(&p)) });
                used.push((across, along));
            }
        }
        // the sides of the tiles become the boundary of the mesh
        for ([c0, c1], [l0, l1]) in used {
            for c in c0..c1 { mesh.enable(l0, c + 1)?; mesh.enable(l1, c)?; }
            for l in l0..l1 { mesh.enable(l, c0)?; mesh.enable(l + 1, c1)?; }
        }
        Ok(tiles)
    }

    /// Every so many nodes, starting where most of them are inside.
    fn extract_sample(&self, mesh: &Mesh) -> Vec<Geodetic> {
        let step = self.quantization.max(1) as usize;
        let ([c0, c1], [l0, l1]) = (mesh.across(), mesh.along());
        let nodes = |c: i32, l: i32| (c0 + c..=c1).step_by(step).flat_map(move |c| (l0 + l..=l1).step_by(step).filter_map(move |l| mesh.inside(l, c)));
        let mut best = (None, 0);
        for c in 0..self.quantization { for l in 0..self.quantization {
            let count = nodes(c, l).count();
            if best.0.is_none() || count > best.1 { best = (Some((c, l)), count); }
        } }
        best.0.map_or(Vec::new(), |(c, l)| nodes(c, l).map(on_ground).collect())
    }
}
