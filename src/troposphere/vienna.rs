//! Grids of Vienna mapping function coefficients and zenith delays (VMF1 and VMF3 files).
use super::{bilinear, fields, interval, number, Mapping};
use crate::math::fast::{normalize_angle, to_radians};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct ViennaGrid { latitudes: Vec<f64>, longitudes: Vec<f64>, nodes: Vec<[f64; 4]> }

impl ViennaGrid {
    /// Reads a file for one date. The error is the number of the line that cannot be used, or 0 if the file as a whole
    /// has no grid or not as many lines as its grid.
    pub fn parse(text: &str, kind: Mapping) -> Result<Self, usize> {
        let mut grid = None;
        let mut nodes = Vec::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            let mut f = fields(line);
            if line.starts_with("! Range/resolution:") {
                grid = Some(Self::axes(f.skip(2).map(number), kind).ok_or(i + 1)?);
            } else if !line.starts_with('!') {
                let mut node = || { f.nth(1)?; Some([number(f.next()?)?, number(f.next()?)?, number(f.next()?)?, number(f.next()?)?]) };
                nodes.push(node().ok_or(i + 1)?);
            }
        }
        let (latitudes, longitudes) = grid.ok_or(0usize)?;
        if nodes.len() != latitudes.len() * longitudes.len() { return Err(0); }
        // the file goes from north to south
        let nodes = nodes.rchunks(longitudes.len()).flatten().copied().collect();
        Ok(Self { latitudes, longitudes, nodes })
    }

    fn axes(mut range: impl Iterator<Item = Option<f64>>, kind: Mapping) -> Option<(Vec<f64>, Vec<f64>)> {
        let mut next = || range.next().flatten();
        let (south, north, west, east, dlat, dlon) = (next()?, next()?, next()?, next()?, next()?, next()?);
        let axis = |from: f64, to: f64, step: f64, end: f64| {
            // at least 2 lines and at most 0.1 degrees apart
            if !(step >= 0.1 && to - from >= step && from.abs() <= 360.0 && to <= 360.0) { return None; }
            let mut values = Vec::new();
            let mut v = from;
            while v <= to {
                values.push(to_radians(v));
                if v >= end { break; }
                v += step;
            }
            Some(values)
        };
        Some((axis(south, north, dlat, f64::INFINITY)?, axis(west, east, dlon, if kind == Mapping::ViennaOne { 357.5 } else { f64::INFINITY })?))
    }

    /// First coefficients of the mapping functions (hydrostatic, wet) and zenith delays (m, hydrostatic, wet).
    /// As in Orekit, the grid is not closed around the Earth: beyond its first and last lines it is extrapolated.
    pub fn at(&self, latitude: f64, longitude: f64) -> [f64; 4] {
        let longitude = normalize_angle(longitude, PI);
        let (i, j, n) = (interval(&self.latitudes, latitude), interval(&self.longitudes, longitude), self.longitudes.len());
        let (x, y) = ([self.latitudes[i], self.latitudes[i + 1]], [self.longitudes[j], self.longitudes[j + 1]]);
        let corners = [i * n + j, i * n + j + 1, (i + 1) * n + j, (i + 1) * n + j + 1];
        std::array::from_fn(|k| bilinear(x, y, corners.map(|c| self.nodes[c][k]), latitude, longitude))
    }
}
