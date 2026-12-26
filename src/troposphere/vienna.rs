//! Grids of Vienna mapping function coefficients and zenith delays (VMF1 and VMF3 files).
use super::{bilinear, fields, interval, Mapping};
use crate::gnss::{header::as_java, Lines};
use crate::math::fast::{normalize_angle, to_radians};
use crate::reading::Reading;
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct ViennaGrid { latitudes: Vec<f64>, longitudes: Vec<f64>, nodes: Vec<[f64; 4]> }

impl ViennaGrid {
    /// Reads a file for one date. The error is the number of the line that cannot be used, or 0 if the file as a whole
    /// has no grid or not as many lines as its grid.
    pub fn parse(text: &str, kind: Mapping) -> Result<Self, usize> { Self::read(text, kind, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, which adds the lines of several ranges together, takes ranges that no file of this kind has, numbers that are not finite, and as many of the first lines
    /// as the grid has places.
    pub fn read(text: &str, kind: Mapping, how: &mut Reading) -> Result<Self, usize> {
        let (mut latitudes, mut longitudes, mut nodes) = (Vec::new(), Vec::new(), Vec::new());
        for (i, line) in Lines(text).enumerate() {
            let (n, line) = (i + 1, line.trim_matches(|c| c <= ' '));
            if line.starts_with("! Range/resolution:") {
                let range: Vec<_> = fields(line).skip(2).map(as_java).collect();
                let get = |i: usize| range.get(i).copied().flatten();
                if !latitudes.is_empty() || !longitudes.is_empty() { how.at_line(n, "a second range, which is added to the first one")?; }
                let regular = |i: usize, step: usize| match (get(i), get(i + 1), get(step)) {
                    (Some(from), Some(to), Some(step)) => step >= 0.1 && to - from >= step && from.abs() <= 360.0 && to <= 360.0,
                    _ => false,
                };
                if !regular(0, 4) || !regular(2, 5) { how.at_line(n, "a range that is not one of a grid")?; }
                // a grid with more lines than this cannot have its values in the file
                let add = |axis: &mut Vec<f64>, i: usize, step: usize, end: Option<f64>| axis_lines(axis, get(i)?, get(i + 1)?, get(step), end, text.len());
                add(&mut latitudes, 0, 4, None).ok_or(n)?;
                add(&mut longitudes, 2, 5, (kind == Mapping::ViennaOne).then_some(357.5)).ok_or(n)?;
            } else if !line.starts_with('!') {
                let mut f = fields(line).skip(2);
                let mut next = || how.finite(n, as_java(f.next()?));
                let mut node = || Some([next()?, next()?, next()?, next()?]);
                nodes.push(node().ok_or(n)?);
            }
        }
        let size = latitudes.len() * longitudes.len();
        let increasing = |axis: &[f64]| axis.len() > 1 && !axis.windows(2).any(|w| w[1] <= w[0]);
        if !increasing(&latitudes) || !increasing(&longitudes) || nodes.len() < size { return Err(0); }
        if nodes.len() > size {
            let first = Lines(text).enumerate().filter(|(_, l)| !l.trim_matches(|c| c <= ' ').starts_with('!')).nth(size).map_or(0, |(i, _)| i + 1);
            how.note(first as u32, "more lines than the grid has, which do not count").map_err(|_| 0usize)?;
        }
        // the file goes from north to south
        let nodes = nodes[..size].rchunks(longitudes.len()).flatten().copied().collect();
        Ok(Self { latitudes, longitudes, nodes })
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

/// Adds the lines of a grid between two angles (degrees), up to the first one that reaches `end`. None if they go on after `most`, or without a step from one to the next.
fn axis_lines(axis: &mut Vec<f64>, from: f64, to: f64, step: Option<f64>, end: Option<f64>, most: usize) -> Option<()> {
    let mut v = from;
    while v <= to {
        axis.push(to_radians(v));
        if end.is_some_and(|end| v >= end) { break; }
        if axis.len() > most { return None; }
        v += step?;
    }
    Some(())
}
