//! Grids of Vienna mapping function coefficients and zenith delays (VMF1 and VMF3 files).
use super::{bilinear, fields, interval, Mapping};
use crate::errors::{Error, Hipparchus, Orekit, Part};
use crate::gnss::{header::as_java, Lines};
use crate::math::fast::{normalize_angle, to_radians};
use crate::math::rising;
use crate::reading::Reading;
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct ViennaGrid { latitudes: Vec<f64>, longitudes: Vec<f64>, nodes: Vec<[f64; 4]> }

impl ViennaGrid {
    /// Reads a file for one date.
    pub fn parse(text: &str, kind: Mapping) -> Result<Self, Error> { Self::read(text, kind, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, which adds the lines of several ranges together, takes ranges that no file of this kind has, numbers that are not finite, and as many of the first lines
    /// as the grid has places.
    pub fn read(text: &str, kind: Mapping, how: &mut Reading) -> Result<Self, Error> {
        let (mut latitudes, mut longitudes, mut nodes) = (Vec::new(), Vec::new(), Vec::new());
        for (i, line) in Lines(text).enumerate() {
            let (n, line) = (i + 1, line.trim_matches(|c| c <= ' '));
            if line.starts_with("! Range/resolution:") {
                let range: Vec<_> = fields(line).skip(2).map(as_java).collect();
                let get = |i: usize| range.get(i).copied().flatten();
                if !latitudes.is_empty() || !longitudes.is_empty() { how.lost(n, "a second range, which is added to the first one")?; }
                let regular = |i: usize, step: usize| match (get(i), get(i + 1), get(step)) {
                    (Some(from), Some(to), Some(step)) => step >= 0.1 && to - from >= step && from.abs() <= 360.0 && to <= 360.0,
                    _ => false,
                };
                if !regular(0, 4) || !regular(2, 5) { how.lost(n, "a range that is not one of a grid")?; }
                let mut bound = |i: usize| match range.get(i) { Some(Some(x)) => Ok(*x), Some(None) => Err(how.error(n, line)), None => Err(how.stop(Error::unchecked("a range with fewer than six numbers"))) };
                // a grid with more lines than this cannot have its values in the file
                axis_lines(&mut latitudes, [0, 1, 4], None, text.len(), &mut bound)?;
                axis_lines(&mut longitudes, [2, 3, 5], (kind == Mapping::ViennaOne).then_some(357.5), text.len(), bound)?;
            } else if !line.starts_with('!') {
                let mut f = fields(line).skip(2);
                let mut node = [0.0; 4];
                for x in &mut node {
                    let field = f.next().ok_or_else(|| how.stop(Error::unchecked("a line with fewer than six numbers")))?;
                    *x = how.finite(n, as_java(field)).ok_or_else(|| how.error(n, line))?;
                }
                nodes.push(node);
            }
        }
        let size = latitudes.len() * longitudes.len();
        if nodes.is_empty() { return Err(Error::new(Orekit::NoViennaAcoefOrZenithDelayInFile, [Part::File])); }
        if nodes.len() < size { return Err(how.stop(Error::unchecked("fewer lines than the grid has"))); }
        for axis in [&latitudes, &longitudes] {
            if axis.len() < 2 { return Err(how.stop(Error::new(Hipparchus::InsufficientDimension, [axis.len().into(), 2.into()]))); }
            rising(axis).map_err(|e| how.stop(e))?;
        }
        if nodes.len() > size {
            let first = Lines(text).enumerate().filter(|(_, l)| !l.trim_matches(|c| c <= ' ').starts_with('!')).nth(size).map_or(0, |(i, _)| i + 1);
            how.lost(first, "more lines than the grid has, which do not count")?;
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

/// Adds the lines of a grid between two angles (degrees), up to the first one that reaches `end`. An error if they go on after `most`; the step is only looked at if there is a line.
fn axis_lines(axis: &mut Vec<f64>, [from, to, step]: [usize; 3], end: Option<f64>, most: usize, mut value: impl FnMut(usize) -> Result<f64, Error>) -> Result<(), Error> {
    let (mut v, to) = (value(from)?, value(to)?);
    while v <= to {
        axis.push(to_radians(v));
        if end.is_some_and(|end| v >= end) { break; }
        if axis.len() > most { return Err(Error::unchecked("a range with more lines than the file")); }
        v += value(step)?;
    }
    Ok(())
}
