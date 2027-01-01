//! Troposphere by ITU-R P.834: weather, mapping factors and delays from grids of the whole Earth. Places have latitudes up to
//! pi/2 and longitudes up to pi in size.
use super::mapping::fraction;
use super::{bilinear, day_of_year, field_bilinear, fields, interval, number, Delay, Weather};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::math::fast::{cos, pow, rint, sin, sin_cos, to_radians, TWO_PI};
use crate::math::scalar::Scalar;
use crate::math::vector::linear_combination;
use crate::time::{Epoch, FieldEpoch, Scale, Utc, JULIAN_DAY, JULIAN_YEAR};
use std::array::from_fn;
use std::f64::consts::PI;

/// The files with grids, in the order in which [`Itu::parse`] takes them; after them comes `p834_mf_coeff_v1.txt`.
pub const GRIDS: [&str; 16] = [
    "pres_gd_a1.dat", "pres_gd_a2.dat", "pres_gd_a3.dat", "vapr_gd_a1.dat", "vapr_gd_a2.dat", "vapr_gd_a3.dat", "tmpm_gd_a1.dat", "tmpm_gd_a2.dat", "tmpm_gd_a3.dat",
    "lamd_gd_a1.dat", "lamd_gd_a2.dat", "lamd_gd_a3.dat", "alfm_gd_a1.dat", "alfm_gd_a2.dat", "alfm_gd_a3.dat", "hreflev.dat",
];

/// Mean, amplitude and second of the year of the minimum for pressure, water vapour, mean temperature, its decrease factor and lapse rate;
/// then the height of the reference level. In SI units.
type Node = [f64; 16];
const UNITS: Node = [100.0, 100.0, JULIAN_DAY, 100.0, 100.0, JULIAN_DAY, 1.0, 1.0, JULIAN_DAY, 1.0, 1.0, JULIAN_DAY, 0.001, 0.001, JULIAN_DAY, 1.0];

/// Lines of latitude and of longitude of the grids, and degrees between them.
const ROWS: usize = 121;
const COLUMNS: usize = 241;
const STEP: f64 = 1.5;
/// The same for the mapping factors, which have a line more on each side.
const MAP_ROWS: usize = 38;
const MAP_COLUMNS: usize = 74;
const MAP_STEP: f64 = 5.0;

const R: f64 = 8.314;
const DRY_MASS: f64 = 28.9644 * 0.001;

#[derive(Debug)]
pub struct Itu {
    latitudes: Vec<f64>, longitudes: Vec<f64>,
    /// By latitude, then longitude.
    nodes: Vec<Node>,
    map_latitudes: Vec<f64>, map_longitudes: Vec<f64>,
    /// Hydrostatic and wet coefficients (mean, and cosine and sine for a year and half a year), by longitude, then latitude.
    maps: Vec<[f64; 10]>,
}

fn axis(first: f64, step: f64, n: usize) -> Vec<f64> { (0..n).map(|i| to_radians(first + i as f64 * step)).collect() }

/// A place within a cell of the grid, as distances from its south-west corner.
struct Cell<T = f64> { south: T, west: T }

impl<T: Scalar> Cell<T> {
    /// From the values in the north-west, south-west, south-east and north-east.
    fn at(&self, [nw, sw, se, ne]: [T; 4]) -> T {
        let size = to_radians(STEP);
        let (north, east) = (-self.south + size, -self.west + size);
        (self.south * (self.west * ne + east * nw) + north * (self.west * se + east * sw)) / (size * size)
    }
}

/// Weather in a corner of a cell, at the altitude of the place, and gravity there.
struct Corner<T = f64> { pressure: T, vapor: T, temperature: T, mean_temperature: T, decrease: T, gravity: T }

const DRY: f64 = R / DRY_MASS;
const OMEGA: f64 = TWO_PI / JULIAN_YEAR;

/// Gravity at the level of reference.
fn surface_gravity(node: &Node, latitude: f64) -> f64 { 9.806 * (1.0 - 0.002637 * cos(2.0 * latitude) - 0.00031 * 0.001 * node[15]) }

/// Gravity above the ground: how it changes with the altitude (per m), its part by latitude, and its size.
const LAPSE: f64 = 0.00028 * 0.001;
fn turning(latitude: f64) -> f64 { 0.00266 * cos(2.0 * latitude) }
const GRAVITY: f64 = 9.784;

fn gravity(altitude: f64, latitude: f64) -> f64 { (-LAPSE * altitude + 1.0 - turning(latitude)) * GRAVITY }

/// The same with derivatives, next to which Orekit rounds in another way.
fn field_gravity<T: Scalar>(altitude: T, latitude: f64) -> T { (-(altitude * LAPSE) + (1.0 - turning(latitude))) * GRAVITY }

fn corner(node: &Node, latitude: f64, second: f64, altitude: f64) -> Corner {
    let [pressure, vapor, tm, decrease, lapse] = from_fn(|k| node[3 * k] - node[3 * k + 1] * cos(OMEGA * (second - node[3 * k + 2])));
    let (reference, surface) = (node[15], surface_gravity(node, latitude));
    let ratio = (decrease + 1.0) * surface / DRY;
    let alpha = 0.5 * (ratio - (ratio * (ratio - 4.0 * lapse)).sqrt());
    let temperature = tm / (1.0 - alpha / ratio);
    let high = pressure * pow(1.0 - alpha * (altitude - reference) / temperature, surface / (alpha * DRY));
    Corner {
        pressure: high, vapor: vapor * pow(high / pressure, decrease + 1.0), temperature, mean_temperature: tm - lapse * (altitude - reference), decrease,
        gravity: gravity(altitude, latitude),
    }
}

/// The same with derivatives, next to which Orekit rounds in another way.
fn field_corner<T: Scalar>(node: &Node, latitude: f64, second: T, altitude: T) -> Corner<T> {
    let number = |k: usize| T::from(node[k]);
    let [pressure, vapor, tm, decrease, lapse] = from_fn(|k| number(3 * k) - number(3 * k + 1) * Scalar::cos((second - node[3 * k + 2]) * OMEGA));
    let (height, surface) = (altitude - node[15], T::from(surface_gravity(node, latitude)));
    let ratio = (decrease + 1.0) * surface / DRY;
    let alpha = (ratio - (ratio * (ratio - lapse * 4.0)).sqrt()) * 0.5;
    let temperature = tm / -(alpha / ratio - 1.0);
    let high = pressure * (-(alpha * height / temperature - 1.0)).power(surface / (alpha * DRY));
    Corner {
        pressure: high, vapor: vapor * (high / pressure).power(decrease + 1.0), temperature, mean_temperature: tm - lapse * height, decrease,
        gravity: field_gravity(altitude, latitude),
    }
}

/// Coefficients of the mapping factors that depend on the place and the date: first and third hydrostatic one, first wet one.
#[derive(Clone, Copy, Debug)]
pub(super) struct Fractions<T> { hydrostatic: T, last: T, wet: T }

/// The other coefficients: second hydrostatic one, second and third wet one.
const BH: f64 = 0.0029;
const BW: f64 = 0.00146;
const CW: f64 = 0.04391;

impl<T: Scalar> Fractions<T> {
    pub fn map<U>(self, f: impl Fn(T) -> U) -> Fractions<U> { Fractions { hydrostatic: f(self.hydrostatic), last: f(self.last), wet: f(self.wet) } }

    /// Hydrostatic and wet mapping factors at an elevation.
    pub fn factors(&self, elevation: T) -> [T; 2] {
        let (sine, Self { hydrostatic: ah, last: c, wet: aw }) = (Scalar::sin(elevation), *self);
        [(((c + 1.0).inverse() * BH + 1.0).inverse() * ah + 1.0) / (((c + sine).inverse() * BH + sine).inverse() * ah + sine),
         (aw / (1.0 + BW / (1.0 + CW)) + 1.0) / (((sine + CW).inverse() * BW + sine).inverse() * aw + sine)]
    }
}

impl Itu {
    /// Reads the 17 files. The error is the number of the file, from 0, and of its line, 0 if lines are missing.
    pub fn parse(files: [&str; 17]) -> Result<Self, (usize, usize)> {
        let mut nodes = vec![[0.0; 16]; ROWS * COLUMNS];
        for (k, (text, unit)) in files.iter().zip(UNITS).enumerate() {
            let mut lines = text.lines().enumerate();
            // from north to south, and from 0 to 360 degrees east
            for row in (0..ROWS).rev() {
                let (i, line) = lines.next().ok_or((k, 0))?;
                let mut column = 0;
                for field in fields(line) {
                    let value = number(field).filter(|_| column < COLUMNS).ok_or((k, i + 1))?;
                    nodes[row * COLUMNS + if column < 121 { column + 120 } else { column - 120 }][k] = value * unit;
                    column += 1;
                }
                if column < COLUMNS { return Err((k, i + 1)); }
                nodes[row * COLUMNS][k] = nodes[(row + 1) * COLUMNS - 1][k];
            }
        }
        Ok(Self {
            latitudes: axis(-90.0, STEP, ROWS), longitudes: axis(-180.0, STEP, COLUMNS), nodes,
            map_latitudes: axis(-92.5, MAP_STEP, MAP_ROWS), map_longitudes: axis(-182.5, MAP_STEP, MAP_COLUMNS), maps: maps(files[16]).map_err(|line| (16, line))?,
        })
    }

    /// The south-west corner of the cell with a place, and where the place is in it.
    fn cell<T: Scalar>(&self, latitude: T, longitude: T) -> (usize, usize, Cell<T>) {
        let (south, west) = (interval(&self.latitudes, latitude.value()), interval(&self.longitudes, longitude.value()));
        (south, west, Cell { south: latitude - self.latitudes[south], west: longitude - self.longitudes[west] })
    }

    /// The nodes in the corners of a cell with their latitudes, in the order of [`Cell::at`].
    fn corners(&self, south: usize, west: usize) -> [(&Node, f64); 4] {
        [(1, 0), (0, 0), (0, 1), (1, 1)].map(|(i, j)| (&self.nodes[(south + i) * COLUMNS + west + j], self.latitudes[south + i]))
    }

    pub fn weather(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> Weather {
        let second = day_of_year(utc, date) * JULIAN_DAY;
        let (south, west, cell) = self.cell(p.latitude, p.longitude);
        between(&cell, self.corners(south, west).map(|(node, latitude)| corner(node, latitude, second, p.altitude)), p.altitude)
    }

    /// See [`Self::weather`]; Orekit rounds in another way next to numbers with derivatives.
    pub fn field_weather<T: Scalar>(&self, utc: &Utc, date: &FieldEpoch<T>, p: &FieldGeodetic<T>) -> Weather<T> {
        let second = date.day_of_year(Scale::Utc(utc)) * JULIAN_DAY;
        let (south, west, cell) = self.cell(p.latitude, p.longitude);
        between(&cell, self.corners(south, west).map(|(node, latitude)| field_corner(node, latitude, second, p.altitude)), p.altitude)
    }

    /// Hydrostatic and wet mapping factors.
    pub fn factors(&self, utc: &Utc, date: Epoch, p: &Geodetic, elevation: f64) -> [f64; 2] {
        let [ah, c, aw] = self.coefficients(utc, date, p);
        let sine = sin(elevation);
        [fraction([ah, BH, c], sine), fraction([aw, BW, CW], sine)]
    }

    /// First and third coefficient of the hydrostatic continued fraction, and the first of the wet one.
    fn coefficients(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> [f64; 3] {
        let day = day_of_year(utc, date);
        let [c1, c2, phase] = third(p.latitude);
        let angle = |days: f64| TWO_PI * days / 365.25;
        let season = cos(angle(day - 28.0) + phase);
        let c = 0.062 + ((season + 1.0) * c2 * 0.5 + c1) * (1.0 - cos(p.latitude));
        let (s, k) = sin_cos(angle(day));
        let (s2, k2) = (2.0 * s * k, linear_combination([k, -s], [k, s]));
        let (x, y, corners) = self.map(p.latitude, p.longitude);
        let at = |n: usize| bilinear(x, y, corners.map(|m| m[n]), p.longitude, p.latitude);
        let a = |n: usize| at(n) + at(n + 1) * k + at(n + 2) * s + at(n + 3) * k2 + at(n + 4) * s2;
        [a(0), c, a(5)]
    }

    /// The same with derivatives, next to which Orekit rounds in another way.
    pub(super) fn field_coefficients<T: Scalar>(&self, utc: &Utc, date: &FieldEpoch<T>, p: &FieldGeodetic<T>) -> Fractions<T> {
        let day = date.day_of_year(Scale::Utc(utc));
        let [c1, c2, phase] = third(p.latitude.value());
        let season = Scalar::cos((day - 28.0) * (TWO_PI / 365.25) + phase);
        let last = ((season + 1.0) * (c2 * 0.5) + c1) * -(Scalar::cos(p.latitude) - 1.0) + 0.062;
        let (s, k) = (day * (TWO_PI / 365.25)).sin_cos();
        let (s2, k2) = (T::combine([s, k], [k, s]), T::combine([k, -s], [k, s]));
        let (x, y, corners) = self.map(p.latitude.value(), p.longitude.value());
        let at = |n: usize| field_bilinear(x, y, corners.map(|m| m[n]), p.longitude, p.latitude);
        let a = |n: usize| at(n) + at(n + 1) * k + at(n + 2) * s + at(n + 3) * k2 + at(n + 4) * s2;
        Fractions { hydrostatic: a(0), last, wet: a(5) }
    }

    /// The longitudes and latitudes between which a place is on the grid of the mapping factors, and the coefficients there.
    fn map(&self, latitude: f64, longitude: f64) -> ([f64; 2], [f64; 2], [&[f64; 10]; 4]) {
        let (i, j) = (interval(&self.map_longitudes, longitude), interval(&self.map_latitudes, latitude));
        let corners = [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(a, b)| &self.maps[(i + a) * MAP_ROWS + j + b]);
        ([self.map_longitudes[i], self.map_longitudes[i + 1]], [self.map_latitudes[j], self.map_latitudes[j + 1]], corners)
    }

    /// Delays for some weather, usually that from [`Self::weather`], and mapping factors.
    pub fn delay(&self, p: &Geodetic, weather: &Weather, factors: [f64; 2]) -> Delay {
        let zenith = self.zenith(p, weather);
        Delay { zenith, slant: [factors[0] * zenith[0], factors[1] * zenith[1]] }
    }

    pub(super) fn zenith(&self, p: &Geodetic, w: &Weather) -> [f64; 2] {
        let g = self.gravity(p.latitude, p.longitude, |latitude| gravity(p.altitude, latitude));
        [HYDROSTATIC * w.pressure / (DRY_MASS * g), WET * w.vapor / (DRY_MASS * g * (1.0 + w.decrease) * w.mean_temperature)]
    }

    /// The same with derivatives, next to which Orekit rounds in another way.
    pub(super) fn field_zenith<T: Scalar>(&self, p: &FieldGeodetic<T>, w: &Weather<T>) -> [T; 2] {
        let g = self.gravity(p.latitude, p.longitude, |latitude| field_gravity(p.altitude, latitude));
        [w.pressure * HYDROSTATIC / (g * DRY_MASS), w.vapor * WET / (w.mean_temperature * (w.decrease + 1.0) * g * DRY_MASS)]
    }

    /// Gravity at a place, from that at the latitudes of the grid.
    fn gravity<T: Scalar>(&self, latitude: T, longitude: T, at: impl Fn(f64) -> T) -> T {
        let (south, _, cell) = self.cell(latitude, longitude);
        let [north, south] = [south + 1, south].map(|i| at(self.latitudes[i]));
        cell.at([north, south, south, north])
    }
}

/// Factors of the hydrostatic and wet delays at zenith.
const HYDROSTATIC: f64 = 1.0e-6 * R * (76.604 * 0.01);
const WET: f64 = 1.0e-6 * R * (373900.0 * 0.01);

/// Constants of the third hydrostatic coefficient, north or south of the equator.
fn third(latitude: f64) -> [f64; 3] { if latitude >= 0.0 { [0.001, 0.005, 0.0] } else { [0.002, 0.007, PI] } }

/// Weather at some altitude in a cell, from that in its corners. Gravity balances how pressures change between them.
fn between<T: Scalar>(cell: &Cell<T>, corners: [Corner<T>; 4], altitude: T) -> Weather<T> {
    let at = |f: fn(&Corner<T>) -> T| cell.at(corners.each_ref().map(f));
    let (g, decrease, mean_temperature) = (at(|c| c.gravity), at(|c| c.decrease), at(|c| c.mean_temperature));
    Weather {
        altitude,
        pressure: at(|c| c.pressure / c.gravity) * g,
        temperature: at(|c| c.temperature),
        vapor: at(|c| c.vapor / (c.gravity * (c.decrease + 1.0) * c.mean_temperature)) * g * (decrease + 1.0) * mean_temperature,
        mean_temperature, decrease,
    }
}

/// Coefficients of the mapping factors: latitude, longitude (both in degrees) and 10 numbers in each line. The error is the number of a line.
fn maps(text: &str) -> Result<Vec<[f64; 10]>, usize> {
    let mut maps = vec![[0.0; 10]; MAP_COLUMNS * MAP_ROWS];
    let index = |x: f64, first: f64, n: usize| Some(rint((x - first) / MAP_STEP) as i32 as usize).filter(|&i| i < n);
    for (n, line) in text.lines().enumerate() {
        let read = || {
            let mut f = fields(line).map(number);
            let place = (index(f.next()??, -92.5, MAP_ROWS)?, index(f.next()??, -182.5, MAP_COLUMNS)?);
            let mut values = [0.0; 10];
            for v in &mut values { *v = 1.0e-3 * f.next()??; }
            f.next().is_none().then_some((place, values))
        };
        let ((j, i), values) = read().ok_or(n + 1)?;
        maps[i * MAP_ROWS + j] = values;
    }
    // the lines around the others repeat those next to them, or on the other side of the date line
    for i in 1..MAP_COLUMNS - 1 {
        maps[i * MAP_ROWS] = maps[i * MAP_ROWS + 1];
        maps[(i + 1) * MAP_ROWS - 1] = maps[(i + 1) * MAP_ROWS - 2];
    }
    maps.copy_within((MAP_COLUMNS - 2) * MAP_ROWS..(MAP_COLUMNS - 1) * MAP_ROWS, 0);
    maps.copy_within(MAP_ROWS..2 * MAP_ROWS, (MAP_COLUMNS - 1) * MAP_ROWS);
    Ok(maps)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The equator belongs to the north.
    #[test]
    fn the_third_harmonic_on_both_sides_of_the_equator() { assert_eq!([0.1, 0.0, -0.1].map(|latitude| third(latitude)[2]), [0.0, 0.0, PI]); }
}
