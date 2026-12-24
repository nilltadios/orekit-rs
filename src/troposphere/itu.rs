//! Troposphere by ITU-R P.834: weather, mapping factors and delays from grids of the whole Earth. Places have latitudes up to
//! pi/2 and longitudes up to pi in size.
use super::mapping::fraction;
use super::{bilinear, day_of_year, fields, interval, number, over, Delay, Weather, G};
use crate::ellipsoid::Geodetic;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{cos, exp, log, pow, rint, sin, sin_cos, to_radians, TWO_PI};
use crate::math::gradient::Real;
use crate::math::vector::linear_combination;
use crate::time::{Epoch, Utc, JULIAN_DAY, JULIAN_YEAR};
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

/// A place within a cell of the grid.
struct Cell { south: f64, west: f64 }

impl Cell {
    /// From the values in the north-west, south-west, south-east and north-east.
    fn at(&self, [nw, sw, se, ne]: [f64; 4]) -> f64 {
        let size = to_radians(STEP);
        let (north, east) = (size - self.south, size - self.west);
        (self.south * (self.west * ne + east * nw) + north * (self.west * se + east * sw)) / (size * size)
    }
}

/// Weather in a corner of a cell, at the altitude of the place, and gravity there.
struct Corner { pressure: f64, vapor: f64, temperature: f64, mean_temperature: f64, decrease: f64, gravity: f64 }

/// Whether to round as Orekit does next to numbers with derivatives.
const DIFFERENTIABLE: bool = true;
const PLAIN: bool = false;

fn divide<const D: bool>(a: f64, b: f64) -> f64 { if D { over(a, b) } else { a / b } }
fn power<const D: bool>(x: f64, y: f64) -> f64 { if D { exp(log(x) * y) } else { pow(x, y) } }

fn gravity<const D: bool>(altitude: f64, latitude: f64) -> f64 {
    let (above, turning) = (-(0.00028 * 0.001) * altitude, 0.00266 * cos(2.0 * latitude));
    (if D { above + (1.0 - turning) } else { above + 1.0 - turning }) * 9.784
}

fn corner<const D: bool>(node: &Node, latitude: f64, second: f64, altitude: f64) -> Corner {
    const DRY: f64 = R / DRY_MASS;
    let omega = TWO_PI / JULIAN_YEAR;
    let [pressure, vapor, tm, decrease, lapse] = from_fn(|k| node[3 * k] - node[3 * k + 1] * cos(omega * (second - node[3 * k + 2])));
    let reference = node[15];
    let surface = 9.806 * (1.0 - 0.002637 * cos(2.0 * latitude) - 0.00031 * 0.001 * reference);
    let ratio = (decrease + 1.0) * surface / DRY;
    let alpha = 0.5 * (ratio - (ratio * (ratio - 4.0 * lapse)).sqrt());
    let temperature = divide::<D>(tm, 1.0 - divide::<D>(alpha, ratio));
    let high = pressure * power::<D>(1.0 - divide::<D>(alpha * (altitude - reference), temperature), divide::<D>(surface, alpha * DRY));
    Corner {
        pressure: high, vapor: vapor * power::<D>(divide::<D>(high, pressure), decrease + 1.0), temperature, mean_temperature: tm - lapse * (altitude - reference), decrease,
        gravity: gravity::<D>(altitude, latitude),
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

    fn cell(&self, p: &Geodetic) -> (usize, usize, Cell) {
        let (south, west) = (interval(&self.latitudes, p.latitude), interval(&self.longitudes, p.longitude));
        (south, west, Cell { south: p.latitude - self.latitudes[south], west: p.longitude - self.longitudes[west] })
    }

    pub fn weather(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> Weather { self.rounded_weather::<PLAIN>(utc, date, p) }

    /// The same, rounded as Orekit does next to numbers with derivatives.
    pub(super) fn differentiable_weather(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> Weather { self.rounded_weather::<DIFFERENTIABLE>(utc, date, p) }

    fn rounded_weather<const D: bool>(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> Weather {
        let second = day_of_year(utc, date) * JULIAN_DAY;
        let (south, west, cell) = self.cell(p);
        let corners = [(1, 0), (0, 0), (0, 1), (1, 1)].map(|(i, j)| corner::<D>(&self.nodes[(south + i) * COLUMNS + west + j], self.latitudes[south + i], second, p.altitude));
        let at = |f: fn(&Corner) -> f64| cell.at(corners.each_ref().map(f));
        let (g, decrease, mean_temperature) = (at(|c| c.gravity), at(|c| c.decrease), at(|c| c.mean_temperature));
        Weather {
            altitude: p.altitude,
            pressure: at(|c| divide::<D>(c.pressure, c.gravity)) * g,
            temperature: at(|c| c.temperature),
            vapor: at(|c| divide::<D>(c.vapor, c.gravity * (c.decrease + 1.0) * c.mean_temperature)) * g * (decrease + 1.0) * mean_temperature,
            mean_temperature, decrease,
        }
    }

    /// Hydrostatic and wet mapping factors.
    pub fn factors(&self, utc: &Utc, date: Epoch, p: &Geodetic, elevation: f64) -> [f64; 2] {
        let [[ah, _, c], [aw, ..]] = self.coefficients::<PLAIN>(utc, date, p);
        let sine = sin(elevation);
        [fraction([ah, 0.0029, c], sine), fraction([aw, 0.00146, 0.04391], sine)]
    }

    pub(super) fn factors_with_derivatives(&self, utc: &Utc, date: Epoch, p: &Geodetic, elevation: G) -> [G; 2] {
        let [[ah, bh, c], [aw, bw, cw]] = self.coefficients::<DIFFERENTIABLE>(utc, date, p);
        let sine = elevation.sin_cos().0;
        let below = |a: f64, b: f64, c: f64| (((sine + <G as Real>::constant(c)).inverse() * b + sine).inverse() * a) + sine;
        [G::constant(1.0 / (1.0 / (c + 1.0) * bh + 1.0) * ah + 1.0) / below(ah, bh, c), G::constant(aw / (1.0 + bw / (1.0 + cw)) + 1.0) / below(aw, bw, cw)]
    }

    /// Coefficients of the continued fractions, hydrostatic and wet.
    fn coefficients<const D: bool>(&self, utc: &Utc, date: Epoch, p: &Geodetic) -> [[f64; 3]; 2] {
        let day = day_of_year(utc, date);
        let [c1, c2, phase] = if p.latitude >= 0.0 { [0.001, 0.005, 0.0] } else { [0.002, 0.007, PI] };
        let angle = |days: f64| if D { days * (TWO_PI / 365.25) } else { TWO_PI * days / 365.25 };
        let season = cos(angle(day - 28.0) + phase);
        let c = 0.062 + ((if D { (season + 1.0) * (c2 * 0.5) } else { (season + 1.0) * c2 * 0.5 }) + c1) * (1.0 - cos(p.latitude));
        let (s, k) = sin_cos(angle(day));
        let (s2, k2) = (2.0 * s * k, linear_combination([k, -s], [k, s]));

        let (i, j) = (interval(&self.map_longitudes, p.longitude), interval(&self.map_latitudes, p.latitude));
        let corners = [(0, 0), (0, 1), (1, 0), (1, 1)].map(|(a, b)| &self.maps[(i + a) * MAP_ROWS + j + b]);
        let (x, y) = ([self.map_longitudes[i], self.map_longitudes[i + 1]], [self.map_latitudes[j], self.map_latitudes[j + 1]]);
        let at = |n: usize| bilinear(x, y, corners.map(|m| m[n]), p.longitude, p.latitude);
        let a = |n: usize| at(n) + at(n + 1) * k + at(n + 2) * s + at(n + 3) * k2 + at(n + 4) * s2;
        [[a(0), 0.0029, c], [a(5), 0.00146, 0.04391]]
    }

    /// Delays for some weather, usually that from [`Self::weather`], and mapping factors.
    pub fn delay(&self, p: &Geodetic, weather: &Weather, factors: [f64; 2]) -> Delay {
        let zenith = self.zenith(p, weather);
        Delay { zenith, slant: [factors[0] * zenith[0], factors[1] * zenith[1]] }
    }

    pub(super) fn zenith(&self, p: &Geodetic, w: &Weather) -> [f64; 2] {
        let g = self.gravity::<PLAIN>(p);
        [1.0e-6 * R * (76.604 * 0.01) * w.pressure / (DRY_MASS * g), 1.0e-6 * R * (373900.0 * 0.01) * w.vapor / (DRY_MASS * g * (1.0 + w.decrease) * w.mean_temperature)]
    }

    /// The same, rounded as Orekit does next to numbers with derivatives.
    pub(super) fn differentiable_zenith(&self, p: &Geodetic, w: &Weather) -> [f64; 2] {
        let g = self.gravity::<DIFFERENTIABLE>(p);
        [over(w.pressure * (1.0e-6 * R * (76.604 * 0.01)), g * DRY_MASS), over(w.vapor * (1.0e-6 * R * (373900.0 * 0.01)), w.mean_temperature * (w.decrease + 1.0) * g * DRY_MASS)]
    }

    fn gravity<const D: bool>(&self, p: &Geodetic) -> f64 {
        let (south, _, cell) = self.cell(p);
        let [north, south] = [south + 1, south].map(|i| gravity::<D>(p.altitude, self.latitudes[i]));
        cell.at([north, south, south, north])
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
