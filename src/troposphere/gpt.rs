//! Global pressure and temperature: GPT, and GPT2, GPT2w and GPT3 with their grids.
use super::tables::PRESSURE_TEMPERATURE;
use super::{bilinear, fields, legendre, Weather};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::gnss::{header::as_java, Lines};
use crate::math::fast::{cos, exp, max, normalize_angle, pow, rint, sin, sin_cos, to_radians, TWO_PI};
use crate::math::scalar::Scalar;
use crate::orbits::field::normalize_angle as field_normalize_angle;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, FieldEpoch, Scale, TimeOffset, Utc, JULIAN_YEAR};
use std::f64::consts::PI;

/// Pressure (Pa) and temperature (K) by the GPT model; `undulation` is the height of the geoid.
pub fn pressure_temperature(utc: &Utc, date: Epoch, point: &Geodetic, undulation: f64) -> [f64; 2] {
    let today = Scale::Utc(utc).to_date_time(date).date;
    let day = today.j2000_day() - Date { year: today.year - 1, month: 12, day: 31 }.j2000_day();
    let season = cos(((day + 1 - 28) as f64 / 365.25) * 2.0 * PI);
    let p = legendre::<10>(sin(point.latitude));
    let turns: [_; 10] = std::array::from_fn(|m| sin_cos(m as f64 * point.longitude));
    let height = max(point.altitude - undulation, 0.0);
    // mean and amplitude of the temperature, then of the pressure
    let mut sums = [0.0; 4];
    let orders = (0..10).flat_map(|n| (0..=n).map(move |m| (n, m)));
    for ((n, m), row) in orders.zip(&PRESSURE_TEMPERATURE) {
        let (c, s) = (p[n][m] * turns[m].1, p[n][m] * turns[m].0);
        for (sum, k) in sums.iter_mut().zip(row.as_chunks::<2>().0) { *sum += k[0] * c + k[1] * s; }
    }
    let [temperature, pressure] = [sums[0] + sums[1] * season, sums[2] + sums[3] * season];
    [pressure * pow(1.0 - height * 0.0000226, 5.225) * 100.0, temperature + -6.5e-3 * height + 273.15]
}

/// Which quantities a grid has; each version adds some.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Seasonal { Gpt2, Gpt2w, Gpt3 }

/// Quantities in a grid, in the order they are stored.
const LABELS: [&[&str]; 12] = [
    &["p:a0"], &["T:a0"], &["Q:a0"], &["dT:a0"], &["h:a0", "a_h:a0"], &["w:a0", "a_w:a0"], &["lambda:a0"], &["Tm:a0"],
    &["Gn_h:a0"], &["Ge_h:a0"], &["Gn_w:a0"], &["Ge_w:a0"],
];
const P: usize = 0;
const TEMPERATURE: usize = 1;
const Q: usize = 2;
const DT: usize = 3;
const AH: usize = 4;
const AW: usize = 5;
const LAMBDA: usize = 6;
const TM: usize = 7;
const GRADIENTS: usize = 8;

impl Seasonal { fn count(self) -> usize { match self { Self::Gpt2 => 6, Self::Gpt2w => 8, Self::Gpt3 => 12 } } }

/// What the grids give at one place and date, of numbers that may have derivatives; NaN for what the version does not have.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Climate<T = f64> {
    pub weather: Weather<T>,
    /// First coefficients of the Vienna mapping functions, hydrostatic and wet.
    pub a: [T; 2],
    /// Gradients: north and east hydrostatic, north and east wet.
    pub gradients: [T; 4],
}

impl Climate {
    pub const NAN: Self = Self {
        weather: Weather::NAN, a: [f64::NAN; 2], gradients: [f64::NAN; 4],
    };
}

#[derive(Clone, Debug)]
struct Node {
    latitude: f64, longitude: f64, undulation: f64, height: f64,
    /// Mean, then cosine and sine terms for a year and for half a year.
    models: [[f64; 5]; LABELS.len()],
}

/// A regular grid read from a file.
#[derive(Clone, Debug)]
pub struct Gpt { version: Seasonal, latitudes: Axis, longitudes: Axis, nodes: Vec<Node> }

#[derive(Clone, Copy, Debug)]
struct Axis { min: f64, step: f64, n: usize }

impl Axis {
    /// 1 milliarcsecond.
    const TOLERANCE: f64 = PI / 180.0 / 3.6e6;

    /// With an infinite step for a single line, or lines that are not numbers.
    fn new(values: impl Iterator<Item = f64> + Clone) -> Option<Self> {
        let min = values.clone().fold(f64::INFINITY, |a, b| if a.is_nan() || b.is_nan() { f64::NAN } else { a.min(b) });
        let max = values.clone().fold(f64::NEG_INFINITY, f64::max);
        let step = values.clone().map(|v| v - min).filter(|&d| d > Self::TOLERANCE).fold(f64::INFINITY, f64::min);
        let axis = Self { min, step, n: 1 + (rint((max - min) / step) as usize).min(1_000_000) };
        let irregular = |v: f64| (v - (min + axis.closest(v) as f64 * step)).abs() > Self::TOLERANCE;
        (!values.clone().any(irregular)).then_some(axis)
    }

    fn closest(&self, v: f64) -> usize { rint((v - self.min) / self.step) as usize }
    fn below(&self, v: f64) -> f64 { ((v - self.min) / self.step).floor() }
}

impl Gpt {
    /// Reads a grid. The error is the number of the line that cannot be used, or 0 if the grid is irregular or incomplete.
    pub fn parse(text: &str, version: Seasonal) -> Result<Self, usize> { Self::read(text, version, &mut Reading::strict()) }

    /// Reads a grid strictly or like Orekit, which does not mind what the first line starts with, takes the last of several columns with the same name and numbers that are not finite, and does not look
    /// at columns that this version does not have.
    pub fn read(text: &str, version: Seasonal, how: &mut Reading) -> Result<Self, usize> {
        let mut lines = Lines(text).map(|l| l.trim_matches(|c| c <= ' '));
        let columns = lines.next().and_then(|l| Columns::new(l, version, how)).ok_or(1usize)?;
        let mut read = Vec::new();
        for (i, line) in lines.enumerate().filter(|(_, l)| !l.is_empty()) { read.push(columns.node(line, i + 2, how).ok_or(i + 2)?); }
        let grid = Self::arrange(read, version).ok_or(0usize)?;
        // Orekit has no answer for a grid with a single latitude
        if grid.latitudes.n < 2 { return Err(0); }
        if grid.longitudes.n < 2 { how.at_line(0, "a grid with a single longitude")?; }
        Ok(grid)
    }

    fn arrange(read: Vec<Node>, version: Seasonal) -> Option<Self> {
        let latitudes = Axis::new(read.iter().map(|e| e.latitude))?;
        let longitudes = Axis::new(read.iter().map(|e| e.longitude))?;
        let size = latitudes.n.checked_mul(longitudes.n).filter(|&s| s <= read.len())?;
        // the last of several lines for a place counts
        let mut nodes = vec![None; size];
        for e in read { let k = latitudes.closest(e.latitude) * longitudes.n + longitudes.closest(e.longitude); nodes[k] = Some(e); }
        Some(Self { version, latitudes, longitudes, nodes: nodes.into_iter().collect::<Option<_>>()? })
    }

    /// Seconds since the start of the seasons.
    fn since_start(&self, utc: &Utc, date: Epoch) -> f64 {
        if self.version != Seasonal::Gpt3 { return date.since(Epoch::J2000); }
        let year = Scale::Utc(utc).to_date_time(date).date.year;
        date.since(Scale::Utc(utc).to_epoch(&DateTime { date: Date { year: year - 1, month: 12, day: 31 }, hour: 0, minute: 0, second: TimeOffset::ZERO }))
    }

    pub fn has_gradients(&self) -> bool { GRADIENTS < self.version.count() }

    /// `None` south of the first line of the grid, where Orekit fails. The longitude is in the range of the grid.
    fn cell(&self, latitude: f64, longitude: f64) -> Option<Cell<'_>> {
        let south = self.latitudes.below(latitude).min((self.latitudes.n - 2) as f64);
        // a grid with a longitude that is not a number has a single one
        let west = Some(self.longitudes.below(longitude)).filter(|w| !w.is_nan()).unwrap_or(0.0);
        if !(south >= 0.0 && west >= 0.0 && west < self.longitudes.n as f64) { return None; }
        let (south, west) = (south as usize, west as usize);
        let node = |i: usize, j: usize| &self.nodes[i * self.longitudes.n + j % self.longitudes.n];
        // in the order of `bilinear`, where x is the longitude
        let corners = [(0, 0), (1, 0), (0, 1), (1, 1)].map(|(i, j)| node(south + i, west + j));
        let x = [0, 1].map(|j| node(south, west + j).longitude + if west + j == self.longitudes.n { TWO_PI } else { 0.0 });
        Some(Cell { corners, x, y: [corners[0].latitude, corners[1].latitude] })
    }

    /// All NaN south of the first line of the grid, where Orekit fails.
    pub fn at(&self, utc: &Utc, date: Epoch, point: &Geodetic) -> Climate {
        let longitude = normalize_angle(point.longitude, self.nodes[0].longitude + PI);
        let Some(Cell { corners, x, y }) = self.cell(point.latitude, longitude) else { return Climate::NAN };
        let angle = (self.since_start(utc, date) / JULIAN_YEAR) * 2.0 * PI;
        let turns = [sin_cos(angle), sin_cos(2.0 * angle)];
        let count = self.version.count();
        let local = corners.map(|n| Local::new(n, count, turns, point.altitude));
        let mean = |f: &dyn Fn(&Local) -> f64| bilinear(x, y, [f(&local[0]), f(&local[1]), f(&local[2]), f(&local[3])], longitude, point.latitude);
        let value = |k: usize| if k < count { mean(&|l| l.values[k]) } else { f64::NAN };

        let pressure = mean(&|l| l.pressure * l.decay);
        let decrease = value(LAMBDA);
        let vapor = if decrease.is_nan() {
            let q = value(Q) * 0.001;
            q * pressure / (0.622 + 0.378 * q)
        } else { mean(&Local::vapor) };
        Climate {
            weather: Weather { altitude: point.altitude, pressure: pressure * 100.0, temperature: mean(&Local::temperature), vapor: vapor * 100.0,
                mean_temperature: value(TM), decrease },
            a: [value(AH) * 0.001, value(AW) * 0.001],
            gradients: std::array::from_fn(|i| if GRADIENTS < count { mean(&|l| l.values[GRADIENTS + i] * 0.00001) } else { f64::NAN }),
        }
    }

    /// The grid around a place at a date with derivatives. None south of the first line of the grid, where Orekit fails.
    pub(super) fn nearby<T: Scalar>(&self, utc: &Utc, date: &FieldEpoch<T>, point: &FieldGeodetic<T>) -> Option<Nearby<'_, T>> {
        let longitude = field_normalize_angle(point.longitude, T::from(self.nodes[0].longitude + PI));
        let cell = self.cell(point.latitude.value(), longitude.value())?;
        let angle = (date.shift + self.since_start(utc, date.date)) * (2.0 * PI / JULIAN_YEAR);
        let turns = [angle, angle * 2.0].map(|a| a.sin_cos());
        Some(Nearby { cell, count: self.version.count(), turns, point: FieldGeodetic { longitude, ..*point } })
    }

    /// See [`Self::at`]; Orekit rounds in another way next to numbers with derivatives. None south of the first line of the grid.
    pub fn field_at<T: Scalar>(&self, utc: &Utc, date: &FieldEpoch<T>, point: &FieldGeodetic<T>) -> Option<Climate<T>> {
        let near = self.nearby(utc, date, point)?;
        Some(Climate { weather: near.weather(), a: near.coefficients(), gradients: near.gradients().unwrap_or([T::from(f64::NAN); 4]) })
    }
}

/// The four nodes around a place at one date, with derivatives.
pub(super) struct Nearby<'a, T> {
    cell: Cell<'a>, count: usize,
    /// Sine and cosine of the angle for a year and for half a year.
    turns: [(T, T); 2],
    point: FieldGeodetic<T>,
}

impl<T: Scalar> Nearby<'_, T> {
    fn mean(&self, z: [T; 4]) -> T {
        let ([z00, z01, z10, z11], [x0, x1], [y0, y1]) = (z, self.cell.x, self.cell.y);
        let (dx0, dx1) = (self.point.longitude - x0, self.point.longitude - x1);
        let (dy0, dy1) = (self.point.latitude - y0, self.point.latitude - y1);
        ((dy0 * z11 - dy1 * z10) * dx0 - (dy0 * z01 - dy1 * z00) * dx1) / T::from((x1 - x0) * (y1 - y0))
    }

    fn at_node(&self, node: &Node, k: usize) -> T {
        let ([(s1, c1), (s2, c2)], m) = (self.turns, &node.models[k]);
        c1 * m[1] + s1 * m[2] + c2 * m[3] + s2 * m[4] + m[0]
    }

    /// A quantity, if the version has it.
    fn value(&self, k: usize) -> Option<T> { (k < self.count).then(|| self.mean(self.cell.corners.map(|n| self.at_node(n, k)))) }

    pub fn weather(&self) -> Weather<T> {
        let local = self.cell.corners.map(|n| FieldLocal::new(|k| self.at_node(n, k), n.undulation + n.height, self.point.altitude));
        let pressure = self.mean(local.each_ref().map(|l| l.factor.exp() * l.pressure));
        let decrease = self.value(LAMBDA);
        let vapor = if decrease.is_some() {
            let corners = self.cell.corners;
            self.mean(std::array::from_fn(|i| local[i].vapor(self.at_node(corners[i], LAMBDA))))
        } else {
            let q = self.mean(self.cell.corners.map(|n| self.at_node(n, Q))) * 0.001;
            q * pressure / (q * 0.378 + 0.622)
        };
        let none = T::from(f64::NAN);
        Weather {
            altitude: self.point.altitude, pressure: pressure * 100.0, temperature: self.mean(local.map(|l| l.temperature)), vapor: vapor * 100.0,
            mean_temperature: self.value(TM).unwrap_or(none), decrease: decrease.unwrap_or(none),
        }
    }

    /// First coefficients of the Vienna mapping functions, hydrostatic and wet, which all versions have.
    pub fn coefficients(&self) -> [T; 2] { [AH, AW].map(|k| self.mean(self.cell.corners.map(|n| self.at_node(n, k))) * 0.001) }

    /// Horizontal gradients, north and east hydrostatic, north and east wet.
    pub fn gradients(&self) -> Option<[T; 4]> {
        let [nh, eh, nw, ew] = std::array::from_fn(|i| self.value(GRADIENTS + i).map(|g| g * 0.00001));
        Some([nh?, eh?, nw?, ew?])
    }
}

/// Weather at a node of the grid at one date with derivatives, for one altitude.
struct FieldLocal<T> {
    /// Pressure at the node (hPa), the exponent by which it decays up to the altitude, and the temperature there.
    pressure: T, factor: T, temperature: T,
    /// Specific humidity.
    humidity: T,
}

impl<T: Scalar> FieldLocal<T> {
    fn new(model: impl Fn(usize) -> T, ground: f64, altitude: T) -> Self {
        let height = altitude - ground;
        let (temperature, humidity) = (model(TEMPERATURE), model(Q) * 0.001);
        let factor = -height * (9.80665 * 28.965e-3 / 8.3143) / (temperature * (humidity * 0.6077 + 1.0));
        Self { pressure: model(P) * 0.01, factor, temperature: temperature + model(DT) * 0.001 * height, humidity }
    }

    fn vapor(&self, decrease: T) -> T {
        (self.factor * (decrease + 1.0)).exp() * (self.pressure * self.humidity / (self.humidity * 0.378 + 0.622))
    }
}

/// The nodes around a place, and the longitudes and latitudes between which it is.
struct Cell<'a> { corners: [&'a Node; 4], x: [f64; 2], y: [f64; 2] }

/// A node of the grid at one date, for one altitude.
struct Local {
    values: [f64; LABELS.len()],
    /// Height above the node (m).
    height: f64,
    /// Pressure at the node (hPa), and how it decays up to the height: exponent and factor.
    pressure: f64, factor: f64, decay: f64,
}

impl Local {
    #[inline]
    fn new(node: &Node, count: usize, [(s1, c1), (s2, c2)]: [(f64, f64); 2], altitude: f64) -> Self {
        let mut values = [f64::NAN; LABELS.len()];
        for (v, m) in values.iter_mut().zip(&node.models).take(count) { *v = m[0] + m[1] * c1 + m[2] * s1 + m[3] * c2 + m[4] * s2; }
        let height = altitude - node.undulation - node.height;
        let virtual_temperature = values[TEMPERATURE] * (1.0 + 0.6077 * (values[Q] * 0.001));
        let factor = -height * 9.80665 * 28.965e-3 / (8.3143 * virtual_temperature);
        Self { values, height, pressure: values[P] * 0.01, factor, decay: exp(factor) }
    }

    fn temperature(&self) -> f64 { self.values[TEMPERATURE] + self.values[DT] * 0.001 * self.height }

    fn vapor(&self) -> f64 {
        let q = self.values[Q] * 0.001;
        q * self.pressure / (0.622 + 0.378 * q) * exp(self.factor * (1.0 + self.values[LAMBDA]))
    }
}

/// Where the quantities are in a line.
struct Columns { count: usize, latitude: usize, longitude: usize, undulation: usize, height: usize, models: Vec<usize> }

impl Columns {
    fn new(header: &str, version: Seasonal, how: &mut Reading) -> Option<Self> {
        let mut rest = header.chars();
        if rest.next()? != '%' { how.at_line(1, "the first line does not start with %").ok()?; }
        let names: Vec<_> = fields(rest.as_str()).collect();
        let (mut latitude, mut longitude, mut undulation, mut height, mut models) = (None, None, None, None, vec![None; version.count()]);
        // the name that has to be next
        let mut next = Some("lat");
        for (i, &name) in names.iter().enumerate() {
            if next.is_some_and(|n| n != name) { return None; }
            let model = LABELS[..version.count()].iter().position(|l| l.contains(&name));
            let (place, after) = match name {
                "lat" => (Some(&mut latitude), Some("lon")),
                "lon" => (Some(&mut longitude), None),
                "undu" => (Some(&mut undulation), Some("Hs")),
                "Hs" => (Some(&mut height), None),
                "A1" => (None, Some("B1")),
                "B1" => (None, Some("A2")),
                "A2" => (None, Some("B2")),
                "B2" => (None, None),
                // a name that is not known is left out
                _ => (model.map(|k| &mut models[k]), model.map(|_| "A1").or(next)),
            };
            if place.is_some_and(|p| p.replace(i).is_some()) { how.at_line(1, "a column is there twice, and the last one counts").ok()?; }
            next = after;
        }
        Some(Self { count: names.len(), latitude: latitude?, longitude: longitude?, undulation: undulation?, height: height?, models: models.into_iter().collect::<Option<_>>()? })
    }

    fn node(&self, line: &str, n: usize, how: &mut Reading) -> Option<Node> {
        let v: Vec<Option<f64>> = fields(line).map(as_java).collect();
        if v.len() != self.count { return None; }
        let mut models = [[f64::NAN; 5]; LABELS.len()];
        for (m, &i) in models.iter_mut().zip(&self.models) { for (k, m) in m.iter_mut().enumerate() { *m = (*v.get(i + k)?)?; } }
        let node = Node { latitude: to_radians(v[self.latitude]?), longitude: to_radians(v[self.longitude]?), undulation: v[self.undulation]?, height: v[self.height]?, models };
        if node.latitude.is_infinite() || node.longitude.is_infinite() { how.refuse(n as u32, "a place at infinity"); return None; }
        if v.iter().any(Option::is_none) { how.at_line(n, "a number that is not one, in a column that is not used").ok()?; }
        how.finite(n, v.iter().flatten().copied().find(|x| !x.is_finite()).or(Some(0.0)))?;
        Some(node)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Orekit refuses a grid with a single latitude, but not one with two.
    #[test]
    fn grids_with_few_latitudes() {
        let models: String = ["p", "T", "Q", "dT"].iter().map(|m| format!(" {m}:a0 A1 B1 A2 B2")).collect();
        let text = |latitudes: &[f64]| {
            let mut text = format!("% lat lon{models} undu Hs a_h:a0 A1 B1 A2 B2 a_w:a0 A1 B1 A2 B2\n");
            for latitude in latitudes { for longitude in [0.0, 180.0] { text += &format!("{latitude} {longitude}{} 1.0 2.0{}\n", " 1.5".repeat(20), " 0.5".repeat(10)); } }
            text
        };
        assert_eq!(Gpt::parse(&text(&[45.0, -45.0]), Seasonal::Gpt2).map(|g| (g.latitudes.n, g.longitudes.n)).ok(), Some((2, 2)));
        assert_eq!(Gpt::parse(&text(&[45.0]), Seasonal::Gpt2).err(), Some(0));
    }
}
