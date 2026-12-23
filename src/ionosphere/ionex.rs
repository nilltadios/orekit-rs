//! Maps of the total electron content, from IONEX files.
use super::{number, slant, Path, ToEarth};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::fast::{normalize_angle, pow, to_radians};
use crate::math::Vector3;
use crate::time::{DateTime, Epoch, Scale, Utc};

/// How the content is found between the dates of two maps.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interpolation {
    Nearest, Linear,
    /// Linear, with each map turned to follow the Sun.
    Rotated,
}

/// Maps from one or several files; where they overlap, the file added last counts.
#[derive(Clone, Debug, Default)]
pub struct Ionex { files: Vec<File> }

#[derive(Clone, Debug)]
pub(super) struct File {
    latitudes: Vec<f64>, longitudes: Vec<f64>,
    /// Radius of the Earth and height of the layer (m).
    pub(super) radius: f64, pub(super) height: f64,
    /// Whether the content is given along the line of sight.
    pub(super) slanted: bool,
    pub(super) maps: Vec<Map>,
}

/// Electron content (TECU) from the first latitude, longitude by longitude.
#[derive(Clone, Debug)]
pub(super) struct Map { pub(super) date: Epoch, pub(super) content: Vec<f64> }

/// Angular velocity of the Earth in WGS84 (rad/s).
pub(super) const TURN: f64 = 7.292115e-5;

impl Ionex {
    /// Adds the maps of a file. The error is the number of the line that cannot be used, or 0 if the file as a whole
    /// cannot. As in Orekit, the value 9999, which stands for no value, is taken as a content.
    pub fn add(&mut self, text: &str, utc: &Utc) -> Result<(), usize> {
        self.files.push(Reader::default().read(text, utc)?);
        Ok(())
    }

    /// The file and the number of the map before a date.
    pub(super) fn find(&self, date: Epoch) -> Option<(&File, usize)> {
        let within = |f: &&File| f.maps[0].date <= date && date < f.maps[f.maps.len() - 1].date;
        if let Some(f) = self.files.iter().rev().find(within) { return Some((f, f.maps.partition_point(|m| m.date <= date) - 1)); }
        // the date of the very last map also counts
        let last = |f: &File| f.maps[f.maps.len() - 1].date;
        let f = self.files.iter().rev().find(|f| f.maps.len() > 1 && last(f) == date)?;
        self.files.iter().all(|f| f.maps.len() < 2 || last(f) <= date).then_some((f, f.maps.len() - 2))
    }

    /// Delay (m) of a signal of some frequency (Hz), or NaN outside the dates of the maps.
    pub fn path_delay(&self, earth: &Ellipsoid, to_earth: &ToEarth, how: Interpolation, date: Epoch, path: &Path, frequency: f64) -> f64 {
        path.delay(|p, elevation| {
            let Some((file, before)) = self.find(date) else { return f64::NAN };
            let receiver = to_earth.position(Vector3::ZERO);
            let sight = (to_earth.position(p) - receiver).normalize();
            let Some(crossing) = at_altitude(earth, receiver, sight, file.height) else { return 0.0 };
            let content = file.content(before, how, date, crossing.delta(), crossing.alpha());
            let content = if file.slanted { content } else { content * slant(elevation, file.radius, file.height) };
            40.3e16 / (frequency * frequency) * content
        })
    }
}

/// The point at some altitude on a line of sight, if there is one.
fn at_altitude(earth: &Ellipsoid, from: Vector3, sight: Vector3, altitude: f64) -> Option<Vector3> {
    let along = Vector3::combine([1.0, 1.0e6], [from, sight]) - from;
    let norm2 = along.norm_sq();
    let direction = along.scale(1.0 / norm2.sqrt());
    let closest = Vector3::combine([1.0, -from.dot(along) / norm2], [from, along]);
    let radius = altitude + earth.radius;
    let square = radius * radius - closest.norm_sq();
    if square < 0.0 { return None; }
    let mut k = square.sqrt().copysign((from - closest).dot(direction));
    for _ in 0..100 {
        let p = Vector3::combine([1.0, k], [closest, direction]);
        let g = earth.geodetic(p);
        let missing = altitude - g.altitude;
        if missing.abs() <= 1.0e-6 { return Some(p); }
        k += missing / g.zenith().dot(direction);
    }
    None
}

impl File {
    fn content(&self, before: usize, how: Interpolation, date: Epoch, latitude: f64, longitude: f64) -> f64 {
        let Geodetic { latitude, longitude, .. } = Geodetic::normalized(latitude, longitude, 0.0);
        let maps = [&self.maps[before], &self.maps[before + 1]];
        let dt = maps.map(|m| date.since(m.date));
        let at = |i: usize, longitude: f64| self.interpolate(&maps[i].content, latitude, longitude);
        let linear = |c: [f64; 2]| (dt[0] * c[1] - dt[1] * c[0]) / (dt[0] - dt[1]);
        match how {
            Interpolation::Nearest => at(if dt[0].abs() <= dt[1].abs() { 0 } else { 1 }, longitude),
            Interpolation::Linear => linear([at(0, longitude), at(1, longitude)]),
            Interpolation::Rotated => linear([0, 1].map(|i| at(i, normalize_angle(dt[i] * TURN + longitude, 0.0)))),
        }
    }

    fn interpolate(&self, content: &[f64], x: f64, y: f64) -> f64 {
        let ([x0, x1, y0, y1], [z00, z01, z10, z11]) = self.around(content, x, y);
        let (dx0, dx1, dy0, dy1) = (x - x0, x1 - x, y - y0, y1 - y);
        (dx0 * (dy0 * z11 + dy1 * z10) + dx1 * (dy0 * z01 + dy1 * z00)) / ((x1 - x0) * (y1 - y0))
    }

    /// The lines of the grid next to a point, and the values where they cross.
    pub(super) fn around(&self, content: &[f64], x: f64, y: f64) -> ([f64; 4], [f64; 4]) {
        let interval = |grid: &[f64], v: f64| grid.partition_point(|&k| k <= v).clamp(1, grid.len() - 1) - 1;
        let (i, j, n) = (interval(&self.latitudes, x), interval(&self.longitudes, y), self.longitudes.len());
        ([self.latitudes[i], self.latitudes[i + 1], self.longitudes[j], self.longitudes[j + 1]],
         [i * n + j, i * n + j + 1, (i + 1) * n + j, (i + 1) * n + j + 1].map(|k| content[k]))
    }
}

/// What has been read of a file so far.
struct Reader {
    count: usize, exponent: i32, radius: f64, height: f64, slanted: bool,
    latitudes: Option<Vec<f64>>, longitudes: Option<Vec<f64>>,
    first: Option<Epoch>, last: Option<Epoch>,
    /// Whether the header is complete, and the map being read.
    header: bool, map: Option<(Option<Epoch>, Vec<i32>)>,
    maps: Vec<Map>,
}

impl Default for Reader {
    fn default() -> Self {
        Self { count: 1, exponent: -1, radius: f64::NAN, height: f64::NAN, slanted: false, latitudes: None, longitudes: None, first: None, last: None,
            header: false, map: None, maps: Vec::new() }
    }
}

/// A field given by its first column and its width.
fn field(line: &str, start: usize, width: usize) -> Option<&str> { line.get(start..line.len().min(start + width)).map(str::trim) }

fn real(line: &str, start: usize, width: usize) -> Option<f64> { number(field(line, start, width)?) }

fn integer(line: &str, start: usize, width: usize) -> Option<i32> { field(line, start, width)?.parse().ok() }

fn date(line: &str, utc: &Utc) -> Option<Epoch> {
    let n = |start| integer(line, start, 6);
    Some(Scale::Utc(utc).to_epoch(&DateTime::new(n(0)?, n(6)?, n(12)?, n(18)?, n(24)?, real(line, 30, 13)?)?))
}

/// The lines of a grid (rad), in increasing order.
fn axis(line: &str) -> Option<Vec<f64>> {
    let (a, b, step) = (real(line, 2, 6)?, real(line, 8, 6)?, real(line, 14, 6)?.abs());
    // at least two lines and not more than a file could fill
    if !(step >= 0.01 && (a - b).abs() >= step && a.abs() <= 360.0 && b.abs() <= 360.0) { return None; }
    let mut lines = Vec::new();
    let mut v = a.min(b);
    while v <= a.max(b) { lines.push(to_radians(v)); v += step; }
    (lines.len() == ((a - b).abs() / step) as usize + 1).then_some(lines)
}

impl Reader {
    fn read(mut self, text: &str, utc: &Utc) -> Result<File, usize> {
        for (i, line) in text.lines().enumerate() { self.line(line, utc).ok_or(i + 1)?; }
        let increasing = self.maps.windows(2).all(|w| w[0].date < w[1].date);
        if !self.header || self.map.is_some() || self.maps.is_empty() || self.maps.len() != self.count || !increasing { return Err(0); }
        let (Some(latitudes), Some(longitudes)) = (self.latitudes, self.longitudes) else { return Err(0) };
        Ok(File { latitudes, longitudes, radius: self.radius, height: self.height, slanted: self.slanted, maps: self.maps })
    }

    /// None if the line cannot be used.
    fn line(&mut self, line: &str, utc: &Utc) -> Option<()> {
        // a line of values can be longer than the place of the label
        let label = line.get(60..).map_or("", str::trim);
        match label {
            "EPOCH OF FIRST MAP" => self.first = Some(date(line, utc)?),
            "EPOCH OF LAST MAP" => self.last = Some(date(line, utc)?),
            "# OF MAPS IN FILE" => self.count = usize::try_from(integer(line, 2, 4)?).ok()?,
            "BASE RADIUS" => self.radius = real(line, 2, 6)? * 1000.0,
            "MAPPING FUNCTION" => self.slanted = field(line, 2, 4)? != "NONE",
            "EXPONENT" => self.exponent = integer(line, 4, 2)?,
            "HGT1 / HGT2 / DHGT" => if real(line, 17, 3)? == 0.0 { self.height = real(line, 3, 5)? * 1000.0; },
            "LAT1 / LAT2 / DLAT" => self.latitudes = Some(axis(line)?),
            "LON1 / LON2 / DLON" => self.longitudes = Some(axis(line)?),
            "END OF HEADER" => {
                self.latitudes.as_ref()?;
                self.longitudes.as_ref()?;
                self.first?;
                self.last?;
                self.header = true;
            }
            "START OF TEC MAP" => self.map = Some((None, Vec::new())),
            "END OF TEC MAP" => {
                let (epoch, values) = self.map.take()?;
                let map = self.finish(epoch?, &values)?;
                self.maps.push(map);
            }
            "EPOCH OF CURRENT MAP" => if let Some((epoch, _)) = &mut self.map { *epoch = Some(date(line, utc)?); },
            "INTERVAL" | "LAT/LON1/LON2/DLON/H" => {}
            _ => if let Some((_, values)) = &mut self.map {
                if line.len() % 5 != 0 { return None; }
                for start in (0..line.len()).step_by(5) { values.push(integer(line, start, 5)?); }
            },
        }
        Some(())
    }

    /// The files go from the last latitude to the first.
    fn finish(&self, date: Epoch, values: &[i32]) -> Option<Map> {
        let (rows, columns) = (self.latitudes.as_ref()?.len(), self.longitudes.as_ref()?.len());
        if values.len() != rows * columns { return None; }
        let factor = pow(10.0, self.exponent as f64);
        Some(Map { date, content: values.rchunks(columns).flatten().map(|&v| v as f64 * factor).collect() })
    }
}
