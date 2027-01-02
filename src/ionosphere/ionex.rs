//! Maps of the total electron content, from IONEX files.
use super::{slant, Path, ToEarth};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::gnss::{header::{as_java, plain, FileScale}, Lines};
use crate::math::fast::{normalize_angle, pow, to_radians};
use crate::math::Vector3;
use crate::reading::Reading;
use crate::time::{Epoch, Timeline, Utc};

/// How the content is found between the dates of two maps.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interpolation {
    Nearest, Linear,
    /// Linear, with each map turned to follow the Sun.
    Rotated,
}

/// Maps from one or several files; where they overlap, the file added last counts.
#[derive(Clone, Debug)]
pub struct Ionex {
    files: Vec<File>,
    /// The file and the number of the first of the two maps between which a date is.
    pairs: Timeline<Option<(usize, usize)>>,
    /// Whether the dates of `pairs` are in order. If not, Orekit's answers depend on the ones before, and these here are the first ones after reading.
    ordered: bool,
    /// The last complete one; Orekit uses it also for later files without one.
    header: Option<Header>,
}

impl Default for Ionex { fn default() -> Self { Self { files: Vec::new(), pairs: Timeline::always(None), ordered: true, header: None } } }

#[derive(Clone, Copy, Debug)]
struct Header { count: i32, radius: f64, height: f64, slanted: bool }

#[derive(Clone, Debug)]
pub(super) struct File {
    /// Latitudes and longitudes, which may change within a damaged file.
    grids: Vec<[Vec<f64>; 2]>,
    /// Radius of the Earth and height of the layer (m).
    pub(super) radius: f64, pub(super) height: f64,
    /// Whether the content is given along the line of sight.
    pub(super) slanted: bool,
    pub(super) maps: Vec<Map>,
}

/// Electron content (TECU) from the first latitude, longitude by longitude.
#[derive(Clone, Debug)]
pub(super) struct Map { pub(super) date: Epoch, grid: usize, pub(super) content: Vec<f64> }

/// Angular velocity of the Earth in WGS84 (rad/s).
pub(super) const TURN: f64 = 7.292115e-5;

impl Ionex {
    /// Adds the maps of a file. The error is the number of the line that cannot be used, or 0 if the file as a whole
    /// cannot. As in Orekit, the value 9999, which stands for no value, is taken as a content.
    pub fn add(&mut self, text: &str, utc: &Utc) -> Result<(), usize> { self.read(text, utc, &mut Reading::strict()) }

    /// Adds the maps of a file, strictly or like Orekit, which reads a file without the end of a header with that of the file before, goes on in a map if another one starts in it, takes as many of the
    /// first values as a map has places, maps in any order and grids with lines of any order of size, adds a line at 0 to a grid that ends too early, and says nothing about a file with less than two maps.
    pub fn read(&mut self, text: &str, utc: &Utc, how: &mut Reading) -> Result<(), usize> {
        let mut reader = Reader { header: None, exponent: -1, radius: f64::NAN, height: f64::NAN, count: 1, slanted: false, grid: [None, None], ends: [None; 2], map: None, values: Vec::new(), most: text.len(),
            maps: Vec::new(), grids: Vec::new() };
        let mut read = Ok(());
        for (i, line) in Lines(&plain(text)).enumerate() {
            how.at(i + 1);
            read = reader.line(line, utc, how).ok_or(i + 1);
            if read.is_err() { break; }
        }
        // for the files after this one, even if it is an error
        let complete = reader.header.is_some();
        self.header = reader.header.or(self.header);
        read?;
        let unfinished = reader.map.is_some();
        let mut note = |bad: bool, what: &'static str| if bad { how.at_line(0, what) } else { Ok(()) };
        note(!complete, "a file without the end of its header, which has that of the file before")?;
        let header = self.header.ok_or(0usize)?;
        let maps = reader.maps;
        if i32::try_from(maps.len()) != Ok(header.count) { return Err(0); }
        note(unfinished, "the file ends within a map")?;
        note(maps.is_empty(), "a file without maps")?;
        let mut dated = Vec::with_capacity(maps.len());
        // Orekit needs the date of a map only next to another one
        if maps.len() > 1 { for m in maps { dated.push(Map { date: m.0.ok_or(0usize)?, grid: m.1, content: m.2 }); } } else { note(maps.iter().any(|m| m.0.is_none()), "a map without a date")?; }
        note(dated.windows(2).any(|w| w[0].date >= w[1].date), "maps that are not in the order of their dates")?;
        for (i, w) in dated.windows(2).enumerate() { self.pairs.between(w[0].date, w[1].date, Some((self.files.len(), i))); }
        self.ordered = self.pairs.spans().is_sorted_by_key(|s| s.0);
        self.files.push(File { grids: reader.grids, radius: header.radius, height: header.height, slanted: header.slanted, maps: dated });
        Ok(())
    }

    /// The file and the number of the map before a date.
    pub(super) fn find(&self, date: Epoch) -> Option<(&File, usize)> {
        let spans = self.pairs.spans();
        let i = if self.ordered { spans.partition_point(|s| s.0 <= date).saturating_sub(1) } else {
            let mut i = self.pairs.place();
            while i > 0 && spans[i].0 > date { i -= 1; }
            while i + 1 < spans.len() && spans[i + 1].0 <= date { i += 1; }
            i
        };
        // the date of the very last map also counts
        let last = || if let [.., (_, pair), (end, _)] = spans && *end == date { *pair } else { None };
        spans[i].1.or_else(last).map(|(file, map)| (&self.files[file], map))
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
        let at = |i: usize, longitude: f64| self.interpolate(maps[i], latitude, longitude);
        let linear = |c: [f64; 2]| (dt[0] * c[1] - dt[1] * c[0]) / (dt[0] - dt[1]);
        match how {
            Interpolation::Nearest => at(if dt[0].abs() <= dt[1].abs() { 0 } else { 1 }, longitude),
            Interpolation::Linear => linear([at(0, longitude), at(1, longitude)]),
            Interpolation::Rotated => linear([0, 1].map(|i| at(i, normalize_angle(dt[i] * TURN + longitude, 0.0)))),
        }
    }

    fn interpolate(&self, map: &Map, x: f64, y: f64) -> f64 {
        let ([x0, x1, y0, y1], [z00, z01, z10, z11]) = self.around(map, x, y);
        let (dx0, dx1, dy0, dy1) = (x - x0, x1 - x, y - y0, y1 - y);
        (dx0 * (dy0 * z11 + dy1 * z10) + dx1 * (dy0 * z01 + dy1 * z00)) / ((x1 - x0) * (y1 - y0))
    }

    /// The lines of the grid next to a point, and the values where they cross.
    pub(super) fn around(&self, map: &Map, x: f64, y: f64) -> ([f64; 4], [f64; 4]) {
        let interval = |grid: &[f64], v: f64| grid.partition_point(|&k| k <= v).clamp(1, grid.len() - 1) - 1;
        let [latitudes, longitudes] = &self.grids[map.grid];
        let (i, j, n) = (interval(latitudes, x), interval(longitudes, y), longitudes.len());
        ([latitudes[i], latitudes[i + 1], longitudes[j], longitudes[j + 1]],
         [i * n + j, i * n + j + 1, (i + 1) * n + j, (i + 1) * n + j + 1].map(|k| map.content[k]))
    }
}

/// What has been read of a file so far.
struct Reader {
    count: i32, exponent: i32, radius: f64, height: f64, slanted: bool,
    grid: [Option<Vec<f64>>; 2],
    /// Dates of the first and the last map.
    ends: [Option<Epoch>; 2],
    header: Option<Header>,
    /// The map being read, by its date.
    map: Option<Option<Epoch>>,
    values: Vec<i32>,
    /// More lines of a grid than the file can fill.
    most: usize,
    maps: Vec<(Option<Epoch>, usize, Vec<f64>)>, grids: Vec<[Vec<f64>; 2]>,
}

/// A field given by its first column and its width.
fn field(line: &str, start: usize, width: usize) -> Option<&str> { line.get(start..line.len().min(start + width)).map(|s| s.trim_matches(|c| c <= ' ')) }

fn real(line: &str, start: usize, width: usize) -> Option<f64> { as_java(field(line, start, width)?) }

fn integer(line: &str, start: usize, width: usize) -> Option<i32> { field(line, start, width)?.parse().ok() }

fn date(line: &str, utc: &Utc) -> Option<Epoch> {
    let n = |start| integer(line, start, 6);
    FileScale::Utc(utc).calendar([n(0)?, n(6)?, n(12)?, n(18)?, n(24)?], real(line, 30, 13)?)
}

/// The lines of a grid (rad), in increasing order.
fn axis(line: &str, most: usize, how: &mut Reading) -> Option<Vec<f64>> {
    let (a, b, step) = (real(line, 2, 6)?, real(line, 8, 6)?, real(line, 14, 6)?.abs());
    // at least two lines and not more than a file could fill
    let regular = step >= 0.01 && (a - b).abs() >= step && a.abs() <= 360.0 && b.abs() <= 360.0;
    if !regular { how.here("a range that is not one of a grid").ok()?; }
    let count = ((a - b).abs() / step) as i32;
    let count = count.checked_add(1)? as usize;
    let mut lines = Vec::new();
    let mut v = a.min(b);
    while v <= a.max(b) && lines.len() <= count.min(most) { lines.push(to_radians(v)); v += step; }
    if lines.len() > count { return None; }
    if lines.len() < count.min(most) {
        how.here("a grid that ends before its last line, which is at 0 then").ok()?;
        lines.resize(count.min(most), 0.0);
    }
    Some(lines)
}

impl Reader {
    /// None if the line cannot be used.
    fn line(&mut self, line: &str, utc: &Utc, how: &mut Reading) -> Option<()> {
        // a line of values can be longer than the place of the label
        match line.get(60..).filter(|l| !l.is_empty()).map_or("", |l| l.trim_matches(|c| c <= ' ')) {
            "EPOCH OF FIRST MAP" => self.ends[0] = Some(date(line, utc)?),
            "EPOCH OF LAST MAP" => self.ends[1] = Some(date(line, utc)?),
            "# OF MAPS IN FILE" => self.count = integer(line, 2, 4)?,
            "BASE RADIUS" => self.radius = how.finite(how.line() as usize, real(line, 2, 6))? * 1000.0,
            "MAPPING FUNCTION" => self.slanted = field(line, 2, 4)? != "NONE",
            "EXPONENT" => self.exponent = integer(line, 4, 2)?,
            "HGT1 / HGT2 / DHGT" => if real(line, 17, 3)? == 0.0 { self.height = how.finite(how.line() as usize, real(line, 3, 5))? * 1000.0; },
            "LAT1 / LAT2 / DLAT" => self.grid[0] = Some(axis(line, self.most, how)?),
            "LON1 / LON2 / DLON" => self.grid[1] = Some(axis(line, self.most, how)?),
            "END OF HEADER" => {
                if self.grid.iter().any(Option::is_none) || self.ends.iter().any(Option::is_none) { return None; }
                self.header = Some(Header { count: self.count, radius: self.radius, height: self.height, slanted: self.slanted });
            }
            "START OF TEC MAP" => if self.map.is_none() { self.map = Some(None); } else { how.here("a map starts within another one, which goes on").ok()?; },
            "END OF TEC MAP" => self.finish(how)?,
            "INTERVAL" => {}
            _ => if let Some(epoch) = &mut self.map {
                if line.len() > 60 {
                    if line.ends_with("EPOCH OF CURRENT MAP") {
                        let start = date(line, utc)?;
                        if start.0.is_nan() { how.refuse(how.line(), "a map without a number for its seconds"); return None; }
                        *epoch = Some(start);
                        return Some(());
                    }
                    if line.ends_with("LAT/LON1/LON2/DLON/H") || line.ends_with("END OF TEC MAP") { return Some(()); }
                }
                for start in (0..line.len()).step_by(5) { self.values.push(line.get(start..start + 5)?.trim_matches(|c| c <= ' ').parse().ok()?); }
            },
        }
        Some(())
    }

    /// The files go from the last latitude to the first.
    fn finish(&mut self, how: &mut Reading) -> Option<()> {
        let (epoch, values) = (self.map.take().flatten(), std::mem::take(&mut self.values));
        let [Some(latitudes), Some(longitudes)] = &self.grid else { return None };
        let size = latitudes.len().checked_mul(longitudes.len()).filter(|&s| s <= values.len())?;
        if [latitudes, longitudes].iter().any(|g| g.len() < 2 || g.windows(2).any(|w| w[1] <= w[0])) { return None; }
        if size < values.len() { how.here("a map with more values than its grid has, which do not count").ok()?; }
        if self.grids.last().is_none_or(|g| g[0] != *latitudes || g[1] != *longitudes) { self.grids.push([latitudes.clone(), longitudes.clone()]); }
        let factor = pow(10.0, self.exponent as f64);
        let content = values[..size].rchunks(longitudes.len()).flatten().map(|&v| v as f64 * factor).collect();
        self.maps.push((epoch, self.grids.len() - 1, content));
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns_of_a_date() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let of = |line: &str| date(line, &utc).unwrap();
        assert_eq!(of("  2019    12    31    23    59    58").shifted(2.0), of("  2020     1     1     0     0     0"));
        assert_eq!(of("  2019    11    30     1     1     1").shifted(86400.0), of("  2019    12     1     1     1     1"));
    }

    /// Each number has six places, which it may fill.
    #[test]
    fn dates_without_blanks() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let wanted = date("  2003     2    15     0     0     0", &utc);
        assert!(wanted.is_some());
        assert_eq!(date("002003000002000015000000000000000000", &utc), wanted);
    }
}
