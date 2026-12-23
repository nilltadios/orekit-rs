//! SINEX files: station coordinates and what belongs to them, and signal biases.
//!
//! Follows Orekit's reader in what it accepts and in every value. Unlike Orekit it keeps every solution, eccentricity and antenna of a
//! station, with the time each is for. Orekit keeps the last position and velocity only, and gives eccentricities and antennas also
//! in the time before they are valid (finding F69). Its dates are kept, which are wrong by a second after a leap second in the middle of a
//! year (finding F67).
//!
//! These files are refused, although Orekit reads them, because data would be lost or made up without a message: those that end within a
//! block or without a last line, positions, velocities and other groups of values that are not complete, values that mix stations, times
//! that end before they start, blocks named with special characters, and units other than metres and those needed for angles and time.
use super::header::{as_java, letter, FileScale, Row};
use super::{Lines, Records, SatId};
use crate::math::fast::to_radians;
use crate::time::{Date, DateTime, Epoch, TimeOffset, Utc};
use std::collections::HashMap;

const DAY: f64 = 86400.0;
const YEAR: f64 = 31557600.0;
const SPEED_OF_LIGHT: f64 = 299792458.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Span { pub from: Epoch, pub until: Epoch }

/// The entry for a date, the last one in the file if there are several. Ends are in whole seconds, so what a station has holds through the
/// second of its end (a day ends at 86399).
fn find<T>(entries: &[T], date: Epoch, span: impl Fn(&T) -> Span) -> Option<usize> {
    entries.iter().rposition(|e| { let Span { from, until } = span(e); from <= date && (date < until || date < until.shifted(1.0)) })
}

/// Position (m) and velocity (m/s) of a station, of which one may be missing.
#[derive(Clone, Debug)]
pub struct Solution { pub point: String, pub number: String, pub epoch: Epoch, pub position: Option<[f64; 3]>, pub velocity: Option<[f64; 3]> }

/// From the marker to the antenna (m), in the directions up, north and east or along the axes x, y and z.
#[derive(Clone, Debug)]
pub struct Eccentricity { pub span: Span, pub local: bool, pub offset: [f64; 3] }

/// Antenna of a station, with the phase center for each signal (up, north and east, m).
#[derive(Clone, Debug)]
pub struct SiteAntenna { pub span: Span, pub name: String, pub radome: String, pub serial: String, pub centers: Vec<(&'static str, [f64; 3])> }

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Axis { East, North, Up }

/// Motion after an earthquake: `amplitude` (m) times ln(1 + t / `relaxation`), or times 1 - exp(-t / `relaxation`), with t in seconds.
/// Those of all earthquakes add up; Orekit applies only those of the last one (finding F68).
#[derive(Clone, Debug)]
pub struct PostSeismic { pub axis: Axis, pub logarithmic: bool, pub date: Epoch, pub amplitude: f64, pub relaxation: f64 }

#[derive(Clone, Debug, Default)]
pub struct Station {
    pub code: String,
    /// Names of its points and their DOMES numbers.
    pub points: Vec<[String; 2]>,
    pub solutions: Vec<Solution>,
    /// When the solutions are valid, by the names of point and solution.
    pub epochs: Vec<([String; 2], Span)>,
    pub eccentricities: Vec<Eccentricity>,
    pub antennas: Vec<SiteAntenna>,
    pub post_seismic: Vec<PostSeismic>,
}

impl Station {
    /// The last position in the file and its date, which is what Orekit gives.
    pub fn position(&self) -> Option<(Epoch, [f64; 3])> { self.solutions.iter().rev().find_map(|s| Some((s.epoch, s.position?))) }
    pub fn velocity(&self) -> Option<[f64; 3]> { self.solutions.iter().rev().find_map(|s| s.velocity) }
    pub fn eccentricity(&self, date: Epoch) -> Option<&Eccentricity> { Some(&self.eccentricities[find(&self.eccentricities, date, |e| e.span)?]) }
    pub fn antenna(&self, date: Epoch) -> Option<&SiteAntenna> { Some(&self.antennas[find(&self.antennas, date, |a| a.span)?]) }
}

/// Phase center of a satellite (m), along its axes x, y and z. The number is that of the space vehicle, not the PRN (finding F70).
#[derive(Clone, Debug)]
pub struct SatelliteCenter { pub vehicle: SatId, pub signal: &'static str, pub center: [f64; 3] }

/// Earth orientation at a date, NaN for what is missing: x and y of the pole, length of day, UT1-UTC, corrections of longitude and
/// obliquity, and of X and Y; in radians and seconds.
#[derive(Clone, Debug)]
pub struct Orientation { pub date: Epoch, pub values: [f64; 8] }
const ORIENTATION: [&str; 8] = ["XPO", "YPO", "LOD", "UT", "NUT_LN", "NUT_OB", "NUT_X", "NUT_Y"];

/// First line of a file.
#[derive(Clone, Debug)]
pub struct Header { pub version: f64, pub created: Epoch, pub start: Option<Epoch>, pub end: Option<Epoch> }

#[derive(Clone, Debug)]
pub struct Sinex { pub header: Header, pub stations: Vec<Station>, pub satellites: Vec<SatelliteCenter>, pub orientation: Vec<Orientation> }

/// A bias for some time: metres for code, cycles for phase.
#[derive(Clone, Copy, Debug)]
pub struct Bias { pub span: Span, pub value: f64 }

/// Biases of the signals of a satellite, or of those that a station receives from a system.
#[derive(Clone, Debug)]
pub struct BiasSeries {
    /// Has only a system for a station.
    pub satellite: SatId,
    /// Empty for a satellite.
    pub station: String,
    pub signal: String,
    /// The second signal, for a difference.
    pub other: Option<String>,
    pub biases: Vec<Bias>,
}

impl BiasSeries {
    pub fn at(&self, date: Epoch) -> Option<f64> { Some(self.biases[self.find(date)?].value) }
    /// Index of the bias for a date.
    pub fn find(&self, date: Epoch) -> Option<usize> { self.biases.iter().rposition(|b| b.span.from <= date && date < b.span.until) }
}

#[derive(Clone, Debug)]
pub struct BiasFile {
    pub header: Header,
    /// Seconds between observations and between biases.
    pub sampling: Option<i32>,
    pub spacing: Option<i32>,
    pub method: String,
    pub mode: Option<String>,
    /// UTC, TAI or the letter of a satellite system.
    pub time_system: Option<String>,
    pub series: Vec<BiasSeries>,
}

/// Without a reason if Orekit refuses the line too.
type Outcome<T> = Result<T, &'static str>;
const SAME: &str = "";
const INCOMPLETE: &str = "values that are not complete";

/// Text in columns, `SAME` if the line ends before them.
fn text<'a>(row: &'a Row, start: usize, width: usize) -> Outcome<&'a str> { if row.plain.len() < start { Err(SAME) } else { Ok(row.text(start, width)) } }
fn words(row: &Row, start: usize, width: usize) -> Outcome<String> { text(row, start, width)?; Ok(row.words(start, width)) }
fn real(row: &Row, start: usize, width: usize) -> Outcome<f64> {
    as_java(text(row, start, width)?).ok_or(SAME)
}
fn integer(row: &Row, start: usize, width: usize) -> Outcome<i32> { text(row, start, width)?.parse().map_err(|_| SAME) }
/// Three numbers of six or eight digits, one column apart.
fn vector(row: &Row, start: usize, width: usize) -> Outcome<[f64; 3]> { Ok([real(row, start, width)?, real(row, start + width + 1, width)?, real(row, start + 2 * width + 2, width)?]) }

/// A number with its unit, in radians and seconds; cycles are kept.
fn with_unit(row: &Row, unit: usize, start: usize) -> Outcome<f64> {
    let name = text(row, unit, 4)?;
    let value = real(row, start, 21)?;
    let (prefix, base) = match name { "s" | "as" | "cyc" | "rad" => (1.0, name), _ => {
        let factor = match name.as_bytes().first() { Some(b'm') => 1.0e-3, Some(b'n') => 1.0e-9, Some(b'p') => 1.0e-12, _ => return Err("a unit that is not supported") };
        (factor, &name[1..])
    } };
    let base = match base { "s" | "cyc" | "rad" => 1.0, "as" => 1.0 / 60.0 * (1.0 / 60.0 * to_radians(1.0)), _ => return Err("a unit that is not supported") };
    Ok(value * (prefix * base))
}

struct Dates<'a> { scale: FileScale<'a>, start: Option<Epoch> }

impl Dates<'_> {
    /// Year, day and second. All zero stands for the start of the file, or for no end.
    fn parse(&self, s: &str, start: bool) -> Outcome<Option<Epoch>> {
        let parts: Vec<&str> = s.trim_end_matches(':').split(':').collect();
        let n = |s: &str| s.parse::<i32>().map_err(|_| SAME);
        let [year, day, second] = parts[..] else {
            // Orekit also reads calendar dates here, which do not fit
            return Err(if s.split_ascii_whitespace().count() == 6 { "a calendar date" } else { SAME });
        };
        let (year, day, second) = (n(year)?, n(day)?, n(second)?);
        if (year, day, second) == (0, 0, 0) { return Ok(if start { self.start } else { Some(Epoch(TimeOffset::POS_INFINITY)) }); }
        let year = if year > 50 && year < 100 { 1900 + year } else if year < 100 { 2000 + year } else { year };
        let first = DateTime { date: Date::new(year, 1, 1).ok_or(SAME)?, hour: 0, minute: 0, second: TimeOffset::new(0, 0) };
        let first = self.scale.epoch(&first).ok_or(SAME)?;
        Ok(Some(first.shifted(DAY * (day.wrapping_sub(1)) as f64).shifted(second as f64)))
    }

    fn end(&self, s: &str) -> Outcome<Epoch> { self.parse(s, false)?.ok_or(SAME) }

    fn span(&self, from: &str, until: &str) -> Outcome<Span> {
        let span = Span { from: self.parse(from, true)?.ok_or("the start of a file that does not give it")?, until: self.end(until)? };
        if span.from < span.until { Ok(span) } else { Err("a time that ends before it starts") }
    }
}

/// The first line: `%=`, the kind of file, a version, and three dates among other things.
fn first_line<'a>(line: &'a str, kind: &str) -> Option<(f64, [&'a str; 3])> {
    let b = line.as_bytes();
    let rest = line.strip_prefix("%=")?.strip_prefix(kind)?.strip_prefix(' ')?.as_bytes();
    let [a, b'.', c, d, b' ', ..] = rest else { return None };
    if ![a, c, d].iter().all(|b| b.is_ascii_digit()) { return None; }
    let version = b.len() - rest.len();
    // where a date after a blank ends
    let date = |start: usize| {
        let b = b.get(start..)?.strip_prefix(b" ")?;
        let digits = |b: &[u8]| b.iter().take_while(|b| b.is_ascii_digit()).count();
        let year = digits(b);
        let fits = (2..5).contains(&year) && b.len() >= year + 10 && b[year] == b':' && digits(&b[year + 1..]) == 3 && b[year + 4] == b':' && digits(&b[year + 5..]) == 5 && b.get(year + 10) == Some(&b' ');
        fits.then_some(start + year + 11)
    };
    let last = |start: usize| {
        let (middle, end) = (date(start)?, date(date(start)?)?);
        (b.get(end + 2) == Some(&b' ')).then_some([start + 1..middle, middle + 1..end])
    };
    let (created, [from, until]) = (version + 6..b.len()).rev().find_map(|start| { let end = date(start)?; Some((start + 1..end, (end + 2..b.len()).rev().find_map(last)?)) })?;
    Some((line[version..version + 4].parse().ok()?, [&line[created], &line[from], &line[until]]))
}

/// What the lines of a block mean.
trait Contents { fn line(&mut self, block: usize, row: &Row) -> Outcome<()>; fn leave(&mut self) -> Outcome<()>; fn header(&mut self, version: f64, dates: [&str; 3]) -> Outcome<()>; }

/// Reads the blocks named in `known`, and leaves out the others.
fn blocks(file: &str, kind: &str, last: &str, known: &[&str], contents: &mut impl Contents) -> Result<(), String> {
    #[derive(PartialEq)]
    enum State<'a> { First, Outside, Inside(Option<usize>, &'a str), Done }
    let mut state = State::First;
    for (i, raw) in Lines(file).enumerate() {
        if raw.is_empty() || raw.starts_with('*') { continue; }
        let mut step = || -> Outcome<State> {
            let bare = raw.trim_end_matches(' ');
            match state {
                State::First => { let row = Row::new(raw); let (version, dates) = first_line(&row.plain, kind).ok_or(SAME)?; contents.header(version, dates)?; Ok(State::Outside) }
                State::Outside => {
                    if raw.starts_with(last) { return Ok(State::Done); }
                    let name = bare.strip_prefix('+').filter(|n| !n.is_empty()).ok_or(SAME)?;
                    if name.contains(|c: char| ".+*?()[]{}|^$\\".contains(c)) { return Err("a block name with special characters"); }
                    Ok(State::Inside(known.iter().position(|&k| k == name), name))
                }
                State::Inside(block, name) => {
                    if bare.strip_prefix('-') == Some(name) { if block.is_some() { contents.leave()?; } return Ok(State::Outside); }
                    if let Some(block) = block {
                        if raw.starts_with('-') { return Err("a line of data that starts with a minus sign"); }
                        if raw.starts_with('+') { return Err("an unfinished block"); }
                        contents.line(block, &Row::new(raw))?;
                    }
                    Ok(State::Inside(block, name))
                }
                State::Done => Err(SAME),
            }
        };
        state = step().map_err(|why| format!("cannot read SINEX line {}{}: {raw}", i + 1, if why.is_empty() { String::new() } else { format!(" ({why})") }))?;
    }
    if state == State::Done { Ok(()) } else { Err("the SINEX file ends within a block or without a last line".into()) }
}

/// Coordinates that come one by one.
#[derive(Default)]
struct Pending { of: Option<(usize, [String; 2])>, values: [Option<f64>; 3] }

impl Pending {
    /// All three, once they are complete.
    fn add(&mut self, of: (usize, [String; 2]), axis: usize, value: f64) -> Outcome<Option<[f64; 3]>> {
        if self.of.as_ref().is_some_and(|o| *o != of) || self.values[axis].is_some() || value.is_nan() { return Err(INCOMPLETE); }
        self.of = Some(of);
        self.values[axis] = Some(value);
        let [Some(x), Some(y), Some(z)] = self.values else { return Ok(None) };
        *self = Self::default();
        Ok(Some([x, y, z]))
    }
}

/// Name, radome and serial number of an antenna.
type AntennaKey = [String; 3];
const BLOCKS: [&str; 8] = ["SITE/ID", "SITE/ANTENNA", "SITE/GPS_PHASE_CENTER", "SITE/GAL_PHASE_CENTER", "SITE/ECCENTRICITY", "SATELLITE/PHASE_CENTER", "SOLUTION/EPOCHS",
    "SOLUTION/ESTIMATE"];

struct Reader<'a> {
    dates: Dates<'a>,
    file: Sinex,
    index: HashMap<String, usize>,
    centers: HashMap<AntennaKey, Vec<(&'static str, [f64; 3])>>,
    /// Phase centers for Galileo, which take three lines.
    galileo: Option<(AntennaKey, Vec<[f64; 3]>)>,
    position: Pending,
    velocity: Pending,
    /// Amplitude or relaxation time without the other: station, name of the type without its first letter, value.
    motion: Option<(usize, String, f64, bool)>,
}

impl Sinex {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> { Self::parse_files([text], utc) }

    /// Reads several files into one. Where they differ, the later one counts, also for the version and the date of creation; the time covered is that of all.
    pub fn parse_files<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc) -> Result<Self, String> {
        let header = Header { version: f64::NAN, created: Epoch(TimeOffset::NAN), start: None, end: None };
        let file = Self { header, stations: Vec::new(), satellites: Vec::new(), orientation: Vec::new() };
        let mut reader = Reader { dates: Dates { scale: FileScale::Utc(utc), start: None }, file, index: HashMap::new(), centers: HashMap::new(), galileo: None,
            position: Pending::default(), velocity: Pending::default(), motion: None };
        for text in texts { blocks(text, "SNX", "%ENDSNX", &BLOCKS, &mut reader)?; }
        for antenna in reader.file.stations.iter_mut().flat_map(|s| &mut s.antennas) {
            // the same antenna, or one like it: any serial number, no radome
            let key = |radome: &str, serial: &str| reader.centers.get(&[antenna.name.clone(), radome.into(), serial.into()]);
            let centers = key(&antenna.radome, &antenna.serial).or_else(|| key(&antenna.radome, "-----")).or_else(|| key("NONE", &antenna.serial)).or_else(|| key("NONE", "-----"));
            antenna.centers = centers.ok_or_else(|| format!("the SINEX file has no phase center for the antenna {} {} {}", antenna.name, antenna.radome, antenna.serial))?.clone();
        }
        Ok(reader.file)
    }

    pub fn station(&self, code: &str) -> Option<&Station> { self.stations.iter().find(|s| s.code == code) }

    /// Index of the eccentricity (`table` 0) or antenna (1) of a station at a date.
    pub fn find(&self, table: i32, station: usize, date: Epoch) -> Option<usize> {
        let station = self.stations.get(station)?;
        if table == 0 { find(&station.eccentricities, date, |e| e.span) } else { find(&station.antennas, date, |a| a.span) }
    }

    /// Everything, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        self.header.describe(&mut r);
        for s in &self.stations {
            r.add("station", &[&s.code]);
            for [name, domes] in &s.points { r.add("point", &[name, domes]); }
            for s in &s.solutions {
                r.add("solution", &[&s.point, &s.number, &s.epoch]);
                r.maybe("position", &s.position);
                r.maybe("velocity", &s.velocity);
            }
            for ([point, number], span) in &s.epochs { r.add("epochs", &[point, number, &span.from, &span.until]); }
            for e in &s.eccentricities { r.add("eccentricity", &[&if e.local { "UNE" } else { "XYZ" }, &e.offset, &e.span.from, &e.span.until]); }
            for a in &s.antennas {
                r.add("antenna", &[&a.name, &a.radome, &a.serial, &a.span.from, &a.span.until]);
                for (signal, center) in &a.centers { r.add("center", &[signal, center]); }
            }
            for p in &s.post_seismic { r.add("post seismic", &[&(p.axis as i32), &(p.logarithmic as i32), &p.date, &p.amplitude, &p.relaxation]); }
        }
        for s in &self.satellites { r.add("satellite center", &[&s.vehicle, &s.signal, &s.center]); }
        for o in &self.orientation {
            let v = &o.values;
            r.add("orientation", &[&o.date, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6], &v[7]]);
        }
        r
    }
}

impl Header {
    /// Reads the first line of the next file, and tells which of the dates of creation, start and end now come from it.
    fn add(&mut self, version: f64, [created, start, end]: [&str; 3], dates: &mut Dates) -> Outcome<[bool; 3]> {
        self.version = version;
        self.created = dates.end(created)?;
        let from = dates.parse(start, true)?;
        let earlier = self.start.is_none() || from < self.start;
        if earlier { (self.start, dates.start) = (from, from); }
        let until = dates.parse(end, true)?;
        let later = self.end.is_none() || until.ok_or(SAME)? > self.end.ok_or(SAME)?;
        if later { self.end = until; }
        Ok([true, earlier, later])
    }

    fn describe(&self, r: &mut Records) {
        r.add("version", &[&self.version, &self.created]);
        r.maybe("start", &self.start);
        r.maybe("end", &self.end);
    }
}

impl Reader<'_> {
    fn station(&mut self, row: &Row, start: usize) -> Outcome<usize> { self.index.get(&words(row, start, 4)?).copied().ok_or("a station without a name") }
    fn span(&self, row: &Row) -> Outcome<Span> { self.dates.span(text(row, 16, 12)?, text(row, 29, 12)?) }

    fn galileo(&mut self, row: &Row, key: AntennaKey) -> Outcome<()> {
        let (of, mut centers) = self.galileo.take().unwrap_or_else(|| (key.clone(), Vec::new()));
        if of != key { return Err(INCOMPLETE); }
        centers.push(vector(row, 28, 6)?);
        if !text(row, 49, 6)?.is_empty() { centers.push(vector(row, 49, 6)?); }
        match centers.len() {
            ..5 => self.galileo = Some((key, centers)),
            5 => for (signal, center) in ["E01", "E05", "E06", "E07", "E08"].into_iter().zip(centers) { self.center(&key, signal, center); },
            _ => return Err("more phase centers than signals"),
        }
        Ok(())
    }

    fn center(&mut self, key: &AntennaKey, signal: &'static str, center: [f64; 3]) {
        let list = self.centers.entry(key.clone()).or_default();
        match list.iter_mut().find(|c| c.0 == signal) { Some(c) => c.1 = center, None => list.push((signal, center)) }
    }

    fn satellite(&mut self, row: &Row) -> Outcome<()> {
        let vehicle = SatId::parse(text(row, 1, 4)?).ok_or(SAME)?;
        for (code, start) in [(6, 8), (29, 31)] {
            if start == 31 && text(row, 31, 6)?.is_empty() { break; }
            let signal = match (vehicle.system, integer(row, code, 1)?) {
                (b'G', 1) => "G01", (b'G', 2) => "G02", (b'G', 5) => "G05",
                (b'E', 1) => "E01", (b'E', 5) => "E05", (b'E', 6) => "E06", (b'E', 7) => "E07", (b'E', 8) => "E08",
                (b'R', 1) => "R01", (b'R', 2) => "R02", (b'R', 5) => "R03",
                (b'J', 1) => "J01", (b'J', 2) => "J02", (b'J', 5) => "J05",
                _ => return Err(SAME),
            };
            let [z, x, y] = vector(row, start, 6)?;
            let list = &mut self.file.satellites;
            match list.iter_mut().find(|s| s.vehicle == vehicle && s.signal == signal) {
                Some(s) => s.center = [x, y, z],
                None => list.push(SatelliteCenter { vehicle, signal, center: [x, y, z] }),
            }
        }
        Ok(())
    }

    fn estimate(&mut self, row: &Row) -> Outcome<()> {
        let name = text(row, 7, 6)?;
        if let Some(k) = ORIENTATION.iter().position(|&n| n == name) {
            let date = self.dates.end(text(row, 27, 12)?)?;
            let value = with_unit(row, 40, 47)?;
            let list = &mut self.file.orientation;
            let i = list.iter().position(|o| o.date == date).unwrap_or_else(|| { list.push(Orientation { date, values: [f64::NAN; 8] }); list.len() - 1 });
            list[i].values[k] = value;
            return Ok(());
        }
        if let Some((kind, axis)) = name.split_at_checked(3).filter(|(_, a)| matches!(*a, "X" | "Y" | "Z")) && matches!(kind, "STA" | "VEL") {
            let (value, station, epoch) = self.value(row)?;
            let moving = kind == "VEL";
            if !(if moving { ["m/y", "m/yr"].contains(&text(row, 40, 4)?) } else { text(row, 40, 4)? == "m" }) { return Err("a unit that is not supported"); }
            let names = [words(row, 19, 2)?, words(row, 22, 4)?];
            let (pending, value) = if moving { (&mut self.velocity, value / YEAR) } else { (&mut self.position, value) };
            let Some(vector) = pending.add((station, names.clone()), (axis.as_bytes()[0] - b'X') as usize, value)? else { return Ok(()) };
            let list = &mut self.file.stations[station].solutions;
            let taken = |s: &Solution| if moving { s.velocity.is_some() } else { s.position.is_some() };
            let i = list.iter().rposition(|s| s.point == names[0] && s.number == names[1] && !taken(s)).unwrap_or_else(|| {
                let [point, number] = names;
                list.push(Solution { point, number, epoch, position: None, velocity: None });
                list.len() - 1
            });
            if moving { list[i].velocity = Some(vector); } else { list[i].position = Some(vector); list[i].epoch = epoch; }
            return Ok(());
        }
        let motion = name.strip_prefix(['A', 'T']).filter(|n| matches!(*n, "EXP_E" | "LOG_E" | "EXP_N" | "LOG_N" | "EXP_U" | "LOG_U"));
        if let Some(motion) = motion { return self.motion(row, name.starts_with('A'), motion); }
        Ok(())
    }

    /// An estimate, the station it is for and its date.
    fn value(&mut self, row: &Row) -> Outcome<(f64, usize, Epoch)> { Ok((real(row, 47, 22)?, self.station(row, 14)?, self.dates.end(text(row, 27, 12)?)?)) }

    fn motion(&mut self, row: &Row, is_amplitude: bool, motion: &str) -> Outcome<()> {
        let (value, station, date) = self.value(row)?;
        let value = if is_amplitude { value } else { value * YEAR };
        let Some((of, name, first, was_amplitude)) = self.motion.take() else { self.motion = Some((station, motion.into(), value, is_amplitude)); return Ok(()) };
        if of != station || name != motion || was_amplitude == is_amplitude || (first + value).is_nan() { return Err(INCOMPLETE); }
        let (amplitude, relaxation) = if is_amplitude { (value, first) } else { (first, value) };
        let axis = match &motion[4..] { "E" => Axis::East, "N" => Axis::North, _ => Axis::Up };
        self.file.stations[station].post_seismic.push(PostSeismic { axis, logarithmic: motion.starts_with("LOG"), date, amplitude, relaxation });
        Ok(())
    }
}

impl Contents for Reader<'_> {
    fn header(&mut self, version: f64, dates: [&str; 3]) -> Outcome<()> { self.file.header.add(version, dates, &mut self.dates).map(|_| ()) }

    fn line(&mut self, block: usize, row: &Row) -> Outcome<()> {
        match block {
            0 => {
                let (code, domes) = (words(row, 1, 4)?, words(row, 9, 9)?);
                let i = *self.index.entry(code.clone()).or_insert(self.file.stations.len());
                if i == self.file.stations.len() { self.file.stations.push(Station { code, ..Station::default() }); }
                self.file.stations[i].points.push([words(row, 6, 2)?, domes]);
            }
            1 => {
                let (station, span) = (self.station(row, 1)?, self.span(row)?);
                self.file.stations[station].antennas.push(SiteAntenna { span, name: words(row, 42, 16)?, radome: words(row, 58, 4)?, serial: words(row, 63, 5)?, centers: Vec::new() });
            }
            2 | 3 => {
                let key = [words(row, 1, 16)?, words(row, 17, 4)?, words(row, 22, 5)?];
                if block == 3 { return self.galileo(row, key); }
                let (first, second) = (vector(row, 28, 6)?, vector(row, 49, 6)?);
                self.center(&key, "G01", first);
                self.center(&key, "G02", second);
            }
            4 => {
                let (station, span) = (self.station(row, 1)?, self.span(row)?);
                let system = text(row, 42, 3)?;
                let offset = vector(row, 46, 8)?;
                if !matches!(system, "UNE" | "XYZ") { return Err("eccentricities along unknown axes"); }
                self.file.stations[station].eccentricities.push(Eccentricity { span, local: system == "UNE", offset });
            }
            5 => self.satellite(row)?,
            6 => { let (station, span) = (self.station(row, 1)?, self.span(row)?); self.file.stations[station].epochs.push(([words(row, 6, 2)?, words(row, 9, 4)?], span)); }
            _ => self.estimate(row)?,
        }
        Ok(())
    }

    fn leave(&mut self) -> Outcome<()> { if self.position.of.is_some() || self.velocity.of.is_some() || self.motion.is_some() || self.galileo.is_some() { Err(INCOMPLETE) } else { Ok(()) } }
}

struct BiasReader<'a> { utc: &'a Utc, dates: Dates<'a>, texts: [String; 3], file: BiasFile, /** By type of bias, satellite, station and signals. */ index: HashMap<(bool, SatId, [String; 3]), usize> }

impl BiasFile {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> { Self::parse_files([text], utc) }

    /// Reads several files into one, like [`Sinex::parse_files`]. All must have the same time system.
    pub fn parse_files<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc) -> Result<Self, String> {
        let header = Header { version: f64::NAN, created: Epoch(TimeOffset::NAN), start: None, end: None };
        let file = Self { header, sampling: None, spacing: None, method: String::new(), mode: None, time_system: None, series: Vec::new() };
        let mut reader = BiasReader { utc, dates: Dates { scale: FileScale::Utc(utc), start: None }, texts: Default::default(), file, index: HashMap::new() };
        for text in texts { blocks(text, "BIA", "%=ENDBIA", &["BIAS/DESCRIPTION", "BIAS/SOLUTION"], &mut reader)?; }
        Ok(reader.file)
    }

    /// Everything, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        self.header.describe(&mut r);
        r.maybe("sampling", &self.sampling);
        r.maybe("spacing", &self.spacing);
        r.add("method", &[&self.method]);
        r.maybe("mode", &self.mode);
        r.maybe("time system", &self.time_system);
        for s in &self.series {
            let (kind, other) = match &s.other { Some(o) => ("DSB", o.as_str()), None => ("OSB", "") };
            r.add("series", &[&kind, &s.satellite, &s.station, &s.signal, &other]);
            for b in &s.biases { r.add("bias", &[&b.value, &b.span.from, &b.span.until]); }
        }
        r
    }
}

impl BiasReader<'_> {
    fn description(&mut self, row: &Row) -> Outcome<()> {
        match text(row, 1, 39)? {
            "OBSERVATION_SAMPLING" => self.file.sampling = Some(integer(row, 41, 12)?).filter(|&n| n != -1),
            "PARAMETER_SPACING" => self.file.spacing = Some(integer(row, 41, 12)?).filter(|&n| n != -1),
            "DETERMINATION_METHOD" => self.file.method = words(row, 41, 39)?,
            "BIAS_MODE" => self.file.mode = Some(words(row, 41, 39)?),
            "TIME_SYSTEM" => {
                let name = text(row, 41, 3)?;
                let scale = match name {
                    "UTC" | "TAI" => FileScale::any(name, self.utc),
                    "S" => Some(FileScale::Utc(self.utc)),
                    _ => letter(name).filter(|_| name.len() == 1).and_then(FileScale::of).and_then(|n| FileScale::named(n, self.utc)),
                };
                if !self.file.series.is_empty() && self.file.time_system.as_deref() != Some(name) { return Err("a time system after dates"); }
                self.dates.scale = scale.ok_or(SAME)?;
                self.file.time_system = Some(name.into());
                // the first line is in this scale too
                let h = &mut self.file.header;
                h.start = self.dates.parse(&self.texts[1], true)?;
                self.dates.start = h.start;
                h.end = Some(self.dates.end(&self.texts[2])?);
                h.created = self.dates.end(&self.texts[0])?;
            }
            _ => {}
        }
        Ok(())
    }

    fn solution(&mut self, row: &Row) -> Outcome<()> {
        let kind = text(row, 1, 3)?;
        if !matches!(kind, "DSB" | "OSB") { return Ok(()); }
        let satellite = SatId::parse(text(row, 11, 3)?).ok_or(SAME)?;
        let station = words(row, 15, 9)?;
        let signals = [words(row, 25, 4)?, words(row, 30, 4)?];
        let value = with_unit(row, 65, 70)?;
        if signals[0].is_empty() { return Err(SAME); }
        let value = if signals[0].starts_with('C') { SPEED_OF_LIGHT } else { 1.0 } * value;
        let span = self.dates.span(text(row, 35, 14)?, text(row, 50, 14)?)?;
        if !station.is_empty() && satellite.prn != -1 { return Err("a bias of both a satellite and a station"); }
        let differential = kind == "DSB";
        let [signal, other] = signals;
        let other = Some(other).filter(|_| differential);
        let key = (differential, satellite, [station.clone(), signal.clone(), other.clone().unwrap_or_default()]);
        let i = *self.index.entry(key).or_insert(self.file.series.len());
        if i == self.file.series.len() { self.file.series.push(BiasSeries { satellite, station, signal, other, biases: Vec::new() }); }
        self.file.series[i].biases.push(Bias { span, value });
        Ok(())
    }
}

impl Contents for BiasReader<'_> {
    fn header(&mut self, version: f64, texts: [&str; 3]) -> Outcome<()> {
        let used = self.file.header.add(version, texts, &mut self.dates)?;
        for ((old, new), used) in self.texts.iter_mut().zip(texts).zip(used) { if used { *old = new.into(); } }
        Ok(())
    }

    fn line(&mut self, block: usize, row: &Row) -> Outcome<()> { if block == 0 { self.description(row) } else { self.solution(row) } }
    fn leave(&mut self) -> Outcome<()> { Ok(()) }
}
