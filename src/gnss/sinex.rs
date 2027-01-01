//! SINEX files: station coordinates and what belongs to them, and signal biases.
//!
//! Follows Orekit's reader in what it accepts and in every value. Unlike Orekit it keeps every solution, eccentricity and antenna of a
//! station, with the time each is for. Orekit keeps the last position and velocity only, and gives eccentricities and antennas also
//! in the time before they are valid (finding F69). Its dates are kept, which are wrong by a second after a leap second in the middle of a
//! year (finding F67).
//!
//! Data would be lost or made up without a message in these files, which are refused, or read like Orekit with [`Sinex::read`] and [`BiasFile::read`]: those that end within a
//! block or without a last line, positions, velocities and other groups of values that are not complete, values that mix stations, times
//! that end before they start, and units other than metres and those needed for angles and time. As Orekit gives eccentricities, antennas and biases also at other times, or loses
//! some, there is [`Station::eccentricities_like_orekit`] and the like.
//!
//! Refused either way are blocks named with other special characters than points, which Orekit takes for regular expressions.
use super::header::{as_java, letter, system_name, FileScale, Row};
use super::{Lines, Records, SatId};
use crate::errors::{Error, Orekit, Part};
use crate::math::fast::to_radians;
use crate::reading::{Noted, Reading};
use crate::time::{Epoch, TimeOffset, Timeline, Utc};
use crate::units::Unit;
use std::collections::HashMap;

const DAY: f64 = 86400.0;
const YEAR: f64 = 31557600.0;
const SPEED_OF_LIGHT: f64 = 299792458.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Span { pub from: Epoch, pub until: Epoch }

/// The entry for a date, the last one in the file if there are several. Ends are in whole seconds, so what a station has holds through the
/// second of its end (a day ends at 86399).
fn find<T>(entries: &[T], date: Epoch, span: impl Fn(&T) -> Span) -> Result<usize, Error> {
    entries.iter().rposition(|e| { let Span { from, until } = span(e); from <= date && (date < until || date < until.shifted(1.0)) }).ok_or_else(|| Error::new(Orekit::MissingStationDataForEpoch, [date.into()]))
}

/// Position (m) and velocity (m/s) of a station, of which one may be missing.
#[derive(Clone, Debug)]
pub struct Solution { pub point: String, pub number: String, pub epoch: Epoch, pub position: Option<[f64; 3]>, pub velocity: Option<[f64; 3]> }

/// From the marker to the antenna (m), in the directions up, north and east (`local`) or along the axes x, y and z. Other axes are not `known`, which only happens in files read like Orekit.
#[derive(Clone, Debug)]
pub struct Eccentricity { pub span: Span, pub local: bool, pub known: bool, pub offset: [f64; 3] }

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
    /// The solutions whose position and velocity came last in the file.
    pub last: [Option<usize>; 2],
}

impl Station {
    /// The last position in the file and its date, which is what Orekit gives.
    pub fn position(&self) -> Option<(Epoch, [f64; 3])> { let s = &self.solutions[self.last[0]?]; Some((s.epoch, s.position?)) }
    pub fn velocity(&self) -> Option<[f64; 3]> { self.solutions[self.last[1]?].velocity }
    pub fn eccentricity(&self, date: Epoch) -> Result<&Eccentricity, Error> { Ok(&self.eccentricities[find(&self.eccentricities, date, |e| e.span)?]) }
    pub fn antenna(&self, date: Epoch) -> Result<&SiteAntenna, Error> { Ok(&self.antennas[find(&self.antennas, date, |a| a.span)?]) }

    /// Index of the eccentricity that Orekit gives at each date.
    pub fn eccentricities_like_orekit(&self) -> Timeline<Option<usize>> { like_orekit(self.eccentricities.iter().map(|e| e.span)) }
    /// Index of the antenna that Orekit gives at each date.
    pub fn antennas_like_orekit(&self) -> Timeline<Option<usize>> { like_orekit(self.antennas.iter().map(|a| a.span)) }
}

/// Orekit only looks at the first start: each entry holds back to the one before (finding F69).
fn like_orekit(spans: impl Iterator<Item = Span>) -> Timeline<Option<usize>> {
    let mut out = Timeline::always(None);
    for (i, Span { from, until }) in spans.enumerate() {
        let first = out.spans().len() == 1;
        out.before(until, Some(i), false);
        if first { out.before(from, None, false); }
    }
    out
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

    /// Index of the bias that Orekit gives at each date. Differs from [`Self::find`] only where one starts in the infinite past or ends in the infinite future: Orekit then forgets all others
    /// on that side; and where a time ends before it starts.
    pub fn like_orekit(&self) -> Timeline<Option<usize>> {
        let mut out = Timeline::always(None);
        for (i, b) in self.biases.iter().enumerate() { out.between(b.span.from, b.span.until, Some(i)); }
        out
    }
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

type Outcome<T> = Result<T, Noted>;
/// Orekit refuses the file too.
const SAME: Noted = Noted;
/// Ends the reading with this error.
fn fail<T>(how: &mut Reading, error: Error) -> Outcome<T> { how.fail(error).ok_or(SAME) }
/// Ends it where Java has an error of its own.
fn unchecked<T>(how: &mut Reading, what: &'static str) -> Outcome<T> { how.fail_unchecked(what).ok_or(SAME) }
const NO_STATION: &str = "a line of a station that the file does not have";
const INCOMPLETE: &str = "values that are not complete";
const BACKWARDS: &str = "a time that ends before it starts";
const NO_START: &str = "the start of a file that does not give it";

/// Text in columns, `SAME` if the line ends before them.
fn text<'a>(row: &'a Row, start: usize, width: usize) -> Outcome<&'a str> { if row.plain.len() < start { Err(SAME) } else { Ok(row.text(start, width)) } }
fn words(row: &Row, start: usize, width: usize) -> Outcome<String> { text(row, start, width)?; Ok(row.words(start, width)) }
fn real(row: &Row, start: usize, width: usize) -> Outcome<f64> {
    as_java(text(row, start, width)?).ok_or(SAME)
}
fn integer(row: &Row, start: usize, width: usize) -> Outcome<i32> { text(row, start, width)?.parse().map_err(|_| SAME) }
/// Three numbers of six or eight digits, one column apart.
fn vector(row: &Row, start: usize, width: usize) -> Outcome<[f64; 3]> { Ok([real(row, start, width)?, real(row, start + width + 1, width)?, real(row, start + 2 * width + 2, width)?]) }

/// Orekit knows its unit, or has an error.
fn unit(name: &str, how: &mut Reading) -> Outcome<Unit> {
    let unit = Unit::read(name, how);
    unit.or_else(|| how.fail(Error::new(Orekit::UnknownUnit, [name.to_string().into()]))).ok_or(SAME)
}

/// A number with its unit, in radians and seconds; cycles are kept.
fn with_unit(row: &Row, column: usize, start: usize, how: &mut Reading) -> Outcome<f64> {
    let name = text(row, column, 4)?;
    let (prefix, base) = match (name, name.as_bytes().first()) {
        ("s" | "as" | "cyc" | "rad", _) => (1.0, name),
        (_, Some(b'm')) => (1.0e-3, &name[1..]),
        (_, Some(b'n')) => (1.0e-9, &name[1..]),
        (_, Some(b'p')) => (1.0e-12, &name[1..]),
        _ => (1.0, ""),
    };
    let scale = match base {
        "s" | "cyc" | "rad" => prefix * 1.0,
        "as" => prefix * (1.0 / 60.0 * (1.0 / 60.0 * to_radians(1.0))),
        _ => { how.here("a unit that is not supported")?; unit(&row.words(column, 4), how)?.scale }
    };
    Ok(real(row, start, 21)? * scale)
}

struct Dates<'a> { scale: FileScale<'a>, start: Option<Epoch> }

impl Dates<'_> {
    /// Year, day and second. All zero stands for the start of the file, or for no end.
    fn parse(&self, s: &str, start: bool, how: &mut Reading) -> Outcome<Option<Epoch>> {
        let parts: Vec<&str> = s.trim_end_matches(':').split(':').collect();
        let n = |s: &str| s.parse::<i32>().map_err(|_| SAME);
        let [year, day, second] = parts[..] else {
            let [year, month, day, hour, minute, second] = s.split_ascii_whitespace().collect::<Vec<_>>()[..] else { return Err(SAME) };
            how.here("a calendar date")?;
            return how.part(self.scale.calendar([n(year)?, n(month)?, n(day)?, n(hour)?, n(minute)?], as_java(second).ok_or(SAME)?)).map(Some).ok_or(SAME);
        };
        let (year, day, second) = (n(year)?, n(day)?, n(second)?);
        if (year, day, second) == (0, 0, 0) { return Ok(if start { self.start } else { Some(Epoch::FUTURE_INFINITY) }); }
        let year = if year > 50 && year < 100 { 1900 + year } else if year < 100 { 2000 + year } else { year };
        let first = how.part(self.scale.calendar([year, 1, 1, 0, 0], 0.0)).ok_or(SAME)?;
        Ok(Some(first.shifted(DAY * (day.wrapping_sub(1)) as f64).shifted(second as f64)))
    }

    fn end(&self, s: &str, how: &mut Reading) -> Outcome<Epoch> { self.parse(s, false, how)?.ok_or(SAME) }

    /// From one date to another. An unknown start, which is no date in Orekit, is the infinite past, or nothing if it is `needed`: Java has an error then, but only after the rest of the line.
    fn span(&self, from: &str, until: &str, needed: bool, how: &mut Reading) -> Outcome<Option<Span>> {
        let from = self.parse(from, true, how)?;
        if from.is_none() && !(needed && !how.is_strict()) { how.here(NO_START)?; }
        let (known, from) = (from.is_some() || !needed, from.unwrap_or(Epoch::PAST_INFINITY));
        let span = Span { from, until: self.end(until, how)? };
        if span.from >= span.until { how.here(BACKWARDS)?; }
        Ok(known.then_some(span))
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
trait Contents {
    /// Whether the lines of a block have names, of which most are ignored.
    fn named(&self, block: usize) -> bool;
    /// False if the line has another name.
    fn line(&mut self, block: usize, row: &Row, how: &mut Reading) -> Outcome<bool>;
    fn leave(&mut self, how: &mut Reading) -> Outcome<()>;
    fn header(&mut self, version: f64, dates: [&str; 3], how: &mut Reading) -> Outcome<()>;
}

/// Blocks that Orekit did not leave in the files read before, because these ended: by number, and the name of another one.
#[derive(Default)]
struct Open { known: u32, other: Option<String> }

/// Whether a line ends the block of this name, which Orekit takes for a regular expression: a point stands for any character, also for a blank at the end of the line.
pub(crate) fn closes(line: &str, name: &str) -> bool {
    let Some(mut line) = line.strip_prefix('-').map(str::chars) else { return false };
    name.chars().all(|n| line.next().is_some_and(|c| c == n || n == '.' && !matches!(c, '\r' | '\u{85}' | '\u{2028}' | '\u{2029}'))) && line.all(|c| c == ' ')
}

/// Whether the name of a block has another meaning as a regular expression, other than by points.
pub(crate) fn special(name: &str) -> bool { name.contains(|c: char| "+*?()[]{}|^$\\".contains(c)) }

/// Reads the blocks named in `known`, and leaves out the others.
fn blocks(file: &str, kind: &str, last: &str, known: &[&str], open: &mut Open, contents: &mut impl Contents, how: &mut Reading) -> Result<(), Error> {
    #[derive(PartialEq)]
    enum State { First, Outside, Inside(usize), Other, Done }
    let mut state = State::First;
    let mut lines = 0;
    for raw in Lines(file) {
        lines += 1;
        how.at(lines);
        if raw.is_empty() || raw.starts_with('*') { continue; }
        let mut step = || -> Outcome<State> {
            let bare = raw.trim_end_matches(' ');
            match state {
                State::First => {
                    let row = Row::new(raw);
                    let (version, dates) = first_line(&row.plain, kind).ok_or(SAME)?;
                    contents.header(version, dates, how)?;
                    Ok(State::Outside)
                }
                State::Outside => {
                    let name = bare.strip_prefix('+').filter(|n| !n.is_empty());
                    let block = name.and_then(|name| known.iter().position(|&k| k == name)).filter(|k| open.known >> k & 1 == 0);
                    if let Some(block) = block { return Ok(State::Inside(block)); }
                    if let Some(k) = (0..known.len()).find(|k| open.known >> k & 1 == 1 && closes(raw, known[*k])) { open.known &= !(1 << k); return Ok(State::Outside); }
                    if let Some(name) = &open.other { return Ok(if closes(raw, name) { open.other = None; State::Outside } else { State::Other }); }
                    if raw.starts_with(last) { return Ok(State::Done); }
                    let name = name.ok_or(SAME)?;
                    if special(name) { return fail(how, Error::refused(format!("line {lines}: a block name with special characters"))); }
                    if name.contains('.') { how.here("a block name with special characters")?; }
                    if known.contains(&name) { how.here("a block that Orekit ignores because it did not end in the file before")?; }
                    open.other = Some(name.into());
                    Ok(State::Other)
                }
                State::Inside(block) => {
                    if closes(raw, known[block]) { contents.leave(how)?; return Ok(State::Outside); }
                    if raw.starts_with('-') {
                        how.here("a line of data that starts with a minus sign")?;
                        if !contents.named(block) || !contents.line(block, &Row::new(raw), how)? { return Err(SAME); }
                        return Ok(State::Inside(block));
                    }
                    if raw.starts_with('+') { how.here("an unfinished block")?; }
                    contents.line(block, &Row::new(raw), how)?;
                    Ok(State::Inside(block))
                }
                State::Other => {
                    if open.other.as_ref().is_some_and(|name| closes(raw, name)) { open.other = None; return Ok(State::Outside); }
                    Ok(State::Other)
                }
                State::Done => Err(SAME),
            }
        };
        state = step().map_err(|_| how.error(lines, raw))?;
    }
    if state != State::Done { how.lost(lines, "the file ends within a block or without a last line")?; }
    if let State::Inside(block) = state { open.known |= 1 << block; }
    Ok(())
}

/// Coordinates that come one by one. As in Orekit they are complete when their sum is a number, and go to the station of the last one.
struct Pending { of: Option<(Option<usize>, [String; 2])>, values: [f64; 3] }

impl Default for Pending { fn default() -> Self { Self { of: None, values: [f64::NAN; 3] } } }

impl Pending {
    /// All three, once they are complete.
    fn add(&mut self, of: (Option<usize>, [String; 2]), axis: usize, value: f64, how: &mut Reading) -> Outcome<Option<[f64; 3]>> {
        if self.of.as_ref().is_some_and(|o| *o != of) || !self.values[axis].is_nan() || value.is_nan() { how.here(INCOMPLETE)?; }
        self.of = Some(of);
        self.values[axis] = value;
        let [x, y, z] = self.values;
        if (x + y + z).is_nan() { return Ok(None); }
        *self = Self::default();
        Ok(Some([x, y, z]))
    }
}

/// How Java's maps hash a text, and into how many places they put `n` of them.
fn hash(text: &str) -> u32 {
    let h = text.encode_utf16().fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(c as u32));
    h ^ h >> 16
}
pub(crate) fn buckets(n: usize) -> u32 { let mut all = 16; while n as u32 > all / 4 * 3 { all *= 2; } all }

/// Name, radome and serial number of an antenna.
type AntennaKey = [String; 3];
const BLOCKS: [&str; 8] = ["SITE/ID", "SITE/ANTENNA", "SITE/GPS_PHASE_CENTER", "SITE/GAL_PHASE_CENTER", "SITE/ECCENTRICITY", "SATELLITE/PHASE_CENTER", "SOLUTION/EPOCHS",
    "SOLUTION/ESTIMATE"];

struct Reader<'a> {
    dates: Dates<'a>,
    file: Sinex,
    index: HashMap<String, usize>,
    centers: HashMap<AntennaKey, Vec<(&'static str, [f64; 3])>>,
    /// Phase centers for Galileo, which take three lines. If they are not complete, Orekit puts those for GPS after them.
    pending: Option<(AntennaKey, Vec<(&'static str, [f64; 3])>)>,
    position: Pending,
    velocity: Pending,
    /// Amplitude and relaxation time, NaN if not given yet, with the station and the name of the type without its first letter.
    motion: ([f64; 2], Option<(Option<usize>, String)>),
}

const NO_MOTION: ([f64; 2], Option<(Option<usize>, String)>) = ([f64::NAN; 2], None);

impl Sinex {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> { Self::parse_files([text], utc) }

    /// Reads several files into one. Where they differ, the later one counts, also for the version and the date of creation; the time covered is that of all.
    pub fn parse_files<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc) -> Result<Self, Error> { Self::read(texts, utc, &mut Reading::strict()) }

    /// Reads several files into one, strictly or like Orekit, see [`crate::reading`]. Orekit loses blocks of a file after one that ends within the same block.
    pub fn read<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc, how: &mut Reading) -> Result<Self, Error> {
        let header = Header { version: 0.0, created: Epoch(TimeOffset::NAN), start: None, end: None };
        let file = Self { header, stations: Vec::new(), satellites: Vec::new(), orientation: Vec::new() };
        let mut reader = Reader { dates: Dates { scale: FileScale::Utc(utc), start: None }, file, index: HashMap::new(), centers: HashMap::new(), pending: None,
            position: Pending::default(), velocity: Pending::default(), motion: NO_MOTION };
        let mut open = Open::default();
        for text in texts {
            (reader.position, reader.velocity, reader.motion) = (Pending::default(), Pending::default(), NO_MOTION);
            blocks(text, "SNX", "%ENDSNX", &BLOCKS, &mut open, &mut reader, how)?;
        }
        let buckets = buckets(reader.file.stations.len());
        // the error of the station that Java comes to first
        let mut wrong: Option<(u32, Error)> = None;
        let mut fail = |code: &str, error| { let place = hash(code) & (buckets - 1); if wrong.as_ref().is_none_or(|w| place < w.0) { wrong = Some((place, error)); } };
        for station in &mut reader.file.stations {
            let used = station.antennas_like_orekit();
            let used: Vec<usize> = used.spans().iter().filter_map(|s| s.1).collect();
            // Orekit looks for the first antenna
            if used.is_empty() && !station.antennas.is_empty() { fail(&station.code, Error::new(Orekit::NoCachedEntries, [])); continue; }
            for (i, antenna) in station.antennas.iter_mut().enumerate() {
                // the same antenna, or one like it: any serial number, no radome
                let key = |radome: &str, serial: &str| reader.centers.get(&[antenna.name.clone(), radome.into(), serial.into()]);
                let centers = key(&antenna.radome, &antenna.serial).or_else(|| key(&antenna.radome, "-----")).or_else(|| key("NONE", &antenna.serial)).or_else(|| key("NONE", "-----"));
                match centers {
                    Some(centers) => antenna.centers = centers.clone(),
                    // Orekit does not look for those of an antenna that is there at no time
                    None if !used.contains(&i) => how.lost(0, "no phase center for an antenna that Orekit loses")?,
                    None => { fail(&station.code, Error::new(Orekit::UnknownGnssAntenna, [&antenna.name, &antenna.radome, &antenna.serial].map(|s| s.as_str().into()))); break; }
                }
            }
        }
        wrong.map_or(Ok(reader.file), |w| Err(w.1))
    }

    pub fn station(&self, code: &str) -> Option<&Station> { self.stations.iter().find(|s| s.code == code) }

    /// Index of the eccentricity (`table` 0) or antenna (1) of a station at a date.
    pub fn find(&self, table: i32, station: usize, date: Epoch) -> Result<usize, Error> {
        let station = self.stations.get(station).ok_or_else(|| Error::refused("no such station"))?;
        if table == 0 { find(&station.eccentricities, date, |e| e.span) } else { find(&station.antennas, date, |a| a.span) }
    }

    /// Everything, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        self.header.describe(&mut r);
        for s in &self.stations {
            r.add("station", &[&s.code]);
            for (what, last) in [("last position", s.last[0]), ("last velocity", s.last[1])] { r.maybe(what, &last.map(|i| i as i32)); }
            for [name, domes] in &s.points { r.add("point", &[name, domes]); }
            for s in &s.solutions {
                r.add("solution", &[&s.point, &s.number, &s.epoch]);
                r.maybe("position", &s.position);
                r.maybe("velocity", &s.velocity);
            }
            for ([point, number], span) in &s.epochs { r.add("epochs", &[point, number, &span.from, &span.until]); }
            for e in &s.eccentricities { r.add("eccentricity", &[&if !e.known { "" } else if e.local { "UNE" } else { "XYZ" }, &e.offset, &e.span.from, &e.span.until]); }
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
    fn add(&mut self, version: f64, [created, start, end]: [&str; 3], dates: &mut Dates, how: &mut Reading) -> Outcome<[bool; 3]> {
        self.version = version;
        self.created = dates.end(created, how)?;
        let from = dates.parse(start, true, how)?;
        let earlier = self.start.is_none() || from < self.start;
        if earlier { (self.start, dates.start) = (from, from); }
        let until = dates.parse(end, true, how)?;
        let later = match (self.end, until) { (None, _) => true, (Some(end), Some(until)) => until > end, _ => return unchecked(how, NO_START) };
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
    fn station(&self, row: &Row, start: usize) -> Outcome<Option<usize>> { Ok(self.index.get(&words(row, start, 4)?).copied()) }
    /// The station of a line if there is one, and its time.
    fn station_and_span(&self, row: &Row, first: impl Fn(&Station) -> bool, how: &mut Reading) -> Outcome<(Option<usize>, Option<Span>)> {
        let station = self.station(row, 1)?;
        Ok((station, self.dates.span(text(row, 16, 12)?, text(row, 29, 12)?, station.is_some_and(|s| first(&self.file.stations[s])), how)?))
    }

    /// Adds the phase center of the next signal, and gives them to the antenna once they are complete.
    fn center(&mut self, key: &AntennaKey, center: [f64; 3], signals: &[&'static str], how: &mut Reading) -> Outcome<()> {
        let (of, mut centers) = self.pending.take().unwrap_or_else(|| (key.clone(), Vec::new()));
        if of != *key || centers.last().is_some_and(|c| c.0 != signals[centers.len() - 1]) { how.here(INCOMPLETE)?; }
        let Some(signal) = signals.get(centers.len()) else { return unchecked(how, "more phase centers than signals") };
        centers.push((*signal, center));
        if centers.len() < signals.len() { self.pending = Some((key.clone(), centers)); return Ok(()); }
        let list = self.centers.entry(key.clone()).or_default();
        for (signal, center) in centers { match list.iter_mut().find(|c| c.0 == signal) { Some(c) => c.1 = center, None => list.push((signal, center)) } }
        Ok(())
    }

    fn satellite(&mut self, row: &Row, how: &mut Reading) -> Outcome<()> {
        let vehicle = SatId::named(&words(row, 1, 4)?, how).ok_or(SAME)?;
        for (code, start) in [(6, 8), (29, 31)] {
            if start == 31 && text(row, 31, 6)?.is_empty() { break; }
            let number = integer(row, code, 1)?;
            let signal = match (vehicle.system, number) {
                (b'G', 1) => "G01", (b'G', 2) => "G02", (b'G', 5) => "G05",
                (b'E', 1) => "E01", (b'E', 5) => "E05", (b'E', 6) => "E06", (b'E', 7) => "E07", (b'E', 8) => "E08",
                (b'R', 1) => "R01", (b'R', 2) => "R02", (b'R', 5) => "R03",
                (b'J', 1) => "J01", (b'J', 2) => "J02", (b'J', 5) => "J05",
                _ => { let line = how.line().into(); return fail(how, Error::new(Orekit::UnknownGnssFrequency, [system_name(vehicle.system), number.into(), line, Part::File])); }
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

    fn estimate(&mut self, row: &Row, how: &mut Reading) -> Outcome<bool> {
        let name = text(row, 7, 6)?;
        if let Some(k) = ORIENTATION.iter().position(|&n| n == name) {
            let date = self.dates.end(text(row, 27, 12)?, how)?;
            let value = with_unit(row, 40, 47, how)?;
            if value.is_nan() { let line = how.line(); return fail(how, Error::refused(format!("line {line}: an orientation of the Earth that is not a number"))); }
            let list = &mut self.file.orientation;
            let i = list.iter().position(|o| o.date == date).unwrap_or_else(|| { list.push(Orientation { date, values: [f64::NAN; 8] }); list.len() - 1 });
            list[i].values[k] = value;
            return Ok(true);
        }
        if let Some((kind, axis)) = name.split_at_checked(3).filter(|(_, a)| matches!(*a, "X" | "Y" | "Z")) && matches!(kind, "STA" | "VEL") {
            let (value, station, epoch) = self.value(row, how)?;
            let moving = kind == "VEL";
            if !(if moving { ["m/y", "m/yr"].contains(&text(row, 40, 4)?) } else { text(row, 40, 4)? == "m" }) { how.here("a unit that is not supported")?; }
            let names = [words(row, 19, 2)?, words(row, 22, 4)?];
            if station.is_none() { how.here("a station without a name")?; }
            let (pending, value) = if moving { (&mut self.velocity, value / YEAR) } else { (&mut self.position, value) };
            let Some(vector) = pending.add((station, names.clone()), (axis.as_bytes()[0] - b'X') as usize, value, how)? else { return Ok(true) };
            let Some(station) = station else { return unchecked(how, NO_STATION) };
            let station = &mut self.file.stations[station];
            let list = &mut station.solutions;
            let taken = |s: &Solution| if moving { s.velocity.is_some() } else { s.position.is_some() };
            let i = list.iter().rposition(|s| s.point == names[0] && s.number == names[1] && !taken(s)).unwrap_or_else(|| {
                let [point, number] = names;
                list.push(Solution { point, number, epoch, position: None, velocity: None });
                list.len() - 1
            });
            if moving { list[i].velocity = Some(vector); } else { list[i].position = Some(vector); list[i].epoch = epoch; }
            station.last[moving as usize] = Some(i);
            return Ok(true);
        }
        let motion = name.strip_prefix(['A', 'T']).filter(|n| matches!(*n, "EXP_E" | "LOG_E" | "EXP_N" | "LOG_N" | "EXP_U" | "LOG_U"));
        if let Some(motion) = motion { self.motion(row, name.starts_with('A'), motion, how)?; }
        Ok(motion.is_some())
    }

    /// An estimate, the station it is for and its date.
    fn value(&self, row: &Row, how: &mut Reading) -> Outcome<(f64, Option<usize>, Epoch)> { Ok((real(row, 47, 22)?, self.station(row, 14)?, self.dates.end(text(row, 27, 12)?, how)?)) }

    fn motion(&mut self, row: &Row, is_amplitude: bool, motion: &str, how: &mut Reading) -> Outcome<()> {
        let (value, station, date) = self.value(row, how)?;
        if station.is_none() { how.here("a station without a name")?; }
        let of = (station, motion.to_string());
        let (values, before) = &mut self.motion;
        let place = &mut values[!is_amplitude as usize];
        if before.as_ref().is_some_and(|b| *b != of) || !place.is_nan() || value.is_nan() { how.here(INCOMPLETE)?; }
        *place = if is_amplitude { value } else { value * YEAR };
        *before = Some(of);
        let [amplitude, relaxation] = *values;
        if (amplitude + relaxation).is_nan() { return Ok(()); }
        self.motion = NO_MOTION;
        let axis = match &motion[4..] { "E" => Axis::East, "N" => Axis::North, _ => Axis::Up };
        let Some(station) = station else { return unchecked(how, NO_STATION) };
        self.file.stations[station].post_seismic.push(PostSeismic { axis, logarithmic: motion.starts_with("LOG"), date, amplitude, relaxation });
        Ok(())
    }
}

impl Contents for Reader<'_> {
    fn header(&mut self, version: f64, dates: [&str; 3], how: &mut Reading) -> Outcome<()> { self.file.header.add(version, dates, &mut self.dates, how).map(|_| ()) }
    fn named(&self, block: usize) -> bool { block == 7 }

    fn line(&mut self, block: usize, row: &Row, how: &mut Reading) -> Outcome<bool> {
        match block {
            0 => {
                let (code, domes) = (words(row, 1, 4)?, words(row, 9, 9)?);
                let i = *self.index.entry(code.clone()).or_insert(self.file.stations.len());
                if i == self.file.stations.len() { self.file.stations.push(Station { code, ..Station::default() }); }
                self.file.stations[i].points.push([words(row, 6, 2)?, domes]);
            }
            1 => {
                let (station, span) = self.station_and_span(row, |s| s.antennas.is_empty(), how)?;
                let [name, radome, serial] = [words(row, 42, 16)?, words(row, 58, 4)?, words(row, 63, 5)?];
                let Some(station) = station else { return unchecked(how, NO_STATION) };
                let Some(span) = span else { return unchecked(how, NO_START) };
                self.file.stations[station].antennas.push(SiteAntenna { span, name, radome, serial, centers: Vec::new() });
            }
            2 | 3 => {
                let key = [words(row, 1, 16)?, words(row, 17, 4)?, words(row, 22, 5)?];
                let first = vector(row, 28, 6)?;
                let signals: &[_] = if block == 2 { &["G01", "G02"] } else { &["E01", "E05", "E06", "E07", "E08"] };
                self.center(&key, first, signals, how)?;
                if block == 2 || !text(row, 49, 6)?.is_empty() { self.center(&key, vector(row, 49, 6)?, signals, how)?; }
            }
            4 => {
                let (station, span) = self.station_and_span(row, |s| s.eccentricities.is_empty(), how)?;
                let system = text(row, 42, 3)?;
                let Some(station) = station else { return unchecked(how, NO_STATION) };
                let offset = vector(row, 46, 8)?;
                let known = matches!(system, "UNE" | "XYZ");
                if !known { how.here("eccentricities along unknown axes")?; }
                let Some(span) = span else { return unchecked(how, NO_START) };
                self.file.stations[station].eccentricities.push(Eccentricity { span, local: system == "UNE", known, offset });
            }
            5 => self.satellite(row, how)?,
            6 => {
                if self.station(row, 1)?.is_none() { self.dates.parse(text(row, 16, 12)?, true, how)?; return unchecked(how, NO_STATION); }
                if let (Some(station), Some(span)) = self.station_and_span(row, |_| false, how)? { self.file.stations[station].epochs.push(([words(row, 6, 2)?, words(row, 9, 4)?], span)); }
            }
            _ => return self.estimate(row, how),
        }
        Ok(true)
    }

    fn leave(&mut self, how: &mut Reading) -> Outcome<()> {
        if self.position.of.is_some() || self.velocity.of.is_some() || self.motion.1.is_some() || self.pending.is_some() { how.here(INCOMPLETE)?; }
        Ok(())
    }
}

struct BiasReader<'a> { utc: &'a Utc, dates: Dates<'a>, texts: [String; 3], file: BiasFile, /** By type of bias, satellite, station and signals. */ index: HashMap<(bool, SatId, [String; 3]), usize> }

impl BiasFile {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> { Self::parse_files([text], utc) }

    /// Reads several files into one, like [`Sinex::parse_files`]. All must have the same time system.
    pub fn parse_files<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc) -> Result<Self, Error> { Self::read(texts, utc, &mut Reading::strict()) }

    /// Reads several files into one, strictly or like Orekit, see [`crate::reading`]. Files with different time systems are for the second way: Orekit takes the system of the file
    /// before for the first line of the next one, and in the end that of the last one for the dates of all first lines.
    pub fn read<'a>(texts: impl IntoIterator<Item = &'a str>, utc: &Utc, how: &mut Reading) -> Result<Self, Error> {
        let header = Header { version: 0.0, created: Epoch(TimeOffset::NAN), start: None, end: None };
        let file = Self { header, sampling: None, spacing: None, method: String::new(), mode: None, time_system: None, series: Vec::new() };
        let mut reader = BiasReader { utc, dates: Dates { scale: FileScale::Utc(utc), start: None }, texts: Default::default(), file, index: HashMap::new() };
        let mut open = Open::default();
        for text in texts { blocks(text, "BIA", "%=ENDBIA", &["BIAS/DESCRIPTION", "BIAS/SOLUTION"], &mut open, &mut reader, how)?; }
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
    fn description(&mut self, row: &Row, how: &mut Reading) -> Outcome<bool> {
        match text(row, 1, 39)? {
            "OBSERVATION_SAMPLING" => self.file.sampling = Some(integer(row, 41, 12)?).filter(|&n| n != -1),
            "PARAMETER_SPACING" => self.file.spacing = Some(integer(row, 41, 12)?).filter(|&n| n != -1),
            "DETERMINATION_METHOD" => self.file.method = words(row, 41, 39)?,
            "BIAS_MODE" => self.file.mode = Some(words(row, 41, 39)?),
            "TIME_SYSTEM" => {
                let name = text(row, 41, 3)?;
                let scale = match name {
                    "UTC" | "TAI" => FileScale::any(name, self.utc).ok(),
                    "S" => Some(FileScale::Utc(self.utc)),
                    _ => letter(name).filter(|_| name.len() == 1).and_then(FileScale::of).and_then(|n| FileScale::named(n, self.utc)),
                };
                let Some(scale) = scale else { return fail(how, Error::new(Orekit::UnknownTimeSystem, [row.words(41, 3).into()])) };
                if !self.file.series.is_empty() && self.file.time_system.as_deref() != Some(name) { how.here("a time system after dates")?; }
                self.dates.scale = scale;
                self.file.time_system = Some(name.into());
                // the first line is in this scale too
                let h = &mut self.file.header;
                h.start = self.dates.parse(&self.texts[1], true, how)?;
                self.dates.start = h.start;
                h.end = Some(self.dates.end(&self.texts[2], how)?);
                h.created = self.dates.end(&self.texts[0], how)?;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn solution(&mut self, row: &Row, how: &mut Reading) -> Outcome<bool> {
        let kind = text(row, 1, 3)?;
        if !matches!(kind, "DSB" | "OSB") { return Ok(false); }
        let mut satellite = SatId::named(&words(row, 11, 3)?, how).ok_or(SAME)?;
        let station = words(row, 15, 9)?;
        let signals = [words(row, 25, 4)?, words(row, 30, 4)?];
        let span = self.dates.span(text(row, 35, 14)?, text(row, 50, 14)?, true, how)?;
        if signals[0].is_empty() { return Err(SAME); }
        let value = if signals[0].starts_with('C') { SPEED_OF_LIGHT } else { 1.0 } * with_unit(row, 65, 70, how)?;
        let Some(span) = span else { return unchecked(how, NO_START) };
        if !station.is_empty() && satellite.prn != -1 { how.here("a bias of both a satellite and a station")?; satellite.prn = -1; }
        let differential = kind == "DSB";
        let [signal, other] = signals;
        let other = differential.then_some(other);
        let key = (differential, satellite, [station.clone(), signal.clone(), other.clone().unwrap_or_default()]);
        let i = *self.index.entry(key).or_insert(self.file.series.len());
        if i == self.file.series.len() { self.file.series.push(BiasSeries { satellite, station, signal, other, biases: Vec::new() }); }
        self.file.series[i].biases.push(Bias { span, value });
        Ok(true)
    }
}

impl Contents for BiasReader<'_> {
    fn header(&mut self, version: f64, texts: [&str; 3], how: &mut Reading) -> Outcome<()> {
        let used = self.file.header.add(version, texts, &mut self.dates, how)?;
        for ((old, new), used) in self.texts.iter_mut().zip(texts).zip(used) { if used { *old = new.into(); } }
        Ok(())
    }

    fn named(&self, _: usize) -> bool { true }
    fn line(&mut self, block: usize, row: &Row, how: &mut Reading) -> Outcome<bool> { if block == 0 { self.description(row, how) } else { self.solution(row, how) } }
    fn leave(&mut self, _: &mut Reading) -> Outcome<()> { Ok(()) }
}
