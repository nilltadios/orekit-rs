//! RINEX clock files, versions 2.00 to 3.04: clocks of satellites and stations, and their interpolation.
//!
//! Follows Orekit's reader in what it accepts and in every value. Data would be lost or made up without a message in these files, which are refused, or read like
//! Orekit with [`ClockFile::read`]: those that end within the header or a clock, those with a negative number of values or
//! none, negative counts, dates without seconds, and reference clocks whose time ends before it starts.
use super::custom::{Definitions, ScaleOf};
use super::header::{system_of, FileScale, Row};
use super::observation::{applied, Applied, Join};
use super::rinex::{integer, number, scanned, scanned_integer, text};
use super::{Lines, ObsType, Program, Records, SatId};
use crate::ephemeris::window;
use crate::errors::{Error, Orekit, Part};
use crate::math::hermite::Hermite;
use crate::reading::Reading;
use crate::time::{Epoch, TimeOffset, Timeline, Utc};
use std::borrow::Cow;
use std::collections::HashMap;

const VERSIONS: [f64; 5] = [2.00, 3.00, 3.01, 3.02, 3.04];
/// A line of joined files that is no more than this (s) after another replaces it.
const SAME_DATE: f64 = 1.0e-6;
/// Years of the ITRF versions that a name such as IGS14 can stand for.
const ITRF: [i32; 14] = [2020, 2014, 2008, 2005, 2000, 1997, 1996, 1994, 1993, 1992, 1991, 1990, 1989, 1988];

/// What a line is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum ClockKind {
    /// Station clock, from analysis.
    Ar,
    /// Satellite clock.
    As,
    /// Station clock, from calibration.
    Cr,
    /// Discontinuity of a station clock.
    Dr,
}

impl ClockKind {
    fn parse(name: &str) -> Option<Self> { Some(match name { "AR" => Self::Ar, "AS" => Self::As, "CR" => Self::Cr, "DR" => Self::Dr, _ => return None }) }
    pub(super) fn name(self) -> &'static str { ["AR", "AS", "CR", "DR"][self as usize] }
}

/// A clock that others refer to.
#[derive(Clone, Debug)]
pub struct Reference { pub name: String, pub id: String, pub constraint: f64 }

/// A station and its position (m).
#[derive(Clone, Debug)]
pub struct Station { pub name: String, pub id: String, pub position: [f64; 3] }

#[derive(Clone, Debug, Default)]
pub struct Header {
    pub version: f64,
    /// Letter of the system, if there is one.
    pub system: Option<u8>,
    pub program: Option<Program>,
    pub types: Vec<(u8, Vec<ObsType>)>,
    /// Name of the time scale, empty if it is the UTC of SBAS.
    pub time_system: String,
    /// The time scale if a program defines it, not the format.
    pub own_scale: Option<ScaleOf>,
    /// TAI - UTC and GPS - UTC, 0 if not given.
    pub leap_seconds: [i32; 2],
    pub code_biases: Vec<Applied>,
    pub phase_variations: Vec<Applied>,
    pub kinds: Vec<ClockKind>,
    /// Name and number of a calibrated station.
    pub station: [String; 2],
    pub external_reference: String,
    /// Short and long name of the analysis center.
    pub center: [String; 2],
    /// Reference clocks from some date until that of the next entry.
    pub references: Vec<(Epoch, Vec<Reference>)>,
    pub frame: String,
    pub stations: Vec<Station>,
    pub satellites: Vec<SatId>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct ClockLine {
    pub date: Epoch,
    /// Where its values start.
    pub start: u32,
    /// Index of the clock.
    pub clock: u32,
    pub kind: ClockKind,
    /// Number of values, up to 6: bias (s), its sigma, rate, its sigma, acceleration (1/s) and its sigma.
    pub values: u8,
}

/// A clock of the file.
#[derive(Clone, Debug)]
pub struct Clock { pub name: String, /** Its lines in the order of time, as a range of [`ClockFile::order`]. */ pub lines: std::ops::Range<u32> }

#[derive(Clone, Debug, Default)]
pub struct ClockFile {
    pub header: Header,
    pub comments: Vec<(u32, String)>,
    pub clocks: Vec<Clock>,
    pub lines: Vec<ClockLine>,
    pub values: Vec<f64>,
    /// Numbers of the lines, sorted by clock and date.
    pub order: Vec<u32>,
}

impl ClockFile {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> { Self::parse_with(text, utc, None) }

    /// Reads a file whose types of observations and time system a program defines itself. The header has the names that the program gives them.
    pub fn parse_with(text: &str, utc: &Utc, own: Option<&Definitions>) -> Result<Self, Error> { Self::read(text, utc, own, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, utc: &Utc, own: Option<&Definitions>, how: &mut Reading) -> Result<Self, Error> {
        let mut reader = Reader { own, ..Reader::new(utc) };
        for raw in Lines(text) {
            reader.line += 1;
            if reader.read(raw, how).is_none() { return Err(how.error(reader.line as usize, raw)); }
        }
        let what = match reader.state { State::Data => return Ok(reader.finish()), State::More(_) => "the file ends within a clock", _ => "the file ends within its header" };
        how.lost(reader.line as usize, what)?;
        if let State::More(_) = reader.state { reader.drop_line(); }
        Ok(reader.finish())
    }

    /// Joins files into one with the clocks that all of them have, and the header of the earliest. At most `max_gap` seconds may be between two lines of a clock.
    /// A line replaces the one before if it is not later, usually the first one of a file and the last one of the file before.
    ///
    /// Data are lost without a message, as in Orekit: of files that start at the same date only the first given is used, and where files overlap, the last line of the
    /// earlier one is left out while the others of both are kept.
    pub fn splice(files: &[Self], max_gap: f64) -> Result<Self, Error> {
        let start = |f: &Self| f.lines.iter().map(|l| l.date).filter(|d| !d.0.is_nan()).min().unwrap_or(Epoch(TimeOffset::POS_INFINITY));
        let mut sorted: Vec<_> = files.iter().map(|f| (start(f), f)).collect();
        sorted.sort_by_key(|f| f.0);
        sorted.dedup_by_key(|f| f.0);
        let first = sorted.first().ok_or_else(|| Error::unchecked("no clock files to join"))?.1;
        let mut joined = Self { header: first.header.clone(), comments: first.comments.clone(), ..Self::default() };
        let header = &mut joined.header;
        let mut references = Timeline::always(Vec::new());
        for (_, file) in &sorted {
            let spans = &file.header.references;
            for (i, (start, list)) in spans.iter().enumerate().filter(|s| !s.1.1.is_empty()) {
                references.between(*start, spans.get(i + 1).map_or(Epoch::FUTURE_INFINITY, |s| s.0), list.clone());
            }
        }
        header.references = given(references);
        let everywhere = |name: &str| sorted.iter().all(|f| f.1.find(name).is_some());
        header.stations.retain(|s| everywhere(&s.name));
        header.satellites.retain(|s| everywhere(&s.to_string()));
        let stations: Vec<String> = header.stations.iter().map(|s| s.name.clone()).collect();
        let satellites: Vec<String> = header.satellites.iter().map(|s| s.to_string()).collect();
        for name in &stations { joined.append(name, 1 + satellites.contains(name) as usize, &sorted, max_gap)?; }
        for name in satellites.iter().filter(|s| !stations.contains(s)) { joined.append(name, 1, &sorted, max_gap)?; }
        Ok(joined)
    }

    /// Adds a clock with its lines of all files, twice if a station has the name of a satellite.
    fn append(&mut self, name: &str, times: usize, files: &[(Epoch, &Self)], max_gap: f64) -> Result<(), Error> {
        let (clock, start) = (self.clocks.len() as u32, self.lines.len());
        for (_, file) in files {
            let index = file.find(name).map(|i| i as u32);
            for line in file.lines.iter().filter(|l| Some(l.clock) == index) {
                if let Some(last) = self.lines[start..].last() {
                    let step = line.date.since(last.date);
                    if step > max_gap { return Err(Error::new(Orekit::TooLongTimeGapBetweenDataPoints, [step.into()])); }
                    // so does a line next to a date that is not a number
                    if step.is_nan() || step <= SAME_DATE { self.lines.pop(); }
                }
                let values = &file.values[line.start as usize..][..line.values as usize];
                self.lines.push(ClockLine { start: self.values.len() as u32, clock, ..*line });
                self.values.extend(values);
            }
        }
        if times > 1 { self.lines.extend_from_within(start..); }
        let lines = start as u32..self.lines.len() as u32;
        self.order.extend(lines.clone());
        self.order[start..].sort_by_key(|&i| self.lines[i as usize].date.chronological());
        self.clocks.push(Clock { name: name.into(), lines });
        Ok(())
    }

    pub fn find(&self, name: &str) -> Option<usize> { self.clocks.iter().position(|c| c.name == name) }

    /// Bias, rate and acceleration of a clock, interpolated through `samples` lines with what each of them gives. None before the first
    /// line, after the last one, if there are too few, or if two of those used have the same date.
    pub fn offset(&self, clock: usize, samples: usize, date: Epoch) -> Option<[f64; 3]> {
        let range = &self.clocks.get(clock)?.lines;
        let (order, at) = (&self.order[range.start as usize..range.end as usize], |&i: &u32| self.lines[i as usize].date);
        let lines = window(order, samples.max(1), date, at)?;
        match lines.len() {
            ..=5 => self.interpolate::<16>(lines, date),
            ..=21 => self.interpolate::<64>(lines, date),
            ..=85 => self.interpolate::<256>(lines, date),
            _ => None,
        }
    }

    fn interpolate<const N: usize>(&self, lines: &[u32], date: Epoch) -> Option<[f64; 3]> {
        let mut h = Hermite::<N, 1>::new();
        let mut last = f64::NAN;
        for &i in lines {
            let line = &self.lines[i as usize];
            let x = line.date.since(date);
            if x == last { return None; }
            last = x;
            let v = &self.values[line.start as usize..][..line.values as usize];
            let [rate, acceleration] = [2, 4].map(|k| v.get(k).copied().unwrap_or(f64::NAN));
            let rows = if rate.is_nan() { 1 } else if acceleration.is_nan() { 2 } else { 3 };
            h.add(x, &[[v.first().copied().unwrap_or(0.0)], [rate], [0.5 * acceleration]][..rows]);
        }
        Some(h.at_zero::<3>().map(|[v]| v))
    }

    /// Everything but the clocks themselves, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        let h = &self.header;
        r.add("version", &[&h.version, &h.system.map_or(String::new(), |s| (s as char).into())]);
        r.maybe("program", &h.program);
        for (system, types) in &h.types { r.add("types", &[&(*system as char), &Join(types)]); }
        r.add("time system", &[&h.time_system]);
        r.add("leap seconds", &[&h.leap_seconds[0], &h.leap_seconds[1]]);
        applied(&mut r, &h.code_biases, &h.phase_variations);
        r.add("kinds", &[&h.kinds.iter().map(|k| k.name()).collect::<Vec<_>>().join(",")]);
        r.add("station", &[&h.station[0], &h.station[1]]);
        r.add("external reference", &[&h.external_reference]);
        r.add("center", &[&h.center[0], &h.center[1]]);
        for (start, list) in &h.references {
            r.add("references", &[start, &list.len()]);
            for c in list { r.add("reference", &[&c.name, &c.id, &c.constraint]); }
        }
        r.add("frame", &[&h.frame]);
        for s in &h.stations { r.add("position", &[&s.name, &s.id, &s.position]); }
        r.add("satellites", &[&Join(&h.satellites)]);
        for (line, comment) in &self.comments { r.add("comment", &[&(*line as usize), comment]); }
        for c in &self.clocks { r.add("clock", &[&c.name, &((c.lines.end - c.lines.start) as usize)]); }
        r
    }
}

#[derive(Clone, Copy, PartialEq)]
enum State {
    Version,
    Header,
    /// A list of observation types goes on.
    Types,
    Data,
    /// This many values of a clock are to come.
    More(usize),
}

struct Reader<'a> {
    utc: &'a Utc,
    own: Option<&'a Definitions<'a>>,
    file: ClockFile,
    state: State,
    line: u32,
    scale: Option<FileScale<'a>>,
    system: u8,
    /// Number of types to come of a list; one below zero, which is an error, stays.
    types: i32,
    /// Reference clocks not yet in the header, their time, and all others.
    references: Vec<Reference>,
    all_references: Timeline<Vec<Reference>>,
    time: Option<(Epoch, Epoch)>,
    stations: i32,
    satellites: i32,
    clocks: HashMap<String, u32>,
    /// The previous date and its text.
    previous: (String, Epoch),
}

/// What is in the columns of the labels. Java asks there without looking at the length of the line.
fn label<'b>(row: &'b Row, column: usize, how: &mut Reading) -> Option<&'b str> { row.label(column).or_else(|| how.fail_unchecked("a header line that ends before its label")) }

impl<'a> Reader<'a> {
    fn new(utc: &'a Utc) -> Self {
        let mut file = ClockFile::default();
        file.header.version = f64::NAN;
        Self { utc, own: None, file, state: State::Version, line: 0, scale: None, system: 0, types: 0, references: Vec::new(), all_references: Timeline::always(Vec::new()), time: None,
            stations: 0, satellites: 0, clocks: HashMap::new(), previous: ("\n".into(), Epoch(TimeOffset::NAN)) }
    }

    /// Notes something that Orekit reads with a loss; `None` if that ends the reading.
    fn note(&self, how: &mut Reading, what: &'static str) -> Option<()> { how.note(self.line, what).ok() }

    fn read(&mut self, raw: &str, how: &mut Reading) -> Option<()> {
        self.state = match self.state {
            State::Version => self.version(&Row::new(raw), how)?,
            State::Header => self.header(&Row::new(raw), how)?,
            State::Types => { let row = Row::new(raw); if label(&row, self.label(), how)? != "SYS / # / OBS TYPES" { return None; } self.types(&row, how)? }
            State::Data => self.data(&Row::new(raw), how)?,
            State::More(n) => {
                let next = self.values(&Row::new(raw).plain, if self.newest() { 3 } else { 0 }, n, 4)?;
                if n > 4 { return how.fail_unchecked("a clock with more than six values"); }
                next
            }
        };
        Some(())
    }

    /// Whether the file has the wider columns of version 3.04.
    fn newest(&self) -> bool { self.file.header.version >= 3.04 }
    fn label(&self) -> usize { if self.newest() { 65 } else { 60 } }
    /// Characters in the name of a station.
    fn name(&self) -> usize { if self.newest() { 9 } else { 4 } }

    fn version(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        const LABEL: &str = "RINEX VERSION / TYPE";
        if label(row, 60, how)? != LABEL && label(row, 65, how)? != LABEL { return None; }
        let version = row.real(0, 9)?;
        if !VERSIONS.iter().any(|v| (version - v).abs() < 1.0e-4) { return how.fail(Error::new(Orekit::UnsupportedFileFormatVersion, [version.into(), Part::File, "2.0, 3.0, 3.01, 3.02, 3.04".into()])); }
        self.file.header.version = version;
        let (kind, system) = if self.newest() { (21, 42) } else { (20, 40) };
        if row.plain.as_bytes()[kind] != b'C' { return how.fail(Error::new(Orekit::WrongParsingType, [Part::File])); }
        let system = row.words(system, 1);
        self.file.header.system = if system.is_empty() { None } else { Some(how.part(system_of(&system))?) };
        if version < 3.0 {
            self.file.header.system = Some(b'G');
            self.time_system("GPS", how)?;
            // the scale may be another one, but not the name
            self.file.header.time_system = "GPS".into();
        }
        Some(State::Header)
    }

    fn time_system(&mut self, name: &str, how: &mut Reading) -> Option<()> {
        let (key, scale) = match self.own {
            Some(own) => { let Some((key, scale)) = (own.systems)(name) else { return how.fail(Error::new(Orekit::UnknownTimeSystem, [name.into()])) }; self.file.header.own_scale = Some(scale); (key, scale.file(self.utc)) }
            None => (name.to_string(), how.part(FileScale::any(name, self.utc))?),
        };
        self.scale = Some(scale);
        self.file.header.time_system = key;
        Some(())
    }

    fn header(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let (end, name, newest) = (self.label(), self.name(), self.newest());
        let h = &mut self.file.header;
        match label(row, end, how)? {
            "PGM / RUN BY / DATE" => {
                let [a, b, c] = if newest { [(0, 19), (21, 19), (42, 21)] } else { [(0, 20), (20, 20), (40, 20)] };
                h.program = Some(how.part(Program::new(row.words(a.0, a.1), row.words(b.0, b.1), row.text(c.0, c.1), self.utc))?);
            }
            "COMMENT" => self.file.comments.push((self.line, row.words(0, 60))),
            "SYS / # / OBS TYPES" => {
                if self.types == 0 { (self.system, self.types) = (how.part(system_of(&row.words(0, 1)))?, row.integer(3, 3)?); }
                // Orekit ignores this list and all after it
                if self.types < 0 { self.note(how, "a negative count")?; }
                return self.types(row, how);
            }
            "TIME SYSTEM ID" => self.time_system(&row.words(3, 3), how)?,
            "LEAP SECONDS" => h.leap_seconds[0] = row.integer(0, 6)?,
            "LEAP SECONDS GNSS" if newest => h.leap_seconds[1] = row.integer(0, 6)?,
            l @ ("SYS / DCBS APPLIED" | "SYS / PCVS APPLIED") => {
                let system = if row.text(0, 1).is_empty() { h.system.unwrap_or(b' ') } else { how.part(system_of(&row.words(0, 1)))? };
                let list = if l.contains("DCBS") { &mut h.code_biases } else { &mut h.phase_variations };
                list.push(Applied { system, program: row.words(2, 18), source: row.words(20, end - 20) });
            }
            "# / TYPES OF DATA" => {
                let n = row.integer(0, 6)?;
                if n < 1 { return None; }
                for i in 0..n as usize {
                    let start = 10 + 6 * i;
                    if row.plain.len() <= start { return how.fail_unchecked("fewer types of data than their number"); }
                    h.kinds.push(how.part(kind(row.words(start, 4)))?);
                }
            }
            "STATION NAME / NUM" => {
                let all = row.words(0, end);
                let mut words = all.split_ascii_whitespace().map(String::from);
                let (Some(name), Some(number)) = (words.next(), words.next()) else { return how.fail_unchecked("a station without a name or a number") };
                h.station = [name, number];
            }
            "STATION CLK REF" => h.external_reference = row.words(0, end),
            "ANALYSIS CENTER" => h.center = [row.words(0, 3), row.words(5, end - 5)],
            "# OF CLK REF" => {
                self.add_references(how)?;
                self.time = Some(self.time_of_references(row.text(7, end - 7), how)?);
            }
            "ANALYSIS CLK REF" => {
                let constraint = row.real(name + 36, 19)?;
                self.references.push(Reference { name: row.words(0, name), id: row.words(name + 1, 20), constraint: if constraint.is_nan() { 0.0 } else { constraint } });
            }
            "# OF SOLN STA / TRF" => {
                self.stations = row.integer(0, 6)?;
                let frame: String = row.words(10, end - 10).chars().take_while(|c| c.is_alphanumeric()).collect();
                how.part(check_frame(&frame))?;
                h.frame = frame;
            }
            "SOLN STA NAME / NUM" => {
                let mm = |start| { let s = row.text(name + start, 11); if s.is_empty() { Some(0) } else { s.parse::<i64>().ok() } };
                let position = [mm(21)? as f64 * 0.001, mm(33)? as f64 * 0.001, mm(45)? as f64 * 0.001];
                let station = Station { name: row.words(0, name), id: row.words(name + 1, 20), position };
                if h.stations.iter().all(|s| s.name != station.name) { h.stations.push(station); }
            }
            "# OF SOLN SATS" => self.satellites = row.integer(0, 6)?,
            "PRN LIST" => for i in 0..if newest { 16 } else { 15 } {
                let code = row.text(4 * i, 3);
                if code.is_empty() { break; }
                let satellite = SatId::named(code, how)?;
                if !h.satellites.contains(&satellite) { h.satellites.push(satellite); }
            },
            "END OF HEADER" => { self.end_of_header(how)?; return Some(State::Data); }
            _ => return None,
        }
        Some(State::Header)
    }

    fn types(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let (first, most) = if self.newest() { (8, 14) } else { (7, 13) };
        if self.types <= 0 { return Some(State::Header); }
        let list = &mut self.file.header.types;
        let i = list.iter().position(|t| t.0 == self.system).unwrap_or_else(|| { list.push((self.system, Vec::new())); list.len() - 1 });
        let n = self.types.min(most);
        for k in 0..n as usize {
            let name = row.text(first + 4 * k, 3);
            let known = match self.own { Some(own) => (own.types)(name).map(|t| t.name), None => ObsType::parse(name).filter(ObsType::exists) };
            let Some(known) = known else { return how.fail_unchecked(format!("unknown type of observation {name}")) };
            list[i].1.push(known);
        }
        self.types -= n;
        Some(if self.types > 0 { State::Types } else { State::Header })
    }

    fn time_of_references(&mut self, text: &str, how: &mut Reading) -> Option<(Epoch, Epoch)> {
        if text.is_empty() { return Some((Epoch(TimeOffset::NEG_INFINITY), Epoch(TimeOffset::POS_INFINITY))); }
        // files older than version 3.02 do not say which scale this is
        let scale = if self.file.header.version < 3.02 { Some(FileScale::Gps) } else { self.scale };
        let mut words = text.split_ascii_whitespace();
        let mut date = || {
            let mut date = [0; 5];
            for n in &mut date { *n = scanned_integer(words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?)?; }
            let second = scanned(words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?)?;
            // Java looks at the date before it misses the scale
            let epoch = how.part(scale.unwrap_or(FileScale::Gps).calendar(date, second))?;
            if scale.is_some() { Some(epoch) } else { how.fail_unchecked("a date before the time system") }
        };
        Some((date()?, date()?))
    }

    fn add_references(&mut self, how: &mut Reading) -> Option<()> {
        if self.references.is_empty() { return Some(()); }
        let Some((start, end)) = self.time else { return how.fail_unchecked("reference clocks before their number") };
        if start >= end { self.note(how, "reference clocks whose time ends before it starts")?; }
        self.all_references.between(start, end, std::mem::take(&mut self.references));
        Some(())
    }

    fn end_of_header(&mut self, how: &mut Reading) -> Option<()> {
        self.add_references(how)?;
        if self.scale.is_none() {
            // the system of all satellites, if there is only one
            let satellites = &self.file.header.satellites;
            let Some(system) = satellites.first().map(|s| s.system).filter(|system| satellites.iter().all(|s| s.system == *system)) else { return how.fail(Error::new(Orekit::MissingTimeSystemDefinition, [Part::File])) };
            if system == b'S' { self.scale = Some(FileScale::Utc(self.utc)); } else {
                let Some(name) = FileScale::of(system) else { return how.fail(Error::new(Orekit::UnknownTimeSystem, [char::from(system).to_string().into()])) };
                self.scale = FileScale::named(name, self.utc);
                self.file.header.time_system = name.into();
            }
        }
        let h = &self.file.header;
        for (error, expected, found) in [(Orekit::WrongStationsNumber, self.stations, h.stations.len()), (Orekit::WrongSatellitesNumber, self.satellites, h.satellites.len())] {
            if expected as i64 != found as i64 { return how.fail(Error::new(error, [Part::File, expected.into(), found.into()])); }
        }
        Some(())
    }

    fn data(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let line: &str = &row.plain;
        if line.is_empty() { return how.fail_unchecked("an empty line"); }
        if line.starts_with(' ') { return None; }
        let kind = match ClockKind::parse(line.get(..2)?) { Some(kind) => kind, None => return how.fail(Error::new(Orekit::UnknownClockDataType, [row.original(0, 2).into()])) };
        let (width, start) = if self.newest() { (9, 13) } else { (4, 8) };
        let date = line.get(start..line.len().min(start + 26)).unwrap_or("");
        if date != self.previous.0 {
            let i = |k: usize, width| integer(date, k, width);
            let second = match text(date, 16, 10) {
                "" => { self.note(how, "a date without seconds")?; f64::NAN }
                second => number(&second.replace('D', "E"))?,
            };
            let epoch = how.part(self.scale?.calendar([i(0, 4)?, i(4, 4)?, i(7, 3)?, i(10, 3)?, i(13, 3)?], second))?;
            self.previous = (date.to_string(), epoch);
        }
        let n = integer(line, start + 27, 2)?;
        if n < 1 { self.note(how, "a clock without values")?; }
        if n < 0 { return Some(State::Data); }
        // Orekit fails at the next line only
        if n > 6 { self.note(how, "a clock with more than six values")?; }
        let clock = self.clock(row, width);
        let first = self.file.values.len().try_into().ok()?;
        self.file.lines.push(ClockLine { date: self.previous.1, start: first, clock, kind, values: n.min(6) as u8 });
        self.values(line, start + 32, n as usize, 2)
    }

    /// The index of a clock, often the one after that of the previous line.
    fn clock(&mut self, row: &Row, width: usize) -> u32 {
        let name = if row.is_ascii() { Cow::Borrowed(row.text(3, width)) } else { row.words(3, width).into() };
        let next = self.file.lines.last().map_or(0, |l| l.clock as usize + 1);
        if let Some(i) = [next, 0].into_iter().find(|&i| self.file.clocks.get(i).is_some_and(|c| c.name == name)) { return i as u32; }
        if let Some(&i) = self.clocks.get(&*name) { return i; }
        let clock = self.file.clocks.len() as u32;
        self.clocks.insert(name.to_string(), clock);
        self.file.clocks.push(Clock { name: name.into(), lines: 0..0 });
        clock
    }

    /// Reads up to `most` of the `n` values to come.
    fn values(&mut self, line: &str, start: usize, n: usize, most: usize) -> Option<State> {
        let step = if self.newest() { 21 } else { 20 };
        for k in 0..n.min(most) {
            let s = text(line, start + k * step, 19);
            self.file.values.push(super::header::field_real(s.as_bytes())?);
        }
        Some(if n > most { State::More(n - most) } else { State::Data })
    }

    /// Takes back the last line, and its clock if that has no other.
    fn drop_line(&mut self) {
        let file = &mut self.file;
        let Some(line) = file.lines.pop() else { return };
        file.values.truncate(line.start as usize);
        if line.clock as usize + 1 == file.clocks.len() && file.lines.iter().all(|l| l.clock != line.clock) { file.clocks.pop(); }
    }

    fn finish(self) -> ClockFile {
        let mut file = self.file;
        file.header.references = given(self.all_references);
        // by clock, and those of a clock in the order of time, in which they mostly are already
        let mut starts = vec![0u32; file.clocks.len() + 1];
        for l in &file.lines { starts[l.clock as usize + 1] += 1; }
        for i in 1..starts.len() { starts[i] += starts[i - 1]; }
        let mut next = starts.clone();
        file.order = vec![0; file.lines.len()];
        for (i, l) in file.lines.iter().enumerate() {
            let place = &mut next[l.clock as usize];
            file.order[*place as usize] = i as u32;
            *place += 1;
        }
        for (clock, range) in file.clocks.iter_mut().zip(starts.windows(2)) {
            clock.lines = range[0]..range[1];
            file.order[range[0] as usize..range[1] as usize].sort_by_key(|&i| file.lines[i as usize].date.chronological());
        }
        file
    }
}

/// Reference clocks as they are in the header; nothing if there are none.
fn given(references: Timeline<Vec<Reference>>) -> Vec<(Epoch, Vec<Reference>)> {
    let spans = references.into_spans();
    if spans.len() == 1 && spans[0].1.is_empty() { Vec::new() } else { spans }
}

/// A kind in the header.
fn kind(name: String) -> Result<ClockKind, Error> { ClockKind::parse(&name).ok_or_else(|| Error::new(Orekit::UnknownClockDataType, [name.into()])) }

/// An error if Orekit finds no frame for the name; only those with a year can fail.
fn check_frame(name: &str) -> Result<(), Error> {
    let name = name.to_uppercase();
    let Some((family, year)) = name.len().checked_sub(2).and_then(|n| name.split_at_checked(n)) else { return Ok(()) };
    if !matches!(family, "IER" | "ITR" | "ITRF" | "IGS" | "IGB" | "IGC" | "SLR") { return Ok(()); }
    let Ok(year) = year.parse::<i32>() else { return Ok(()) };
    if ITRF.contains(&(year + if year > 87 { 1900 } else { 2000 })) { Ok(()) } else { Err(Error::new(Orekit::NoSuchItrfFrame, [year.into()])) }
}
