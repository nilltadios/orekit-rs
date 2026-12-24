//! RINEX clock files, versions 2.00 to 3.04: clocks of satellites and stations, and their interpolation.
//!
//! Follows Orekit's reader in what it accepts and in every value. These files are refused, although Orekit reads them, because data
//! would be lost or made up without a message: those that end within the header or a clock, those with a negative number of values,
//! none or more than six, negative counts, dates without seconds, and reference clocks whose time ends before it starts.
use super::custom::{Definitions, ScaleOf};
use super::header::{letter, FileScale, Row};
use super::observation::{applied, Applied, Join};
use super::rinex::{integer, number, text};
use super::{Lines, ObsType, Program, Records, SatId};
use crate::ephemeris::window;
use crate::math::hermite::Hermite;
use crate::time::{DateTime, Epoch, TimeOffset, Utc};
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
    /// Number of values, 1 to 6: bias (s), its sigma, rate, its sigma, acceleration (1/s) and its sigma.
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
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> { Self::parse_with(text, utc, None) }

    /// Reads a file whose types of observations and time system a program defines itself. The header has the names that the program gives them.
    pub fn parse_with(text: &str, utc: &Utc, own: Option<&Definitions>) -> Result<Self, String> {
        let mut reader = Reader { own, ..Reader::new(utc) };
        for (i, raw) in Lines(text).enumerate() {
            reader.read(raw, i as u32 + 1).ok_or_else(|| {
                let why = if reader.why.is_empty() { String::new() } else { format!(" ({})", reader.why) };
                format!("cannot read RINEX clock line {}{why}: {raw}", i + 1)
            })?;
        }
        match reader.state {
            State::Data => Ok(reader.finish()),
            State::More(_) => Err("the RINEX clock file ends within a clock".into()),
            _ => Err("the RINEX clock file ends within its header".into()),
        }
    }

    /// Joins files into one with the clocks that all of them have, and the header of the earliest. At most `max_gap` seconds may be between two lines of a clock.
    /// A line replaces the one before if it is not later, usually the first one of a file and the last one of the file before.
    ///
    /// Data are lost without a message, as in Orekit: of files that start at the same date only the first given is used, and where files overlap, the last line of the
    /// earlier one is left out while the others of both are kept.
    pub fn splice(files: &[Self], max_gap: f64) -> Result<Self, String> {
        let start = |f: &Self| f.lines.iter().map(|l| l.date).min().unwrap_or(Epoch(TimeOffset::POS_INFINITY));
        let mut sorted: Vec<_> = files.iter().map(|f| (start(f), f)).collect();
        sorted.sort_by_key(|f| f.0);
        sorted.dedup_by_key(|f| f.0);
        let first = sorted.first().ok_or("no clock files to join")?.1;
        let mut joined = Self { header: first.header.clone(), comments: first.comments.clone(), ..Self::default() };
        let header = &mut joined.header;
        header.references.clear();
        for (_, file) in &sorted {
            let spans = &file.header.references;
            for (i, (start, list)) in spans.iter().enumerate().filter(|s| !s.1.1.is_empty()) {
                add_span(&mut header.references, *start, spans.get(i + 1).map_or(Epoch(TimeOffset::POS_INFINITY), |s| s.0), list.clone());
            }
        }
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
    fn append(&mut self, name: &str, times: usize, files: &[(Epoch, &Self)], max_gap: f64) -> Result<(), String> {
        let (clock, start) = (self.clocks.len() as u32, self.lines.len());
        for (_, file) in files {
            let index = file.find(name).map(|i| i as u32);
            for line in file.lines.iter().filter(|l| Some(l.clock) == index) {
                if let Some(last) = self.lines[start..].last() {
                    let step = line.date.since(last.date);
                    if step > max_gap { return Err(format!("{name} has no data for {step} s, more than allowed")); }
                    if step <= SAME_DATE { self.lines.pop(); }
                }
                let values = &file.values[line.start as usize..][..line.values as usize];
                self.lines.push(ClockLine { start: self.values.len() as u32, clock, ..*line });
                self.values.extend(values);
            }
        }
        if times > 1 { self.lines.extend_from_within(start..); }
        let lines = start as u32..self.lines.len() as u32;
        self.order.extend(lines.clone());
        self.order[start..].sort_by_key(|&i| self.lines[i as usize].date);
        self.clocks.push(Clock { name: name.into(), lines });
        Ok(())
    }

    pub fn find(&self, name: &str) -> Option<usize> { self.clocks.iter().position(|c| c.name == name) }

    /// Bias, rate and acceleration of a clock, interpolated through `samples` lines with what each of them gives. None before the first
    /// line, after the last one, if there are too few, or if two of those used have the same date.
    pub fn offset(&self, clock: usize, samples: usize, date: Epoch) -> Option<[f64; 3]> {
        let range = &self.clocks.get(clock)?.lines;
        let lines = window(&self.order[range.start as usize..range.end as usize], samples.max(1), date, |&i| self.lines[i as usize].date)?;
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
            h.add(x, &[[v[0]], [rate], [0.5 * acceleration]][..rows]);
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
    /// A list of observation types goes on, with this many.
    Types(usize),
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
    /// Why a file was refused, if Orekit reads it.
    why: &'static str,
    scale: Option<FileScale<'a>>,
    system: u8,
    /// Reference clocks not yet in the header, and their time.
    references: Vec<Reference>,
    time: Option<(Epoch, Epoch)>,
    stations: i32,
    satellites: i32,
    clocks: HashMap<String, u32>,
    /// The previous date and its text.
    previous: (String, Epoch),
}

impl<'a> Reader<'a> {
    fn new(utc: &'a Utc) -> Self {
        Self { utc, own: None, file: ClockFile::default(), state: State::Version, line: 0, why: "", scale: None, system: 0, references: Vec::new(), time: None, stations: 0, satellites: 0,
            clocks: HashMap::new(), previous: (String::new(), Epoch(TimeOffset::NAN)) }
    }

    /// Refuses a file that Orekit reads.
    fn refuse<T>(&mut self, why: &'static str) -> Option<T> { self.why = why; None }

    fn read(&mut self, raw: &str, line: u32) -> Option<()> {
        self.line = line;
        self.state = match self.state {
            State::Version => self.version(&Row::new(raw))?,
            State::Header => self.header(&Row::new(raw))?,
            State::Types(n) => { let row = Row::new(raw); if row.label(self.label())? != "SYS / # / OBS TYPES" { return None; } self.types(&row, n)? }
            State::Data => self.data(&Row::new(raw))?,
            State::More(n) => self.values(&Row::new(raw).plain, if self.newest() { 3 } else { 0 }, n, 4)?,
        };
        Some(())
    }

    /// Whether the file has the wider columns of version 3.04.
    fn newest(&self) -> bool { self.file.header.version >= 3.04 }
    fn label(&self) -> usize { if self.newest() { 65 } else { 60 } }
    /// Characters in the name of a station.
    fn name(&self) -> usize { if self.newest() { 9 } else { 4 } }

    fn version(&mut self, row: &Row) -> Option<State> {
        const LABEL: &str = "RINEX VERSION / TYPE";
        if row.label(60)? != LABEL && row.label(65) != Some(LABEL) { return None; }
        let version = row.real(0, 9)?;
        if !VERSIONS.iter().any(|v| (version - v).abs() < 1.0e-4) { return None; }
        self.file.header.version = version;
        let (kind, system) = if self.newest() { (21, 42) } else { (20, 40) };
        if row.plain.as_bytes()[kind] != b'C' { return None; }
        let system = row.text(system, 1);
        self.file.header.system = if system.is_empty() { None } else { Some(letter(system)?) };
        if version < 3.0 {
            self.file.header.system = Some(b'G');
            self.time_system("GPS")?;
            // the scale may be another one, but not the name
            self.file.header.time_system = "GPS".into();
        }
        Some(State::Header)
    }

    fn time_system(&mut self, name: &str) -> Option<()> {
        let (key, scale) = match self.own {
            Some(own) => { let (key, scale) = (own.systems)(name)?; self.file.header.own_scale = Some(scale); (key, scale.file(self.utc)) }
            None => (name.to_string(), FileScale::any(name, self.utc)?),
        };
        self.scale = Some(scale);
        self.file.header.time_system = key;
        Some(())
    }

    fn header(&mut self, row: &Row) -> Option<State> {
        let (end, name, newest) = (self.label(), self.name(), self.newest());
        let h = &mut self.file.header;
        match row.label(end)? {
            "PGM / RUN BY / DATE" => {
                let [a, b, c] = if newest { [(0, 19), (21, 19), (42, 21)] } else { [(0, 20), (20, 20), (40, 20)] };
                h.program = Some(Program::new(row.words(a.0, a.1), row.words(b.0, b.1), row.text(c.0, c.1), self.utc)?);
            }
            "COMMENT" => self.file.comments.push((self.line, row.words(0, 60))),
            "SYS / # / OBS TYPES" => {
                self.system = letter(row.text(0, 1))?;
                let n = row.integer(3, 3)?;
                if n < 0 { return self.refuse("a negative count"); }
                return self.types(row, n as usize);
            }
            "TIME SYSTEM ID" => self.time_system(row.text(3, 3))?,
            "LEAP SECONDS" => h.leap_seconds[0] = row.integer(0, 6)?,
            "LEAP SECONDS GNSS" if newest => h.leap_seconds[1] = row.integer(0, 6)?,
            l @ ("SYS / DCBS APPLIED" | "SYS / PCVS APPLIED") => {
                let system = if row.text(0, 1).is_empty() { h.system.unwrap_or(b' ') } else { letter(row.text(0, 1))? };
                let list = if l.contains("DCBS") { &mut h.code_biases } else { &mut h.phase_variations };
                list.push(Applied { system, program: row.words(2, 18), source: row.words(20, end - 20) });
            }
            "# / TYPES OF DATA" => {
                let n = row.integer(0, 6)?;
                if n < 1 { return None; }
                for i in 0..n as usize { h.kinds.push(ClockKind::parse(row.text(10 + 6 * i, 4))?); }
            }
            "STATION NAME / NUM" => {
                let all = row.words(0, end);
                let mut words = all.split_ascii_whitespace().map(String::from);
                h.station = [words.next()?, words.next()?];
            }
            "STATION CLK REF" => h.external_reference = row.words(0, end),
            "ANALYSIS CENTER" => h.center = [row.words(0, 3), row.words(5, end - 5)],
            "# OF CLK REF" => {
                self.add_references()?;
                self.time = Some(self.time_of_references(row.text(7, end - 7))?);
            }
            "ANALYSIS CLK REF" => {
                let constraint = row.real(name + 36, 19)?;
                self.references.push(Reference { name: row.words(0, name), id: row.words(name + 1, 20), constraint: if constraint.is_nan() { 0.0 } else { constraint } });
            }
            "# OF SOLN STA / TRF" => {
                self.stations = row.integer(0, 6)?;
                let frame: String = row.words(10, end - 10).chars().take_while(|c| c.is_alphanumeric()).collect();
                if !known_frame(&frame) { return None; }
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
                let satellite = SatId::parse(code)?;
                if !h.satellites.contains(&satellite) { h.satellites.push(satellite); }
            },
            "END OF HEADER" => { self.end_of_header()?; return Some(State::Data); }
            _ => return None,
        }
        Some(State::Header)
    }

    fn types(&mut self, row: &Row, n: usize) -> Option<State> {
        let (first, most) = if self.newest() { (8, 14) } else { (7, 13) };
        if n == 0 { return Some(State::Header); }
        let list = &mut self.file.header.types;
        let i = list.iter().position(|t| t.0 == self.system).unwrap_or_else(|| { list.push((self.system, Vec::new())); list.len() - 1 });
        for k in 0..n.min(most) { list[i].1.push(match self.own { Some(own) => (own.types)(row.text(first + 4 * k, 3))?.name, None => ObsType::parse(row.text(first + 4 * k, 3)).filter(ObsType::exists)? }); }
        Some(if n > most { State::Types(n - most) } else { State::Header })
    }

    fn time_of_references(&mut self, text: &str) -> Option<(Epoch, Epoch)> {
        if text.is_empty() { return Some((Epoch(TimeOffset::NEG_INFINITY), Epoch(TimeOffset::POS_INFINITY))); }
        // files older than version 3.02 do not say which scale this is
        let scale = if self.file.header.version < 3.02 { FileScale::Gps } else { self.scale? };
        let mut words = text.split_ascii_whitespace();
        let mut date = || {
            let mut i = || words.next()?.parse::<i32>().ok();
            let (year, month, day, hour, minute) = (i()?, i()?, i()?, i()?, i()?);
            scale.epoch(&DateTime::new(year, month, day, hour, minute, words.next()?.parse().ok()?)?)
        };
        Some((date()?, date()?))
    }

    fn add_references(&mut self) -> Option<()> {
        if self.references.is_empty() { return Some(()); }
        let (start, end) = self.time?;
        if start >= end { return self.refuse("reference clocks whose time ends before it starts"); }
        add_span(&mut self.file.header.references, start, end, std::mem::take(&mut self.references));
        Some(())
    }

    fn end_of_header(&mut self) -> Option<()> {
        self.add_references()?;
        if self.scale.is_none() {
            // the system of all satellites, if there is only one
            let system = self.file.header.satellites.first()?.system;
            if self.file.header.satellites.iter().any(|s| s.system != system) { return None; }
            if system == b'S' { self.scale = Some(FileScale::Utc(self.utc)); } else {
                let name = FileScale::of(system)?;
                self.scale = FileScale::named(name, self.utc);
                self.file.header.time_system = name.into();
            }
        }
        let h = &self.file.header;
        (self.stations as i64 == h.stations.len() as i64 && self.satellites as i64 == h.satellites.len() as i64).then_some(())
    }

    fn data(&mut self, row: &Row) -> Option<State> {
        let line: &str = &row.plain;
        let kind = ClockKind::parse(line.get(..2)?)?;
        let (width, start) = if self.newest() { (9, 13) } else { (4, 8) };
        let date = line.get(start..line.len().min(start + 26)).unwrap_or("");
        if date != self.previous.0 {
            let i = |k: usize, width| integer(date, k, width);
            let second = number(&text(date, 16, 10).replace('D', "E")).unwrap_or(f64::NAN);
            if second.is_nan() && text(date, 16, 10).is_empty() { return self.refuse("a date without seconds"); }
            let calendar = DateTime::new(i(0, 4)?, i(4, 4)?, i(7, 3)?, i(10, 3)?, i(13, 3)?, second)?;
            self.previous = (date.to_string(), self.scale?.epoch(&calendar)?);
        }
        let n = integer(line, start + 27, 2)?;
        if n < 1 { return self.refuse("a clock without values"); }
        if n > 6 { return self.refuse("a clock with more than six values"); }
        let clock = self.clock(row, width);
        let first = self.file.values.len().try_into().ok()?;
        self.file.lines.push(ClockLine { date: self.previous.1, start: first, clock, kind, values: n as u8 });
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

    fn finish(self) -> ClockFile {
        let mut file = self.file;
        file.order = (0..file.lines.len() as u32).collect();
        file.order.sort_by_key(|&i| { let l = &file.lines[i as usize]; (l.clock, l.date) });
        let mut start = 0;
        for (i, clock) in file.clocks.iter_mut().enumerate() {
            let end = start + file.order[start as usize..].partition_point(|&l| file.lines[l as usize].clock as usize == i) as u32;
            clock.lines = std::mem::replace(&mut start, end)..end;
        }
        file
    }
}

/// Lets `list` hold between two dates, whatever was there before.
fn add_span(spans: &mut Vec<(Epoch, Vec<Reference>)>, start: Epoch, end: Epoch, list: Vec<Reference>) {
    let after = spans.iter().rev().find(|s| s.0 <= end).map_or(Vec::new(), |s| s.1.clone());
    let mut later = spans.split_off(spans.partition_point(|s| s.0 < start));
    later.retain(|s| s.0 > end);
    if spans.is_empty() && start.0 != TimeOffset::NEG_INFINITY { spans.push((Epoch(TimeOffset::NEG_INFINITY), Vec::new())); }
    spans.push((start, list));
    if end.0 != TimeOffset::POS_INFINITY { spans.push((end, after)); }
    spans.append(&mut later);
}

/// Whether Orekit finds a frame for the name; only those with a year can fail.
fn known_frame(name: &str) -> bool {
    let name = name.to_uppercase();
    let Some((family, year)) = name.len().checked_sub(2).and_then(|n| name.split_at_checked(n)) else { return true };
    if !matches!(family, "IER" | "ITR" | "ITRF" | "IGS" | "IGB" | "IGC" | "SLR") { return true; }
    let Ok(year) = year.parse::<u8>() else { return true };
    ITRF.contains(&(year as i32 + if year > 87 { 1900 } else { 2000 }))
}
