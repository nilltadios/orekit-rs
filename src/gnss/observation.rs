//! RINEX observation files, versions 2.00 to 4.02, plain or with Hatanaka compression.
//!
//! Values are kept in one list for the whole file, eight bytes each and one more for their two flags. Follows Orekit's reader in
//! what it accepts and in every value. Event records are skipped, but listed in [`Observations::events`]. Data would be lost or made up without a message in these
//! files, which are refused, or read like Orekit with [`Observations::read`]:
//! - those that end within the header or an epoch (finding F59);
//! - version 2 epochs without satellites, and events without lines followed by an epoch, because Orekit skips the next line (finding F60);
//! - lists of scaled types that Orekit does not apply: more than 12 types, or in version 2 none for all of them (findings F61 and F62);
//! - negative counts, header lists that are not finished, dates without seconds, and values beyond the last announced type.
//!
//! Refused either way are files where a program gives two types the same name, because types are found by name here.
use crate::clocks::{Clock, Offset, Samples};
use super::custom::{Definitions, OwnTypes};
pub(crate) use super::hatanaka::Fault;
use super::hatanaka::{is_compressed, Hatanaka};
use super::header::{field_real, system_name, system_of, FileScale, Row};
use super::rinex::{integer, number, text};
use super::{Lines, ObsType, Program, Records, SatId};
use crate::errors::{Error, Orekit, Part};
use crate::math::fast::{rint, to_radians};
use crate::reading::Reading;
use crate::time::{Epoch, TimeOffset, Utc};

const VERSIONS: [f64; 14] = [2.00, 2.10, 2.11, 2.12, 2.20, 3.00, 3.01, 3.02, 3.03, 3.04, 3.05, 4.00, 4.01, 4.02];
/// Stands for satellites of several systems.
const MIXED: u8 = b'M';

/// A type that needs a correction of the phase: the system, the type if one is given, the correction (cycles), and the satellites if
/// not all. The observations are not corrected with it, here as in Orekit.
#[derive(Clone, Debug)]
pub struct PhaseShift { pub system: u8, pub observation: Option<ObsType>, pub correction: f64, pub satellites: Vec<SatId> }

/// Which types of a system were multiplied by a factor in the file; the observations given here are divided by it.
#[derive(Clone, Debug)]
pub struct ScaleFactor { pub system: u8, pub factor: f64, pub types: Vec<ObsType> }

/// Corrections already applied to the observations: system (blank if a clock file does not name one), program and source.
#[derive(Clone, Debug)]
pub struct Applied { pub system: u8, pub program: String, pub source: String }

impl Applied {
    pub(super) fn new(system: u8, row: &Row, width: usize) -> Self { Self { system, program: row.words(2, width), source: row.words(20, 40) } }
}

/// The header; `None` and NaN for what the file does not have. Lengths in m, angles in radians.
#[derive(Clone, Debug)]
pub struct Header {
    pub version: f64,
    /// Letter of the system, `M` for several.
    pub system: u8,
    pub program: Option<Program>,
    pub marker_name: Option<String>,
    pub marker_number: Option<String>,
    pub marker_type: Option<String>,
    /// Observer and agency.
    pub observer: Option<[String; 2]>,
    /// Number, type and version.
    pub receiver: Option<[String; 3]>,
    /// Number and type.
    pub antenna: Option<[String; 2]>,
    pub position: Option<[f64; 3]>,
    pub antenna_height: f64,
    /// East and north offsets of the antenna.
    pub eccentricity: [f64; 2],
    /// Antenna reference point, in the frame of the vehicle.
    pub reference_point: Option<[f64; 3]>,
    /// System, type and place of the phase centre.
    pub phase_center: Option<(u8, String, [f64; 3])>,
    pub bore_sight: Option<[f64; 3]>,
    pub zero_azimuth: f64,
    pub zero_direction: Option<[f64; 3]>,
    pub center_of_mass: Option<[f64; 3]>,
    pub doi: Option<String>,
    pub license: Option<String>,
    pub station_information: Option<String>,
    pub strength_unit: Option<String>,
    /// Seconds between epochs.
    pub interval: f64,
    /// Dates of the first and last observation, corrected by the receiver clock offset where Orekit does.
    pub first: Option<Epoch>,
    pub last: Option<Epoch>,
    pub clock_applied: bool,
    pub code_biases: Vec<Applied>,
    pub phase_variations: Vec<Applied>,
    pub scale_factors: Vec<ScaleFactor>,
    pub phase_shifts: Vec<PhaseShift>,
    /// GLONASS satellites and their frequency numbers.
    pub channels: Vec<(SatId, i32)>,
    /// GLONASS code-phase biases of C1C, C1P, C2C and C2P.
    pub glonass_biases: [f64; 4],
    /// Leap seconds now and in the future, with week and day.
    pub leap_seconds: [i32; 4],
    pub satellites: Option<i32>,
    /// Number of observations of a satellite, for some types.
    pub counts: Vec<(SatId, ObsType, i32)>,
    /// The types of observations of each system.
    pub types: Vec<(u8, Vec<ObsType>)>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct ObservationEpoch {
    /// Corrected by the receiver clock offset, unless the file says that this is done already.
    pub date: Epoch,
    /// Receiver clock offset (s).
    pub clock: f64,
    /// Number of the first row.
    pub first_row: u32,
    /// 0, or 1 after a power failure.
    pub flag: u8,
}

/// An event record that was skipped: its line, its flag and the number of lines in it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Event { pub line: u32, pub flag: u32, pub lines: u32 }

/// A file. A row holds the observations of one satellite at one epoch, one for each type of its system.
#[derive(Clone, Debug)]
pub struct Observations {
    pub header: Header,
    /// Line numbers and texts.
    pub comments: Vec<(u32, String)>,
    pub epochs: Vec<ObservationEpoch>,
    pub events: Vec<Event>,
    /// The satellite of each row.
    pub satellites: Vec<SatId>,
    /// Where the values of each row start; one more than there are rows.
    pub starts: Vec<u32>,
    /// NaN where there is none.
    pub values: Vec<f64>,
    /// Sixteen times the loss of lock indicator plus the signal strength indicator.
    pub flags: Vec<u8>,
    /// Of types that are not those of the format.
    pub(super) own: OwnTypes,
}

/// One observation of a row.
#[derive(Clone, Copy, Debug)]
pub struct Observation { pub kind: ObsType, pub value: f64, pub loss_of_lock: u8, pub strength: u8 }

enum Source<'a> { Plain(Lines<'a>), Compressed(Box<Hatanaka<'a>>) }

impl Source<'_> {
    fn next(&mut self, how: &mut Reading) -> Result<Option<&str>, Error> { match self { Self::Plain(lines) => Ok(lines.next()), Self::Compressed(file) => file.next_line(how) } }
    fn finish_section(&mut self, how: &mut Reading) -> Result<(), Error> { if let Self::Compressed(file) = self { file.finish_section(how)?; } Ok(()) }
}

/// The plain text of a Hatanaka compressed file, as Orekit's filter gives it.
pub fn uncompress(text: &str) -> Result<String, Error> { uncompress_as(text, &mut Reading::strict()) }

/// The same, strictly or like Orekit, see [`crate::reading`].
pub fn uncompress_as(text: &str, how: &mut Reading) -> Result<String, Error> { uncompress_or_fault(text, how).map_err(|(why, _)| why) }

/// The same; an error comes with what it is in Orekit.
pub(crate) fn uncompress_or_fault(text: &str, how: &mut Reading) -> Result<String, (Error, Fault)> {
    let mut file = Hatanaka::new(text)?;
    let mut out = String::with_capacity(4 * text.len());
    loop {
        match file.next_line(how) { Ok(Some(line)) => { out.push_str(line); out.push('\n'); } Ok(None) => return Ok(out), Err(why) => { let fault = Fault::of(&why); return Err((why, fault)) } }
    }
}

impl Observations {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> { Self::parse_with(text, utc, None) }

    /// Reads a file whose types, and the time scale of whose system, a program defines itself.
    pub fn parse_with(text: &str, utc: &Utc, own: Option<&Definitions>) -> Result<Self, Error> { Self::read(text, utc, own, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`]. Lines are those of the uncompressed file.
    pub fn read(text: &str, utc: &Utc, own: Option<&Definitions>, how: &mut Reading) -> Result<Self, Error> {
        let mut source = if is_compressed(text) { Source::Compressed(Box::new(Hatanaka::new(text).map_err(|e| e.0)?)) } else { Source::Plain(Lines(text)) };
        let mut reader = Reader::new(utc, own);
        while let Some(raw) = source.next(how)? {
            reader.line += 1;
            if reader.read(raw, how).is_none() {
                let error = how.error(reader.line as usize, raw);
                return source.finish_section(how).and(Err(error));
            }
        }
        reader.finish(how)
    }

    /// The types of a system, by their own names if a program defines them; the header has the names in the file.
    pub fn types(&self, system: u8) -> &[ObsType] {
        // version 2 has one list for all systems
        let lists = if self.own.names.is_empty() { &self.header.types } else { &self.own.names };
        let of = |system| lists.iter().find(|t| t.0 == system);
        of(system).or_else(|| of(self.header.system)).map_or(&[], |t| &t.1)
    }

    /// Numbers of the rows of an epoch.
    pub fn rows(&self, epoch: usize) -> std::ops::Range<usize> {
        let start = |i: usize| self.epochs.get(i).map_or(self.satellites.len(), |e| e.first_row as usize);
        start(epoch)..start(epoch + 1)
    }

    pub fn row(&self, row: usize) -> impl Iterator<Item = Observation> + '_ {
        let range = self.starts[row] as usize..self.starts[row + 1] as usize;
        let of = move |i: usize| (self.values[i], self.flags[i]);
        self.types(self.satellites[row].system).iter().zip(range).map(move |(&kind, i)| { let (value, f) = of(i); Observation { kind, value, loss_of_lock: f >> 4, strength: f & 15 } })
    }

    /// The clock of the receiver, from its offsets at the epochs with observations, of which `points` are used for one interpolation. None if all offsets are zero or there are too few.
    /// Epochs less than half the interval after the one before do not count, and only the first one does if the header has no interval.
    pub fn clock(&self, points: usize) -> Option<Clock<f64>> {
        let (mut offsets, mut previous) = (Vec::new(), None);
        for (i, e) in self.epochs.iter().enumerate().filter(|(i, _)| !self.rows(*i).is_empty()) {
            let offset = Offset { at: e.date.into(), bias: e.clock, rate: f64::NAN, acceleration: f64::NAN };
            if previous.is_none_or(|p| e.date.since(p) > 0.5 * self.header.interval) { offsets.push(offset); }
            // Orekit asks this for each satellite, so that each counts if the interval is below zero
            if self.header.interval < 0.0 { offsets.extend(self.rows(i).skip(1).map(|_| offset)); }
            previous = Some(e.date);
        }
        if offsets.iter().all(|o| o.bias == 0.0) { return None; }
        Some(Clock::Sampled(Samples::new(offsets, points).ok()?))
    }

    /// The rows of satellites that were observed together: at dates that are no more than a hundredth of the interval after the first of them, or at the same date if the header has no interval.
    pub fn together(&self) -> Vec<std::ops::Range<usize>> {
        let tolerance = if self.header.interval.is_nan() { 0.0 } else { 0.01 * self.header.interval };
        let mut all: Vec<(Epoch, std::ops::Range<usize>)> = Vec::new();
        for (i, e) in self.epochs.iter().enumerate().filter(|(i, _)| !self.rows(*i).is_empty()) {
            match all.last_mut() { Some((first, rows)) if e.date.since(*first).abs() <= tolerance => rows.end = self.rows(i).end, _ => all.push((e.date, self.rows(i))) }
        }
        all.into_iter().map(|a| a.1).collect()
    }

    /// Everything in the header, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        let h = &self.header;
        r.add("version", &[&h.version, &(h.system as char)]);
        r.maybe("program", &h.program);
        for (name, value) in [("marker name", &h.marker_name), ("marker number", &h.marker_number), ("marker type", &h.marker_type), ("doi", &h.doi), ("license", &h.license),
            ("station information", &h.station_information), ("strength unit", &h.strength_unit)] { r.maybe(name, value); }
        if let Some([a, b]) = &h.observer { r.add("observer", &[a, b]); }
        if let Some([a, b, c]) = &h.receiver { r.add("receiver", &[a, b, c]); }
        if let Some([a, b]) = &h.antenna { r.add("antenna", &[a, b]); }
        for (name, value) in [("position", &h.position), ("reference point", &h.reference_point), ("bore sight", &h.bore_sight), ("zero direction", &h.zero_direction),
            ("center of mass", &h.center_of_mass)] { r.maybe(name, value); }
        r.add("antenna height", &[&h.antenna_height, &h.eccentricity[0], &h.eccentricity[1]]);
        if let Some((system, kind, place)) = &h.phase_center { r.add("phase center", &[&(*system as char), kind, place]); }
        r.add("zero azimuth", &[&h.zero_azimuth]);
        r.add("interval", &[&h.interval]);
        r.maybe("first", &h.first);
        r.maybe("last", &h.last);
        r.add("clock applied", &[&(h.clock_applied as i32)]);
        applied(&mut r, &h.code_biases, &h.phase_variations);
        for s in &h.scale_factors { r.add("scale factor", &[&(s.system as char), &s.factor, &Join(&s.types)]); }
        for s in &h.phase_shifts { r.add("phase shift", &[&(s.system as char), &s.observation.map_or(String::new(), |o| o.name().into()), &s.correction, &Join(&s.satellites)]); }
        for (satellite, k) in &h.channels { r.add("channel", &[satellite, k]); }
        r.add("glonass biases", &[&h.glonass_biases[0], &h.glonass_biases[1], &h.glonass_biases[2], &h.glonass_biases[3]]);
        r.add("leap seconds", &[&h.leap_seconds[0], &h.leap_seconds[1], &h.leap_seconds[2], &h.leap_seconds[3]]);
        r.maybe("satellites", &h.satellites);
        for (satellite, kind, n) in &h.counts { r.add("count", &[satellite, kind, n]); }
        for (system, types) in &h.types { r.add("types", &[&(*system as char), &Join(types)]); }
        for (system, types) in &self.own.names { r.add("own types", &[&(*system as char), &Join(types)]); }
        for (line, comment) in &self.comments { r.add("comment", &[&(*line as usize), comment]); }
        r
    }
}

pub(super) fn applied(r: &mut Records, code_biases: &[Applied], phase_variations: &[Applied]) {
    for (name, list) in [("code bias", code_biases), ("phase variation", phase_variations)] {
        for a in list { r.add(name, &[&(a.system as char), &a.program, &a.source]); }
    }
}

/// Items with a comma after each.
pub(super) struct Join<'a, T>(pub &'a [T]);
impl<T: super::Field> super::Field for Join<'_, T> {
    fn write(&self, out: &mut String) { for i in self.0 { i.write(out); out.push(','); } }
}

/// What comes next.
#[derive(Clone, Copy, PartialEq)]
enum State {
    Version,
    /// Within the header; the label is that of a list that goes on, if any.
    Header(Option<&'static str>),
    /// An epoch or, if allowed, a comment.
    Epoch { comment: bool },
    /// More satellites of a version 2 epoch.
    List,
    /// Observations.
    Rows,
    /// This many lines to skip, in version 3 after a look at the satellite.
    Skip(u32),
}

struct Reader<'a> {
    utc: &'a Utc,
    own: Option<&'a Definitions<'a>>,
    file: Observations,
    state: State,
    line: u32,
    scale: Option<FileScale<'a>>,
    /// Observation types, scale factors and whether the types exist, by letter of the system.
    columns: Vec<Option<Column>>,
    lists: Lists,
    glonass: Option<i32>,
    fixed_first: bool,
    fixed_last: bool,
    previous: Option<Epoch>,
    /// The epoch being read, its satellites (version 2) and how many are to come.
    epoch: ObservationEpoch,
    list: Vec<SatId>,
    expected: usize,
    done: usize,
    /// Observations of the current satellite read so far.
    filled: usize,
    skipping: bool,
}

/// Lists of the header that may take several lines. As in Orekit, they share the system and a number, so that lines between those of a list can change it.
struct Lists {
    /// Of the line that started a list last.
    system: u8,
    /// Number of types of a list, or of those of the satellite that have their count; negative if there is no list.
    n: i32,
    types: Vec<ObsType>,
    /// The system for which the list of types was started.
    of: u8,
    satellite: Option<SatId>,
    scaled: i32,
    scaled_types: Vec<ObsType>,
    shifted: i32,
    shift: PhaseShift,
}

/// `known` is the number of types before the first one that does not exist.
#[derive(Clone)]
struct Column { scales: Vec<f64>, known: usize }

const EMPTY: &str = "after a record without lines, where Orekit skips one";
const NEGATIVE: &str = "a negative count";
const NOT_APPLIED: &str = "a scale factor that Orekit does not apply";
const NO_SECONDS: &str = "a date without seconds";
const INTERRUPTED: &str = "a list with lines of others between";
const TYPES: &str = "SYS / # / OBS TYPES";
const SHIFT: &str = "SYS / PHASE SHIFT";

impl<'a> Reader<'a> {
    fn new(utc: &'a Utc, own: Option<&'a Definitions<'a>>) -> Self {
        let header = Header { version: f64::NAN, system: b' ', program: None, marker_name: None, marker_number: None, marker_type: None, observer: None, receiver: None,
            antenna: None, position: None, antenna_height: f64::NAN, eccentricity: [0.0; 2], reference_point: None, phase_center: None, bore_sight: None, zero_azimuth: f64::NAN,
            zero_direction: None, center_of_mass: None, doi: None, license: None, station_information: None, strength_unit: None, interval: f64::NAN, first: None, last: None,
            clock_applied: false, code_biases: Vec::new(), phase_variations: Vec::new(), scale_factors: Vec::new(), phase_shifts: Vec::new(), channels: Vec::new(),
            glonass_biases: [f64::NAN; 4], leap_seconds: [0; 4], satellites: None, counts: Vec::new(), types: Vec::new() };
        let file = Observations { header, comments: Vec::new(), epochs: Vec::new(), events: Vec::new(), satellites: Vec::new(), starts: vec![0], values: Vec::new(), flags: Vec::new(), own: OwnTypes::default() };
        let epoch = ObservationEpoch { date: Epoch(TimeOffset::NEG_INFINITY), clock: 0.0, first_row: 0, flag: 0 };
        let shift = PhaseShift { system: 0, observation: None, correction: 0.0, satellites: Vec::new() };
        let lists = Lists { system: 0, n: -1, types: Vec::new(), of: 0, satellite: None, scaled: -1, scaled_types: Vec::new(), shifted: -1, shift };
        Self { utc, own, file, state: State::Version, line: 0, scale: None, columns: vec![None; 26], lists, glonass: None, fixed_first: false, fixed_last: false, previous: None, epoch,
            list: Vec::new(), expected: 0, done: 0, filled: 0, skipping: false }
    }

    /// Notes something that Orekit reads with a loss; `None` if that ends the reading.
    fn note(&self, how: &mut Reading, what: &'static str) -> Option<()> { how.note(self.line, what).ok() }

    fn finish(mut self, how: &mut Reading) -> Result<Observations, Error> {
        let what = match self.state {
            // an epoch may announce no satellites
            State::Epoch { .. } => None,
            State::Rows if self.done == self.expected && self.filled == 0 => None,
            State::Skip(0) => None,
            State::Version | State::Header(_) => Some("the file ends within its header"),
            _ => Some("the file ends within an epoch"),
        };
        if let Some(what) = what { how.lost(self.line as usize, what)?; }
        let file = &mut self.file;
        // a satellite with some of its observations
        let whole = file.starts.last().map_or(0, |&n| n as usize);
        file.values.truncate(whole);
        file.flags.truncate(whole);
        file.starts.shrink_to_fit();
        file.values.shrink_to_fit();
        file.flags.shrink_to_fit();
        file.satellites.shrink_to_fit();
        file.epochs.shrink_to_fit();
        Ok(self.file)
    }

    fn read(&mut self, raw: &str, how: &mut Reading) -> Option<()> {
        self.state = match self.state {
            State::Version => self.version(&Row::new(raw), how)?,
            State::Header(list) => self.header(&Row::new(raw), list, how)?,
            State::Epoch { comment } => {
                let row = Row::new(raw);
                if comment && row.label(60) == Some("COMMENT") {
                    self.comment(&row);
                    State::Epoch { comment: false }
                } else { self.epoch(&row, how)? }
            }
            State::List => { self.list(&Row::new(raw), how)?; if self.list.len() < self.expected { State::List } else { State::Rows } }
            State::Rows => self.row(&Row::new(raw), how)?,
            State::Skip(n) => {
                if self.file.header.version >= 3.0 { self.row_of(&Row::new(raw), how)?; }
                else if n == 0 {
                    // Orekit skips one line too many, which matters unless that is an event record too
                    let row = Row::new(raw);
                    if let (Some(flag @ 2..6), Some(lines @ 0..)) = (row.integer(28, 1), row.integer(29, 3)) {
                        self.file.events.push(Event { line: self.line, flag: flag as u32, lines: lines as u32 });
                    } else { self.note(how, EMPTY)?; }
                }
                if n > 1 { State::Skip(n - 1) } else { State::Epoch { comment: true } }
            }
        };
        Some(())
    }

    fn comment(&mut self, row: &Row) { self.file.comments.push((self.line, row.words(0, 60))); }

    fn version(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        if row.label(60)? != "RINEX VERSION / TYPE" { return None; }
        let version = row.real(0, 9)?;
        if !VERSIONS.iter().any(|v| (version - v).abs() < 1.0e-4) {
            return how.fail(Error::new(Orekit::UnsupportedFileFormatVersion, [version.into(), Part::File, "2.0, 2.1, 2.11, 2.12, 2.2, 3.0, 3.01, 3.02, 3.03, 3.04, 3.05, 4.0, 4.01, 4.02".into()]));
        }
        if row.plain.as_bytes()[20] != b'O' { return how.fail(Error::new(Orekit::WrongParsingType, [Part::File])); }
        self.file.header.version = version;
        self.file.header.system = how.part(system_of(&row.original(40, 1)))?;
        Some(State::Header(None))
    }

    fn header(&mut self, row: &Row, list: Option<&'static str>, how: &mut Reading) -> Option<State> {
        let label = row.label(60)?;
        if label == "COMMENT" { self.comment(row); return Some(State::Header(None)); }
        let label = match label { "# / TYPES OF OBSERV" => TYPES, "SYS / PHASE SHIFTS" => SHIFT, l => l };
        if list.is_some_and(|l| l != label) { return None; }
        let version = self.file.header.version;
        let (old, new) = (version < 3.0, version >= 4.0);
        let words = |start, width| Some(row.words(start, width));
        let h = &mut self.file.header;
        match label {
            "PGM / RUN BY / DATE" => h.program = Some(how.part(Program::new(row.words(0, 20), row.words(20, 20), row.text(40, 20), self.utc))?),
            "MARKER NAME" => h.marker_name = words(0, 60),
            "MARKER NUMBER" => h.marker_number = words(0, 20),
            "MARKER TYPE" => h.marker_type = words(0, 20),
            "OBSERVER / AGENCY" => h.observer = Some([row.words(0, 20), row.words(20, 40)]),
            "REC # / TYPE / VERS" => h.receiver = Some([0, 20, 40].map(|k| row.words(k, 20))),
            "ANT # / TYPE" => h.antenna = Some([0, 20].map(|k| row.words(k, 20))),
            "APPROX POSITION XYZ" => h.position = Some(row.vector()?),
            "ANTENNA: DELTA H/E/N" => [h.antenna_height, h.eccentricity[0], h.eccentricity[1]] = row.vector()?,
            "ANTENNA: DELTA X/Y/Z" => h.reference_point = Some(row.vector()?),
            "ANTENNA: PHASECENTER" if !old => h.phase_center = Some((system(row, how)?, row.words(2, 3), [row.real(5, 9)?, row.real(14, 14)?, row.real(28, 14)?])),
            "ANTENNA: B.SIGHT XYZ" => h.bore_sight = Some(row.vector()?),
            "ANTENNA: ZERODIR AZI" if !old => h.zero_azimuth = to_radians(row.real(0, 14)?),
            "ANTENNA: ZERODIR XYZ" if !old => h.zero_direction = Some(row.vector()?),
            "CENTER OF MASS: XYZ" => h.center_of_mass = Some(row.vector()?),
            "WAVELENGTH FACT L1/2" if old => {}
            "DOI" if new => h.doi = words(0, 60),
            "LICENSE OF USE" if new => h.license = words(0, 60),
            "STATION INFORMATION" if new => h.station_information = words(0, 60),
            "SIGNAL STRENGTH UNIT" if !old => h.strength_unit = words(0, 20),
            "INTERVAL" => h.interval = row.real(0, 10)?,
            "TIME OF FIRST OBS" => {
                let scale = FileScale::named(row.text(48, 3), self.utc).or_else(|| match self.own {
                    Some(own) if h.system != MIXED => Some((own.scales)(h.system)?.1.file(self.utc)),
                    Some(_) => None,
                    None => FileScale::named(FileScale::of(h.system)?, self.utc),
                })?;
                self.scale = Some(scale);
                let first = self.date(row, how)?;
                self.file.header.first = Some(first);
            }
            "TIME OF LAST OBS" => self.file.header.last = Some(self.date(row, how)?),
            "RCV CLOCK OFFS APPL" => h.clock_applied = row.integer(0, 6)? > 0,
            "SYS / DCBS APPLIED" if !old => h.code_biases.push(Applied::new(system(row, how)?, row, 17)),
            "SYS / PCVS APPLIED" if !old => h.phase_variations.push(Applied::new(system(row, how)?, row, 17)),
            "GLONASS COD/PHS/BIS" if !old => for (k, bias) in h.glonass_biases.iter_mut().enumerate() {
                if !row.text(1 + 13 * k, 3).is_empty() { *bias = row.real(5 + 13 * k, 8)?; }
            },
            "LEAP SECONDS" => for (k, n) in h.leap_seconds.iter_mut().enumerate().take(if version > 3.0 { 4 } else { 1 }) { *n = row.integer(6 * k, 6)?; },
            // -1 means the same as no line
            "# OF SATELLITES" => h.satellites = Some(row.integer(0, 6)?).filter(|&n| n != -1),
            TYPES => return self.types(row, how),
            "OBS SCALE FACTOR" if old => self.old_scale(row, how)?,
            "SYS / SCALE FACTOR" if !old => self.scale(row, how)?,
            SHIFT if !old => return self.shift(row, how),
            "GLONASS SLOT / FRQ #" if !old => self.channels(row, how)?,
            "PRN / # OF OBS" => self.counts(row, how)?,
            "END OF HEADER" => return self.end_of_header(how),
            _ => return None,
        }
        Some(State::Header(None))
    }

    fn date(&mut self, row: &Row, how: &mut Reading) -> Option<Epoch> {
        if row.text(30, 13).is_empty() { self.note(how, NO_SECONDS)?; }
        // Java looks at the date before it misses the scale
        let date = row.date(self.scale.unwrap_or(FileScale::Gps), how)?;
        if self.scale.is_some() { Some(date) } else { how.fail_unchecked("a date before the time of the first observation, which has the time system") }
    }

    fn types(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let (old, header_system) = (self.file.header.version < 3.0, self.file.header.system);
        let l = &mut self.lists;
        if l.n < 0 {
            l.system = if old { header_system } else { system(row, how)? };
            l.n = if old { row.integer(0, 6)? } else { row.integer(3, 3)? };
            if l.system != header_system && header_system != MIXED { return how.fail(inconsistent(self.line, header_system, l.system)); }
            l.of = l.system;
        }
        let l = &mut self.lists;
        // Orekit forgets the list, or takes the types for a list that is as long as that of the satellite before
        let what = if l.n < 0 { Some(NEGATIVE) } else if l.of == 0 { Some("observation types after numbers of observations") }
            else if l.of != l.system { Some(INTERRUPTED) } else { None };
        let (first, step, width) = if old { (10, 6, 2) } else { (7, 4, 3) };
        for start in (first..=60 - width).step_by(step) {
            if l.types.len() as i64 >= l.n as i64 { break; }
            l.types.push(ObsType::parse(row.text(start, width))?);
        }
        let (n, system) = (l.n as i64, l.system);
        if let Some(what) = what { self.note(how, what)?; }
        let l = &mut self.lists;
        if (l.types.len() as i64) < n { return Some(State::Header(Some(TYPES))); }
        if n < 0 { l.of = 0; }
        if l.types.len() as i64 == n {
            let types = std::mem::take(&mut l.types);
            (l.n, l.of) = (-1, 0);
            let list = &mut self.file.header.types;
            match list.iter_mut().find(|t| t.0 == system) { Some(t) => t.1 = types, None => list.push((system, types)) }
        }
        Some(State::Header(None))
    }

    fn old_scale(&mut self, row: &Row, how: &mut Reading) -> Option<()> {
        let (factor, n) = (row.integer(0, 6)?.max(1), row.integer(6, 6)?);
        if n < 0 { return how.fail_unchecked("a negative number of scaled types"); }
        if !(1..=8).contains(&n) { self.note(how, NOT_APPLIED)?; }
        // Orekit also takes the label for types, but has nothing beyond the end of the line
        let types = (0..n as usize).map(|i| 16 + 6 * i).take_while(|&start| start < row.plain.len()).map(|start| ObsType::parse(row.text(start, 2))).collect::<Option<_>>()?;
        let system = self.file.header.system;
        self.file.header.scale_factors.push(ScaleFactor { system, factor: factor as f64, types });
        Some(())
    }

    fn scale(&mut self, row: &Row, how: &mut Reading) -> Option<()> {
        let mut factor = 1;
        let l = &mut self.lists;
        let going_on = l.scaled >= 0;
        if !going_on { (l.system, factor, l.scaled) = (system(row, how)?, row.integer(2, 4)?, row.integer(8, 2)?); }
        let n = l.scaled;
        if n == 0 {
            // without a list, all types announced so far
            let Some(types) = self.file.header.types.iter().find(|t| t.0 == l.system) else { return how.fail_unchecked("a scale factor for a system without types of observations") };
            l.scaled_types.extend(&types.1);
        } else { for start in (11..60).step_by(4) { if (l.scaled_types.len() as i64) < n as i64 { l.scaled_types.push(ObsType::parse(row.text(start, 3))?); } } }
        if n < 0 { self.note(how, NEGATIVE)?; } else if n > 12 || going_on { self.note(how, NOT_APPLIED)?; }
        let l = &mut self.lists;
        if l.scaled_types.len() as i64 >= n as i64 {
            l.scaled = -1;
            self.file.header.scale_factors.push(ScaleFactor { system: l.system, factor: factor as f64, types: std::mem::take(&mut l.scaled_types) });
        }
        Some(())
    }

    fn shift(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let l = &mut self.lists;
        if l.shifted < 0 {
            l.system = system(row, how)?;
            let name = row.text(2, 3);
            l.shift.observation = if name.is_empty() { None } else {
                let name = if name.len() < 3 { format!("L{name}") } else { name.into() };
                let known = match self.own { Some(own) => (own.types)(&name).map(|t| t.name), None => ObsType::parse(&name).filter(ObsType::exists) };
                if known.is_none() { return how.fail_unchecked(format!("unknown type of observation {name}")); }
                known
            };
            l.shift.correction = row.real(6, 8)?;
            l.shifted = row.integer(16, 2)?;
            l.shift.system = l.system;
        }
        let (n, interrupted) = (l.shifted as i64, l.shift.system != l.system);
        for start in (19..57).step_by(4) {
            if l.shift.satellites.len() as i64 >= n { break; }
            l.shift.satellites.push(SatId::in_row(row, start, Some(l.system), how)?);
        }
        if n < 0 { self.note(how, NEGATIVE)?; return Some(State::Header(None)); }
        if interrupted { self.note(how, INTERRUPTED)?; }
        let l = &mut self.lists;
        if (l.shift.satellites.len() as i64) < n { return Some(State::Header(Some(SHIFT))); }
        l.shifted = -1;
        self.file.header.phase_shifts.push(PhaseShift { system: l.system, satellites: std::mem::take(&mut l.shift.satellites), ..l.shift });
        Some(State::Header(None))
    }

    fn channels(&mut self, row: &Row, how: &mut Reading) -> Option<()> {
        let n = match self.glonass { Some(n) => n, None => row.integer(0, 3)? };
        // Orekit reads the number again as long as it is negative
        self.glonass = Some(n).filter(|&n| n >= 0);
        for start in (4..60).step_by(7) {
            if self.file.header.channels.len() as i64 >= n as i64 { break; }
            let channel = row.integer(start + 4, 2)?;
            self.file.header.channels.push((SatId::in_row(row, start, None, how)?, channel));
        }
        Some(())
    }

    fn counts(&mut self, row: &Row, how: &mut Reading) -> Option<()> {
        let l = &mut self.lists;
        if !row.text(3, 1).is_empty() { (l.satellite, l.n, l.of) = (Some(SatId::in_row(row, 3, None, how)?), 0, 0); }
        let h = &mut self.file.header;
        let Some(satellite) = l.satellite else { return how.fail_unchecked("numbers of observations without a satellite") };
        // Orekit looks for the system of the satellite also in version 2, so it cannot read these lines in files of several systems (finding F65)
        let Some((_, types)) = h.types.iter().find(|t| t.0 == satellite.system) else { return how.fail_unchecked("numbers of observations for a system without types of observations") };
        for start in (6..=54).step_by(6) {
            if l.n as i64 >= types.len() as i64 { break; }
            if !row.text(start, 6).is_empty() {
                let Some(&kind) = usize::try_from(l.n).ok().and_then(|n| types.get(n)) else { return how.fail_unchecked("numbers of observations after types of observations") };
                let n = row.integer(start, 6)?;
                match h.counts.iter_mut().find(|c| (c.0, c.1) == (satellite, kind)) { Some(c) => c.2 = n, None => h.counts.push((satellite, kind, n)) }
            }
            l.n += 1;
        }
        Some(())
    }

    fn end_of_header(&mut self, how: &mut Reading) -> Option<State> {
        let l = &self.lists;
        if l.of != 0 || !l.types.is_empty() || l.shifted >= 0 || l.scaled >= 0 { self.note(how, "an unfinished list in the header")?; }
        let h = &self.file.header;
        let place = if h.version < 3.0 { h.version >= 2.2 || h.position.is_some() && !h.antenna_height.is_nan() } else { !h.antenna_height.is_nan() || h.reference_point.is_some() };
        let complete = h.marker_name.is_some() && h.observer.is_some() && h.receiver.is_some() && h.antenna.is_some() && h.first.is_some() && place && !h.types.is_empty();
        if !complete { return how.fail(Error::new(Orekit::IncompleteHeader, [Part::File])); }
        let mut own = OwnTypes::default();
        for (system, types) in &h.types {
            let known = match self.own {
                None => types.iter().take_while(|t| t.exists()).count(),
                Some(definitions) => match types.iter().map(|t| (definitions.types)(t.name())).collect::<Option<Vec<_>>>() {
                    None => { own.names.push((*system, types.clone())); types.iter().take_while(|t| (definitions.types)(t.name()).is_some()).count() }
                    Some(found) => {
                        own.names.push((*system, found.iter().map(|t| t.name).collect()));
                        if !found.into_iter().all(|t| own.add(t)) {
                            return how.fail(Error::refused(format!("line {}: two types with the same name", self.line)));
                        }
                        types.len()
                    }
                },
            };
            let factor = |t: &ObsType| h.scale_factors.iter().find(|s| s.system == *system && s.types.contains(t)).map_or(1.0, |s| 1.0 / s.factor);
            self.columns[(system - b'A') as usize] = Some(Column { scales: types.iter().map(factor).collect(), known });
        }
        self.file.own = own;
        let h = &self.file.header;
        if h.version < 3.0 && h.types[0].1.is_empty() { self.note(how, "no observation types")?; }
        Some(State::Epoch { comment: false })
    }

    /// The first line of an epoch or of an event record.
    fn epoch(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let line = &*row.plain;
        let old = self.file.header.version < 3.0;
        if !old && !line.starts_with('>') { return None; }
        let at = if old { 28 } else { 31 };
        let flag = integer(line, at, 1)?;
        let n = integer(line, at + 1, 3)?;
        if !(0..7).contains(&flag) { return None; }
        if n < 0 { self.note(how, NEGATIVE)?; }
        if flag < 2 {
            if let Some(most) = self.file.header.satellites && n > most { return how.fail(Error::new(Orekit::InconsistentNumberOfSats, [self.line.into(), Part::File, n.into(), most.into()])); }
            let clock = if old { field(line, 68, 12)? } else { field(line, 41, 15)? };
            self.epoch.clock = if clock.is_nan() { 0.0 } else { clock };
        } else { self.file.events.push(Event { line: self.line, flag: flag as u32, lines: n.max(0) as u32 }); }
        let n = n.max(0) as usize;
        if (2..6).contains(&flag) { return Some(State::Skip(n as u32)); }

        let part = |start| integer(line, start, 2);
        let calendar = if old {
            let year = part(1)?;
            (if year >= 80 { year + 1900 } else { year + 2000 }, part(4)?, part(7)?, part(10)?, part(13)?, field(line, 15, 11)?)
        } else {
            (integer(line, 2, 4)?, part(7)?, part(10)?, part(13)?, part(16)?, field(line, 18, 11)? + integer(line, 57, 5)? as f64 * 1.0e-12)
        };
        let (year, month, day, hour, minute, second) = calendar;
        if second.is_nan() { self.note(how, NO_SECONDS)?; }
        self.date_observations(how.part(self.scale?.calendar([year, month, day, hour, minute], second))?);
        self.epoch.flag = flag as u8;
        (self.expected, self.done, self.filled) = (n, 0, 0);
        self.skipping = flag == 6;
        if old {
            self.list.clear();
            self.list(row, how)?;
            if self.list.len() < n { return Some(State::List); }
        }
        Some(State::Rows)
    }

    /// Takes the date of an epoch, which the receiver clock offset may correct.
    fn date_observations(&mut self, raw: Epoch) {
        let h = &mut self.file.header;
        self.epoch.date = raw;
        if h.clock_applied { return; }
        for (date, fixed) in [(&mut h.first, &mut self.fixed_first), (&mut h.last, &mut self.fixed_last)] {
            if let Some(d) = date && !*fixed && raw.since(*d).abs() < 1.0e-6 { *d = d.shifted(-self.epoch.clock); *fixed = true; }
        }
        self.epoch.date = raw.shifted(-self.epoch.clock);
    }

    /// Satellites in the first line of a version 2 epoch, or in one that goes on.
    fn list(&mut self, row: &Row, how: &mut Reading) -> Option<()> {
        let system = self.file.header.system;
        for start in (32..68).step_by(3).take(self.expected - self.list.len()) {
            let satellite = SatId::in_row(row, start, Some(system), how)?;
            if satellite.system != system && system != MIXED { return how.fail(inconsistent(self.line, system, satellite.system)); }
            self.list.push(satellite);
        }
        Some(())
    }

    /// The satellite a version 3 line starts with, if its system has observation types.
    fn row_of(&self, row: &Row, how: &mut Reading) -> Option<SatId> {
        let satellite = SatId::in_row(row, 0, None, how)?;
        if self.columns[(satellite.system - b'A') as usize].is_none() { return how.fail_unchecked("a satellite of a system without types of observations"); }
        Some(satellite)
    }

    /// A line with observations.
    fn row(&mut self, row: &Row, how: &mut Reading) -> Option<State> {
        let line = &*row.plain;
        let old = self.file.header.version < 3.0;
        if self.done == self.expected {
            self.note(how, EMPTY)?;
            if old { return self.lost_row(line, how); }
            self.expected += 1;
        }
        let satellite = if old { self.list[self.done] } else { self.row_of(row, how)? };
        let system = if old { self.file.header.system } else { satellite.system };
        let column = self.columns[(system - b'A') as usize].as_ref()?;
        let total = column.scales.len();
        let next = if old { total.min(self.filled + 5) } else { total };
        if !self.skipping {
            let bytes = &line.as_bytes()[if old { 0 } else { 3 }..];
            // room is made at once, so that a blank end costs nothing
            let from = self.file.values.len();
            self.file.values.resize(from + next - self.filled, f64::NAN);
            self.file.flags.resize(from + next - self.filled, 0);
            let mut fields = bytes.chunks(16);
            for (k, field) in fields.by_ref().take(next.min(column.known).saturating_sub(self.filled)).enumerate() {
                self.file.values[from + k] = column.scales[self.filled + k] * field_real(&field[..field.len().min(14)])?;
                if field.len() > 14 { self.file.flags[from + k] = flag(field[14])? << 4 | flag(*field.get(15).unwrap_or(&b' '))?; }
            }
            if next > column.known { return how.fail_unchecked("a type of observations that nobody knows"); }
            if fields.flatten().any(|&b| b > b' ') { self.note(how, "values beyond the last type")?; }
        }
        self.filled = next;
        if next < total { return Some(State::Rows); }
        self.filled = 0;
        self.done += 1;
        if !self.skipping {
            if self.done == 1 { self.open_epoch(how)?; }
            self.file.satellites.push(satellite);
            let Ok(end) = self.file.values.len().try_into() else { return how.fail(Error::refused("more than 4,294,967,295 observations")) };
            self.file.starts.push(end);
        }
        // without types, Orekit takes one line for all satellites of version 2
        Some(if self.done == self.expected || old && total == 0 { State::Epoch { comment: true } } else { State::Rows })
    }

    /// The line after a version 2 epoch without satellites, which Orekit reads, but only gives to nobody if there are more types than fit into it.
    fn lost_row(&self, line: &str, how: &mut Reading) -> Option<State> {
        let column = self.columns[(self.file.header.system - b'A') as usize].as_ref()?;
        if !self.skipping {
            for field in line.as_bytes().chunks(16).take(column.known.min(5)) {
                field_real(&field[..field.len().min(14)])?;
                for &b in field.iter().skip(14) { flag(b)?; }
            }
            if column.scales.len() <= 5 || column.known < 5 { return how.fail_unchecked("observations of no satellite, or of a type that nobody knows"); }
        }
        Some(State::Epoch { comment: true })
    }

    /// Adds the epoch, if it fits those before it.
    fn open_epoch(&mut self, how: &mut Reading) -> Option<()> {
        let (h, date) = (&self.file.header, self.epoch.date);
        if let Some(previous) = self.previous {
            let factor = date.since(previous) / h.interval;
            let wanted = rint(factor).max(0.0);
            if (factor - wanted).abs() > 0.01 { return how.fail(Error::new(Orekit::InconsistentSamplingDate, [previous.shifted(wanted * h.interval).into(), date.into()])); }
        }
        let (start, end) = (h.first?, h.last.unwrap_or(Epoch::FUTURE_INFINITY));
        let (first, last, now) = (start.chronological(), end.chronological(), date.chronological());
        if now < first.min(last) || now > first.max(last) { return how.fail(Error::new(Orekit::OutOfRangeDate, [date.into(), start.into(), end.into()])); }
        self.previous = Some(date);
        self.epoch.first_row = self.file.satellites.len() as u32;
        self.file.epochs.push(self.epoch);
        Some(())
    }
}

/// The system at the start of a header line.
fn system(row: &Row, how: &mut Reading) -> Option<u8> { how.part(system_of(&row.words(0, 1))) }

#[cold]
fn inconsistent(line: u32, expected: u8, found: u8) -> Error { Error::new(Orekit::InconsistentSatelliteSystem, [line.into(), Part::File, system_name(expected), system_name(found)]) }

/// A number in columns, NaN if blank.
fn field(line: &str, start: usize, width: usize) -> Option<f64> {
    let s = text(line, start, width);
    if s.is_empty() { Some(f64::NAN) } else { number(&s.replace('D', "E")) }
}

/// A flag of one digit, 0 if blank.
#[inline]
fn flag(b: u8) -> Option<u8> { match b { b'0'..=b'9' => Some(b - b'0'), 0..=b' ' => Some(0), _ => None } }
