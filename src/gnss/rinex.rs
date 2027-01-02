//! RINEX navigation files, versions 2 to 4.
//!
//! Follows Orekit's reader in what it accepts, except that
//! week numbers or times beyond all reason are errors, and strictly also a version 2 clock date without seconds. As there,
//! - a file that stops in the middle of a message gives that message, with default values for what is missing (finding F32); [`Messages::unfinished`] tells, and [`NavigationFile::read`] notes it;
//! - messages of GLONASS on L1OC and L3OC are recognized, but their contents are neither checked nor given to anybody.
use super::header::{system_name, system_of, FileScale, Program, Row};
use super::navigation::{one_of, utc_name, Details, GlonassDetails, IonosphereCorrection, NavigationFile, Notice, SbasDetails, Subject, TimeCorrection};
use super::{limited, limited_elements, Broadcast, Calendar, GnssDate, Lines, Message, Messages, StateMessage, System, WEEK};
use crate::errors::{Error, Orekit, Part};
use crate::math::fast::rint;
use crate::reading::Reading;
use crate::time::{DateTime, Epoch, Scale, TimeOffset, Utc};
use std::borrow::Cow;

const VERSIONS: [f64; 12] = [2.0, 2.01, 2.10, 2.11, 3.01, 3.02, 3.03, 3.04, 3.05, 4.00, 4.01, 4.02];
/// NavIC user range accuracy (m) by index.
pub(super) const NAVIC_ACCURACY: [f64; 16] = [2.40, 3.40, 4.85, 6.85, 9.65, 13.65, 24.00, 48.00, 96.00, 192.00, 384.00, 768.00, 1536.00, 3072.00, 6144.00, f64::NAN];

impl Messages {
    /// Reads the orbits of a RINEX navigation file, see [`NavigationFile::parse`].
    pub fn rinex(text: &str, utc: &Utc, rollover: Option<i32>) -> Result<Self, Error> { NavigationFile::parse(text, utc, rollover).map(|f| f.messages) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read_rinex(text: &str, utc: &Utc, rollover: Option<i32>, how: &mut Reading) -> Result<Self, Error> { NavigationFile::read(text, utc, rollover, how).map(|f| f.messages) }
}

impl NavigationFile {
    /// Reads a RINEX navigation file. `rollover` (days since 2000-01-01, Orekit takes the last day of its Earth orientation data) says how to read
    /// week numbers below one cycle, see [`GnssDate::new`].
    pub fn parse(text: &str, utc: &Utc, rollover: Option<i32>) -> Result<Self, Error> { Self::read(text, utc, rollover, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, utc: &Utc, rollover: Option<i32>, how: &mut Reading) -> Result<Self, Error> {
        let mut reader = Reader { how, utc, rollover, version: 0.0, file: Self::default(), system: None, klobuchar: [None; 2], number: 0, state: State::Version, open: None };
        for line in Lines(text) {
            reader.number += 1;
            if reader.line(line).is_none() { return Err(reader.how.error(reader.number as usize, line)); }
        }
        let open = reader.open.take();
        let file = reader.finish()?;
        open.map_or(Ok(file), Err)
    }

    fn add_glonass(&mut self, m: StateMessage, d: GlonassDetails) { self.messages.glonass.push(m); self.glonass.push(d); }
}

/// Where Orekit starts from: semi-major axis, eccentricity and inclination.
const START: [f64; 6] = [2.6e7, 1.0e-8, 0.9773843811168246, 0.0, 0.0, 0.0];

struct Reader<'a> {
    how: &'a mut Reading,
    utc: &'a Utc,
    rollover: Option<i32>,
    version: f64,
    file: NavigationFile,
    /// Named in the header; needed for version 2 only.
    system: Option<Family>,
    /// Coefficients of a Klobuchar model, until both sets are there.
    klobuchar: [Option<[f64; 4]>; 2],
    /// Of the line.
    number: u32,
    state: State,
    /// An orbit that is not closed is only refused at the end, since Orekit reads on.
    open: Option<Error>,
}

const EMPTY: &str = "an empty line where a message should begin";

/// What comes next.
enum State {
    Version,
    Header,
    Between,
    /// First line of a version 4 record, after the one that names it.
    First(Kind),
    /// A record and the lines read after its first one.
    Record(Record, u8),
}

#[derive(Clone, Copy, PartialEq)]
enum Family { Kepler(System), Glonass, Sbas }

#[derive(Clone, Copy)]
enum Kind {
    Orbit(Family, Option<Message>),
    Notice,
    /// Something else, with this many lines after the first one.
    Other(u8),
}

enum Record { Kepler(Broadcast, Details), Glonass(StateMessage, GlonassDetails), Sbas(StateMessage, SbasDetails), /** The last one of the file. */ Notice, Other(u8) }

/// Text in fixed columns, without the blanks around it; empty beyond the end of the line.
pub(super) fn text(line: &str, start: usize, width: usize) -> &str {
    line.get(start..line.len().min(start + width)).unwrap_or("").trim_matches(|c: char| c <= ' ')
}

/// A number, NaN if blank. `None` if it is not one.
pub(super) fn real(line: &str, start: usize, width: usize) -> Option<f64> {
    let s = text(line, start, width);
    if s.is_empty() { return Some(f64::NAN); }
    let mut buffer = [0; 24];
    let digits = buffer.get_mut(..s.len())?;
    digits.copy_from_slice(s.as_bytes());
    for b in &mut *digits { if *b == b'D' { *b = b'E'; } }
    number(std::str::from_utf8(digits).ok()?)
}

/// A number as Java's `Double.parseDouble` reads it, except hexadecimal ones and those that end in D.
pub(super) fn number(s: &str) -> Option<f64> {
    match s.strip_prefix(['+', '-']).unwrap_or(s) {
        "NaN" => return Some(f64::NAN),
        "Infinity" => return Some(if s.starts_with('-') { f64::NEG_INFINITY } else { f64::INFINITY }),
        _ => {}
    }
    let digits = s.strip_suffix(['d', 'f', 'F']).unwrap_or(s);
    if digits.bytes().any(|b| b.is_ascii_alphabetic() && !matches!(b, b'e' | b'E')) { return None; }
    digits.parse().ok()
}

/// A number as Java's `Scanner` reads it with the signs of the USA: without a letter for its type at the end, but perhaps with commas between groups of three digits.
pub(crate) fn scanned(s: &str) -> Option<f64> {
    if s.ends_with(['d', 'f', 'F']) { return None; }
    match plain_groups(s)? { Cow::Borrowed(s) => number(s), Cow::Owned(s) => number(&s) }
}

/// The same for whole numbers.
pub(crate) fn scanned_integer(s: &str) -> Option<i32> { plain_groups(s)?.parse().ok() }

/// Without the commas between groups, which must be where they belong.
fn plain_groups(s: &str) -> Option<Cow<'_, str>> {
    if !s.contains(',') { return Some(s.into()); }
    let digits = s.strip_prefix(['+', '-']).unwrap_or(s);
    let whole = &digits[..digits.find(['.', 'e', 'E']).unwrap_or(digits.len())];
    let mut groups = whole.split(',');
    let first = groups.next()?;
    let counts = |g: &str| g.bytes().all(|b| b.is_ascii_digit());
    if !(1..=3).contains(&first.len()) || first.starts_with('0') || !counts(first) || !groups.all(|g| g.len() == 3 && counts(g)) || digits[whole.len()..].contains(',') { return None; }
    Some(s.replace(',', "").into())
}

pub(super) fn integer(line: &str, start: usize, width: usize) -> Option<i32> {
    let s = text(line, start, width);
    if s.is_empty() { Some(0) } else { s.parse().ok() }
}

/// Field 1 to 4 of a line in a message.
#[derive(Clone, Copy)]
struct Fields<'a> { line: &'a str, indent: usize }

impl Fields<'_> {
    fn real(self, i: usize) -> Option<f64> { real(self.line, self.indent + 19 * (i - 1), 19) }
    fn integer(self, i: usize) -> Option<i32> { Some(rint(self.real(i)?) as i32) }
    fn all(self) -> Option<[f64; 4]> { Some([self.real(1)?, self.real(2)?, self.real(3)?, self.real(4)?]) }
    fn integers(self) -> Option<[i32; 4]> { Some(self.all()?.map(|x| rint(x) as i32)) }
}

impl Reader<'_> {
    /// Gives the file, and in it what was read of a message in which it ends.
    fn finish(mut self) -> Result<NavigationFile, Error> {
        let file = &mut self.file;
        let (record, n) = match self.state {
            State::Between => return Ok(self.file),
            State::Version | State::Header => return Err(Error::new(Orekit::UnexpectedEndOfFile, [Part::File])),
            State::First(Kind::Orbit(Family::Kepler(_), _)) => return Err(Error::unchecked("the file ends before the first line of a message")),
            State::First(Kind::Orbit(family, _)) => {
                let nothing = |offset| StateMessage { prn: 0, channel: 0, date: GnssDate::NONE.date, time: 0.0, state: [[0.0; 3]; 3], clock: [offset, 0.0], health: 0.0 };
                // GLONASS has the offset with the other sign
                (if family == Family::Sbas { Record::Sbas(nothing(0.0), SbasDetails::default()) } else { Record::Glonass(nothing(-0.0), GlonassDetails::default()) }, 0)
            }
            State::First(Kind::Notice) => (Record::Notice, 0),
            State::First(Kind::Other(n)) => (Record::Other(n), 0),
            State::Record(record, n) => (record, n),
        };
        // the fourth line of GLONASS came with version 3.05, and some files that claim it do not have it
        file.messages.unfinished = !matches!(record, Record::Glonass(..) if n == 3);
        if file.messages.unfinished { self.how.remark(self.number as usize, "the file ends within a message"); }
        match record {
            Record::Kepler(mut b, mut d) => {
                b.elements = limited_elements(b.elements)?;
                let civil = matches!(b.message, Message::Cnav | Message::Cnv1 | Message::Cnv2 | Message::Cnv3 | Message::L1nv);
                if n < 6 && !civil { b.accuracy = 0.0; }
                // the sixth line sets it to 0
                if n < 6 && b.system == System::Navic && !civil { d.clock_issue = b.issue; }
                // geostationary
                if n < 5 && civil && b.system == System::Beidou { d.orbit = 1; }
                file.messages.broadcasts.push(b);
                file.details.push(d);
            }
            Record::Glonass(m, d) => file.add_glonass(m, d),
            Record::Sbas(m, d) => { file.messages.sbas.push(m); file.sbas.push(d); }
            Record::Notice => if let Some(notice) = file.notices.last_mut() {
                let all = notice.subject.units().iter().flatten().filter(|u| **u != 0.0).count();
                notice.values.resize(all, 0.0);
            },
            Record::Other(_) => {}
        }
        Ok(self.file)
    }

    fn line(&mut self, raw: &str) -> Option<()> {
        let row = Row::new(raw);
        let line = &*row.plain;
        self.state = match std::mem::replace(&mut self.state, State::Between) {
            State::Version => self.version(&row)?,
            State::Header => self.header(&row)?,
            State::Between => self.start(&row)?,
            State::First(kind) => self.first(&row, kind)?,
            State::Record(record, n) if line.starts_with("   ") => self.next(&row, record, n + 1)?,
            State::Record(Record::Glonass(m, d), 3) => { self.file.add_glonass(m, d); self.start(&row)? }
            State::Record(..) => return None,
        };
        Some(())
    }

    /// What is in the columns of the labels. Java asks there without looking at the length of the line.
    fn label<'b>(&mut self, row: &'b Row) -> Option<&'b str> { row.label(60).or_else(|| self.how.fail_unchecked("a header line of less than 60 characters")) }

    /// A date by its week, unless Orekit would count weeks until it overflows.
    fn week(&mut self, week: i32, seconds: f64, calendar: Calendar) -> Option<GnssDate> { dated(self.how, week, seconds, calendar, self.rollover) }

    fn version(&mut self, row: &Row) -> Option<State> {
        let line = &*row.plain;
        if self.label(row)? != "RINEX VERSION / TYPE" { return None; }
        let version = real(line, 0, 9)?;
        if !VERSIONS.iter().any(|v| (version - v).abs() < 1.0e-4) {
            return self.how.fail(Error::new(Orekit::UnsupportedFileFormatVersion, [version.into(), Part::File, "2.0, 2.01, 2.1, 2.11, 3.01, 3.02, 3.03, 3.04, 3.05, 4.0, 4.01, 4.02".into()]));
        }
        if !matches!(line.as_bytes()[20], b'N' | b'G') { return self.how.fail(Error::new(Orekit::WrongParsingType, [Part::File])); }
        self.version = version;
        self.file.header.version = version;
        if version >= 3.0 {
            self.file.header.system = self.how.part(system_of(&row.original(40, 1)))?;
        } else {
            // the system is somewhere in the line, GPS if it is not
            let entry = line.get(..80)?.to_ascii_uppercase();
            let names = [("BEIDOU", Some(Family::Kepler(System::Beidou))), ("GALILEO", Some(Family::Kepler(System::Galileo))), ("GPS", Some(Family::Kepler(System::Gps))),
                ("NAVIC", Some(Family::Kepler(System::Navic))), ("QZSS", Some(Family::Kepler(System::Qzss))), ("MIXED", None),
                ("GLONASS", Some(Family::Glonass)), ("SBAS", Some(Family::Sbas))];
            self.system = names.iter().find(|(name, _)| entry.contains(name)).map_or(Some(Family::Kepler(System::Gps)), |n| n.1);
            self.file.header.system = match self.system { Some(Family::Kepler(system)) => system.letter() as u8, Some(Family::Glonass) => b'R', Some(Family::Sbas) => b'S', None => b'M' };
        }
        Some(State::Header)
    }

    fn header(&mut self, row: &Row) -> Option<State> {
        let line = &*row.plain;
        let real = |start, width| row.real(start, width);
        let integer = |start, width| row.integer(start, width);
        let label = self.label(row)?;
        let h = &mut self.file.header;
        match (label, self.version as i32) {
            ("PGM / RUN BY / DATE", _) => h.program = Some(self.how.part(Program::new(row.words(0, 20), row.words(20, 20), row.text(40, 20), self.utc))?),
            ("END OF HEADER", v) => return if h.program.is_some() && (v < 4 || h.leap_seconds[0] >= 0) { Some(State::Between) } else { self.how.fail(Error::new(Orekit::IncompleteHeader, [Part::File])) },
            ("LEAP SECONDS", _) => h.leap_seconds = [integer(0, 6)?, integer(6, 6)?, integer(12, 6)?, integer(18, 6)?],
            ("COMMENT", _) => self.file.comments.push((self.number, row.words(0, 60))),
            ("DOI", 4) => h.doi = Some(row.words(0, 60)),
            ("LICENSE OF USE", 4) => h.license = Some(row.words(0, 60)),
            ("STATION INFORMATION", 4) => h.station = Some(row.words(0, 60)),
            ("MERGED FILE", 4) => h.merged = integer(0, 9)?,
            (label @ ("ION ALPHA" | "ION BETA"), 2) => {
                let values = [real(2, 12)?, real(14, 12)?, real(26, 12)?, real(38, 12)?];
                self.klobuchar("GPS", '\0', (label == "ION BETA") as usize, values);
            }
            ("DELTA-UTC: A0,A1,T,W", 2) => {
                let (offset, seconds, week) = ([real(3, 19)?, real(22, 19)?], integer(41, 9)? as f64, integer(50, 9)?);
                let calendar = match h.system { b'G' | b'J' | b'S' => Calendar::Gps, b'I' => Calendar::Navic, b'E' => Calendar::Galileo, b'C' => Calendar::Beidou,
                    system => return self.how.fail(Error::new(Orekit::InvalidSatelliteSystem, [system_name(system)])) };
                let date = dated(self.how, week, seconds, calendar, self.rollover)?.date;
                h.time.push(TimeCorrection { kind: "GPUT".into(), date: Some(date), offset, satellite: String::new(), utc: 0 });
            }
            ("CORR TO SYSTEM TIME", 2) => {
                let (year, month, day, offset) = (integer(0, 6)?, integer(6, 6)?, integer(12, 6)?, real(21, 19)?);
                let day = self.how.part(DateTime::new(year, month, day, 0, 0, 0.0))?;
                h.time.push(TimeCorrection { kind: "GLUT".into(), date: Some(FileScale::Glonass(self.utc).epoch(&day)), offset: [offset, 0.0], satellite: String::new(), utc: 0 });
            }
            ("IONOSPHERIC CORR", 3) => {
                let Some(system) = one_of(text(line, 0, 3), &["GAL", "GPS", "QZS", "BDS", "IRN"]) else { return self.how.fail_unchecked("an unknown kind of ionospheric correction") };
                let mark = row.words(54, 1).chars().next().unwrap_or(' ');
                let first = [real(5, 12)?, real(17, 12)?, real(29, 12)?];
                if system == "GAL" { h.ionosphere.push(IonosphereCorrection { system, time_mark: mark, coefficients: [[first[0], first[1], first[2], 0.0], [0.0; 4]] }); }
                else { self.klobuchar(system, mark, (line.as_bytes()[3] != b'A') as usize, [first[0], first[1], first[2], real(41, 12)?]); }
            }
            ("TIME SYSTEM CORR", 3) => {
                let (offset, seconds, week, utc) = ([real(5, 17)?, real(22, 16)?], integer(38, 7)? as f64, integer(46, 5)?, integer(57, 2)?);
                let calendar = if h.system == b'C' { Calendar::Beidou } else { Calendar::Gps };
                let date = if h.system == b'R' { None } else { Some(dated(self.how, week, seconds, calendar, self.rollover)?.date) };
                h.time.push(TimeCorrection { kind: row.words(0, 4), date, offset, satellite: row.words(51, 5), utc });
            }
            _ => return None,
        }
        Some(State::Header)
    }

    /// Keeps one set of coefficients until the other is there.
    fn klobuchar(&mut self, system: &'static str, time_mark: char, set: usize, values: [f64; 4]) {
        self.klobuchar[set] = Some(values);
        if let [Some(alpha), Some(beta)] = self.klobuchar {
            self.file.header.ionosphere.push(IonosphereCorrection { system, time_mark, coefficients: [alpha, beta] });
            self.klobuchar = [None; 2];
        }
    }

    /// A line that starts a record.
    fn start(&mut self, row: &Row) -> Option<State> {
        let line = &*row.plain;
        if self.version < 3.0 {
            integer(line, 0, 2)?;
            return self.first(row, Kind::Orbit(self.system?, None));
        }
        if self.version < 4.0 {
            let Some(&letter) = line.as_bytes().first() else { return self.how.fail_unchecked(EMPTY) };
            let family = family(letter)?;
            integer(line, 2, 2)?;
            return self.first(row, Kind::Orbit(family, None));
        }
        let kind = line.get(..5).filter(|k| matches!(*k, "> EPH" | "> STO" | "> EOP" | "> ION"))?;
        let letter = self.how.part(system_of(&row.words(6, 1)))?;
        integer(line, 7, 2)?;
        let (name, variant) = (text(line, 10, 4), text(line, 15, 4));
        Some(State::First(match kind {
            // without a name, the message is taken as before version 4
            "> EPH" if line.len() <= 10 => Kind::Orbit(family(letter)?, None),
            "> EPH" => match (family(letter)?, name) {
                (f @ Family::Glonass, "FDMA") | (f @ Family::Sbas, "SBAS") => Kind::Orbit(f, None),
                (Family::Glonass, "L1OC" | "L3OC") => Kind::Other(8),
                (f @ Family::Kepler(system), _) => Kind::Orbit(f, Some(message(system, name)?)),
                _ => return None,
            },
            "> STO" | "> EOP" | "> ION" => {
                let subject = match (kind, letter, name, variant) {
                    ("> STO", ..) => Subject::TimeOffset { of: "", from: "", sbas: "", utc: "" },
                    ("> EOP", ..) => Subject::EarthOrientation,
                    (_, b'E', ..) => Subject::NeQuickG,
                    (_, b'C', "CNVX", _) => Subject::Bdgim,
                    (_, b'I', "L1NV", "KLOB") => Subject::NavicKlobuchar,
                    (_, b'I', "L1NV", "NEQN") => Subject::NavicNeQuickN,
                    (_, b'R', ..) => Subject::GlonassCdms,
                    _ => Subject::Klobuchar { area: "" },
                };
                let given = |column| (line.len() > column).then(|| row.words(column, 4));
                self.file.notices.push(Notice { subject, system: letter, prn: integer(line, 7, 2)?, message: given(10), variant: given(15), date: GnssDate::NONE.date, values: Vec::new() });
                Kind::Notice
            }
            _ => return None,
        }))
    }

    /// The line with the satellite, the clock date and the clock.
    fn first(&mut self, row: &Row, kind: Kind) -> Option<State> {
        let line = &*row.plain;
        let old = self.version < 3.0;
        if line.is_empty() && !old { return self.how.fail_unchecked(EMPTY); }
        // orbits start with a letter
        let orbit = line.starts_with(['G', 'R', 'E', 'C', 'I', 'J', 'S']);
        let (family, message) = match kind {
            Kind::Other(n) => return orbit.then_some(State::Record(Record::Other(n), 0)),
            Kind::Notice => return if line.starts_with(' ') { self.notice(row, 0) } else { None },
            Kind::Orbit(family, message) => (family, message),
        };
        if !old && !orbit { return None; }
        let fields = Fields { line, indent: if old { 3 } else { 4 } };
        // for version 2 Orekit reads only GPS and GLONASS in the columns of that version
        if old && matches!(family, Family::Glonass | Family::Kepler(System::Gps)) {
            let shift = (family == Family::Glonass) as usize;
            let part = |i: usize| integer(line, 2 + 3 * i + shift, 3 - shift);
            let year = part(0)?;
            let scale = if shift == 1 { Scale::Utc(self.utc) } else { Scale::Gps };
            let second = real(line, 17, 5)?;
            let date = DateTime::new(year.checked_add(if year >= 80 { 1900 } else { 2000 })?, part(1)?, part(2)?, part(3)?, part(4)?, if second.is_nan() { 0.0 } else { second });
            let date = self.how.part(date)?;
            if second.is_nan() { self.how.note(self.number, "a date without seconds").ok()?; }
            let date = if second.is_nan() { Epoch(TimeOffset::NAN) } else { scale.to_epoch(&date) };
            return self.message(family, message, integer(line, 0, 2)?, date, [real(line, 22, 19)?, real(line, 41, 19)?, real_unless(shift == 1, line, 60)?]);
        }
        let scale = match family {
            Family::Kepler(System::Beidou) => Scale::Beidou,
            Family::Glonass => Scale::Utc(self.utc),
            Family::Sbas if (self.version - 3.01).abs() < 0.005 => Scale::Utc(self.utc),
            _ => Scale::Gps,
        };
        let (prn, date) = (integer(line, 1, 2)?, date_time(line, self.how)?);
        self.message(family, message, prn, scale.to_epoch(&date), [fields.real(2)?, fields.real(3)?, fields.real(4)?])
    }

    fn message(&mut self, family: Family, message: Option<Message>, prn: i32, date: Epoch, clock: [f64; 3]) -> Option<State> {
        let [a0, a1, a2] = clock;
        let state = |clock, time| StateMessage { prn, channel: 0, date, time, state: [[0.0; 3]; 3], clock, health: 0.0 };
        Some(State::Record(match family {
            Family::Glonass => Record::Glonass(state([a0, a1], a2 - (a2 / 86400.0) as i32 as f64 * 86400.0), GlonassDetails::default()),
            Family::Sbas => Record::Sbas(state([a0, a1], a2), SbasDetails::default()),
            Family::Kepler(system) => {
                let read = GnssDate::from_epoch(date, calendar(system));
                let toe = self.week(read.week.try_into().unwrap_or(i32::MAX), limited(read.seconds, 0.0, WEEK), calendar(system))?;
                let message = message.unwrap_or(if matches!(system, System::Galileo | System::Beidou) { Message::Unnamed } else { Message::Lnav });
                Record::Kepler(Broadcast { system, message, prn, issue: 0, toe, toc: toe, sent: GnssDate::NONE, elements: START, rates: [0.0; 3],
                    motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock, tgd: 0.0, delays: [0.0; 2], accuracy: f64::NAN, health: 0.0 }, Details::default())
            }
        }, 0))
    }

    /// Line `n` of the last notice.
    fn notice(&mut self, row: &Row, n: usize) -> Option<State> {
        let line = &*row.plain;
        let f = Fields { line, indent: 4 };
        let notice = self.file.notices.last_mut()?;
        match &mut notice.subject {
            Subject::TimeOffset { of, from, sbas, utc } if n == 0 => {
                let how = &mut *self.how;
                let mut system = |start| one_of(text(line, start, 2), &["GP", "GL", "GA", "UT", "QZ", "BD", "IR", "SB"])
                    .or_else(|| how.fail(Error::new(Orekit::UnknownTimeSystem, [if line.len() > start { row.words(start, 2) } else { "null".into() }.into()])));
                (*of, *from) = (system(24)?, system(26)?);
                let known = one_of(text(line, 43, 18), &["", "WAAS", "EGNOS", "MSAS", "GAGAN", "SDCM", "BDSBAS", "SACCSA", "KASS", "A_SBAS", "SPAN"]);
                *sbas = known.or_else(|| how.fail_unchecked("an unknown satellite based system"))?;
                *utc = utc_name(text(line, 62, 18)).or_else(|| how.fail(Error::new(Orekit::UnknownUtcId, [row.words(62, 18).into()])))?;
            }
            Subject::Klobuchar { area } if n == 2 => {
                let areas = ["WIDE", "JAPN"];
                let known = if self.version <= 4.01 { usize::try_from(f.integer(2)?).ok().and_then(|i| areas.get(i).copied()) } else { one_of(notice.variant.as_deref().unwrap_or(""), &areas) };
                *area = known.unwrap_or("");
            }
            _ => {}
        }
        if n == 0 {
            let Some(scale) = FileScale::of(notice.system).and_then(|name| FileScale::named(name, self.utc)) else { return self.how.fail_unchecked("a satellite system without a time scale") };
            notice.date = scale.epoch(&date_time(line, self.how)?);
        }
        let units = notice.subject.units();
        for (i, &unit) in units[n].iter().enumerate().filter(|(_, u)| **u != 0.0) {
            let x = f.real(i + 1)? * unit;
            // flags and issues of data are whole numbers
            notice.values.push(match (notice.subject, n) {
                (Subject::NeQuickG, 1) => rint(x) as i32 as f64,
                (Subject::NavicKlobuchar | Subject::NavicNeQuickN, 0) => x as i32 as f64,
                _ => x,
            });
        }
        Some(if n + 1 == units.len() { State::Between } else { State::Record(Record::Notice, n as u8) })
    }

    /// Line `n` after the first one of a record.
    fn next(&mut self, row: &Row, record: Record, n: u8) -> Option<State> {
        let line = &*row.plain;
        let f = Fields { line, indent: if self.version < 3.0 { 3 } else { 4 } };
        let (record, done) = match record {
            Record::Other(count) => (record, n == count),
            Record::Notice => return self.notice(row, n as usize),
            Record::Kepler(mut b, mut d) => {
                let done = self.kepler(&mut b, &mut d, f, n)?;
                if done {
                    match limited_elements(b.elements) { Ok(elements) => b.elements = elements, Err(why) => { self.open.get_or_insert(why); } }
                    self.file.messages.broadcasts.push(b);
                    self.file.details.push(d);
                }
                (Record::Kepler(b, d), done)
            }
            Record::Glonass(mut m, mut d) => {
                if n < 4 { coordinates(&mut m, f, n)?; } else {
                    let [status, delay, accuracy, health] = f.all()?;
                    let known = |x: f64, or: f64| if x.is_nan() { or } else { x };
                    d = GlonassDetails { status: rint(status) as i32, health: rint(known(health, 15.0)) as i32, group_delay: known(delay, 0.999999999999e9), accuracy };
                }
                match n { 1 => m.health = f.real(4)?, 2 => m.channel = f.real(4)? as i32, _ => {} }
                let done = n == 4 || n == 3 && self.version < 3.045;
                if done { self.file.add_glonass(m, d); }
                (Record::Glonass(m, d), done)
            }
            Record::Sbas(mut m, mut d) => {
                coordinates(&mut m, f, n)?;
                let last = f.real(4)?;
                match n {
                    1 => m.health = last,
                    2 => d.accuracy = last,
                    _ => { d.issue = last as i32; self.file.messages.sbas.push(m); self.file.sbas.push(d); }
                }
                (Record::Sbas(m, d), n == 3)
            }
        };
        Some(if done { State::Between } else { State::Record(record, n) })
    }

    /// Takes one line of a message with Keplerian elements; true if it was the last one.
    fn kepler(&mut self, b: &mut Broadcast, d: &mut Details, f: Fields, n: u8) -> Option<bool> {
        use Message::*;
        let (system, message) = (b.system, b.message);
        // Lnav, and the messages that share its lines
        let classic = matches!(message, Unnamed | Lnav | Inav | Fnav | D1 | D2);
        let civil_beidou = system == System::Beidou && !classic;
        let rollover = self.rollover;
        let how = &mut *self.how;
        let mut date = |week, seconds| dated(how, week, seconds, calendar(system), rollover);
        let monitoring = |b: &mut Broadcast, d: &mut Details| -> Option<()> {
            let health;
            [d.monitoring, health, d.flags, d.clock_issue] = f.integers()?;
            b.health = health as f64;
            Some(())
        };
        let mut sent = |b: &mut Broadcast| -> Option<()> { b.sent = date(b.toe.week as i32, f.real(1)?)?; Some(()) };
        match n {
            1 => {
                [_, b.harmonics[1][1], b.motion[0], b.elements[5]] = f.all()?;
                if classic { b.issue = f.integer(1)?; } else { b.rates[0] = f.real(1)?; }
            }
            2 => {
                let root;
                [b.harmonics[0][0], b.elements[1], b.harmonics[0][1], root] = f.all()?;
                b.elements[0] = root * root;
            }
            3 => {
                let seconds;
                [seconds, b.harmonics[2][0], b.elements[4], b.harmonics[2][1]] = f.all()?;
                b.toe = date(b.toe.week as i32, limited(seconds, 0.0, WEEK))?;
            }
            4 => {
                [b.elements[2], b.harmonics[1][0], b.elements[3], b.rates[2]] = f.all()?;
            }
            5 => {
                b.rates[1] = f.real(1)?;
                if classic {
                    b.toe = date(f.integer(3)?, b.toe.seconds)?;
                    if message == Lnav { d.codes = [f.integer(2)?, f.integer(4)?]; }
                    if system == System::Galileo { d.flags = f.integer(2)?; }
                } else {
                    b.motion[1] = f.real(2)?;
                    if message == L1nv { d.flags = f.integer(4)?; }
                    else if civil_beidou {
                        d.orbit = Some(f.integer(3)?).filter(|t| (0..4).contains(t)).unwrap_or(-1);
                        b.toe = date(b.toe.week as i32, limited(f.real(4)?, 0.0, WEEK))?;
                    } else { [d.accuracy[1], d.accuracy[2]] = [f.integer(3)?, f.integer(4)?]; }
                }
            }
            6 => {
                let [first, second, third, fourth] = f.all()?;
                if civil_beidou { d.accuracy = f.integers()?; return Some(false); }
                b.health = if system == System::Galileo { second } else { rint(second) as i32 as f64 };
                if classic { b.accuracy = first; } else { d.accuracy[0] = f.integer(1)?; }
                if message == Lnav { d.clock_issue = f.integer(4)?; }
                if message == L1nv { d.corrections[4] = fourth; } else if !classic { d.accuracy[3] = f.integer(4)?; }
                if message == Lnav && system == System::Navic {
                    let Ok(index) = usize::try_from(rint(first) as i32) else { return self.how.fail_unchecked("a negative index of accuracy") };
                    b.accuracy = NAVIC_ACCURACY[index.min(15)];
                }
                if matches!(system, System::Galileo | System::Beidou) { b.delays = [third, fourth]; } else { b.tgd = third; }
            }
            7 if classic => {
                sent(b)?;
                match system { System::Galileo | System::Navic => {} System::Beidou => d.clock_issue = f.integer(2)?, _ => d.fit_interval = f.integer(2)? }
                return Some(true);
            }
            7 if civil_beidou && message != Cnv3 => {
                d.corrections[0] = f.real(if message == Cnv1 { 1 } else { 2 })?;
                b.delays = [f.real(3)?, f.real(4)?];
            }
            7 if civil_beidou => monitoring(b, d)?,
            7 => d.corrections[..4].copy_from_slice(&f.all()?),
            8 if message == L1nv || message == Cnv3 => { sent(b)?; return Some(true); }
            8 if civil_beidou => monitoring(b, d)?,
            8 if message == Cnv2 => d.corrections[4..].copy_from_slice(&[f.real(1)?, f.real(2)?]),
            _ => {
                sent(b)?;
                if civil_beidou { b.issue = f.integer(4)?; } else { d.flags = f.integer(3)?; }
                return Some(true);
            }
        }
        Some(false)
    }
}

/// Date with a year of four digits, and whole seconds.
fn date_time(line: &str, how: &mut Reading) -> Option<DateTime> {
    let part = |start| integer(line, start, 2);
    how.part(DateTime::new(integer(line, 4, 4)?, part(9)?, part(12)?, part(15)?, part(18)?, part(21)? as f64))
}

fn dated(how: &mut Reading, week: i32, seconds: f64, calendar: Calendar, rollover: Option<i32>) -> Option<GnssDate> {
    how.part(GnssDate::new(week, seconds, calendar, rollover))
}


/// The third number of the first line, which old GLONASS files use for something Orekit does not read.
fn real_unless(skip: bool, line: &str, start: usize) -> Option<f64> { if skip { Some(0.0) } else { real(line, start, 19) } }

fn coordinates(m: &mut StateMessage, f: Fields, n: u8) -> Option<()> {
    let k = n as usize - 1;
    for (i, row) in m.state.iter_mut().enumerate() { row[k] = f.real(i + 1)? * 1000.0; }
    Some(())
}

/// Week numbers in RINEX are GPS weeks, except for BeiDou.
fn calendar(system: System) -> Calendar { if system == System::Beidou { Calendar::Beidou } else { Calendar::Gps } }

fn family(letter: u8) -> Option<Family> {
    Some(match letter {
        b'G' => Family::Kepler(System::Gps), b'E' => Family::Kepler(System::Galileo), b'C' => Family::Kepler(System::Beidou),
        b'J' => Family::Kepler(System::Qzss), b'I' => Family::Kepler(System::Navic),
        b'R' => Family::Glonass, b'S' => Family::Sbas,
        _ => return None,
    })
}

fn message(system: System, name: &str) -> Option<Message> {
    use {Message::*, System::*};
    Some(match (system, name) {
        (Gps | Qzss | Navic, "LNAV") => Lnav,
        (Gps | Qzss, "CNAV") => Cnav,
        (Gps | Qzss | Beidou, "CNV2") => Cnv2,
        (Beidou, "CNV1") => Cnv1,
        (Beidou, "CNV3") => Cnv3,
        (Beidou, "D1") => D1,
        (Beidou, "D2") => D2,
        (Galileo, "INAV") => Inav,
        (Galileo, "FNAV") => Fnav,
        (Navic, "L1NV") => L1nv,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_like_a_scanner() {
        // what java.util.Scanner says of each
        for (s, x) in [("0.0d", None), ("0.0f", None), ("0.0F", None), ("0.0D", None), ("1e+5", Some(1e5)), ("1e", None), (".5", Some(0.5)), ("5.", Some(5.0)), (".", None), ("+5", Some(5.0)), ("1,000.5", Some(1000.5)),
            ("-1,000,000.25", Some(-1000000.25)), ("1,000e1", Some(1e4)), ("10,00", None), ("1000,000", None), ("01,000", None), ("0,000", None), (",5", None), ("1,", None), ("1.5,000", None), ("-Infinity", Some(f64::NEG_INFINITY)), ("0x1p3", None)] {
            assert_eq!(scanned(s), x, "{s}");
        }
        for (s, x) in [("2,016", Some(2016)), ("+5", Some(5)), ("00005", Some(5)), ("-5", Some(-5)), ("1e5", None), ("5.", None), ("2147483648", None)] { assert_eq!(scanned_integer(s), x, "{s}"); }
    }

    /// From Orekit's test file Example_GPS_Rinex304.n.
    const FILE: &str = "     3.04           N: GNSS NAV DATA    G: GPS              RINEX VERSION / TYPE
sbf2rin-13.8.0                          20210307 000819 UTC PGM / RUN BY / DATE
                                                            END OF HEADER
G01 2021 03 05 23 59 44 7.477793842554E-04-8.412825991400E-12 0.000000000000E+00
     9.000000000000E+00-7.434375000000E+01 4.088027425608E-09 1.258707807055E+00
    -3.753229975700E-06 1.047585485503E-02 7.394701242447E-06 5.153690633774E+03
     5.183840000000E+05-1.359730958939E-07-1.936900950511E+00 1.136213541031E-07
     9.833041013284E-01 2.525937500000E+02 8.208058952773E-01-8.015691028563E-09
    -1.053615315878E-10 1.000000000000E+00 2.147000000000E+03 0.000000000000E+00
     2.000000000000E+00 0.000000000000E+00 4.656612873077E-09 9.000000000000E+00
     5.112180000000E+05 4.000000000000E+00
";

    fn read(text: &str) -> Result<Messages, Error> {
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        Messages::rinex(text, &utc, Some(8000))
    }

    #[test]
    fn whole_messages_only() {
        let file = read(FILE).unwrap();
        let [b] = file.broadcasts[..] else { panic!() };
        assert_eq!((b.system, b.message, b.prn, b.issue, b.toe.week, b.toe.seconds), (System::Gps, Message::Lnav, 1, 9, 2147, 518384.0));
        assert_eq!((b.elements[1], b.clock[0], b.tgd), (1.047585485503e-2, 7.477793842554e-4, 4.656612873077e-9));
        for (line, (end, _)) in FILE.match_indices('\n').enumerate() {
            let found = read(&FILE[..end]);
            if line < 2 { assert!(found.is_err()); continue; }
            let found = found.unwrap();
            assert_eq!((found.broadcasts.len(), found.unfinished), ((line > 2) as usize, (3..10).contains(&line)), "{}", &FILE[..end]);
            // what the file says, or where Orekit starts from
            if let [cut] = found.broadcasts[..] {
                assert_eq!(cut.elements[0], if line < 5 { 2.6e7 } else { b.elements[0] });
                assert_eq!(cut.elements[2], if line < 7 { 56.0f64.to_radians() } else { b.elements[2] });
                assert_eq!(cut.sent.seconds.is_nan(), line < 10);
            }
        }
        assert!(read("").is_err());
        // three lines are whole for GLONASS, and so is a fourth one from version 3.05 on
        let mut text = FILE[..FILE.find("G01").unwrap()].replace("3.04 ", "3.05 ").replace("G: GPS    ", "R: GLONASS") + "R01 2021 02 17 22 15 00 7.514376193285D-05 0.000000000000D+00 3.384000000000D+05\n";
        for lines in 0..=4 {
            let found = read(&text).unwrap();
            assert_eq!((found.glonass.len(), found.unfinished), (1, lines < 3), "{text}");
            text += "    -1.755029345703D+04-2.402894973755D+00 9.313225746155D-10 0.000000000000D+00\n";
        }
    }

    /// Damaged text must never panic.
    #[test]
    fn damage_is_an_error() {
        let mut seed = 1u64;
        let mut random = |n: usize| { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 33) as usize % n };
        let mut refused = 0;
        for _ in 0..20_000 {
            let mut text: Vec<char> = FILE.chars().collect();
            for _ in 0..1 + random(3) {
                let at = random(text.len());
                match random(4) {
                    0 => { text.remove(at); }
                    1 => text.truncate(at + 1),
                    _ => text[at] = [' ', '9', '-', '+', '.', 'E', 'x', '\n', '\r', '\u{e9}', '\u{1f6f0}', '\0', '>', 'R', 'C', 'S', '2', '4'][random(18)],
                }
            }
            refused += read(&text.iter().collect::<String>()).is_err() as usize;
        }
        assert!(refused > 10_000, "{refused}");
    }

    #[test]
    fn numbers_like_java() {
        let one = |s: &str| real(s, 0, 19);
        assert_eq!(["1.5D+01", " -.5 ", "5.", "+3e2", "1f", "1.0d"].map(one), [Some(15.0), Some(-0.5), Some(5.0), Some(300.0), Some(1.0), Some(1.0)]);
        assert_eq!(["inf", "nan", "infinity", "1 2", "--1", "e5", ".", "+", "1e", "0.1.2"].map(one), [None; 10]);
        assert!(one("   ").unwrap().is_nan() && one("NaN").unwrap().is_nan() && one("-Infinity") == Some(f64::NEG_INFINITY));
    }
}
