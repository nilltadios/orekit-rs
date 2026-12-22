//! RINEX navigation files, versions 2 to 4.
//!
//! Follows Orekit's reader in what it accepts, except that
//! - a file that stops in the middle of a message is an error (Orekit returns the message with zeros for what is missing, finding N3),
//!   as are a version 2 clock date without seconds and week numbers or times beyond all reason;
//! - header lines are checked but not kept, except that the date of the program run is not checked;
//! - version 4 records that carry no orbit (time offsets, Earth orientation, ionosphere) are recognized, but their contents are not
//!   checked or kept.
use super::{Broadcast, Calendar, GnssDate, Message, StateMessage, System};
use crate::math::fast::rint;
use crate::time::{Date, DateTime, Epoch, Scale, Utc};
use std::f64::consts::PI;

const VERSIONS: [f64; 12] = [2.0, 2.01, 2.10, 2.11, 3.01, 3.02, 3.03, 3.04, 3.05, 4.00, 4.01, 4.02];
/// NavIC user range accuracy (m) by index.
const NAVIC_ACCURACY: [f64; 16] = [2.40, 3.40, 4.85, 6.85, 9.65, 13.65, 24.00, 48.00, 96.00, 192.00, 384.00, 768.00, 1536.00, 3072.00, 6144.00, f64::NAN];

/// The messages of a file, in file order.
#[derive(Clone, Debug, Default)]
pub struct Rinex {
    pub version: f64,
    pub broadcasts: Vec<Broadcast>,
    pub glonass: Vec<StateMessage>,
    pub sbas: Vec<StateMessage>,
}

impl Rinex {
    /// Reads a file. `rollover` (days since 2000-01-01, Orekit takes the last day of its Earth orientation data) says how to read
    /// week numbers below one cycle, see [`GnssDate::new`].
    pub fn parse(text: &str, utc: &Utc, rollover: Option<i32>) -> Result<Self, String> {
        let mut reader = Reader { utc, rollover, file: Self::default(), system: None, ran: false, leap: 0, state: State::Version };
        for (i, line) in Lines(text).enumerate() {
            let plain;
            let line = if line.is_ascii() { line } else {
                // columns are counted in UTF-16 units
                plain = line.chars().flat_map(|c| std::iter::repeat_n(if c.is_ascii() { c } else { '?' }, c.len_utf16())).collect::<String>();
                &plain
            };
            reader.line(line).ok_or_else(|| format!("cannot read RINEX navigation line {}: {line}", i + 1))?;
        }
        match std::mem::replace(&mut reader.state, State::Version) {
            State::Between => Ok(reader.file),
            // the fourth line came with version 3.05, and some files that claim it do not have it
            State::Record(Record::Glonass(m), 3) => { reader.file.glonass.push(m); Ok(reader.file) }
            State::Version | State::Header => Err("the RINEX navigation file ends within its header".into()),
            _ => Err("the RINEX navigation file ends within a message".into()),
        }
    }
}

/// Lines ending in LF, CR or both.
struct Lines<'a>(&'a str);

impl<'a> Iterator for Lines<'a> {
    type Item = &'a str;
    fn next(&mut self) -> Option<&'a str> {
        if self.0.is_empty() { return None; }
        let end = self.0.bytes().position(|b| b == b'\n' || b == b'\r').unwrap_or(self.0.len());
        let (line, rest) = self.0.split_at(end);
        self.0 = rest.strip_prefix("\r\n").or_else(|| rest.get(1..)).unwrap_or("");
        Some(line)
    }
}

struct Reader<'a> {
    utc: &'a Utc,
    rollover: Option<i32>,
    file: Rinex,
    /// Named in the header; needed for version 2 only.
    system: Option<Family>,
    /// Whether the header names who ran the program.
    ran: bool,
    /// Leap seconds; version 4 files must not give a negative number.
    leap: i32,
    state: State,
}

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
    /// Something else, with this many lines after the first one.
    Other(u8),
}

enum Record { Kepler(Broadcast), Glonass(StateMessage), Sbas(StateMessage), Other(u8) }

/// Text in fixed columns, without the blanks around it; empty beyond the end of the line.
fn text(line: &str, start: usize, width: usize) -> &str {
    line.get(start..line.len().min(start + width)).unwrap_or("").trim_matches(|c: char| c <= ' ')
}

/// A number, NaN if blank. `None` if it is not one, with the rules of Java's `Double.parseDouble` for decimal numbers.
fn real(line: &str, start: usize, width: usize) -> Option<f64> {
    let s = text(line, start, width);
    if s.is_empty() { return Some(f64::NAN); }
    match s.strip_prefix(['+', '-']).unwrap_or(s) {
        "NaN" => return Some(f64::NAN),
        "Infinity" => return Some(if s.starts_with('-') { f64::NEG_INFINITY } else { f64::INFINITY }),
        _ => {}
    }
    let mut buffer = [0; 24];
    let digits = buffer.get_mut(..s.len())?;
    digits.copy_from_slice(s.as_bytes());
    for b in &mut *digits { if *b == b'D' { *b = b'E'; } }
    let digits = std::str::from_utf8(digits).ok()?;
    let digits = digits.strip_suffix(['d', 'f', 'F']).unwrap_or(digits);
    if digits.bytes().any(|b| b.is_ascii_alphabetic() && !matches!(b, b'e' | b'E')) { return None; }
    digits.parse().ok()
}

fn integer(line: &str, start: usize, width: usize) -> Option<i32> {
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
}

/// Brings a value into a range; NaN stays.
fn limited(x: f64, low: f64, high: f64) -> f64 { if x <= low { low } else if x >= high { high } else { x } }

impl Reader<'_> {
    fn line(&mut self, line: &str) -> Option<()> {
        self.state = match std::mem::replace(&mut self.state, State::Between) {
            State::Version => self.version(line)?,
            State::Header => self.header(line)?,
            State::Between => self.start(line)?,
            State::First(kind) => self.first(line, kind)?,
            State::Record(record, n) if line.starts_with("   ") => self.next(line, record, n + 1)?,
            State::Record(Record::Glonass(m), 3) => { self.file.glonass.push(m); self.start(line)? }
            State::Record(..) => return None,
        };
        Some(())
    }

    fn version(&mut self, line: &str) -> Option<State> {
        if text(line.get(60..)?, 0, line.len()) != "RINEX VERSION / TYPE" { return None; }
        let version = real(line, 0, 9)?;
        if !VERSIONS.iter().any(|v| (version - v).abs() < 1.0e-4) || !matches!(line.as_bytes()[20], b'N' | b'G') { return None; }
        self.file.version = version;
        if version >= 3.0 {
            if !line.as_bytes()[40].is_ascii_uppercase() { return None; }
        } else {
            // the system is somewhere in the line, GPS if it is not
            let entry = line.get(..80)?.to_ascii_uppercase();
            let names = [("BEIDOU", Some(Family::Kepler(System::Beidou))), ("GALILEO", Some(Family::Kepler(System::Galileo))), ("GPS", Some(Family::Kepler(System::Gps))),
                ("NAVIC", Some(Family::Kepler(System::Navic))), ("QZSS", Some(Family::Kepler(System::Qzss))), ("MIXED", None),
                ("GLONASS", Some(Family::Glonass)), ("SBAS", Some(Family::Sbas))];
            self.system = names.iter().find(|(name, _)| entry.contains(name)).map_or(Some(Family::Kepler(System::Gps)), |n| n.1);
        }
        Some(State::Header)
    }

    fn header(&mut self, line: &str) -> Option<State> {
        let reals = |start: usize, width, n| (0..n).all(|i| real(line, start + i * width, width).is_some());
        let integers = |columns: &[(usize, usize)]| columns.iter().all(|&(start, width)| integer(line, start, width).is_some());
        let ok = match (text(line.get(60..)?, 0, line.len()), self.file.version as i32) {
            ("PGM / RUN BY / DATE", _) => { self.ran = true; true }
            ("END OF HEADER", v) => return (self.ran && (v < 4 || self.leap >= 0)).then_some(State::Between),
            ("LEAP SECONDS", _) => { self.leap = integer(line, 0, 6)?; integers(&[(6, 6), (12, 6), (18, 6)]) }
            ("COMMENT", _) | ("DOI" | "LICENSE OF USE" | "STATION INFORMATION", 4) => true,
            ("MERGED FILE", 4) => integers(&[(0, 9)]),
            ("ION ALPHA" | "ION BETA", 2) => reals(2, 12, 4),
            ("DELTA-UTC: A0,A1,T,W", 2) => reals(3, 19, 2) && integers(&[(41, 9), (50, 9)]),
            ("CORR TO SYSTEM TIME", 2) => reals(21, 19, 1) && Date::new(integer(line, 0, 6)?, integer(line, 6, 6)?, integer(line, 12, 6)?).is_some(),
            ("IONOSPHERIC CORR", 3) => match text(line, 0, 3) { "GAL" => reals(5, 12, 3), "GPS" | "QZS" | "BDS" | "IRN" => reals(5, 12, 4), _ => false },
            ("TIME SYSTEM CORR", 3) => reals(5, 17, 1) && reals(22, 16, 1) && integers(&[(38, 7), (46, 5), (57, 2)]),
            _ => false,
        };
        if !ok { return None; }
        Some(State::Header)
    }

    /// A line that starts a record.
    fn start(&mut self, line: &str) -> Option<State> {
        if self.file.version < 3.0 {
            integer(line, 0, 2)?;
            return self.first(line, Kind::Orbit(self.system?, None));
        }
        if self.file.version < 4.0 {
            integer(line, 2, 2)?;
            return self.first(line, Kind::Orbit(family(*line.as_bytes().first()?)?, None));
        }
        let kind = line.get(..5)?;
        let letter = *text(line, 6, 1).as_bytes().first().filter(|l| l.is_ascii_uppercase())?;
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
            "> STO" => Kind::Other(1),
            "> EOP" => Kind::Other(2),
            "> ION" => Kind::Other(match (letter, name, variant) {
                (b'E', ..) => 1,
                (b'I', "L1NV", "KLOB") => 3,
                (b'I', "L1NV", "NEQN") => 6,
                (b'R', ..) => 0,
                _ => 2,
            }),
            _ => return None,
        }))
    }

    /// The line with the satellite, the clock date and the clock.
    fn first(&mut self, line: &str, kind: Kind) -> Option<State> {
        let (family, message) = match kind {
            Kind::Other(n) => {
                // version 4 orbits start with a letter, other records with a blank
                let ok = if n == 8 { b"GRECIJS".contains(line.as_bytes().first()?) } else { line.starts_with(' ') };
                return ok.then_some(if n == 0 { State::Between } else { State::Record(Record::Other(n), 0) });
            }
            Kind::Orbit(family, message) => (family, message),
        };
        let old = self.file.version < 3.0;
        if !old && !b"GRECIJS".contains(line.as_bytes().first()?) { return None; }
        let fields = Fields { line, indent: if old { 3 } else { 4 } };
        // for version 2 Orekit reads only GPS and GLONASS in the columns of that version
        if old && matches!(family, Family::Glonass | Family::Kepler(System::Gps)) {
            let shift = (family == Family::Glonass) as usize;
            let part = |i: usize| integer(line, 2 + 3 * i + shift, 3 - shift);
            let year = part(0)?;
            let scale = if shift == 1 { Scale::Utc(self.utc) } else { Scale::Gps };
            let date = DateTime::new(year.checked_add(if year >= 80 { 1900 } else { 2000 })?, part(1)?, part(2)?, part(3)?, part(4)?, real(line, 17, 5)?)?;
            return self.message(family, message, integer(line, 0, 2)?, scale.to_epoch(&date), [real(line, 22, 19)?, real(line, 41, 19)?, real_unless(shift == 1, line, 60)?]);
        }
        let part = |start| integer(line, start, 2);
        let scale = match family {
            Family::Kepler(System::Beidou) => Scale::Beidou,
            Family::Glonass => Scale::Utc(self.utc),
            Family::Sbas if (self.file.version - 3.01).abs() < 0.005 => Scale::Utc(self.utc),
            _ => Scale::Gps,
        };
        let date = DateTime::new(integer(line, 4, 4)?, part(9)?, part(12)?, part(15)?, part(18)?, part(21)? as f64)?;
        self.message(family, message, part(1)?, scale.to_epoch(&date), [fields.real(2)?, fields.real(3)?, fields.real(4)?])
    }

    fn message(&self, family: Family, message: Option<Message>, prn: i32, date: Epoch, clock: [f64; 3]) -> Option<State> {
        let [a0, a1, a2] = clock;
        let state = |clock, time| StateMessage { prn, channel: 0, date, time, state: [[0.0; 3]; 3], clock, health: 0.0 };
        Some(State::Record(match family {
            Family::Glonass => Record::Glonass(state([a0, a1], a2 - (a2 / 86400.0) as i32 as f64 * 86400.0)),
            Family::Sbas => Record::Sbas(state([a0, a1], a2)),
            Family::Kepler(system) => {
                let read = GnssDate::from_epoch(date, calendar(system));
                let toe = GnssDate::new(read.week.try_into().ok()?, limited(read.seconds, 0.0, 604800.0), calendar(system), self.rollover)?;
                let message = message.unwrap_or(if matches!(system, System::Galileo | System::Beidou) { Message::Unnamed } else { Message::Lnav });
                Record::Kepler(Broadcast { system, message, prn, issue: 0, toe, toc: toe, sent: GnssDate::NONE, elements: [0.0; 6], rates: [0.0; 3],
                    motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock, tgd: 0.0, delays: [0.0; 2], accuracy: f64::NAN, health: 0.0 })
            }
        }, 0))
    }

    /// Line `n` after the first one of a record.
    fn next(&mut self, line: &str, record: Record, n: u8) -> Option<State> {
        let f = Fields { line, indent: if self.file.version < 3.0 { 3 } else { 4 } };
        let (record, done) = match record {
            Record::Other(count) => (record, n == count),
            Record::Kepler(mut b) => {
                let done = self.kepler(&mut b, f, n)?;
                if done { self.file.broadcasts.push(b); }
                (Record::Kepler(b), done)
            }
            Record::Glonass(mut m) => {
                if n < 4 { coordinates(&mut m, f, n)?; } else { f.all()?; }
                match n { 1 => m.health = f.real(4)?, 2 => m.channel = f.real(4)? as i32, _ => {} }
                let done = n == 4 || n == 3 && self.file.version < 3.045;
                if done { self.file.glonass.push(m); }
                (Record::Glonass(m), done)
            }
            Record::Sbas(mut m) => {
                coordinates(&mut m, f, n)?;
                let last = f.real(4)?;
                if n == 1 { m.health = last; }
                if n == 3 { self.file.sbas.push(m); }
                (Record::Sbas(m), n == 3)
            }
        };
        Some(if done { State::Between } else { State::Record(record, n) })
    }

    /// Takes one line of a message with Keplerian elements; true if it was the last one.
    fn kepler(&self, b: &mut Broadcast, f: Fields, n: u8) -> Option<bool> {
        use Message::*;
        let (system, message) = (b.system, b.message);
        // Lnav, and the messages that share its lines
        let classic = matches!(message, Unnamed | Lnav | Inav | Fnav | D1 | D2);
        let civil_beidou = system == System::Beidou && !classic;
        let date = |week, seconds| GnssDate::new(week, seconds, calendar(system), self.rollover);
        let sent = |b: &mut Broadcast| -> Option<()> { b.sent = date(b.toe.week as i32, f.real(1)?)?; Some(()) };
        match n {
            1 => {
                [_, b.harmonics[1][1], b.motion[0], b.elements[5]] = f.all()?;
                if classic { b.issue = f.integer(1)?; } else { b.rates[0] = f.real(1)?; }
            }
            2 => {
                let root;
                [b.harmonics[0][0], b.elements[1], b.harmonics[0][1], root] = f.all()?;
                if b.elements[1] >= 1.0 { return None; }
                b.elements[1] = limited(b.elements[1], 0.0, 1.0);
                b.elements[0] = limited(root * root, 6378137.0, f64::INFINITY);
            }
            3 => {
                let seconds;
                [seconds, b.harmonics[2][0], b.elements[4], b.harmonics[2][1]] = f.all()?;
                b.toe = date(b.toe.week as i32, limited(seconds, 0.0, 604800.0))?;
            }
            4 => {
                [b.elements[2], b.harmonics[1][0], b.elements[3], b.rates[2]] = f.all()?;
                b.elements[2] = limited(b.elements[2], 0.0, PI);
            }
            5 => {
                b.rates[1] = f.real(1)?;
                if classic {
                    b.toe = date(f.integer(3)?, b.toe.seconds)?;
                    if system != System::Beidou { f.real(2)?; }
                    if message == Lnav { f.real(4)?; }
                } else {
                    b.motion[1] = f.real(2)?;
                    if message != L1nv { f.real(3)?; }
                    let last = f.real(4)?;
                    if civil_beidou { b.toe = date(b.toe.week as i32, limited(last, 0.0, 604800.0))?; }
                }
            }
            6 => {
                let [first, second, third, fourth] = f.all()?;
                if civil_beidou { return Some(false); }
                b.health = if system == System::Galileo { second } else { rint(second) as i32 as f64 };
                if classic { b.accuracy = first; }
                if message == Lnav && system == System::Navic { b.accuracy = *NAVIC_ACCURACY.get(usize::try_from(rint(first) as i32).ok()?.min(15))?; }
                if matches!(system, System::Galileo | System::Beidou) { b.delays = [third, fourth]; } else { b.tgd = third; }
            }
            7 if classic => {
                sent(b)?;
                if system != System::Galileo && system != System::Navic { f.real(2)?; }
                return Some(true);
            }
            7 if civil_beidou && message != Cnv3 => {
                f.real(if message == Cnv1 { 1 } else { 2 })?;
                b.delays = [f.real(3)?, f.real(4)?];
            }
            7 => { let [_, health, ..] = f.all()?; if civil_beidou { b.health = rint(health) as i32 as f64; } }
            8 if message == L1nv || message == Cnv3 => { sent(b)?; return Some(true); }
            8 if civil_beidou => b.health = rint(f.all()?[1]) as i32 as f64,
            8 if message == Cnv2 => { f.real(1)?; f.real(2)?; }
            _ => {
                sent(b)?;
                if civil_beidou { b.issue = f.integer(4)?; } else { f.real(3)?; }
                return Some(true);
            }
        }
        Some(false)
    }
}

/// The third number of the first line, which old GLONASS files use for something Orekit does not read.
fn real_unless(skip: bool, line: &str, start: usize) -> Option<f64> { if skip { Some(0.0) } else { real(line, start, 19) } }

fn coordinates(m: &mut StateMessage, f: Fields, n: u8) -> Option<()> {
    let k = n as usize - 1;
    for i in 0..3 { m.state[i][k] = f.real(i + 1)? * 1000.0; }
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

    fn read(text: &str) -> Result<Rinex, String> { 
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        Rinex::parse(text, &utc, Some(8000))
    }

    #[test]
    fn whole_messages_only() {
        let file = read(FILE).unwrap();
        let [b] = file.broadcasts[..] else { panic!() };
        assert_eq!((b.system, b.message, b.prn, b.issue, b.toe.week, b.toe.seconds), (System::Gps, Message::Lnav, 1, 9, 2147, 518384.0));
        assert_eq!((b.elements[1], b.clock[0], b.tgd), (1.047585485503e-2, 7.477793842554e-4, 4.656612873077e-9));
        for (end, _) in FILE.match_indices('\n').chain([(0, "")]) {
            let whole = end + 1 == FILE.len() || FILE[..end].ends_with("END OF HEADER");
            assert_eq!(read(&FILE[..end]).is_ok(), whole, "{}", &FILE[..end]);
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
