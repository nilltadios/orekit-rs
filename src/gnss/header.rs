//! What RINEX observation, clock and antenna files have in common: satellites, observation types, fields in columns.
use super::custom::Measured;
use super::rinex::{integer, number, real, text};
use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::borrow::Cow;

/// A satellite: the letter of its system, as in RINEX, and its number, -1 if the file gives none. SBAS numbers start at 100 and
/// QZSS ones at 192, which RINEX leaves out.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SatId { pub system: u8, pub prn: i16 }

impl SatId {
    /// From a letter and two digits.
    pub fn parse(code: &str) -> Result<Self, Error> {
        Self::numbered(system_of(code)?, &code[1..])
    }

    /// In three columns of a line; a blank stands for the letter of `system` if there is one. Without a number the line is not as it should be.
    pub(super) fn in_row(row: &Row, start: usize, system: Option<u8>, how: &mut Reading) -> Option<Self> {
        let code = row.plain.get(start..start + 3)?;
        let system = match (system, letter(code)) {
            (Some(system), _) if code.starts_with(' ') => system,
            (_, Some(system)) => system,
            _ => return how.fail(unknown_system(&row.original(start, 1))),
        };
        Self::numbered(system, &code[1..]).ok()
    }

    /// From a field of a line, which is not as it should be if it is empty or has no number.
    pub(super) fn named(code: &str, how: &mut Reading) -> Option<Self> {
        if code.is_empty() { return None; }
        let system = how.part(system_of(code))?;
        Self::numbered(system, &code[1..]).ok()
    }

    fn numbered(system: u8, digits: &str) -> Result<Self, Error> {
        let digits = digits.trim_matches(blank);
        if digits.is_empty() { return Ok(Self { system, prn: -1 }); }
        let shift = match system { b'S' => 100, b'J' => 192, _ => 0 };
        let prn = digits.parse::<i32>().map_err(|_| Error::unchecked("a satellite without a number"))?;
        prn.checked_add(shift).and_then(|n| n.try_into().ok()).map(|prn| Self { system, prn }).ok_or_else(|| Error::refused("a satellite with a number beyond those of 16 bits"))
    }
}

impl std::fmt::Display for SatId {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let shift = match self.system { b'S' => 100, b'J' => 192, _ => 0 };
        if self.prn < 0 { write!(f, "{}  ", self.system as char) } else { write!(f, "{}{:02}", self.system as char, self.prn - shift) }
    }
}

/// The system a text starts with.
pub(super) fn letter(s: &str) -> Option<u8> { s.bytes().next().filter(u8::is_ascii_uppercase) }

/// The same, or Orekit's error.
pub(super) fn system_of(s: &str) -> Result<u8, Error> { letter(s).ok_or_else(|| unknown_system(s)) }

/// The name of a system in the texts of errors.
pub(crate) fn system_name(system: u8) -> Part {
    Part::Text(match system {
        b'C' => "BEIDOU", b'E' => "GALILEO", b'G' => "GPS", b'I' => "NAVIC", b'J' => "QZSS", b'M' => "MIXED", b'R' => "GLONASS", b'S' => "SBAS",
        _ => return format!("USER_DEFINED_{}", system as char).into(),
    }.into())
}

#[cold]
pub(super) fn unknown_system(s: &str) -> Error { Error::new(Orekit::UnknownSatelliteSystem, [s.chars().next().map_or("\" \"".into(), |c| c.into())]) }

pub(super) fn blank(c: char) -> bool { c <= ' ' }

/// An observation type as written in a file, such as `C1C` or `L2`, padded with blanks; not necessarily one that exists.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ObsType(pub [u8; 3]);

/// The signals behind the last two characters of a type: system and number of the band, see [`Signal`].
const SIGNALS: &str = "1A:E01,B1A 1B:E01,J01 1C:G01,R01,E01,S01,J01 1D:B1A,I01 1E:J01 1I:B01 1L:G01,J01,B1A 1M:G01 1N:G01,B1A 1P:G01,R01,B1A,I01 \
    1Q:B01 1R:G01 1S:G01,J01,B1A 1W:G01 1X:G01,E01,J01,B1A,I01 1Y:G01 1Z:E01,J01,B1A 2C:G02,R02 2D:G02 2I:B01 2L:G02,J02 2M:G02 2N:G02 2P:G02,R02 \
    2Q:B01 2R:G02 2S:G02,J02 2W:G02 2X:G02,J02,B01 2Y:G02 3I:R03 3Q:R03 3X:R03 4A:R04 4B:R04 4X:R04 5A:I05 5B:I05 5C:I05 5D:J05,B2A \
    5I:G05,E05,S05,J05 5P:J05,B2A 5Q:G05,E05,S05,J05 5X:G05,E05,S05,J05,I05,B2A 5Z:J05 6A:E06,R06,B03 6B:E06,R06 6C:E06 6D:B3A 6E:J06 6I:B03 \
    6L:J06 6P:B3A 6Q:B03 6S:J06 6X:E06,J06,B03,R06 6Z:E06,J06,B3A 7D:B2B 7I:E07,B02 7P:B2B 7Q:E07,B02 7X:E07,B02 7Z:B2B 8D:B08 8I:E08 \
    8P:B08 8Q:E08 8X:E08,B08 9A:I09 9B:I09 9C:I09 9X:I09 \
    0: 1:G01,R01,E01,S01 2:G02,R02,B02 5:G05,E05,S05 6:E06,C07 7:E07,B02 8:E08 A:G01,R01 B:G01 C:G02 D:R02";

/// Types whose signals do not follow from their last two characters in Orekit (finding F58).
const ODD: &str = "C6:E06,B03 L1N:G01 L1M:G02 D1M:G02 S1M:G02 D1P:G02,R02,B1A,I01 S1P:G02,R02,B1A,I01 D1R:G02 S1R:G02";

impl ObsType {
    /// `None` if the text has more than three characters.
    pub fn parse(name: &str) -> Option<Self> {
        let mut t = [b' '; 3];
        t.get_mut(..name.len())?.copy_from_slice(name.as_bytes());
        Some(Self(t))
    }

    pub fn name(&self) -> &str { std::str::from_utf8(&self.0).unwrap_or("").trim_end() }

    /// The entry of a type that exists.
    fn signals(&self) -> Option<&'static str> {
        let name = self.name();
        let entry = |table: &'static str, key: &str| table.split_ascii_whitespace().find_map(|e| e.split_once(':').filter(|e| e.0 == key)).map(|e| e.1);
        match name {
            "P1" | "P2" => return Some(if name == "P1" { "G01,R01" } else { "G02,R02" }),
            // these exist for ranges only, or for all but ranges
            "L1Q" | "D1Q" | "S1Q" | "C1N" | "C2N" => return None,
            _ => {}
        }
        if !matches!(self.0[0], b'C' | b'L' | b'D' | b'S') || name.len() < 2 { return None; }
        entry(ODD, name).or_else(|| entry(SIGNALS, &name[1..]))
    }

    /// The signal it is measured on, for a satellite of some system, such as `G01`.
    pub fn signal(&self, system: u8) -> Option<&'static str> {
        // signals of BeiDou start with B or, for the types of old files, with C; a system of a program that has the letter B has none
        if system == b'B' { return None; }
        self.signals()?.split(',').find(|s| s.starts_with(system as char) || system == b'C' && s.starts_with('B'))
    }

    /// Tracking code, 0 if there is none.
    pub(super) fn code(&self) -> u8 {
        match self.0 {
            [b'C', b'1'..=b'8', b' '] | [_, b'A' | b'D', b' '] | [_, b'1', b'E'] => b'C',
            [_, b'B' | b'C', b' '] => b'L',
            [_, b'0', b' '] | [_, _, b'N'] => 0,
            [_, _, b' '] => b'P',
            [_, _, b'R'] => b'M',
            [_, _, code] => code,
        }
    }

    /// What it measures, by its first letter.
    #[inline]
    pub(super) fn measured(&self) -> Option<Measured> {
        Some(match self.0[0] { b'C' | b'P' => Measured::Range, b'L' => Measured::Phase, b'D' => Measured::Doppler, b'S' => Measured::Strength, _ => return None })
    }

    /// Whether Orekit knows the type.
    pub fn exists(&self) -> bool { self.signals().is_some() }
}

/// Fields in columns, which are counted in UTF-16 units, as in Java.
#[derive(Clone)]
pub(super) struct Row<'a> {
    raw: &'a str,
    /// The line with `?` for anything that is not ASCII.
    pub plain: Cow<'a, str>,
}

impl<'a> Row<'a> {
    pub fn new(raw: &'a str) -> Self { Self { raw, plain: plain(raw) } }

    pub fn is_ascii(&self) -> bool { matches!(self.plain, Cow::Borrowed(_)) }

    pub fn text(&self, start: usize, width: usize) -> &str { text(&self.plain, start, width) }

    /// The same with the original characters.
    pub fn words(&self, start: usize, width: usize) -> String {
        if self.is_ascii() { return self.text(start, width).to_string(); }
        let units: Vec<u16> = self.raw.encode_utf16().skip(start).take(width).collect();
        String::from_utf16_lossy(&units).trim_matches(blank).to_string()
    }

    /// The same with the blanks around it.
    pub fn original(&self, start: usize, width: usize) -> String { String::from_utf16_lossy(&self.raw.encode_utf16().skip(start).take(width).collect::<Vec<u16>>()) }

    /// NaN if blank.
    pub fn real(&self, start: usize, width: usize) -> Option<f64> { real(&self.plain, start, width) }
    pub fn vector(&self) -> Option<[f64; 3]> { Some([self.real(0, 14)?, self.real(14, 14)?, self.real(28, 14)?]) }
    /// 0 if blank.
    pub fn integer(&self, start: usize, width: usize) -> Option<i32> { integer(&self.plain, start, width) }

    /// What follows the contents of a header line.
    pub fn label(&self, column: usize) -> Option<&str> { self.plain.get(column..).map(|l| l.trim_matches(blank)) }

    /// Year, month, day, hour and minute in columns of six characters, and seconds.
    pub fn date(&self, scale: FileScale, how: &mut Reading) -> Option<Epoch> {
        let i = |k: usize| self.integer(6 * k, 6);
        how.part(scale.calendar([i(0)?, i(1)?, i(2)?, i(3)?, i(4)?], self.real(30, 13)?))
    }
}

pub(crate) fn plain(raw: &str) -> Cow<'_, str> {
    if raw.is_ascii() { return raw.into(); }
    raw.chars().flat_map(|c| std::iter::repeat_n(if c.is_ascii() { c } else { '?' }, c.len_utf16())).collect::<String>().into()
}

/// Time scale of a file.
#[derive(Clone, Copy)]
pub(crate) enum FileScale<'a> { /** This much ahead of TAI. */ Offset(TimeOffset), Gps, Beidou, Tai, Utc(&'a Utc), /** Three hours ahead of UTC. */ Glonass(&'a Utc) }

impl<'a> FileScale<'a> {
    /// By the name used in RINEX observation files.
    pub fn named(name: &str, utc: &'a Utc) -> Option<Self> {
        Some(match name { "GPS" | "GAL" | "QZS" | "IRN" => Self::Gps, "BDT" => Self::Beidou, "GLO" => Self::Glonass(utc), _ => return None })
    }

    /// By the name used in clock files and for the date of a program run.
    pub fn any(name: &str, utc: &'a Utc) -> Result<Self, Error> {
        Ok(match name { "TAI" => Self::Tai, "UTC" | "GMT" => Self::Utc(utc), "LCL" => Self::Gps, _ => return Self::named(name, utc).ok_or_else(|| Error::new(Orekit::UnknownTimeSystem, [name.into()])) })
    }

    /// The name of the scale that goes with a satellite system.
    pub fn of(system: u8) -> Option<&'static str> {
        Some(match system { b'G' => "GPS", b'E' => "GAL", b'J' => "QZS", b'I' => "IRN", b'C' => "BDT", b'R' => "GLO", _ => return None })
    }

    /// A calendar date, which has to exist; no date at all without seconds, as in Orekit.
    pub fn calendar(self, [year, month, day, hour, minute]: [i32; 5], second: f64) -> Result<Epoch, Error> {
        let date = DateTime::new(year, month, day, hour, minute, if second.is_nan() { 0.0 } else { second })?;
        if !second.is_nan() { return Ok(self.epoch(&date)); }
        // Orekit cannot convert a time from GLONASS that is no number
        if let Self::Glonass(_) = self { Err(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [second.into(), 0.into(), 86400.into()])) } else { Ok(Epoch(TimeOffset::NAN)) }
    }

    pub fn epoch(self, date: &DateTime) -> Epoch {
        match self {
            Self::Offset(offset) => Scale::Tai.to_epoch(date).shifted_exact(-offset),
            Self::Gps => Scale::Gps.to_epoch(date),
            Self::Beidou => Scale::Beidou.to_epoch(date),
            Self::Tai => Scale::Tai.to_epoch(date),
            Self::Utc(utc) => Scale::Utc(utc).to_epoch(date),
            Self::Glonass(utc) => {
                // as in Orekit, second 60 is already the next minute, so dates within a leap second come out one second late
                let in_day = TimeOffset::new(60 * (60 * date.hour as i64 + date.minute as i64 - 180), 0) + date.second;
                let (day, seconds) = (in_day.seconds.div_euclid(86400) as i32, in_day.seconds.rem_euclid(86400));
                Scale::Utc(utc).to_epoch(&DateTime { date: Date::from_j2000_day(date.date.j2000_day() + day), hour: (seconds / 3600) as i32,
                    minute: (seconds % 3600 / 60) as i32, second: TimeOffset::new(seconds % 60, in_day.attos) })
            }
        }
    }
}

/// Who wrote a file, and when.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Program {
    pub name: String,
    pub run_by: String,
    /// As written, if it was recognized.
    pub calendar: Option<DateTime>,
    pub zone: String,
    pub date: Option<Epoch>,
}

impl Program {
    /// An error if the date has a known form, but does not exist.
    pub(super) fn new(name: String, run_by: String, date: &str, utc: &Utc) -> Result<Self, Error> {
        let mut program = Self { name, run_by, ..Self::default() };
        let start = date.trim_end_matches(|c: char| c.is_ascii_uppercase());
        let (rest, zone) = (start.trim_end_matches(' '), &date[start.len()..]);
        let Some((day, time)) = rest.rsplit_once(' ') else { return Ok(program) };
        let day = day.trim_end_matches(' ');
        if time.is_empty() || !time.bytes().all(|b| b.is_ascii_digit() || b == b':') || !like_a_day(day) { return Ok(program) };
        program.zone = zone.to_string();
        let [hour, minute, second] = written_time(time).unwrap_or([0; 3]);
        let date = written_day(day)?.map(|[year, month, day]| Date::new(year, month, day)).transpose()?;
        let second = TimeOffset::new(second as i64, 0);
        DateTime::check_time(hour, minute, second)?;
        let Some(date) = date else { return Ok(program) };
        let calendar = DateTime { date, hour, minute, second };
        program.calendar = Some(calendar);
        program.date = Some(FileScale::any(if zone.is_empty() { "UTC" } else { zone }, utc)?.epoch(&calendar));
        Ok(program)
    }
}

fn digits(s: &str) -> bool { !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) }
fn alphanumeric(s: &str) -> bool { !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric()) }

/// Digits, letters or digits, and digits, with at most one of `/`, `-` and blank between them.
fn like_a_day(s: &str) -> bool {
    let ends = |s: &str| s.as_bytes().first().is_some_and(u8::is_ascii_digit) && s.as_bytes().last().is_some_and(u8::is_ascii_digit);
    let parts: Vec<&str> = s.split(['/', '-', ' ']).collect();
    parts.iter().all(|p| alphanumeric(p)) && ends(s) && match parts[..] {
        [a] => a.len() > 2,
        [a, b] => digits(a) && b.len() > 1 || a.len() > 1 && digits(b),
        [a, _, c] => digits(a) && digits(c),
        _ => false,
    }
}

fn four_digits(year: i32) -> i32 { if year >= 80 { 1900 + year } else { 2000 + year } }

/// Year, month and day, if the form is known.
fn written_day(s: &str) -> Result<Option<[i32; 3]>, Error> {
    // they have four digits at most
    let n = |s: &str| s.parse::<i32>().unwrap_or(0);
    let named = |s: &str| s.len() == 3 && s.bytes().all(|b| b.is_ascii_alphabetic());
    let month = |s: &str| {
        const NAMES: [&str; 12] = ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"];
        NAMES.iter().position(|m| m.eq_ignore_ascii_case(s)).map(|i| i as i32 + 1).ok_or_else(|| Error::new(Orekit::UnknownMonth, [s.to_string().into()]))
    };
    let dashes: Vec<&str> = s.split('-').collect();
    if let [d, m, y] = dashes[..] && d.len() < 3 && digits(d) && named(m) && (2..5).contains(&y.len()) && digits(y) {
        let year = n(y);
        return Ok(Some([if year < 100 { four_digits(year) } else { year }, month(m)?, n(d)]));
    }
    let parts: Vec<&str> = s.split(['-', ' ']).collect();
    if let [y, m, d] = parts[..] && y.len() == 4 && digits(y) && named(m) && d.len() < 3 && digits(d) { return Ok(Some([n(y), month(m)?, n(d)])); }
    if let [y, m, d] = dashes[..] && [y.len(), m.len(), d.len()] == [4, 2, 2] && [y, m, d].iter().all(|p| digits(p)) { return Ok(Some([n(y), n(m), n(d)])); }
    // only one of the dashes, or none
    let joined = s.replacen('-', "", 1);
    if joined.len() == 8 && digits(&joined) && (s.len() == 8 || matches!(s.find('-'), Some(4 | 6))) {
        return Ok(Some([n(&joined[..4]), n(&joined[4..6]), n(&joined[6..])]));
    }
    let slashes: Vec<&str> = s.split('/').collect();
    if let [d, m, y] = slashes[..] && [d, m, y].iter().all(|p| p.len() == 2 && digits(p)) { return Ok(Some([four_digits(n(y)), n(m), n(d)])); }
    Ok(None)
}

/// Hour, minute and second in pairs of digits, with or without colons.
fn written_time(s: &str) -> Option<[i32; 3]> {
    let two = |s: &str| (s.len() == 2 && digits(s)).then(|| s.parse().ok()).flatten();
    let hour = two(s.get(..2)?)?;
    let rest = &s[2..];
    let rest = rest.strip_prefix(':').unwrap_or(rest);
    let minute = two(rest.get(..2)?)?;
    let rest = &rest[2..];
    if rest.is_empty() { return Some([hour, minute, 0]); }
    Some([hour, minute, two(rest.strip_prefix(':').unwrap_or(rest))?])
}

/// A number written with digits, at most one point and an exponent of two digits, as nearly all are; quick, and rounded correctly because
/// both parts are exact.
/// Falls back to [`real`] for everything else.
#[inline(always)]
pub(super) fn quick_real(field: &[u8]) -> Option<f64> {
    const TENS: [f64; 23] = [1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22];
    let start = field.iter().position(|&b| b != b' ')?;
    let (negative, body) = match field[start] { b'-' => (true, &field[start + 1..]), _ => (false, &field[start..]) };
    let (mut value, mut digits, mut point, mut exponent) = (0u64, 0, None, 0);
    for (i, &b) in body.iter().enumerate() {
        match b {
            b'0'..=b'9' => { value = 10 * value + (b - b'0') as u64; digits += 1; }
            b'.' if point.is_none() => point = Some(digits),
            b'e' | b'E' | b'D' => {
                let &[sign @ (b'+' | b'-'), tens @ b'0'..=b'9', ones @ b'0'..=b'9'] = &body[i + 1..] else { return None };
                exponent = (tens - b'0') as i32 * 10 + (ones - b'0') as i32;
                if sign == b'-' { exponent = -exponent; }
                break;
            }
            _ => return None,
        }
        if digits > 15 { return None; }
    }
    if digits == 0 { return None; }
    let power = exponent - digits + point.unwrap_or(digits);
    let ten = *TENS.get(power.unsigned_abs() as usize)?;
    let value = if power < 0 { value as f64 / ten } else { value as f64 * ten };
    Some(if negative { -value } else { value })
}

/// A number in a field, NaN if blank. The loops over fields are quicker with it inside.
#[inline(always)]
pub(super) fn field_real(field: &[u8]) -> Option<f64> {
    if let Some(x) = quick_real(field) { return Some(x); }
    let s = std::str::from_utf8(field).ok()?.trim_matches(blank);
    if s.is_empty() { Some(f64::NAN) } else if s.contains('D') { number(&s.replace('D', "E")) } else { number(s) }
}

/// A number as `Double.parseDouble` reads it, except hexadecimal ones: a D may be at the end, but not before an exponent.
pub(crate) fn as_java(s: &str) -> Option<f64> {
    // the quick way takes an exponent only at the end, with a sign and two digits
    let with_d = |s: &[u8]| s.len() > 3 && s[s.len() - 4] == b'D';
    if let Some(x) = quick_real(s.as_bytes()).filter(|_| !with_d(s.as_bytes())) { return Some(x); }
    let s = s.trim_matches(|c| c <= ' ');
    number(s.strip_suffix('D').filter(|s| s.ends_with(|c: char| c.is_ascii_digit() || c == '.')).unwrap_or(s))
}

/// A list of named fields as text, for programs that cannot see the Rust structures: one record per line, its name and fields
/// separated by tabs. Dates are given as seconds and attoseconds since 2000-01-01T12:00:00 TAI.
#[derive(Default)]
pub struct Records(pub String);

impl Records {
    pub fn add(&mut self, name: &str, fields: &[&dyn Field]) {
        self.0.push_str(name);
        for f in fields { self.0.push('\t'); f.write(&mut self.0); }
        self.0.push('\n');
    }

    /// Nothing if the file does not have the value.
    pub fn maybe<T: Field>(&mut self, name: &str, field: &Option<T>) { if let Some(f) = field { self.add(name, &[f]); } }
}

pub trait Field { fn write(&self, out: &mut String); }

impl Field for str {
    fn write(&self, out: &mut String) {
        for c in self.chars() { match c { '\\' => out.push_str("\\\\"), '\t' => out.push_str("\\t"), '\n' => out.push_str("\\n"), c => out.push(c) } }
    }
}
impl Field for &str { fn write(&self, out: &mut String) { (**self).write(out); } }
impl Field for String { fn write(&self, out: &mut String) { self.as_str().write(out); } }
impl Field for char { fn write(&self, out: &mut String) { out.push(*self); } }
impl Field for ObsType { fn write(&self, out: &mut String) { self.name().write(out); } }
/// The number in full, so that -1 stands for none.
impl Field for SatId { fn write(&self, out: &mut String) { *out += &format!("{}{}", self.system as char, self.prn); } }
impl Field for f64 {
    fn write(&self, out: &mut String) {
        if self.is_infinite() { out.push_str(if *self > 0.0 { "Infinity" } else { "-Infinity" }) } else { *out += &format!("{self:e}"); }
    }
}
impl Field for i32 { fn write(&self, out: &mut String) { *out += &self.to_string(); } }
impl Field for usize { fn write(&self, out: &mut String) { *out += &self.to_string(); } }
impl Field for Epoch { fn write(&self, out: &mut String) { *out += &format!("{}\t{}", self.0.seconds, self.0.attos); } }
impl Field for [f64; 3] { fn write(&self, out: &mut String) { self.as_slice().write(out); } }
impl Field for &[f64] { fn write(&self, out: &mut String) { for (i, x) in self.iter().enumerate() { if i > 0 { out.push('\t'); } x.write(out); } } }
impl Field for DateTime {
    fn write(&self, out: &mut String) {
        let Date { year, month, day } = self.date;
        *out += &format!("{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}", self.hour, self.minute, self.second.seconds);
    }
}
impl Field for Program {
    fn write(&self, out: &mut String) {
        self.name.write(out);
        for part in [&self.run_by, &self.zone] { out.push('\t'); part.write(out); }
        if let (Some(calendar), Some(date)) = (self.calendar, self.date) { out.push('\t'); calendar.write(out); out.push('\t'); date.write(out); }
    }
}
