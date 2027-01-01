//! Hatanaka (CRINEX 1.0 and 3.0) compression of RINEX observation files.
//!
//! Follows Orekit's filter, with its handling of satellites that come back (finding F63). Orekit makes up or loses data in these files, which are refused or read
//! like that, see [`crate::reading`]: with an epoch without a clock offset after one that has it, an event record followed by an epoch with a clock offset and
//! fewer than 12 satellites in version 1, a satellite listed twice, a negative number of event lines, values beyond the last announced type, and those that end after
//! an epoch line. The lines of these problems are those of the compressed file. If its third line is blank, Orekit never returns (finding F64); this is an error.
use super::header::{as_java, letter, plain, unknown_system, Row};
use super::rinex::{integer, text};
use super::{line_end, Lines};
use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;
use std::borrow::Cow;

/// A number transmitted as differences of up to ninth order.
#[derive(Clone, Copy)]
struct Differences { state: [i64; 10], order: u8, known: u8 }

impl Differences {
    fn new(order: u8) -> Self { Self { state: [0; 10], order, known: 0 } }

    fn accept(&mut self, value: i64) {
        let n = self.known as usize;
        self.state[n] = value;
        for i in (0..n).rev() { self.state[i] = self.state[i].wrapping_add(self.state[i + 1]); }
        if self.known < self.order { self.known += 1; }
    }

    /// Appends the number right-aligned in `width` characters, with a decimal point.
    fn write(&self, out: &mut Vec<u8>, width: usize, decimals: usize) {
        let mut digits = [b'0'; 24];
        let (mut left, mut start) = (self.state[0].unsigned_abs(), digits.len());
        while left > 0 || start > digits.len() - decimals { start -= 1; digits[start] = b'0' + (left % 10) as u8; left /= 10; }
        let (digits, negative) = (&digits[start..], self.state[0] < 0);
        out.resize(out.len() + width.saturating_sub(digits.len() + 1 + negative as usize), b' ');
        if negative { out.push(b'-'); }
        // Java writes the lowest number with two signs
        if self.state[0] == i64::MIN { out.push(b'-'); }
        let (whole, fraction) = digits.split_at(digits.len() - decimals);
        out.extend_from_slice(whole);
        out.push(b'.');
        out.extend_from_slice(fraction);
    }
}

/// Text transmitted as changes: a blank keeps a character and `&` clears it.
fn change(state: &mut [u8], line: &[u8]) {
    for (s, &b) in state.iter_mut().zip(line) { match b { b' ' => {} b'&' => *s = b' ', _ => *s = b } }
}

/// What is known about one satellite: its observations up to the last one given, and their flags. The number of types may be wrong, so there is no room for them before they come.
/// There are none for an unknown system, for which reading ends at its first line.
struct Satellite { code: [u8; 3], types: Option<usize>, numbers: Vec<Option<Differences>>, flags: Vec<u8> }

/// What is wrong with the observations of a satellite.
enum Wrong { /** Nobody knows its system. */ System, /** A number without one before it. */ Start, /** Something that is no number. */ Number }

impl Satellite {
    /// Takes a line of differences. False if it has values beyond the last type, which are lost.
    fn accept(&mut self, line: &[u8]) -> Result<bool, Wrong> {
        let types = self.types.ok_or(Wrong::System)?;
        let mut k = 0;
        for i in 0..types {
            let Some(&first) = line.get(k) else { self.numbers.truncate(i); return Ok(true) };
            if i == self.numbers.len() { self.numbers.push(None); }
            let number = &mut self.numbers[i];
            if first == b' ' { *number = None; } else {
                if first.is_ascii_digit() && line.get(k + 1) == Some(&b'&') { *number = Some(Differences::new(first - b'0')); k += 2; }
                let end = line[k..].iter().position(|&b| b == b' ').map_or(line.len(), |n| k + n);
                number.as_mut().ok_or(Wrong::Start)?.accept(whole(&line[k..end]).ok_or(Wrong::Number)?);
                k = end;
            }
            k += 1;
        }
        let Some(changes) = line.get(k..) else { return Ok(true) };
        let most = changes.len().min(2 * types);
        if self.flags.len() < most { self.flags.resize(most.next_multiple_of(2), b' '); }
        change(&mut self.flags, changes);
        Ok(changes[most..].iter().all(|&b| b <= b' '))
    }

    fn write(&self, old: bool, out: &mut Vec<u8>) {
        if !old { out.extend_from_slice(&self.code); }
        for (i, number) in self.numbers.iter().enumerate() {
            if old && i > 0 && i % 5 == 0 { out.push(b'\n'); }
            match number {
                None => out.extend_from_slice(&[b' '; 16]),
                Some(d) => { d.write(out, 14, 3); out.extend_from_slice(self.flags.get(2 * i..2 * i + 2).unwrap_or(b"  ")); }
            }
        }
        // the lines of the types after the last one given
        if old { for _ in self.numbers.len().max(1).div_ceil(5)..self.types.unwrap_or(0).div_ceil(5) { out.push(b'\n'); } }
        out.push(b'\n');
    }
}

/// The UTF-16 units of characters that are not ASCII in lines of changes, where Orekit keeps them. In the text here each is a byte from 128 on, by its place in this list.
#[derive(Default)]
struct Others(Vec<u16>);

impl Others {
    /// A line with one byte for each unit; `None` if there are too many different ones.
    fn masked<'a>(&mut self, line: &'a str) -> Option<Cow<'a, [u8]>> {
        if line.is_ascii() { return Some(line.as_bytes().into()); }
        line.encode_utf16().map(|unit| {
            if unit < 128 { return Some(unit as u8); }
            let at = self.0.iter().position(|&u| u == unit).unwrap_or(self.0.len());
            if at == self.0.len() { self.0.push(unit); }
            u8::try_from(128 + at).ok()
        }).collect::<Option<Vec<u8>>>().map(Cow::from)
    }

    /// Puts the characters back into the text after `from`.
    fn unmask(&self, out: &mut Vec<u8>, from: usize) {
        if self.0.is_empty() || out[from..].is_ascii() { return; }
        let units = out.split_off(from).into_iter().map(|b| if b < 128 { b as u16 } else { self.0[b as usize - 128] });
        // Java writes a question mark for half of a character
        for c in char::decode_utf16(units) { out.extend_from_slice(c.unwrap_or('?').encode_utf8(&mut [0; 4]).as_bytes()); }
    }
}

/// A whole number in some columns of a line of changes.
fn number(line: &[u8], start: usize, width: usize) -> Option<i32> {
    integer(std::str::from_utf8(&line[start.min(line.len())..(start + width).min(line.len())]).ok()?, 0, width)
}

/// Gives the lines of the uncompressed file one after the other.
pub(super) struct Hatanaka<'a> {
    lines: Lines<'a>,
    old: bool,
    in_header: bool,
    /// Number of observation types by letter of the system.
    types: [usize; 26],
    most_satellites: i32,
    epoch: Vec<u8>,
    list: Vec<u8>,
    clock: Option<Differences>,
    satellites: Vec<Satellite>,
    /// Satellites of this epoch, as indices.
    current: Vec<usize>,
    /// How many of them were given.
    given: usize,
    /// Whether one of them is there twice.
    twice: bool,
    /// Whether the last epoch had no satellites, after which Orekit cannot go on.
    stuck: bool,
    /// Number of the last line read, and whether it is the first one of the header.
    line: u32,
    /// Uncompressed lines not yet given, and where the next one starts.
    out: Vec<u8>,
    at: usize,
    others: Others,
}

/// How Orekit refuses a file.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Fault {
    /// With an exception of its own at the end of the file, or for another reason: this leaves out the file.
    End,
    Own,
    /// With one of Java, which ends a search for files.
    Java,
}

impl Fault {
    pub fn of(error: &Error) -> Self {
        // an unknown system is an `IllegalArgumentException`
        if error.is(Orekit::UnexpectedEndOfFile) { Self::End } else if error.is_orekit() && !error.is(Orekit::UnknownSatelliteSystem) { Self::Own } else { Self::Java }
    }
}

/// Whether the first line of a file is that of a compressed one.
pub(super) fn is_compressed(file: &str) -> bool { Lines(file).next().is_some_and(|l| text(&plain(l), 60, 20) == "CRINEX VERS   / TYPE") }

impl<'a> Hatanaka<'a> {
    /// An error comes with how Orekit refuses the file.
    pub fn new(file: &'a str) -> Result<Self, (Error, Fault)> {
        let mut lines = Lines(file);
        let unsupported = |message: Orekit, fault| Err((Error::new(message, [Part::File]), fault));
        let (Some(first), Some(second)) = (lines.next(), lines.next()) else { return unsupported(Orekit::NotASupportedHatanakaCompressedFile, Fault::End) };
        let (first, second) = (plain(first), plain(second));
        let version = match text(&first, 0, 9) {
            "" => None,
            number => Some(as_java(number).ok_or_else(|| (Error::unchecked("a compressed file whose version is no number"), Fault::Java))?),
        }.map(|v| (100.0 * v).round_ties_even() as i32);
        if !matches!(version, Some(100 | 300)) { return unsupported(Orekit::UnsupportedFileFormat, Fault::Own); }
        if text(&first, 60, 20) != "CRINEX VERS   / TYPE" || text(&second, 60, 18) != "CRINEX PROG / DATE" { return unsupported(Orekit::NotASupportedHatanakaCompressedFile, Fault::Own); }
        Ok(Self { lines, old: version == Some(100), in_header: true, types: [0; 26], most_satellites: 500, epoch: Vec::new(), list: Vec::new(), clock: None,
            satellites: Vec::new(), current: Vec::new(), given: 0, twice: false, stuck: false, line: 2, out: Vec::new(), at: 0, others: Others::default() })
    }

    /// The next uncompressed line, without trailing blanks; `Ok(None)` at the end.
    pub fn next_line(&mut self, how: &mut Reading) -> Result<Option<&str>, Error> {
        while self.at >= self.out.len() {
            self.out.clear();
            self.at = 0;
            if !self.uncompress(how)? { return Ok(None); }
        }
        let rest = &self.out[self.at..];
        let end = line_end(rest);
        self.at += end + 1;
        std::str::from_utf8(trimmed(&rest[..end])).map(Some).map_err(|e| Error::refused(e.to_string()))
    }

    /// Uncompresses what Orekit has uncompressed already where the last line that was given is read: all of the header, and all observations of an epoch if the line is one of them. An error there comes before one in that line.
    pub fn finish_section(&mut self, how: &mut Reading) -> Result<(), Error> {
        while self.in_header && !self.lines.0.is_empty() || self.given > 0 && self.given < self.current.len() { self.uncompress(how)?; }
        if self.in_header { self.uncompress(how)?; }
        Ok(())
    }

    fn uncompress(&mut self, how: &mut Reading) -> Result<bool, Error> {
        let left = self.lines.0;
        self.section(how).ok_or_else(|| how.left().unwrap_or_else(|| Error::damaged(format!("cannot uncompress after: {}", Lines(left).next().unwrap_or("")))))
    }

    /// Takes a line of changes.
    fn masked(&mut self, line: &'a str, how: &mut Reading) -> Option<Cow<'a, [u8]>> {
        let masked = self.others.masked(line);
        if masked.is_none() { return how.fail(Error::refused("more than 128 different characters that are not ASCII in the compressed file")); }
        masked
    }

    fn next(&mut self, how: &mut Reading) -> Option<&'a str> {
        self.line += 1;
        self.lines.next().or_else(|| how.fail(Error::new(Orekit::UnexpectedEndOfFile, [Part::File])))
    }

    /// A line that Orekit names.
    #[cold]
    fn wrong<T>(&self, how: &mut Reading, line: u32, text: &str) -> Option<T> { how.fail(Error::new(Orekit::UnableToParseLineInFile, [line.into(), Part::File, text.into()])) }

    /// Uncompresses a header line, an epoch line or the lines of a satellite, each followed by a line feed; false at the end.
    fn section(&mut self, how: &mut Reading) -> Option<bool> {
        if self.stuck { return None; }
        if self.given < self.current.len() { self.satellite(how)?; return Some(true); }
        if self.lines.0.is_empty() {
            if self.in_header && self.line > 2 { self.next(how)?; }
            return Some(false);
        }
        let line = self.next(how)?;
        if self.in_header { self.header(line, how)?; } else { self.epoch(line, how)?; }
        Some(true)
    }

    fn header(&mut self, raw: &str, how: &mut Reading) -> Option<()> {
        if self.line == 3 && trimmed(raw.as_bytes()).is_empty() { return how.fail(Error::refused("a compressed file whose third line is blank, which Orekit never ends to read")); }
        self.out.extend_from_slice(raw.as_bytes());
        self.out.push(b'\n');
        let line = plain(raw);
        let label = |l: &str| text(&line, 60, l.len()) == l;
        if self.old && label("# / TYPES OF OBSERV") {
            // version 1 has a line for five types also where none is given; no file has as many types as this
            let n = integer(&line, 0, 6)?.clamp(0, 5000) as usize;
            for t in &mut self.types { *t = n.max(*t); }
        } else if !self.old && label("SYS / # / OBS TYPES") {
            if !line.starts_with(' ') {
                let Some(system) = letter(&line) else { return how.fail(unknown_system(&Row::new(raw).words(0, 1))) };
                let t = &mut self.types[(system - b'A') as usize];
                *t = (integer(&line, 1, 5)?.max(0) as usize).max(*t);
            }
        } else if label("# OF SATELLITES") { self.most_satellites = integer(&line, 0, 6)?; } else if label("END OF HEADER") { self.in_header = false; }
        Some(())
    }

    /// The line of an epoch, that of its clock offset, and any event records before it.
    fn epoch(&mut self, first: &'a str, how: &mut Reading) -> Option<()> {
        let (width, reset, clock_width, decimals) = if self.old { (32, b'&', 12, 9) } else { (41, b'>', 15, 12) };
        // the first clock line loses its leading blanks
        let mut line = self.masked(first, how)?;
        let mut clock = self.next(how)?.trim_matches(|c| c <= ' ');
        let mut start = line.first().copied();
        let flag_column = if self.old { 28 } else { 31 };
        let (mut after_event, mut from) = (false, 0);
        let n = loop {
            if self.epoch.is_empty() || start? == reset {
                self.epoch = vec![b' '; width];
                // the number of satellites has three digits
                self.list = vec![b' '; 3 * usize::try_from(self.most_satellites).ok()?.min(999)];
                self.satellites.clear();
            }
            change(&mut self.epoch, &line[..line.len().min(width)]);
            let n = number(&self.epoch, flag_column + 1, 3)?;
            if number(&self.epoch, flag_column, 1)? < 2 { break usize::try_from(n).ok()?; }
            if n < 0 { how.note(self.line - 1, "a negative number of event lines in the compressed file").ok()?; }
            after_event = true;
            self.out.extend_from_slice(trimmed(&self.epoch));
            self.out.push(b'\n');
            self.others.unmask(&mut self.out, from);
            for _ in 0..n {
                self.out.extend_from_slice(trimmed(clock.as_bytes()));
                self.out.push(b'\n');
                clock = self.next(how)?;
            }
            from = self.out.len();
            line = self.masked(clock, how)?;
            start = line.first().copied();
            clock = self.next(how)?;
        };
        if let Some(changes) = line.get(width..) { change(&mut self.list, changes); }
        let list = self.list.get(..3 * n)?;
        if clock.is_empty() {
            if self.clock.is_some() { how.note(self.line, "a missing clock offset in the compressed file").ok()?; }
        } else if let Some((i, _)) = clock.char_indices().nth(1).filter(|&(i, c)| c == '&' && i < 4 && i + 1 < clock.len()) {
            let order = clock[..i].trim_matches(|c| c <= ' ');
            let mut d = Differences::new(if order.is_empty() { 0 } else { order.parse().ok()? });
            d.accept(clock[i + 1..].parse().ok()?);
            self.clock = Some(d);
        } else {
            let Some(d) = &mut self.clock else { return self.wrong(how, self.line, clock) };
            d.accept(clock.parse().ok()?);
        }
        self.stuck = n == 0 && !self.lines.0.is_empty();
        self.given = 0;
        self.current.clear();
        self.twice = false;
        let ends = self.lines.0.is_empty();
        if ends && n > 0 { how.note(self.line, "the compressed file ends within an epoch").ok()?; }
        for code in list.chunks_exact(3).take(if ends { 0 } else { n }) {
            // most often they are in the same order as before
            let guess = self.current.last().map_or(0, |i| i + 1);
            let known = |i: &usize| self.satellites.get(*i).is_some_and(|s| s.code == code);
            let index = Some(guess).filter(known).or_else(|| (0..self.satellites.len()).find(known));
            self.current.push(match index {
                Some(i) => {
                    if self.current.contains(&i) { self.twice = true; how.note(self.line - 1, "a satellite listed twice in the compressed file").ok()?; }
                    i
                }
                None => {
                    let types = Some(code[0]).filter(u8::is_ascii_uppercase).map(|letter| self.types[(letter - b'A') as usize]);
                    self.satellites.push(Satellite { code: code.try_into().ok()?, types, numbers: Vec::new(), flags: Vec::new() });
                    self.satellites.len() - 1
                }
            });
        }
        self.out.extend_from_slice(&self.epoch);
        let list = if self.old { &self.list[..3 * n] } else { &[] };
        self.out.extend_from_slice(&list[..list.len().min(36)]);
        if let Some(d) = self.clock {
            if self.old && after_event && n < 12 { how.note(self.line, "a clock offset after an event record in the compressed file").ok()?; }
            // Orekit counts from the start of the event record
            if self.old {
                self.others.unmask(&mut self.out, from);
                let length = if self.out.is_ascii() { self.out.len() } else { String::from_utf8_lossy(&self.out).encode_utf16().count() };
                self.out.resize(self.out.len() + 68_usize.saturating_sub(length), b' ');
                from = self.out.len();
            }
            d.write(&mut self.out, clock_width, decimals);
        }
        self.out.push(b'\n');
        for more in list.get(36..).unwrap_or_default().chunks(36) {
            self.out.resize(self.out.len() + 32, b' ');
            self.out.extend_from_slice(more);
            self.out.push(b'\n');
        }
        self.others.unmask(&mut self.out, from);
        Some(())
    }

    /// The observations of the next satellite, or of all if one is there twice, as those have their last state in both places.
    fn satellite(&mut self, how: &mut Reading) -> Option<()> {
        let n = if self.twice { self.current.len() } else { 1 };
        for i in self.given..self.given + n {
            let raw = self.next(how)?;
            let line = self.masked(raw, how)?;
            match self.satellites[self.current[i]].accept(&line) {
                Ok(true) => {}
                Ok(false) => how.note(self.line, "values beyond the last type in the compressed file").ok()?,
                Err(wrong) => {
                    // Orekit reads the lines of all satellites first
                    let at = self.line;
                    for _ in i + 1..self.current.len() { self.next(how)?; }
                    let mut code = self.satellites[self.current[i]].code[..1].to_vec();
                    self.others.unmask(&mut code, 0);
                    return match wrong {
                        Wrong::System => how.fail(unknown_system(&String::from_utf8_lossy(&code))),
                        Wrong::Start => how.fail_unchecked("an observation without one before it in the compressed file"),
                        Wrong::Number => self.wrong(how, at, raw),
                    };
                }
            }
        }
        let from = self.out.len();
        for (k, &i) in self.current[self.given..self.given + n].iter().enumerate() {
            // without types, Orekit writes one empty line for all satellites in version 1
            let nothing = self.old && self.satellites[i].types == Some(0);
            if !nothing || self.given + k == 0 { self.satellites[i].write(self.old, &mut self.out); }
        }
        self.given += n;
        self.others.unmask(&mut self.out, from);
        Some(())
    }
}

/// Without the blanks at the end.
fn trimmed(line: &[u8]) -> &[u8] { &line[..line.iter().rposition(|&b| b != b' ').map_or(0, |i| i + 1)] }

/// A whole number, as `Long.parseLong` reads it.
fn whole(s: &[u8]) -> Option<i64> {
    let (negative, digits) = match s.first()? { b'-' => (true, &s[1..]), b'+' => (false, &s[1..]), _ => (false, s) };
    if digits.is_empty() || digits.len() > 18 { return std::str::from_utf8(s).ok()?.parse().ok(); }
    let mut value = 0;
    for &b in digits { if !b.is_ascii_digit() { return None; } value = 10 * value + (b - b'0') as i64; }
    Some(if negative { -value } else { value })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How a file with this line for the first clock offset is refused, as in Orekit: by Java if its order is no digit.
    #[test]
    fn order_of_the_clock() {
        let fault = |clock: &str| {
            let file = format!("{:60}CRINEX VERS   / TYPE\n{:60}CRINEX PROG / DATE\n{:60}END OF HEADER\n> 2019  2  1  0  0  0.0000000  0  0\n{clock}\n", "3.0", "", "");
            let mut lines = Hatanaka::new(&file).unwrap();
            loop { match lines.next_line(&mut Reading::like_orekit()) { Ok(Some(_)) => {}, Ok(None) => return None, Err(why) => return Some(Fault::of(&why)) } }
        };
        assert_eq!(["5&123", "\u{fffd}&123", "x&123", "123"].map(fault), [None, Some(Fault::Java), Some(Fault::Java), Some(Fault::Own)]);
    }
}
