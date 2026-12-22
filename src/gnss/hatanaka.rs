//! Hatanaka (CRINEX 1.0 and 3.0) compression of RINEX observation files.
//!
//! Follows Orekit's filter, with its handling of satellites that come back (finding Q6). Refused, because Orekit makes up or loses
//! data there: an epoch without a clock offset after one that has it, an event record followed by an epoch with a clock offset and
//! fewer than 12 satellites in version 1, a satellite listed twice, and values beyond the last announced type.
use super::header::{letter, plain};
use super::rinex::{integer, number, text};
use super::Lines;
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

/// What is known about one satellite: its observations and their flags.
struct Satellite { code: [u8; 3], numbers: Vec<Option<Differences>>, flags: Vec<u8> }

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
    /// Uncompressed lines not yet given, and where the next one starts.
    out: Vec<u8>,
    at: usize,
    /// Why a file was refused, if Orekit reads it.
    why: &'static str,
}

/// Whether the first line of a file is that of a compressed one.
pub(super) fn is_compressed(file: &str) -> bool { Lines(file).next().is_some_and(|l| text(&plain(l), 60, 20) == "CRINEX VERS   / TYPE") }

impl<'a> Hatanaka<'a> {
    pub fn new(file: &'a str) -> Result<Self, String> {
        let mut lines = Lines(file);
        let (first, second) = (plain(lines.next().unwrap_or("")), plain(lines.next().unwrap_or("")));
        let version = number(text(&first, 0, 9)).map_or(0, |v| (100.0 * v).round_ties_even() as i32);
        if !matches!(version, 100 | 300) || text(&second, 60, 18) != "CRINEX PROG / DATE" { return Err("not a supported Hatanaka compressed file".into()); }
        Ok(Self { lines, old: version == 100, in_header: true, types: [0; 26], most_satellites: 500, epoch: Vec::new(), list: Vec::new(), clock: None,
            satellites: Vec::new(), current: Vec::new(), given: 0, out: Vec::new(), at: 0, why: "" })
    }

    /// The next uncompressed line, without trailing blanks; `Ok(None)` at the end.
    pub fn next_line(&mut self) -> Result<Option<&str>, String> {
        if self.at >= self.out.len() {
            self.out.clear();
            self.at = 0;
            let left = self.lines.0;
            match self.section() {
                Some(true) => {}
                Some(false) => return Ok(None),
                None if self.lines.0.is_empty() => return Err("the compressed file ends within an epoch".into()),
                None => return Err(format!("cannot uncompress ({}) after: {}", self.why, Lines(left).next().unwrap_or(""))),
            }
        }
        let rest = &self.out[self.at..];
        let end = rest.iter().position(|&b| b == b'\n').unwrap_or(rest.len());
        self.at += end + 1;
        let line = &rest[..end];
        let line = &line[..line.iter().rposition(|&b| b != b' ').map_or(0, |i| i + 1)];
        std::str::from_utf8(line).map(Some).map_err(|e| e.to_string())
    }

    /// Uncompresses a header line, an epoch line or the lines of a satellite, each followed by a line feed; false at the end.
    fn section(&mut self) -> Option<bool> {
        if self.given < self.current.len() { self.satellite()?; return Some(true); }
        let Some(line) = self.lines.next() else { return Some(false) };
        if self.in_header { self.header(line)?; } else { self.epoch(line)?; }
        Some(true)
    }

    fn header(&mut self, raw: &str) -> Option<()> {
        self.out.extend_from_slice(raw.as_bytes());
        self.out.push(b'\n');
        let line = plain(raw);
        let label = |l: &str| text(&line, 60, l.len()) == l;
        if self.old && label("# / TYPES OF OBSERV") {
            let n = integer(&line, 0, 6)?.max(0) as usize;
            for t in &mut self.types { *t = n.max(*t); }
        } else if !self.old && label("SYS / # / OBS TYPES") {
            if !line.starts_with(' ') {
                let t = &mut self.types[(letter(&line)? - b'A') as usize];
                *t = (integer(&line, 1, 5)?.max(0) as usize).max(*t);
            }
        } else if label("# OF SATELLITES") { self.most_satellites = integer(&line, 0, 6)?; } else if label("END OF HEADER") { self.in_header = false; }
        Some(())
    }

    /// The line of an epoch, that of its clock offset, and any event records before it.
    fn epoch(&mut self, first: &str) -> Option<()> {
        let (width, reset, clock_width, decimals) = if self.old { (32, b'&', 12, 9) } else { (41, b'>', 15, 12) };
        // the first clock line loses its leading blanks
        let (first, second) = (plain(first), plain(self.lines.next()?));
        let (mut line, mut clock): (_, Cow<str>) = (first, second.trim_matches(|c| c <= ' ').to_string().into());
        let mut start = line.as_bytes().first().copied();
        let flag_column = if self.old { 28 } else { 31 };
        let mut after_event = false;
        let n = loop {
            if self.epoch.is_empty() || start? == reset {
                self.epoch = vec![b' '; width];
                self.list = vec![b' '; 3 * usize::try_from(self.most_satellites).ok()?];
                self.satellites.clear();
            }
            change(&mut self.epoch, &line.as_bytes()[..line.len().min(width)]);
            let epoch = std::str::from_utf8(&self.epoch).ok()?;
            let n = usize::try_from(integer(epoch, flag_column + 1, 3)?).ok()?;
            if integer(epoch, flag_column, 1)? < 2 { break n; }
            after_event = true;
            self.out.extend_from_slice(&self.epoch);
            self.out.push(b'\n');
            for _ in 0..n {
                self.out.extend_from_slice(clock.as_bytes());
                self.out.push(b'\n');
                clock = plain(self.lines.next()?);
            }
            line = clock;
            start = line.as_bytes().first().copied();
            clock = plain(self.lines.next()?);
        };
        if let Some(changes) = line.as_bytes().get(width..) { change(&mut self.list, changes); }
        // Orekit cannot go on after an epoch without satellites
        if n == 0 && !self.lines.0.is_empty() { return None; }
        self.given = 0;
        self.current.clear();
        for code in self.list.get(..3 * n)?.chunks_exact(3) {
            // most often they are in the same order as before
            let guess = self.current.last().map_or(0, |i| i + 1);
            let known = |i: &usize| self.satellites.get(*i).is_some_and(|s| s.code == code);
            let index = Some(guess).filter(known).or_else(|| (0..self.satellites.len()).find(known));
            self.current.push(match index {
                Some(i) if self.current.contains(&i) => { self.why = "a satellite listed twice"; return None; }
                Some(i) => i,
                None => {
                    let types = self.types[(letter(std::str::from_utf8(code).ok()?)? - b'A') as usize];
                    self.satellites.push(Satellite { code: code.try_into().ok()?, numbers: vec![None; types], flags: vec![b' '; 2 * types] });
                    self.satellites.len() - 1
                }
            });
        }
        if clock.is_empty() {
            if self.clock.is_some() { self.why = "a missing clock offset"; return None; }
        } else if clock.len() > 2 && clock.as_bytes()[1] == b'&' {
            let mut d = Differences::new((clock.as_bytes()[0] as char).to_digit(10)? as u8);
            d.accept(clock[2..].parse().ok()?);
            self.clock = Some(d);
        } else {
            self.clock.as_mut()?.accept(clock.parse().ok()?);
        }

        let from = self.out.len();
        self.out.extend_from_slice(&self.epoch);
        let list = if self.old { &self.list[..3 * n] } else { &[] };
        self.out.extend_from_slice(&list[..list.len().min(36)]);
        if let Some(d) = self.clock {
            if self.old && after_event && n < 12 { self.why = "a clock offset after an event record"; return None; }
            self.out.resize(from + if self.old { 68 } else { 41 }, b' ');
            d.write(&mut self.out, clock_width, decimals);
        }
        self.out.push(b'\n');
        for more in list.get(36..).unwrap_or_default().chunks(36) {
            self.out.resize(self.out.len() + 32, b' ');
            self.out.extend_from_slice(more);
            self.out.push(b'\n');
        }
        Some(())
    }

    /// The observations of the next satellite.
    fn satellite(&mut self) -> Option<()> {
        let line = plain(self.lines.next()?);
        let line = line.as_bytes();
        let satellite = &mut self.satellites[self.current[self.given]];
        self.given += 1;
        let mut k = 0;
        for number in &mut satellite.numbers {
            match line.get(k) {
                None | Some(b' ') => *number = None,
                Some(&first) => {
                    if first.is_ascii_digit() && line.get(k + 1) == Some(&b'&') { *number = Some(Differences::new(first - b'0')); k += 2; }
                    let end = line[k..].iter().position(|&b| b == b' ').map_or(line.len(), |n| k + n);
                    number.as_mut()?.accept(whole(&line[k..end])?);
                    k = end;
                }
            }
            k += 1;
        }
        if let Some(changes) = line.get(k..) {
            change(&mut satellite.flags, changes);
            if changes.iter().skip(satellite.flags.len()).any(|&b| b > b' ') { self.why = "values beyond the last type"; return None; }
        }

        if !self.old { self.out.extend_from_slice(&satellite.code); }
        for (i, number) in satellite.numbers.iter().enumerate() {
            if self.old && i > 0 && i % 5 == 0 { self.out.push(b'\n'); }
            match number {
                None => self.out.extend_from_slice(&[b' '; 16]),
                Some(d) => { d.write(&mut self.out, 14, 3); self.out.extend_from_slice(&satellite.flags[2 * i..2 * i + 2]); }
            }
        }
        self.out.push(b'\n');
        Some(())
    }
}

/// A whole number, as `Long.parseLong` reads it.
fn whole(s: &[u8]) -> Option<i64> {
    let (negative, digits) = match s.first()? { b'-' => (true, &s[1..]), b'+' => (false, &s[1..]), _ => (false, s) };
    if digits.is_empty() || digits.len() > 18 { return std::str::from_utf8(s).ok()?.parse().ok(); }
    let mut value = 0;
    for &b in digits { if !b.is_ascii_digit() { return None; } value = 10 * value + (b - b'0') as i64; }
    Some(if negative { -value } else { value })
}
