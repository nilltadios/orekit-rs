//! Lines of fields in columns, as RINEX files have them, and numbers written like Orekit's quick formatters.
use super::header::{FileScale, Program};
use crate::math::fast;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset};
use std::sync::LazyLock;

pub(super) const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];

fn fill(out: &mut String, c: char, n: usize) { out.extend(std::iter::repeat_n(c, n)); }

/// An integer with blanks or zeros in front; longer than `width` if needed.
pub(super) fn push_integer(out: &mut String, value: i64, width: usize, zeros: bool) {
    let mut digits = [0; 19];
    let (mut rest, mut start) = (value.unsigned_abs(), digits.len());
    while rest > 0 || start == digits.len() {
        start -= 1;
        digits[start] = b'0' + (rest % 10) as u8;
        rest /= 10;
    }
    let digits = std::str::from_utf8(&digits[start..]).unwrap_or("");
    let sign = value < 0;
    let gap = width.saturating_sub(digits.len() + sign as usize);
    if !zeros { fill(out, ' ', gap); }
    if sign { out.push('-'); }
    if zeros { fill(out, '0', gap); }
    out.push_str(digits);
}

/// What a value that is no number looks like; false if it is one.
fn push_special(out: &mut String, value: f64, width: usize) -> bool {
    let text = if value.is_nan() { "NaN" } else if value == f64::INFINITY { "Infinity" } else if value == f64::NEG_INFINITY { "-Infinity" } else { return false };
    fill(out, ' ', width.saturating_sub(text.len()));
    out.push_str(text);
    true
}

/// A number with a fixed number of digits after the point; longer than `width` if needed.
pub fn push_decimal(out: &mut String, value: f64, width: usize, precision: usize) {
    if push_special(out, value, width) { return; }
    let scaling = 10i64.pow(precision as u32);
    let abs = value.abs();
    let mut before = abs.floor();
    let mut after = fast::round((abs - before) * scaling as f64);
    if after >= scaling { before += 1.0; after = 0; }
    let room = if precision == 0 { width } else { width - precision - 1 };
    if value.is_sign_negative() && before == 0.0 {
        fill(out, ' ', room.saturating_sub(2));
        out.push_str("-0");
    } else { push_integer(out, before.copysign(value) as i64, room, false); }
    if precision > 0 {
        out.push('.');
        push_integer(out, after, precision, true);
    }
}

/// Powers of ten from 1e-308 to 1e308, as `FastMath.pow` gives them.
static TENS: LazyLock<Vec<f64>> = LazyLock::new(|| (-308..=308).map(|n| fast::pow(10.0, n as f64)).collect());

/// A number with an exponent; `None` for those from 1e308, which Orekit cannot write. A mantissa that rounds up to 10 stays so, which
/// takes one more character than `width` if the number is negative.
pub fn push_scientific(out: &mut String, value: f64, width: usize) -> Option<()> {
    if push_special(out, value, width) { return Some(()); }
    let binary = if value == 0.0 { 1023 } else { (value.to_bits() >> 52 & 0x7ff) as i32 };
    if binary == 0 {
        // subnormal numbers
        let start = out.len();
        push_scientific(out, value * 1.0e200, width)?;
        let shifted = out[start..].replace("e-1", "e-3");
        out.truncate(start);
        out.push_str(&shifted);
        return Some(());
    }
    // the exponent of the power of two below, or if that is too small, of the one above
    let exponent = |binary: i32| ((binary - 1023) * 78913) >> 18;
    let scaled = |n: i32| value * TENS[(308 - n) as usize];
    let mut n = exponent(binary);
    if scaled(n).abs() >= 10.0 {
        if binary == 2046 { return None; }
        n = exponent(binary + 1);
    }
    let digits = if n.abs() < 100 { 2 } else { 3 };
    push_decimal(out, scaled(n), width - 2 - digits, width - 5 - digits);
    out.push('e');
    out.push(if n < 0 { '-' } else { '+' });
    push_integer(out, n.abs() as i64, digits, true);
    Some(())
}

/// The time of a calendar reading rounded up to the next minute if its seconds would be written as 60; `limit` is the number of seconds
/// from which they are.
pub(super) fn rounded(mut t: DateTime, limit: TimeOffset) -> DateTime {
    if t.second < limit { return t; }
    t.second = TimeOffset::ZERO;
    t.minute += 1;
    if t.minute > 59 { t.minute = 0; t.hour += 1; }
    if t.hour > 23 { t.hour = 0; t.date = Date::from_j2000_day(t.date.j2000_day() + 1); }
    t
}

/// The clock of a receiver: what it is ahead (s) at some date.
pub type ReceiverClock<'a> = &'a dyn Fn(Epoch) -> f64;

impl FileScale<'_> {
    pub fn reading(self, date: Epoch) -> DateTime {
        match self {
            Self::Offset(offset) => Scale::Tai.to_date_time(date.shifted_exact(offset)),
            Self::Gps => Scale::Gps.to_date_time(date),
            Self::Beidou => Scale::Beidou.to_date_time(date),
            Self::Tai => Scale::Tai.to_date_time(date),
            Self::Utc(utc) => Scale::Utc(utc).to_date_time(date),
            Self::Glonass(utc) => Scale::Utc(utc).to_date_time_from(date, 180),
        }
    }

    /// The reading of a clock that should follow this scale. It has no leap seconds: they show as a repeated second.
    pub fn reading_of(self, clock: ReceiverClock, date: Epoch) -> DateTime {
        let offset = match self {
            Self::Offset(offset) => offset,
            Self::Gps => Scale::Gps.offset_from_tai(date),
            Self::Beidou => Scale::Beidou.offset_from_tai(date),
            Self::Tai => TimeOffset::ZERO,
            Self::Utc(utc) => utc.offset_from_tai(date),
            Self::Glonass(utc) => utc.offset_from_tai(date) + TimeOffset::new(3 * 3600, 0),
        };
        Scale::Tai.to_date_time(date.shifted_exact(offset + TimeOffset::from_f64(clock(date))))
    }
}

/// A file being written. After something that does not fit its field, the rest does not matter: [`Writer::finish`] gives the reason.
pub(super) struct Writer<'a> {
    text: String,
    column: usize,
    /// Column of the labels in the header.
    end: usize,
    line: u32,
    /// Comments still to come, by line.
    comments: &'a [(u32, String)],
    failure: Option<String>,
}

impl<'a> Writer<'a> {
    pub fn new(room: usize, end: usize, comments: &'a [(u32, String)]) -> Self {
        Self { text: String::with_capacity(room), column: 0, end, line: 1, comments, failure: None }
    }

    pub fn finish(self) -> Result<String, String> { self.failure.map_or(Ok(self.text), Err) }

    pub fn fail(&mut self, why: impl Into<String>) { self.failure.get_or_insert(why.into()); }

    pub fn column(&self) -> usize { self.column }

    /// Whether a field that ends in some column reaches into the labels.
    pub fn too_far(&self, column: usize) -> bool { column > self.end }

    fn too_long(&mut self, field: &str, to: usize) {
        let room = to as i64 - self.column as i64;
        self.fail(format!("\"{field}\" does not fit in {room} characters of line {}", self.line));
    }

    pub fn skip(&mut self, to: usize) {
        if to < self.column { return self.too_long("", to); }
        fill(&mut self.text, ' ', to - self.column);
        self.column = to;
    }

    pub fn left(&mut self, field: &str, to: usize) {
        let length = length(field);
        if self.column + length > to { return self.too_long(field, to); }
        self.text.push_str(field);
        fill(&mut self.text, ' ', to - self.column - length);
        self.column = to;
    }

    pub fn right(&mut self, field: &str, to: usize) {
        let length = length(field);
        if self.column + length > to { return self.too_long(field, to); }
        fill(&mut self.text, ' ', to - self.column - length);
        self.text.push_str(field);
        self.column = to;
    }

    pub fn letter(&mut self, letter: u8, to: usize) { self.right((letter as char).encode_utf8(&mut [0; 4]), to); }

    /// Writes a number of at most `width` characters that ends before column `to`.
    fn number(&mut self, width: usize, to: usize, push: impl FnOnce(&mut String)) {
        let start = self.text.len();
        push(&mut self.text);
        let (length, room) = (self.text.len() - start, to.saturating_sub(self.column));
        if length > width.min(room) { let field = self.text.split_off(start); return self.too_long(&field, to); }
        if length < room { self.text.insert_str(start, &" ".repeat(room - length)); }
        self.column = to;
    }

    pub fn integer(&mut self, value: i64, width: usize, to: usize) { self.number(width, to, |out| push_integer(out, value, width, false)); }
    pub fn zeros(&mut self, value: i64, width: usize, to: usize) { self.number(width, to, |out| push_integer(out, value, width, true)); }

    /// Blank if the value is NaN, like the next one.
    pub fn decimal(&mut self, value: f64, width: usize, precision: usize, to: usize) {
        if value.is_nan() { self.skip(to); } else { self.number(usize::MAX, to, |out| push_decimal(out, value, width, precision)); }
    }

    pub fn scientific(&mut self, value: f64, to: usize) { self.exponent(value, 19, to); }

    pub fn exponent(&mut self, value: f64, width: usize, to: usize) {
        if value.is_nan() { return self.skip(to); }
        let mut written = Some(());
        self.number(usize::MAX, to, |out| written = push_scientific(out, value, width));
        if written.is_none() { self.fail(format!("{value:e} is too large")); }
    }

    /// Year, month, day, hour and minute with blanks between them.
    pub fn minute(&mut self, t: &DateTime) {
        self.integer(t.date.year as i64, 4, self.column + 4);
        for part in [t.date.month, t.date.day, t.hour, t.minute] {
            self.skip(self.column + 1);
            self.zeros(part as i64, 2, self.column + 2);
        }
    }

    pub fn end_line(&mut self) {
        self.next_line();
        while let Some(((line, text), rest)) = self.comments.split_first() {
            if *line > self.line { break; }
            self.comments = rest;
            if *line < self.line { continue; }
            self.left(text, self.end);
            self.text.push_str("COMMENT");
            self.next_line();
        }
    }

    fn next_line(&mut self) {
        self.text.push('\n');
        self.line += 1;
        self.column = 0;
    }

    /// Ends a header line.
    pub fn label(&mut self, label: &str) {
        self.skip(self.end.max(self.column));
        self.text.push_str(label);
        self.end_line();
    }

    pub fn labelled(&mut self, field: Option<&str>, label: &str) {
        let Some(field) = field else { return };
        self.left(field, length(field));
        self.label(label);
    }

    /// The program, who ran it and when, for navigation and observation files.
    pub fn program(&mut self, program: Option<&Program>, version: f64) {
        let Some((p, t)) = program.and_then(|p| Some((p, p.calendar?))) else { return self.fail("the date of the program run is not known") };
        self.left(&p.name, 20);
        self.left(&p.run_by, 40);
        if version < 3.0 && t.second.to_f64() < 0.5 {
            self.zeros(t.date.day as i64, 2, 42);
            self.left("-", 43);
            self.left(MONTHS[t.date.month as usize - 1], 46);
            self.left("-", 47);
            self.zeros(t.date.year as i64 % 100, 2, 49);
            self.zeros(t.hour as i64, 2, 52);
            self.left(":", 53);
            self.zeros(t.minute as i64, 2, 55);
            self.left(&p.zone, 58);
        } else {
            self.compact(&t, 1);
            self.right(&p.zone, 59);
        }
        self.label("PGM / RUN BY / DATE");
    }

    /// Date and time of day without anything between the numbers, and some blanks between the two.
    pub fn compact(&mut self, t: &DateTime, gap: usize) {
        self.zeros(t.date.year as i64, 4, self.column + 4);
        let second = fast::rint(t.second.to_f64()) as i64;
        for (i, part) in [t.date.month as i64, t.date.day as i64, t.hour as i64, t.minute as i64, second].into_iter().enumerate() {
            if i == 2 { self.skip(self.column + gap); }
            self.zeros(part, 2, self.column + 2);
        }
    }
}

/// Characters as Java counts them.
fn length(s: &str) -> usize { if s.is_ascii() { s.len() } else { s.encode_utf16().count() } }

#[cfg(test)]
mod tests {
    use super::*;

    /// A clock that is not ahead reads like its scale.
    #[test]
    fn clocks_follow_their_scales() {
        let date = Epoch::J2000.shifted(5e8);
        for scale in [FileScale::Gps, FileScale::Beidou, FileScale::Tai, FileScale::Offset(TimeOffset::new(7, 3))] {
            assert_eq!(scale.reading_of(&|_| 0.0, date), scale.reading(date));
        }
    }

    #[test]
    fn the_last_moment_of_a_year_and_of_a_line() {
        let t = |year, month, day, hour, minute| DateTime { date: Date { year, month, day }, hour, minute, second: TimeOffset::ZERO };
        let limit = TimeOffset { seconds: 60, attos: 0 };
        assert_eq!(rounded(DateTime { second: limit, ..t(2019, 12, 31, 23, 59) }, limit), t(2020, 1, 1, 0, 0));
        assert_eq!(rounded(DateTime { second: limit, ..t(2019, 12, 31, 22, 59) }, limit), t(2019, 12, 31, 23, 0));
        let writer = Writer::new(0, 60, &[]);
        assert_eq!([59, 60, 61].map(|column| writer.too_far(column)), [false, false, true]);
    }

    #[test]
    fn glonass_is_three_hours_ahead() {
        let utc = crate::time::Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let t = FileScale::Glonass(&utc).reading(Scale::Utc(&utc).to_epoch(&DateTime::new(2019, 2, 3, 22, 30, 0.0).unwrap()));
        assert_eq!((t.date, t.hour, t.minute, t.second), (Date { year: 2019, month: 2, day: 4 }, 1, 30, TimeOffset::ZERO));
    }
}
