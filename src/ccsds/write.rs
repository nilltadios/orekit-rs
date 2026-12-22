//! Writes messages as `KEY = value` text, byte for byte like Orekit's writers.
use super::block::{Block, Value};
use super::odm::User;
use super::token::{scale, Format};
use super::Header;
use crate::ephemeris::{decimal, push_number};
use crate::time::{DateTime, Epoch, Scale, Utc};
use std::fmt::Write;

/// Text with keys padded to a width that depends on the kind of message.
pub struct Writer<'u> {
    pub text: String,
    width: usize,
    utc: &'u Utc,
    /// Dates are written in this one, which is UTC until the first metadata.
    scale: Scale<'u>,
}

impl<'u> Writer<'u> {
    pub fn new(width: usize, room: usize, utc: &'u Utc) -> Self { Self { text: String::with_capacity(room), width, utc, scale: Scale::Utc(utc) } }

    /// Orekit writes the present time where a message has no creation date; here that is an error.
    pub fn header(&mut self, format: &Format, h: &Header) -> Result<(), String> {
        let created = h.creation_date.ok_or("the message has no CREATION_DATE")?;
        h.check_versions(format)?;
        self.entry(format.version, &format!("{:.1}", (h.version * 10.0).round() / 10.0));
        self.comments(&h.comments);
        // Orekit forgets it in conjunction data messages
        if format.root != "cdm" { self.optional("CLASSIFICATION", h.classification.as_deref()); }
        self.date("CREATION_DATE", Some(created));
        self.entry("ORIGINATOR", h.originator.as_deref().unwrap_or("OREKIT"));
        self.optional("MESSAGE_FOR", h.message_for.as_deref());
        self.optional("MESSAGE_ID", h.message_id.as_deref());
        self.text.push('\n');
        Ok(())
    }

    /// Dates are given in this time system from here on.
    pub fn time_system(&mut self, name: &str) { self.scale = scale(name, self.utc); }

    pub fn line(&mut self, text: &str) {
        self.text.push_str(text);
        self.text.push('\n');
    }

    pub fn comments(&mut self, lines: &[String]) {
        for line in lines { let _ = writeln!(self.text, "{:<1$}{line}", "COMMENT", self.width + 3); }
    }

    pub fn key(&mut self, key: &str) {
        self.text.push_str(key);
        const BLANKS: &str = "                              ";
        self.text.push_str(&BLANKS[..self.width.saturating_sub(key.chars().count())]);
        self.text.push_str(" = ");
    }

    pub fn entry(&mut self, key: &str, text: &str) {
        self.key(key);
        self.line(text);
    }

    pub fn optional(&mut self, key: &str, text: Option<&str>) { if let Some(text) = text { self.entry(key, text); } }

    pub fn date(&mut self, key: &str, date: Option<Epoch>) {
        let Some(date) = date else { return };
        self.key(key);
        self.push_date(date);
        self.text.push('\n');
    }

    pub fn number(&mut self, key: &str, value: f64) {
        self.key(key);
        push_value(&mut self.text, value);
        self.text.push('\n');
    }

    pub fn push_date(&mut self, date: Epoch) { push_date(&mut self.text, self.scale, date); }

    /// The keys of a block that must have a value.
    pub fn required(&mut self, block: &Block, names: &[&str]) -> Result<(), String> { names.iter().try_for_each(|n| if self.value(block, n) { Ok(()) } else { Err(format!("{n} is missing")) }) }

    /// Keys of a block that are left out where there is no value.
    pub fn others(&mut self, block: &Block, names: &[&str]) { for name in names { self.value(block, name); } }

    /// Whether the key has a value.
    fn value(&mut self, block: &Block, name: &str) -> bool {
        let Some(i) = block.table.position(name) else { return false };
        let list = |v: Vec<&str>| v.join(",");
        match block.get(name) {
            None => return false,
            Some(Value::Number(v)) if v.is_nan() => return false,
            Some(Value::Number(v)) => self.number(name, v / block.table.unit(i).scale),
            Some(Value::Date(v)) => self.date(name, Some(*v)),
            Some(Value::Integer(v)) => self.entry(name, &v.to_string()),
            Some(Value::Integers(v)) => self.entry(name, &v.iter().map(i32::to_string).collect::<Vec<_>>().join(",")),
            Some(Value::Flag(v)) => self.entry(name, if *v { "YES" } else { "NO" }),
            Some(Value::Method(v, _)) => self.entry(name, v),
            Some(Value::Choices(v)) => if v.is_empty() { return false } else { self.entry(name, &list(v.clone())) },
            Some(Value::Centers(v)) => if v.is_empty() { return false } else { self.entry(name, &list(v.iter().map(|c| c.name.as_str()).collect())) },
            Some(Value::Numbers(_) | Value::Texts(_)) => return false,
            Some(_) => match block.text(name) { Some(text) => self.entry(name, text), None => return false },
        }
        true
    }

    pub fn user(&mut self, user: &User) {
        self.comments(user.comments());
        for (key, value) in &user.values { self.entry(&format!("USER_DEFINED_{key}"), value); }
    }
}

/// Orekit writes "null" for a number that is NaN.
pub fn push_value(out: &mut String, v: f64) { if v.is_nan() { out.push_str("null") } else { push_number(out, v) } }

/// All decimals of the seconds without the final zeros, but at least three.
pub fn push_date(out: &mut String, scale: Scale, date: Epoch) {
    let DateTime { date, hour, minute, second } = scale.to_date_time(date);
    if !(0..10000).contains(&date.year) {
        let _ = write!(out, "{:04}", date.year);
    } else { push_digits(out, date.year as u64, 4); }
    let mut text = *b"-00-00T00:00:00.";
    for (place, value) in [(1, date.month), (4, date.day), (7, hour), (10, minute), (13, second.seconds as i32)] {
        text[place] += (value / 10) as u8;
        text[place + 1] += (value % 10) as u8;
    }
    out.push_str(std::str::from_utf8(&text).unwrap_or_default());
    let (mut digits, mut fraction) = (18, second.attos as u64);
    // most dates have no more than microseconds
    for skip in [12, 3] {
        let power = 10_u64.pow(skip as u32);
        if digits - skip >= 3 && fraction.is_multiple_of(power) { (digits, fraction) = (digits - skip, fraction / power); }
    }
    while digits > 3 && fraction.is_multiple_of(10) { (digits, fraction) = (digits - 1, fraction / 10); }
    push_digits(out, fraction, digits);
}

/// An integer with at least so many digits, at most 18.
fn push_digits(out: &mut String, value: u64, digits: usize) {
    let mut buffer = [0; 20];
    let text = decimal(value, &mut buffer);
    out.push_str(&"000000000000000000"[..digits.saturating_sub(text.len())]);
    out.push_str(text);
}
