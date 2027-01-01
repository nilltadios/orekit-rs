//! All values of a message as text, used to hand them to other languages: `[section]`, `#comment` or `KEY=type:value`.
//! Numbers are given by their bits.
use super::block::{Block, Value};
use super::times::Times;
use super::names::{Center, FrameKind};
use super::write::{Style, Writer};
use super::{Header, User};
use crate::time::{Epoch, Utc};
use std::fmt::Write;

#[derive(Default)]
pub struct Dump { pub text: String }

/// Lines of a table, with `width` values and maybe a kind each.
pub struct Columns<'a> { pub epochs: &'a [Epoch], pub kinds: &'a [u8], pub values: &'a [f64], pub width: usize }

pub trait Message {
    fn dump(&self, out: &mut Dump);
    /// Adds the message to a text; fails if something mandatory is missing.
    fn put(&self, out: &mut Writer) -> Result<(), String>;
    /// The message as `KEY = value` text, the same as Orekit writes with its default settings.
    fn write(&self, utc: &Utc) -> Result<String, String> { self.write_as(Style::TEXT, utc) }
    /// The same bytes as Orekit writes, in the text format or in XML.
    fn write_as(&self, style: Style, utc: &Utc) -> Result<String, String> { self.write_with(style, utc.into()) }
    /// The same for messages in rarer time systems, or with dates that count from that of a mission.
    fn write_with(&self, style: Style, times: Times) -> Result<String, String> {
        let mut out = Writer::new(style, times);
        self.put(&mut out)?;
        out.finish()
    }
    /// The table number `i` of the message.
    fn columns(&self, _i: usize) -> Option<Columns<'_>> { None }
}

impl Dump {
    pub fn section(&mut self, name: &str) { let _ = writeln!(self.text, "[{name}]"); }

    fn line(&mut self, key: &str, sort: char, value: &str) {
        let _ = write!(self.text, "{}={sort}:", escape(key).replace('=', "\\075"));
        self.text.push_str(&escape(value));
        self.text.push('\n');
    }

    pub fn text(&mut self, key: &str, value: &str) { self.line(key, 't', value); }
    pub fn number(&mut self, key: &str, value: f64) { if !value.is_nan() { self.line(key, 'n', &bits(value)); } }
    pub fn date(&mut self, key: &str, date: Epoch) { self.line(key, 'd', &format!("{} {}", date.0.seconds, date.0.attos)); }
    pub fn comments(&mut self, lines: &[String]) { for line in lines { let _ = writeln!(self.text, "#{}", escape(line)); } }

    pub fn header(&mut self, h: &Header) {
        self.section("header");
        self.comments(&h.comments);
        self.number("version", h.version);
        for (key, value) in [("CLASSIFICATION", &h.classification), ("ORIGINATOR", &h.originator), ("MESSAGE_FOR", &h.message_for), ("MESSAGE_ID", &h.message_id)] {
            if let Some(value) = value { self.text(key, value); }
        }
        if let Some(date) = h.creation_date { self.date("CREATION_DATE", date); }
    }

    pub fn user(&mut self, user: &User) {
        self.section("user defined");
        self.comments(user.comments());
        for (key, value) in &user.values { self.text(key, value); }
    }

    pub fn block(&mut self, block: &Block) {
        self.section(block.table.name);
        self.comments(block.comments());
        for (key, value) in block.entries() { self.value(key, value); }
    }

    pub fn value(&mut self, key: &str, value: &Value) {
        let center = |c: &Center| format!("{}{}", if c.known { '+' } else { '-' }, c.name);
        match value {
            Value::Text(v) => self.text(key, v),
            Value::Choice(v) => self.text(key, v),
            Value::Number(v) => self.number(key, *v),
            Value::Numbers(v) => self.line(key, 'N', &v.iter().map(|v| bits(*v)).collect::<Vec<_>>().join(" ")),
            Value::Integer(v) => self.line(key, 'i', &v.to_string()),
            Value::Integers(v) => self.line(key, 'I', &v.iter().map(i32::to_string).collect::<Vec<_>>().join(" ")),
            Value::Flag(v) => self.line(key, 'b', &v.to_string()),
            Value::Date(v) => self.date(key, *v),
            Value::Texts(v) => self.line(key, 'T', &v.join("\n")),
            Value::Choices(v) => self.line(key, 'T', &v.join("\n")),
            Value::Method(name, known) => self.line(key, 'm', &format!("{name}\n{}", known.unwrap_or(""))),
            Value::Center(v) => self.line(key, 'c', &center(v)),
            Value::Centers(v) => self.line(key, 'C', &v.iter().map(center).collect::<Vec<_>>().join("\n")),
            Value::Frame(v) => {
                let kind = match v.kind { FrameKind::Celestial => 'C', FrameKind::Orbit => 'O', FrameKind::Spacecraft => 'S', FrameKind::Unknown => '-' };
                self.line(key, 'f', &format!("{kind}{}", v.name));
            }
        }
    }
}

/// Bits of a number, all NaN being the same.
fn bits(v: f64) -> String { format!("{:x}", if v.is_nan() { 0x7ff8 << 48 } else { v.to_bits() }) }

fn escape(text: &str) -> String { text.replace('\\', "\\\\").replace('\n', "\\n").replace('\r', "\\r") }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bits_of_numbers() { assert_eq!([f64::NAN, -f64::NAN, -1.5].map(bits), ["7ff8000000000000", "7ff8000000000000", "bff8000000000000"]); }
}
