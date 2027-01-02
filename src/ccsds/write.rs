//! Writes messages as `KEY = value` text or as XML, byte for byte like Orekit's writers.
use super::block::{Block, Type, Value};
use super::odm::User;
use super::times::{Clock, Counter, Times};
use super::token::{Format, Outcome};
use crate::units;
use super::Header;
use crate::ephemeris::{decimal, push_number};
use crate::time::{DateTime, Epoch};
use std::fmt::Write;

/// How a message is written.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Style {
    pub xml: bool,
    /// Whether numbers in XML have the names of their units.
    pub units: bool,
    /// Where the names of units begin in the text format, at least; 0 if it has none.
    pub column: usize,
    /// Dates of an OCM or ACM up to this time (s) from EPOCH_TZERO are written as seconds from it.
    pub offset: f64,
}

impl Style {
    pub const TEXT: Self = Self { xml: false, units: false, column: 0, offset: 0.0 };
    pub const XML: Self = Self { xml: true, units: true, column: 0, offset: 0.0 };
}

pub struct Writer<'u> {
    pub text: String,
    style: Style,
    /// Keys of the text format are padded to this width, which depends on the kind of message.
    width: usize,
    times: Times<'u>,
    /// Dates are written with this one, which has UTC until the first metadata.
    clock: Clock<'u>,
    /// Whether the key EPOCH may have a number of seconds from the date of the mission.
    counted: bool,
    /// Names of the open sections, empty where the text format has no lines for them.
    sections: Vec<&'static str>,
    /// Whether the root element names its schema.
    pub schema: bool,
    /// Why the text would not be the message.
    problem: Option<String>,
}

const SCHEMA: &str = " xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" \
    xsi:noNamespaceSchemaLocation=\"https://sanaregistry.org/r/ndmxml_unqualified/ndmxml-3.0.0-master-3.0.xsd\"";
const BLANKS: &str = "                                        ";

impl<'u> Writer<'u> {
    pub fn new(style: Style, times: impl Into<Times<'u>>) -> Self {
        let times = times.into();
        let text = if style.xml { "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" } else { "" };
        Self { text: text.into(), style, width: 0, times, clock: Clock::utc(times.utc), counted: false, sections: Vec::new(), schema: true, problem: None }
    }

    /// The text so far, which is then empty.
    pub fn take(&mut self) -> Result<String, String> { match &self.problem { None => Ok(std::mem::take(&mut self.text)), Some(e) => Err(e.clone()) } }

    pub fn finish(self) -> Result<String, String> { self.problem.map_or(Ok(self.text), Err) }

    pub fn xml(&self) -> bool { self.style.xml }

    /// Starts a message of about `room` bytes with its header. Orekit writes the present time where a message has no
    /// creation date; here that is an error.
    pub fn start(&mut self, format: &Format, width: usize, room: usize, h: &Header) -> Outcome {
        let created = h.creation_date.ok_or("the message has no CREATION_DATE")?;
        h.check_versions(format)?;
        self.text.reserve(if self.style.xml { 4 * room } else { room });
        (self.width, self.clock, self.counted) = (width, Clock::utc(self.times.utc), matches!(format.root, "oem" | "aem" | "apm"));
        let version = (h.version * 10.0).round() / 10.0;
        if self.style.xml {
            self.indent();
            let schema = if self.sections.is_empty() && self.schema { SCHEMA } else { "" };
            let _ = writeln!(self.text, "<{}{schema} id=\"{}\" version=\"{version:.1}\">", format.root, format.version);
        } else {
            self.entry(format.version, &format!("{version:.1}"));
        }
        self.sections.push(if self.style.xml { format.root } else { "" });
        self.enter("header", "");
        self.comments(&h.comments);
        // Orekit forgets it in conjunction data messages
        if format.root != "cdm" { self.optional("CLASSIFICATION", h.classification.as_deref()); }
        self.date("CREATION_DATE", Some(created));
        self.entry("ORIGINATOR", h.originator.as_deref().unwrap_or("OREKIT"));
        self.optional("MESSAGE_FOR", h.message_for.as_deref());
        self.optional("MESSAGE_ID", h.message_id.as_deref());
        self.exit();
        self.text.push('\n');
        self.enter("body", "");
        Ok(())
    }

    /// Ends the message.
    pub fn end(&mut self) {
        self.exit();
        self.exit();
    }

    /// Ends the innermost section, then the whole message and only after that the other sections, as Orekit does when it closes a stream of trajectories.
    pub fn end_too_early(&mut self) {
        self.exit();
        let root = self.sections.remove(0);
        self.sections.push(root);
        while !self.sections.is_empty() { self.exit(); }
    }

    /// Starts a section with one name in XML and another in the text format, where many have none.
    pub fn enter(&mut self, xml: &'static str, text: &'static str) {
        if self.style.xml {
            self.indent();
            let schema = if self.sections.is_empty() { SCHEMA } else { "" };
            let _ = writeln!(self.text, "<{xml}{schema}>");
        } else if !text.is_empty() {
            let _ = writeln!(self.text, "{text}_START");
        }
        self.sections.push(if self.style.xml { xml } else { text });
    }

    pub fn exit(&mut self) {
        let Some(name) = self.sections.pop() else { return };
        if self.style.xml {
            self.indent();
            let _ = writeln!(self.text, "</{name}>");
        } else if !name.is_empty() {
            let _ = writeln!(self.text, "{name}_STOP");
        }
    }

    /// Dates are given in this time system from here on, or as times from the origin.
    pub fn time_system(&mut self, name: &str, origin: Option<Epoch>, counter: Counter) -> Outcome {
        self.clock = self.times.clock(name, origin, counter)?;
        Ok(())
    }

    /// The same with the date of the mission as the origin.
    pub fn mission_time(&mut self, name: &str) -> Outcome { self.time_system(name, self.times.mission, Counter::PLAIN) }

    fn indent(&mut self) {
        let mut n = 2 * self.sections.len();
        while n > 0 {
            let part = n.min(BLANKS.len());
            self.text.push_str(&BLANKS[..part]);
            n -= part;
        }
    }

    /// Text of the message. Orekit writes some of it so that it is no XML any more; here that is an error.
    pub fn push_text(&mut self, text: &str) {
        if self.style.xml && text.contains(['&', '<']) { self.problem = Some(format!("{text} would need to be escaped in XML")); }
        self.text.push_str(text);
    }

    pub fn comments(&mut self, lines: &[String]) {
        let width = self.width;
        self.width += 3;
        for line in lines {
            if self.style.xml { self.entry("COMMENT", line); continue; }
            self.pad("COMMENT");
            self.push_text(line);
            self.text.push('\n');
        }
        self.width = width;
    }

    fn pad(&mut self, key: &str) {
        self.text.push_str(key);
        self.text.push_str(&BLANKS[..self.width.saturating_sub(key.chars().count())]);
    }

    /// Writes a key, its unit in the notation of messages, and what `put` adds as its value.
    pub fn leaf(&mut self, key: &str, unit: &str, put: impl FnOnce(&mut Self)) {
        if !self.style.xml {
            let start = self.text.len();
            self.pad(key);
            self.text.push_str(" = ");
            put(self);
            if !unit.is_empty() && self.style.column > 0 {
                // as Java counts characters
                let length = self.text[start..].encode_utf16().count();
                self.text.extend(std::iter::repeat_n(' ', self.style.column.saturating_sub(length)));
                let _ = write!(self.text, "[{unit}]");
            }
            self.text.push('\n');
            return;
        }
        self.indent();
        let _ = if unit.is_empty() || !self.style.units { write!(self.text, "<{key}>") } else { write!(self.text, "<{key} units=\"{unit}\">") };
        put(self);
        let _ = writeln!(self.text, "</{key}>");
    }

    /// An element of XML with an attribute.
    pub fn element(&mut self, name: &str, attribute: [&str; 2], unit: &str, put: impl FnOnce(&mut Self)) {
        self.indent();
        let _ = write!(self.text, "<{name} {}=\"", attribute[0]);
        self.push_text(attribute[1]);
        if attribute[1].contains('"') { self.problem = Some(format!("{} would need to be escaped in XML", attribute[1])); }
        let _ = if unit.is_empty() || !self.style.units { write!(self.text, "\">") } else { write!(self.text, "\" units=\"{unit}\">") };
        put(self);
        let _ = writeln!(self.text, "</{name}>");
    }

    /// A line of a table, which has a name in XML.
    pub fn row(&mut self, name: &str, put: impl FnOnce(&mut Self)) {
        if self.style.xml { return self.leaf(name, "", put); }
        put(self);
        self.text.push('\n');
    }

    pub fn entry(&mut self, key: &str, text: &str) { self.leaf(key, "", |out| out.push_text(text)); }

    pub fn optional(&mut self, key: &str, text: Option<&str>) { if let Some(text) = text { self.entry(key, text); } }

    pub fn date(&mut self, key: &str, date: Option<Epoch>) {
        let Some(date) = date else { return };
        // these are never given as a time from the origin
        let calendar = match key { "EPOCH_TZERO" | "MAN_EPOCH_START" => true, "OD_EPOCH" => false, "EPOCH" => !self.counted, _ => key.ends_with("EPOCH") };
        self.leaf(key, "", |out| if calendar { out.push_calendar(date) } else { out.push_date(date) });
    }

    /// A number that was already converted to its unit.
    pub fn number(&mut self, key: &str, value: f64, unit: &str) { self.leaf(key, unit, |out| push_value(&mut out.text, value)); }

    pub fn numbers(&mut self, key: &str, values: impl Iterator<Item = f64>, unit: &str) {
        self.leaf(key, unit, |out| for (i, v) in values.enumerate() {
            if i > 0 { out.text.push(' '); }
            push_value(&mut out.text, v);
        });
    }

    pub fn push_date(&mut self, date: Epoch) {
        if let Some(offset) = self.clock.since_origin(date) && offset.abs() <= self.style.offset { return push_number(&mut self.text, offset); }
        self.push_calendar(date);
    }

    pub fn push_calendar(&mut self, date: Epoch) { push_date(&mut self.text, self.clock.components(date)); }

    /// What the clock of the time system shows, as a number.
    pub fn push_shown(&mut self, date: Epoch) { push_number(&mut self.text, self.clock.shown(date).unwrap_or(f64::NAN)); }

    /// The date of a manoeuvre in an OCM, for which Orekit rounds the seconds to a double.
    pub fn push_rounded(&mut self, date: Epoch) {
        let DateTime { date, hour, minute, second } = self.clock.components(date);
        let second = Some(second.to_f64()).filter(|s| *s >= 1.0e-15 || s.is_nan()).unwrap_or(0.0);
        let text = second.to_string();
        let _ = write!(self.text, "{:04}-{:02}-{:02}T{hour:02}:{minute:02}:{}{text}{}", date.year, date.month, date.day,
            if second < 10.0 { "0" } else { "" }, if second.is_nan() || text.contains('.') { "" } else { ".0" });
    }

    /// The keys of a block that must have a value.
    pub fn required(&mut self, block: &Block, names: &[&str]) -> Outcome { names.iter().try_for_each(|n| if self.value(block, n, n) { Ok(()) } else { Err(format!("{n} is missing")) }) }

    /// Keys of a block that are left out where there is no value.
    pub fn others(&mut self, block: &Block, names: &[&str]) { for name in names { self.value(block, name, name); } }

    /// Comments of a block and its keys in the order of the table, but for those that are not to be kept.
    pub fn block(&mut self, block: &Block, keep: impl Fn(&str) -> bool) {
        self.comments(block.comments());
        for k in block.table.keys { if keep(k.name) { self.value(block, k.name, k.name); } }
    }

    /// Writes a key under another name; returns whether it has a value.
    pub fn value(&mut self, block: &Block, name: &str, label: &str) -> bool {
        let Some(i) = block.table.position(name) else { return false };
        let unit = match block.table.keys[i].kind {
            Type::Number(u) | Type::Numbers(u) | Type::Vector(u) if (if self.style.xml { self.style.units } else { self.style.column > 0 }) && u != "1" => units::in_messages(u).unwrap_or_default(),
            _ => String::new(),
        };
        let scale = block.table.unit(i).scale;
        match block.get(name) {
            None => return false,
            Some(Value::Number(v)) if v.is_nan() => return false,
            Some(Value::Number(v)) => self.number(label, v / scale, &unit),
            // directions are the only numbers that Orekit writes as "NaN"
            Some(Value::Numbers(v)) if matches!(block.table.keys[i].kind, Type::Vector("1")) => {
                self.leaf(label, "", |out| for (i, v) in v.iter().enumerate() { if i > 0 { out.text.push(' '); } push_number(&mut out.text, *v); });
            }
            Some(Value::Numbers(v)) => self.numbers(label, v.iter().map(|v| v / scale), &unit),
            Some(Value::Date(v)) => self.date(label, Some(*v)),
            Some(Value::Integer(v)) => self.entry(label, &v.to_string()),
            Some(Value::Integers(v)) => self.entry(label, &v.iter().map(i32::to_string).collect::<Vec<_>>().join(",")),
            Some(Value::Flag(v)) => self.entry(label, if *v { "YES" } else { "NO" }),
            Some(Value::Text(v)) if matches!(block.table.keys[i].kind, Type::OrbitMethod) && v.matches(':').count() == 1 => self.entry(label, &v.replace(": ", ":")),
            Some(Value::Method(v, _)) => self.entry(label, v),
            Some(Value::Texts(v)) if v.is_empty() => return false,
            Some(Value::Texts(v)) if matches!(block.table.keys[i].kind, Type::Units) => {
                let names: Vec<_> = v.iter().map(|u| if u.is_empty() || u == "n/a" { "n/a".into() } else {
                    units::in_messages(u).unwrap_or_else(|| { self.problem = Some(format!("the unit {u} cannot be written")); String::new() })
                }).collect();
                self.entry(label, &format!("[{}]", names.join(",")));
            }
            Some(Value::Texts(v)) => self.entry(label, &v.join(",")),
            Some(Value::Choices(v)) => if v.is_empty() { return false } else { self.entry(label, &v.join(",")) },
            Some(Value::Centers(v)) => if v.is_empty() { return false } else { self.entry(label, &v.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(",")) },
            Some(_) => match block.text(name) { Some(text) => self.entry(label, text), None => return false },
        }
        true
    }

    pub fn user(&mut self, user: Option<&User>, xml: &'static str, text: &'static str) {
        let Some(user) = user else { return };
        self.enter(xml, text);
        self.comments(user.comments());
        for (key, value) in &user.values {
            if self.style.xml { self.element("USER_DEFINED", ["parameter", key], "", |out| out.push_text(value)) } else { self.entry(&format!("USER_DEFINED_{key}"), value) }
        }
        self.exit();
    }
}
/// Orekit writes "null" for a number that is NaN.
pub fn push_value(out: &mut String, v: f64) { if v.is_nan() { out.push_str("null") } else { push_number(out, v) } }

/// All decimals of the seconds without the final zeros, but at least three.
pub fn push_date(out: &mut String, DateTime { date, hour, minute, second }: DateTime) {
    if !(0..10000).contains(&date.year) {
        let _ = write!(out, "{:04}", date.year);
    } else { push_digits(out, date.year as u64, 4); }
    if second.is_nan() { let _ = write!(out, "-{:02}-{:02}T{hour:02}:{minute:02}:NaN", date.month, date.day); return; }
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
