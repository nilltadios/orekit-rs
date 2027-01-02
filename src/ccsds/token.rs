//! Splits a message into tokens, from `KEY = value` text or XML, and reads the values in them.
//!
//! The order in which keys are accepted follows Orekit's parsers: a state either takes a token or passes it to the state
//! that was announced as the next one.
use crate::units::{Unit, LARGE};
use super::xml::{Event, Reader as Xml};
use super::times::{Clock, Odd, Reads, Times, Units};
use crate::reading::Reading;
use std::cell::Cell;
use super::Header;
use crate::ephemeris::number;
use std::borrow::Cow;

pub type Outcome<T = ()> = Result<T, String>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind { Start, Stop, Entry, Raw }

/// Part of a message: the start or stop of a section, a key with its value, or a line without key.
#[derive(Clone, Copy, Debug)]
pub struct Token<'a> { pub kind: Kind, pub name: &'a str, pub content: &'a str, pub unit: Option<Unit>, pub units: Units }

/// Comments are only accepted at the start of a section.
#[derive(Clone, Debug, Default)]
pub struct Comments { pub lines: Vec<String>, pub closed: bool }

impl Comments {
    pub fn add(&mut self, t: &Token) -> bool {
        if t.kind != Kind::Entry { return true; }
        if !self.closed { self.lines.push(normalized(t.content)); }
        !self.closed
    }
}

/// A state of a parser; those with a number belong to one kind of message.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum State { Header, Structure, Metadata, Own(u8), Unexpected }

/// What a kind of message is called, and since which versions its header has MESSAGE_ID and CLASSIFICATION.
pub struct Format {
    pub root: &'static str,
    pub version: &'static str,
    pub what: &'static str,
    pub since: [f64; 2],
    /// What follows the header in `KEY = value` text.
    pub then: State,
}

/// What the parsers of all messages have in common.
pub struct Core<'u> {
    pub format: &'static Format,
    pub reads: Reads<'u>,
    how: &'u mut Reading,
    noted: &'u Cell<&'static str>,
    pub xml: bool,
    pub current: State,
    pub next: State,
    pub header: Header,
    comments: Comments,
}

/// A parser of one kind of message, on top of its [`Core`]. The functions return whether they take what they are given.
pub trait Parser<'u> {
    fn core(&mut self) -> &mut Core<'u>;
    /// Called at the end of an XML header.
    fn after_header(&mut self) {}
    fn start_metadata(&mut self) -> Outcome;
    fn end_metadata(&mut self) -> Outcome;
    fn start_data(&mut self) -> Outcome;
    fn end_data(&mut self) -> Outcome;
    fn metadata(&mut self, t: &Token) -> Outcome<bool>;
    /// Offers a token to state `n` of this kind of message.
    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool>;

    fn read(&mut self, bytes: &[u8]) -> Outcome {
        if self.core().xml {
            let text = std::str::from_utf8(bytes).map_err(|_| "not UTF-8")?;
            let mut xml = Xml::new(text.strip_prefix('\u{feff}').unwrap_or(text))?;
            let read = self.read_events(&mut xml);
            return read.map_err(|e| format!("line {}: {e}", xml.line()));
        }
        for (i, line) in String::from_utf8_lossy(bytes).split('\n').flat_map(|l| l.strip_suffix('\r').unwrap_or(l).split('\r')).enumerate() {
            if line.bytes().all(|c| c <= b' ') { continue; }
            let odd = self.core().reads.odd;
            line_token(line, odd).and_then(|t| self.process(&t)).map_err(|e| format!("line {}: {e}: {line}", i + 1))?;
            self.core().note(|| i + 1);
        }
        Ok(())
    }

    fn read_events<'a>(&mut self, xml: &mut Xml<'a>) -> Outcome {
        let root = self.core().format.root;
        let mut content = String::new();
        // name and unit of the element that has just started
        let mut leaf: Option<Option<String>> = None;
        let mut open: Vec<Cow<str>> = Vec::new();
        let mut closed = "";
        while let Some(event) = xml.next()? {
            match event {
                Event::Start { name, attributes } => {
                    let attribute = |key: &str| attributes.iter().find(|a| a.0 == key).map(|a| a.1.as_str());
                    content.clear();
                    let own = self.element(name, &attributes);
                    self.process(&Token::mark(Kind::Start, &own))?;
                    if name == root {
                        let (id, version) = (attribute("id").unwrap_or_default(), attribute("version").unwrap_or_default());
                        self.process(&Token { kind: Kind::Entry, name: id, content: version, unit: None, units: Units::Given })?;
                    }
                    open.push(own);
                    closed = "";
                    leaf = Some(attribute("units").map(str::to_string));
                }
                Event::Text(text) => if leaf.is_some() { content += &text; },
                Event::End(name) => {
                    let own = open.pop().unwrap_or_default();
                    if leaf.is_none() && closed == name { return Err(format!("{name} within {name}")); }
                    closed = name;
                    if let Some(unit) = leaf.take() && name != root {
                        let unit = if let Some(unit) = unit && name != USER_DEFINED { read_unit(&unit, self.core().reads.odd)? } else { None };
                        self.process(&Token { kind: Kind::Entry, name: &own, content: &content, unit, units: Units::Given })?;
                    }
                    self.process(&Token::mark(Kind::Stop, &own))?;
                    self.core().note(|| xml.line());
                }
            }
        }
        Ok(())
    }

    /// Name of the key that an XML element stands for.
    fn element<'a>(&self, name: &'a str, attributes: &[(&str, String)]) -> Cow<'a, str> { user_element(name, attributes) }

    fn process(&mut self, t: &Token) -> Outcome {
        let t = &Token { units: self.core().reads.times.units, ..*t };
        let xml = self.core().xml;
        let Some(filter) = self.core().reads.times.filter else { return self.filtered(t, xml) };
        // a comment that was emptied by the filter is no error
        let empty = t.content.as_ptr();
        filter(t, &mut |t| self.filtered(t, xml && t.content.as_ptr() == empty))
    }

    fn filtered(&mut self, t: &Token, from_xml: bool) -> Outcome {
        if t.kind == Kind::Entry && t.content.is_empty() {
            if t.name != "COMMENT" { return Ok(()); }
            if from_xml { return Err("empty comment".into()); }
        }
        self.pass(t)
    }

    /// Offers a token to one state after the other.
    fn pass(&mut self, t: &Token) -> Outcome {
        for _ in 0..100 {
            let taken = match self.core().current {
                State::Header => self.core().take_header(t)?,
                State::Structure => self.structure(t)?,
                State::Metadata => self.metadata(t)?,
                State::Own(n) => self.own(n, t)?,
                State::Unexpected => return Err(format!("unexpected {}", if t.name.is_empty() { "line" } else { t.name })),
            };
            if taken { return Ok(()); }
            let core = self.core();
            core.current = std::mem::replace(&mut core.next, State::Unexpected);
        }
        Err("no part of the message takes this".into())
    }

    fn structure(&mut self, t: &Token) -> Outcome<bool> {
        let core = self.core();
        if core.xml {
            if t.name == core.format.root { return Ok(true); }
            if core.header.version.is_nan() { return core.take_version(t); }
        }
        match (t.name, t.kind) {
            ("body" | "segment", _) if core.xml => {}
            ("header", Kind::Start) if core.xml => core.next = State::Header,
            ("header", Kind::Stop) if core.xml => { core.check_header()?; self.after_header(); }
            ("metadata", Kind::Start) if core.xml => self.start_metadata()?,
            ("metadata", Kind::Stop) if core.xml => self.end_metadata()?,
            ("data", Kind::Start) if core.xml => self.start_data()?,
            ("data", Kind::Stop) if core.xml => self.end_data()?,
            ("META", Kind::Start) if !core.xml => self.start_metadata()?,
            ("META", Kind::Stop) if !core.xml => self.end_metadata()?,
            ("DATA", Kind::Start) if !core.xml => self.start_data()?,
            ("DATA", Kind::Stop) if !core.xml => self.end_data()?,
            _ => return Ok(false),
        }
        Ok(true)
    }
}

/// The name of an element, or that of the parameter which it gives if this is not part of the standard.
pub fn user_element<'a>(name: &'a str, attributes: &[(&str, String)]) -> Cow<'a, str> {
    if name != USER_DEFINED { return name.into(); }
    let parameter = attributes.iter().find(|a| a.0 == "parameter").map_or("null", |a| &a.1);
    format!("{USER_DEFINED}_{parameter}").into()
}

const USER_DEFINED: &str = "USER_DEFINED";

impl<'u> Core<'u> {
    /// `noted` is used while the message is read.
    pub fn new(bytes: &[u8], format: &'static Format, times: Times<'u>, how: &'u mut Reading, noted: &'u Cell<&'static str>) -> Self {
        let xml = is_xml(bytes);
        let reads = Reads { times, odd: (!how.is_strict()).then_some(noted) };
        Self {
            format, reads, how, noted, xml, current: if xml { State::Structure } else { State::Header }, next: State::Unexpected,
            header: Header { version: f64::NAN, ..Header::default() }, comments: Comments::default(),
        }
    }

    /// Notes what was odd in the token before.
    pub fn note(&mut self, line: impl Fn() -> usize) {
        let what = self.noted.take();
        // it is only noted when reading like Orekit, so that this is no error
        if !what.is_empty() { let _ = self.how.note(line() as u32, what); }
    }

    pub fn finish_header(&mut self) -> Header {
        self.header.comments = std::mem::take(&mut self.comments.lines);
        std::mem::take(&mut self.header)
    }

    fn take_version(&mut self, t: &Token) -> Outcome<bool> {
        if t.kind != Kind::Entry || t.name != self.format.version { return Err(format!("not {}", self.format.what)); }
        self.header.version = read_number(t.content)?;
        Ok(true)
    }

    fn take_header(&mut self, t: &Token) -> Outcome<bool> {
        self.next = if self.xml { State::Structure } else { self.format.then };
        if self.header.version.is_nan() { return self.take_version(t); }
        let value = || Some(t.content.to_string());
        match t.name {
            "COMMENT" => return Ok(self.comments.add(t)),
            "MESSAGE_FOR" if self.format.root != "cdm" => return Ok(false),
            "CLASSIFICATION" | "CREATION_DATE" | "ORIGINATOR" | "MESSAGE_FOR" | "MESSAGE_ID" if t.kind != Kind::Entry => return Ok(true),
            "CLASSIFICATION" => self.header.classification = value(),
            "CREATION_DATE" => self.header.creation_date = Some(Clock::utc(self.reads.times.utc).read(t.content)?),
            "ORIGINATOR" => self.header.originator = value(),
            "MESSAGE_FOR" => self.header.message_for = Some(uppercase(t.content)),
            "MESSAGE_ID" => self.header.message_id = value(),
            _ => return Ok(false),
        }
        self.comments.closed |= t.name != "MESSAGE_ID";
        Ok(true)
    }

    /// Orekit only does this for XML.
    fn check_header(&self) -> Outcome {
        let h = &self.header;
        if h.creation_date.is_none() || h.originator.is_none() { return Err("CREATION_DATE or ORIGINATOR is missing".into()); }
        self.header.check_versions(self.format)
    }
}

impl Header {
    pub(super) fn check_versions(&self, format: &Format) -> Outcome {
        for (name, value, since) in [("MESSAGE_ID", &self.message_id, format.since[0]), ("CLASSIFICATION", &self.classification, format.since[1])] {
            if value.is_some() && self.version < since { return Err(format!("{name} is not allowed in version {} of the format", self.version)); }
        }
        Ok(())
    }
}

impl<'a> Token<'a> { pub(super) fn mark(kind: Kind, name: &'a str) -> Self { Self { kind, name, content: "", unit: None, units: Units::Given } } }

pub fn is_xml(bytes: &[u8]) -> bool { bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes).starts_with(b"<?xml") }

/// Classifies a line that is not blank.
pub fn line_token<'a>(line: &'a str, odd: Odd) -> Outcome<Token<'a>> {
    const BLANK: [char; 2] = [' ', '\t'];
    let raw = Token { kind: Kind::Raw, name: "", content: line, unit: None, units: Units::Given };
    let text = line.trim_matches(BLANK);
    let key = &text[..text.bytes().take_while(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'_').count()];
    if !key.starts_with(|c: char| c.is_ascii_uppercase()) { return Ok(raw); }
    let rest = text[key.len()..].trim_start_matches(BLANK);
    let graphic = |value: &str| value.is_empty() || value.starts_with(|c: char| c.is_ascii_graphic());
    if let Some(value) = rest.strip_prefix('=').map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        let (content, unit) = split_unit(value);
        return Ok(Token { kind: Kind::Entry, name: key, content, unit: unit.map_or(Ok(None), |u| read_unit(u, odd))?, units: Units::Given });
    }
    if let Some(value) = text.strip_prefix("COMMENT").map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        return Ok(Token { kind: Kind::Entry, name: "COMMENT", content: value, unit: None, units: Units::Given });
    }
    if key.len() < text.len() { return Ok(raw); }
    for (suffix, kind) in [("_START", Kind::Start), ("_STOP", Kind::Stop)] {
        if let Some(name) = key.strip_suffix(suffix) && !name.is_empty() { return Ok(Token { kind, name, content: "", unit: None, units: Units::Given }); }
    }
    Ok(raw)
}

/// Separates a unit in brackets from the value before it.
fn split_unit(value: &str) -> (&str, Option<&str>) {
    let found = || {
        let (before, unit) = value.strip_suffix(']')?.rsplit_once('[')?;
        let content = before.trim_end_matches([' ', '\t']);
        let symbol = |c: char| c.is_ascii_alphanumeric() || "-+*×.·/⁄^√⁺⁻µμ⁰¹²³⁴⁵⁶⁷⁸⁹¼½¾⅐⅑⅒⅓⅔⅕⅖⅗⅘⅙⅚⅛⅜⅝⅞%°◦′'″\"#()".contains(c);
        (content.len() < before.len() && !content.is_empty() && unit.chars().all(symbol)).then_some((content, unit))
    };
    found().map_or((value, None), |(content, unit)| (content, Some(unit)))
}

/// None stands for the usual unit of a value.
pub fn read_unit(text: &str, odd: Odd) -> Outcome<Option<Unit>> {
    if text.is_empty() || text == "n/a" { return Ok(None); }
    let mut how = if odd.is_some() { Reading::like_orekit() } else { Reading::strict() };
    let unit = Unit::read(text, &mut how).ok_or_else(|| format!("unknown unit {text}"))?;
    if let Some(odd) = odd && !how.problems().is_empty() { odd.set(LARGE); }
    Ok(Some(unit))
}

pub fn read_number(text: &str) -> Outcome<f64> { number(text).ok_or_else(|| format!("wrong number {text}")) }

/// A number with the unit given in the message, or else the standard one.
pub fn read_value(t: &Token, standard: Unit) -> Outcome<f64> {
    let unit = t.unit.filter(|_| t.units != Units::Standard).unwrap_or(standard);
    if !unit.same_dimension(&standard) || t.units == Units::Strict && !unit.same_scale(&standard) { return Err(format!("wrong unit for {}", t.name)); }
    Ok(read_number(t.content)? * if t.units == Units::Strict { standard.scale } else { unit.scale })
}

/// What Java takes as a blank: unlike `is_ascii_whitespace`, also the vertical tab.
pub fn is_blank(c: char) -> bool { c == ' ' || ('\t'..='\r').contains(&c) }

/// The words of a line, between blanks as in [`is_blank`].
pub fn words(text: &str) -> impl Iterator<Item = &str> {
    let blank = |c: u8| is_blank(c.into());
    let mut rest = text;
    std::iter::from_fn(move || {
        let from = rest.bytes().position(|c| !blank(c))?;
        let to = rest.bytes().skip(from).position(blank).map_or(rest.len(), |n| from + n);
        let word = &rest[from..to];
        rest = &rest[to..];
        Some(word)
    })
}

/// Text with underscores and runs of blanks replaced by single blanks.
pub fn normalized(text: &str) -> String {
    let blank = |c: char| matches!(c, ' ' | '_' | '\t'..='\r');
    text.split(blank).filter(|w| !w.is_empty()).collect::<Vec<_>>().join(" ").trim_matches(|c| c <= ' ').to_string()
}

pub fn uppercase(text: &str) -> String { normalized(text).to_uppercase() }

pub fn frame_text(text: &str) -> String { uppercase(text).replace('-', "").replace(' ', "_") }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn units_after_blanks_and_tabs() {
        assert_eq!(["1.5 \t [km]", "1.5[km]", "1.5 [a b]"].map(split_unit), [("1.5", Some("km")), ("1.5[km]", None), ("1.5 [a b]", None)]);
        // no other blanks count
        assert_eq!(split_unit("1.5\u{3000} [km]"), ("1.5\u{3000}", Some("km")));
    }
}
