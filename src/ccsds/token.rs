//! Splits a message into tokens, from `KEY = value` text or XML, and reads the values in them.
//!
//! The order in which keys are accepted follows Orekit's parsers: a state either takes a token or passes it to the state
//! that was announced as the next one.
use crate::errors::{Error, Message, Orekit, Own, Part};
use crate::units::{incompatible, Unit, LARGE};
use super::xml::{Event, Reader as Xml};
use super::times::{Clock, Odd, Reads, Times, Units};
use crate::reading::Reading;
use std::cell::Cell;
use super::Header;
use crate::ephemeris::number;
use std::borrow::Cow;

pub type Outcome<T = ()> = Result<T, Error>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind { Start, Stop, Entry, Raw }

/// Part of a message: the start or stop of a section, a key with its value, or a line without key. `unit_name` is how the message writes the unit, and `line` is where the part is in the file.
#[derive(Clone, Copy, Debug)]
pub struct Token<'a> { pub kind: Kind, pub name: &'a str, pub content: &'a str, pub unit: Option<Unit>, pub unit_name: &'a str, pub units: Units, pub line: usize }

/// The errors that say where the message is wrong. Apart from [`Core::take_version`], all others are about the message as a whole, or have no line in Orekit either.
impl Token<'_> {
    /// For a value that cannot be read.
    #[cold]
    pub(crate) fn wrong(&self) -> Error { Error::new(Orekit::UnableToParseElementInFile, [self.name.into(), self.line.into(), Part::File]) }

    /// The same for a line of numbers without a key.
    #[cold]
    pub(crate) fn wrong_line(&self, text: &str) -> Error { Error::new(Orekit::UnableToParseLineInFile, [self.line.into(), Part::File, text.into()]) }

    /// For a part that belongs nowhere.
    #[cold]
    pub(super) fn unexpected(&self) -> Error {
        if self.kind == Kind::Raw { return Error::new(Orekit::UnexpectedDataAtLineInFile, [self.line.into(), Part::File]); }
        Error::new(Orekit::CcsdsUnexpectedKeyword, [self.line.into(), Part::File, self.name.into()])
    }
}

/// What Java says where a value cannot be read is an `IllegalArgumentException` for some of them. Orekit's parsers take that as the sign that a key belongs to another part of the message, and offer it there,
/// so that it ends as an unexpected one.
const ELSEWHERE: &str = "a value that cannot be read";

#[cold]
pub(crate) fn elsewhere() -> Error { Error::unchecked(ELSEWHERE) }

pub(crate) fn is_elsewhere(e: &Error) -> bool {
    use Orekit::*;
    match e.message() {
        Message::Orekit(m) => matches!(m, NonExistentMonth | NonExistentYearMonthDay | NonExistentDayNumberInYear | NonExistentWeekDate | NonExistentDate | NonExistentHmsTime | NonExistentTime | OutOfRangeSecondsNumberDetail),
        Message::Own(Own::Unchecked) => e.parts() == [ELSEWHERE.into()],
        _ => false,
    }
}

/// What Orekit does not expect to happen.
#[cold]
pub(crate) fn internal() -> Error { Error::new(Orekit::InternalError, ["https://forum.orekit.org".into()]) }

/// Whether a part of a message took a key: one with such a value is offered to other parts.
pub(crate) fn offered(taken: Outcome<bool>) -> Outcome<bool> { taken.or_else(|e| if is_elsewhere(&e) { Ok(false) } else { Err(e) }) }

/// The error of a date in a line of numbers, where Orekit does not look for another place, but takes what is no number for an error of the line.
pub(crate) fn in_line(e: Error, t: &Token, text: &str) -> Error { if is_elsewhere(&e) && !e.is_orekit() { t.wrong_line(text) } else { e } }

/// With the line, and the text if there is one, for what is no error of Orekit.
#[cold]
pub(super) fn placed(e: Error, line: usize, text: &str) -> Error {
    let (Message::Own(kind @ (Own::Refused | Own::Unchecked | Own::Damaged)), [before @ .., Part::Text(what)]) = (e.message(), e.parts()) else { return e };
    let what = if text.is_empty() { format!("line {line}: {what}") } else { format!("line {line}: {what}: {text}") };
    Error::with(kind, before.iter().cloned().chain([what.into()]).collect())
}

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
    /// Lines of the file before this message.
    before: usize,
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
        let before = self.core().before;
        if self.core().xml {
            let text = std::str::from_utf8(bytes).map_err(|_| Error::unchecked("not UTF-8"))?;
            let mut xml = Xml::new(text.strip_prefix('\u{feff}').unwrap_or(text))?;
            let read = self.read_events(&mut xml);
            return read.map_err(|e| placed(e, before + xml.line(), ""));
        }
        for (i, line) in String::from_utf8_lossy(bytes).split('\n').flat_map(|l| l.strip_suffix('\r').unwrap_or(l).split('\r')).enumerate() {
            if line.bytes().all(|c| c <= b' ') { continue; }
            let odd = self.core().reads.odd;
            line_token(line, before + i + 1, odd).and_then(|t| self.process(&t)).map_err(|e| placed(e, before + i + 1, line))?;
            self.core().note(|| i + 1);
        }
        Ok(())
    }

    fn read_events<'a>(&mut self, xml: &mut Xml<'a>) -> Outcome {
        let (root, before) = (self.core().format.root, self.core().before);
        // the content of an element, and where its last text ends
        let (mut content, mut content_line) = (String::new(), 0);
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
                    let line = before + xml.line();
                    self.process(&Token::mark(Kind::Start, &own, line))?;
                    if name == root {
                        let (id, version) = (attribute("id").unwrap_or_default(), attribute("version").unwrap_or_default());
                        self.process(&Token { kind: Kind::Entry, content: version, ..Token::mark(Kind::Start, id, line) })?;
                    }
                    open.push(own);
                    closed = "";
                    leaf = Some(attribute("units").map(str::to_string));
                }
                Event::Text(text) => if leaf.is_some() && !text.is_empty() {
                    content += &text;
                    content_line = xml.line();
                },
                Event::End(name) => {
                    let own = open.pop().unwrap_or_default();
                    if leaf.is_none() && closed == name { return Err(Error::unchecked(format!("{name} within {name}"))); }
                    closed = name;
                    let line = before + if leaf.is_none() || content.is_empty() { xml.line() } else { content_line };
                    if let Some(unit) = leaf.take() && name != root {
                        let unit_name = unit.filter(|_| name != USER_DEFINED).unwrap_or_default();
                        let unit = read_unit(&unit_name, self.core().reads.odd)?;
                        self.process(&Token { content: &content, unit, unit_name: &unit_name, ..Token::mark(Kind::Entry, &own, line) })?;
                    }
                    self.process(&Token::mark(Kind::Stop, &own, line))?;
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
            if from_xml { return Err(Error::unchecked("empty comment")); }
        }
        self.pass(t)
    }

    /// Offers a token to one state after the other.
    fn pass(&mut self, t: &Token) -> Outcome {
        for _ in 0..100 {
            let taken = match self.core().current {
                State::Header => self.core().take_header(t)?,
                State::Structure => offered(self.structure(t))?,
                State::Metadata => self.metadata(t)?,
                State::Own(n) => self.own(n, t)?,
                State::Unexpected => return Err(t.unexpected()),
            };
            if taken { return Ok(()); }
            let core = self.core();
            core.current = std::mem::replace(&mut core.next, State::Unexpected);
        }
        Err(internal())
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
            format, reads, before: how.before(), how, noted, xml, current: if xml { State::Structure } else { State::Header }, next: State::Unexpected,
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
        if t.kind != Kind::Entry || t.name != self.format.version { return Err(Error::new(Orekit::UnsupportedFileFormat, [Part::File])); }
        self.header.version = read_number(t, t.content)?;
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
            "CREATION_DATE" => match Clock::utc(self.reads.times.utc).read(t.content) {
                Ok(date) => self.header.creation_date = Some(date),
                Err(e) => return if is_elsewhere(&e) { Ok(false) } else { Err(e) },
            },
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
        if h.creation_date.is_none() { return Err(missing("CREATION_DATE")); }
        if h.originator.is_none() { return Err(missing("ORIGINATOR")); }
        self.header.check_versions(self.format)
    }
}

impl Header {
    pub(super) fn check_versions(&self, format: &Format) -> Outcome {
        for (name, value, since) in [("MESSAGE_ID", &self.message_id, format.since[0]), ("CLASSIFICATION", &self.classification, format.since[1])] {
            if value.is_some() && self.version < since { return Err(Error::new(Orekit::CcsdsKeywordNotAllowedInVersion, [name.into(), self.version.into()])); }
        }
        Ok(())
    }
}

/// For a key without which a part of the message means nothing.
#[cold]
pub(crate) fn missing(key: &str) -> Error { Error::new(Orekit::UninitializedValueForKey, [key.into()]) }

impl<'a> Token<'a> { pub(super) fn mark(kind: Kind, name: &'a str, line: usize) -> Self { Self { kind, name, content: "", unit: None, unit_name: "", units: Units::Given, line } } }

/// Orekit takes a file of less than 24 bytes for text in any case.
pub fn is_xml(bytes: &[u8]) -> bool { bytes.len() >= 24 && bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes).starts_with(b"<?xml") }

/// Classifies a line that is not blank; `number` is its number.
pub fn line_token<'a>(line: &'a str, number: usize, odd: Odd) -> Outcome<Token<'a>> {
    const BLANK: [char; 2] = [' ', '\t'];
    let raw = Token { content: line, ..Token::mark(Kind::Raw, "", number) };
    let text = line.trim_matches(BLANK);
    let key = &text[..text.bytes().take_while(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'_').count()];
    if !key.starts_with(|c: char| c.is_ascii_uppercase()) { return Ok(raw); }
    let rest = text[key.len()..].trim_start_matches(BLANK);
    let graphic = |value: &str| value.is_empty() || value.starts_with(|c: char| c.is_ascii_graphic());
    if let Some(value) = rest.strip_prefix('=').map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        let (content, unit) = split_unit(value);
        let unit_name = unit.unwrap_or_default();
        return Ok(Token { content, unit: read_unit(unit_name, odd)?, unit_name, ..Token::mark(Kind::Entry, key, number) });
    }
    if let Some(value) = text.strip_prefix("COMMENT").map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        return Ok(Token { content: value, ..Token::mark(Kind::Entry, "COMMENT", number) });
    }
    if key.len() < text.len() { return Ok(raw); }
    for (suffix, kind) in [("_START", Kind::Start), ("_STOP", Kind::Stop)] {
        if let Some(name) = key.strip_suffix(suffix) && !name.is_empty() { return Ok(Token::mark(kind, name, number)); }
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
    let unit = Unit::read(text, &mut how)?;
    if let Some(odd) = odd && !how.problems().is_empty() { odd.set(LARGE); }
    Ok(Some(unit))
}

/// A number of a line of them.
pub(crate) fn plain_number(text: &str) -> Outcome<f64> { number(text).ok_or_else(elsewhere) }

/// A number that is, or is part of, the value of a token.
pub fn read_number(t: &Token, text: &str) -> Outcome<f64> { number(text).ok_or_else(|| t.wrong()) }

/// A number with the unit given in the message, or else the standard one with this name.
pub fn read_value(t: &Token, standard: Unit, name: &str) -> Outcome<f64> {
    let scale = read_scale(t, standard, name)?;
    Ok(read_number(t, t.content)? * scale)
}

/// The scale of the unit given in the message, or else that of the standard one.
pub fn read_scale(t: &Token, standard: Unit, name: &str) -> Outcome<f64> {
    let unit = t.unit.filter(|_| t.units != Units::Standard).unwrap_or(standard);
    if !unit.same_dimension(&standard) || t.units == Units::Strict && !unit.same_scale(&standard) { return Err(incompatible(t.unit_name, name)); }
    Ok(if t.units == Units::Strict { standard.scale } else { unit.scale })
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
