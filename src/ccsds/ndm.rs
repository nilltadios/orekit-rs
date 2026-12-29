//! Navigation data messages, which hold several other messages in one XML file, and a common type for all messages.
use super::dump::{Columns, Dump, Message};
use super::times::Times;
use crate::reading::Reading;
use super::token::{is_xml, normalized, Kind, Outcome, Token};
use super::write::Writer;
use super::xml::{Event, Reader as Xml};
use super::{Acm, Aem, Apm, Cdm, Defaults, Ocm, Omm, Opm, Tdm};
use crate::ephemeris::Oem;

/// A message of any kind.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // messages are few, and most of what they hold is elsewhere
pub enum File { Opm(Opm), Omm(Omm), Cdm(Cdm), Tdm(Tdm), Aem(Aem), Apm(Apm), Ocm(Ocm), Acm(Acm), Ndm(Ndm), Oem(Oem) }

#[derive(Clone, Debug, Default)]
pub struct Ndm { pub comments: Vec<String>, pub messages: Vec<File> }

/// Names of the root elements, in the order of [`File`].
pub const ROOTS: [&str; 10] = ["opm", "omm", "cdm", "tdm", "aem", "apm", "ocm", "acm", "ndm", "oem"];

impl File {
    /// Reads a message with one of the [`ROOTS`].
    pub fn parse<'u>(root: &str, bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Result<Self, String> { Self::read(root, bytes, times, defaults, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(root: &str, bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults, how: &mut Reading) -> Result<Self, String> {
        let times = times.into();
        match root {
            "opm" => Opm::read(bytes, times, defaults, how).map(Self::Opm),
            "omm" => Omm::read(bytes, times, defaults, how).map(Self::Omm),
            "cdm" => Cdm::read(bytes, times, how).map(Self::Cdm),
            "tdm" => Tdm::read(bytes, times, how).map(Self::Tdm),
            "aem" => Aem::read(bytes, times, how).map(Self::Aem),
            "apm" => Apm::read(bytes, times, how).map(Self::Apm),
            "ocm" => Ocm::read(bytes, times, defaults.mu, how).map(Self::Ocm),
            "acm" => Acm::read(bytes, times, how).map(Self::Acm),
            "ndm" => Ndm::read(bytes, times, defaults, how).map(Self::Ndm),
            "oem" => Oem::read(bytes, times, 1, how).map(Self::Oem),
            _ => Err(format!("unknown kind of message {root}")),
        }
    }

    pub fn message(&self) -> &dyn Message {
        match self {
            Self::Opm(m) => m, Self::Omm(m) => m, Self::Cdm(m) => m, Self::Tdm(m) => m, Self::Aem(m) => m, Self::Apm(m) => m, Self::Ocm(m) => m,
            Self::Acm(m) => m, Self::Ndm(m) => m, Self::Oem(m) => m,
        }
    }

    /// The place of this kind among the [`ROOTS`].
    pub fn kind(&self) -> usize {
        match self {
            Self::Opm(_) => 0, Self::Omm(_) => 1, Self::Cdm(_) => 2, Self::Tdm(_) => 3, Self::Aem(_) => 4, Self::Apm(_) => 5, Self::Ocm(_) => 6, Self::Acm(_) => 7,
            Self::Ndm(_) => 8, Self::Oem(_) => 9,
        }
    }
}

impl Ndm {
    /// Every message in the file is read as if it were alone.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Result<Self, String> { Self::read(bytes, times, defaults, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults, how: &mut Reading) -> Result<Self, String> {
        let times = times.into();
        if bytes.iter().all(|b| *b <= b' ') { return Ok(Self::default()); }
        if !is_xml(bytes) { return Err("a message with several others has to be XML".into()); }
        let text = std::str::from_utf8(bytes).map_err(|_| "not UTF-8")?;
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut xml = Xml::new(text)?;
        let mut ndm = Self::default();
        // the element that has just started, what it says, and the name of the one that has just ended
        let (mut leaf, mut content, mut closed) = (false, String::new(), "");
        // as in Orekit, what the filter makes of a part of one of the messages goes through it once more
        let twice = times.filter.map(|filter| move |t: &Token, read: &mut dyn FnMut(&Token) -> Outcome| filter(t, &mut |t| {
            if t.kind == Kind::Entry && t.name != "COMMENT" && t.content.is_empty() { Ok(()) } else { filter(t, read) }
        }));
        let of_messages = Times { filter: twice.as_ref().map(|f| f as _), ..times };
        loop {
            let (from, line) = (xml.position(), xml.line());
            let mut offer = |t: Token| {
                let mut add = |t: &Token| {
                    match t.name {
                        "ndm" => return Ok(()),
                        "COMMENT" if t.kind != Kind::Entry => return Ok(()),
                        "COMMENT" => {}
                        _ => return if t.kind == Kind::Entry && t.content.is_empty() { Ok(()) } else { Err(format!("line {line}: unexpected {}", t.name)) },
                    }
                    // one that was emptied by the filter is no error
                    if content.is_empty() && t.content.as_ptr() == content.as_ptr() || !ndm.messages.is_empty() { return Err(format!("line {line}: empty comment or comment after a message")); }
                    ndm.comments.push(normalized(t.content));
                    Ok(())
                };
                let t = Token { units: times.units, ..t };
                match times.filter { Some(filter) => filter(&t, &mut add), None => add(&t) }
            };
            match xml.next().map_err(|e| format!("line {}: {e}", xml.line()))? {
                None => return Ok(ndm),
                Some(Event::Text(text)) => if leaf { content += &text; },
                Some(Event::End(name)) => {
                    // as in a single message, Orekit fails at an element that ends right after one of the same name in it
                    if !leaf && closed == name { return Err(format!("line {line}: {name} within {name}")); }
                    closed = name;
                    if std::mem::take(&mut leaf) { offer(Token { content: &content, ..Token::mark(Kind::Entry, name) })?; }
                    offer(Token::mark(Kind::Stop, name))?;
                }
                Some(Event::Start { name, .. }) if name != "ndm" && ROOTS.contains(&name) => {
                    skip(&mut xml)?;
                    (leaf, closed) = (false, name);
                    let one = format!("<?xml version=\"1.0\"?>{}", &text[from..xml.position()]);
                    let mut own = how.another();
                    ndm.messages.push(File::read(name, one.as_bytes(), of_messages, defaults, &mut own).map_err(|e| format!("{name} after line {line}: {e}"))?);
                    how.within(own, line);
                }
                Some(Event::Start { name, .. }) => {
                    offer(Token::mark(Kind::Start, name))?;
                    (leaf, closed) = (true, "");
                    content.clear();
                }
            }
        }
    }
}

/// Goes to the end of the element that has just started.
fn skip(xml: &mut Xml) -> Outcome {
    let mut depth = 1;
    while depth > 0 {
        match xml.next().map_err(|e| format!("line {}: {e}", xml.line()))?.ok_or("unfinished XML document")? { Event::Start { .. } => depth += 1, Event::Text(_) => {} Event::End(_) => depth -= 1 }
    }
    Ok(())
}

impl Message for Ndm {
    /// Only what does not belong to one of the messages.
    fn dump(&self, out: &mut Dump) {
        out.section("ndm");
        out.comments(&self.comments);
    }

    /// Unlike Orekit, this can also write one with a CDM in it.
    fn put(&self, out: &mut Writer) -> Outcome {
        if !out.xml() { return Err("a message with several others has to be XML".into()); }
        out.enter("ndm", "");
        out.comments(&self.comments);
        self.messages.iter().try_for_each(|m| m.message().put(out))?;
        out.exit();
        Ok(())
    }
}

/// Only the header; segments have functions of their own.
impl Message for Oem {
    fn dump(&self, out: &mut Dump) { out.header(&self.header); }

    fn put(&self, out: &mut Writer) -> Outcome { Oem::put(self, out) }

    fn columns(&self, _i: usize) -> Option<Columns<'_>> { None }
}
