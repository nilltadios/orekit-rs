//! Navigation data messages, which hold several other messages in one XML file, and a common type for all messages.
use super::dump::{Columns, Dump, Message};
use super::times::Times;
use super::token::{is_xml, normalized, Outcome};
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
    pub fn parse<'u>(root: &str, bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Result<Self, String> {
        let times = times.into();
        match root {
            "opm" => Opm::parse(bytes, times, defaults).map(Self::Opm),
            "omm" => Omm::parse(bytes, times, defaults).map(Self::Omm),
            "cdm" => Cdm::parse(bytes, times).map(Self::Cdm),
            "tdm" => Tdm::parse(bytes, times).map(Self::Tdm),
            "aem" => Aem::parse(bytes, times).map(Self::Aem),
            "apm" => Apm::parse(bytes, times).map(Self::Apm),
            "ocm" => Ocm::parse(bytes, times, defaults.mu).map(Self::Ocm),
            "acm" => Acm::parse(bytes, times).map(Self::Acm),
            "ndm" => Ndm::parse(bytes, times, defaults).map(Self::Ndm),
            "oem" => Oem::parse(bytes, times, 1).map(Self::Oem),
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
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Result<Self, String> {
        let times = times.into();
        if bytes.iter().all(|b| *b <= b' ') { return Ok(Self::default()); }
        if !is_xml(bytes) { return Err("a message with several others has to be XML".into()); }
        let text = std::str::from_utf8(bytes).map_err(|_| "not UTF-8")?;
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut xml = Xml::new(text)?;
        let mut ndm = Self::default();
        loop {
            let (from, line) = (xml.position(), xml.line());
            match xml.next().map_err(|e| format!("line {}: {e}", xml.line()))? {
                None => return Ok(ndm),
                Some(Event::Start { name: "ndm", .. }) | Some(Event::Text(_)) | Some(Event::End(_)) => {}
                Some(Event::Start { name: "COMMENT", .. }) => {
                    let comment = inside(&mut xml)?.ok_or_else(|| format!("line {line}: a comment with elements"))?;
                    if comment.is_empty() || !ndm.messages.is_empty() { return Err(format!("line {line}: empty comment or comment after a message")); }
                    ndm.comments.push(normalized(&comment));
                }
                Some(Event::Start { name, .. }) => {
                    if !ROOTS.contains(&name) { return Err(format!("line {line}: unexpected {name}")); }
                    inside(&mut xml)?;
                    let one = format!("<?xml version=\"1.0\"?>{}", &text[from..xml.position()]);
                    ndm.messages.push(File::parse(name, one.as_bytes(), times, defaults).map_err(|e| format!("{name} after line {line}: {e}"))?);
                }
            }
        }
    }
}

/// Moves behind the end of the element that has just started; returns its text if there are no elements in it.
fn inside(xml: &mut Xml) -> Outcome<Option<String>> {
    let (mut depth, mut text) = (1, Some(String::new()));
    while depth > 0 {
        match xml.next().map_err(|e| format!("line {}: {e}", xml.line()))?.ok_or("unfinished XML document")? {
            Event::Start { .. } => (depth, text) = (depth + 1, None),
            Event::Text(part) => if let Some(text) = &mut text { *text += &part; },
            Event::End(_) => depth -= 1,
        }
    }
    Ok(text)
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
