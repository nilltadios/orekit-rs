//! A small reader of well-formed XML in UTF-8, enough for CCSDS messages: 1.0, and 1.1 without the characters that mean something else there. Document types that refer to other files or contain declarations are refused.
use crate::errors::Error;
use std::borrow::Cow;
use std::cell::Cell;

const BLANK: [char; 4] = [' ', '\t', '\n', '\r'];

pub enum Event<'a> {
    Start { name: &'a str, attributes: Vec<(&'a str, String)> },
    Text(Cow<'a, str>),
    End(&'a str),
}

pub struct Reader<'a> {
    text: &'a str,
    /// Position of the next byte to read.
    at: usize,
    open: Vec<&'a str>,
    started: bool,
    /// The last tag was of the form `<a/>`.
    closed: bool,
    /// There was a document type.
    typed: bool,
    /// A position before which lines were counted, and its line.
    counted: Cell<(usize, usize)>,
}

/// Orekit gives the texts of Java's reader of XML for these, which are none of its messages.
#[cold]
fn wrong(what: impl Into<Cow<'static, str>>) -> Error { Error::unchecked(what) }

impl<'a> Reader<'a> {
    /// Reads the XML declaration at the start of `text`, if there is one.
    pub fn new(text: &'a str) -> Result<Self, Error> {
        if !text.strip_prefix("<?xml").is_some_and(|t| t.starts_with(BLANK)) { return Ok(Self { text, at: 0, open: Vec::new(), started: false, closed: false, typed: false, counted: Cell::new((0, 1)) }); }
        let end = text.find("?>").ok_or_else(|| wrong("unfinished XML declaration"))?;
        let mut header = Self { text: &text[..end], at: 5, open: Vec::new(), started: false, closed: false, typed: false, counted: Cell::new((0, 1)) };
        let attributes = header.attributes()?;
        let mut names = attributes.iter().map(|a| a.0).peekable();
        let version = names.next() == Some("version");
        names.next_if_eq(&"encoding");
        names.next_if_eq(&"standalone");
        if header.at != end || !version || names.next().is_some() { return Err(wrong("wrong XML declaration")); }
        // these characters are line breaks in 1.1, or not allowed
        let same = || !text.contains(|c| ('\u{7f}'..='\u{9f}').contains(&c) || c == '\u{2028}');
        if attributes[0].1 != "1.0" && !(attributes[0].1 == "1.1" && same()) { return Err(Error::refused(format!("XML {} is not supported", attributes[0].1))); }
        let encoding = attributes.iter().find(|a| a.0 == "encoding").map_or("UTF-8".into(), |a| a.1.to_ascii_uppercase());
        let known = matches!(&*encoding, "UTF-8" | "UTF8") || text.is_ascii() && matches!(&*encoding, "US-ASCII" | "ASCII" | "ISO-8859-1" | "WINDOWS-1252");
        if !known { return Err(Error::refused(format!("the encoding {encoding} is not supported"))); }
        Ok(Self { text, at: end + 2, ..header })
    }

    /// The line of the next byte to read.
    pub fn line(&self) -> usize {
        let (from, line) = self.counted.get();
        // a carriage return ends a line too, if no line feed follows
        let bytes = self.text.as_bytes();
        let line = line + (from..self.at).filter(|&i| bytes[i] == b'\n' || bytes[i] == b'\r' && bytes.get(i + 1) != Some(&b'\n')).count();
        self.counted.set((self.at, line));
        line
    }

    pub fn position(&self) -> usize { self.at }

    /// None at the end of the document.
    pub fn next(&mut self) -> Result<Option<Event<'a>>, Error> {
        if std::mem::take(&mut self.closed) { return Ok(self.open.pop().map(Event::End)); }
        loop {
            let rest = &self.text[self.at..];
            if rest.is_empty() {
                return if self.started && self.open.is_empty() { Ok(None) } else { Err(wrong("unfinished XML document")) };
            }
            if !rest.starts_with('<') {
                let raw = &rest[..rest.find('<').unwrap_or(rest.len())];
                self.at += raw.len();
                if raw.contains("]]>") { return Err(wrong("']]>' outside of a CDATA section")); }
                if !self.open.is_empty() { return Ok(Some(Event::Text(decode(raw)?))); }
                if !raw.trim_ascii().is_empty() { return Err(wrong("text outside of the root element")); }
            } else if rest.starts_with("<!--") {
                let comment = self.take(4, "-->")?;
                if comment.contains("--") || comment.ends_with('-') { return Err(wrong("'--' in a comment")); }
            } else if rest.starts_with("<![CDATA[") {
                let raw = self.take(9, "]]>")?;
                if self.open.is_empty() { return Err(wrong("text outside of the root element")); }
                return Ok(Some(Event::Text(check(raw)?)));
            } else if rest.starts_with("<!DOCTYPE") {
                self.at += 9;
                if self.typed || self.started || !self.blanks() { return Err(wrong("misplaced document type")); }
                self.typed = true;
                self.name()?;
                self.blanks();
                if !self.eat(">") { return Err(Error::refused("document types with declarations are not supported")); }
            } else if rest.starts_with("<?") {
                self.at += 2;
                let (name, rest) = (self.name()?, self.take(0, "?>")?);
                if name.eq_ignore_ascii_case("xml") { return Err(wrong("misplaced XML declaration")); }
                if !rest.is_empty() && !rest.starts_with(BLANK) { return Err(wrong("wrong processing instruction")); }
            } else if rest.starts_with("</") {
                let name = self.take(2, ">")?.trim_ascii_end();
                return if self.open.pop() == Some(name) { Ok(Some(Event::End(name))) } else { Err(wrong(format!("unexpected </{name}>"))) };
            } else {
                return self.start().map(Some);
            }
        }
    }

    /// Skips `skip` bytes, then returns what precedes `end` and moves behind it.
    fn take(&mut self, skip: usize, end: &str) -> Result<&'a str, Error> {
        let from = self.at + skip;
        let n = self.text[from..].find(end).ok_or_else(|| wrong(format!("'{end}' is missing")))?;
        self.at = from + n + end.len();
        Ok(&self.text[from..from + n])
    }

    fn start(&mut self) -> Result<Event<'a>, Error> {
        if self.started && self.open.is_empty() { return Err(wrong("more than one root element")); }
        self.at += 1;
        let name = self.name()?;
        let attributes = self.attributes()?;
        self.closed = self.eat("/");
        if !self.eat(">") { return Err(wrong(format!("unfinished tag <{name}>"))); }
        self.open.push(name);
        self.started = true;
        Ok(Event::Start { name, attributes })
    }

    fn eat(&mut self, what: &str) -> bool {
        let found = self.text[self.at..].starts_with(what);
        if found { self.at += what.len(); }
        found
    }

    fn blanks(&mut self) -> bool {
        let rest = &self.text[self.at..];
        let n = rest.len() - rest.trim_start_matches(BLANK).len();
        self.at += n;
        n > 0
    }

    fn name(&mut self) -> Result<&'a str, Error> {
        let rest = &self.text[self.at..];
        let inside = |c: char| c.is_alphanumeric() || !c.is_ascii() || "_:-.".contains(c);
        let name = &rest[..rest.find(|c| !inside(c)).unwrap_or(rest.len())];
        if name.is_empty() || name.starts_with(|c: char| c.is_ascii_digit() || c == '-' || c == '.') { return Err(wrong("wrong name in a tag")); }
        self.at += name.len();
        Ok(name)
    }

    /// Attributes up to the next character that cannot start one.
    fn attributes(&mut self) -> Result<Vec<(&'a str, String)>, Error> {
        let mut found: Vec<(&str, String)> = Vec::new();
        while self.blanks() && !self.text[self.at..].starts_with(['/', '>']) && self.at < self.text.len() {
            let name = self.name()?;
            self.blanks();
            if !self.eat("=") { return Err(wrong(format!("attribute {name} without value"))); }
            self.blanks();
            let quote = if self.eat("\"") { "\"" } else if self.eat("'") { "'" } else { return Err(wrong(format!("attribute {name} without quotes"))) };
            let value = self.take(0, quote)?;
            if value.contains('<') || found.iter().any(|a| a.0 == name) { return Err(wrong(format!("wrong attribute {name}"))); }
            // line breaks and tabs count as blanks here
            found.push((name, decode(value)?.replace(['\t', '\n'], " ")));
        }
        Ok(found)
    }
}

/// Refuses control characters and turns every line break into `\n`.
fn check(raw: &str) -> Result<Cow<'_, str>, Error> {
    if raw.contains(|c: char| c < ' ' && !matches!(c, '\t' | '\n' | '\r') || matches!(c, '\u{fffe}' | '\u{ffff}')) {
        return Err(wrong("control character"));
    }
    Ok(if raw.contains('\r') { raw.replace("\r\n", "\n").replace('\r', "\n").into() } else { raw.into() })
}

/// The same with character references replaced.
fn decode(raw: &str) -> Result<Cow<'_, str>, Error> {
    let text = check(raw)?;
    if !text.contains('&') { return Ok(text); }
    let mut out = String::with_capacity(text.len());
    let mut rest = &*text;
    while let Some(i) = rest.find('&') {
        out.push_str(&rest[..i]);
        let (name, after) = rest[i + 1..].split_once(';').ok_or_else(|| wrong("unfinished character reference"))?;
        out.push(reference(name).ok_or_else(|| wrong(format!("unknown character &{name};")))?);
        rest = after;
    }
    out.push_str(rest);
    Ok(out.into())
}

fn reference(name: &str) -> Option<char> {
    match name {
        "amp" => Some('&'), "lt" => Some('<'), "gt" => Some('>'), "quot" => Some('"'), "apos" => Some('\''),
        _ => {
            let number = name.strip_prefix('#')?;
            let (digits, radix) = number.strip_prefix('x').map_or((number, 10), |hex| (hex, 16));
            if digits.starts_with('+') { return None; }
            char::from_u32(u32::from_str_radix(digits, radix).ok()?)
                .filter(|&c| (c >= ' ' || matches!(c, '\t' | '\n' | '\r')) && !matches!(c, '\u{fffe}' | '\u{ffff}'))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn events(text: &str) -> Result<String, Error> {
        let text = format!("<?xml version=\"1.0\"?>{text}");
        let mut reader = Reader::new(&text)?;
        let mut out = String::new();
        while let Some(event) = reader.next()? {
            match event {
                Event::Start { name, attributes } => out += &format!("<{name}{attributes:?}>"),
                Event::Text(t) => out += &t,
                Event::End(name) => out += &format!("</{name}>"),
            }
        }
        Ok(out)
    }

    #[test]
    fn reads_well_formed_documents() {
        assert_eq!(events("\n<a x = '1&lt;\t2' ><!-- c --><b/>t&#65;&amp;\r\n<![CDATA[<&]]></a >\n").unwrap(),
            "<a[(\"x\", \"1<  2\")]><b[]></b>tA&\n<&</a>".replace("<  2", "< 2"));
    }

    #[test]
    fn refuses_others() {
        for text in ["", "<a>", "<a></b>", "<a/><b/>", "x<a/>", "<a>&x;</a>", "<a>&#0;</a>", "<a x='1' x='2'/>", "<a x=1/>", "<a x/>", "<1/>",
            "<!DOCTYPE a SYSTEM 'b'><a/>", "<!DOCTYPE a><!DOCTYPE a><a/>", "<!DOCTYPE><a/>", "<a/><!DOCTYPE a>", "<!doctype a><a/>", "<a", "<a x='", "<a>&amp</a>", "<a><!-- -- --></a>", "<a><!-- ---></a>", "<a>]]></a>", "<a><?xml?></a>", "<é", "</a>", "<"] {
            assert!(events(text).is_err(), "{text}");
        }
        let start = |text| Reader::new(text).and_then(|mut r| r.next().map(|_| ()));
        for text in ["<?xml", "<?xml?>", "<?xml version='1.1'?><a>\u{85}</a>", "<?xml version='1.2'?><a/>", "<?xml encoding='UTF-8' version='1.0'?><a/>", "<?xml=?><a/>", "<?a+?><a/>"] { assert!(start(text).is_err(), "{text}"); }
        for text in ["<?xml version='1.0'?><a/>", "<?xml version='1.1'?><a/>", "<?xml-a?><a/>", "<!DOCTYPE b ><a/>", "<?a b?><a/>"] { assert!(start(text).is_ok(), "{text}"); }
    }
}
