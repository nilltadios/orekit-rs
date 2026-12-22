//! Writes messages as `KEY = value` text, byte for byte like Orekit's writers.
use super::token::Format;
use super::Header;
use crate::ephemeris::push_number;
use crate::time::{DateTime, Epoch, Scale, Utc};
use std::fmt::Write;

/// Text with keys padded to a width that depends on the kind of message.
pub struct Writer { pub text: String, width: usize }

impl Writer {
    pub fn new(width: usize, room: usize) -> Self { Self { text: String::with_capacity(room), width } }

    /// Orekit writes the present time where a message has no creation date; here that is an error.
    pub fn header(&mut self, format: &Format, h: &Header, utc: &Utc) -> Result<(), String> {
        let created = h.creation_date.ok_or("the message has no CREATION_DATE")?;
        h.check_versions(format)?;
        self.entry(format.version, &format!("{:.1}", (h.version * 10.0).round() / 10.0));
        self.comments(&h.comments);
        self.optional("CLASSIFICATION", h.classification.as_deref());
        self.date("CREATION_DATE", Scale::Utc(utc), Some(created));
        self.entry("ORIGINATOR", h.originator.as_deref().unwrap_or("OREKIT"));
        self.optional("MESSAGE_ID", h.message_id.as_deref());
        self.text.push('\n');
        Ok(())
    }

    pub fn comments(&mut self, lines: &[String]) {
        for line in lines { let _ = writeln!(self.text, "{:<1$}{line}", "COMMENT", self.width + 3); }
    }

    fn key(&mut self, key: &str) { let _ = write!(self.text, "{key:<0$} = ", self.width); }

    pub fn entry(&mut self, key: &str, text: &str) {
        self.key(key);
        self.text.push_str(text);
        self.text.push('\n');
    }

    pub fn optional(&mut self, key: &str, text: Option<&str>) { if let Some(text) = text { self.entry(key, text); } }

    pub fn date(&mut self, key: &str, scale: Scale, date: Option<Epoch>) {
        let Some(date) = date else { return };
        self.key(key);
        push_date(&mut self.text, scale, date);
        self.text.push('\n');
    }
}

/// Orekit writes "null" for a number that is NaN.
pub fn push_value(out: &mut String, v: f64) { if v.is_nan() { out.push_str("null") } else { push_number(out, v) } }

/// All decimals of the seconds without the final zeros, but at least three.
pub fn push_date(out: &mut String, scale: Scale, date: Epoch) {
    let DateTime { date, hour, minute, second } = scale.to_date_time(date);
    let _ = write!(out, "{:04}-{:02}-{:02}T{hour:02}:{minute:02}:{:02}.", date.year, date.month, date.day, second.seconds);
    let (mut digits, mut fraction) = (18, second.attos);
    while digits > 3 && fraction % 10 == 0 { (digits, fraction) = (digits - 1, fraction / 10); }
    let _ = write!(out, "{fraction:0digits$}");
}
