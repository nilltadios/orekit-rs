//! Writes orbit ephemeris messages as `KEY = value` text, byte for byte like Orekit's `OemWriter`.
use super::oem::{scale, Covariance, Header, Metadata, Oem};
use super::{push_number, Segment};
use crate::time::{DateTime, Epoch, Scale, Utc};
use std::fmt::Write;

impl Oem {
    /// Fails if something mandatory is missing, or not allowed in the version of the message. Orekit writes the present
    /// time where a message has no creation date; here that is an error.
    pub fn write(&self, utc: &Utc) -> Result<String, String> {
        let points: usize = self.file.segments.iter().map(|s| s.points.len()).sum();
        let mut out = String::with_capacity(1000 * (1 + self.metadata.len()) + 210 * points);
        write_header(&mut out, &self.header, utc)?;
        for (m, segment) in self.metadata.iter().zip(&self.file.segments) {
            let scale = scale(m.time_system, utc);
            write_metadata(&mut out, m, scale);
            write_points(&mut out, segment, scale);
            write_covariances(&mut out, &m.covariances, scale)?;
        }
        Ok(out)
    }
}

fn write_header(out: &mut String, h: &Header, utc: &Utc) -> Result<(), String> {
    let created = h.creation_date.ok_or("the message has no CREATION_DATE")?;
    if h.version < 3.0 && (h.classification.is_some() || h.message_id.is_some()) {
        return Err("CLASSIFICATION and MESSAGE_ID need version 3 of the format".into());
    }
    entry(out, "CCSDS_OEM_VERS", &format!("{:.1}", (h.version * 10.0).round() / 10.0));
    comments(out, &h.comments);
    optional(out, "CLASSIFICATION", h.classification.as_deref());
    date_entry(out, "CREATION_DATE", Scale::Utc(utc), Some(created));
    entry(out, "ORIGINATOR", h.originator.as_deref().unwrap_or("OREKIT"));
    optional(out, "MESSAGE_ID", h.message_id.as_deref());
    out.push('\n');
    Ok(())
}

fn write_metadata(out: &mut String, m: &Metadata, scale: Scale) {
    out.push_str("\nMETA_START\n");
    comments(out, &m.comments);
    entry(out, "OBJECT_NAME", &m.object_name);
    entry(out, "OBJECT_ID", &m.object_id);
    entry(out, "CENTER_NAME", &m.center);
    entry(out, "REF_FRAME", &m.frame);
    date_entry(out, "REF_FRAME_EPOCH", scale, m.frame_epoch);
    entry(out, "TIME_SYSTEM", m.time_system);
    date_entry(out, "START_TIME", scale, Some(m.span[0]));
    date_entry(out, "USEABLE_START_TIME", scale, m.useable[0]);
    date_entry(out, "USEABLE_STOP_TIME", scale, m.useable[1]);
    date_entry(out, "STOP_TIME", scale, Some(m.span[1]));
    optional(out, "INTERPOLATION", m.interpolation);
    if m.degree >= 0 { entry(out, "INTERPOLATION_DEGREE", &m.degree.to_string()); }
    out.push_str("META_STOP\n\n");
    comments(out, &m.data_comments);
}

fn write_points(out: &mut String, segment: &Segment, scale: Scale) {
    for p in &segment.points {
        push_date(out, scale, p.date);
        for v in p.state[..=segment.derivatives].iter().flatten() {
            out.push(' ');
            value(out, v / 1.0e3);
        }
        out.push('\n');
    }
}

fn write_covariances(out: &mut String, covariances: &[Covariance], scale: Scale) -> Result<(), String> {
    if covariances.is_empty() { return Ok(()); }
    out.push_str("COVARIANCE_START\n");
    for c in covariances {
        date_entry(out, "EPOCH", scale, Some(c.epoch.ok_or("a covariance has no EPOCH")?));
        optional(out, "COV_REF_FRAME", c.frame.as_deref());
        for (i, row) in c.matrix.iter().enumerate() {
            for (j, v) in row[..=i].iter().enumerate() {
                if j > 0 { out.push(' '); }
                value(out, v / 1.0e6);
            }
            out.push('\n');
        }
    }
    out.push_str("COVARIANCE_STOP\n");
    Ok(())
}

fn comments(out: &mut String, lines: &[String]) {
    for line in lines { let _ = writeln!(out, "{:<23}{line}", "COMMENT"); }
}

fn entry(out: &mut String, key: &str, text: &str) { let _ = writeln!(out, "{key:<20} = {text}"); }

fn optional(out: &mut String, key: &str, text: Option<&str>) { if let Some(text) = text { entry(out, key, text); } }

fn date_entry(out: &mut String, key: &str, scale: Scale, date: Option<Epoch>) {
    let Some(date) = date else { return };
    let _ = write!(out, "{key:<20} = ");
    push_date(out, scale, date);
    out.push('\n');
}

/// Orekit writes "null" for a number that is NaN.
fn value(out: &mut String, v: f64) { if v.is_nan() { out.push_str("null") } else { push_number(out, v) } }

/// All decimals of the seconds without the final zeros, but at least three.
fn push_date(out: &mut String, scale: Scale, date: Epoch) {
    let DateTime { date, hour, minute, second } = scale.to_date_time(date);
    let _ = write!(out, "{:04}-{:02}-{:02}T{hour:02}:{minute:02}:{:02}.", date.year, date.month, date.day, second.seconds);
    let (mut digits, mut fraction) = (18, second.attos);
    while digits > 3 && fraction % 10 == 0 { (digits, fraction) = (digits - 1, fraction / 10); }
    let _ = write!(out, "{fraction:0digits$}");
}
