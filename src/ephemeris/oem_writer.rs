//! Writes orbit ephemeris messages as `KEY = value` text, byte for byte like Orekit's `OemWriter`.
use super::oem::{Covariance, Metadata, Oem, FORMAT};
use super::Segment;
use crate::ccsds::token::scale;
use crate::ccsds::write::{push_date, push_value, Writer};
use crate::time::{Scale, Utc};

impl Oem {
    /// Fails if something mandatory is missing, or not allowed in the version of the message. Orekit writes the present
    /// time where a message has no creation date; here that is an error.
    pub fn write(&self, utc: &Utc) -> Result<String, String> {
        let points: usize = self.file.segments.iter().map(|s| s.points.len()).sum();
        let mut out = Writer::new(20, 1000 * (1 + self.metadata.len()) + 210 * points);
        out.header(&FORMAT, &self.header, utc)?;
        for (m, segment) in self.metadata.iter().zip(&self.file.segments) {
            let scale = scale(m.time_system, utc);
            write_metadata(&mut out, m, scale);
            write_points(&mut out, segment, scale);
            write_covariances(&mut out, &m.covariances, scale)?;
        }
        Ok(out.text)
    }
}

fn write_metadata(out: &mut Writer, m: &Metadata, scale: Scale) {
    out.text.push_str("\nMETA_START\n");
    out.comments(&m.comments);
    out.entry("OBJECT_NAME", &m.object_name);
    out.entry("OBJECT_ID", &m.object_id);
    out.entry("CENTER_NAME", &m.center);
    out.entry("REF_FRAME", &m.frame);
    out.date("REF_FRAME_EPOCH", scale, m.frame_epoch);
    out.entry("TIME_SYSTEM", m.time_system);
    out.date("START_TIME", scale, Some(m.span[0]));
    out.date("USEABLE_START_TIME", scale, m.useable[0]);
    out.date("USEABLE_STOP_TIME", scale, m.useable[1]);
    out.date("STOP_TIME", scale, Some(m.span[1]));
    out.optional("INTERPOLATION", m.interpolation);
    if m.degree >= 0 { out.entry("INTERPOLATION_DEGREE", &m.degree.to_string()); }
    out.text.push_str("META_STOP\n\n");
    out.comments(&m.data_comments);
}

fn write_points(out: &mut Writer, segment: &Segment, scale: Scale) {
    for p in &segment.points {
        push_date(&mut out.text, scale, p.date);
        for v in p.state[..=segment.derivatives].iter().flatten() {
            out.text.push(' ');
            push_value(&mut out.text, v / 1.0e3);
        }
        out.text.push('\n');
    }
}

fn write_covariances(out: &mut Writer, covariances: &[Covariance], scale: Scale) -> Result<(), String> {
    if covariances.is_empty() { return Ok(()); }
    out.text.push_str("COVARIANCE_START\n");
    for c in covariances {
        out.date("EPOCH", scale, Some(c.epoch.ok_or("a covariance has no EPOCH")?));
        out.optional("COV_REF_FRAME", c.frame.as_deref());
        for (i, row) in c.matrix.iter().enumerate() {
            for (j, v) in row[..=i].iter().enumerate() {
                if j > 0 { out.text.push(' '); }
                push_value(&mut out.text, v / 1.0e6);
            }
            out.text.push('\n');
        }
    }
    out.text.push_str("COVARIANCE_STOP\n");
    Ok(())
}
