//! Writes orbit ephemeris messages as `KEY = value` text or XML, byte for byte like Orekit's `OemWriter`.
use super::oem::{Covariance, Metadata, Oem};
pub(crate) use super::oem::FORMAT;
use super::Point;
use crate::ccsds::token::Outcome;
use crate::ccsds::write::{push_value, unwritten, Style, Writer};
use crate::ccsds::Times;
use crate::errors::{Error, Orekit};

/// Keys are padded to this width.
pub(crate) const WIDTH: usize = 20;

impl Oem {
    /// Fails if something mandatory is missing, or not allowed in the version of the message. Orekit writes the present
    /// time where a message has no creation date; here that is an error.
    pub fn write<'u>(&self, style: Style, times: impl Into<Times<'u>>) -> Outcome<String> {
        let mut out = Writer::new(style, times);
        self.put(&mut out)?;
        out.finish()
    }

    pub(crate) fn put(&self, out: &mut Writer) -> Outcome {
        let points: usize = self.file.segments.iter().map(|s| s.points.len()).sum();
        out.start(&FORMAT, WIDTH, 1000 * (1 + self.metadata.len()) + 210 * points, &self.header)?;
        for (m, segment) in self.metadata.iter().zip(&self.file.segments) {
            out.mission_time(m.time_system)?;
            if m.undated { return Err(if out.xml() { unwritten("EPOCH") } else { Error::unchecked("state vector without EPOCH") }); }
            out.enter("segment", "");
            write_metadata(out, m);
            out.enter("data", "");
            out.comments(&m.data_comments);
            if segment.derivatives == 0 { return Err(Orekit::MissingVelocity.into()); }
            write_points(out, &segment.points, segment.derivatives)?;
            write_covariances(out, &m.covariances)?;
            out.exit();
            out.exit();
        }
        out.end();
        Ok(())
    }
}

pub(crate) fn write_metadata(out: &mut Writer, m: &Metadata) {
    out.text.push('\n');
    out.enter("metadata", "META");
    out.comments(&m.comments);
    out.entry("OBJECT_NAME", &m.object_name);
    out.entry("OBJECT_ID", &m.object_id);
    out.entry("CENTER_NAME", &m.center);
    out.entry("REF_FRAME", &m.frame);
    out.date("REF_FRAME_EPOCH", m.frame_epoch);
    out.entry("TIME_SYSTEM", m.time_system);
    out.date("START_TIME", Some(m.span[0]));
    out.date("USEABLE_START_TIME", m.useable[0]);
    out.date("USEABLE_STOP_TIME", m.useable[1]);
    out.date("STOP_TIME", Some(m.span[1]));
    out.optional("INTERPOLATION", m.interpolation);
    if m.degree >= 0 { out.entry("INTERPOLATION_DEGREE", &m.degree.to_string()); }
    out.exit();
    out.text.push('\n');
}

/// States with their velocity, and with their acceleration if there are two derivatives.
pub(crate) fn write_points(out: &mut Writer, points: &[Point], derivatives: usize) -> Outcome {
    if out.xml() { return write_states(out, points, derivatives); }
    for p in points {
        out.push_date(p.date);
        for v in p.state[..=derivatives].iter().flatten() {
            out.text.push(' ');
            push_value(&mut out.text, v / 1.0e3);
        }
        out.text.push('\n');
    }
    Ok(())
}

/// A number in XML, where one that is missing cannot be written.
fn number(out: &mut Writer, name: &str, v: f64, unit: &str) -> Outcome {
    if v.is_nan() { return Err(unwritten(name)); }
    out.number(name, v, unit);
    Ok(())
}

const STATE: [([&str; 3], &str); 3] = [(["X", "Y", "Z"], "km"), (["X_DOT", "Y_DOT", "Z_DOT"], "km/s"), (["X_DDOT", "Y_DDOT", "Z_DDOT"], "km/s**2")];

fn write_states(out: &mut Writer, points: &[Point], derivatives: usize) -> Outcome {
    for p in points {
        out.enter("stateVector", "");
        out.date("EPOCH", Some(p.date));
        for ((names, unit), values) in STATE.iter().zip(&p.state[..=derivatives]) { for (name, v) in names.iter().zip(values) { number(out, name, v / 1.0e3, unit)?; } }
        out.exit();
    }
    Ok(())
}

const COORDINATES: [&str; 6] = ["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"];

pub(crate) fn write_covariances(out: &mut Writer, covariances: &[Covariance]) -> Outcome {
    if covariances.is_empty() { return Ok(()); }
    if !out.xml() { out.enter("", "COVARIANCE"); }
    for c in covariances {
        if out.xml() { out.enter("covarianceMatrix", ""); }
        out.date("EPOCH", Some(c.epoch.ok_or_else(|| unwritten("EPOCH"))?));
        out.optional("COV_REF_FRAME", c.frame.as_deref());
        if out.xml() {
            for (i, j) in (0..6).flat_map(|i| (0..=i).map(move |j| (i, j))) {
                let unit = ["km**2", "km**2/s", "km**2/s**2"][i / 3 + j / 3];
                number(out, &format!("C{}_{}", COORDINATES[i], COORDINATES[j]), c.matrix[i][j] / 1.0e6, unit)?;
            }
            out.exit();
            continue;
        }
        for (i, row) in c.matrix.iter().enumerate() {
            for (j, v) in row[..=i].iter().enumerate() {
                if j > 0 { out.text.push(' '); }
                push_value(&mut out.text, v / 1.0e6);
            }
            out.text.push('\n');
        }
    }
    if !out.xml() { out.exit(); }
    Ok(())
}
