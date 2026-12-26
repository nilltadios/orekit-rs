//! Almanacs: rough orbits and clocks of all satellites, in the YUMA and SEM formats.
//!
//! Like Orekit, this takes any text line without a colon in a YUMA file for a comment. An incomplete last entry of a YUMA
//! file (finding F32) and a file without entries are errors, or read as Orekit does with [`Messages::read_yuma`] and [`Messages::read_sem`].
use super::{limited_elements, Broadcast, Calendar, GnssDate, Lines, Message, Messages, System};
use crate::reading::Reading;

/// As the interface document gives it.
#[allow(clippy::approx_constant)]
pub(super) const PI: f64 = 3.1415926535898;

/// A number as Java's `Double.parseDouble` reads it.
fn real(s: &str) -> Option<f64> { super::rinex::number(s.strip_suffix('D').unwrap_or(s)) }

/// Numbers in the order of a YUMA file, whose names start like this.
const KEYS: [&str; 13] = ["id", "health", "eccentricity", "time", "orbital", "rate", "sqrt", "right", "argument", "mean", "af0", "af1", "week"];

/// An entry without corrections: a, e, i, perigee, node, mean anomaly; rate of the node; clock offset and rate.
fn entry(prn: i32, health: i32, toe: GnssDate, toc: GnssDate, elements: [f64; 6], node_rate: f64, clock: [f64; 2]) -> Option<Broadcast> {
    Some(Broadcast {
        system: System::Gps, message: Message::Unnamed, prn, issue: 0, toe, toc, sent: GnssDate::NONE, elements: limited_elements(elements)?,
        rates: [0.0, 0.0, node_rate], motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock: [clock[0], clock[1], 0.0], tgd: 0.0,
        delays: [0.0; 2], accuracy: f64::NAN, health: health as f64,
    })
}

const NONE: &str = "an almanac without entries";

fn trimmed(s: &str) -> &str { s.trim_matches(|c: char| c <= ' ') }

impl Messages {
    /// Reads a YUMA almanac; `rollover` is as for [`Messages::rinex`].
    pub fn yuma(text: &str, rollover: Option<i32>) -> Result<Self, String> { Self::read_yuma(text, rollover, &mut Reading::strict()) }

    /// Reads a YUMA almanac strictly or like Orekit, see [`crate::reading`].
    pub fn read_yuma(text: &str, rollover: Option<i32>, how: &mut Reading) -> Result<Self, String> {
        let mut out = Self::default();
        let mut fields: Vec<(String, &str)> = Vec::new();
        let mut last = 0;
        for (i, line) in Lines(text).enumerate() {
            last = i as u32 + 1;
            // empty parts at the end do not count
            let mut parts = trimmed(line).trim_end_matches(':').split(':');
            if let (Some(key), Some(value), None) = (parts.next(), parts.next(), parts.next()) {
                fields.push((trimmed(key).to_lowercase(), trimmed(value)));
            }
            if fields.len() < KEYS.len() { continue; }
            out.broadcasts.push(yuma_entry(&fields, rollover).ok_or_else(|| format!("cannot read the YUMA almanac entry that ends at line {}", i + 1))?);
            fields.clear();
        }
        let what = if !fields.is_empty() { "the file ends within an entry" } else { NONE };
        if (!fields.is_empty() || out.broadcasts.is_empty()) && how.note(last, what).is_err() { return Err("the YUMA almanac ends within an entry, or has none".into()); }
        Ok(out)
    }

    /// Reads a SEM almanac.
    pub fn sem(text: &str, rollover: Option<i32>) -> Result<Self, String> { Self::read_sem(text, rollover, &mut Reading::strict()) }

    /// Reads a SEM almanac strictly or like Orekit, see [`crate::reading`].
    pub fn read_sem(text: &str, rollover: Option<i32>, how: &mut Reading) -> Result<Self, String> {
        let mut lines = Lines(text);
        let mut read = || -> Option<Vec<Broadcast>> {
            let mut tokens = || Some(trimmed(lines.next()?).split([' ', '\t', '\x0b', '\x0c']).filter(|t| !t.is_empty()).collect::<Vec<_>>());
            let count: i32 = tokens()?.first()?.parse().ok()?;
            let date = tokens()?;
            let (week, seconds) = (date.first()?.parse().ok()?, real(date.get(1)?)?);
            // a time outside the week chooses the cycle, but is then brought into the week
            let week = GnssDate::new(week, seconds, Calendar::Gps, rollover)?.week.try_into().ok()?;
            let toe = GnssDate::new(week, limited_time(seconds), Calendar::Gps, rollover)?;
            let mut out = Vec::new();
            for _ in 0..count {
                tokens()?;
                let mut integer = || tokens()?.first()?.parse::<i32>().ok();
                let (prn, _number, _accuracy) = (integer()?, integer()?, integer()?);
                let mut three = || { let t = tokens()?; Some([real(t.first()?)?, real(t.get(1)?)?, real(t.get(2)?)?]) };
                let ([e, i, node_rate], [root, node, perigee], [mean, a0, a1]) = (three()?, three()?, three()?);
                let mut integer = || tokens()?.first()?.parse::<i32>().ok();
                let (health, _configuration) = (integer()?, integer()?);
                out.push(entry(prn, health, toe, toe, [root * root, e, PI * (0.30 + i), PI * perigee, PI * node, PI * mean], PI * node_rate, [a0, a1])?);
            }
            Some(out)
        };
        match read() {
            Some(broadcasts) if !broadcasts.is_empty() || how.note(1, NONE).is_ok() => Ok(Self { broadcasts, ..Self::default() }),
            _ => Err("cannot read the SEM almanac".into()),
        }
    }
}

fn yuma_entry(fields: &[(String, &str)], rollover: Option<i32>) -> Option<Broadcast> {
    let mut values = [None; KEYS.len()];
    let mut toc = None;
    for (key, value) in fields {
        let k = KEYS.iter().position(|k| key.starts_with(k))?;
        values[k] = Some(if matches!(k, 0 | 1 | 12) { value.parse::<i32>().ok()? as f64 } else { real(value)? });
        // the clock date is set together with the week, so it needs the time to come first
        if k == 12 { toc = Some(GnssDate::new(values[12]? as i32, limited_time(values[3].unwrap_or(0.0)), Calendar::Gps, rollover)?); }
    }
    let mut all = [0.0; KEYS.len()];
    for (all, v) in all.iter_mut().zip(values) { *all = v?; }
    let [prn, health, e, time, i, node_rate, root, node, perigee, mean, a0, a1, week] = all;
    let toe = GnssDate::new(week as i32, limited_time(time), Calendar::Gps, rollover)?;
    entry(prn as i32, health as i32, toe, toc?, [root * root, e, i, perigee, node, mean], node_rate, [a0, a1])
}

fn limited_time(seconds: f64) -> f64 { super::limited(seconds, 0.0, super::WEEK) }
