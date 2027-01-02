//! Almanacs: rough orbits and clocks of all satellites, in the YUMA and SEM formats.
//!
//! Like Orekit, this takes any text line without a colon in a YUMA file for a comment. An incomplete last entry of a YUMA
//! file (finding F32) and a file without entries are errors, or read as Orekit does with [`Messages::read_yuma`] and [`Messages::read_sem`].
use super::{limited_elements, Broadcast, Calendar, GnssDate, Lines, Message, Messages, System};
use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;

/// As the interface document gives it.
#[allow(clippy::approx_constant)]
pub(super) const PI: f64 = 3.1415926535898;

/// A number as Java's `Double.parseDouble` reads it.
fn real(s: &str) -> Option<f64> { super::rinex::number(s.strip_suffix('D').unwrap_or(s)) }

/// Numbers in the order of a YUMA file, whose names start like this.
const KEYS: [&str; 13] = ["id", "health", "eccentricity", "time", "orbital", "rate", "sqrt", "right", "argument", "mean", "af0", "af1", "week"];

/// An entry without corrections: a, e, i, perigee, node, mean anomaly; rate of the node; clock offset and rate.
fn entry(prn: i32, health: i32, toe: GnssDate, toc: GnssDate, elements: [f64; 6], node_rate: f64, clock: [f64; 2]) -> Result<Broadcast, Error> {
    Ok(Broadcast {
        system: System::Gps, message: Message::Unnamed, prn, issue: 0, toe, toc, sent: GnssDate::NONE, elements: limited_elements(elements)?,
        rates: [0.0, 0.0, node_rate], motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock: [clock[0], clock[1], 0.0], tgd: 0.0,
        delays: [0.0; 2], accuracy: f64::NAN, health: health as f64,
    })
}

const NONE: &str = "an almanac without entries";

fn trimmed(s: &str) -> &str { s.trim_matches(|c: char| c <= ' ') }

impl Messages {
    /// Reads a YUMA almanac; `rollover` is as for [`Messages::rinex`].
    pub fn yuma(text: &str, rollover: Option<i32>) -> Result<Self, Error> { Self::read_yuma(text, rollover, &mut Reading::strict()) }

    /// Reads a YUMA almanac strictly or like Orekit, see [`crate::reading`].
    pub fn read_yuma(text: &str, rollover: Option<i32>, how: &mut Reading) -> Result<Self, Error> {
        let mut out = Self::default();
        let mut fields: Vec<(String, &str)> = Vec::new();
        let (mut last, mut entries) = (0, 0);
        for (i, line) in Lines(text).enumerate() {
            last = i + 1;
            // empty parts at the end do not count
            let mut parts = trimmed(line).trim_end_matches(':').split(':');
            if let (Some(key), Some(value), None) = (parts.next(), parts.next(), parts.next()) {
                fields.push((trimmed(key).to_lowercase(), trimmed(value)));
            }
            if fields.len() < KEYS.len() { continue; }
            match yuma_entry(&fields, rollover, how) {
                Some(entry) => out.broadcasts.push(entry),
                None => match how.left() {
                    Some(why) if !why.is_orekit() => how.later(why),
                    why => return Err(why.unwrap_or_else(|| Error::new(Orekit::NotASupportedYumaAlmanacFile, [Part::File]))),
                }
            }
            (entries, fields) = (entries + 1, Vec::new());
        }
        let what = if !fields.is_empty() { "the file ends within an entry" } else { NONE };
        if !fields.is_empty() || entries == 0 { how.lost(last, what)?; }
        how.unless_later(out)
    }

    /// Reads a SEM almanac.
    pub fn sem(text: &str, rollover: Option<i32>) -> Result<Self, Error> { Self::read_sem(text, rollover, &mut Reading::strict()) }

    /// Reads a SEM almanac strictly or like Orekit, see [`crate::reading`].
    pub fn read_sem(text: &str, rollover: Option<i32>, how: &mut Reading) -> Result<Self, Error> {
        let mut lines = Lines(text);
        // what is missing makes another kind of file, but numbers that cannot be read end the program in Java
        let other = || Error::new(Orekit::NotASupportedSemAlmanacFile, [Part::File]);
        let wrong = || Error::unchecked("a number that cannot be read in a SEM almanac");
        let mut tokens = || -> Result<Vec<&str>, Error> {
            let line = trimmed(lines.next().ok_or_else(other)?);
            Ok(if line.is_empty() { vec![""] } else { line.split([' ', '\t', '\x0b', '\x0c']).filter(|t| !t.is_empty()).collect() })
        };
        let integer = |t: Vec<&str>| t[0].parse::<i32>().map_err(|_| wrong());
        let number = |t: &[&str], i: usize| real(t.get(i).ok_or_else(other)?).ok_or_else(wrong);
        let count = integer(tokens()?)?;
        let date = tokens()?;
        let (week, seconds) = (date[0].parse::<i32>().map_err(|_| wrong())?, number(&date, 1)?);
        let mut out = Self::default();
        for _ in 0..count {
            // an empty line, or the end of the file, which the next one shows
            let _ = tokens();
            let (prn, _number, _accuracy) = (integer(tokens()?)?, integer(tokens()?)?, integer(tokens()?)?);
            let mut three = || { let t = tokens()?; Ok::<_, Error>([number(&t, 0)?, number(&t, 1)?, number(&t, 2)?]) };
            let ([e, i, node_rate], [root, node, perigee], [mean, a0, a1]) = (three()?, three()?, three()?);
            let (health, _configuration) = (integer(tokens()?)?, integer(tokens()?)?);
            // a time outside the week chooses the cycle, but is then brought into the week
            let toe = GnssDate::new(week, seconds, Calendar::Gps, rollover).and_then(|first| GnssDate::new(first.week as i32, limited_time(seconds), Calendar::Gps, rollover));
            match toe.and_then(|toe| entry(prn, health, toe, toe, [root * root, e, PI * (0.30 + i), PI * perigee, PI * node, PI * mean], PI * node_rate, [a0, a1])) {
                Ok(entry) => out.broadcasts.push(entry),
                Err(why) if why.is_orekit() => return Err(why),
                Err(why) => how.later(why),
            }
        }
        if count <= 0 { how.lost(1, NONE)?; }
        how.unless_later(out)
    }
}

fn yuma_entry(fields: &[(String, &str)], rollover: Option<i32>, how: &mut Reading) -> Option<Broadcast> {
    let mut values = [None; KEYS.len()];
    let mut toc = None;
    for (key, value) in fields {
        let k = KEYS.iter().position(|k| key.starts_with(k))?;
        values[k] = Some(if matches!(k, 0 | 1 | 12) { value.parse::<i32>().ok()? as f64 } else { real(value)? });
        // the clock date is set together with the week, so it needs the time to come first
        if k == 12 { toc = Some(how.part(GnssDate::new(values[12]? as i32, limited_time(values[3].unwrap_or(0.0)), Calendar::Gps, rollover))?); }
    }
    let mut all = [0.0; KEYS.len()];
    for (all, v) in all.iter_mut().zip(values) { *all = v?; }
    let [prn, health, e, time, i, node_rate, root, node, perigee, mean, a0, a1, week] = all;
    let toe = how.part(GnssDate::new(week as i32, limited_time(time), Calendar::Gps, rollover))?;
    how.part(entry(prn as i32, health as i32, toe, toc?, [root * root, e, i, perigee, node, mean], node_rate, [a0, a1]))
}

fn limited_time(seconds: f64) -> f64 { super::limited(seconds, 0.0, super::WEEK) }
