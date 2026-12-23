//! Other files with the history of TAI-UTC than `tai-utc.dat`: `UTC-TAI.history`, `LeapSecond.dat` of AGI, and Bulletins A of the IERS.
use super::scales::Model;
use super::{Date, TimeOffset, Utc};
use crate::frames::{bulletin_row, Row};
use crate::math::fast;
use std::collections::BTreeMap;

const MONTHS: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
/// Modified Julian day that all files refer to since 1972.
const REFERENCE: i32 = 41317;
/// Attoseconds a day of a drift of 1 ns/s.
const DRIFT: i64 = 86400 * 1_000_000_000;

fn is_blank(c: char) -> bool { c == ' ' || c == '\t' }

/// A month, which begins with a capital letter and ends with a point or not.
fn month(name: &str) -> Option<i32> { MONTHS.iter().position(|m| *m == name.strip_suffix('.').unwrap_or(name)).map(|m| m as i32 + 1) }

fn whole_seconds(date: Date, seconds: i32) -> Model { (date, REFERENCE, TimeOffset::new(seconds as i64, 0), 0) }

fn digits(text: &str) -> bool { !text.is_empty() && text.bytes().all(|c| c.is_ascii_digit()) }

impl Utc {
    /// Parses `UTC-TAI.history` of the IERS. Only the lines since 1972 count; the drift before is known.
    pub fn parse_history(text: &str) -> Result<Self, String> {
        let mut models: Vec<Model> = Vec::new();
        let (mut year, mut ended) = (None, false);
        for (n, line) in text.lines().enumerate() {
            // before 1972 there are fractions of seconds and drifts
            let Some(seconds) = line.trim_end_matches(is_blank).strip_suffix('s').filter(|l| !l.contains(['+', '('])) else { continue };
            let read = || {
                let (from, to) = seconds.split_once('-')?;
                let (from_year, month, day) = date(from)?;
                let start = Date::new(from_year.or(year)?, month, day)?;
                let (to, offset) = to.strip_prefix(is_blank)?.rsplit_once(is_blank)?;
                let last = to.trim_matches(is_blank).is_empty();
                Some((start, if last { None } else { Some(date(to)?.0.unwrap_or(start.year)) }, Some(offset).filter(|o| digits(o))?.parse().ok()?))
            };
            let (start, next, offset) = read().ok_or_else(|| format!("line {}: cannot read {line}", n + 1))?;
            if ended || models.last().is_some_and(|p| p.0 >= start) { return Err(format!("line {}: the dates are not in order", n + 1)); }
            (year, ended) = (next, next.is_none());
            models.push(whole_seconds(start, offset));
        }
        if models.is_empty() { Err("there are no leap seconds".into()) } else { Self::from_models(&models) }
    }

    /// Parses `LeapSecond.dat` of AGI (Ansys STK).
    pub fn parse_agi(text: &str) -> Result<Self, String> {
        let mut models: Vec<Model> = Vec::new();
        for (n, line) in text.lines().enumerate() {
            let words: Vec<&str> = line.split_whitespace().collect();
            // the number of lines
            if words.len() < 2 { continue; }
            let read = || {
                let [year, month, day, julian, offset, reference, drift] = words[..] else { return None };
                let month = MONTHS.iter().position(|m| m.to_uppercase() == month)? as i32 + 1;
                let date = Date::new(year.parse().ok()?, month, day.parse().ok()?)?;
                let [julian, reference]: [Option<f64>; 2] = [julian, reference].map(|x| x.parse().ok().filter(|x: &f64| x.is_finite()));
                let same_day = (julian?.ceil() as i32).checked_sub(2_400_001)? == date.mjd();
                same_day.then_some((date, fast::rint(reference?) as i32, TimeOffset::parse(offset)?, TimeOffset::parse(drift)?.attos / DRIFT))
            };
            let model = read().ok_or_else(|| format!("line {}: cannot read {line}", n + 1))?;
            if models.last().is_some_and(|p| p.0 >= model.0) { return Err(format!("line {}: the dates are not in order", n + 1)); }
            models.push(model);
        }
        if models.is_empty() { Err("there are no leap seconds".into()) } else { Self::from_models(&models) }
    }

    /// Finds the leap seconds in Bulletins A, given by their texts, as jumps of UT1-UTC between two days. The bulletins must have all days with
    /// leap seconds: what TAI-UTC was before them follows from its first value.
    pub fn parse_bulletins_a<'a>(texts: impl IntoIterator<Item = &'a str>) -> Result<Self, String> {
        let (mut ut1, mut tai) = (BTreeMap::new(), BTreeMap::new());
        for text in texts { bulletin(text, &mut ut1, &mut tai)?; }
        let (&first, &known) = tai.first_key_value().ok_or("there is no bulletin")?;
        let jumps: Vec<i32> = ut1.iter().zip(ut1.iter().skip(1)).filter(|(a, b)| (b.1 - a.1 as &f64).abs() > 0.5).map(|(_, b)| *b.0).collect();
        let mut offset: i32 = known - jumps.iter().take_while(|j| **j <= first).count() as i32;
        let mut models: Vec<Model> = jumps.iter().map(|&j| { offset += 1; whole_seconds(Date::from_mjd(j), offset) }).collect();
        for (&day, &value) in &tai {
            let before = models.iter().rfind(|m| m.0.mjd() < day + 1);
            if before.is_some_and(|m| m.2.seconds != value as i64) { return Err(format!("a leap second before day {day} is missing")); }
        }
        // the drift ends in 1972
        let start = Date { year: 1972, month: 1, day: 1 };
        match models.first() {
            None => models.push(whole_seconds(start, known)),
            Some(m) if m.0.year > 1972 => models.insert(0, (start, start.mjd(), TimeOffset::new(m.2.seconds - 1, 0), 0)),
            _ => {}
        }
        Self::from_models(&models)
    }
}

/// Year, or enough room for it, month and day.
fn date(text: &str) -> Option<(Option<i32>, i32, i32)> {
    let words: Vec<&str> = text.split(is_blank).filter(|w| !w.is_empty()).collect();
    let (year, [name, day]) = match words[..] { [name, day] => (None, [name, day]), [year, name, day] => (Some(year), [name, day]), _ => return None };
    let room = &text[..text.len() - text.trim_start_matches(is_blank).len()];
    if !year.map_or(room.len() > 4 && room[..room.len() - 1].contains("    "), |y| y.len() == 4 && digits(y)) { return None; }
    let day = day.strip_suffix('.').unwrap_or(day);
    Some((year.and_then(|y| y.parse().ok()), month(name)?, Some(day).filter(|d| digits(d))?.parse().ok()?))
}

const RAPID: &str = "COMBINED EARTH ORIENTATION PARAMETERS:";
const FINAL: &str = "IERS Final Values";
const PREDICTIONS: &str = "PREDICTIONS:";
/// Predictions begin with these names of columns.
const COLUMNS: &str = "MJD x(arcsec) y(arcsec) UT1-UTC(sec)";

/// Collects UT1-UTC and TAI-UTC (s) by day from a Bulletin A.
fn bulletin(text: &str, ut1: &mut BTreeMap<i32, f64>, tai: &mut BTreeMap<i32, i32>) -> Result<(), String> {
    let mut lines = text.lines();
    let mut seen = Vec::new();
    while let Some(line) = lines.next() {
        let Some(title) = title(line).filter(|t| !seen.contains(t)) else { continue };
        seen.push(title);
        if title == PREDICTIONS {
            let (day, offset) = lines.find_map(tai_minus_utc).ok_or("TAI-UTC is missing")??;
            tai.insert(day, offset);
            continue;
        }
        let (n, place) = if title == RAPID { (6, 4) } else { (3, 2) };
        let mut started = false;
        let last_line = loop {
            let line = lines.next().ok_or("unexpected end of the file")?;
            let row = if line.starts_with(is_blank) { bulletin_row(line.trim_start_matches(is_blank), true, n)? } else { None };
            let Some(Row { date, mjd, values }) = row else { if started { break line } else { continue } };
            let day = Date::from_mjd(mjd);
            if (day.year % 100, day.month, day.day) != (date[0] % 100, date[1], date[2]) { return Err(format!("day {mjd} has the date {date:?}")); }
            ut1.insert(mjd, values[place]);
            started = true;
        };
        // Orekit would skip that table
        if self::title(last_line).is_some() { return Err("there is no line between two tables".into()); }
    }
    if seen.contains(&RAPID) && seen.contains(&COLUMNS) { Ok(()) } else { Err("a table is missing".into()) }
}

/// The table that a line begins.
fn title(line: &str) -> Option<&'static str> {
    let line = line.trim_matches(' ');
    [RAPID, FINAL, PREDICTIONS].into_iter().find(|t| *t == line).or_else(|| line.split(' ').filter(|w| !w.is_empty()).eq(COLUMNS.split(' ')).then_some(COLUMNS))
}

/// Day and value of a line such as `TAI-UTC(MJD 56541) = 35.0`.
fn tai_minus_utc(line: &str) -> Option<Result<(i32, i32), String>> {
    let rest = Some(line).filter(|l| l.starts_with(is_blank))?.trim_start_matches(is_blank).strip_prefix("TAI-UTC(MJD")?;
    let (day, value) = rest.split_once(')')?;
    let value = value.trim_start_matches(' ').strip_prefix('=')?.trim_matches(is_blank);
    let value = value.split_once('.').filter(|v| v.1.bytes().all(|c| c == b'0')).map_or(value, |v| v.0);
    let day = Some(day.trim_start_matches(is_blank)).filter(|d| d.len() == 5 && digits(d) && day.len() > 5)?.parse().ok()?;
    if !digits(value.strip_prefix(['+', '-']).unwrap_or(value)) { return None; }
    Some(value.parse().map(|v| (day, v)).map_err(|_| format!("cannot read {line}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    const HISTORY: &str = " 1968  Feb.  1 - 1972  Jan.  1     4.213 170 0s +        \"\"\n 1972  Jan.  1 -       Jul.  1    10s\n       Jul.  1 - 1973  Jan.  1    11s\n 1973  Jan.  1.-                  12s\t\n";
    const AGI: &str = "3\n 1972 JAN  1   2441317.5     10.0        41317.  0.0\n 1972 JUL  1   2441499.5     11.0        41317.  0.0\n 1973 JAN  1   2441683.5     12.0        41317.  0.0\n";
    const BULLETIN: &str = "  COMBINED EARTH ORIENTATION PARAMETERS:\n 16 12 31 57753 0 0 0 0 -0.4 0\n 17  1  1 57754 0 0 0 0  0.6 0\n\n PREDICTIONS:\n  TAI-UTC(MJD 57755) = 37.0\n MJD x(arcsec) y(arcsec) UT1-UTC(sec)\n 2017 1 2 57755 0 0 0.6\n\n";

    fn days(utc: &Utc) -> Vec<(i32, i64)> { utc.leaps().iter().filter(|l| l.mjd >= REFERENCE).map(|l| (l.mjd, l.leap.seconds)).collect() }

    #[test]
    fn leap_seconds_of_all_files() {
        let (history, agi) = (Utc::parse_history(HISTORY).unwrap(), Utc::parse_agi(AGI).unwrap());
        assert_eq!((days(&history), history.leaps().len()), (vec![(41317, 0), (41499, 1), (41683, 1)], 16));
        assert_eq!(days(&history), days(&agi));
        assert_eq!(days(&Utc::parse_bulletins_a([BULLETIN]).unwrap()), [(41317, 26), (57754, 1)]);
    }

    #[test]
    fn damage_is_an_error() {
        for (old, new) in [("Jul.  1 - 1973", "Jux.  1 - 1973"), ("       Jul.  1 -", " 1971  Jul.  1 -"), (" 11s", " 11 s"), ("Jan.  1.- ", "Jan. 32.- ")] { assert!(Utc::parse_history(&HISTORY.replace(old, new)).is_err(), "{new}"); }
        for (old, new) in [("2441499.5", "2441498.5"), ("JUL", "Jul"), ("1973 JAN  1   2441683.5", "1972 JAN  1   2441317.5")] { assert!(Utc::parse_agi(&AGI.replace(old, new)).is_err(), "{new}"); }
        for (old, new) in [("= 37", "= 38.5"), ("57753 ", "57752 "), (" PREDICTIONS:", ""), ("0.6 0\n\n", "0.6 0\n")] { assert!(Utc::parse_bulletins_a([BULLETIN.replace(old, new).as_str()]).is_err(), "{new}"); }
        for n in 0..BULLETIN.len() { let _ = Utc::parse_bulletins_a([&BULLETIN[..n]]); }
    }
}
