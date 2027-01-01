//! Files with the history of TAI-UTC: `tai-utc.dat`, `UTC-TAI.history`, `LeapSecond.dat` of AGI, and Bulletins A of the IERS.
//!
//! Orekit skips lines that it cannot read, so that a leap second is missing, reads numbers that are not separated, and takes offsets so large that time jumps back.
use super::scales::Model;
use super::{Date, TimeOffset, Utc};
use crate::errors::{Error, Orekit, Part as Of};
use crate::frames::{dated, row};
use crate::gnss::Lines;
use crate::math::fast;
use crate::pattern::{glued, matched, Part, Part::*};
use crate::reading::Reading;
use std::collections::BTreeMap;

const MONTHS: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
const CAPITALS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];
/// Orekit's sign for a year that is not given.
const NONE: &str = "    ";
/// Modified Julian day that all files refer to since 1972.
const REFERENCE: i32 = 41317;
/// Attoseconds a day of a drift of 1 ns/s.
const DRIFT: i64 = 86400 * 1_000_000_000;

fn is_blank(c: char) -> bool { c == ' ' || c == '\t' }

fn whole_seconds(date: Date, seconds: i32) -> Model { (date, REFERENCE, TimeOffset::new(seconds as i64, 0), 0) }

fn digits(text: &str) -> bool { !text.is_empty() && text.bytes().all(|c| c.is_ascii_digit()) }

impl Utc {
    /// Parses `UTC-TAI.history` of the IERS. Only the lines since 1972 count; the drift before is known.
    pub fn parse_history(text: &str) -> Result<Self, Error> { Self::read_history(text, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, which skips lines that it cannot read.
    pub fn read_history(text: &str, how: &mut Reading) -> Result<Self, Error> {
        let from = || [Blanks(0), Year, Blanks(1), Word(&MONTHS), Maybe("."), Blanks(1), Spaced, Maybe("."), Blanks(0), Text("-"), Blanks(1)];
        let ends = || [Blanks(1), Digits(1, usize::MAX), Text("s"), Blanks(0)];
        let to = [Blanks(0), Year, Blanks(1), Word(&MONTHS), Maybe("."), Blanks(1), Spaced, Maybe(".")];
        let (regular, last): (Vec<Part>, Vec<Part>) = (from().into_iter().chain(to).chain(ends()).collect(), from().into_iter().chain(ends()).collect());
        let mut models: Vec<Model> = Vec::new();
        // the last line, once it was there
        let (mut year, mut end) = (NONE, 0);
        for (n, line) in (1..).zip(Lines(text)) {
            let values = matched(&regular, line);
            if values.is_some() && end > 0 { return Err(how.wrong(Error::new(Orekit::UnexpectedDataAfterLineInFile, [end.into(), Of::File, line.into()]))); }
            let Some(values) = values.or_else(|| matched(&last, line)) else {
                // before 1972 there are fractions of seconds and drifts
                if line.trim_end_matches(is_blank).strip_suffix('s').is_some_and(|l| !l.contains(['+', '('])) { how.lost(n, format!("cannot read {line}"))?; }
                continue;
            };
            let from = if values[0] == NONE { year } else { values[0] };
            if values.len() == 4 {
                if end > 0 { how.lost(n, "a line after the last one")?; }
                end = n;
            } else { year = if values[3] == NONE { from } else { values[3] }; }
            let month = MONTHS.iter().position(|m| *m == values[1]).map_or(0, |m| m as i32 + 1);
            let [Ok(from), Ok(day)] = [from, values[2].trim()].map(str::parse::<i32>) else { return Err(how.error(n, line)) };
            let date = Date::new(from, month, day).map_err(|e| how.stop(e))?;
            let offset = values[values.len() - 1].parse::<i32>().map_err(|_| how.error(n, line))?;
            check_order(&models, n, date, how)?;
            models.push(whole_seconds(date, offset));
        }
        if models.is_empty() { Err(nothing()) } else { Self::from_models(&models, how) }
    }

    /// Parses a USNO `tai-utc.dat` file.
    pub fn parse_tai_utc_dat(text: &str) -> Result<Self, Error> { Self::read_tai_utc_dat(text, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, which skips lines that it cannot read.
    pub fn read_tai_utc_dat(text: &str, how: &mut Reading) -> Result<Self, Error> {
        table(text, &[Blanks(0), Whole, Blanks(0), Word(&CAPITALS), Blanks(0), Whole, Blanks(1), Text("=JD"), Blanks(0), Real, Blanks(1), Text("TAI-UTC="), Blanks(0), Real, Blanks(1), Text("S"), Blanks(1),
            Text("+"), Blanks(1), Text("(MJD"), Blanks(1), Text("-"), Blanks(0), Real, Blanks(0), Text(")"), Blanks(1), Text("X"), Blanks(0), Real, Blanks(0), Text("S"), Blanks(0)], how)
    }

    /// Parses `LeapSecond.dat` of AGI (Ansys STK).
    pub fn parse_agi(text: &str) -> Result<Self, Error> { Self::read_agi(text, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, which skips lines that it cannot read.
    pub fn read_agi(text: &str, how: &mut Reading) -> Result<Self, Error> {
        table(text, &[Blanks(0), Whole, Blanks(0), Word(&CAPITALS), Blanks(0), Whole, Blanks(0), Real, Blanks(0), Real, Blanks(0), Real, Blanks(0), Real, Blanks(0)], how)
    }

    /// Finds the leap seconds in Bulletins A, given by their texts, as jumps of UT1-UTC between two days. The bulletins must have all days with
    /// leap seconds: what TAI-UTC was before them follows from its first value.
    pub fn parse_bulletins_a<'a>(texts: impl IntoIterator<Item = &'a str>) -> Result<Self, Error> { Self::read_bulletins_a(texts, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, which skips a table that follows another one without a line between them.
    pub fn read_bulletins_a<'a>(texts: impl IntoIterator<Item = &'a str>, how: &mut Reading) -> Result<Self, Error> {
        let (mut ut1, mut tai) = (BTreeMap::new(), BTreeMap::new());
        for text in texts { bulletin(text, &mut ut1, &mut tai, how)?; }
        let (&first, &known) = tai.first_key_value().ok_or_else(|| Error::unchecked("there is no bulletin"))?;
        let jumps: Vec<i32> = ut1.iter().zip(ut1.iter().skip(1)).filter(|(a, b)| (b.1 - a.1).abs() > 0.5).map(|(_, b)| *b.0).collect();
        let mut offset: i32 = known - jumps.iter().take_while(|j| **j <= first).count() as i32;
        let mut models: Vec<Model> = jumps.iter().map(|&j| { offset += 1; whole_seconds(Date::from_mjd(j), offset) }).collect();
        for (&day, &value) in &tai {
            let before = models.iter().rfind(|m| m.0.mjd() < day + 1);
            if let Some(m) = before.filter(|m| m.2.seconds != value as i64) { return Err(how.stop(Error::new(Orekit::MissingEarthOrientationParametersBetweenDates, [m.0, Date::from_mjd(day + 1)].map(|d| d.to_string().into())))); }
        }
        // the drift ends in 1972
        let start = Date { year: 1972, month: 1, day: 1 };
        match models.first() {
            None => models.push(whole_seconds(start, known)),
            Some(m) if m.0.year > 1972 => models.insert(0, (start, start.mjd(), TimeOffset::new(m.2.seconds - 1, 0), 0)),
            _ => {}
        }
        Self::from_models(&models, how)
    }
}

#[cold]
fn nothing() -> Error { Error::new(Orekit::NoEntriesInIersUtcTaiHistoryFile, [Of::File]) }

/// The date of a line must be after those before.
fn check_order(models: &[Model], line: usize, date: Date, how: &mut Reading) -> Result<(), Error> {
    if models.last().is_some_and(|p| p.0 >= date) { Err(how.wrong(Error::new(Orekit::NonChronologicalDatesInFile, [Of::File, line.into()]))) } else { Ok(()) }
}

/// Reads a table with year, month, day, Julian date, TAI-UTC, reference day and drift.
fn table(text: &str, pattern: &[Part], how: &mut Reading) -> Result<Utc, Error> {
    let mut models: Vec<Model> = Vec::new();
    for (n, line) in (1..).zip(Lines(text)) {
        let wrong = || format!("cannot read {line}");
        let Some(v) = matched(pattern, line) else {
            // a number alone is that of the lines
            if line.split_whitespace().nth(1).is_some() { how.lost(n, wrong())?; }
            continue;
        };
        if glued(&v) { how.lost(n, wrong())?; }
        let month = CAPITALS.iter().position(|m| *m == v[1]).map_or(0, |m| m as i32 + 1);
        let (Ok(year), Ok(day)) = (v[0].parse(), v[2].parse()) else { return Err(how.error(n, line)) };
        let date = Date::new(year, month, day).map_err(|e| how.stop(e))?;
        let [julian, reference] = [v[3], v[5]].map(|x| x.parse::<f64>().unwrap_or(f64::NAN));
        let day = (julian.ceil() as i32).wrapping_sub(2_400_001);
        if day != date.mjd() { return Err(how.wrong(Error::new(Orekit::InconsistentDatesInIersFile, [Of::File, year.into(), month.into(), date.day.into(), day.into()]))); }
        check_order(&models, n, date, how)?;
        let offset = TimeOffset::parse_any(v[4]).map_err(|e| how.wrong(e))?;
        let drift = TimeOffset::parse_any(v[6]).map_err(|e| how.wrong(e))?;
        if offset.seconds.unsigned_abs() > 1 << 32 || !drift.is_finite() || reference.abs() > 1e8 { how.lost(n, wrong())?; }
        models.push((date, fast::rint(reference) as i32, offset, drift.attos / DRIFT));
    }
    if models.is_empty() { Err(nothing()) } else { Utc::from_models(&models, how) }
}

const RAPID: &str = "COMBINED EARTH ORIENTATION PARAMETERS:";
const FINAL: &str = "IERS Final Values";
const PREDICTIONS: &str = "PREDICTIONS:";
/// Predictions begin with these names of columns.
const COLUMNS: &str = "MJD x(arcsec) y(arcsec) UT1-UTC(sec)";

/// Collects UT1-UTC and TAI-UTC (s) by day from a Bulletin A.
fn bulletin(text: &str, ut1: &mut BTreeMap<i32, f64>, tai: &mut BTreeMap<i32, i32>, how: &mut Reading) -> Result<(), Error> {
    let mut lines = (1..).zip(Lines(text));
    let end = || unexpected_end(Lines(text).count());
    let mut seen = Vec::new();
    while let Some((_, line)) = lines.next() {
        let Some(title) = title(line).filter(|t| !seen.contains(t)) else { continue };
        seen.push(title);
        if title == PREDICTIONS {
            let (day, offset) = lines.find_map(|(_, line)| tai_minus_utc(line)).ok_or_else(end)?.map_err(|why| how.stop(Error::unchecked(why)))?;
            tai.insert(day, offset);
            continue;
        }
        let (n, place) = if title == RAPID { (6, 4) } else { (3, 2) };
        let pattern = dated(n);
        let mut started = false;
        let (n, last_line) = loop {
            let (n, line) = lines.next().ok_or_else(end)?;
            let Some((mjd, values)) = row(&pattern, line, n, how)? else { if started { break (n, line) } else { continue } };
            ut1.insert(mjd, values[place]);
            started = true;
        };
        // Orekit skips that table
        if self::title(last_line).is_some_and(|t| !seen.contains(&t)) { how.lost(n, "there is no line between two tables")?; }
    }
    if seen.contains(&RAPID) && seen.contains(&COLUMNS) { Ok(()) } else { Err(Error::new(Orekit::NotASupportedIersDataFile, [Of::File])) }
}

/// The error of a file that ends after this line, too early.
#[cold]
pub(crate) fn unexpected_end(line: usize) -> Error { Error::new(Orekit::UnexpectedEndOfFileAfterLine, [Of::File, line.into()]) }

/// The table that a line begins.
fn title(line: &str) -> Option<&'static str> {
    let line = line.trim_matches(' ');
    let columns = || COLUMNS.split(' ').try_fold(line, |rest, name| rest.trim_start_matches(' ').strip_prefix(name)).is_some_and(str::is_empty);
    [RAPID, FINAL, PREDICTIONS].into_iter().find(|t| *t == line).or_else(|| columns().then_some(COLUMNS))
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
