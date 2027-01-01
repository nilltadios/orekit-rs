//! Orbits, clocks and attitudes of satellites from ORBEX files.
//!
//! Orekit skips records and dates that it cannot read, such as those with a number like `1.0e-5` or a velocity with flags, forgets a velocity without a position and a
//! clock rate without a clock, keeps the last of values given twice, and takes a file that ends early for a whole one. Such files are refused, or read like
//! Orekit with [`Orbex::read`].
//!
//! Orekit takes the names of blocks for regular expressions: like Orekit, a point stands for any character, and names with other special characters are refused.
use crate::units::Unit;
use crate::ephemeris::number;
use crate::gnss::sinex::{closes, special};
use crate::gnss::{Lines, SatId};
use crate::math::Rotation;
use crate::reading::Reading;
use crate::sp3::Clock;
use crate::time::{Epoch, TimeOffset, Utc};

type Outcome<T = ()> = Result<T, String>;

#[derive(Clone, Debug, Default)]
pub struct Orbex {
    pub version: f64,
    /// Names and values of the description of the file.
    pub description: Vec<(&'static str, String)>,
    pub created: Option<Epoch>,
    pub start: Option<Epoch>,
    pub end: Option<Epoch>,
    /// Seconds between dates, NaN if they are not regular, 0 if the file does not say.
    pub interval: f64,
    pub satellites: Vec<Satellite>,
}

#[derive(Clone, Debug)]
pub struct Satellite { pub id: SatId, pub description: String, pub orbit: Vec<State>, pub clock: Vec<Offset>, pub attitude: Vec<(Epoch, Rotation)> }

/// Position (m) and velocity in the frame COORD_SYSTEM.
#[derive(Clone, Copy, Debug)]
pub struct State { pub date: Epoch, pub position: [f64; 3], pub velocity: Option<[f64; 3]> }

/// Clock offset (s) and its rate.
#[derive(Clone, Copy, Debug)]
pub struct Offset { pub date: Epoch, pub offset: f64, pub rate: Option<f64> }

const NAMES: [&str; 18] = ["DESCRIPTION", "CREATED_BY", "CREATION_DATE", "INPUT_DATA", "CONTACT", "TIME_SYSTEM", "START_TIME", "END_TIME", "EPOCH_INTERVAL", "COORD_SYSTEM",
    "FRAME_TYPE", "ORBIT_TYPE", "LIST_OF_REC_TYPES", "ORBIT_XYZ_UNITS", "ORBIT_XYZ_REFERENCE", "ORBIT_VEL_UNITS", "SVCLK_UNITS", "SVCLK_RATE_UNITS"];
/// Names of position, velocity, clock and clock rate units.
const UNITS: [&str; 4] = ["ORBIT_XYZ_UNITS", "ORBIT_VEL_UNITS", "SVCLK_UNITS", "SVCLK_RATE_UNITS"];
/// Kinds of records with the numbers of values that they can have.
const RECORDS: [(&str, &[usize]); 7] = [("PCS", &[3, 4, 7, 8]), ("VCS", &[3, 4, 7, 8]), ("POS", &[3]), ("VEL", &[3]), ("CLK", &[1]), ("CRT", &[1]), ("ATT", &[4])];
const PREFIXES: [(&str, &str); 20] = [("YOTTA", "Y"), ("ZETTA", "Z"), ("EXA", "E"), ("PETA", "P"), ("TERA", "T"), ("GIGA", "G"), ("MEGA", "M"), ("KILO", "k"), ("HECTO", "h"),
    ("DECA", "da"), ("DECI", "d"), ("CENTI", "c"), ("MILLI", "m"), ("MICRO", "µ"), ("NANO", "n"), ("PICO", "p"), ("FEMTO", "f"), ("ATTO", "a"), ("ZEPTO", "z"), ("YOCTO", "y")];

/// What a satellite has at one date: position, velocity, clock, its rate and the four components of its attitude.
#[derive(Clone, Copy, Default)]
struct Now { position: Option<[f64; 3]>, velocity: Option<[f64; 3]>, clock: Option<f64>, rate: Option<f64>, attitude: Option<[f64; 4]> }

struct Reader<'u> {
    how: &'u mut Reading,
    file: Orbex,
    utc: &'u Utc,
    /// The date that is being read and the number of satellites announced for it.
    date: Option<(Epoch, usize)>,
    now: Vec<(SatId, Now)>,
    /// Factors to SI units, in the order of `UNITS`.
    units: [Option<f64>; 4],
}

impl Orbex {
    pub fn parse(text: &str, utc: &Utc) -> Outcome<Self> { Self::read(text, utc, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, utc: &Utc, how: &mut Reading) -> Outcome<Self> {
        let mut reader = Reader { how, file: Self::default(), utc, date: None, now: Vec::new(), units: [None; 4] };
        let mut block = None;
        let mut started = false;
        let mut ended = false;
        for (i, line) in Lines(text).enumerate() {
            reader.how.at(i + 1);
            if line.is_empty() || line.starts_with('*') {
                if i < 2 { reader.lose("not the first lines of an ORBEX file").map_err(|e| format!("line {}: {e}: {line}", i + 1))?; }
                continue;
            }
            started |= i == 1;
            let read = match (i, block) {
                (0, _) => reader.first(line),
                (1, _) => line.starts_with("%%").then_some(()).ok_or_else(|| "not the second line of an ORBEX file".into()),
                _ if !started => Err("not the second line of an ORBEX file".into()),
                _ if ended => Err("text after the end".into()),
                (_, None) if line.starts_with("%END_ORBEX") => { ended = true; Ok(()) }
                (_, None) => { block = line.strip_prefix('+').map(|b| b.trim_end_matches(' ')).filter(|b| !b.is_empty()); reader.enter(block) }
                (_, Some(name)) if reader.leaves(line, name) => { block = None; Ok(()) }
                (_, Some("FILE/DESCRIPTION")) => reader.describe(line),
                (_, Some("SATELLITE/ID_AND_DESCRIPTION")) => reader.satellite(line),
                (_, Some("EPHEMERIS/DATA")) => reader.data(line),
                _ => Ok(()),
            };
            read.map_err(|e| format!("line {}: {e}: {line}", i + 1))?;
        }
        if !ended { reader.lose("the file has no %END_ORBEX")?; }
        reader.close()?;
        Ok(reader.file)
    }

    /// A value from the description of the file.
    pub fn get(&self, name: &str) -> Option<&str> { self.description.iter().find(|d| d.0 == name).map(|d| d.1.as_str()) }
}

impl Reader<'_> {
    /// Notes what gets lost in this line, or stops there.
    fn lose(&mut self, what: &'static str) -> Outcome { self.how.here(what).map_err(|_| what.into()) }

    fn leaves(&self, line: &str, name: &str) -> bool { if self.how.is_strict() { line.trim_end_matches(' ').strip_prefix('-') == Some(name) } else { closes(line, name) } }

    fn enter(&mut self, block: Option<&str>) -> Outcome {
        let name = block.ok_or("a line outside of all blocks")?;
        if self.how.is_strict() { return Ok(()); }
        if special(name) { self.how.refuse(self.how.line(), "a block name with special characters"); return Err("a block name with special characters".into()); }
        if name.contains('.') { self.lose("a block name with special characters")?; }
        Ok(())
    }

    fn first(&mut self, line: &str) -> Outcome {
        let rest = line.strip_prefix("%=ORBEX").filter(|r| r.starts_with(blank)).ok_or("not an ORBEX file")?.trim_start_matches(blank);
        let end = rest.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(rest.len());
        self.file.version = number(&rest[..end]).ok_or("no version")?;
        Ok(())
    }

    fn describe(&mut self, line: &str) -> Outcome {
        let part = |from: usize, to: usize| line.chars().skip(from).take(to - from).collect::<String>().trim_matches(|c| c <= ' ').to_string();
        let name = *NAMES.iter().find(|n| **n == part(1, 20)).ok_or("unknown name")?;
        if line.chars().count() < 21 { return Err("no value".into()); }
        let old = self.file.description.iter().position(|d| d.0 == name);
        if old.is_some() || self.date.is_some() { self.lose("a name that is there twice or after the data")?; }
        let value = part(21, 120);
        match name {
            "TIME_SYSTEM" => self.clock(&value).scale().map(|_| ()).ok_or("unknown time system")?,
            "EPOCH_INTERVAL" => self.file.interval = if value.to_uppercase() == "IRREGULAR" { f64::NAN } else { number(&value).ok_or("not a number")? },
            "LIST_OF_REC_TYPES" => if value.is_empty() || value.split_whitespace().any(|v| v != "TIME_TAG" && RECORDS.iter().all(|r| r.0 != v)) { return Err("unknown kind of record".into()); },
            _ => if let Some(i) = UNITS.iter().position(|u| *u == name) { self.units[i] = Some(unit(&value, self.how).ok_or_else(|| format!("unknown unit{}", self.how.why()))?); },
        }
        if matches!(name, "CREATION_DATE" | "START_TIME" | "END_TIME") {
            let new = self.described_date(name, &value)?;
            // of several starts and ends, the earliest and the latest count
            let keeps = match name { "START_TIME" => self.file.start.is_some_and(|d| new.chronological() >= d.chronological()), "END_TIME" => self.file.end.is_some_and(|d| new.chronological() <= d.chronological()), _ => false };
            if keeps { return Ok(()); }
        }
        match old { Some(i) => self.file.description[i].1 = value, None => self.file.description.push((name, value)) }
        // the time system can come after dates
        let date = |name| self.file.get(name).map(|t| self.described_date(name, t)).transpose();
        let dates = (date("CREATION_DATE")?, date("START_TIME")?, date("END_TIME")?);
        (self.file.created, self.file.start, self.file.end) = dates;
        // read here, as this is there for all three names
        let odd = |name| self.file.get(name).is_some_and(|t| t.contains(':'));
        if ["CREATION_DATE", "START_TIME", "END_TIME"].into_iter().any(odd) { self.lose("a date by the day of the year")?; }
        if [self.file.created, self.file.start, self.file.end].into_iter().flatten().any(|d| d.0.is_nan()) { self.lose("a date that is not a number")?; }
        Ok(())
    }

    fn described_date(&self, name: &str, text: &str) -> Outcome<Epoch> {
        let clock = self.clock(self.file.get("TIME_SYSTEM").unwrap_or("UTC"));
        let read = || {
            let text = if name == "CREATION_DATE" { text } else { text.get(..32)? };
            if let [year, day, second] = text.trim_end_matches(':').split(':').collect::<Vec<_>>()[..] { return day_of_year(&clock, year.parse().ok()?, day.parse().ok()?, second.parse().ok()?); }
            date(&clock, &text.split_whitespace().collect::<Vec<_>>())
        };
        read().ok_or(format!("cannot read {name}"))
    }

    fn clock(&self, name: &str) -> Clock<'_> { Clock { utc: self.utc, name: Some(name.into()), first: None } }

    fn satellite(&mut self, line: &str) -> Outcome {
        let (id, rest) = line.strip_prefix(' ').and_then(identifier).ok_or("not a satellite")?;
        let id = SatId::parse(id).ok_or("not a satellite")?;
        let description = if rest.is_empty() { "" } else { rest.strip_prefix("    ").ok_or("not a satellite")? };
        if self.file.satellites.iter().any(|s| s.id == id) { return Err("a satellite that is there twice".into()); }
        self.file.satellites.push(Satellite { id, description: description.into(), orbit: Vec::new(), clock: Vec::new(), attitude: Vec::new() });
        Ok(())
    }

    fn data(&mut self, line: &str) -> Outcome {
        if let Some(rest) = line.strip_prefix("##") {
            let words: Vec<&str> = rest.split(blank).filter(|w| !w.is_empty()).collect();
            // Orekit skips other lines, and takes the records after them for the date before
            let digits = words.len() == 7 && rest.starts_with(blank) && words[0].len() == 4 && words.iter().enumerate().all(|(i, w)| w.bytes().all(|c| c.is_ascii_digit() || i == 5 && matches!(c, b'-' | b'.')));
            if !digits { return self.lose("not a date"); }
            let count = words[6];
            self.close()?;
            let clock = self.clock(self.file.get("TIME_SYSTEM").unwrap_or("UTC"));
            self.date = Some((date(&clock, &words[..6]).ok_or("not a date")?, count.parse().map_err(|_| "not a date")?));
            return Ok(());
        }
        if line.starts_with('-') { return Err("the end of another block".into()); }
        let Some((kind, counts)) = RECORDS.iter().find(|r| line.strip_prefix(' ').is_some_and(|l| l.starts_with(r.0))) else { return Ok(()) };
        let Some((id, count, words)) = record(line) else { return self.lose("cannot read the record") };
        let id = SatId::parse(id).ok_or("unknown satellite")?;
        let values = words.into_iter().map(number).collect::<Option<Vec<f64>>>().filter(|v| v.len() == count && counts.contains(&count)).ok_or("other values than the record must have")?;
        if self.date.is_none() { return Err("a record without a date".into()); }
        let scaled = |i: usize, n: usize| self.units[n].map(|u| values[i] * u).ok_or_else(|| format!("{} is missing", UNITS[n]));
        let vector = |n| Ok::<_, String>([scaled(0, n)?, scaled(1, n)?, scaled(2, n)?]);
        let mut new = Now::default();
        match *kind {
            "PCS" => { new.position = Some(vector(0)?); if values.len() > 3 { new.clock = Some(scaled(3, 2)?); } }
            "VCS" => { new.velocity = Some(vector(1)?); if values.len() > 3 { new.rate = Some(scaled(3, 3)?); } }
            "POS" => new.position = Some(vector(0)?),
            "VEL" => new.velocity = Some(vector(1)?),
            "CLK" => new.clock = Some(scaled(0, 2)?),
            "CRT" => new.rate = Some(scaled(0, 3)?),
            _ => new.attitude = Some([values[0], values[1], values[2], values[3]]),
        }
        let i = self.now.iter().position(|n| n.0 == id).unwrap_or_else(|| { self.now.push((id, Now::default())); self.now.len() - 1 });
        if self.now[i].1.join(new) { self.lose("a value that is there twice")?; }
        Ok(())
    }

    /// Ends what belongs to one date.
    fn close(&mut self) -> Outcome {
        let (date, announced) = self.date.unwrap_or((Epoch::J2000, 0));
        if self.now.len() != announced { return Err(format!("{} satellites instead of {announced} at the last date", self.now.len())); }
        for (id, now) in std::mem::take(&mut self.now) {
            if now.velocity.is_some() && now.position.is_none() || now.rate.is_some() && now.clock.is_none() { self.lose("a rate without its value")?; }
            let s = self.file.satellites.iter_mut().find(|s| s.id == id).ok_or_else(|| format!("unknown satellite {id}"))?;
            if let Some(position) = now.position { s.orbit.push(State { date, position, velocity: now.velocity }); }
            if let Some(offset) = now.clock { s.clock.push(Offset { date, offset, rate: now.rate }); }
            // the file has the rotation from the satellite to the frame
            if let Some([q0, q1, q2, q3]) = now.attitude { let q = Rotation::normalized(q0, q1, q2, q3); s.attitude.push((date, Rotation { q0: -q.q0, ..q })); }
        }
        self.date = None;
        Ok(())
    }
}

impl Now {
    /// Takes the new values; true if one of them was there already.
    fn join(&mut self, new: Self) -> bool {
        fn put<T>(old: &mut Option<T>, new: Option<T>) -> bool { new.is_some_and(|new| old.replace(new).is_some()) }
        put(&mut self.position, new.position) | put(&mut self.velocity, new.velocity) | put(&mut self.clock, new.clock) | put(&mut self.rate, new.rate)
            | put(&mut self.attitude, new.attitude)
    }
}

fn blank(c: char) -> bool { c == ' ' || c == '\t' }

/// What looks like the name of a satellite, and the text after it.
fn identifier(text: &str) -> Option<(&str, &str)> {
    text.get(..3).filter(|t| t.as_bytes()[0].is_ascii_alphabetic() && t.as_bytes()[1..].iter().all(u8::is_ascii_digit))?;
    Some(text.split_at(3))
}

/// Satellite, number of values and values of a record. None for lines that Orekit does not take for records.
fn record(line: &str) -> Option<(&str, usize, Vec<&str>)> {
    let (id, mut rest) = identifier(line[4..].strip_prefix(blank)?)?;
    if line[1..].starts_with('P') {
        let flags = rest.get(..13)?.bytes().zip(*b"    EP  MP   ").all(|(c, flag)| c == b' ' || c == flag);
        if !flags { return None; }
        rest = &rest[13..];
    }
    let mut words = rest.strip_prefix(blank)?.split(blank).filter(|w| !w.is_empty());
    let count = words.next().filter(|w| w.len() == 1 && w.as_bytes()[0].is_ascii_digit())?.parse().ok()?;
    let values: Vec<&str> = words.collect();
    (!values.is_empty() && values.iter().all(|w| w.bytes().all(|c| c.is_ascii_digit() || c == b'-' || c == b'.'))).then_some((id, count, values))
}

/// Year, month, day, hour, minute and second.
fn date(clock: &Clock, words: &[&str]) -> Option<Epoch> {
    let &[year, month, day, hour, minute, second] = words else { return None };
    let day: i32 = day.parse().ok().filter(|d| *d > 0)?;
    let (calendar, second) = ([year.parse().ok()?, month.parse().ok()?, day, hour.parse().ok()?, minute.parse().ok()?], number(second)?);
    // without a number for the seconds it is no date at all, but the rest must fit; Orekit cannot convert it from the time of GLONASS
    if second.is_nan() { return clock.epoch((calendar, 0.0)).filter(|_| clock.name.as_deref() != Some("GLO")).map(|_| Epoch(TimeOffset::NAN)); }
    clock.epoch((calendar, second))
}

/// Year, day in it and second; years before 100 are those from 1951 to 2050. All zero stands for no end.
fn day_of_year(clock: &Clock, year: i32, day: i32, second: i32) -> Option<Epoch> {
    if (year, day, second) == (0, 0, 0) { return Some(Epoch::FUTURE_INFINITY); }
    let year = if (51..100).contains(&year) { 1900 + year } else if year < 100 { 2000 + year } else { year };
    Some(clock.epoch(([year, 1, 1, 0, 0], 0.0))?.shifted(86400.0 * (day as f64 - 1.0)).shifted(second as f64))
}

/// Factor to SI units of a unit in words, such as `METERS/SEC`.
fn unit(words: &str, how: &mut Reading) -> Option<f64> {
    let short = PREFIXES.iter().fold(words.to_uppercase(), |text, (name, symbol)| text.replace(name, symbol));
    let short = [("METERS", "m"), ("METER", "m"), ("SECONDS", "s"), ("SECOND", "s"), ("SEC", "s")].iter().fold(short, |text, (name, symbol)| text.replace(name, symbol));
    Some(Unit::read(&short, how)?.scale)
}

#[cfg(test)]
mod tests {
    use super::*;

    const FILE: &str = "\
%=ORBEX  0.09
%%
+FILE/DESCRIPTION
 START_TIME          2002 12 29  0  0  0.000000000000  52637
 TIME_SYSTEM         GPS
 EPOCH_INTERVAL      900.0
 ORBIT_XYZ_UNITS     KILOMETERS
 ORBIT_VEL_UNITS     METERS/SEC
 SVCLK_UNITS         MICROSECOND
-FILE/DESCRIPTION
+SATELLITE/ID_AND_DESCRIPTION
 G02    BLOCK IIR
-SATELLITE/ID_AND_DESCRIPTION
+EPHEMERIS/DATA
## 2002 12 29  0  0  0.500000000000  1
 PCS G02     P  M     4       -1.5000  2.0  3.0  40.0
 VEL G02              3  1.0 2.0 3.0
 ATT G02              4  2.0 0.0 0.0 0.0
-EPHEMERIS/DATA
%END_ORBEX
";

    fn read(text: &str) -> Outcome<Orbex> { Orbex::parse(text, &Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n")?) }

    #[test]
    fn values_get_their_units() -> Outcome {
        let file = read(FILE)?;
        let s = &file.satellites[0];
        assert_eq!((s.orbit[0].position, s.orbit[0].velocity, s.clock[0].rate), ([-1500.0, 2000.0, 3000.0], Some([1.0, 2.0, 3.0]), None));
        assert!((s.clock[0].offset - 4.0e-5).abs() < 1e-18 && s.attitude[0].1.q0 == -1.0);
        assert_eq!((s.orbit[0].date.since(file.start.ok_or("no start")?), s.description.as_str(), file.interval), (0.5, "BLOCK IIR", 900.0));
        Ok(())
    }

    #[test]
    fn lost_records_are_errors() {
        for (old, new) in [("40.0", "4.0e1"), ("0.500000000000  1", "0.500000000000  2"), (" ATT G02", " ATT G03"), ("%END_ORBEX\n", ""), (" PCS G02     P  M ", " PCS G02     M  P "), ("KILOMETERS", "FEET")] {
            assert!(read(&FILE.replace(old, new)).is_err(), "{new}");
        }
        for n in 0..FILE.len() { let _ = read(&FILE[..n]); }
    }

    #[test]
    fn months_have_no_day_zero() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let clock = Clock { utc: &utc, name: Some("GPS".into()), first: None };
        let of = |day, second| date(&clock, &["2019", "12", day, "0", "0", second]).is_some();
        assert!(of("1", "0.0") && !of("0", "0.0") && !of("-1", "0.0"));
    }
}
