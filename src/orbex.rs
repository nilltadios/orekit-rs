//! Orbits, clocks and attitudes of satellites from ORBEX files.
//!
//! Orekit skips records and dates that it cannot read, such as those with a number like `1.0e-5` or a velocity with flags, forgets a velocity without a position and a
//! clock rate without a clock, keeps the last of values given twice, and takes a file that ends early for a whole one. Such files are refused, or read like
//! Orekit with [`Orbex::read`].
//!
//! Orekit takes the names of blocks for regular expressions: like Orekit, a point stands for any character, and names with other special characters are refused.
use crate::errors::{Error, Orekit, Part};
use crate::units::Unit;
use crate::ephemeris::number;
use crate::gnss::sinex::{closes, special};
use crate::gnss::{Lines, SatId};
use crate::math::Rotation;
use crate::reading::{Noted, Reading};
use crate::sp3::Clock;
use crate::time::{Epoch, TimeOffset, Utc};

/// The line cannot be read, or the error is left in the [`Reading`].
type Outcome<T = ()> = Result<T, Noted>;
const WRONG: Noted = Noted;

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
    /// How many buckets Java's table for these has, which decides the order; it never shrinks.
    buckets: u32,
    /// Factors to SI units, in the order of `UNITS`.
    units: [Option<f64>; 4],
}

impl Orbex {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> { Self::read(text, utc, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, utc: &Utc, how: &mut Reading) -> Result<Self, Error> {
        let mut reader = Reader { how, file: Self::default(), utc, date: None, now: Vec::new(), buckets: 16, units: [None; 4] };
        let mut block = None;
        let mut started = false;
        let mut ended = false;
        let mut lines = 0;
        for (i, line) in Lines(text).enumerate() {
            lines = i + 1;
            reader.how.at(i + 1);
            if line.is_empty() || line.starts_with('*') {
                if i < 2 { reader.lose("not the first lines of an ORBEX file").map_err(|_| reader.how.error(i + 1, line))?; }
                continue;
            }
            started |= i == 1;
            let read = match (i, block) {
                (0, _) => reader.first(line),
                (1, _) => line.starts_with("%%").then_some(()).ok_or(WRONG),
                // nor text after the end
                _ if !started || ended => Err(WRONG),
                (_, None) if line.starts_with("%END_ORBEX") => { ended = true; Ok(()) }
                (_, None) => { block = line.strip_prefix('+').map(|b| b.trim_end_matches(' ')).filter(|b| !b.is_empty()); reader.enter(block) }
                (_, Some(name)) if reader.leaves(line, name) => { block = None; Ok(()) }
                (_, Some("FILE/DESCRIPTION")) => reader.describe(line),
                (_, Some("SATELLITE/ID_AND_DESCRIPTION")) => reader.satellite(line),
                (_, Some("EPHEMERIS/DATA")) => reader.data(line),
                _ => Ok(()),
            };
            read.map_err(|_| reader.how.error(i + 1, line))?;
        }
        if !ended { reader.how.lost(lines, "the file has no %END_ORBEX")?; }
        reader.close().map_err(|_| reader.how.error(lines, ""))?;
        Ok(reader.file)
    }

    /// A value from the description of the file.
    pub fn get(&self, name: &str) -> Option<&str> { self.description.iter().find(|d| d.0 == name).map(|d| d.1.as_str()) }
}

impl Reader<'_> {
    /// Notes what gets lost in this line, or stops there.
    fn lose(&mut self, what: &'static str) -> Outcome { self.how.here(what) }

    /// Ends the reading with an error.
    fn fail<T>(&mut self, error: Error) -> Outcome<T> { self.how.fail(error).ok_or(WRONG) }

    fn leaves(&self, line: &str, name: &str) -> bool { if self.how.is_strict() { line.trim_end_matches(' ').strip_prefix('-') == Some(name) } else { closes(line, name) } }

    fn enter(&mut self, block: Option<&str>) -> Outcome {
        let name = block.ok_or(WRONG)?;
        if self.how.is_strict() { return Ok(()); }
        if special(name) { let line = self.how.line(); return self.fail(Error::refused(format!("line {line}: a block name with special characters"))); }
        if name.contains('.') { self.lose("a block name with special characters")?; }
        Ok(())
    }

    fn first(&mut self, line: &str) -> Outcome {
        let rest = line.strip_prefix("%=ORBEX").filter(|r| r.starts_with(blank)).ok_or(WRONG)?.trim_start_matches(blank);
        let end = rest.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(rest.len());
        self.file.version = number(&rest[..end]).ok_or(WRONG)?;
        Ok(())
    }

    fn describe(&mut self, line: &str) -> Outcome {
        let part = |from: usize, to: usize| line.chars().skip(from).take(to - from).collect::<String>().trim_matches(|c| c <= ' ').to_string();
        let name = *NAMES.iter().find(|n| **n == part(1, 20)).ok_or(WRONG)?;
        if line.chars().count() < 21 { return Err(WRONG); }
        let old = self.file.description.iter().position(|d| d.0 == name);
        if old.is_some() || self.date.is_some() { self.lose("a name that is there twice or after the data")?; }
        let value = part(21, 120);
        match name {
            "TIME_SYSTEM" => if let Err(unknown) = clock(self.utc, &value).scale() { return self.fail(unknown); },
            "EPOCH_INTERVAL" => self.file.interval = if value.to_uppercase() == "IRREGULAR" { f64::NAN } else { number(&value).ok_or(WRONG)? },
            "LIST_OF_REC_TYPES" => if value.is_empty() || value.split_whitespace().any(|v| v != "TIME_TAG" && RECORDS.iter().all(|r| r.0 != v)) { let line = self.how.line().into(); return self.fail(Error::new(Orekit::UnexpectedDataAtLineInFile, [line, Part::File])); },
            _ => if let Some(i) = UNITS.iter().position(|u| *u == name) { self.units[i] = Some(unit(&value, self.how).ok_or(WRONG)?); },
        }
        if matches!(name, "CREATION_DATE" | "START_TIME" | "END_TIME") {
            let new = self.described_date(name, &value)?;
            // of several starts and ends, the earliest and the latest count
            let keeps = match name { "START_TIME" => self.file.start.is_some_and(|d| new.chronological() >= d.chronological()), "END_TIME" => self.file.end.is_some_and(|d| new.chronological() <= d.chronological()), _ => false };
            if keeps { return Ok(()); }
        }
        match old { Some(i) => self.file.description[i].1 = value, None => self.file.description.push((name, value)) }
        // the time system can come after dates
        let mut date = |name| self.file.get(name).map(str::to_string).map(|t| self.described_date(name, &t)).transpose();
        let dates = (date("CREATION_DATE")?, date("START_TIME")?, date("END_TIME")?);
        (self.file.created, self.file.start, self.file.end) = dates;
        // read here, as this is there for all three names
        let odd = |name| self.file.get(name).is_some_and(|t| t.contains(':'));
        if ["CREATION_DATE", "START_TIME", "END_TIME"].into_iter().any(odd) { self.lose("a date by the day of the year")?; }
        if [self.file.created, self.file.start, self.file.end].into_iter().flatten().any(|d| d.0.is_nan()) { self.lose("a date that is not a number")?; }
        Ok(())
    }

    fn described_date(&mut self, name: &str, text: &str) -> Outcome<Epoch> {
        let clock = clock(self.utc, self.file.get("TIME_SYSTEM").unwrap_or("UTC"));
        let how = &mut *self.how;
        let mut read = || {
            let text = if name == "CREATION_DATE" { text } else { text.get(..32)? };
            if let [year, day, second] = text.trim_end_matches(':').split(':').collect::<Vec<_>>()[..] { return day_of_year(&clock, year.parse().ok()?, day.parse().ok()?, second.parse().ok()?, how); }
            date(&clock, &text.split_whitespace().collect::<Vec<_>>(), how)
        };
        read().ok_or(WRONG)
    }

    fn satellite(&mut self, line: &str) -> Outcome {
        let (id, rest) = line.strip_prefix(' ').and_then(identifier).ok_or(WRONG)?;
        let description = if rest.is_empty() { "" } else { rest.strip_prefix("    ").ok_or(WRONG)? };
        let id = self.how.part(SatId::parse(id)).ok_or(WRONG)?;
        if self.file.satellites.iter().any(|s| s.id == id) { let line = self.how.line().into(); return self.fail(Error::new(Orekit::DuplicatedSatellite, [id.to_string().into(), line, Part::File])); }
        self.file.satellites.push(Satellite { id, description: description.into(), orbit: Vec::new(), clock: Vec::new(), attitude: Vec::new() });
        Ok(())
    }

    fn data(&mut self, line: &str) -> Outcome {
        if let Some(rest) = line.strip_prefix("##") {
            let words: Vec<&str> = rest.split(blank).filter(|w| !w.is_empty()).collect();
            // Orekit skips other lines, and takes the records after them for the date before
            let digits = words.len() == 7 && rest.starts_with(blank) && words[0].len() == 4 && words.iter().enumerate().all(|(i, w)| w.bytes().all(|c| c.is_ascii_digit() || i == 5 && matches!(c, b'-' | b'.')));
            if !digits { return self.lose("not a date"); }
            let new = date(&clock(self.utc, self.file.get("TIME_SYSTEM").unwrap_or("UTC")), &words[..6], self.how).ok_or(WRONG)?;
            let count: i32 = words[6].parse().map_err(|_| WRONG)?;
            self.close()?;
            self.date = Some((new, count as usize));
            return Ok(());
        }
        if line.starts_with('-') { return Err(WRONG); }
        let Some((kind, counts)) = RECORDS.iter().find(|r| line.strip_prefix(' ').is_some_and(|l| l.starts_with(r.0))) else { return Ok(()) };
        let Some((id, count, words)) = record(line) else { return self.lose("cannot read the record") };
        if words.len() != count { return Err(WRONG); }
        let line = self.how.line().into();
        if !counts.contains(&count) { return self.fail(Error::new(Orekit::OrbexWrongColumns, [line, Part::File, count.into(), (*kind).into()])); }
        let values = words.into_iter().map(number).collect::<Option<Vec<f64>>>().ok_or(WRONG)?;
        let id = self.how.part(SatId::parse(id)).ok_or(WRONG)?;
        let (units, how) = (self.units, &mut *self.how);
        let mut scaled = |i: usize, n: usize| match units[n] { Some(u) => Ok(values[i] * u), None => how.fail(Error::new(Orekit::MissingOrbexUnit, [(*kind).into(), how.line().into(), Part::File])).ok_or(WRONG) };
        let vector = |n, scaled: &mut dyn FnMut(usize, usize) -> Outcome<f64>| Ok::<_, Noted>([scaled(0, n)?, scaled(1, n)?, scaled(2, n)?]);
        let mut new = Now::default();
        match *kind {
            "PCS" => { new.position = Some(vector(0, &mut scaled)?); if values.len() > 3 { new.clock = Some(scaled(3, 2)?); } }
            "VCS" => { new.velocity = Some(vector(1, &mut scaled)?); if values.len() > 3 { new.rate = Some(scaled(3, 3)?); } }
            "POS" => new.position = Some(vector(0, &mut scaled)?),
            "VEL" => new.velocity = Some(vector(1, &mut scaled)?),
            "CLK" => new.clock = Some(scaled(0, 2)?),
            "CRT" => new.rate = Some(scaled(0, 3)?),
            _ => new.attitude = Some([values[0], values[1], values[2], values[3]]),
        }
        if self.now.len() as u32 > self.buckets / 4 * 3 { self.buckets *= 2; }
        let i = self.now.iter().position(|n| n.0 == id).unwrap_or_else(|| { self.now.push((id, Now::default())); self.now.len() - 1 });
        if self.now[i].1.join(new) { self.lose("a value that is there twice")?; }
        Ok(())
    }

    /// Ends what belongs to one date.
    fn close(&mut self) -> Outcome {
        let (date, announced) = self.date.unwrap_or((Epoch::J2000, 0));
        if self.now.len() != announced {
            if self.date.is_none() { return self.how.fail_unchecked("records before the first date").ok_or(WRONG); }
            let text = clock(self.utc, self.file.get("TIME_SYSTEM").unwrap_or("UTC")).scale().map(|s| s.reading(date).text());
            let (line, text) = (self.how.line().into(), self.how.part(text).ok_or(WRONG)?);
            return self.fail(Error::new(Orekit::IncompleteOrbexData, [(announced as i32).into(), text.into(), self.now.len().into(), line, Part::File]));
        }
        // the one to which Java comes first: of those in the same bucket the latest
        let place = |id: &SatId| (id.system as u32 ^ id.prn as u32) & (self.buckets - 1);
        let unknown = self.now.iter().rev().map(|n| n.0).filter(|id| self.file.satellites.iter().all(|s| s.id != *id)).min_by_key(place);
        if let Some(id) = unknown { return self.fail(Error::new(Orekit::InvalidSatelliteId, [id.to_string().into()])); }
        for (id, now) in std::mem::take(&mut self.now) {
            if now.velocity.is_some() && now.position.is_none() || now.rate.is_some() && now.clock.is_none() { self.lose("a rate without its value")?; }
            let s = self.file.satellites.iter_mut().find(|s| s.id == id).ok_or(WRONG)?;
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

fn clock<'a>(utc: &'a Utc, name: &str) -> Clock<'a> { Clock { utc, name: Some(name.into()) } }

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
fn date(clock: &Clock, words: &[&str], how: &mut Reading) -> Option<Epoch> {
    let &[year, month, day, hour, minute, second] = words else { return None };
    let (calendar, second) = ([year.parse().ok()?, month.parse().ok()?, day.parse().ok()?, hour.parse().ok()?, minute.parse().ok()?], number(second)?);
    // without a number for the seconds it is no date at all, but the rest must fit; Orekit cannot convert it from the time of GLONASS
    if second.is_nan() {
        how.part(clock.epoch((calendar, 0.0)))?;
        return if clock.name.as_deref() == Some("GLO") { how.fail(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [second.into(), 0.into(), 86401.into()])) } else { Some(Epoch(TimeOffset::NAN)) };
    }
    how.part(clock.epoch((calendar, second)))
}

/// Year, day in it and second; years before 100 are those from 1951 to 2050. All zero stands for no end.
fn day_of_year(clock: &Clock, year: i32, day: i32, second: i32, how: &mut Reading) -> Option<Epoch> {
    if (year, day, second) == (0, 0, 0) { return Some(Epoch::FUTURE_INFINITY); }
    let year = if (51..100).contains(&year) { 1900 + year } else if year < 100 { 2000 + year } else { year };
    Some(how.part(clock.epoch(([year, 1, 1, 0, 0], 0.0)))?.shifted(86400.0 * (day as f64 - 1.0)).shifted(second as f64))
}

/// Factor to SI units of a unit in words, such as `METERS/SEC`.
fn unit(words: &str, how: &mut Reading) -> Option<f64> {
    let short = PREFIXES.iter().fold(words.to_uppercase(), |text, (name, symbol)| text.replace(name, symbol));
    let short = [("METERS", "m"), ("METER", "m"), ("SECONDS", "s"), ("SECOND", "s"), ("SEC", "s")].iter().fold(short, |text, (name, symbol)| text.replace(name, symbol));
    let unit = Unit::read(&short, how);
    Some(how.part(unit)?.scale)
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

    fn read(text: &str) -> Result<Orbex, Error> { Orbex::parse(text, &Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n")?) }

    #[test]
    fn values_get_their_units() -> Result<(), Error> {
        let file = read(FILE)?;
        let s = &file.satellites[0];
        assert_eq!((s.orbit[0].position, s.orbit[0].velocity, s.clock[0].rate), ([-1500.0, 2000.0, 3000.0], Some([1.0, 2.0, 3.0]), None));
        assert!((s.clock[0].offset - 4.0e-5).abs() < 1e-18 && s.attitude[0].1.q0 == -1.0);
        assert_eq!((s.orbit[0].date.since(file.start.unwrap()), s.description.as_str(), file.interval), (0.5, "BLOCK IIR", 900.0));
        Ok(())
    }

    #[test]
    fn lost_records_are_errors() {
        for (old, new) in [("40.0", "4.0e1"), ("0.500000000000  1", "0.500000000000  2"), (" ATT G02", " ATT G03"), ("%END_ORBEX\n", ""), (" PCS G02     P  M ", " PCS G02     M  P "), ("KILOMETERS", "FEET")] {
            assert!(read(&FILE.replace(old, new)).is_err(), "{new}");
        }
        for n in 0..FILE.len() { let _ = read(&FILE[..n]); }
    }
}
