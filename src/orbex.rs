//! Orbits, clocks and attitudes of satellites from ORBEX files.
//!
//! Orekit skips records that it cannot read, such as those with a number like `1.0e-5` or a velocity with flags, forgets a velocity without a position and a
//! clock rate without a clock, and takes a file that ends early for a whole one. Here all these are errors.
use crate::units::Unit;
use crate::ephemeris::number;
use crate::gnss::SatId;
use crate::math::Rotation;
use crate::sp3::Clock;
use crate::time::{Epoch, Utc};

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
    file: Orbex,
    utc: &'u Utc,
    /// The date that is being read and the number of satellites announced for it.
    date: Option<(Epoch, usize)>,
    now: Vec<(SatId, Now)>,
    /// Factors to SI units, in the order of `UNITS`.
    units: [Option<f64>; 4],
}

impl Orbex {
    pub fn parse(text: &str, utc: &Utc) -> Outcome<Self> {
        let mut reader = Reader { file: Self::default(), utc, date: None, now: Vec::new(), units: [None; 4] };
        let mut block = None;
        let mut ended = false;
        for (i, line) in text.lines().enumerate() {
            if i > 1 && (line.is_empty() || line.starts_with('*')) { continue; }
            let read = match (i, block) {
                (0, _) => reader.first(line),
                (1, _) => line.starts_with("%%").then_some(()).ok_or_else(|| "not the second line of an ORBEX file".into()),
                _ if ended => Err("text after the end".into()),
                (_, None) if line.starts_with("%END_ORBEX") => { ended = true; Ok(()) }
                (_, None) => { block = line.strip_prefix('+').map(|b| b.trim_end_matches(' ')).filter(|b| !b.is_empty()); block.map(|_| ()).ok_or_else(|| "a line outside of all blocks".into()) }
                (_, Some(name)) if line.strip_prefix('-').is_some_and(|b| b.trim_end_matches(' ') == name) => { block = None; Ok(()) }
                (_, Some("FILE/DESCRIPTION")) => reader.describe(line),
                (_, Some("SATELLITE/ID_AND_DESCRIPTION")) => reader.satellite(line),
                (_, Some("EPHEMERIS/DATA")) => reader.data(line),
                _ => Ok(()),
            };
            read.map_err(|e| format!("line {}: {e}: {line}", i + 1))?;
        }
        if !ended { return Err("the file has no %END_ORBEX".into()); }
        reader.close()?;
        Ok(reader.file)
    }

    /// A value from the description of the file.
    pub fn get(&self, name: &str) -> Option<&str> { self.description.iter().find(|d| d.0 == name).map(|d| d.1.as_str()) }
}

impl Reader<'_> {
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
        if self.file.get(name).is_some() || self.date.is_some() { return Err("a name that is there twice or after the data".into()); }
        let value = part(21, 120);
        match name {
            "TIME_SYSTEM" => self.clock(&value).scale().map(|_| ()).ok_or("unknown time system")?,
            "EPOCH_INTERVAL" => self.file.interval = if value.to_uppercase() == "IRREGULAR" { f64::NAN } else { number(&value).ok_or("not a number")? },
            "LIST_OF_REC_TYPES" => if value.is_empty() || value.split_whitespace().any(|v| v != "TIME_TAG" && RECORDS.iter().all(|r| r.0 != v)) { return Err("unknown kind of record".into()); },
            _ => if let Some(i) = UNITS.iter().position(|u| *u == name) { self.units[i] = Some(unit(&value).ok_or("unknown unit")?); },
        }
        self.file.description.push((name, value));
        // the time system can come after dates
        let text = |name| self.file.get(name);
        let clock = self.clock(text("TIME_SYSTEM").unwrap_or("UTC"));
        let date = |name, length| text(name).map(|t| {
            let t = if length > 0 { t.get(..length)? } else { t };
            date(&clock, &t.split_whitespace().collect::<Vec<_>>())
        }).map_or(Ok(None), |d| d.map(Some).ok_or(format!("cannot read {name}")));
        let dates = (date("CREATION_DATE", 0)?, date("START_TIME", 32)?, date("END_TIME", 32)?);
        (self.file.created, self.file.start, self.file.end) = dates;
        Ok(())
    }

    fn clock(&self, name: &str) -> Clock<'_> { Clock { utc: self.utc, name: Some(name.into()), first: None } }

    fn satellite(&mut self, line: &str) -> Outcome {
        let (id, rest) = line.strip_prefix(' ').and_then(identifier).ok_or("not a satellite")?;
        let description = if rest.is_empty() { "" } else { rest.strip_prefix("    ").ok_or("not a satellite")? };
        if self.file.satellites.iter().any(|s| s.id == id) { return Err("a satellite that is there twice".into()); }
        self.file.satellites.push(Satellite { id, description: description.into(), orbit: Vec::new(), clock: Vec::new(), attitude: Vec::new() });
        Ok(())
    }

    fn data(&mut self, line: &str) -> Outcome {
        if let Some(rest) = line.strip_prefix("##") {
            let words: Vec<&str> = rest.split(blank).filter(|w| !w.is_empty()).collect();
            let &[.., count] = &words[..] else { return Err("not a date".into()) };
            // Orekit skips other lines, and takes the records after them for the date before
            let digits = words.len() == 7 && rest.starts_with(blank) && words[0].len() == 4 && words.iter().enumerate().all(|(i, w)| w.bytes().all(|c| c.is_ascii_digit() || i == 5 && matches!(c, b'-' | b'.')));
            if !digits { return Err("not a date".into()); }
            self.close()?;
            let clock = self.clock(self.file.get("TIME_SYSTEM").unwrap_or("UTC"));
            self.date = Some((date(&clock, &words[..6]).ok_or("not a date")?, count.parse().map_err(|_| "not a date")?));
            return Ok(());
        }
        if line.starts_with('-') { return Err("the end of another block".into()); }
        let Some((kind, counts)) = RECORDS.iter().find(|r| line.strip_prefix(' ').is_some_and(|l| l.starts_with(r.0))) else { return Ok(()) };
        let (id, values) = record(line, counts).ok_or("cannot read the record")?;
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
        self.now[i].1.join(new)
    }

    /// Ends what belongs to one date.
    fn close(&mut self) -> Outcome {
        let (date, announced) = self.date.unwrap_or((Epoch::J2000, 0));
        if self.now.len() != announced { return Err(format!("{} satellites instead of {announced} at the last date", self.now.len())); }
        for (id, now) in self.now.drain(..) {
            let s = self.file.satellites.iter_mut().find(|s| s.id == id).ok_or_else(|| format!("unknown satellite {id}"))?;
            if now.velocity.is_some() && now.position.is_none() || now.rate.is_some() && now.clock.is_none() { return Err(format!("{id} has a rate without its value")); }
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
    fn join(&mut self, new: Self) -> Outcome {
        fn put<T>(old: &mut Option<T>, new: Option<T>) -> Outcome {
            if old.is_some() && new.is_some() { return Err("a value that is there twice".into()); }
            if new.is_some() { *old = new; }
            Ok(())
        }
        put(&mut self.position, new.position)?;
        put(&mut self.velocity, new.velocity)?;
        put(&mut self.clock, new.clock)?;
        put(&mut self.rate, new.rate)?;
        put(&mut self.attitude, new.attitude)
    }
}

fn blank(c: char) -> bool { c == ' ' || c == '\t' }

/// A satellite and the text after it.
fn identifier(text: &str) -> Option<(SatId, &str)> {
    let id = text.get(..3).filter(|t| t.as_bytes()[1..].iter().all(u8::is_ascii_digit))?;
    Some((SatId::parse(id)?, &text[3..]))
}

/// Satellite and values of a record with one of the allowed counts of values.
fn record(line: &str, counts: &[usize]) -> Option<(SatId, Vec<f64>)> {
    let (id, mut rest) = identifier(line[4..].strip_prefix(blank)?)?;
    if line[1..].starts_with('P') {
        let flags = rest.get(..13)?.bytes().zip(*b"    EP  MP   ").all(|(c, flag)| c == b' ' || c == flag);
        if !flags { return None; }
        rest = &rest[13..];
    }
    let mut words = rest.strip_prefix(blank)?.split(blank).filter(|w| !w.is_empty());
    let count = words.next().filter(|w| w.len() == 1)?.parse().ok()?;
    let values = words.map(|w| if w.bytes().all(|c| c.is_ascii_digit() || c == b'-' || c == b'.') { number(w) } else { None }).collect::<Option<Vec<f64>>>()?;
    (counts.contains(&count) && values.len() == count).then_some((id, values))
}

/// Year, month, day, hour, minute and second.
fn date(clock: &Clock, words: &[&str]) -> Option<Epoch> {
    let &[year, month, day, hour, minute, second] = words else { return None };
    let day: i32 = day.parse().ok().filter(|d| *d > 0)?;
    clock.epoch(([year.parse().ok()?, month.parse().ok()?, day, hour.parse().ok()?, minute.parse().ok()?], number(second)?))
}

/// Factor to SI units of a unit in words, such as `METERS/SEC`.
fn unit(words: &str) -> Option<f64> {
    let short = PREFIXES.iter().fold(words.to_uppercase(), |text, (name, symbol)| text.replace(name, symbol));
    let short = [("METERS", "m"), ("METER", "m"), ("SECONDS", "s"), ("SECOND", "s"), ("SEC", "s")].iter().fold(short, |text, (name, symbol)| text.replace(name, symbol));
    Some(Unit::parse(&short)?.scale)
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
}
