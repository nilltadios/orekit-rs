//! Improved interrange vectors (IIRV): states of a satellite in a fixed text format of NASA, read and written like Orekit.
use super::{EphemerisFile, Frame, Point, Satellite, Segment};
use crate::errors::{Error, Orekit, Part};
use crate::math::fast::round;
use crate::time::{Date, DateTime, Scale, TimeOffset, Utc};

/// A message with states of one satellite.
#[derive(Clone, Debug)]
pub struct Iirv {
    pub settings: Settings,
    pub vectors: Vec<Vector>,
    /// The numbers and settings of vectors whose message type, source or originator are not those of the first one.
    pub others: Vec<(usize, Settings)>,
    pub file: EphemerisFile,
}

/// What is the same in all vectors of a message. The default is that of Orekit's builder.
#[derive(Clone, Debug, PartialEq)]
pub struct Settings {
    /// Two characters.
    pub message_type: String,
    pub message_id: i64,
    pub source: char,
    /// 10: nominal, 15: update in flight.
    pub class: i64,
    /// Letter of the originator, blank for the Goddard Space Flight Center, and the site that gets the message (four characters).
    pub origin: char,
    pub routing: String,
    /// 1: free flight, 2: forced, 4: ignition, 5: cut-off, 6: reentry, 7: powered flight, 8: stationary.
    pub vector_type: i64,
    /// 1: nominal, 2: real time, 3: offline, 4: offline mean.
    pub data_source: i64,
    /// 1: true of date, rotating with the Earth, 2: mean of B1950, 3: heliocentric B1950, 6: mean of J2000, 7: heliocentric J2000.
    pub coordinates: i64,
    pub support_id: i64,
    pub vehicle_id: i64,
    /// GCQU or GAQD.
    pub originator: String,
}

/// A state as in the file: numbers are rounded to the digits of the format when they are written.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vector {
    pub sequence: i64,
    pub day_of_year: i64,
    /// Hour, minute and second in UTC.
    pub hour: i32, pub minute: i32, pub second: TimeOffset,
    /// Metres, metres per second.
    pub position: [i64; 3], pub velocity: [f64; 3],
    pub satellite: Body,
}

/// Mass (kg), cross section (m²), coefficients of drag and of solar reflectivity.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Body { pub mass: f64, pub area: f64, pub drag: f64, pub reflectivity: f64 }

impl Default for Settings {
    fn default() -> Self {
        Self { message_type: "03".into(), message_id: 0, source: '0', class: 10, origin: ' ', routing: "MANY".into(), vector_type: 1, data_source: 1, coordinates: 1,
            support_id: 0, vehicle_id: 1, originator: "GAQD".into() }
    }
}

/// Ends every line.
const BREAK: &str = "\r\r\n\n";

impl Iirv {
    /// Reads a file whose first vector is in the given year. As in Orekit, lines that fit nowhere (such as those with a wrong
    /// checksum) are skipped, and so is a last vector that is not complete; a line in the place of an earlier one is an error.
    pub fn parse(text: &str, year: i32, samples: i64, utc: &Utc) -> Result<Self, Error> {
        let text = text.replace("\r\n", "\n").replace('\r', "\n");
        let lines: Vec<&str> = text.strip_suffix('\n').unwrap_or(&text).split('\n').collect();
        if text.is_empty() { return Err(Error::new(Orekit::NoDataInFile, [Part::File])); }
        // Orekit gives the number of the next line in its vector, from 0
        if let Some(i) = lines.chunks_exact(3).position(|c| c[1..] != ["", ""]) { return Err(Error::new(Orekit::IirvMissingLinebreakInFile, [((i + 1) % 6).into(), Part::File])); }
        let (mut settings, mut vectors): (Vec<Settings>, Vec<Vector>) = (Vec::new(), Vec::new());
        let (mut part, mut short) = ([""; 6], false);
        let mut n = 0;
        for line in lines.into_iter().step_by(3) {
            match (n..6).find_map(|k| fits(k, line).map(|fits| fits.then_some(k)).transpose()).transpose()? {
                None => continue,
                Some(k) if k == n => part[n] = line,
                _ => return Err(wrong(n, line)),
            }
            // the second vector shows whether later ones have only GIIRV and what follows it
            short |= n == 0 && vectors.len() == 1 && line.starts_with("GIIRV");
            n = (n + 1) % 6;
            if n > 0 { continue; }
            let [first, second, third, fourth, fifth, last] = part;
            let (own, vector) = read(first, [second, third, fourth, fifth], last)?;
            let old = settings.first().unwrap_or(&own).clone();
            settings.push(if short { Settings { message_type: old.message_type, message_id: old.message_id, source: old.source, class: old.class, origin: old.origin, routing: old.routing, ..own } } else { own });
            vectors.push(vector);
        }
        if let Some(i) = vectors.windows(2).position(|v| v[1].sequence != v[0].sequence + 1) {
            return Err(Error::new(Orekit::IirvSequenceNumberMustBeIncreasingByOne, [i.into(), vectors[i].sequence.into(), vectors[i + 1].sequence.into()]));
        }
        let Some(first) = settings.first().cloned() else { return Err(Error::unchecked("a message without vectors")) };
        if let Some(term) = settings.iter().find_map(|s| s.change(&first)) { return Err(Error::new(Orekit::IirvTermChangesWithinFile, [term.into()])); }
        let others = settings.into_iter().enumerate().filter(|(_, s)| *s != first).collect();
        Ok(Self { others, ..Self::new(first, vectors, year, samples, utc)? })
    }

    fn new(settings: Settings, vectors: Vec<Vector>, mut year: i32, samples: i64, utc: &Utc) -> Result<Self, Error> {
        let mut points = Vec::with_capacity(vectors.len());
        let mut last = 0;
        for v in &vectors {
            if v.day_of_year < last { year += 1; }
            last = v.day_of_year;
            let date = Scale::Utc(utc).to_epoch(&DateTime { date: Date::from_day_of_year(year, v.day_of_year as i32)?, hour: v.hour, minute: v.minute, second: v.second });
            points.push(Point { date, state: [v.position.map(|x| x as f64), v.velocity, [0.0; 3]] });
        }
        let [Some(first), Some(last)] = [points.first(), points.last()].map(|p| p.map(|p| p.date)) else { return Err(Error::unchecked("a message without vectors")) };
        let frame = settings.frame().unwrap_or_else(|_| Frame::Unmapped(settings.coordinates as i32, settings.system()));
        let satellites = vec![Satellite { id: format!("{:02}", settings.vehicle_id), segments: vec![0] }];
        let segments = vec![Segment::new(frame, [first, last], samples, 1, points)];
        Ok(Self { settings, vectors, others: Vec::new(), file: EphemerisFile { segments, satellites } })
    }

    /// Makes a message of states, which must be in the frame that the settings name. As in Orekit, a time of day that is rounded
    /// to 24 hours, or is in a leap second, becomes the start of the same day, not of the next one.
    pub fn from_points(settings: Settings, satellite: Body, points: &[Point], samples: i64, utc: &Utc) -> Result<Self, Error> {
        settings.check()?;
        for (x, digits, places) in [(satellite.mass, 8, 1), (satellite.area, 5, 2), (satellite.drag, 4, 2)] {
            if x < 0.0 { return Err(Error::refused(format!("{x} where only positive numbers can be written"))); }
            fitting(number(x, digits, places, false), digits)?;
        }
        fitting(number(satellite.reflectivity, 7, 6, true), 8)?;
        let first = points.first().ok_or_else(|| Error::unchecked("a message without vectors"))?;
        let vectors = points.iter().enumerate().map(|(i, p)| {
            if i > 999 { return Err(Error::new(Orekit::IirvExceedsMaxVectors, [i.into()])); }
            let t = Scale::Utc(utc).to_date_time(p.date);
            let vector = Vector { sequence: i as i64, day_of_year: t.date.day_of_year() as i64, hour: t.hour, minute: t.minute, second: t.second,
                position: p.state[0].map(round), velocity: p.state[1], satellite };
            for x in vector.position { fitting(coordinate(x), 13)?; }
            for x in vector.velocity { fitting(number(x, 12, 3, true), 13)?; }
            Ok(vector)
        }).collect::<Result<Vec<_>, Error>>()?;
        Self::new(settings, vectors, Scale::Utc(utc).to_date_time(first.date).date.year, samples, utc)
    }

    fn settings_of(&self, vector: usize) -> &Settings { self.others.iter().find(|o| o.0 == vector).map_or(&self.settings, |o| &o.1) }

    /// The lines of all vectors for people to read, with a slash after each part.
    pub fn readable(&self) -> Vec<String> {
        const WIDTHS: [&[usize]; 6] = [&[2, 7, 1, 2, 5, 1, 4], &[1, 1, 1, 1, 4, 2, 3, 3, 9, 3], &[13, 13, 13, 3], &[13, 13, 13, 3], &[8, 5, 4, 8, 3], &[5, 1, 4]];
        let split = |line: String, widths: &[usize]| widths.iter().scan(0, |from, width| { let part = &line[*from..*from + width]; *from += width; Some(format!("{part}/")) }).collect();
        self.vectors.iter().enumerate().flat_map(|(i, v)| lines(self.settings_of(i), v, true).into_iter().zip(WIDTHS).map(|(line, widths)| split(line, widths))).collect()
    }

    /// The same bytes as Orekit writes, with what comes before GIIRV in all vectors or only in the first one. Orekit fails for a
    /// message with a coordinate of 0 that it did not make itself.
    pub fn write(&self, all: bool) -> String {
        self.vectors.iter().enumerate().flat_map(|(i, v)| lines(self.settings_of(i), v, all || i == 0)).fold(String::new(), |text, line| text + &line + BREAK)
    }
}

/// The settings, then sequence, day, time and satellite of each vector, with its message type, source and originator.
impl std::fmt::Display for Iirv {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let s = &self.settings;
        write!(f, "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}", s.message_type, s.message_id, s.source, s.class, s.origin, s.routing, s.vector_type, s.data_source, s.coordinates, s.support_id, s.vehicle_id, s.originator)?;
        for (i, v) in self.vectors.iter().enumerate() {
            let (b, own) = (&v.satellite, self.settings_of(i));
            write!(f, "\n{}|{}|{}|{}|{}|{}|{}|{}|{}|{}", v.sequence, v.day_of_year, clock(v), b.mass, b.area, b.drag, b.reflectivity, own.message_type, own.source, own.originator)?;
        }
        Ok(())
    }
}

impl Settings {
    /// The frame of the coordinate system.
    pub fn frame(&self) -> Result<Frame, Error> {
        Ok(match self.coordinates {
            1 => Frame::Gtod, 6 => Frame::Eme2000, 7 => Frame::Sun,
            n => return Err(Error::new(Orekit::IirvUnmappedCoordinateSystem, [n.to_string().into(), self.system().into()])),
        })
    }

    /// The name of a coordinate system that Orekit has no frame for.
    fn system(&self) -> &'static str { match self.coordinates { 2 => "Geocentric mean of 1950.0 (B1950.0)", 3 => "B1950.0", _ => "Reserved for JPL" } }

    /// Whether all of it can be written, as the terms of Orekit check it.
    fn check(&self) -> Result<(), Error> {
        let name = |c: char| c.is_ascii_alphanumeric() || c == ' ';
        let text = |text: &str, length: usize, allowed: &dyn Fn(&str) -> bool| {
            let found = text.encode_utf16().count();
            if found != length { return Err(Error::new(Orekit::InconsistentNumberOfElements, [length.into(), found.into()])); }
            if allowed(text) { Ok(()) } else { Err(Error::new(Orekit::IirvInvalidTermValue, [text.into()])) }
        };
        let whole = |n: i64, length: usize, allowed: &dyn Fn(i64) -> bool| {
            text(&format!("{:0length$}", n.unsigned_abs()), length, &|_| allowed(n.saturating_abs()))?;
            if n < 0 { Err(Error::new(Orekit::NotPositive, [n.into()])) } else { Ok(()) }
        };
        text(&self.message_type, 2, &|t| t.chars().all(name))?;
        whole(self.message_id, 7, &|_| true)?;
        text(&self.source.to_string(), 1, &|t| t.chars().all(name))?;
        whole(self.class, 2, &|n| n == 10 || n == 15)?;
        text(&self.origin.to_string(), 1, &|t| t.chars().all(capital))?;
        text(&self.routing, 4, &|t| t.chars().all(capital))?;
        whole(self.vector_type, 1, &|n| n > 0)?;
        whole(self.data_source, 1, &|n| (1..5).contains(&n))?;
        whole(self.coordinates, 1, &|n| (1..8).contains(&n))?;
        whole(self.support_id, 4, &|_| true)?;
        whole(self.vehicle_id, 2, &|n| n > 0)?;
        text(&self.originator, 4, &|t| matches!(t, "GCQU" | "GAQD"))
    }

    /// The name of the first term that differs and may not.
    fn change(&self, first: &Self) -> Option<&'static str> {
        [(self.message_id != first.message_id, "Message ID"), (self.class != first.class, "Message class"), (self.origin != first.origin, "Origin ID"), (self.routing != first.routing, "Routing indicator"),
            (self.vector_type != first.vector_type, "Vector type"), (self.data_source != first.data_source, "Data source"), (self.coordinates != first.coordinates, "Coordinate system"),
            (self.support_id != first.support_id, "Support ID code (SIC)"), (self.vehicle_id != first.vehicle_id, "Vehicle ID code (VID)")].into_iter().find(|t| t.0).map(|t| t.1)
    }
}

fn capital(c: char) -> bool { c.is_ascii_uppercase() || c == ' ' }

/// A number must have as many characters as its place.
fn fitting(text: String, length: usize) -> Result<(), Error> {
    if text.len() == length { Ok(()) } else { Err(Error::new(Orekit::InconsistentNumberOfElements, [length.into(), text.len().into()])) }
}

#[cold]
fn wrong(number: usize, line: &str) -> Error { Error::new(Orekit::IirvInvalidLineInVector, [number.into(), line.into()]) }

/// Whether a line can be the one with this number (from 0) of a vector. An error where Orekit fails: for less than three
/// characters, and for digits in front of a checksum that is not a number.
fn fits(number: usize, line: &str) -> Result<bool, Error> {
    let (cut, _) = line.char_indices().rev().nth(2).ok_or_else(|| Error::new(Orekit::NotEnoughData, [line.encode_utf16().count().into()]))?;
    let (text, sum) = line.split_at(cut);
    Ok(match number {
        0 => read_first(line).is_some(),
        5 => read_last(line).is_some(),
        _ if !text.bytes().all(|c| matches!(c, b'0'..=b'9' | b'-' | b' ')) => false,
        _ if sum.parse::<i32>().map_err(|_| Error::unchecked("a checksum that is not a number"))? as i64 != checksum(text) || whole(sum).is_none() => false,
        1 => text.len() == 25 && read_second(text, &mut Settings::default()).is_some(),
        2 | 3 => text.len() == 39 && (0..3).all(|i| signed(&text[13 * i..13 * (i + 1)]).is_some_and(|(_, digits)| whole(digits).is_some())),
        _ => text.len() == 25 && read_body(text).is_some(),
    })
}

/// Digits only.
fn whole(text: &str) -> Option<i64> { if text.bytes().all(|c| c.is_ascii_digit()) { text.parse().ok() } else { None } }

/// Digits after a blank or a minus sign.
fn signed(text: &str) -> Option<(f64, &str)> { Some((if text.starts_with('-') { -1.0 } else if text.starts_with(' ') { 1.0 } else { return None }, &text[1..])) }

/// Digits of which some are decimals.
fn decimal(text: &str, places: usize) -> Option<f64> {
    let (before, after) = text.split_at(text.len() - places);
    Some(whole(before)? as f64 + whole(after)? as f64 / 10_i64.pow(places as u32) as f64)
}

/// Sum of the digits, where a minus sign counts as 1.
fn checksum(text: &str) -> i64 { text.bytes().map(|c| match c { b'0'..=b'9' => (c - b'0') as i64, b'-' => 1, _ => 0 }).sum() }

/// Reads the lines of a vector, each of which fits in its place.
fn read(first: &str, middle: [&str; 4], last: &str) -> Result<(Settings, Vector), Error> {
    let [second, third, fourth, fifth] = middle;
    let mut settings = read_first(first).ok_or_else(|| wrong(1, first))?;
    if settings.routing.len() < 4 { return Err(Error::unchecked("a routing indicator with less than four letters")); }
    let mut vector = second.get(..25).and_then(|text| read_second(text, &mut settings)).ok_or_else(|| wrong(2, second))?;
    for i in 0..3 {
        vector.position[i] = column(third, i).and_then(|(sign, n)| Some(sign as i64 * whole(n)?)).ok_or_else(|| wrong(3, third))?;
        vector.velocity[i] = column(fourth, i).and_then(|(sign, x)| Some(sign * decimal(x, 3)?)).ok_or_else(|| wrong(4, fourth))?;
    }
    vector.satellite = fifth.get(..25).and_then(read_body).ok_or_else(|| wrong(5, fifth))?;
    settings.originator = read_last(last).ok_or_else(|| wrong(6, last))?.into();
    Ok((settings, vector))
}

fn column(line: &str, i: usize) -> Option<(f64, &str)> { signed(line.get(13 * i..13 * (i + 1))?) }

fn read_last(line: &str) -> Option<&str> { line.strip_prefix("ITERM ").filter(|o| matches!(*o, "GCQU" | "GAQD")) }

/// Orekit takes the first two characters as the type of the message even if they are those of GIIRV, and only the first four of the site.
fn read_first(line: &str) -> Option<Settings> {
    let name = |c: char| c.is_ascii_alphanumeric() || c == ' ';
    let (before, after) = line.split_once("GIIRV").filter(|_| line.is_ascii())?;
    let settings = Settings { message_type: line[..2].into(), origin: after.chars().next()?, routing: after[1..].chars().take(4).collect(), ..Settings::default() };
    if after.len() < 2 || !after.chars().all(capital) { return None; }
    if before.is_empty() { return Some(settings); }
    if before.len() != 12 || !before[..2].chars().all(name) || !before[9..10].chars().all(name) || !matches!(&before[10..], "10" | "15") { return None; }
    Some(Settings { message_id: whole(&before[2..9])?, source: before[9..].chars().next()?, class: whole(&before[10..])?, ..settings })
}

fn read_second(line: &str, settings: &mut Settings) -> Option<Vector> {
    if !line.bytes().all(|c| c.is_ascii_digit()) { return None; }
    let part = |a: usize, b: usize| whole(&line[a..b]).unwrap_or(-1);
    (settings.vector_type, settings.data_source, settings.coordinates, settings.support_id, settings.vehicle_id) = (part(0, 1), part(1, 2), part(3, 4), part(4, 8), part(8, 10));
    let fits = settings.vector_type > 0 && (1..5).contains(&settings.data_source) && part(2, 3) == 1 && (1..8).contains(&settings.coordinates) && settings.vehicle_id > 0;
    let (day_of_year, hour, minute, second) = (part(13, 16), part(16, 18), part(18, 20), decimal(&line[20..25], 3)?);
    if !fits || !(1..367).contains(&day_of_year) || hour > 23 || minute > 59 || second >= 60.0 { return None; }
    Some(Vector { sequence: part(10, 13), day_of_year, hour: hour as i32, minute: minute as i32, second: TimeOffset::from_f64(second), position: [0; 3], velocity: [0.0; 3],
        satellite: Body::default() })
}

fn read_body(line: &str) -> Option<Body> {
    let (sign, reflectivity) = signed(&line[17..])?;
    Some(Body { mass: decimal(&line[..8], 1)?, area: decimal(&line[8..13], 2)?, drag: decimal(&line[13..17], 2)?, reflectivity: sign * decimal(reflectivity, 6)? })
}

/// The lines of a vector, whose first one is shorter without what comes before GIIRV.
fn lines(s: &Settings, v: &Vector, full: bool) -> [String; 6] {
    let mut first = format!("GIIRV{}{}", s.origin, s.routing);
    if full { first = format!("{}{:07}{}{:02}{first}", s.message_type, s.message_id, s.source, s.class); }
    let second = format!("{}{}1{}{:04}{:02}{:03}{:03}{}", s.vector_type, s.data_source, s.coordinates, s.support_id, s.vehicle_id, v.sequence, v.day_of_year, clock(v));
    let third: String = v.position.iter().map(|x| coordinate(*x)).collect();
    let fourth: String = v.velocity.iter().map(|x| number(*x, 12, 3, true)).collect();
    let b = &v.satellite;
    let fifth = number(b.mass, 8, 1, false) + &number(b.area, 5, 2, false) + &number(b.drag, 4, 2, false) + &number(b.reflectivity, 7, 6, true);
    let summed = |line: String| format!("{line}{:03}", checksum(&line));
    [first, summed(second), summed(third), summed(fourth), summed(fifth), format!("ITERM {}", s.originator)]
}

/// Unlike a speed of 0, a coordinate of 0 has a minus sign.
fn coordinate(x: i64) -> String { format!("{}{:012}", if x > 0 { ' ' } else { '-' }, x.unsigned_abs()) }

/// A number without its decimal point.
fn number(x: f64, digits: usize, places: i32, signed: bool) -> String {
    let n = round(x * 10_f64.powi(places));
    let sign = if !signed && x >= 0.0 { "" } else if x >= 0.0 || n == 0 { " " } else { "-" };
    format!("{sign}{:0digits$}", n.unsigned_abs())
}

/// Hour, minute and second to three digits.
fn clock(v: &Vector) -> String {
    let second = format!("{:06.3}", v.second.to_f64());
    if !second.starts_with('6') { return format!("{:02}{:02}{}", v.hour, v.minute, second.replace('.', "")); }
    let minutes = 60 * v.hour + v.minute + 1;
    format!("{:02}{:02}00000", minutes / 60 % 24, minutes % 60)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap() }

    #[test]
    fn states_are_written_and_read_again() {
        let start = Scale::Utc(&utc()).to_epoch(&DateTime { date: Date::new(2024, 12, 31).unwrap(), hour: 23, minute: 59, second: TimeOffset::ZERO });
        let points: Vec<Point> = (0..3).map(|i| Point { date: start.shifted(60.0 * i as f64), state: [[7.0e6, -1.5, 0.0], [-0.0001, 7500.1234, -1.0], [0.0; 3]] }).collect();
        let made = Iirv::from_points(Settings::default(), Body { mass: 1000.0, area: 1.25, drag: 2.2, reflectivity: -1.3 }, &points, 7, &utc()).unwrap();
        let text = made.write(false);
        assert_eq!(text.lines().next().unwrap().trim_end(), "030000000010GIIRV MANY");
        // 366 is the last day of 2024
        assert!(text.contains("1111000001000366235900000") && text.contains("1111000001001001000000000"), "{text}");
        let again = Iirv::parse(&text, 2024, 7, &utc()).unwrap();
        assert_eq!(again.write(false), text);
        for (a, b) in again.file.segments[0].points.iter().zip(&points) { assert_eq!((a.date, a.state[0], a.state[1]), (b.date, [7.0e6, -1.0, 0.0], [0.0, 7500.123, -1.0])); }
    }

    #[test]
    fn damage_is_an_error() {
        let points = [Point { date: Scale::Utc(&utc()).to_epoch(&DateTime { date: Date::new(2024, 1, 1).unwrap(), hour: 0, minute: 0, second: TimeOffset::ZERO }), state: [[7.0e6; 3], [1.0; 3], [0.0; 3]] }];
        let text = Iirv::from_points(Settings::default(), Body::default(), &points, 7, &utc()).unwrap().write(true);
        assert!(Iirv::parse(&text.replace("7000000", "7000001"), 2024, 7, &utc()).is_err());
        for i in 0..text.len() - BREAK.len() { assert!(Iirv::parse(&text[..i], 2024, 7, &utc()).is_err(), "{i}"); }
    }
}
