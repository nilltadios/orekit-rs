//! STK ephemeris files (`.e`).
use super::{number, EphemerisFile, Fields, Frame, Point, Satellite, Segment};
use crate::ccsds::token::{is_blank, words};
use crate::errors::{Error, Orekit};
use crate::gnss::Lines;
use crate::reading::Reading;
use crate::time::{DateTime, Epoch, Scale, Utc};
use std::collections::HashSet;

/// An STK ephemeris. The file does not name its satellite, so its identifier is empty.
#[derive(Clone, Debug)]
pub struct Stk {
    /// First line, such as `stk.v.12.0`.
    pub version: String,
    pub file: EphemerisFile,
}

struct Reader<'u> {
    how: Reading,
    utc: &'u Utc,
    epoch: Option<Epoch>,
    announced: Option<usize>,
    samples: i64,
    frame: Frame,
    unit: f64,
    /// Bits of the boundary times.
    boundaries: HashSet<u64>,
    /// Points of the segment being read, the last point read before them and the number of all points read.
    points: Vec<Point>,
    last: Option<Point>,
    count: usize,
    /// Whether there was a line with a point, even if it was left out.
    begun: bool,
    segments: Vec<Segment>,
}

/// What the present line belongs to.
#[derive(Clone, Copy, PartialEq)]
enum Part { Version, Begin, Keywords, Boundaries, States(usize) }

impl Stk {
    /// Reads a file. Orekit leaves the choice of frames to the caller; here the coordinate systems ICRF and Inertial are
    /// taken as GCRF, J2000 as EME2000, and Fixed as ITRF. To have others, give them to [`super::Track::placed`].
    ///
    /// As in Orekit, points beyond the announced number are left out, there can be fewer, and columns after the usual ones are not looked at.
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> {
        let mut reader = Reader { how: Reading::strict(), utc, epoch: None, announced: None, samples: 6, frame: Frame::Itrf, unit: 1.0, boundaries: HashSet::new(),
            points: Vec::new(), last: None, count: 0, begun: false, segments: Vec::new() };
        let (mut version, mut part, mut lines) = (String::new(), Part::Version, 0);
        for (i, full) in Lines(text).enumerate() {
            lines = i + 1;
            let line = full.split('#').next().unwrap_or("");
            if line.trim_matches(is_blank).is_empty() { continue; }
            let is = |words| line.trim_matches(is_blank).eq_ignore_ascii_case(words);
            let next = match part {
                Part::Version => { version = full.to_string(); is_version(full).then_some(Part::Begin) }
                Part::Begin => is("BEGIN Ephemeris").then_some(Part::Keywords),
                Part::Boundaries if !reader.boundaries.is_empty() && is("END SegmentBoundaryTimes") => Some(Part::Keywords),
                Part::Boundaries => reader.boundary(full).map(|_| part),
                Part::States(rows) if reader.begun && is("END Ephemeris") => {
                    return Ok(Self { version, file: reader.finish(rows - 1) });
                }
                Part::States(rows) => reader.state(full, i + 1, rows).map(|_| part),
                Part::Keywords => reader.keyword(line, full),
            };
            part = next.ok_or_else(|| reader.how.error(i + 1, full))?;
        }
        Err(Error::new(Orekit::StkUnexpectedEndOfFile, [lines.into()]))
    }
}

/// Whether a line is like `stk.v.12.0`.
fn is_version(line: &str) -> bool {
    let number = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit());
    line.get(..6).is_some_and(|t| t.eq_ignore_ascii_case("stk.v.")) && line[6..].split_once('.').is_some_and(|(a, b)| number(a) && number(b))
}

impl Reader<'_> {
    /// `line` is the one in the file without its comment.
    fn keyword(&mut self, line: &str, full: &str) -> Option<Part> {
        let text = line.trim_matches(is_blank);
        let (key, value) = text.split_once(is_blank).map_or((text, ""), |(k, v)| (k, v.trim_matches(is_blank)));
        let lower = value.to_ascii_lowercase();
        // a comment right after a value belongs to it where Orekit looks at the value
        let glued = !line.ends_with(is_blank) && line.len() < full.len();
        let count = || (!glued && value.bytes().all(|c| c.is_ascii_digit())).then(|| value.parse::<i32>().ok())?;
        let word = |digits: bool| !value.is_empty() && value.bytes().all(|c| c.is_ascii_alphabetic() || digits && c.is_ascii_digit());
        match (key.to_ascii_lowercase().as_str(), lower.as_str()) {
            ("numberofephemerispoints", _) => self.announced = Some(count()? as usize),
            ("scenarioepoch", _) if !glued => self.epoch = Some(scenario_epoch(value, self.utc)?),
            ("interpolationsamplesm1", _) => self.samples = count()? as i64 + 1,
            // always interpolated like in Orekit, and always around the Earth
            ("interpolationmethod" | "centralbody", _) => return word(false).then_some(Part::Keywords),
            ("coordinatesystem", _) if word(true) => self.frame = match lower.as_str() {
                _ if glued => return self.how.fail(unknown_system(words(full).nth(1)?)),
                "icrf" | "inertial" => Frame::Gcrf,
                "j2000" => Frame::Eme2000,
                "fixed" => Frame::Itrf,
                "temeofdate" => Frame::Teme,
                "trueofdate" => Frame::Tod,
                "meanofdate" => Frame::Mod,
                _ => return self.how.fail(unknown_system(value)),
            },
            ("distanceunit", "meters") if !glued => self.unit = 1.0,
            ("distanceunit", "kilometers") if !glued => self.unit = 1000.0,
            ("begin", _) => return text.eq_ignore_ascii_case("BEGIN SegmentBoundaryTimes").then_some(Part::Boundaries),
            ("ephemeristimepos", "") => return Some(Part::States(1)),
            ("ephemeristimeposvel", "") => return Some(Part::States(2)),
            ("ephemeristimeposvelacc", "") => return Some(Part::States(3)),
            // Orekit takes the number for a part of the keyword, and misses it then
            (key, "") if key.strip_prefix("numberofephemerispoints").is_some_and(|n| !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit())) => return self.how.fail_unchecked("a number of points without a blank before it"),
            _ => return None,
        }
        Some(Part::Keywords)
    }

    fn boundary(&mut self, line: &str) -> Option<()> {
        self.boundaries.insert(number(words(line).next()?)?.to_bits());
        Some(())
    }

    fn state(&mut self, line: &str, number: usize, rows: usize) -> Option<()> {
        let fields = Fields::of(line);
        let read = || {
            let mut state = [[0.0; 3]; 3];
            let time = fields.number(0)?;
            for (k, row) in state.iter_mut().take(rows).enumerate() { *row = fields.vector(3 * k + 1, self.unit)?; }
            Some((time, state))
        };
        let Some((time, state)) = read() else { let error = fields.error(&mut self.how, number, line); return self.how.fail(error) };
        self.begun = true;
        if self.announced == Some(self.count) { return Some(()); }
        let Some(epoch) = self.epoch else { return self.how.fail_unchecked("points without a ScenarioEpoch") };
        let point = Point { date: epoch.shifted(time), state };
        if !point.date.is_finite() { return self.how.fail(Error::refused(format!("line {number}: a point whose date is not finite"))); }
        self.add(point, self.boundaries.contains(&time.to_bits()), rows - 1);
        Some(())
    }

    /// A point at a boundary ends a segment, or starts one if none is open.
    fn add(&mut self, point: Point, boundary: bool, derivatives: usize) {
        let starts = boundary && self.points.is_empty();
        if let Some(last) = self.last && starts && last.date != point.date { self.points.push(last); }
        self.points.push(point);
        if boundary && !starts { self.end_segment(derivatives); }
        self.last = Some(point);
        self.count += 1;
    }

    fn end_segment(&mut self, derivatives: usize) {
        let points = std::mem::take(&mut self.points);
        if let [first, .., last] | [first @ last] = &points[..] {
            let span = [first.date, last.date];
            self.segments.push(Segment::new(self.frame.clone(), span, self.samples, derivatives, points));
        }
    }

    fn finish(mut self, derivatives: usize) -> EphemerisFile {
        self.end_segment(derivatives);
        let segments = self.segments;
        EphemerisFile { satellites: vec![Satellite { id: String::new(), segments: (0..segments.len()).collect() }], segments }
    }
}

#[cold]
fn unknown_system(name: &str) -> Error { Error::new(Orekit::StkInvalidOrUnsupportedCoordinateSystem, [name.into()]) }

/// Reads a date such as `12 Jan 2007 00:00:00.000883`.
fn scenario_epoch(text: &str, utc: &Utc) -> Option<Epoch> {
    const MONTHS: [&str; 12] = ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"];
    let mut words = text.split(' ');
    let (day, month, year, time) = (words.next()?, words.next()?.to_ascii_lowercase(), words.next()?, words.next()?);
    let digits = |t: &str, n: usize| (t.len() == n && t.bytes().all(|c| c.is_ascii_digit())).then(|| t.parse::<i32>().ok())?;
    let (hour, rest) = time.split_once(':')?;
    let (minute, second) = rest.split_once(':')?;
    let (whole, fraction) = second.split_once('.').unwrap_or((second, ""));
    if words.next().is_some() || !fraction.bytes().all(|c| c.is_ascii_digit()) { return None; }
    digits(whole, 2)?;
    let month = MONTHS.iter().position(|m| *m == month)? as i32 + 1;
    Some(Scale::Utc(utc).to_epoch(&DateTime::new(digits(year, 4)?, month, digits(day, 2)?, digits(hour, 2)?, digits(minute, 2)?, number(second)?).ok()?))
}
