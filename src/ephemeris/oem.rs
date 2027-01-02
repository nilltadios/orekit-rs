//! CCSDS orbit ephemeris messages, as `KEY = value` text or XML.
use super::{vector, EphemerisFile, Frame, Point, Satellite, Segment};
use crate::ccsds::names::{celestial_frame, FrameKind, FrameName};
use crate::ccsds::times::{read_time_system, Clock, Counter, Reads, Times};
use crate::reading::Reading;
use std::cell::Cell;
use crate::ccsds::token::*;
use crate::units::Unit;
use crate::ccsds::Header;
use crate::time::Epoch;

/// An orbit ephemeris message; `metadata` describes the segments of `file` one by one.
#[derive(Clone, Debug)]
pub struct Oem { pub header: Header, pub metadata: Vec<Metadata>, pub file: EphemerisFile }

#[derive(Clone, Debug)]
pub struct Metadata {
    pub comments: Vec<String>,
    pub object_name: String,
    pub object_id: String,
    pub center: String,
    /// Name of the frame, with Orekit's spelling if it knows it.
    pub frame: String,
    pub frame_epoch: Option<Epoch>,
    pub time_system: &'static str,
    /// Dates of the whole segment and, if given, of the part to be used.
    pub span: [Epoch; 2],
    pub useable: [Option<Epoch>; 2],
    pub interpolation: Option<&'static str>,
    pub degree: i32,
    /// Comments before the states.
    pub data_comments: Vec<String>,
    pub covariances: Vec<Covariance>,
    /// Whether states have no date, but one that is not a number, which there is only in messages read like Orekit. They cannot be written.
    pub undated: bool,
}

/// Covariance of position (m) and velocity (m/s).
#[derive(Clone, Debug)]
pub struct Covariance {
    pub comments: Vec<String>,
    pub epoch: Option<Epoch>,
    /// Name of the frame, None for that of the states.
    pub frame: Option<String>,
    pub matrix: [[f64; 6]; 6],
}

const INTERPOLATIONS: [&str; 4] = ["HERMITE", "LAGRANGE", "LINEAR", "PROPAGATE"];
const COORDINATES: [&str; 6] = ["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"];
pub(crate) const FORMAT: Format = Format { root: "oem", version: "CCSDS_OEM_VERS", what: "an orbit ephemeris message", since: [3.0, 3.0], then: State::Structure };

const LINES: u8 = 0;
const MATRIX: u8 = 1;
const BLOCK: u8 = 2;
const VECTOR: u8 = 3;
const XML_MATRIX: u8 = 4;

/// Metadata being read.
#[derive(Default)]
struct Draft {
    comments: Comments,
    object_name: Option<String>,
    object_id: Option<String>,
    center: Option<String>,
    frame: Option<String>,
    frame_epoch: Option<String>,
    frame_date: Option<Epoch>,
    time_system: Option<&'static str>,
    /// Start, stop, start and stop of the useable part.
    dates: [Option<Epoch>; 4],
    interpolation: Option<&'static str>,
    degree: i32,
}

/// Data of a segment being read.
#[derive(Default)]
struct Block { comments: Vec<String>, points: Vec<Point>, without_acceleration: bool, covariances: Vec<Covariance>, undated: bool }

#[derive(Default)]
struct Vector { comments: Comments, epoch: Option<Epoch>, values: [Option<f64>; 9] }

struct Matrix { comments: Comments, epoch: Option<Epoch>, frame: Option<String>, values: [[f64; 6]; 6] }

struct Reader<'u> {
    core: Core<'u>,
    default_degree: i32,
    draft: Option<Draft>,
    block: Option<Block>,
    vector: Option<Vector>,
    matrix: Option<Matrix>,
    /// Next row of the matrix in `KEY = value` files.
    row: usize,
    in_covariance: bool,
    metadata: Vec<Metadata>,
    file: EphemerisFile,
}

impl Oem {
    /// Reads a message. `default_degree` is used for segments without INTERPOLATION_DEGREE (Orekit's default is 1).
    ///
    /// As in Orekit, numbers that are missing in XML are NaN, and a covariance without all of its rows is left out, as are metadata without anything after them, unless they are the last ones.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, default_degree: i32) -> Result<Self, String> { Self::read(bytes, times, default_degree, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, default_degree: i32, how: &mut Reading) -> Result<Self, String> {
        let noted = Cell::default();
        let mut reader = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), default_degree, draft: None, block: None, vector: None, matrix: None, row: 0, in_covariance: false,
            metadata: Vec::new(), file: EphemerisFile::default(),
        };
        reader.read(bytes)?;
        reader.finish()
    }
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        match n {
            LINES => self.line(t),
            MATRIX => self.matrix_line(t),
            BLOCK => self.block(t),
            VECTOR => self.vector(t),
            _ => { self.core.next = State::Own(BLOCK); self.matrix_entry(t) }
        }
    }

    fn start_metadata(&mut self) -> Outcome {
        if self.block.is_some() { self.end_data()?; }
        self.draft = Some(Draft { degree: self.default_degree, ..Draft::default() });
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Structure;
        let (reads, m) = (self.core.reads, self.draft.as_mut().ok_or("no segment is open")?);
        let date = |system: Option<&str>| clock(reads, system.ok_or("TIME_SYSTEM must come before dates")?)?.read(t.content);
        let entry = t.kind == Kind::Entry;
        match t.name {
            "COMMENT" => return Ok(m.comments.add(t)),
            "TIME_SYSTEM" | "OBJECT_NAME" | "OBJECT_ID" | "CENTER_NAME" | "REF_FRAME" | "REF_FRAME_EPOCH" | "START_TIME" | "STOP_TIME"
                | "USEABLE_START_TIME" | "USEABLE_STOP_TIME" | "INTERPOLATION" | "INTERPOLATION_DEGREE" if !entry => return Ok(true),
            "TIME_SYSTEM" => m.time_system = Some(read_time_system(&uppercase(t.content))?),
            "OBJECT_NAME" => m.object_name = Some(uppercase(t.content)),
            "OBJECT_ID" => m.object_id = Some(uppercase(t.content)),
            "CENTER_NAME" => m.center = Some(uppercase(t.content)),
            "REF_FRAME" => m.frame = Some({ let name = frame_text(t.content); celestial_frame(&name).unwrap_or(name) }),
            "REF_FRAME_EPOCH" => m.frame_epoch = Some(uppercase(t.content)),
            "START_TIME" => m.dates[0] = Some(date(m.time_system)?),
            "STOP_TIME" => m.dates[1] = Some(date(m.time_system)?),
            "USEABLE_START_TIME" => m.dates[2] = Some(date(m.time_system)?),
            "USEABLE_STOP_TIME" => m.dates[3] = Some(date(m.time_system)?),
            "INTERPOLATION" => {
                let name = t.content.replace(' ', "_").to_uppercase();
                m.interpolation = Some(INTERPOLATIONS.into_iter().find(|i| *i == name).ok_or("unknown interpolation")?);
            }
            "INTERPOLATION_DEGREE" => m.degree = t.content.parse().map_err(|_| "wrong degree")?,
            _ => return Ok(false),
        }
        m.comments.closed = true;
        Ok(true)
    }

    fn end_metadata(&mut self) -> Outcome {
        let m = self.draft.as_mut().ok_or("no segment is open")?;
        let system = m.time_system.ok_or("TIME_SYSTEM is missing")?;
        if let Some(text) = &m.frame_epoch { m.frame_date = Some(clock(self.core.reads, system)?.read(text)?); }
        let missing = [("OBJECT_NAME", m.object_name.is_none()), ("OBJECT_ID", m.object_id.is_none()), ("CENTER_NAME", m.center.is_none()),
            ("REF_FRAME", m.frame.is_none()), ("START_TIME", m.dates[0].is_none()), ("STOP_TIME", m.dates[1].is_none())];
        if let Some((key, _)) = missing.iter().find(|m| m.1) { return Err(format!("{key} is missing")); }
        self.core.next = if self.core.xml { State::Structure } else { State::Own(LINES) };
        Ok(())
    }

    fn start_data(&mut self) -> Outcome {
        self.block = Some(Block::default());
        self.core.next = if self.core.xml { State::Own(BLOCK) } else { State::Metadata };
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        (self.matrix, self.in_covariance) = (None, false);
        let (m, block) = (self.draft.take().ok_or("no segment is open")?, self.block.take().ok_or("no data after the metadata")?);
        let ([Some(start), Some(stop), from, to], Some(object_name), Some(object_id), Some(center), Some(frame), Some(time_system)) =
            (m.dates, m.object_name, m.object_id, m.center, m.frame, m.time_system) else { return Err("unfinished metadata".into()) };
        if let Some(first) = self.metadata.first() && first.time_system != time_system {
            return Err(format!("segments in both {} and {time_system}", first.time_system));
        }
        let id = if object_id == "UNKNOWN" { &object_name } else { &object_id };
        let number = self.file.segments.len();
        match self.file.satellites.iter_mut().find(|s| s.id == *id) {
            Some(s) => s.segments.push(number),
            None => self.file.satellites.push(Satellite { id: id.clone(), segments: vec![number] }),
        }
        let derivatives = if block.without_acceleration { 1 } else { 2 };
        self.file.segments.push(Segment::new(frame_of(&frame, &center), [from.unwrap_or(start), to.unwrap_or(stop)], m.degree as i64 + 1, derivatives, block.points));
        self.metadata.push(Metadata {
            comments: m.comments.lines, object_name, object_id, center, frame, frame_epoch: m.frame_date, time_system, span: [start, stop],
            useable: [from, to], interpolation: m.interpolation, degree: m.degree, data_comments: block.comments, covariances: block.covariances, undated: block.undated,
        });
        Ok(())
    }

}

/// The clock of a time system, which may count from the date of the mission.
fn clock<'u>(reads: Reads<'u>, system: &str) -> Outcome<Clock<'u>> { reads.clock(system, reads.times.mission, Counter::PLAIN) }

impl Reader<'_> {
    /// A line with a state.
    fn line(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(MATRIX);
        let block = self.block.get_or_insert_default();
        if t.name == "COMMENT" {
            if t.kind == Kind::Entry { block.comments.push(normalized(t.content)); }
            return Ok(true);
        }
        if t.kind != Kind::Raw { return Ok(false); }
        let system = self.draft.as_ref().and_then(|m| m.time_system).ok_or("no segment is open")?;
        let mut fields = [""; 10];
        let mut n = 0;
        for word in words(t.content) {
            *fields.get_mut(n).ok_or("too many columns")? = word;
            n += 1;
        }
        if n != 7 && n != 10 { return Err(format!("{n} columns instead of 7 or 10")); }
        let date = clock(self.core.reads, system)?.read(fields[0])?;
        let read = |k: usize| vector(&fields[3 * k + 1..3 * k + 4], 1.0e3).ok_or("wrong number");
        block.points.push(Point { date, state: [read(0)?, read(1)?, if n == 10 { read(2)? } else { [0.0; 3] }] });
        block.without_acceleration |= n == 7;
        Ok(true)
    }

    /// Covariances in `KEY = value` files.
    fn matrix_line(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Metadata;
        if t.name == "COVARIANCE" {
            self.in_covariance = t.kind == Kind::Start;
            return Ok(true);
        }
        if t.kind != Kind::Raw {
            if !self.in_covariance { return Ok(false); }
            if self.matrix.is_none() { self.row = 0; } else if self.row > 0 { return Err("incomplete covariance".into()); }
            self.matrix.get_or_insert_with(Matrix::new);
            return self.matrix_entry(t);
        }
        let (row, matrix) = (self.row, self.matrix.as_mut().ok_or("covariance without EPOCH")?);
        let text = normalized(t.content);
        if text.split(' ').count() != row + 1 { return Err(format!("wrong number of columns in row {} of a covariance", row + 1)); }
        for (j, word) in text.split(' ').enumerate() { matrix.set(row, j, 1.0e6 * read_number(word)?); }
        self.row += 1;
        if self.row == 6 { self.end_matrix()?; }
        Ok(true)
    }

    fn end_matrix(&mut self) -> Outcome {
        // an element without content is a start, an entry and an end, of which the last two each add a covariance; the second is `null` in Orekit (F501)
        let m = self.matrix.take().map_or_else(|| self.core.reads.odd("no covariance is open").map(|_| Matrix::new()), Ok)?;
        let covariance = Covariance { comments: m.comments.lines, epoch: m.epoch, frame: m.frame, matrix: m.values };
        self.block.as_mut().ok_or("no segment is open")?.covariances.push(covariance);
        Ok(())
    }

    fn matrix_entry(&mut self, t: &Token) -> Outcome<bool> {
        let m = self.matrix.as_mut().ok_or("no covariance is open")?;
        match t.name {
            "COMMENT" => return Ok(m.comments.add(t)),
            "EPOCH" | "COV_REF_FRAME" if t.kind != Kind::Entry => return Ok(true),
            "EPOCH" => {
                let system = self.draft.as_ref().and_then(|m| m.time_system).ok_or("no segment is open")?;
                m.epoch = Some(clock(self.core.reads, system)?.read(t.content)?);
                m.comments.closed = true;
            }
            "COV_REF_FRAME" => {
                m.frame = Some(FrameName::read(frame_text(t.content), &[FrameKind::Celestial, FrameKind::Orbit, FrameKind::Spacecraft]).name);
                m.comments.closed = true;
            }
            _ => {
                let Some((i, j)) = covariance_key(t.name) else { return Ok(false) };
                if t.kind == Kind::Entry { m.set(i, j, read_value(t, Unit::km(2, (i / 3 + j / 3) as i8))?); }
            }
        }
        Ok(true)
    }

    /// Data of a segment in XML.
    fn block(&mut self, t: &Token) -> Outcome<bool> {
        let block = self.block.as_mut().ok_or("no segment is open")?;
        match (t.name, t.kind) {
            ("COMMENT", Kind::Entry) => block.comments.push(normalized(t.content)),
            ("COMMENT", _) => {}
            ("stateVector", Kind::Start) => {
                self.vector = Some(Vector::default());
                self.core.next = State::Own(VECTOR);
            }
            ("stateVector", _) => {
                let v = self.vector.take().ok_or("no state vector is open")?;
                let without_acceleration = v.values[6..].iter().all(Option::is_none);
                let missing = |k: usize| if k > 5 && without_acceleration { 0.0 } else { f64::NAN };
                block.undated |= v.epoch.is_none();
                let mut point = Point { date: v.epoch.map_or_else(|| self.core.reads.dateless("state vector without EPOCH"), Ok)?, state: [[0.0; 3]; 3] };
                for k in 0..9 { point.state[k / 3][k % 3] = v.values[k].unwrap_or(missing(k)); }
                block.points.push(point);
                block.without_acceleration |= without_acceleration;
                self.core.next = State::Structure;
            }
            ("covarianceMatrix" | "COVARIANCE", Kind::Start) => {
                self.matrix = Some(Matrix::new());
                self.core.next = State::Own(XML_MATRIX);
            }
            ("covarianceMatrix" | "COVARIANCE", _) => {
                self.end_matrix()?;
                self.core.next = State::Structure;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn vector(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(BLOCK);
        let v = self.vector.as_mut().ok_or("no state vector is open")?;
        match t.name {
            "COMMENT" => return Ok(v.comments.add(t)),
            "EPOCH" => if t.kind == Kind::Entry {
                let system = self.draft.as_ref().and_then(|m| m.time_system).ok_or("no segment is open")?;
                v.epoch = Some(clock(self.core.reads, system)?.read(t.content)?);
                v.comments.closed = true;
            },
            name => {
                let Some(k) = ["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT", "X_DDOT", "Y_DDOT", "Z_DDOT"].iter().position(|c| *c == name) else { return Ok(false) };
                if t.kind == Kind::Entry {
                    v.values[k] = Some(read_value(t, Unit::km(1, k as i8 / 3))?);
                    v.comments.closed = true;
                }
            }
        }
        Ok(true)
    }

    fn finish(mut self) -> Result<Oem, String> {
        if self.draft.is_some() && self.block.is_none() { return Err("metadata at the end of the message".into()); }
        if self.draft.is_some() || self.block.is_some() { self.end_data()?; }
        Ok(Oem { header: self.core.finish_header(), metadata: self.metadata, file: self.file })
    }
}

impl Matrix {
    /// In the lower half, what is not given stays NaN.
    fn new() -> Self { Self { comments: Comments::default(), epoch: None, frame: None, values: std::array::from_fn(|i| std::array::from_fn(|j| if j <= i { f64::NAN } else { 0.0 })) } }

    fn set(&mut self, i: usize, j: usize, value: f64) {
        self.comments.closed = true;
        self.values[i][j] = value;
        self.values[j][i] = value;
    }
}

fn frame_of(name: &str, center: &str) -> Frame {
    match name {
        _ if center != "EARTH" => Frame::Other(format!("{name} centred on {center}")),
        "GCRF" | "ICRF" => Frame::Gcrf,
        "EME2000" | "J2000" => Frame::Eme2000,
        "TEME" => Frame::Teme,
        _ => Frame::Other(name.to_string()),
    }
}

/// Row and column of a covariance key such as `CY_DOT_X`.
fn covariance_key(name: &str) -> Option<(usize, usize)> {
    let name = name.strip_prefix('C')?;
    (0..6).rev().find_map(|i| {
        let column = name.strip_prefix(COORDINATES[i])?.strip_prefix('_')?;
        Some((i, COORDINATES[..=i].iter().position(|c| *c == column)?))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_a_segment_needs() {
        let utc = crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let text = "CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = TAI\n\
            START_TIME = 2020-01-01T00:00:00\nSTOP_TIME = 2020-01-01T00:10:00\nMETA_STOP\n2020-01-01T00:00:00 7000 0 0 0 7.5 0\n2020-01-01T00:10:00 0 7000 0 -7.5 0 0\n";
        let read = |text: String| Oem::parse(text.as_bytes(), &utc, 1).map(|m| m.metadata.len());
        assert_eq!(read(text.into()), Ok(1));
        for key in ["START_TIME", "STOP_TIME", "OBJECT_ID"] {
            let without: String = text.lines().filter(|l| !l.starts_with(key)).map(|l| format!("{l}\n")).collect();
            let why = read(without).unwrap_err();
            assert!(why.contains(&format!("{key} is missing")), "{why}");
        }
    }
}
