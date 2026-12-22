//! CCSDS orbit ephemeris messages, as `KEY = value` text or XML.
//!
//! The order in which keys are accepted follows Orekit's parser: each state either takes a token or passes it to the
//! state that was announced as the next one.
use super::units::{Unit, KM, KM2};
use super::xml::{Event, Reader as Xml};
use super::{number, vector, EphemerisFile, Frame, Point, Satellite, Segment};
use crate::time::{DateTime, Epoch, Scale, Utc};

/// An orbit ephemeris message; `metadata` describes the segments of `file` one by one.
#[derive(Clone, Debug)]
pub struct Oem { pub header: Header, pub metadata: Vec<Metadata>, pub file: EphemerisFile }

#[derive(Clone, Debug, Default)]
pub struct Header {
    pub version: f64,
    pub comments: Vec<String>,
    pub classification: Option<String>,
    pub creation_date: Option<Epoch>,
    pub originator: Option<String>,
    pub message_id: Option<String>,
}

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

const VERSION: &str = "CCSDS_OEM_VERS";
const TIME_SYSTEMS: [&str; 7] = ["GPS", "TAI", "TCB", "TDB", "TCG", "TT", "UTC"];
/// Those that need the date of an event of the mission, or Earth orientation data.
const OTHER_TIME_SYSTEMS: [&str; 5] = ["GMST", "MET", "MRT", "SCLK", "UT1"];
const INTERPOLATIONS: [&str; 4] = ["HERMITE", "LAGRANGE", "LINEAR", "PROPAGATE"];
const COORDINATES: [&str; 6] = ["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"];

type Outcome<T = ()> = Result<T, String>;

#[derive(Clone, Copy, PartialEq)]
enum Kind { Start, Stop, Entry, Raw }

/// Part of a message: the start or stop of a section, a key with its value, or a line without key.
struct Token<'a> { kind: Kind, name: &'a str, content: &'a str, unit: Option<Unit> }

#[derive(Clone, Copy)]
enum State { Header, Structure, Metadata, Lines, Matrix, Block, Vector, XmlMatrix, Unexpected }

/// Comments are only accepted at the start of a section.
#[derive(Default)]
struct Comments { lines: Vec<String>, closed: bool }

impl Comments {
    fn add(&mut self, t: &Token) -> bool {
        if t.kind != Kind::Entry { return true; }
        if !self.closed { self.lines.push(normalized(t.content)); }
        !self.closed
    }
}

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
struct Block { comments: Vec<String>, points: Vec<Point>, without_acceleration: bool, covariances: Vec<Covariance> }

#[derive(Default)]
struct Vector { comments: Comments, epoch: Option<Epoch>, values: [Option<f64>; 9] }

struct Matrix { comments: Comments, epoch: Option<Epoch>, frame: Option<String>, values: [[f64; 6]; 6] }

struct Reader<'u> {
    utc: &'u Utc,
    xml: bool,
    default_degree: i32,
    current: State,
    next: State,
    header: Header,
    header_comments: Comments,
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
    /// Data that Orekit drops or leaves undefined without a word are errors here: segments without states, incomplete
    /// covariances and state vectors, and messages without segments.
    pub fn parse(bytes: &[u8], utc: &Utc, default_degree: i32) -> Result<Self, String> {
        let xml = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes).starts_with(b"<?xml");
        let mut reader = Reader {
            utc, xml, default_degree, current: if xml { State::Structure } else { State::Header }, next: State::Unexpected,
            header: Header { version: f64::NAN, ..Header::default() }, header_comments: Comments::default(),
            draft: None, block: None, vector: None, matrix: None, row: 0, in_covariance: false, metadata: Vec::new(), file: EphemerisFile::default(),
        };
        if xml {
            let text = std::str::from_utf8(bytes).map_err(|_| "not UTF-8")?;
            reader.read_xml(text.strip_prefix('\u{feff}').unwrap_or(text))?;
        } else {
            reader.read_lines(&String::from_utf8_lossy(bytes))?;
        }
        reader.finish()
    }
}

impl Reader<'_> {
    fn read_lines(&mut self, text: &str) -> Outcome {
        for (i, line) in text.split('\n').flat_map(|l| l.strip_suffix('\r').unwrap_or(l).split('\r')).enumerate() {
            if line.trim_matches(|c| c <= ' ').is_empty() { continue; }
            line_token(line).and_then(|t| self.process(&t)).map_err(|e| format!("line {}: {e}: {line}", i + 1))?;
        }
        Ok(())
    }

    fn read_xml(&mut self, text: &str) -> Outcome {
        let mut xml = Xml::new(text)?;
        self.read_events(&mut xml).map_err(|e| format!("line {}: {e}", xml.line()))
    }

    fn read_events(&mut self, xml: &mut Xml) -> Outcome {
        let mut content = String::new();
        // name and unit of the element that has just started
        let mut leaf: Option<(&str, Option<String>)> = None;
        while let Some(event) = xml.next()? {
            match event {
                Event::Start { name, attributes } => {
                    let attribute = |key| attributes.iter().find(|a| a.0 == key).map(|a| a.1.clone());
                    content.clear();
                    self.process(&Token { kind: Kind::Start, name, content: "", unit: None })?;
                    if name == "oem" {
                        let (id, version) = (attribute("id").unwrap_or_default(), attribute("version").unwrap_or_default());
                        self.process(&Token { kind: Kind::Entry, name: &id, content: &version, unit: None })?;
                    }
                    leaf = Some((name, attribute("units")));
                }
                Event::Text(text) => if leaf.is_some() { content += &text; },
                Event::End(name) => {
                    if let Some((_, unit)) = leaf.take() && name != "oem" {
                        self.process(&Token { kind: Kind::Entry, name, content: &content, unit: unit.map(|u| read_unit(&u)).transpose()? })?;
                    }
                    self.process(&Token { kind: Kind::Stop, name, content: "", unit: None })?;
                }
            }
        }
        Ok(())
    }

    fn process(&mut self, t: &Token) -> Outcome {
        if t.kind == Kind::Entry && t.content.is_empty() {
            return if t.name == "COMMENT" && self.xml { Err("empty comment".into()) } else if t.name == "COMMENT" { self.pass(t) } else { Ok(()) };
        }
        self.pass(t)
    }

    /// Offers a token to one state after the other.
    fn pass(&mut self, t: &Token) -> Outcome {
        while !self.step(t)? {
            self.current = self.next;
            self.next = State::Unexpected;
        }
        Ok(())
    }

    /// Whether the current state takes the token.
    fn step(&mut self, t: &Token) -> Outcome<bool> {
        match self.current {
            State::Header => self.header(t),
            State::Structure => self.structure(t),
            State::Metadata => self.metadata(t),
            State::Lines => self.line(t),
            State::Matrix => self.matrix_line(t),
            State::Block => self.block(t),
            State::Vector => self.vector(t),
            State::XmlMatrix => { self.next = State::Block; self.matrix_entry(t) }
            State::Unexpected => Err(format!("unexpected {}", if t.name.is_empty() { "line" } else { t.name })),
        }
    }

    fn version(&mut self, t: &Token) -> Outcome<bool> {
        if t.kind != Kind::Entry || t.name != VERSION { return Err("not an orbit ephemeris message".into()); }
        self.header.version = read_number(t.content)?;
        Ok(true)
    }

    fn header(&mut self, t: &Token) -> Outcome<bool> {
        self.next = State::Structure;
        if self.header.version.is_nan() { return self.version(t); }
        let value = || Some(t.content.to_string());
        match t.name {
            "COMMENT" => return Ok(self.header_comments.add(t)),
            "CLASSIFICATION" | "CREATION_DATE" | "ORIGINATOR" | "MESSAGE_ID" if t.kind != Kind::Entry => return Ok(true),
            "CLASSIFICATION" => self.header.classification = value(),
            "CREATION_DATE" => self.header.creation_date = Some(read_date(t.content, Scale::Utc(self.utc))?),
            "ORIGINATOR" => self.header.originator = value(),
            "MESSAGE_ID" => self.header.message_id = value(),
            _ => return Ok(false),
        }
        self.header_comments.closed |= t.name != "MESSAGE_ID";
        Ok(true)
    }

    fn structure(&mut self, t: &Token) -> Outcome<bool> {
        if self.xml {
            if t.name == "oem" { return Ok(true); }
            if self.header.version.is_nan() { return self.version(t); }
        }
        match (t.name, t.kind) {
            ("body" | "segment", _) if self.xml => {}
            ("header", Kind::Start) if self.xml => self.next = State::Header,
            ("header", Kind::Stop) if self.xml => self.check_header()?,
            ("metadata", Kind::Start) if self.xml => self.start_metadata()?,
            ("metadata", Kind::Stop) if self.xml => self.end_metadata()?,
            ("data", Kind::Start) if self.xml => self.start_data()?,
            ("data", Kind::Stop) if self.xml => self.end_data()?,
            ("META", Kind::Start) if !self.xml => self.start_metadata()?,
            ("META", Kind::Stop) if !self.xml => self.end_metadata()?,
            ("DATA", Kind::Start) if !self.xml => self.start_data()?,
            ("DATA", Kind::Stop) if !self.xml => self.end_data()?,
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn check_header(&self) -> Outcome {
        let h = &self.header;
        if h.creation_date.is_none() || h.originator.is_none() { return Err("CREATION_DATE or ORIGINATOR is missing".into()); }
        let recent = h.message_id.is_some() || h.classification.is_some();
        if recent && h.version < 3.0 { return Err("MESSAGE_ID or CLASSIFICATION in a message older than version 3".into()); }
        Ok(())
    }

    fn start_metadata(&mut self) -> Outcome {
        if self.draft.is_some() { self.end_data()?; }
        self.draft = Some(Draft { degree: self.default_degree, ..Draft::default() });
        self.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        self.next = State::Structure;
        let (utc, m) = (self.utc, self.draft.as_mut().ok_or("no segment is open")?);
        let date = |system: Option<&str>| read_date(t.content, scale(system.ok_or("TIME_SYSTEM must come before dates")?, utc));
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
        if let Some(text) = &m.frame_epoch { m.frame_date = Some(read_date(text, scale(system, self.utc))?); }
        let missing = [("OBJECT_NAME", m.object_name.is_none()), ("OBJECT_ID", m.object_id.is_none()), ("CENTER_NAME", m.center.is_none()),
            ("REF_FRAME", m.frame.is_none()), ("START_TIME", m.dates[0].is_none()), ("STOP_TIME", m.dates[1].is_none())];
        if let Some((key, _)) = missing.iter().find(|m| m.1) { return Err(format!("{key} is missing")); }
        self.next = if self.xml { State::Structure } else { State::Lines };
        Ok(())
    }

    fn start_data(&mut self) -> Outcome {
        if self.block.as_ref().is_some_and(|b| !b.points.is_empty()) { return Err("the segment already has data".into()); }
        self.block = Some(Block::default());
        self.next = if self.xml { State::Block } else { State::Metadata };
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        if self.matrix.take().is_some() { return Err("incomplete covariance".into()); }
        let (m, block) = (self.draft.take().ok_or("no segment is open")?, self.block.take().unwrap_or_default());
        if block.points.is_empty() { return Err("segment without states".into()); }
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
            useable: [from, to], interpolation: m.interpolation, degree: m.degree, data_comments: block.comments, covariances: block.covariances,
        });
        Ok(())
    }

    /// A line with a state.
    fn line(&mut self, t: &Token) -> Outcome<bool> {
        self.next = State::Matrix;
        let block = self.block.get_or_insert_default();
        if t.name == "COMMENT" {
            if t.kind == Kind::Entry { block.comments.push(normalized(t.content)); }
            return Ok(true);
        }
        if t.kind != Kind::Raw { return Ok(false); }
        let system = self.draft.as_ref().and_then(|m| m.time_system).ok_or("no segment is open")?;
        let mut fields = [""; 10];
        let mut n = 0;
        for word in t.content.split_ascii_whitespace() {
            *fields.get_mut(n).ok_or("too many columns")? = word;
            n += 1;
        }
        if n != 7 && n != 10 { return Err(format!("{n} columns instead of 7 or 10")); }
        let date = read_date(fields[0], scale(system, self.utc))?;
        let read = |k: usize| vector(&fields[3 * k + 1..3 * k + 4], KM.scale).ok_or("wrong number");
        block.points.push(Point { date, state: [read(0)?, read(1)?, if n == 10 { read(2)? } else { [0.0; 3] }] });
        block.without_acceleration |= n == 7;
        Ok(true)
    }

    /// Covariances in `KEY = value` files.
    fn matrix_line(&mut self, t: &Token) -> Outcome<bool> {
        self.next = State::Metadata;
        if t.name == "COVARIANCE" {
            self.in_covariance = t.kind == Kind::Start;
            return if self.matrix.is_some() { Err("incomplete covariance".into()) } else { Ok(true) };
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
        let m = self.matrix.take().ok_or("no covariance is open")?;
        if m.values.iter().flatten().any(|v| v.is_nan()) { return Err("incomplete covariance".into()); }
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
                m.epoch = Some(read_date(t.content, scale(system, self.utc))?);
                m.comments.closed = true;
            }
            "COV_REF_FRAME" => {
                m.frame = Some(covariance_frame(frame_text(t.content)));
                m.comments.closed = true;
            }
            _ => {
                let Some((i, j)) = covariance_key(t.name) else { return Ok(false) };
                if t.kind == Kind::Entry { m.set(i, j, read_value(t, KM2.per_second((i / 3 + j / 3) as i32))?); }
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
                self.next = State::Vector;
            }
            ("stateVector", _) => {
                let v = self.vector.take().ok_or("no state vector is open")?;
                let without_acceleration = v.values[6..].iter().all(Option::is_none);
                let value = |k: usize| v.values[k].or((k > 5 && without_acceleration).then_some(0.0)).ok_or("incomplete state vector");
                let mut point = Point { date: v.epoch.ok_or("state vector without EPOCH")?, state: [[0.0; 3]; 3] };
                for k in 0..9 { point.state[k / 3][k % 3] = value(k)?; }
                block.points.push(point);
                block.without_acceleration |= without_acceleration;
                self.next = State::Structure;
            }
            ("covarianceMatrix" | "COVARIANCE", Kind::Start) => {
                self.matrix = Some(Matrix::new());
                self.next = State::XmlMatrix;
            }
            ("covarianceMatrix" | "COVARIANCE", _) => {
                self.end_matrix()?;
                self.next = State::Structure;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn vector(&mut self, t: &Token) -> Outcome<bool> {
        self.next = State::Block;
        let v = self.vector.as_mut().ok_or("no state vector is open")?;
        match t.name {
            "COMMENT" => return Ok(v.comments.add(t)),
            "EPOCH" => if t.kind == Kind::Entry {
                let system = self.draft.as_ref().and_then(|m| m.time_system).ok_or("no segment is open")?;
                v.epoch = Some(read_date(t.content, scale(system, self.utc))?);
                v.comments.closed = true;
            },
            name => {
                let Some(k) = ["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT", "X_DDOT", "Y_DDOT", "Z_DDOT"].iter().position(|c| *c == name) else { return Ok(false) };
                if t.kind == Kind::Entry {
                    v.values[k] = Some(read_value(t, KM.per_second(k as i32 / 3))?);
                    v.comments.closed = true;
                }
            }
        }
        Ok(true)
    }

    fn finish(mut self) -> Result<Oem, String> {
        if self.draft.is_some() || self.block.is_some() { self.end_data()?; }
        if self.metadata.is_empty() { return Err("message without segments".into()); }
        self.header.comments = self.header_comments.lines;
        Ok(Oem { header: self.header, metadata: self.metadata, file: self.file })
    }
}

impl Matrix {
    fn new() -> Self { Self { comments: Comments::default(), epoch: None, frame: None, values: [[f64::NAN; 6]; 6] } }

    fn set(&mut self, i: usize, j: usize, value: f64) {
        self.comments.closed = true;
        self.values[i][j] = value;
        self.values[j][i] = value;
    }
}

/// Classifies a line that is not blank.
fn line_token(line: &str) -> Outcome<Token<'_>> {
    const BLANK: [char; 2] = [' ', '\t'];
    let raw = Token { kind: Kind::Raw, name: "", content: line, unit: None };
    let text = line.trim_matches(BLANK);
    let key = &text[..text.bytes().take_while(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'_').count()];
    if !key.starts_with(|c: char| c.is_ascii_uppercase()) { return Ok(raw); }
    let rest = text[key.len()..].trim_start_matches(BLANK);
    let graphic = |value: &str| value.is_empty() || value.starts_with(|c: char| c.is_ascii_graphic());
    if let Some(value) = rest.strip_prefix('=').map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        let (content, unit) = split_unit(value);
        return Ok(Token { kind: Kind::Entry, name: key, content, unit: unit.map(read_unit).transpose()? });
    }
    if let Some(value) = text.strip_prefix("COMMENT").map(|v| v.trim_start_matches(BLANK)) && graphic(value) {
        return Ok(Token { kind: Kind::Entry, name: "COMMENT", content: value, unit: None });
    }
    if key.len() < text.len() { return Ok(raw); }
    for (suffix, kind) in [("_START", Kind::Start), ("_STOP", Kind::Stop)] {
        if let Some(name) = key.strip_suffix(suffix) && !name.is_empty() { return Ok(Token { kind, name, content: "", unit: None }); }
    }
    Ok(raw)
}

/// Separates a unit in brackets from the value before it.
fn split_unit(value: &str) -> (&str, Option<&str>) {
    let found = || {
        let (before, unit) = value.strip_suffix(']')?.rsplit_once('[')?;
        let content = before.trim_end_matches([' ', '\t']);
        let symbol = |c: char| c.is_ascii_alphanumeric() || "-+*×.·/⁄^√⁺⁻µμ⁰¹²³⁴⁵⁶⁷⁸⁹¼½¾⅐⅑⅒⅓⅔⅕⅖⅗⅘⅙⅚⅛⅜⅝⅞%°◦′'″\"#()".contains(c);
        (content.len() < before.len() && !content.is_empty() && unit.chars().all(symbol)).then_some((content, unit))
    };
    found().map_or((value, None), |(content, unit)| (content, Some(unit)))
}

fn read_unit(text: &str) -> Outcome<Unit> { Unit::parse(text).ok_or_else(|| format!("unit {text} is not supported")) }

fn read_number(text: &str) -> Outcome<f64> { number(text).ok_or_else(|| format!("wrong number {text}")) }

/// A number with the unit given in the message, or else the standard one.
fn read_value(t: &Token, standard: Unit) -> Outcome<f64> {
    let unit = t.unit.unwrap_or(standard);
    if (unit.length, unit.time) != (standard.length, standard.time) { return Err(format!("wrong unit for {}", t.name)); }
    Ok(read_number(t.content)? * unit.scale)
}

fn read_time_system(name: &str) -> Outcome<&'static str> {
    if OTHER_TIME_SYSTEMS.contains(&name) { return Err(format!("time system {name} is not supported")); }
    TIME_SYSTEMS.into_iter().find(|s| *s == name).ok_or_else(|| format!("unknown time system {name}"))
}

/// The scale of one of [`TIME_SYSTEMS`].
pub(super) fn scale<'u>(system: &str, utc: &'u Utc) -> Scale<'u> {
    match system {
        "GPS" => Scale::Gps, "TAI" => Scale::Tai, "TCB" => Scale::Tcb, "TDB" => Scale::Tdb, "TCG" => Scale::Tcg, "TT" => Scale::Tt,
        _ => Scale::Utc(utc),
    }
}

fn read_date(text: &str, scale: Scale) -> Outcome<Epoch> {
    let (date, from_utc) = DateTime::parse(text).ok_or_else(|| format!("wrong date {text}"))?;
    Ok(scale.to_epoch_from(&date, from_utc))
}

/// Text with underscores and runs of blanks replaced by single blanks.
fn normalized(text: &str) -> String {
    let blank = |c: char| matches!(c, ' ' | '_' | '\t'..='\r');
    text.split(blank).filter(|w| !w.is_empty()).collect::<Vec<_>>().join(" ").trim_matches(|c| c <= ' ').to_string()
}

fn uppercase(text: &str) -> String { normalized(text).to_uppercase() }

fn frame_text(text: &str) -> String { uppercase(text).replace('-', "").replace(' ', "_") }

/// Orekit's name of a frame tied to the stars or to a celestial body.
fn celestial_frame(name: &str) -> Option<String> {
    const NAMES: [&str; 14] = ["EME2000", "J2000", "GCRF", "GRC", "GTOD", "ICRF", "ITRF", "MCI", "TDR", "TEME", "TOD", "FIXED_EARTH", "WGS84", "TOD_EARTH"];
    const VERSIONS: [i32; 13] = [1988, 1989, 1990, 1991, 1992, 1993, 1994, 1996, 1997, 2000, 2005, 2008, 2014];
    if NAMES.contains(&name) { return Some(name.to_string()); }
    let year: i32 = name.strip_prefix("ITRF")?.parse().ok()?;
    let long = if (88..100).contains(&year) { year + 1900 } else { year };
    // other spellings of a year, such as +2014, are not names of frames
    let known = (VERSIONS.contains(&long) || long == 2020) && (long != year || name.len() == 8);
    known.then(|| format!("ITRF{long}"))
}

/// Name of the frame of a covariance, which can also be tied to the orbit or the spacecraft.
fn covariance_frame(name: String) -> String {
    const EQUIPMENT: [&str; 17] = ["ACC", "ACTUATOR", "AST", "CSS", "DSS", "ESA", "GYRO_FRAME", "GYRO", "IMU_FRAME", "INSTRUMENT", "MTA", "RW", "SA",
        "SC_BODY", "SENSOR", "STARTRACKER", "TAM"];
    if let Some(known) = celestial_frame(&name) { return known; }
    let Some(equipment) = EQUIPMENT.iter().find(|e| name.starts_with(*e)) else { return name };
    let label = &name[equipment.len()..];
    match label.strip_prefix('_').unwrap_or(label) { "" => equipment.to_string(), label => format!("{equipment}_{label}") }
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
