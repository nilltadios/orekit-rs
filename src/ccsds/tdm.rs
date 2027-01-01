//! Tracking data messages, with the observations in columns.
use super::block::{choice, date, integer, number, text, upper, Block, Context, Key, Table, Type};
use super::dump::{Columns, Dump, Message};
use super::names::FrameKind::Celestial;
use super::times::{Counter, Times};
use super::token::*;
use crate::errors::{Error, Orekit};
use crate::reading::Reading;
use std::cell::Cell;
use crate::units::Unit;
use super::write::{push_value, unwritten, Writer};
use super::Header;
use crate::time::Epoch;
use std::sync::LazyLock;

#[derive(Clone, Debug)]
pub struct Tdm { pub header: Header, pub segments: Vec<Track> }

/// Observations with common metadata, in SI units and radians.
#[derive(Clone, Debug)]
pub struct Track {
    pub metadata: Block,
    pub comments: Vec<String>,
    /// Places in [`KINDS`].
    pub kinds: Vec<u8>,
    pub epochs: Vec<Epoch>,
    pub values: Vec<f64>,
}

/// Names of the kinds of observations.
pub static KINDS: [&str; 47] = [
    "CARRIER_POWER", "DOPPLER_COUNT", "DOPPLER_INSTANTANEOUS", "DOPPLER_INTEGRATED", "PC_N0", "PR_N0", "RECEIVE_PHASE_CT_1", "RECEIVE_PHASE_CT_2",
    "RECEIVE_PHASE_CT_3", "RECEIVE_PHASE_CT_4", "RECEIVE_PHASE_CT_5", "TRANSMIT_PHASE_CT_1", "TRANSMIT_PHASE_CT_2", "TRANSMIT_PHASE_CT_3",
    "TRANSMIT_PHASE_CT_4", "TRANSMIT_PHASE_CT_5", "RANGE", "RECEIVE_FREQ_1", "RECEIVE_FREQ_2", "RECEIVE_FREQ_3", "RECEIVE_FREQ_4", "RECEIVE_FREQ_5",
    "RECEIVE_FREQ", "TRANSMIT_FREQ_1", "TRANSMIT_FREQ_2", "TRANSMIT_FREQ_3", "TRANSMIT_FREQ_4", "TRANSMIT_FREQ_5", "TRANSMIT_FREQ_RATE_1",
    "TRANSMIT_FREQ_RATE_2", "TRANSMIT_FREQ_RATE_3", "TRANSMIT_FREQ_RATE_4", "TRANSMIT_FREQ_RATE_5", "DOR", "VLBI_DELAY", "ANGLE_1", "ANGLE_2", "MAG", "RCS",
    "CLOCK_BIAS", "CLOCK_DRIFT", "STEC", "TROPO_DRY", "TROPO_WET", "PRESSURE", "RHUMIDITY", "TEMPERATURE",
];

static SCALES: LazyLock<[f64; KINDS.len()]> = LazyLock::new(|| KINDS.map(|k| {
    let unit = match k {
        "DOPPLER_INSTANTANEOUS" | "DOPPLER_INTEGRATED" => "km/s",
        "ANGLE_1" | "ANGLE_2" => "°", "RCS" => "m²", "STEC" => "TECU", "PRESSURE" => "hPa", "RHUMIDITY" => "%", "RANGE" => "km",
        _ => "1",
    };
    Unit::parse(unit).map_or(1.0, |u| u.scale)
}));

const RANGE: usize = 16;
const SPEED_OF_LIGHT: f64 = 299792458.0;

static METADATA: Table = Table::new("metadata", &[
    Key::new("TIME_SYSTEM", Type::TimeSystem),
    text("TRACK_ID"), Key::new("DATA_TYPES", Type::Choices(&KINDS)), date("START_TIME"), date("STOP_TIME"),
    text("PARTICIPANT_1"), text("PARTICIPANT_2"), text("PARTICIPANT_3"), text("PARTICIPANT_4"), text("PARTICIPANT_5"), choice("MODE", &["SEQUENTIAL", "SINGLE_DIFF"]),
    Key::new("PATH", Type::Integers(',')), Key::new("PATH_1", Type::Integers(',')),
    Key::new("PATH_2", Type::Integers(',')), text("EPHEMERIS_NAME_1"), text("EPHEMERIS_NAME_2"), text("EPHEMERIS_NAME_3"),
    text("EPHEMERIS_NAME_4"), text("EPHEMERIS_NAME_5"), upper("TRANSMIT_BAND"), upper("RECEIVE_BAND"), integer("TURNAROUND_NUMERATOR"),
    integer("TURNAROUND_DENOMINATOR"), choice("TIMETAG_REF", &["TRANSMIT", "RECEIVE"]), number("INTEGRATION_INTERVAL", "s"), choice("INTEGRATION_REF", &["START", "MIDDLE", "END"]),
    number("FREQ_OFFSET", "Hz"), choice("RANGE_MODE", &["COHERENT", "CONSTANT", "ONE_WAY"]), number("RANGE_MODULUS", "1"), choice("RANGE_UNITS", &["km", "s", "RU"]), choice("ANGLE_TYPE", &["AZEL", "RADEC", "XEYN", "XSYE"]),
    Key::new("REFERENCE_FRAME", Type::Frame(&[Celestial])), upper("INTERPOLATION"), integer("INTERPOLATION_DEGREE"), number("DOPPLER_COUNT_BIAS", "Hz"),
    number("DOPPLER_COUNT_SCALE", "1"), Key::new("DOPPLER_COUNT_ROLLOVER", Type::Flag), number("TRANSMIT_DELAY_1", "s"),
    number("TRANSMIT_DELAY_2", "s"), number("TRANSMIT_DELAY_3", "s"), number("TRANSMIT_DELAY_4", "s"), number("TRANSMIT_DELAY_5", "s"),
    number("RECEIVE_DELAY_1", "s"), number("RECEIVE_DELAY_2", "s"), number("RECEIVE_DELAY_3", "s"), number("RECEIVE_DELAY_4", "s"), number("RECEIVE_DELAY_5", "s"),
    choice("DATA_QUALITY", &["RAW", "VALIDATED", "DEGRADED"]), number("CORRECTION_ANGLE_1", "°"), number("CORRECTION_ANGLE_2", "°"), number("CORRECTION_DOPPLER", "km/s"),
    number("CORRECTION_MAG", "1"), number("CORRECTION_RANGE", "1"), number("CORRECTION_RCS", "m²"), number("CORRECTION_RECEIVE", "Hz"),
    number("CORRECTION_TRANSMIT", "Hz"), number("CORRECTION_ABERRATION_YEARLY", "°"), number("CORRECTION_ABERRATION_DIURNAL", "°"),
    choice("CORRECTIONS_APPLIED", &["YES", "NO"]),
]);

static FORMAT: Format = Format { root: "tdm", version: "CCSDS_TDM_VERS", what: "a tracking data message", since: [2.0, f64::INFINITY], then: State::Structure };

const OBSERVATIONS: u8 = 0;

struct Reader<'u> {
    core: Core<'u>,
    metadata: Option<Block>,
    /// Whether a block of data is open; what follows belongs to it.
    open: bool,
    comments: Comments,
    /// What dates and distances of this segment are given in.
    system: Option<&'static str>,
    range: Option<f64>,
    /// The kind that came after each one the last time.
    after: [u8; KINDS.len()],
    kinds: Vec<u8>,
    epochs: Vec<Epoch>,
    values: Vec<f64>,
    /// Date given on its own for the next observation.
    pending: Option<Epoch>,
    segments: Vec<Track>,
}

impl Tdm {
    /// As in Orekit, a last segment without DATA_STOP is left out, and of two data sections of a segment the last one counts. Read like Orekit, the end of a data section without metadata makes a segment in which there is nothing but comments.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>) -> Outcome<Self> { Self::read(bytes, times, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), metadata: None, open: false, comments: Comments::default(), system: None, range: None, after: [0; KINDS.len()], kinds: Vec::new(), epochs: Vec::new(), values: Vec::new(),
            pending: None, segments: Vec::new(),
        };
        r.read(bytes)?;
        Ok(Self { header: r.core.finish_header(), segments: r.segments })
    }
}

impl Track {
    /// `RANGE_MODULUS` or `CORRECTION_RANGE` in metres. `units` converts numbers in range units, whose size only those know who made the message.
    pub fn metres(&self, key: &str, units: impl FnOnce(f64) -> f64) -> Option<f64> {
        let raw = self.metadata.number(key)?;
        Some(match self.metadata.text("RANGE_UNITS") { Some("km") => raw * 1000.0, Some("s") => raw * SPEED_OF_LIGHT, _ => units(raw) })
    }
}

impl Message for Tdm {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        for s in &self.segments {
            out.block(&s.metadata);
            out.section("data");
            out.comments(&s.comments);
            out.section("distances");
            for key in ["RANGE_MODULUS", "CORRECTION_RANGE"] { if let Some(d) = s.metres(key, |units| units) { out.number(key, d); } }
        }
    }

    fn put(&self, out: &mut Writer) -> Outcome {
        let observations: usize = self.segments.iter().map(|s| s.values.len()).sum();
        out.start(&FORMAT, 29, 2000 * (1 + self.segments.len()) + 80 * observations, &self.header)?;
        self.segments.iter().try_for_each(|s| s.write(out))?;
        out.end();
        Ok(())
    }

    fn columns(&self, i: usize) -> Option<Columns<'_>> {
        self.segments.get(i).map(|s| Columns { epochs: &s.epochs, kinds: &s.kinds, values: &s.values, width: 1 })
    }
}

impl Track {
    fn write(&self, out: &mut Writer) -> Outcome {
        let m = &self.metadata;
        out.time_system(m.text("TIME_SYSTEM").ok_or_else(|| Error::unchecked("metadata without TIME_SYSTEM"))?, None, Counter::PLAIN)?;
        out.enter("segment", "");
        out.enter("metadata", "META");
        out.comments(m.comments());
        out.others(m, &["TRACK_ID", "DATA_TYPES", "TIME_SYSTEM", "START_TIME", "STOP_TIME"]);
        out.required(m, &["PARTICIPANT_1"])?;
        out.others(m, &["PARTICIPANT_2", "PARTICIPANT_3", "PARTICIPANT_4", "PARTICIPANT_5", "MODE"]);
        let paths: &[&str] = match m.text("MODE") { Some("SEQUENTIAL") => &["PATH"], Some(_) => &["PATH_1", "PATH_2"], None => &[] };
        for path in paths { if m.get(path).is_some() { out.others(m, &[path]) } else { out.entry(path, "") } }
        // the other keys are written in the order of the table
        let place = |name| METADATA.position(name).unwrap_or(0);
        for k in &METADATA.keys[place("EPHEMERIS_NAME_1")..] {
            match k.name {
                "INTERPOLATION_DEGREE" if m.get("INTERPOLATION").is_none() => {}
                "INTERPOLATION_DEGREE" => if !out.value(m, k.name, k.name) { return Err(Error::unchecked("INTERPOLATION without INTERPOLATION_DEGREE")); },
                name => out.others(m, &[name]),
            }
        }
        out.exit();
        out.enter("data", "DATA");
        out.comments(&self.comments);
        let range = range_scale(m);
        for ((&kind, &epoch), &value) in self.kinds.iter().zip(&self.epochs).zip(&self.values) {
            let kind = kind as usize;
            let value = value / if kind == RANGE { range.ok_or_else(|| Error::from(Orekit::CcsdsMissingOptionalValue))? } else { SCALES[kind] };
            if out.xml() {
                if value.is_nan() { return Err(unwritten(KINDS[kind])); }
                out.enter("observation", "");
                out.date("EPOCH", Some(epoch));
                out.number(KINDS[kind], value, "");
                out.exit();
                continue;
            }
            out.leaf(KINDS[kind], "", |out| {
                out.push_date(epoch);
                out.text.push(' ');
                push_value(&mut out.text, value);
            });
        }
        out.exit();
        out.exit();
        Ok(())
    }
}

/// Parts of a text between blanks, underscores or control characters.
fn words(text: &str) -> impl Iterator<Item = &str> {
    let mut rest = text;
    let blank = |c: u8| matches!(c, b' ' | b'_' | b'\t'..=b'\r');
    std::iter::from_fn(move || {
        let from = rest.bytes().position(|c| !blank(c))?;
        let to = rest.bytes().skip(from).position(blank).map_or(rest.len(), |n| from + n);
        let word = &rest[from..to];
        rest = &rest[to..];
        Some(word)
    })
}

impl<'u> Reader<'u> {
    fn context(&self) -> Context<'u> { Context { reads: self.core.reads, system: self.system, origin: None, counter: Counter::PLAIN, known: true } }

    fn observe(&mut self, t: &Token) -> Outcome<bool> {
        // messages often have the same kinds of observations in turn
        let last = self.kinds.last().map_or(0, |k| *k as usize);
        let next = self.after[last] as usize;
        let Some(kind) = Some(next).filter(|&k| KINDS[k] == t.name).or_else(|| KINDS.iter().position(|k| *k == t.name)) else { return Ok(false) };
        if t.kind != Kind::Entry { return Ok(true); }
        if !self.open { return Err(Error::unchecked("data without metadata")); }
        self.after[last] = kind as u8;
        let (epoch, value) = match self.pending.take() {
            Some(epoch) => (epoch, t.content),
            None => {
                let mut words = words(t.content);
                let (Some(date), Some(value), None) = (words.next(), words.next(), words.next()) else { return Err(t.wrong()) };
                if self.metadata.is_none() { return Err(Error::unchecked("data without metadata")); }
                (self.context().late_date(date)?, value)
            }
        };
        let value = read_number(t, value)?;
        let scale = if kind == RANGE { self.range.ok_or_else(|| Error::from(Orekit::CcsdsMissingOptionalValue))? } else { SCALES[kind] };
        self.kinds.push(kind as u8);
        self.epochs.push(epoch);
        self.values.push(value * scale);
        self.comments.closed = true;
        Ok(true)
    }
}

/// Metres per unit in which a message gives distances.
fn range_scale(metadata: &Block) -> Option<f64> {
    Some(match metadata.text("RANGE_UNITS")? { "s" => SPEED_OF_LIGHT, "RU" => 1.0, _ => SCALES[RANGE] })
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn start_metadata(&mut self) -> Outcome {
        if self.metadata.is_some() { return Err(elsewhere()); }
        self.metadata = Some(Block::new(&METADATA));
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Structure;
        if self.metadata.is_none() && METADATA.position(t.name).is_none() { return Ok(false); }
        let metadata = self.metadata.as_mut().ok_or_else(|| Error::unchecked("no metadata"))?;
        let context = Context { reads: self.core.reads, system: metadata.time_system(), origin: None, counter: Counter::PLAIN, known: true };
        metadata.take(t, &context)
    }

    fn end_metadata(&mut self) -> Outcome {
        let metadata = self.metadata.as_ref().ok_or_else(|| Error::unchecked("no metadata"))?;
        metadata.require(&["TIME_SYSTEM"])?;
        if ["PARTICIPANT_1", "PARTICIPANT_2", "PARTICIPANT_3", "PARTICIPANT_4", "PARTICIPANT_5"].iter().all(|p| metadata.get(p).is_none()) { return Err(missing("PARTICIPANT_1")); }
        Ok(())
    }

    fn start_data(&mut self) -> Outcome {
        (self.comments, self.pending) = (Comments::default(), None);
        (self.kinds, self.epochs, self.values) = Default::default();
        (self.system, self.range) = self.metadata.as_ref().map_or((None, None), |m| (m.time_system(), range_scale(m)));
        self.open = true;
        self.core.next = State::Own(OBSERVATIONS);
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        let metadata = match self.metadata.take() {
            Some(metadata) => metadata,
            // in Orekit the metadata are null
            None => {
                self.core.reads.odd("data without metadata")?;
                Block::new(&METADATA)
            }
        };
        let comments = std::mem::take(&mut self.comments).lines;
        let (kinds, epochs, values) = (std::mem::take(&mut self.kinds), std::mem::take(&mut self.epochs), std::mem::take(&mut self.values));
        self.segments.push(Track { metadata, comments, kinds, epochs, values });
        (self.open, self.pending) = (false, None);
        Ok(())
    }

    fn own(&mut self, _n: u8, t: &Token) -> Outcome<bool> {
        self.core.next = State::Structure;
        match t.name {
            "COMMENT" => return Ok(self.comments.add(t)),
            "observation" => self.pending = None,
            "EPOCH" if t.kind != Kind::Entry => return Ok(true),
            "EPOCH" => self.pending = {
                if self.metadata.is_none() { return Err(Error::unchecked("data without metadata")); }
                match self.context().date(t) { Err(e) if is_elsewhere(&e) => return Ok(false), date => Some(date?) }
            },
            _ => return offered(self.observe(t)),
        }
        self.comments.closed = true;
        Ok(true)
    }
}
