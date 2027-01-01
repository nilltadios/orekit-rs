//! Attitude ephemeris messages: attitudes of satellites as tables of quaternions, angles or spin axes.
use super::block::{date, free, integer, upper, Block, Context, Key, Table, Type, Value};
use super::dump::{Columns, Dump, Message};
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::names::FrameName;
use super::times::{Clock, Times};
use super::token::*;
use crate::errors::{Error, Orekit};
use crate::reading::Reading;
use std::cell::Cell;
use super::turn::{Kind as Sort, Layout, Motion, Order, Series, KINDS, MOST_CONDITIONS};
use crate::units::Unit;
use super::write::{unwritten, Writer};
use super::Header;
use crate::ephemeris::{enough, push_number};
use crate::time::Epoch;
use std::borrow::Cow;

#[derive(Clone, Debug)]
pub struct Aem { pub header: Header, pub segments: Vec<Attitudes> }

/// Attitudes of a satellite, from the outer frame to its own axes.
#[derive(Clone, Debug)]
pub struct Attitudes {
    pub metadata: Block,
    pub comments: Vec<String>,
    pub(super) layout: Layout,
    pub series: Series,
    /// Whether attitudes have no date, but one that is not a number, which there is only in messages read like Orekit. They can neither be written nor interpolated.
    pub undated: bool,
}

const UNDATED: &str = "attitude without EPOCH";

/// What every attitude message says about its satellite.
pub(super) const METADATA_KEYS: [Key; 4] = [Key::new("TIME_SYSTEM", Type::TimeSystem), free("OBJECT_NAME"), Key::new("CENTER_NAME", Type::Center), upper("OBJECT_ID")];
static METADATA: Table = Table::new("metadata", &[
    METADATA_KEYS[0], METADATA_KEYS[1], METADATA_KEYS[2], METADATA_KEYS[3],
    Key::new("REF_FRAME_A", Type::Frame(&[Celestial, Orbit, Spacecraft])).open(), Key::new("REF_FRAME_B", Type::Frame(&[Celestial, Orbit, Spacecraft])).open(),
    Key::new("ATTITUDE_DIR", Type::Test(|t| Some(t.chars().next()? == 'A'))).open(), date("START_TIME"), date("STOP_TIME"), date("USEABLE_START_TIME"),
    date("USEABLE_STOP_TIME"), Key::new("ATTITUDE_TYPE", Type::Named(KINDS)), Key::new("QUATERNION_TYPE", Type::Test(|t| Some(t == "FIRST"))),
    Key::new("EULER_ROT_SEQ", Type::RotationOrder), Key::new("RATE_FRAME", Type::Test(|t| Some(t.chars().last()? == 'A'))),
    Key::new("ANGVEL_FRAME", Type::Frame(&[Celestial, Orbit, Spacecraft])).open(), upper("INTERPOLATION_METHOD"), integer("INTERPOLATION_DEGREE"),
]);

pub(super) static FORMAT: Format = Format { root: "aem", version: "CCSDS_AEM_VERS", what: "an attitude ephemeris message", since: [2.0, 2.0], then: State::Structure };

/// Keys are padded to this width.
pub(super) const WIDTH: usize = 20;
const LINES: u8 = 0;
/// Attitudes in XML, and what is in one.
const PARTS: u8 = 1;
const ENTRY: u8 = 2;

struct Reader<'u> {
    core: Core<'u>,
    metadata: Option<Block>,
    /// How the lines are to be read, once the first of them was found.
    layout: Option<Layout>,
    /// For the dates of the lines.
    clock: Option<Clock<'u>>,
    open: bool,
    comments: Comments,
    epochs: Vec<Epoch>,
    values: Vec<f64>,
    width: usize,
    entry: Option<Entry>,
    segments: Vec<Attitudes>,
    /// How many of the last segments have the same data in Orekit, and whether more is being added to these.
    same: usize,
    resumed: bool,
    /// Whether an attitude of this segment has no date.
    undated: bool,
}

/// An attitude in XML.
struct Entry { epoch: Option<Epoch>, values: [f64; 8] }

impl Aem {
    /// As in Orekit, comments between attitudes in XML and a last segment without DATA_STOP are left out, attitudes with missing
    /// numbers are NaN, and of two data sections of a segment the last one counts. Read like Orekit, attitudes without DATA_START also go to the segment before, whose attitudes this one gets too.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>) -> Outcome<Self> { Self::read(bytes, times, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), metadata: None, layout: None, clock: None, open: false, comments: Comments::default(), epochs: Vec::new(), values: Vec::new(), width: 4,
            entry: None, segments: Vec::new(), same: 0, resumed: false, undated: false,
        };
        r.read(bytes)?;
        r.share();
        Ok(Self { header: r.core.finish_header(), segments: r.segments })
    }

    /// Attitude of a satellite, by its identifier or else its name, interpolated as Orekit does: the rotation goes from the
    /// outer frame of the segment to the axes of the spacecraft, but for messages that give rotations in the other direction
    /// Orekit inverts them once too often. Fails for an unknown satellite or if there are too few attitudes; None outside
    /// of their dates.
    pub fn attitude(&self, satellite: &str, date: Epoch) -> Outcome<Option<Motion>> { self.used(satellite, date)?.at(date) }

    /// The segment from which the attitude of a satellite is taken at a date.
    pub fn used(&self, satellite: &str, date: Epoch) -> Outcome<&Attitudes> {
        let mut found: Option<(Epoch, &Attitudes)> = None;
        for s in self.segments.iter().filter(|s| s.satellite() == satellite) {
            let start = s.check()?;
            // the latest start before the date, or else the earliest; of two that are the same, the segment that comes last
            let better = |old: Epoch| {
                let [old, start, date] = [old, start, date].map(Epoch::chronological);
                match (old <= date, start <= date) { (true, true) => start >= old, (false, false) => start <= old, (_, new) => new }
            };
            if found.is_none_or(|(old, _)| better(old)) { found = Some((start, s)); }
        }
        Ok(found.ok_or_else(|| Error::unchecked("no such satellite"))?.1)
    }
}

impl Message for Aem {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        for s in &self.segments {
            out.block(&s.metadata);
            out.section("data");
            out.comments(&s.comments);
        }
    }

    fn put(&self, out: &mut Writer) -> Outcome {
        let attitudes: usize = self.segments.iter().map(|s| s.series.epochs.len()).sum();
        out.start(&FORMAT, WIDTH, 2000 * (1 + self.segments.len()) + 200 * attitudes, &self.header)?;
        self.segments.iter().try_for_each(|s| s.write(out, self.header.version))?;
        out.end();
        Ok(())
    }

    fn columns(&self, i: usize) -> Option<Columns<'_>> {
        self.segments.get(i).map(|s| s.series.columns())
    }
}

impl Attitudes {
    fn write(&self, out: &mut Writer, version: f64) -> Outcome {
        check_metadata(&self.metadata, version)?;
        if self.undated { return Err(if out.xml() { unwritten("EPOCH") } else { Error::unchecked(UNDATED) }); }
        out.enter("segment", "");
        self.write_metadata(out, version)?;
        out.enter("data", "DATA");
        out.comments(&self.comments);
        for (&epoch, row) in self.series.epochs.iter().zip(self.series.values.chunks_exact(self.series.width)) { self.write_line(out, version < 2.0, epoch, Motion::from_slice(row))?; }
        out.exit();
        out.exit();
        Ok(())
    }

    /// The same metadata without data.
    pub(super) fn emptied(&self) -> Self {
        Self { metadata: self.metadata.clone(), comments: Vec::new(), undated: false, layout: self.layout, series: Series::new(Vec::new(), Vec::new(), self.series.width) }
    }

    /// The frame that is not that of the satellite.
    pub fn outer(&self) -> Option<&FrameName> { outer(&self.metadata) }

    /// First and last date for which the attitudes are meant.
    pub(super) fn span(&self) -> [Option<Epoch>; 2] { [self.start(), self.metadata.date("USEABLE_STOP_TIME").or(self.metadata.date("STOP_TIME"))] }

    pub(super) fn write_line(&self, out: &mut Writer, old: bool, epoch: Epoch, motion: Motion) -> Outcome {
        let units = self.layout.kind.units();
        let (mut values, _) = self.layout.values(motion)?;
        for (v, unit) in values.iter_mut().zip(units) { *v /= unit; }
        if out.xml() { return self.write_entry(out, old, epoch, &values[..units.len()]); }
        out.push_date(epoch);
        for v in &values[..units.len()] {
            out.text.push(' ');
            push_number(&mut out.text, *v);
        }
        out.text.push('\n');
        Ok(())
    }

    /// An attitude in XML.
    fn write_entry(&self, out: &mut Writer, old: bool, epoch: Epoch, values: &[f64]) -> Outcome {
        const TURNS: [&str; 3] = ["rotation1", "rotation2", "rotation3"];
        let kind = self.layout.kind;
        let (group, second) = match kind {
            Sort::Quaternion => (if old { "quaternionState" } else { "quaternionEphemeris" }, ""),
            Sort::QuaternionDerivative => ("quaternionDerivative", if old { "quaternionRate" } else { "quaternionDot" }),
            Sort::QuaternionEulerRates => ("quaternionEulerRate", "rotationRates"),
            Sort::QuaternionRate => ("quaternionAngVel", "angVel"),
            Sort::Euler => ("eulerAngle", ""),
            Sort::EulerDerivative => (if old { "eulerAngleRate" } else { "eulerAngleDerivative" }, "rotationRates"),
            Sort::EulerRate => ("eulerAngleAngVel", ""),
            Sort::Spin => ("spin", ""),
            Sort::Nutation => ("spinNutation", ""),
            Sort::Momentum => ("spinNutationMom", ""),
        };
        // Orekit gives the components of a quaternion the wrong names if the scalar one comes first and there is an angular velocity
        let quaternion: [&str; 4] = if self.layout.scalar_first && kind != Sort::QuaternionRate { ["QC", "Q1", "Q2", "Q3"] } else { ["Q1", "Q2", "Q3", "QC"] };
        let turns = old && matches!(kind, Sort::Euler | Sort::EulerDerivative);
        let first: &[(&str, &str)] = match kind {
            Sort::Quaternion | Sort::QuaternionDerivative | Sort::QuaternionEulerRates | Sort::QuaternionRate => &quaternion.map(|q| (q, "")),
            Sort::Euler | Sort::EulerDerivative | Sort::EulerRate => &[("ANGLE_1", "deg"), ("ANGLE_2", "deg"), ("ANGLE_3", "deg")],
            Sort::Spin | Sort::Nutation | Sort::Momentum => &[("SPIN_ALPHA", "deg"), ("SPIN_DELTA", "deg"), ("SPIN_ANGLE", "deg"), ("SPIN_ANGLE_VEL", "deg/s")],
        };
        let then: &[(&str, &str)] = match kind {
            Sort::QuaternionDerivative => &quaternion.map(|q| (match q { "QC" => "QC_DOT", "Q1" => "Q1_DOT", "Q2" => "Q2_DOT", _ => "Q3_DOT" }, "1/s")),
            Sort::QuaternionEulerRates => &TURNS.map(|t| (t, "deg/s")),
            Sort::QuaternionRate | Sort::EulerRate => &[("ANGVEL_X", "deg/s"), ("ANGVEL_Y", "deg/s"), ("ANGVEL_Z", "deg/s")],
            Sort::EulerDerivative => &[("ANGLE_1_DOT", "deg/s"), ("ANGLE_2_DOT", "deg/s"), ("ANGLE_3_DOT", "deg/s")],
            Sort::Nutation => &[("NUTATION", "deg"), ("NUTATION_PER", "s"), ("NUTATION_PHASE", "deg")],
            Sort::Momentum => &[("MOMENTUM_ALPHA", "deg"), ("MOMENTUM_DELTA", "deg"), ("NUTATION_VEL", "deg/s")],
            Sort::Quaternion | Sort::Euler | Sort::Spin => &[],
        };
        let order = || self.metadata.text("EULER_ROT_SEQ").ok_or_else(|| Error::from(Orekit::CcsdsMissingOptionalValue));
        let around = |out: &mut Writer, rate: bool, values: &[f64]| -> Outcome {
            for ((name, axis), v) in TURNS.iter().zip(order()?.chars()).zip(values) {
                let (attribute, unit) = if rate { (["rate", &format!("{axis}_RATE")], "deg/s") } else { (["angle", &format!("{axis}_ANGLE")], "deg") };
                out.element(name, attribute, unit, |out| push_number(&mut out.text, *v));
            }
            Ok(())
        };
        out.enter("attitudeState", "");
        out.enter(group, "");
        out.date("EPOCH", Some(epoch));
        let section = if turns { "rotationAngles" } else if first.len() == 4 && first[0].0.starts_with('Q') { "quaternion" } else { "" };
        for (section, keys, values) in [(section, first, values), (if turns || first[0].0.starts_with('Q') { second } else { "" }, then, &values[first.len()..])] {
            if keys.is_empty() { continue; }
            if !section.is_empty() { out.enter(section, ""); }
            if section.starts_with("rotation") { around(out, section == "rotationRates", values)?; } else { for ((name, unit), v) in keys.iter().zip(values) { out.leaf(name, unit, |out| push_number(&mut out.text, *v)); } }
            if !section.is_empty() { out.exit(); }
        }
        out.exit();
        out.exit();
        Ok(())
    }

    pub(super) fn write_metadata(&self, out: &mut Writer, version: f64) -> Outcome {
        let (m, kind, old) = (&self.metadata, self.metadata.text("ATTITUDE_TYPE").unwrap_or_default(), version < 2.0);
        check_metadata(m, version)?;
        out.mission_time(m.text("TIME_SYSTEM").ok_or_else(|| Error::unchecked("metadata without TIME_SYSTEM"))?)?;
        out.enter("metadata", "META");
        out.comments(m.comments());
        out.required(m, &["OBJECT_NAME", "OBJECT_ID"])?;
        out.others(m, &["CENTER_NAME"]);
        out.required(m, &["REF_FRAME_A", "REF_FRAME_B"])?;
        if old { out.entry("ATTITUDE_DIR", if m.flag("ATTITUDE_DIR") == Some(false) { "B2A" } else { "A2B" }); }
        out.required(m, &["TIME_SYSTEM", "START_TIME"])?;
        out.others(m, &["USEABLE_START_TIME", "USEABLE_STOP_TIME"]);
        out.required(m, &["STOP_TIME"])?;
        // the first of two texts for the same kind is that of version 1
        let mut texts = KINDS.iter().filter(|k| k.1 == kind).map(|k| k.0);
        out.entry("ATTITUDE_TYPE", if old { texts.next() } else { texts.next_back() }.ok_or_else(|| Error::unchecked("metadata without ATTITUDE_TYPE"))?);
        if old && matches!(kind, "QUATERNION" | "QUATERNION_DERIVATIVE" | "QUATERNION_ANGVEL") { out.entry("QUATERNION_TYPE", if self.layout.scalar_first { "FIRST" } else { "LAST" }); }
        if kind.starts_with("EULER") || kind == "QUATERNION_EULER_RATES" {
            let order = m.text("EULER_ROT_SEQ").ok_or_else(|| Error::from(Orekit::CcsdsMissingOptionalValue))?;
            if old { out.entry("EULER_ROT_SEQ", &order.replace('X', "1").replace('Y', "2").replace('Z', "3")); } else { out.entry("EULER_ROT_SEQ", order); }
        }
        if old && kind == "EULER_ANGLE_DERIVATIVE" { out.entry("RATE_FRAME", if m.flag("RATE_FRAME") == Some(true) { "REF_FRAME_A" } else { "REF_FRAME_B" }); }
        if kind.ends_with("ANGVEL") && !out.value(m, "ANGVEL_FRAME", "ANGVEL_FRAME") { return Err(Orekit::CcsdsMissingOptionalValue.into()); }
        if m.get("INTERPOLATION_METHOD").is_some() {
            out.others(m, &["INTERPOLATION_METHOD"]);
            out.entry("INTERPOLATION_DEGREE", &(self.samples() - 1).to_string());
        }
        out.exit();
        Ok(())
    }

    pub fn satellite(&self) -> &str { self.metadata.text("OBJECT_ID").filter(|id| *id != "UNKNOWN").or(self.metadata.text("OBJECT_NAME")).unwrap_or("UNKNOWN") }

    /// First date for which the attitudes are meant.
    fn start(&self) -> Option<Epoch> { self.metadata.date("USEABLE_START_TIME").or(self.metadata.date("START_TIME")) }

    pub(super) fn samples(&self) -> i64 { self.metadata.integer("INTERPOLATION_DEGREE").unwrap_or(1) as i64 + 1 }

    /// The start, if the segment can be interpolated.
    fn check(&self) -> Outcome<Epoch> {
        if self.metadata.text("ATTITUDE_TYPE").is_none() { return Err(Error::unchecked("metadata without ATTITUDE_TYPE")); }
        let (n, found) = (self.samples(), self.series.epochs.len());
        enough(found, n)?;
        if n as usize * 2 > MOST_CONDITIONS { return Err(Error::refused(format!("interpolation through {n} attitudes is not supported"))); }
        if self.undated { return Err(Error::unchecked(UNDATED)); }
        self.start().ok_or_else(|| Error::unchecked("metadata without START_TIME"))
    }

    /// The attitude at a date from this segment alone, see [`Aem::attitude`].
    pub fn at(&self, date: Epoch) -> Outcome<Option<Motion>> {
        if self.metadata.require(&["REF_FRAME_A", "REF_FRAME_B"]).is_err() { return Ok(None); }
        let found = self.series.at(date, self.samples() as usize, self.layout.kind.has_rates())?;
        Ok(found.map(|m| if self.layout.to_body { m } else { m.revert() }))
    }
}

/// Of both frames of an attitude, the one that is not that of the satellite.
pub(super) fn outer(block: &Block) -> Option<&FrameName> {
    block.frame(if block.frame("REF_FRAME_A").is_some_and(|f| f.kind == Spacecraft) { "REF_FRAME_B" } else { "REF_FRAME_A" })
}

/// Reads the key REF_FRAME_B, of which the kinds of frames depend on the other frame, for which a message has the name `key`.
pub(super) fn second_frame(block: &mut Block, t: &Token, key: &str) -> Outcome {
    let first = block.frame("REF_FRAME_A").ok_or_else(|| missing(key))?;
    let allowed: &[_] = if first.kind == Spacecraft { &[Celestial, Orbit] } else { &[Spacecraft] };
    block.set("REF_FRAME_B", Value::Frame(FrameName::read(frame_text(t.content), allowed)));
    Ok(())
}

/// Checks the direction and that one of both frames, which have the names `keys` in the message, is that of the spacecraft; the other one may still be missing.
pub(super) fn check_frames(block: &Block, keys: [&str; 2], direction: &str, version: f64) -> Outcome {
    let frames = ["REF_FRAME_A", "REF_FRAME_B"].map(|name| block.frame(name).map(|f| (f.kind == Spacecraft, f)));
    match frames {
        [None, None | Some((false, _))] => return Err(missing(keys[0])),
        [Some((false, _)), None] => return Err(missing(keys[1])),
        [Some((false, _)), Some((false, b))] => return Err(Error::new(Orekit::CcsdsInvalidFrame, [b.name.as_str().into()])),
        _ => {}
    }
    if version < 2.0 { block.require(&[direction]) }
        else if block.flag(direction) == Some(false) { Err(Error::new(Orekit::CcsdsKeywordNotAllowedInVersion, [direction.into(), version.into()])) } else { Ok(()) }
}

/// Checks that both frames are there, and only one of them that of the spacecraft.
pub(super) fn check_outer(block: &Block, keys: [&str; 2]) -> Outcome {
    let [a, b] = ["REF_FRAME_A", "REF_FRAME_B"].map(|name| block.frame(name));
    let (a, b) = (a.ok_or_else(|| missing(keys[0]))?, b.ok_or_else(|| missing(keys[1]))?);
    if a.kind == Spacecraft && b.kind == Spacecraft { Err(Error::new(Orekit::CcsdsInvalidFrame, [b.name.as_str().into()])) } else { Ok(()) }
}

/// Whether the rotations go from the outer frame to the spacecraft.
pub(super) fn to_body(block: &Block, direction: &str) -> Outcome<bool> {
    Ok(block.flag(direction).unwrap_or(true) == (block.frame("REF_FRAME_B").ok_or_else(|| Error::unchecked("attitude without REF_FRAME_B"))?.kind == Spacecraft))
}

/// What must be there at the end of the metadata, and when they are written: without a line for the end they can be read unchecked.
fn check_metadata(m: &Block, version: f64) -> Outcome {
    m.require(&["TIME_SYSTEM", "OBJECT_NAME", "OBJECT_ID"])?;
    const FRAMES: [&str; 2] = ["REF_FRAME_A", "REF_FRAME_B"];
    check_frames(m, FRAMES, "ATTITUDE_DIR", version)?;
    m.require(&["ATTITUDE_TYPE"])?;
    match m.text("ATTITUDE_TYPE") {
        Some("QUATERNION" | "QUATERNION_DERIVATIVE") if version < 2.0 => m.require(&["QUATERNION_TYPE"])?,
        Some("EULER_ANGLE_DERIVATIVE") if version < 2.0 => m.require(&["RATE_FRAME"])?,
        Some("QUATERNION_ANGVEL") if version >= 2.0 => m.require(&["ANGVEL_FRAME"])?,
        _ => {}
    }
    if let Some("EULER_ANGLE" | "EULER_ANGLE_DERIVATIVE") = m.text("ATTITUDE_TYPE") { m.require(&["EULER_ROT_SEQ"])?; }
    check_outer(m, FRAMES)?;
    m.require(&["START_TIME", "STOP_TIME"])?;
    if version >= 2.0 && m.flag("QUATERNION_TYPE") == Some(true) { return Err(Error::new(Orekit::CcsdsKeywordNotAllowedInVersion, ["QUATERNION_TYPE".into(), version.into()])); }
    Ok(())
}

impl Reader<'_> {
    fn layout(&mut self) -> Outcome<Layout> {
        // the one before does not count for lines after the end of its data
        if let Some(layout) = self.layout.filter(|_| self.metadata.is_some()) { return Ok(layout); }
        let m = self.metadata.as_ref().ok_or_else(|| Error::unchecked("data without metadata"))?;
        let kind = m.text("ATTITUDE_TYPE").and_then(Sort::new).ok_or_else(|| unwritten("ATTITUDE_TYPE"))?;
        let body_rate = m.flag("RATE_FRAME").unwrap_or(false) != (m.frame("REF_FRAME_A").ok_or_else(|| Error::unchecked("attitude without REF_FRAME_A"))?.kind == Spacecraft);
        let layout = Layout {
            kind, scalar_first: m.flag("QUATERNION_TYPE").unwrap_or(false),
            to_body: to_body(m, "ATTITUDE_DIR")?, order: m.text("EULER_ROT_SEQ").and_then(Order::new), body_rate,
        };
        // the zero acceleration of an inverted motion can have signs
        let width = if layout.to_body || layout.kind.width() == 4 { layout.kind.width() } else { 10 };
        if self.epochs.is_empty() { self.width = width; } else if self.width != width {
            self.core.reads.odd("ATTITUDE_TYPE changes among the data")?;
            // the columns that are not there stand for 0
            let wide = |row: &[f64]| -> [f64; 10] { std::array::from_fn(|i| row.get(i).copied().unwrap_or(0.0)) };
            self.values = self.values.chunks_exact(self.width).flat_map(wide).collect();
            self.width = 10;
        }
        self.layout = Some(layout);
        Ok(layout)
    }

    /// Goes on with the data of the segment before, as Orekit does where DATA_START is missing.
    fn resume(&mut self) -> Outcome {
        if self.resumed { return Ok(()); }
        let Some(before) = self.segments.last() else { return Ok(()) };
        self.core.reads.odd("data without DATA_START, which Orekit joins with those of the segment before")?;
        self.undated = before.undated;
        (self.epochs, self.values, self.width) = (before.series.epochs.clone(), before.series.values.clone(), before.series.width);
        self.comments = Comments { lines: before.comments.clone(), closed: !self.epochs.is_empty() };
        self.resumed = true;
        Ok(())
    }

    /// Gives the segments before what was added to their data.
    fn share(&mut self) {
        if !std::mem::take(&mut self.resumed) { return; }
        let series = Series::new(std::mem::take(&mut self.epochs), std::mem::take(&mut self.values), self.width);
        let comments = std::mem::take(&mut self.comments).lines;
        for s in self.segments.iter_mut().rev().take(self.same) { (s.series, s.comments, s.undated) = (series.clone(), comments.clone(), self.undated); }
    }

    fn push(&mut self, epoch: Epoch, values: &[f64]) -> Outcome {
        let motion = self.layout()?.motion(values)?.to_array();
        if !self.open && !self.resumed { return Err(Error::unchecked("data without metadata")); }
        self.epochs.push(epoch);
        self.values.extend_from_slice(&motion[..self.width]);
        self.comments.closed = true;
        Ok(())
    }

    fn date(&mut self, t: &Token, text: &str) -> Outcome<Epoch> {
        let clock = match self.clock {
            Some(clock) => clock,
            None => {
                let context = Context::mission(self.core.reads, self.metadata.as_ref());
                if context.system.is_none() && t.kind == Kind::Raw { return Err(Error::unchecked("a date without TIME_SYSTEM")); }
                context.clock(t)?
            }
        };
        self.clock = Some(clock);
        clock.read(text)
    }

    fn line(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Structure;
        if t.name == "COMMENT" {
            if self.open || self.resumed { return Ok(self.comments.add(t)); }
            // Orekit adds it to the segment before if that has no attitudes
            if self.same > 1 {
                self.resume()?;
                return Ok(self.comments.add(t));
            }
            let before = self.segments.last_mut().ok_or_else(|| Error::unchecked("a comment before the data"))?;
            let mut comments = Comments { lines: std::mem::take(&mut before.comments), closed: !before.series.epochs.is_empty() };
            let added = comments.add(t);
            before.comments = comments.lines;
            return Ok(added);
        }
        if t.kind != Kind::Raw { return Ok(false); }
        if !self.open { self.resume()?; }
        let units = self.layout()?.kind.units();
        let mut words = words(t.content);
        let epoch = self.date(t, words.next().unwrap_or_default()).map_err(|e| in_line(e, t, t.content))?;
        let (mut values, mut n) = ([0.0; 8], 0);
        for word in words {
            if n == units.len() { return Err(Error::unchecked("too many columns")); }
            values[n] = plain_number(word).map_err(|_| t.wrong_line(t.content))? * units[n];
            n += 1;
        }
        self.push(epoch, &values[..n])?;
        Ok(true)
    }

    fn part(&mut self, t: &Token) -> Outcome<bool> {
        match (t.name, t.kind) {
            ("COMMENT", _) => { self.comments.add(t); }
            ("attitudeState", Kind::Start) => {
                self.entry = Some(Entry { epoch: None, values: [f64::NAN; 8] });
                self.core.next = State::Own(ENTRY);
            }
            ("attitudeState", _) => {
                let entry = self.entry.take().ok_or_else(|| Error::unchecked("no attitude is open"))?;
                let n = self.layout()?.kind.units().len();
                self.undated |= entry.epoch.is_none();
                let epoch = entry.epoch.map_or_else(|| self.core.reads.dateless(UNDATED), Ok)?;
                self.push(epoch, &entry.values[..n])?;
                self.core.next = State::Structure;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn entry(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(PARTS);
        const GROUPS: [&str; 18] = ["quaternionState", "quaternionEphemeris", "quaternionDerivative", "quaternionEulerRate", "quaternionAngVel", "eulerAngle", "eulerAngleRate",
            "eulerAngleDerivative", "eulerAngleAngVel", "spin", "spinNutation", "spinNutationMom", "quaternion", "quaternionRate", "quaternionDot", "rotationAngles",
            "rotationRates", "angVel"];
        if GROUPS.contains(&t.name) || t.name == "EPOCH" && t.kind != Kind::Entry { return Ok(true); }
        if t.name == "EPOCH" {
            let epoch = match self.date(t, t.content) { Err(e) if is_elsewhere(&e) => return Ok(false), date => date? };
            self.entry.as_mut().ok_or_else(|| Error::unchecked("no attitude is open"))?.epoch = Some(epoch);
            return Ok(true);
        }
        let Some((place, unit)) = place(t.name) else { return Ok(false) };
        if t.kind != Kind::Entry { return Ok(true); }
        let value = read_value(t, Unit::parse(unit).unwrap_or(Unit::ONE), unit)?;
        let layout = self.layout()?;
        let values = &mut self.entry.as_mut().ok_or_else(|| Error::unchecked("no attitude is open"))?.values;
        let with_quaternion = matches!(layout.kind, Sort::QuaternionRate | Sort::QuaternionEulerRates);
        let i = match place {
            Place::At(i) => i,
            Place::Quaternion(i) => if layout.scalar_first { i } else { i / 4 * 4 + (i + 3) % 4 },
            Place::Rate(i) => if layout.kind == Sort::QuaternionRate { i + 1 } else { i },
            Place::Around(axis, rate) => {
                let first = if !rate { 0 } else if with_quaternion { 4 } else { 3 };
                let Some(order) = layout.order else { return Ok(true) };
                match (0..3).filter(|&i| order.axis(i) == axis).map(|i| first + i).find(|&i| values[i].is_nan()) {
                    Some(i) => i,
                    None if rate => return Ok(true),
                    None => return Err(Error::unchecked("no place for an angle")),
                }
            }
        };
        values[i] = value;
        Ok(true)
    }
}

/// Where a number of an attitude in XML belongs among the columns of the text format.
enum Place {
    At(usize),
    /// A component of a quaternion or its derivative, which follows it, the scalar one being the first.
    Quaternion(usize),
    /// After the angles or the quaternion.
    Rate(usize),
    /// The first free angle, or rate, around an axis.
    Around(usize, bool),
}

fn place(name: &str) -> Option<(Place, &'static str)> {
    use Place::*;
    Some(match name {
        "QC" => (Quaternion(0), "1"), "Q1" => (Quaternion(1), "1"), "Q2" => (Quaternion(2), "1"), "Q3" => (Quaternion(3), "1"),
        "QC_DOT" => (Quaternion(4), "1/s"), "Q1_DOT" => (Quaternion(5), "1/s"), "Q2_DOT" => (Quaternion(6), "1/s"), "Q3_DOT" => (Quaternion(7), "1/s"),
        "ANGVEL_X" => (Rate(3), "°/s"), "ANGVEL_Y" => (Rate(4), "°/s"), "ANGVEL_Z" => (Rate(5), "°/s"),
        "ANGLE_1" | "SPIN_ALPHA" => (At(0), "°"), "ANGLE_2" | "SPIN_DELTA" => (At(1), "°"), "ANGLE_3" | "SPIN_ANGLE" => (At(2), "°"),
        "ANGLE_1_DOT" | "SPIN_ANGLE_VEL" => (At(3), "°/s"), "ANGLE_2_DOT" => (At(4), "°/s"), "ANGLE_3_DOT" => (At(5), "°/s"),
        "X_ANGLE" => (Around(0, false), "°"), "Y_ANGLE" => (Around(1, false), "°"), "Z_ANGLE" => (Around(2, false), "°"),
        "X_RATE" => (Around(0, true), "°/s"), "Y_RATE" => (Around(1, true), "°/s"), "Z_RATE" => (Around(2, true), "°/s"),
        "NUTATION" | "MOMENTUM_ALPHA" => (At(4), "°"), "NUTATION_PER" => (At(5), "s"), "MOMENTUM_DELTA" => (At(5), "°"),
        "NUTATION_PHASE" => (At(6), "°"), "NUTATION_VEL" => (At(6), "°/s"),
        _ => return None,
    })
}

/// Elements such as `<rotation1 angle="X_ANGLE">`, whose attribute has the key.
pub(super) fn rotation_element<'a>(name: &'a str, attributes: &[(&str, String)]) -> Option<Cow<'a, str>> {
    if !matches!(name, "rotation1" | "rotation2" | "rotation3") { return None; }
    let find = |key: &str| attributes.iter().find(|a| a.0 == key).map(|a| a.1.clone());
    Some(find("angle").or_else(|| find("rate")).unwrap_or_default().into())
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn element<'a>(&self, name: &'a str, attributes: &[(&str, String)]) -> Cow<'a, str> {
        rotation_element(name, attributes).unwrap_or_else(|| user_element(name, attributes))
    }

    fn start_metadata(&mut self) -> Outcome {
        if self.metadata.is_some() { return Err(elsewhere()); }
        let mut metadata = Block::new(&METADATA);
        metadata.set("INTERPOLATION_DEGREE", Value::Integer(1));
        self.metadata = Some(metadata);
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = if self.core.xml { State::Structure } else { State::Own(LINES) };
        (self.layout, self.clock) = (None, None);
        if t.kind == Kind::Raw { return Ok(false); }
        if self.metadata.is_none() && t.name != "COMMENT" && METADATA.position(t.name).is_none() { return Ok(false); }
        let metadata = self.metadata.as_mut().ok_or_else(|| Error::unchecked("no metadata"))?;
        if t.name == "REF_FRAME_B" && t.kind == Kind::Entry { return second_frame(metadata, t, "REF_FRAME_A").map(|_| true); }
        let context = Context::mission(self.core.reads, Some(metadata));
        metadata.take(t, &context)
    }

    fn end_metadata(&mut self) -> Outcome {
        check_metadata(self.metadata.as_ref().ok_or_else(|| Error::unchecked("no metadata"))?, self.core.header.version)
    }

    fn start_data(&mut self) -> Outcome {
        self.share();
        (self.comments, self.open, self.layout, self.undated) = (Comments::default(), true, None, false);
        (self.epochs, self.values) = Default::default();
        self.core.next = if self.core.xml { State::Own(PARTS) } else { State::Metadata };
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        // Orekit ignores the end of data that belong to nothing
        if self.metadata.is_none() {
            self.open = false;
            return Ok(());
        }
        if self.open { self.same = 0; } else {
            if self.segments.is_empty() { return Err(Error::unchecked("end of data without start")); }
            self.resume()?;
        }
        let layout = match self.layout() {
            // without a line that uses them, Orekit does not see that the metadata have no end and are incomplete
            Err(_) if self.layout.is_none() => {
                self.core.reads.odd("incomplete metadata without attitudes")?;
                Layout { kind: Sort::Quaternion, scalar_first: false, to_body: true, order: None, body_rate: false }
            }
            layout => layout?,
        };
        let metadata = self.metadata.take().ok_or_else(|| Error::unchecked("data without metadata"))?;
        self.same += 1;
        if self.resumed {
            // the data follow below
            self.segments.push(Attitudes { metadata, comments: Vec::new(), undated: self.undated, layout, series: Series::new(Vec::new(), Vec::new(), self.width) });
            self.share();
            return Ok(());
        }
        let series = Series::new(std::mem::take(&mut self.epochs), std::mem::take(&mut self.values), self.width);
        self.segments.push(Attitudes { metadata, comments: std::mem::take(&mut self.comments).lines, undated: self.undated, layout, series });
        self.open = false;
        Ok(())
    }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        match n { LINES => self.line(t), PARTS => self.part(t), _ => self.entry(t) }
    }
}
