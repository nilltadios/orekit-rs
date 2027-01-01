//! Attitude parameter messages: the attitude of a satellite at one date, in one or more forms, with its manoeuvres.
use super::aem::{check_frames, check_outer, outer, rotation_element, second_frame, to_body, METADATA_KEYS};
use super::block::{date, number, same, Block, Context, Key, Table, Type, Value};
use super::dump::{Columns, Dump, Message};
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::names::FrameName;
use super::times::Times;
use super::token::*;
use crate::errors::{Error, Orekit};
use crate::reading::Reading;
use std::cell::Cell;
use super::turn::{Kind as Sort, Layout, Motion, Order};
use super::write::{unwritten, Writer};
use super::Header;
use crate::time::{Epoch, TimeOffset};
use std::borrow::Cow;

/// An attitude parameter message. Orekit accepts more than one segment in XML.
#[derive(Clone, Debug)]
pub struct Apm { pub header: Header, pub segments: Vec<Pose> }

/// The attitude in a segment.
#[derive(Clone, Debug)]
pub struct Pose {
    pub metadata: Block,
    pub comments: Vec<String>,
    /// `None` only in a message read like Orekit that has no date.
    pub epoch: Option<Epoch>,
    pub quaternion: Option<Block>,
    pub euler: Option<Block>,
    pub velocity: Option<Block>,
    pub spin: Option<Block>,
    pub inertia: Option<Block>,
    pub maneuvers: Vec<Block>,
    /// [`Motion::to_array`] of the attitude, nothing if there are only moments of inertia.
    motion: Vec<f64>,
}

static METADATA: Table = Table::new("metadata", &METADATA_KEYS);

const ANY: Type = Type::Frame(&[Celestial, Orbit, Spacecraft]);
const DIRECTION: Type = Type::Test(|t| Some(t.chars().next()? == 'A'));
const FRAME_A: Key = Key::new("REF_FRAME_A", ANY).open();
const FRAME_B: Key = Key::new("REF_FRAME_B", ANY).open();

static QUATERNION: Table = Table::new("quaternion", &[
    FRAME_A, FRAME_B, Key::new("Q_DIR", DIRECTION).open(), number("Q1", "1"), number("Q2", "1"), number("Q3", "1"), number("QC", "1"),
    number("Q1_DOT", "1/s"), number("Q2_DOT", "1/s"), number("Q3_DOT", "1/s"), number("QC_DOT", "1/s"),
    same("Q_FRAME_A", "REF_FRAME_A").open(), same("Q_FRAME_B", "REF_FRAME_B").open(),
]);
/// Angles that are given by the names of their axes are moved to those with numbers.
static EULER: Table = Table::new("Euler angles", &[
    FRAME_A, FRAME_B, Key::new("EULER_DIR", DIRECTION).open(), Key::new("EULER_ROT_SEQ", Type::RotationOrder),
    Key::new("RATE_FRAME", Type::Test(|t| Some(t.chars().last()? == 'A'))), number("ANGLE_1", "°"), number("ANGLE_2", "°"), number("ANGLE_3", "°"),
    number("ANGLE_1_DOT", "°/s"), number("ANGLE_2_DOT", "°/s"), number("ANGLE_3_DOT", "°/s"),
    same("EULER_FRAME_A", "REF_FRAME_A").open(), same("EULER_FRAME_B", "REF_FRAME_B").open(),
    number("X_ANGLE", "°"), number("Y_ANGLE", "°"), number("Z_ANGLE", "°"), number("X_RATE", "°/s"), number("Y_RATE", "°/s"), number("Z_RATE", "°/s"),
]);
static VELOCITY: Table = Table::new("angular velocity", &[
    FRAME_A, FRAME_B, Key::new("ANGVEL_FRAME", ANY).open(), number("ANGVEL_X", "°/s"), number("ANGVEL_Y", "°/s"), number("ANGVEL_Z", "°/s"),
]);
static SPIN: Table = Table::new("spin", &[
    FRAME_A, FRAME_B, Key::new("SPIN_DIR", DIRECTION).open(), number("SPIN_ALPHA", "°"), number("SPIN_DELTA", "°"), number("SPIN_ANGLE", "°"),
    number("SPIN_ANGLE_VEL", "°/s"), number("NUTATION", "°"), number("NUTATION_PER", "s"), number("NUTATION_PHASE", "°"), number("MOMENTUM_ALPHA", "°"),
    number("MOMENTUM_DELTA", "°"), number("NUTATION_VEL", "°/s"),
    same("SPIN_FRAME_A", "REF_FRAME_A").open(), same("SPIN_FRAME_B", "REF_FRAME_B").open(),
]);
static INERTIA: Table = Table::new("inertia", &[
    Key::new("INERTIA_REF_FRAME", Type::Frame(&[Spacecraft])).open(), number("IXX", "kg.m²"), number("IYY", "kg.m²"), number("IZZ", "kg.m²"), number("IXY", "kg.m²"),
    number("IXZ", "kg.m²"), number("IYZ", "kg.m²"),
    same("I11", "IXX"), same("I22", "IYY"), same("I33", "IZZ"), same("I12", "IXY"), same("I13", "IXZ"), same("I23", "IYZ"),
]);
static MANEUVER: Table = Table::new("maneuver", &[
    date("MAN_EPOCH_START"), number("MAN_DURATION", "s"), Key::new("MAN_REF_FRAME", ANY), number("MAN_TOR_1", "N.m"), number("MAN_TOR_2", "N.m"),
    number("MAN_TOR_3", "N.m"), number("MAN_DELTA_MASS", "kg"),
    same("MAN_TOR_X", "MAN_TOR_1"), same("MAN_TOR_Y", "MAN_TOR_2"), same("MAN_TOR_Z", "MAN_TOR_3"),
]);

static FORMAT: Format = Format { root: "apm", version: "CCSDS_APM_VERS", what: "an attitude parameter message", since: [2.0, 2.0], then: State::Metadata };

/// Tables of the blocks in their order in the first version of the text format, and names of these blocks.
static TABLES: [&Table; 6] = [&QUATERNION, &EULER, &VELOCITY, &SPIN, &INERTIA, &MANEUVER];
const QUATERNIONS: usize = 0;
const EULERS: usize = 1;
const SPINS: usize = 3;
const MANEUVERS: usize = 5;
const NAMES: [(&str, usize); 15] = [
    ("QUAT", 0), ("quaternionState", 0), ("EULER", 1), ("eulerAngleState", 1), ("eulerElementsThree", 1), ("ANGVEL", 2), ("angularVelocity", 2), ("SPIN", 3),
    ("spin", 3), ("eulerElementsSpin", 3), ("INERTIA", 4), ("inertia", 4), ("spacecraftParameters", 4), ("MAN", 5), ("maneuverParameters", 5),
];
/// States before the blocks of the text format, and between those that have names.
const DATA: u8 = 10;
const PARTS: u8 = 11;

struct Reader<'u> {
    core: Core<'u>,
    metadata: Option<Block>,
    open: bool,
    comments: Comments,
    epoch: Option<Epoch>,
    blocks: [Option<Block>; 6],
    maneuvers: Vec<Block>,
    segments: Vec<Pose>,
}

impl Apm {
    /// As in Orekit, angles that do not fit to the sequence of rotations are left out, and a segment has the manoeuvres of
    /// those before it, and their date if it has none. A message without a date is an error, unless it is read like Orekit.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>) -> Outcome<Self> { Self::read(bytes, times, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), metadata: None, open: false, comments: Comments::default(), epoch: None, blocks: Default::default(),
            maneuvers: Vec::new(), segments: Vec::new(),
        };
        r.read(bytes)?;
        r.end_data()?;
        r.core.note(|| crate::gnss::Lines(&String::from_utf8_lossy(bytes)).count());
        Ok(Self { header: r.core.finish_header(), segments: r.segments })
    }
}

impl Message for Apm {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        for s in &self.segments {
            out.block(&s.metadata);
            out.section("data");
            out.comments(&s.comments);
            out.date("EPOCH", s.epoch.unwrap_or(Epoch(TimeOffset::NAN)));
            [&s.quaternion, &s.euler, &s.velocity, &s.spin, &s.inertia].into_iter().flatten().chain(&s.maneuvers).for_each(|b| out.block(b));
        }
    }

    fn put(&self, out: &mut Writer) -> Outcome {
        out.start(&FORMAT, 17, 4000, &self.header)?;
        self.segments.iter().try_for_each(|s| s.write(out, self.header.version < 2.0))?;
        out.end();
        Ok(())
    }

    /// The attitude of a segment as a table with one row.
    fn columns(&self, i: usize) -> Option<Columns<'_>> {
        self.segments.get(i).map(|s| Columns { epochs: &s.epoch.as_ref().map_or(&[Epoch(TimeOffset::NAN)][..], std::slice::from_ref)[..s.motion.len() / 10], kinds: &[], values: &s.motion, width: 10 })
    }
}

impl Pose {
    fn write(&self, out: &mut Writer, old: bool) -> Outcome {
        let m = &self.metadata;
        out.mission_time(m.text("TIME_SYSTEM").ok_or_else(|| Error::unchecked("metadata without TIME_SYSTEM"))?)?;
        out.enter("segment", "");
        out.enter("metadata", "");
        out.comments(m.comments());
        out.required(m, &["OBJECT_NAME", "OBJECT_ID"])?;
        out.others(m, &["CENTER_NAME"]);
        out.required(m, &["TIME_SYSTEM"])?;
        out.exit();
        out.enter("data", "");
        out.comments(&self.comments);
        if !old { let epoch = self.epoch.ok_or_else(|| unwritten("EPOCH"))?; out.leaf("EPOCH", "", |out| out.push_date(epoch)); }
        let text = |name| if old { "" } else { name };
        if let Some(q) = &self.quaternion {
            out.enter("quaternionState", text("QUAT"));
            out.comments(q.comments());
            if old { out.date("EPOCH", self.epoch); }
            write_frames(out, q, old.then_some(["Q_FRAME_A", "Q_FRAME_B"]));
            out.enter("quaternion", "");
            out.required(q, &["Q1", "Q2", "Q3", "QC"])?;
            out.exit();
            if q.require(&["Q1_DOT", "Q2_DOT", "Q3_DOT", "QC_DOT"]).is_ok() {
                out.enter(if old { "quaternionRate" } else { "quaternionDot" }, "");
                // Orekit gives them no unit
                for name in ["Q1_DOT", "Q2_DOT", "Q3_DOT", "QC_DOT"] { out.number(name, q.number(name).unwrap_or(f64::NAN), ""); }
                out.exit();
            }
            out.exit();
        }
        if let Some(e) = &self.euler {
            out.enter(if old { "eulerElementsThree" } else { "eulerAngleState" }, text("EULER"));
            out.comments(e.comments());
            write_frames(out, e, old.then_some(["EULER_FRAME_A", "EULER_FRAME_B"]));
            let order = e.text("EULER_ROT_SEQ").ok_or_else(|| Error::unchecked("Euler angles without EULER_ROT_SEQ"))?;
            if old {
                out.entry("EULER_ROT_SEQ", &order.replace('X', "1").replace('Y', "2").replace('Z', "3"));
                out.entry("RATE_FRAME", if e.flag("RATE_FRAME") == Some(true) { "EULER_FRAME_A" } else { "EULER_FRAME_B" });
            } else { out.entry("EULER_ROT_SEQ", order); }
            for (names, end) in [(ANGLES, "ANGLE"), (RATES, "RATE")] {
                if end == "RATE" && e.require(&RATES).is_err() { continue; }
                for (name, axis) in names.iter().zip(order.chars()) {
                    let label = if old { format!("{axis}_{end}") } else { name.to_string() };
                    out.value(e, name, &label);
                }
            }
            out.exit();
        }
        if let Some(v) = &self.velocity {
            out.enter("angularVelocity", "ANGVEL");
            out.block(v, |_| true);
            out.exit();
        }
        if let Some(s) = &self.spin {
            out.enter(if old { "eulerElementsSpin" } else { "spin" }, text("SPIN"));
            out.comments(s.comments());
            write_frames(out, s, old.then_some(["SPIN_FRAME_A", "SPIN_FRAME_B"]));
            out.required(s, &SPIN_KEYS)?;
            for names in [&MOMENTUM, &NUTATION] { if names.iter().all(|n| s.get(n).is_some()) { out.required(s, names)?; break; } }
            out.exit();
        }
        if let Some(i) = &self.inertia {
            out.enter(if old { "spacecraftParameters" } else { "inertia" }, text("INERTIA"));
            out.comments(i.comments());
            out.others(i, &["INERTIA_REF_FRAME"]);
            for (name, number) in [("IXX", "I11"), ("IYY", "I22"), ("IZZ", "I33"), ("IXY", "I12"), ("IXZ", "I13"), ("IYZ", "I23")] { out.value(i, name, if old { number } else { name }); }
            out.exit();
        }
        for m in &self.maneuvers {
            out.enter("maneuverParameters", text("MAN"));
            out.comments(m.comments());
            out.required(m, &["MAN_EPOCH_START", "MAN_DURATION", "MAN_REF_FRAME"])?;
            for (name, axis) in [("MAN_TOR_1", "MAN_TOR_X"), ("MAN_TOR_2", "MAN_TOR_Y"), ("MAN_TOR_3", "MAN_TOR_Z")] { out.value(m, name, if old { name } else { axis }); }
            out.others(m, &["MAN_DELTA_MASS"]);
            out.exit();
        }
        out.exit();
        out.exit();
        Ok(())
    }

    /// The attitude as Orekit computes it: from the outer frame to the axes of the spacecraft, but for messages that give
    /// the other direction it is inverted once too often. Orekit takes angular velocities as if they were given along the
    /// axes of the spacecraft, whatever ANGVEL_FRAME is. Fails if there are only moments of inertia.
    pub fn motion(&self) -> Outcome<Motion> { if self.motion.is_empty() { Err(Orekit::CcsdsIncompleteData.into()) } else { Ok(Motion::from_slice(&self.motion)) } }

    /// The frame from which the attitude goes to the satellite.
    pub fn outer(&self) -> Option<&FrameName> { outer(self.quaternion.as_ref().or(self.euler.as_ref()).or(self.spin.as_ref())?) }

    fn compute(&self) -> Outcome<Option<Motion>> {
        let values = |b: &Block, names: &[&str]| names.iter().map(|n| b.number(n).unwrap_or(f64::NAN)).collect::<Vec<_>>();
        let velocity = self.velocity.as_ref().map(|v| values(v, &VELOCITY_KEYS));
        let euler = self.euler.as_ref().map(|e| (e, values(e, &ANGLES), e.require(&RATES).is_ok().then(|| values(e, &RATES))));
        let (block, kind, mut all, more) = if let Some(q) = &self.quaternion {
            let (all, rates) = (values(q, &["QC", "Q1", "Q2", "Q3"]), values(q, &["QC_DOT", "Q1_DOT", "Q2_DOT", "Q3_DOT"]));
            match (rates.iter().any(|r| r.is_nan()), velocity, euler) {
                (false, ..) => (q, Sort::QuaternionDerivative, all, Some(rates)),
                (_, Some(v), _) => (q, Sort::QuaternionRate, all, Some(v)),
                (.., Some((e, angles, Some(rates)))) if angles.iter().any(|a| a.is_nan()) => (e, Sort::QuaternionEulerRates, all, Some(rates)),
                (.., Some((e, angles, Some(rates)))) => (e, Sort::EulerDerivative, angles, Some(rates)),
                _ => (q, Sort::Quaternion, all, None),
            }
        } else if let Some((e, angles, rates)) = euler {
            match (rates, velocity) {
                (Some(rates), _) => (e, Sort::EulerDerivative, angles, Some(rates)),
                (_, Some(v)) => (e, Sort::EulerRate, angles, Some(v)),
                _ => (e, Sort::Euler, angles, None),
            }
        } else if let Some(s) = &self.spin {
            let kind = if s.get("NUTATION").is_some() { Sort::Nutation } else if s.get("MOMENTUM_ALPHA").is_some() { Sort::Momentum } else { Sort::Spin };
            let more = match kind { Sort::Nutation => values(s, &NUTATION), Sort::Momentum => values(s, &MOMENTUM), _ => Vec::new() };
            (s, kind, values(s, &SPIN_KEYS), Some(more))
        } else {
            return Ok(None);
        };
        all.extend(more.into_iter().flatten());
        let forward = to_body(block, direction(block))?;
        // for an AEM Orekit has the opposite
        let body_rate = block.flag("RATE_FRAME").unwrap_or(false) == block.frame("REF_FRAME_A").is_some_and(|f| f.kind == Spacecraft);
        let layout = Layout {
            kind, scalar_first: true, to_body: forward || block.table.name == SPIN.name, order: block.text("EULER_ROT_SEQ").and_then(Order::new),
            body_rate: kind != Sort::EulerRate || body_rate,
        };
        let raw = layout.motion(&all)?;
        // Orekit then takes the direction of the first block, not of the one it used
        let owner = self.quaternion.as_ref().unwrap_or(block);
        Ok(Some(if to_body(owner, direction(owner))? { raw } else { raw.revert() }))
    }
}

const ANGLES: [&str; 3] = ["ANGLE_1", "ANGLE_2", "ANGLE_3"];
const RATES: [&str; 3] = ["ANGLE_1_DOT", "ANGLE_2_DOT", "ANGLE_3_DOT"];
const VELOCITY_KEYS: [&str; 3] = ["ANGVEL_X", "ANGVEL_Y", "ANGVEL_Z"];
const SPIN_KEYS: [&str; 4] = ["SPIN_ALPHA", "SPIN_DELTA", "SPIN_ANGLE", "SPIN_ANGLE_VEL"];
const NUTATION: [&str; 3] = ["NUTATION", "NUTATION_PER", "NUTATION_PHASE"];
const MOMENTUM: [&str; 3] = ["MOMENTUM_ALPHA", "MOMENTUM_DELTA", "NUTATION_VEL"];

/// The key that says from which frame a rotation goes.
fn direction(block: &Block) -> &'static str { match block.table.name { "quaternion" => "Q_DIR", "spin" => "SPIN_DIR", _ => "EULER_DIR" } }

/// Both frames, which have other names and a direction in version 1.
fn write_frames(out: &mut Writer, block: &Block, old: Option<[&str; 2]>) {
    for (i, name) in ["REF_FRAME_A", "REF_FRAME_B"].into_iter().enumerate() { out.value(block, name, old.map_or(name, |o| o[i])); }
    let direction = direction(block);
    if old.is_some() { out.entry(direction, if block.flag(direction) == Some(false) { "B2A" } else { "A2B" }); }
}

/// All of some numbers, or none; `key` stands for them in the error.
fn together(block: &Block, names: &[&str], key: &str) -> Outcome<bool> {
    let n = names.iter().filter(|n| block.number(n).is_some()).count();
    if n > 0 && n < names.len() { Err(missing(key)) } else { Ok(n > 0) }
}

impl<'u> Reader<'u> {
    /// Whether the blocks have no names, but follow each other.
    fn chain(&self) -> bool { !self.core.xml && self.core.header.version < 2.0 }

    fn context(&self) -> Context<'u> {
        Context::mission(self.core.reads, self.metadata.as_ref())
    }

    fn read_epoch(&mut self, t: &Token) -> Outcome<bool> {
        if t.kind == Kind::Entry { self.epoch = Some(self.context().date(t)?); }
        Ok(true)
    }

    /// The same where Orekit offers a date that it cannot read to other parts of the message.
    fn take_epoch(&mut self, t: &Token) -> Outcome<bool> { offered(self.read_epoch(t)) }

    fn finish_maneuver(&mut self) { self.maneuvers.extend(self.blocks[MANEUVERS].take()); }

    fn part(&mut self, t: &Token) -> Outcome<bool> {
        if t.name == "COMMENT" { return Ok(t.kind != Kind::Entry || self.comments.add(t)); }
        if t.name == "EPOCH" { return self.take_epoch(t); }
        let Some(&(_, i)) = NAMES.iter().find(|n| n.0 == t.name) else { return Ok(false) };
        self.core.next = if t.kind == Kind::Start { State::Own(i as u8) } else { State::Structure };
        Ok(true)
    }

    fn block(&mut self, i: usize, t: &Token) -> Outcome<bool> {
        self.comments.closed = true;
        if self.blocks[i].is_none() {
            let mut block = Block::new(TABLES[i]);
            if i > 0 { Block::adopt(&mut self.blocks[i - 1], &mut block.notes); }
            self.blocks[i] = Some(block);
        }
        self.core.next = if !self.chain() { State::Own(PARTS) } else if i == MANEUVERS { State::Unexpected } else { State::Own(i as u8 + 1) };
        if t.kind == Kind::Raw { return Ok(false); }
        if i == QUATERNIONS && t.name == "EPOCH" { return self.take_epoch(t); }
        if matches!((i, t.name), (QUATERNIONS, "quaternion" | "quaternionRate" | "quaternionDot") | (EULERS, "rotationAngles" | "rotationRates")) { return Ok(true); }
        let context = self.context();
        let block = self.blocks[i].as_mut().ok_or_else(|| Error::unchecked("no block is open"))?;
        if t.kind == Kind::Entry && (1..=SPINS).contains(&i) && t.name.ends_with("FRAME_B") && block.table.position(t.name).is_some() {
            let first = match (i, t.name) { (EULERS, _) => "EULER_FRAME_A", (_, "SPIN_FRAME_B") => "SPIN_FRAME_A", _ => "REF_FRAME_A" };
            return second_frame(block, t, first).map(|_| true);
        }
        let closed = block.notes.closed;
        let taken = block.take(t, &context)?;
        if taken && i == EULERS && t.kind == Kind::Entry && let Some(axis) = ["X", "Y", "Z"].iter().position(|a| t.name.strip_prefix(a).is_some_and(|r| r.starts_with('_'))) {
            let order = block.text("EULER_ROT_SEQ").and_then(Order::new);
            let names = if t.name.ends_with("RATE") { RATES } else { ANGLES };
            let value = block.number(t.name).unwrap_or(f64::NAN);
            block.clear(t.name);
            match order.and_then(|o| (0..3).find(|&k| o.axis(k) == axis && block.number(names[k]).is_none())) {
                Some(free) => block.set(names[free], Value::Number(value)),
                None => block.notes.closed = closed,
            }
        }
        if !taken && i == MANEUVERS && t.name != "COMMENT" { self.finish_maneuver(); }
        Ok(taken)
    }

    /// Checks the blocks and makes a segment of them.
    fn finish(&mut self, metadata: Block) -> Outcome<Pose> {
        let version = self.core.header.version;
        let [quaternion, euler, velocity, spin, inertia, _] = std::mem::take(&mut self.blocks);
        let old = version < 2.0;
        const FRAMES: [&str; 2] = ["REF_FRAME_A", "REF_FRAME_B"];
        if old && quaternion.is_none() { return Err(missing("Q_FRAME_A")); }
        if [&quaternion, &euler, &velocity, &spin, &inertia].into_iter().all(|b| b.is_none()) { return Err(Orekit::CcsdsIncompleteData.into()); }
        if let Some(q) = &quaternion {
            let frames = if old { ["Q_FRAME_A", "Q_FRAME_B"] } else { FRAMES };
            check_frames(q, frames, "Q_DIR", version)?;
            check_outer(q, frames)?;
            if ["QC", "Q1", "Q2", "Q3"].iter().any(|n| q.number(n).is_none()) { return Err(missing("Q{C|1|2|3}")); }
        }
        if let Some(e) = &euler {
            let frames = if old { ["EULER_FRAME_A", "EULER_FRAME_B"] } else { FRAMES };
            check_frames(e, frames, "EULER_DIR", version)?;
            check_outer(e, frames)?;
            e.require(&["EULER_ROT_SEQ"])?;
            let names = if old { ["{X|Y|Z}_ANGLE", "{X|Y|Z}_RATE"] } else { ["ANGLE_{1|2|3}", "ANGLE_{1|2|3}_DOT"] };
            let (angles, rates) = (together(e, &ANGLES, names[0])?, together(e, &RATES, names[1])?);
            if !angles && !old { return Err(missing(names[0])); }
            if !angles && !rates { return Err(missing("{X|Y|Z}_ANGLE/{X|Y|Z}_RATE")); }
        }
        if let Some(v) = &velocity {
            // the direction that version 1 needs has no key here, and Orekit fails where it wants to name it
            check_frames(v, FRAMES, "", version).map_err(|e| if e.parts() == ["".into()] { Error::unchecked("angular velocities are not allowed in this version of the format") } else { e })?;
            check_outer(v, FRAMES)?;
            v.require(&["ANGVEL_FRAME"])?;
            v.require(&VELOCITY_KEYS)?;
        }
        if let Some(s) = &spin {
            let frames = ["SPIN_FRAME_A", "SPIN_FRAME_B"];
            check_frames(s, frames, "SPIN_DIR", version)?;
            check_outer(s, frames)?;
            s.require(&SPIN_KEYS)?;
            for (names, key) in [(&NUTATION, "NUTATION*"), (&MOMENTUM, "MOMENTUM*/NUTATION_VEL")] {
                let n = names.iter().filter(|n| s.get(n).is_some()).count();
                if n > 0 && n < names.len() { return Err(missing(key)); }
            }
        }
        if let Some(i) = &inertia {
            if !old { i.require(&["INERTIA_REF_FRAME"])?; }
            i.require(&["IXX", "IYY", "IZZ", "IXY", "IXZ", "IYZ"])?;
        }
        for m in &self.maneuvers { m.require(&["MAN_EPOCH_START", "MAN_DURATION", "MAN_REF_FRAME", "MAN_TOR_1", "MAN_TOR_2", "MAN_TOR_3"])?; }
        if self.epoch.is_none() { self.core.reads.odd("message without EPOCH")?; }
        let mut pose = Pose {
            metadata, comments: self.comments.lines.clone(), epoch: self.epoch, quaternion, euler, velocity, spin,
            inertia, maneuvers: self.maneuvers.clone(), motion: Vec::new(),
        };
        pose.motion = pose.compute()?.map_or(Vec::new(), |m| m.to_array().to_vec());
        Ok(pose)
    }
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn element<'a>(&self, name: &'a str, attributes: &[(&str, String)]) -> Cow<'a, str> {
        rotation_element(name, attributes).unwrap_or_else(|| user_element(name, attributes))
    }

    fn start_metadata(&mut self) -> Outcome {
        if self.metadata.is_some() { return Err(elsewhere()); }
        self.metadata = Some(Block::new(&METADATA));
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        if self.metadata.is_none() { self.start_metadata()?; }
        self.core.next = if self.core.xml { State::Structure } else { State::Own(DATA) };
        if t.kind == Kind::Raw { return Ok(false); }
        let context = self.context();
        self.metadata.as_mut().ok_or_else(|| Error::unchecked("no segment is open"))?.take(t, &context)
    }

    fn end_metadata(&mut self) -> Outcome { self.metadata.as_ref().ok_or_else(|| Error::unchecked("no segment is open"))?.require(&["TIME_SYSTEM", "OBJECT_NAME", "OBJECT_ID"]) }

    fn start_data(&mut self) -> Outcome {
        (self.comments, self.open) = (Comments::default(), true);
        self.core.next = State::Own(PARTS);
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        let Some(metadata) = self.metadata.take() else {
            self.blocks = Default::default();
            return Ok(());
        };
        self.finish_maneuver();
        let pose = self.finish(metadata)?;
        self.segments.push(pose);
        Ok(())
    }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        match n {
            DATA => {
                if !self.open {
                    self.end_metadata()?;
                    self.open = true;
                }
                self.core.next = State::Own(if self.chain() { 0 } else { PARTS });
                match t.name {
                    "COMMENT" => {
                        if t.kind == Kind::Entry { self.comments.add(t); }
                        Ok(true)
                    }
                    "EPOCH" => self.read_epoch(t),
                    _ => Ok(false),
                }
            }
            PARTS => self.part(t),
            _ => self.block(n as usize, t),
        }
    }
}
