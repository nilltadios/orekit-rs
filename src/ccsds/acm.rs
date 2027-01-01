//! Attitude comprehensive messages: attitudes and covariances of one object as tables, its manoeuvres, and how its attitude was found.
use super::aem::{check_outer, outer};
use super::block::{check_all, choice, date, free, integer, no_start, number, text, upper, Block, Context, Key, Table, Type, Value};
use super::dump::{Columns, Dump, Message};
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::names::FrameName;
use super::ocm::{names, Field, History};
use super::odm::User;
use super::times::{Counter, Times};
use super::token::*;
use crate::errors::{Error, Orekit};
use crate::reading::Reading;
use std::cell::Cell;
use super::turn::{from_angles, no_rate, Motion, Order, Series};
use crate::units::Unit;
use super::write::{push_value, unwritten, Writer};
use super::Header;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub struct Acm {
    pub header: Header,
    pub metadata: Block,
    /// Lines of ATT_TYPE and RATE_TYPE elements.
    pub attitudes: Vec<History>,
    pub physical: Option<Block>,
    /// Diagonals of covariance matrices.
    pub covariances: Vec<History>,
    pub maneuvers: Vec<Block>,
    pub determination: Option<Block>,
    pub sensors: Vec<Block>,
    pub user: Option<User>,
    /// The attitudes as motions from REF_FRAME_A to REF_FRAME_B, or why Orekit cannot convert them.
    motions: Vec<Outcome<Series>>,
}

const ATTITUDE_TYPES: [(&str, &[&str]); 3] = [("QUATERNION", &["1"; 4]), ("EULER_ANGLES", &["°"; 3]), ("DCM", &["1"; 9])];
const RATE_TYPES: [(&str, &[&str]); 5] = [("ANGVEL", &["°/s"; 3]), ("Q_DOT", &["1/s"; 4]), ("EULER_RATE", &["°/s"; 3]), ("GYRO_BIAS", &["°/s"; 3]), ("NONE", &[])];
const COVARIANCE_TYPES: [(&str, &[&str]); 6] = [
    ("ANGLE", &["°²"; 3]), ("ANGLE_GYROBIAS", &["°²", "°²", "°²", "°²/s²", "°²/s²", "°²/s²"]), ("ANGLE_ANGVEL", &["°²", "°²", "°²", "°²/s²", "°²/s²", "°²/s²"]),
    ("QUATERNION", &["1"; 4]), ("QUATERNION_GYROBIAS", &["1", "1", "1", "1", "°²/s²", "°²/s²", "°²/s²"]),
    ("QUATERNION_ANGVEL", &["1", "1", "1", "1", "°²/s²", "°²/s²", "°²/s²"]),
];
/// What Orekit calls the types in its errors.
const ATTITUDE_NAMES: [(&str, &str); 3] = [("QUATERNION", "Quaternion"), ("EULER_ANGLES", "Euler angles"), ("DCM", "Direction cosine matrix")];
const RATE_NAMES: [(&str, &str); 5] = [("ANGVEL", "Angular velocity"), ("Q_DOT", "Quaternion derivatives"), ("EULER_RATE", "Euler rates"), ("GYRO_BIAS", "Gyro rate corrections"), ("NONE", "no rates")];
const ATTITUDES: &[&str] = &names(ATTITUDE_TYPES);
const RATES: &[&str] = &names(RATE_TYPES);
const COVARIANCES: &[&str] = &names(COVARIANCE_TYPES);

static METADATA: Table = Table::new("metadata", &[
    Key::new("TIME_SYSTEM", Type::TimeSystem), free("OBJECT_NAME"), text("INTERNATIONAL_DESIGNATOR"), text("CATALOG_NAME"), text("OBJECT_DESIGNATOR"),
    free("ORIGINATOR_POC"), free("ORIGINATOR_POSITION"), free("ORIGINATOR_PHONE"), free("ORIGINATOR_EMAIL"), free("ORIGINATOR_ADDRESS"), free("ODM_MSG_LINK"),
    Key::new("CENTER_NAME", Type::Center), date("EPOCH_TZERO"), Key::new("ACM_DATA_ELEMENTS", Type::Choices(&["ATT", "PHYS", "COV", "MAN", "AD", "USER"])),
    date("START_TIME"), date("STOP_TIME"), number("TAIMUTC_AT_TZERO", "s"), date("NEXT_LEAP_EPOCH"), number("NEXT_LEAP_TAIMUTC", "s"),
]);

static ATTITUDE: Table = Table::new("attitudes", &[
    free("ATT_ID"), free("ATT_PREV_ID"), free("ATT_BASIS"), free("ATT_BASIS_ID"), Key::new("REF_FRAME_A", Type::Frame(&[Celestial, Orbit])).open(),
    Key::new("REF_FRAME_B", Type::Frame(&[Spacecraft])).open(), Key::new("EULER_ROT_SEQ", Type::RotationOrder).open(), integer("NUMBER_STATES").open(),
    choice("ATT_TYPE", ATTITUDES), choice("RATE_TYPE", RATES),
]);

static PHYSICAL: Table = Table::new("physical properties", &[
    number("DRAG_COEFF", "1"), number("WET_MASS", "kg"), number("DRY_MASS", "kg"), Key::new("CP_REF_FRAME", Type::Frame(&[Spacecraft])).open(),
    Key::new("CP", Type::Vector("m")).open(), Key::new("INERTIA_REF_FRAME", Type::Frame(&[Spacecraft])).open(), number("IXX", "kg.m²"), number("IYY", "kg.m²"),
    number("IZZ", "kg.m²"), number("IXY", "kg.m²"), number("IXZ", "kg.m²"), number("IYZ", "kg.m²"),
]);
const INERTIA: [&str; 6] = ["IXX", "IYY", "IZZ", "IXY", "IXZ", "IYZ"];

static COVARIANCE: Table = Table::new("covariances", &[
    free("COV_ID"), free("COV_PREV_ID"), free("COV_BASIS"), free("COV_BASIS_ID"), Key::new("COV_REF_FRAME", Type::Frame(&[Celestial, Orbit, Spacecraft])),
    choice("COV_TYPE", COVARIANCES),
]);

static MANEUVER: Table = Table::open("maneuver", &[
    free("MAN_ID").closing(), free("MAN_PREV_ID").closing(), free("MAN_PURPOSE").closing(), number("MAN_BEGIN_TIME", "s"), number("MAN_END_TIME", "s"),
    number("MAN_DURATION", "s"), free("ACTUATOR_USED"), Key::new("TARGET_MOMENTUM", Type::Vector("N.m.s")),
    Key::new("TARGET_MOM_FRAME", Type::Frame(&[Celestial, Orbit, Spacecraft])), Key::new("TARGET_ATTITUDE", Type::Quaternion), number("TARGET_SPINRATE", "°/s"),
]);

static DETERMINATION: Table = Table::open("attitude determination", &[
    free("AD_ID"), free("AD_PREV_ID"), choice("AD_METHOD", &["EKF", "TRIAD", "QUEST", "BATCH", "Q_METHOD", "FILTER_SMOOTHER"]), free("ATTITUDE_SOURCE"),
    Key::new("EULER_ROT_SEQ", Type::RotationOrder), integer("NUMBER_STATES"), choice("ATTITUDE_STATES", ATTITUDES), choice("COV_TYPE", COVARIANCES),
    Key::new("REF_FRAME_A", Type::Frame(&[Celestial, Orbit])), Key::new("REF_FRAME_B", Type::Frame(&[Spacecraft])), choice("RATE_STATES", RATES),
    number("SIGMA_U", "°/√(s³)"), number("SIGMA_V", "°/√s"), number("RATE_PROCESS_NOISE_STDDEV", "°/√(s³)"),
]);

static SENSOR: Table = Table::open("sensor", &[
    integer("SENSOR_NUMBER"), upper("SENSOR_USED"), integer("NUMBER_SENSOR_NOISE_COVARIANCE"), Key::new("SENSOR_NOISE_STDDEV", Type::Numbers("°")),
    number("SENSOR_FREQUENCY", "Hz"),
]);

static FORMAT: Format = Format { root: "acm", version: "CCSDS_ACM_VERS", what: "an attitude comprehensive message", since: [2.0, 2.0], then: State::Structure };

/// Names of the parts of a message in the text format, in small letters in XML; they are states of the reader by their places.
const PARTS: [&str; 6] = ["ATT", "COV", "MAN", "PHYS", "AD", "USER"];
/// The first parts are tables.
const TABLES: usize = 2;
const LINES: [&str; TABLES] = ["attLine", "covLine"];
const MAN: usize = 2;
const PHYS: usize = 3;
const AD: usize = 4;
const USER: usize = 5;
/// State within a sensor of an attitude determination, and that between the parts.
const IN_SENSOR: u8 = 6;
const BETWEEN: u8 = 10;

struct Reader<'u> {
    core: Core<'u>,
    metadata: Option<Block>,
    /// Attitudes and covariances.
    histories: [Vec<History>; TABLES],
    /// Those that are being read, with what is in their lines, once that is known.
    open: [Option<(History, Vec<Field>)>; TABLES],
    /// How many covariances or manoeuvres were there before one that ends without a start.
    lost: [Option<usize>; 2],
    maneuvers: Vec<Block>,
    maneuver: Option<Block>,
    physical: Option<Block>,
    determination: Option<Block>,
    sensors: Vec<Block>,
    sensor: Option<Block>,
    user: Option<User>,
}

impl Acm {
    /// As in Orekit, parts without end and columns that are too many are left out, of parts that can be there only once the last
    /// one counts, attitudes with two ends are there twice, and MAN_BEGIN_TIME and moments of inertia that are missing are 0.
    /// Keys after the first line of a table that change its columns are an error.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>) -> Outcome<Self> { Self::read(bytes, times, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), metadata: None, histories: Default::default(), open: Default::default(), lost: [None; 2], maneuvers: Vec::new(), maneuver: None,
            physical: None, determination: None, sensors: Vec::new(), sensor: None, user: None,
        };
        r.read(bytes)?;
        let ([attitudes, covariances], [lost_covariance, lost_maneuver]) = (r.histories, r.lost);
        for h in &attitudes { attitude_units(&h.metadata)?; }
        if let Some(p) = &mut r.physical {
            if p.frame("CP_REF_FRAME").is_some() { p.require(&["CP"])?; }
            if INERTIA.iter().any(|k| p.get(k).is_some()) { for k in INERTIA { if p.get(k).is_none() { p.set(k, Value::Number(0.0)); } } }
        }
        check_all(&covariances, lost_covariance, |h| h.metadata.require(&["COV_TYPE"]))?;
        for m in &mut r.maneuvers { if m.get("MAN_BEGIN_TIME").is_none() { m.set("MAN_BEGIN_TIME", Value::Number(0.0)); } }
        check_all(&r.maneuvers, lost_maneuver, check_maneuver)?;
        if let Some(d) = &r.determination { check_determination(d, &r.sensors)?; }
        let metadata = r.metadata.take().ok_or_else(|| Error::refused("message without data"))?;
        let motions = attitudes.iter().map(motions).collect();
        Ok(Self {
            header: r.core.finish_header(), metadata, attitudes, physical: r.physical, covariances, maneuvers: r.maneuvers, determination: r.determination,
            sensors: r.sensors, user: r.user.filter(|u| !u.values.is_empty()), motions,
        })
    }

    /// Attitude of the object as Orekit computes it: that of the last line before the date, turned on with its rate. Without
    /// rates the result is NaN. Fails if Orekit cannot convert some attitude; None outside of the dates.
    pub fn attitude(&self, date: Epoch) -> Outcome<Option<Motion>> { self.used(date).and_then(|i| self.attitude_of(i, date)) }

    /// The number of the block from which the attitude is taken at a date.
    pub fn used(&self, date: Epoch) -> Outcome<usize> {
        let mut found: Option<(Epoch, usize)> = None;
        for (i, series) in self.motions.iter().enumerate() {
            let start = *series.as_ref().map_err(Error::clone)?.epochs.first().ok_or_else(|| Error::unchecked("a table without attitudes"))?;
            // the latest start before the date, or else the earliest; of two that are the same, the last one
            let better = |old: Epoch| match (old <= date, start <= date) { (true, true) => start >= old, (false, false) => start <= old, (_, new) => new };
            if found.is_none_or(|(old, _)| better(old)) { found = Some((start, i)); }
        }
        found.map(|f| f.1).ok_or_else(|| Error::unchecked("no attitudes"))
    }

    /// The attitude at a date from one block alone.
    pub fn attitude_of(&self, i: usize, date: Epoch) -> Outcome<Option<Motion>> {
        let (Some(series), Some(block)) = (self.motions.get(i), self.attitudes.get(i)) else { return Err(Error::unchecked("no attitudes")) };
        let series = series.as_ref().map_err(Error::clone)?;
        let motion = series.at(date, 1, rate_type(&block.metadata) != "NONE")?;
        let known = block.metadata.frame("REF_FRAME_B").is_some_and(|f| f.kind == Spacecraft);
        Ok(motion.map(|m| if known { m } else { m.revert() }))
    }

    /// The frame from which the rotations of block `i` go to the satellite.
    pub fn outer(&self, i: usize) -> Option<&FrameName> { outer(&self.attitudes.get(i)?.metadata) }

    /// The attitudes of block `i` in the order of the message; None if Orekit cannot convert some of them.
    pub fn motions(&self, i: usize) -> Option<&Series> { self.motions.get(i)?.as_ref().ok() }
}

impl Message for Acm {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        out.block(&self.metadata);
        self.attitudes.iter().for_each(|h| out.block(&h.metadata));
        self.physical.iter().for_each(|b| out.block(b));
        self.covariances.iter().for_each(|h| out.block(&h.metadata));
        self.maneuvers.iter().chain(&self.determination).chain(&self.sensors).for_each(|b| out.block(b));
        if let Some(user) = &self.user { out.user(user); }
    }

    fn put(&self, out: &mut Writer) -> Outcome {
        let m = &self.metadata;
        let rows: usize = self.attitudes.iter().chain(&self.covariances).map(|h| h.epochs.len()).sum();
        out.start(&FORMAT, 33, 6000 + 150 * rows, &self.header)?;
        check_metadata(m)?;
        out.time_system(m.text("TIME_SYSTEM").unwrap_or("UTC"), m.date("EPOCH_TZERO"), Counter::PLAIN)?;
        out.enter("segment", "");
        out.enter("metadata", "META");
        out.comments(m.comments());
        for k in &METADATA.keys[1..] {
            match k.name {
                "OBJECT_NAME" => out.required(m, &[k.name])?,
                "EPOCH_TZERO" => out.required(m, &["TIME_SYSTEM", k.name])?,
                "NEXT_LEAP_TAIMUTC" if m.get("NEXT_LEAP_EPOCH").is_none() => {}
                "NEXT_LEAP_TAIMUTC" => out.required(m, &[k.name])?,
                name => out.others(m, &[name]),
            }
        }
        out.exit();
        out.enter("data", "");
        for h in &self.attitudes {
            let m = &h.metadata;
            write_history(out, h, ["att", "ATT", "attLine"], &attitude_units(m)?, |name| name != "EULER_ROT_SEQ" || m.text("ATT_TYPE") == Some("EULER_ANGLES"));
        }
        if let Some(p) = &self.physical {
            if INERTIA.iter().any(|k| p.get(k).is_some()) { if let Some(k) = INERTIA.iter().find(|k| p.number(k).is_none()) { return Err(unwritten(k)); } }
            out.enter("phys", "PHYS");
            out.block(p, |_| true);
            out.exit();
        }
        for h in &self.covariances { write_history(out, h, ["cov", "COV", "covLine"], units(&COVARIANCE_TYPES, h.metadata.text("COV_TYPE").unwrap_or_default()), |_| true); }
        for m in &self.maneuvers {
            out.enter("man", "MAN");
            out.block(m, |name| name != "TARGET_MOM_FRAME" || m.get("TARGET_MOMENTUM").is_some());
            out.exit();
        }
        if let Some(d) = &self.determination {
            out.enter("ad", "AD");
            out.block(d, |_| true);
            for s in &self.sensors { write_sensor(out, s)?; }
            out.exit();
        }
        out.user(self.user.as_ref(), "user", "USER");
        out.exit();
        out.exit();
        out.end();
        Ok(())
    }

    /// Attitudes, covariances, and then the attitudes again as motions, without lines for those that cannot be converted.
    fn columns(&self, i: usize) -> Option<Columns<'_>> {
        let (n, m) = (self.attitudes.len(), self.covariances.len());
        if i >= n + m { return self.motions.get(i - n - m).map(|s| s.as_ref().map_or(Columns { epochs: &[], kinds: &[], values: &[], width: 0 }, Series::columns)); }
        Some(if i < n { &self.attitudes[i] } else { &self.covariances[i - n] }.columns())
    }
}

fn write_history(out: &mut Writer, h: &History, [xml, text, line]: [&'static str; 3], units: &[&str], keep: impl Fn(&str) -> bool) {
    out.enter(xml, text);
    out.block(&h.metadata, keep);
    let scales: Vec<f64> = units.iter().map(|u| Unit::parse(u).unwrap_or(Unit::ONE).scale).collect();
    for (&epoch, row) in h.epochs.iter().zip(h.values.chunks_exact(h.width.max(1))) {
        out.row(line, |out| {
            out.push_date(epoch);
            for (v, scale) in row.iter().zip(&scales) {
                out.text.push(' ');
                push_value(&mut out.text, v / scale);
            }
        });
    }
    out.exit();
}

/// The number of deviations is written only if there are any, even if it is 0.
fn write_sensor(out: &mut Writer, s: &Block) -> Outcome {
    out.enter("SENSOR", "SENSOR");
    out.required(s, &["SENSOR_NUMBER", "SENSOR_USED"])?;
    if let Some(noise) = s.list("SENSOR_NOISE_STDDEV") { out.entry("NUMBER_SENSOR_NOISE_COVARIANCE", &noise.len().to_string()); }
    out.others(s, &["SENSOR_NOISE_STDDEV", "SENSOR_FREQUENCY"]);
    out.exit();
    Ok(())
}

fn units(kinds: &[(&str, &'static [&'static str])], name: &str) -> &'static [&'static str] { kinds.iter().find(|k| k.0 == name).map_or(&[], |k| k.1) }

fn rate_type(m: &Block) -> &str { m.text("RATE_TYPE").unwrap_or("NONE") }

/// Units of the columns of attitudes, once what is needed for them is there.
fn attitude_units(m: &Block) -> Outcome<Vec<&'static str>> {
    check_outer(m, ["REF_FRAME_A", "REF_FRAME_B"])?;
    m.require(&["ATT_TYPE"])?;
    let kind = m.text("ATT_TYPE").unwrap_or_default();
    let units = [units(&ATTITUDE_TYPES, kind), units(&RATE_TYPES, rate_type(m))].concat();
    let states = m.integer("NUMBER_STATES").unwrap_or(0);
    if states != units.len() as i32 {
        let Some(rate) = m.text("RATE_TYPE") else { return Err(Error::unchecked("wrong NUMBER_STATES without RATE_TYPE")) };
        let named = |names: &[(&str, &'static str)], name| names.iter().find(|n| n.0 == name).map_or("", |n| n.1).into();
        return Err(Error::new(Orekit::CcsdsInconsistentNumberOfAttitudeStates, [named(&ATTITUDE_NAMES, kind), named(&RATE_NAMES, rate), units.len().into(), states.into()]));
    }
    if kind == "EULER_ANGLES" { m.require(&["EULER_ROT_SEQ"])?; }
    Ok(units)
}

fn check_metadata(m: &Block) -> Outcome {
    m.require(&["OBJECT_NAME", "TIME_SYSTEM", "EPOCH_TZERO"])?;
    if m.date("NEXT_LEAP_EPOCH").is_none() { return Ok(()); }
    if m.get("NEXT_LEAP_TAIMUTC").is_none() { return Err(Error::unchecked("NEXT_LEAP_EPOCH without NEXT_LEAP_TAIMUTC")); }
    m.require(&["NEXT_LEAP_TAIMUTC"])
}

fn check_maneuver(m: &Block) -> Outcome {
    m.require(&["MAN_PURPOSE", "MAN_BEGIN_TIME"])?;
    if m.get("MAN_END_TIME").is_some() && m.get("MAN_DURATION").is_some() { return Err(Error::new(Orekit::CcsdsIncompatibleKeysBothUsed, ["MAN_END_TIME".into(), "MAN_DURATION".into()])); }
    if m.frame("TARGET_MOM_FRAME").is_some() { m.require(&["TARGET_MOMENTUM"])?; }
    Ok(())
}

fn check_determination(d: &Block, sensors: &[Block]) -> Outcome {
    d.require(&["ATTITUDE_STATES"])?;
    check_outer(d, ["REF_FRAME_A", "REF_FRAME_B"])?;
    for number in 1..=sensors.len() as i32 {
        let sensor = sensors.iter().find(|s| s.integer("SENSOR_NUMBER") == Some(number)).ok_or_else(|| Error::new(Orekit::CcsdsMissingSensorIndex, [number.into()]))?;
        sensor.require(&["SENSOR_USED"])?;
        check_noise(sensor)?;
    }
    Ok(())
}

fn check_noise(sensor: &Block) -> Outcome {
    let (expected, n) = (sensor.integer("NUMBER_SENSOR_NOISE_COVARIANCE"), sensor.list("SENSOR_NOISE_STDDEV").map_or(0, <[f64]>::len));
    match expected { Some(e) if e != n as i32 => Err(Error::new(Orekit::InconsistentNumberOfElements, [e.into(), n.into()])), _ => Ok(()) }
}

fn motions(h: &History) -> Outcome<Series> {
    let m = &h.metadata;
    let (kind, rate) = (m.text("ATT_TYPE").unwrap_or_default(), rate_type(m));
    let order = || m.text("EULER_ROT_SEQ").and_then(Order::new).ok_or_else(|| Error::unchecked("angles without EULER_ROT_SEQ"));
    let n = units(&ATTITUDE_TYPES, kind).len();
    let mut values = Vec::with_capacity(7 * h.epochs.len());
    for i in 0..h.epochs.len() {
        let (e, d) = h.row(i).unwrap_or_default().split_at(n);
        let rotation = match kind {
            "QUATERNION" => Rotation::normalized(e[3], e[0], e[1], e[2]),
            "EULER_ANGLES" => from_angles(order()?, [e[0], e[1], e[2]]),
            _ => Rotation::from_matrix([[e[0], e[3], e[6]], [e[1], e[4], e[7]], [e[2], e[5], e[8]]], 1.0e-10)?,
        };
        let motion = match rate {
            "ANGVEL" => Motion::uniform(rotation, Vector3::new(d[0], d[1], d[2])),
            "Q_DOT" => Motion::from_quaternion_rate(rotation, [d[3], d[0], d[1], d[2]]),
            "EULER_RATE" => Motion::from_angle_rates(rotation, order()?, [d[0], d[1], d[2]]),
            "NONE" => Motion::still(rotation),
            _ => return Err(no_rate(rate)),
        };
        values.extend_from_slice(&motion.to_array()[..7]);
    }
    Ok(Series::new(h.epochs.clone(), values, 7))
}

impl<'u> Reader<'u> {
    fn context(&self) -> Context<'u> {
        let m = self.metadata.as_ref();
        Context { reads: self.core.reads, system: m.and_then(Block::time_system), origin: m.and_then(|m| m.date("EPOCH_TZERO")), counter: Counter::PLAIN, known: true }
    }

    fn between(&mut self, t: &Token) -> Outcome<bool> {
        let Some(part) = PARTS.iter().position(|p| *p == t.name || p.to_lowercase() == t.name) else { return Ok(false) };
        if t.kind == Kind::Start { self.start(part)?; } else { self.stop(part)?; }
        Ok(true)
    }

    fn start(&mut self, part: usize) -> Outcome {
        match part {
            MAN => self.maneuver = Some(Block::new(&MANEUVER)),
            PHYS => self.physical = Some(Block::new(&PHYSICAL)),
            AD => (self.determination, self.sensors) = (Some(Block::new(&DETERMINATION)), Vec::new()),
            USER => self.user = Some(User::default()),
            _ => self.open[part] = Some((History::new(Block::new([&ATTITUDE, &COVARIANCE][part])), Vec::new())),
        }
        self.core.next = State::Own(part as u8);
        Ok(())
    }

    fn stop(&mut self, part: usize) -> Outcome {
        if part < TABLES {
            let again = || self.histories[part].last().filter(|_| part == 0).cloned();
            match self.open[part].take().map(|o| o.0).or_else(again) { Some(h) => self.histories[part].push(h), None => no_start(self.histories[part].len(), &mut self.lost[0])? }
        }
        if part == MAN { match self.maneuver.take() { Some(m) => self.maneuvers.push(m), None => no_start(self.maneuvers.len(), &mut self.lost[1])? } }
        self.core.next = State::Structure;
        Ok(())
    }

    fn history(&mut self, part: usize, t: &Token) -> Outcome<bool> {
        let context = self.context();
        let (history, fields) = self.open[part].as_mut().ok_or_else(|| Error::unchecked("no table is open"))?;
        if !t.name.is_empty() && t.name != LINES[part] {
            if history.metadata.table.position(t.name).is_none() && t.name != "COMMENT" { return Ok(false); }
            return history.take(t, &context, &["ATT_TYPE", "RATE_TYPE", "COV_TYPE"]);
        }
        if history.epochs.is_empty() {
            let units = if part == 0 { attitude_units(&history.metadata)? } else {
                units(&COVARIANCE_TYPES, history.metadata.text("COV_TYPE").ok_or_else(|| missing("COV_TYPE"))?).to_vec()
            };
            *fields = vec![Field::Date];
            for (at, unit) in units.iter().enumerate() { fields.push(Field::Number { at, factors: [Unit::parse(unit).unwrap_or(Unit::ONE).scale, 1.0] }); }
            history.width = units.len();
            self.core.next = State::Own(BETWEEN);
        }
        if matches!(t.kind, Kind::Start | Kind::Stop) { return Ok(true); }
        // further columns are not looked at
        let line = t.content.trim_start_matches(|c| c <= ' ');
        let end = words(line).nth(fields.len()).map_or(line.len(), |w| w.as_ptr() as usize - line.as_ptr() as usize);
        // Orekit takes all dates that cannot be read for an error of the line only among attitudes
        history.push(t, &line[..end], fields, &context).map_err(|e| if part == 0 && is_elsewhere(&e) { t.wrong_line(&normalized(t.content)) } else { in_line(e, t, &normalized(t.content)) })?;
        Ok(true)
    }

    fn determination(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(if self.sensor.is_some() { IN_SENSOR } else { BETWEEN });
        if t.name == "SENSOR" {
            if t.kind == Kind::Start {
                self.sensor = Some(Block::new(&SENSOR));
            }
            self.core.next = State::Own(if t.kind == Kind::Start { IN_SENSOR } else { BETWEEN });
            return Ok(true);
        }
        let context = self.context();
        self.determination.as_mut().ok_or_else(|| Error::unchecked("no part is open"))?.take(t, &context)
    }

    /// Anything that is not about a sensor ends it, and so does a value that cannot be read.
    fn sensor(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(AD as u8);
        let context = self.context();
        let sensor = self.sensor.as_mut().ok_or_else(|| Error::unchecked("no sensor is open"))?;
        if SENSOR.position(t.name).is_some() {
            let taken = sensor.take(t, &context)?;
            if taken && t.name == "SENSOR_NOISE_STDDEV" && t.kind == Kind::Entry {
                if sensor.integer("NUMBER_SENSOR_NOISE_COVARIANCE").is_none() { return Err(Error::unchecked("SENSOR_NOISE_STDDEV before the number of its values")); }
                check_noise(sensor)?;
            }
            if taken { return Ok(true); }
        }
        let number = |s: &Block| s.integer("SENSOR_NUMBER").unwrap_or(0);
        if self.sensors.iter().any(|s| number(s) == number(sensor)) { return Err(Error::new(Orekit::CcsdsSensorIndexAlreadyUsed, [number(sensor).into()])); }
        self.sensors.extend(self.sensor.take());
        Ok(false)
    }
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
        if t.kind == Kind::Raw { return Ok(false); }
        let context = self.context();
        self.metadata.as_mut().ok_or_else(|| Error::unchecked("no segment is open"))?.take(t, &context)
    }

    fn end_metadata(&mut self) -> Outcome {
        check_metadata(self.metadata.as_ref().ok_or_else(|| Error::unchecked("no segment is open"))?)?;
        self.core.next = State::Own(BETWEEN);
        Ok(())
    }

    fn start_data(&mut self) -> Outcome {
        self.core.next = State::Own(BETWEEN);
        Ok(())
    }

    fn end_data(&mut self) -> Outcome { Ok(()) }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        if n == BETWEEN { return self.between(t); }
        let part = n as usize;
        if part < TABLES { return self.history(part, t); }
        self.core.next = State::Own(BETWEEN);
        if t.kind == Kind::Raw {
            if part == USER { return Err(Error::unchecked("a line without a key among user defined parameters")); }
            if part == AD && self.sensor.is_some() { self.core.next = State::Own(IN_SENSOR); }
            if n == IN_SENSOR { self.core.next = State::Own(AD as u8); }
            return Ok(false);
        }
        let context = self.context();
        let block = match part {
            AD => return self.determination(t),
            USER => {
                let user = self.user.get_or_insert_default();
                return if t.name == "COMMENT" { Ok(t.kind != Kind::Entry || user.notes.add(t)) } else { user.take(t) };
            }
            MAN => self.maneuver.as_mut(),
            PHYS => self.physical.as_mut(),
            _ => return self.sensor(t),
        };
        block.ok_or_else(|| Error::unchecked("no part is open"))?.take(t, &context)
    }
}
