//! Conjunction data messages: two objects that come close to each other, with their states and covariances.
use super::block::{choice, date, free, integer, number, text, Block, Context, Key, Table, Type, Value};
use super::dump::{Dump, Message};
use super::names::Center;
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::odm::User;
use super::times::{Counter, Times};
use super::token::*;
use crate::errors::Error;
use crate::reading::Reading;
use std::cell::Cell;
use super::write::Writer;
use super::Header;

#[derive(Clone, Debug)]
pub struct Cdm {
    pub header: Header,
    /// What does not belong to one of the objects.
    pub relative: Block,
    pub objects: Vec<Object>,
}

#[derive(Clone, Debug)]
pub struct Object {
    pub metadata: Block,
    pub comments: Vec<String>,
    pub determination: Option<Block>,
    pub parameters: Option<Block>,
    pub state: Block,
    /// Covariance along the position, the track and the normal of the orbit.
    pub covariance: Option<Block>,
    /// Covariance in another frame, or its axes.
    pub other_covariance: Option<Block>,
    pub covariance_details: Option<Block>,
    pub user: Option<User>,
}

const YES_NO: &[&str] = &["YES", "NO", "UNKOWN"];

static RELATIVE: Table = Table::new("relative metadata", &[
    text("CONJUNCTION_ID"), date("TCA"), number("MISS_DISTANCE", "m"), number("MAHALANOBIS_DISTANCE", "1"), number("RELATIVE_SPEED", "m/s"),
    number("RELATIVE_POSITION_R", "m"), number("RELATIVE_POSITION_T", "m"), number("RELATIVE_POSITION_N", "m"), number("RELATIVE_VELOCITY_R", "m/s"),
    number("RELATIVE_VELOCITY_T", "m/s"), number("RELATIVE_VELOCITY_N", "m/s"), number("APPROACH_ANGLE", "°"), date("START_SCREEN_PERIOD"),
    date("STOP_SCREEN_PERIOD"), choice("SCREEN_VOLUME_FRAME", &["RTN", "TVN"]), choice("SCREEN_TYPE", &["SHAPE", "PC", "PC_MAX"]),
    choice("SCREEN_VOLUME_SHAPE", &["ELLIPSOID", "BOX", "SPHERE"]), number("SCREEN_VOLUME_RADIUS", "m"), number("SCREEN_VOLUME_X", "m"), number("SCREEN_VOLUME_Y", "m"),
    number("SCREEN_VOLUME_Z", "m"), date("SCREEN_ENTRY_TIME"), date("SCREEN_EXIT_TIME"), number("SCREEN_PC_THRESHOLD", "1"),
    Key::new("COLLISION_PERCENTILE", Type::Integers(' ')), number("COLLISION_PROBABILITY", "1"),
    Key::new("COLLISION_PROBABILITY_METHOD", Type::Method { raw: false }), number("COLLISION_MAX_PROBABILITY", "1"), Key::new("COLLISION_MAX_PC_METHOD", Type::Method { raw: true }),
    number("SEFI_COLLISION_PROBABILITY", "1"), Key::new("SEFI_COLLISION_PROBABILITY_METHOD", Type::Method { raw: true }), text("SEFI_FRAGMENTATION_MODEL"),
    free("PREVIOUS_MESSAGE_ID"), date("PREVIOUS_MESSAGE_EPOCH"), date("NEXT_MESSAGE_EPOCH"),
]);

static METADATA: Table = Table::new("metadata", &[
    Key::new("TIME_SYSTEM", Type::TimeSystem),
    text("OBJECT"), text("OBJECT_DESIGNATOR"), text("CATALOG_NAME"), text("OBJECT_NAME"), text("INTERNATIONAL_DESIGNATOR"), choice("OBJECT_TYPE", &["PAYLOAD", "ROCKET_BODY", "DEBRIS", "UNKNOWN", "OTHER"]),
    text("OPERATOR_CONTACT_POSITION"), text("OPERATOR_ORGANIZATION"), text("OPERATOR_PHONE"), text("OPERATOR_EMAIL"), free("ODM_MSG_LINK"), free("ADM_MSG_LINK"),
    text("EPHEMERIS_NAME"), choice("OBS_BEFORE_NEXT_MESSAGE", YES_NO), choice("COVARIANCE_METHOD", &["CALCULATED", "DEFAULT"]), text("COVARIANCE_SOURCE"),
    Key::new("MANEUVERABLE", Type::Maneuverable), Key::new("ORBIT_CENTER", Type::Center),
    Key::new("REF_FRAME", Type::Frame(&[Celestial, Orbit, Spacecraft])), choice("ALT_COV_TYPE", &["XYZ", "CSIG3EIGVEC3"]),
    Key::new("ALT_COV_REF_FRAME", Type::Frame(&[Celestial])), Key::new("GRAVITY_MODEL", Type::Gravity { raw: false }), text("ATMOSPHERIC_MODEL"),
    Key::new("N_BODY_PERTURBATIONS", Type::Centers), choice("SOLAR_RAD_PRESSURE", YES_NO), choice("EARTH_TIDES", YES_NO),
    choice("INTRACK_THRUST", YES_NO),
]);

static DETERMINATION: Table = Table::new("orbit determination", &[
    date("TIME_LASTOB_START"), date("TIME_LASTOB_END"), number("RECOMMENDED_OD_SPAN", "d"), number("ACTUAL_OD_SPAN", "d"), integer("OBS_AVAILABLE"),
    integer("OBS_USED"), integer("TRACKS_AVAILABLE"), integer("TRACKS_USED"), number("RESIDUALS_ACCEPTED", "%"), number("WEIGHTED_RMS", "1"), date("OD_EPOCH").open(),
]);

static PARAMETERS: Table = Table::new("additional parameters", &[
    number("AREA_PC", "m²"), number("AREA_PC_MIN", "m²").open(), number("AREA_PC_MAX", "m²").open(), number("AREA_DRG", "m²"), number("AREA_SRP", "m²"),
    Key::new("OEB_PARENT_FRAME", Type::Frame(&[Celestial, Orbit])), date("OEB_PARENT_FRAME_EPOCH"), number("OEB_Q1", "1"), number("OEB_Q2", "1"),
    number("OEB_Q3", "1"), number("OEB_QC", "1"), number("OEB_MAX", "m"), number("OEB_INT", "m"), number("OEB_MIN", "m"), number("AREA_ALONG_OEB_MAX", "m²"),
    number("AREA_ALONG_OEB_INT", "m²"), number("AREA_ALONG_OEB_MIN", "m²"), number("RCS", "m²"), number("RCS_MIN", "m²"), number("RCS_MAX", "m²"),
    number("VM_ABSOLUTE", "1"), number("VM_APPARENT_MIN", "1"), number("VM_APPARENT", "1"), number("VM_APPARENT_MAX", "1"), number("REFLECTANCE", "1"),
    number("MASS", "kg"), number("HBR", "m"), number("CD_AREA_OVER_MASS", "m²/kg"), number("CR_AREA_OVER_MASS", "m²/kg"), number("THRUST_ACCELERATION", "m/s²"),
    number("SEDR", "W/kg"), number("APOAPSIS_ALTITUDE", "km"), number("PERIAPSIS_ALTITUDE", "km"), number("INCLINATION", "°"), number("COV_CONFIDENCE", "1"),
    free("COV_CONFIDENCE_METHOD"),
]);

static STATE: Table = Table::new("state vector", &[
    number("X", "km"), number("Y", "km"), number("Z", "km"), number("X_DOT", "km/s"), number("Y_DOT", "km/s"), number("Z_DOT", "km/s"),
]);

static RTN: Table = Table::new("RTN covariance", &[
    number("CR_R", "m²"), number("CT_R", "m²"), number("CT_T", "m²"), number("CN_R", "m²"), number("CN_T", "m²"), number("CN_N", "m²"), number("CRDOT_R", "m²/s"),
    number("CRDOT_T", "m²/s"), number("CRDOT_N", "m²/s"), number("CRDOT_RDOT", "m²/s²"), number("CTDOT_R", "m²/s"), number("CTDOT_T", "m²/s"),
    number("CTDOT_N", "m²/s"), number("CTDOT_RDOT", "m²/s²"), number("CTDOT_TDOT", "m²/s²"), number("CNDOT_R", "m²/s"), number("CNDOT_T", "m²/s"),
    number("CNDOT_N", "m²/s"), number("CNDOT_RDOT", "m²/s²"), number("CNDOT_TDOT", "m²/s²"), number("CNDOT_NDOT", "m²/s²"), number("CDRG_R", "m³/kg"),
    number("CDRG_T", "m³/kg"), number("CDRG_N", "m³/kg"), number("CDRG_RDOT", "m³/(kg.s)"), number("CDRG_TDOT", "m³/(kg.s)"), number("CDRG_NDOT", "m³/(kg.s)"),
    number("CDRG_DRG", "m⁴/kg²"), number("CSRP_R", "m³/kg"), number("CSRP_T", "m³/kg"), number("CSRP_N", "m³/kg"), number("CSRP_RDOT", "m³/(kg.s)"),
    number("CSRP_TDOT", "m³/(kg.s)"), number("CSRP_NDOT", "m³/(kg.s)"), number("CSRP_DRG", "m⁴/kg²"), number("CSRP_SRP", "m⁴/kg²"), number("CTHR_R", "m²/s²"),
    number("CTHR_T", "m²/s²"), number("CTHR_N", "m²/s²"), number("CTHR_RDOT", "m²/s³"), number("CTHR_TDOT", "m²/s³"), number("CTHR_NDOT", "m²/s³"),
    number("CTHR_DRG", "m³/(kg.s²)"), number("CTHR_SRP", "m³/(kg.s²)"), number("CTHR_THR", "m²/s⁴"),
]);

static XYZ: Table = Table::new("XYZ covariance", &[
    number("CX_X", "m²"), number("CY_X", "m²"), number("CY_Y", "m²"), number("CZ_X", "m²"), number("CZ_Y", "m²"), number("CZ_Z", "m²"), number("CXDOT_X", "m²/s"),
    number("CXDOT_Y", "m²/s"), number("CXDOT_Z", "m²/s"), number("CXDOT_XDOT", "m²/s²"), number("CYDOT_X", "m²/s"), number("CYDOT_Y", "m²/s"),
    number("CYDOT_Z", "m²/s"), number("CYDOT_XDOT", "m²/s²"), number("CYDOT_YDOT", "m²/s²"), number("CZDOT_X", "m²/s"), number("CZDOT_Y", "m²/s"),
    number("CZDOT_Z", "m²/s"), number("CZDOT_XDOT", "m²/s²"), number("CZDOT_YDOT", "m²/s²"), number("CZDOT_ZDOT", "m²/s²"), number("CDRG_X", "m³/kg"),
    number("CDRG_Y", "m³/kg"), number("CDRG_Z", "m³/kg"), number("CDRG_XDOT", "m³/(kg.s)"), number("CDRG_YDOT", "m³/(kg.s)"), number("CDRG_ZDOT", "m³/(kg.s)"),
    number("CDRG_DRG", "m⁴/kg²"), number("CSRP_X", "m³/kg"), number("CSRP_Y", "m³/kg"), number("CSRP_Z", "m³/kg"), number("CSRP_XDOT", "m³/(kg.s)"),
    number("CSRP_YDOT", "m³/(kg.s)"), number("CSRP_ZDOT", "m³/(kg.s)"), number("CSRP_DRG", "m⁴/kg²"), number("CSRP_SRP", "m⁴/kg²"), number("CTHR_X", "m²/s²"),
    number("CTHR_Y", "m²/s²"), number("CTHR_Z", "m²/s²"), number("CTHR_XDOT", "m²/s³"), number("CTHR_YDOT", "m²/s³"), number("CTHR_ZDOT", "m²/s³"),
    number("CTHR_DRG", "m³/(kg.s²)"), number("CTHR_SRP", "m³/(kg.s²)"), number("CTHR_THR", "m²/s⁴"),
]);

static AXES: Table = Table::new("covariance axes", &[Key::new("CSIG3EIGVEC3", Type::Numbers("1"))]);

static DETAILS: Table = Table::new("covariance details", &[
    number("DENSITY_FORECAST_UNCERTAINTY", "1"), number("CSCALE_FACTOR_MIN", "1").open(), number("CSCALE_FACTOR", "1").open(), number("CSCALE_FACTOR_MAX", "1").open(),
    free("SCREENING_DATA_SOURCE").open(), Key::new("DCP_SENSITIVITY_VECTOR_POSITION", Type::Numbers("1")).open(), Key::new("DCP_SENSITIVITY_VECTOR_VELOCITY", Type::Numbers("1")).open(),
]);

static FORMAT: Format = Format { root: "cdm", version: "CCSDS_CDM_VERS", what: "a conjunction data message", since: [1.0, 2.0], then: State::Metadata };

const GENERAL: u8 = 0;
const DETERMINATIONS: u8 = 1;
const PARAMETER: u8 = 2;
const STATES: u8 = 3;
const COVARIANCE: u8 = 4;
const OTHER_COVARIANCE: u8 = 5;
const DETAIL: u8 = 6;
const USER: u8 = 7;
/// Chooses a part by its name in XML.
const PARTS: u8 = 8;

struct Reader<'u> {
    core: Core<'u>,
    relative: Option<Block>,
    /// Whether comments still belong to the relative metadata.
    first: bool,
    /// Whether the object before the next metadata is complete; only used for `KEY = value` text.
    complete: bool,
    metadata: Option<Block>,
    comments: Option<Comments>,
    /// Blocks of an object by the numbers of their states.
    blocks: [Option<Block>; 7],
    user: Option<User>,
    objects: Vec<Object>,
}

impl Cdm {
    /// As in Orekit, a missing MISS_DISTANCE is zero, and the parameters of an object that are not part of the standard also
    /// become those of the objects before it.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>) -> Outcome<Self> { Self::read(bytes, times, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), relative: None, first: true, complete: false, metadata: None, comments: None, blocks: Default::default(), user: None,
            objects: Vec::new(),
        };
        r.read(bytes)?;
        r.end_data()?;
        let relative = r.relative.filter(|_| !r.objects.is_empty()).ok_or_else(|| Error::refused("message without data"))?;
        Ok(Self { header: r.core.finish_header(), relative, objects: r.objects })
    }
}

impl Message for Cdm {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        out.block(&self.relative);
        for o in &self.objects {
            out.block(&o.metadata);
            out.section("data");
            out.comments(&o.comments);
            let blocks = [o.determination.as_ref(), o.parameters.as_ref(), Some(&o.state), o.covariance.as_ref(), o.other_covariance.as_ref(), o.covariance_details.as_ref()];
            blocks.into_iter().flatten().for_each(|b| out.block(b));
            if let Some(user) = &o.user { out.user(user); }
        }
    }

    /// Orekit leaves out most of what only messages of version 2 have; the same is left out here, and
    /// a relative position or velocity without all of its coordinates.
    fn put(&self, out: &mut Writer) -> Outcome {
        let r = &self.relative;
        out.start(&FORMAT, 17, 8000, &self.header)?;
        out.enter("relativeMetadataData", "");
        out.comments(r.comments());
        out.required(r, &["TCA", "MISS_DISTANCE"])?;
        out.others(r, &["RELATIVE_SPEED"]);
        let mut vectors = vec!["RELATIVE_POSITION_R", "RELATIVE_POSITION_T", "RELATIVE_POSITION_N", "RELATIVE_VELOCITY_R", "RELATIVE_VELOCITY_T", "RELATIVE_VELOCITY_N"];
        if r.present(&vectors[3..]).is_err() { vectors.truncate(3); }
        if r.present(&vectors[..3]).is_err() { vectors.drain(..3); }
        if !vectors.is_empty() {
            out.enter("relativeStateVector", "");
            out.others(r, &vectors);
            out.exit();
        }
        out.others(r, &["START_SCREEN_PERIOD", "STOP_SCREEN_PERIOD", "SCREEN_VOLUME_FRAME", "SCREEN_VOLUME_SHAPE", "SCREEN_VOLUME_X", "SCREEN_VOLUME_Y",
            "SCREEN_VOLUME_Z", "SCREEN_ENTRY_TIME", "SCREEN_EXIT_TIME", "COLLISION_PROBABILITY", "COLLISION_PROBABILITY_METHOD"]);
        out.exit();
        self.objects.iter().try_for_each(|o| o.write(out))?;
        out.end();
        Ok(())
    }
}

impl Object {
    fn write(&self, out: &mut Writer) -> Outcome {
        let m = &self.metadata;
        out.enter("segment", "");
        out.enter("metadata", "");
        out.comments(m.comments());
        out.required(m, &["OBJECT", "OBJECT_DESIGNATOR", "CATALOG_NAME", "OBJECT_NAME", "INTERNATIONAL_DESIGNATOR"])?;
        out.others(m, &["OBJECT_TYPE", "OPERATOR_CONTACT_POSITION", "OPERATOR_ORGANIZATION", "OPERATOR_PHONE", "OPERATOR_EMAIL"]);
        out.required(m, &["EPHEMERIS_NAME", "COVARIANCE_METHOD", "MANEUVERABLE"])?;
        out.others(m, &["ORBIT_CENTER"]);
        out.required(m, &["REF_FRAME"])?;
        out.others(m, &["GRAVITY_MODEL", "ATMOSPHERIC_MODEL", "N_BODY_PERTURBATIONS", "SOLAR_RAD_PRESSURE", "EARTH_TIDES", "INTRACK_THRUST"]);
        out.exit();
        out.enter("data", "");
        if let Some(b) = &self.determination {
            out.comments(&self.comments);
            out.enter("odParameters", "");
            out.comments(b.comments());
            out.others(b, &["TIME_LASTOB_START", "TIME_LASTOB_END", "RECOMMENDED_OD_SPAN", "ACTUAL_OD_SPAN", "OBS_AVAILABLE", "OBS_USED", "TRACKS_AVAILABLE", "TRACKS_USED",
                "RESIDUALS_ACCEPTED", "WEIGHTED_RMS"]);
            out.exit();
        }
        if let Some(b) = &self.parameters {
            out.enter("additionalParameters", "");
            out.comments(b.comments());
            out.others(b, &["AREA_PC", "AREA_DRG", "AREA_SRP", "MASS", "CD_AREA_OVER_MASS", "CR_AREA_OVER_MASS", "THRUST_ACCELERATION", "SEDR"]);
            out.exit();
        }
        out.enter("stateVector", "");
        out.comments(self.state.comments());
        out.required(&self.state, &["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"])?;
        out.exit();
        let c = self.covariance.as_ref().ok_or_else(|| Error::unchecked("object without covariance"))?;
        out.enter("covarianceMatrix", "");
        out.comments(c.comments());
        RTN.keys[..21].iter().try_for_each(|k| out.required(c, &[k.name]))?;
        RTN.keys[21..].iter().for_each(|k| out.others(c, &[k.name]));
        for _ in ["covarianceMatrix", "data", "segment"] { out.exit(); }
        Ok(())
    }

    /// Position (m) and velocity.
    pub fn state(&self) -> [[f64; 3]; 2] { [self.state.numbers(["X", "Y", "Z"]), self.state.numbers(["X_DOT", "Y_DOT", "Z_DOT"])] }

    /// Covariance along the position, the track and the normal of the orbit: position, velocity, drag, radiation pressure
    /// and thrust, NaN where the message gives none.
    pub fn covariance(&self) -> Option<[[f64; 9]; 9]> { self.covariance.as_ref().map(|c| c.symmetric(0)) }
}

impl Reader<'_> {
    fn other_covariance(&self) -> Option<&str> { self.metadata.as_ref().and_then(|m| m.text("ALT_COV_TYPE")) }

    fn comment(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = State::Own(if self.core.xml { PARTS } else { DETERMINATIONS });
        if self.comments.is_none() {
            self.end_metadata()?;
            self.start_data()?;
            self.core.next = State::Own(DETERMINATIONS);
        }
        let comments = self.comments.as_mut().ok_or_else(|| Error::unchecked("no object is open"))?;
        let taken = t.name == "COMMENT" && !comments.closed;
        if taken {
            comments.add(t);
            comments.closed = true;
        }
        Ok(taken)
    }

    /// Opens the block of a state, with the comments of the one before if that has nothing else.
    fn open(&mut self, n: u8) {
        let i = n as usize;
        let table = match n {
            DETERMINATIONS => &DETERMINATION, PARAMETER => &PARAMETERS, STATES => &STATE, COVARIANCE => &RTN, DETAIL => &DETAILS,
            _ if self.other_covariance() == Some("XYZ") => &XYZ,
            _ => &AXES,
        };
        let created = self.blocks[i].is_none();
        if created {
            self.blocks[i] = Some(Block::new(table));
        }
        let (before, from) = self.blocks.split_at_mut(i);
        let (Some(block), previous) = (&mut from[0], &mut before[i - 1]) else { return };
        if created || n != OTHER_COVARIANCE { Block::adopt(previous, &mut block.notes); }
    }

    fn part(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        let other = self.other_covariance().is_some();
        let then = match n { COVARIANCE if !other => State::Metadata, _ => State::Own(n + 1) };
        self.core.next = if self.core.xml { State::Own(PARTS) } else { then };
        self.complete |= n == COVARIANCE;
        if n == OTHER_COVARIANCE && !other { return Ok(false); }
        if (n == STATES || n == COVARIANCE) && self.blocks[n as usize].is_none() {
            // these are never made anew
            let table = if n == STATES { &STATE } else { &RTN };
            let here = t.name == "COMMENT" || table.position(t.name).is_some() || self.metadata.is_none();
            return if here { Err(Error::unchecked(format!("no {} can be here", table.name))) } else { Ok(false) };
        }
        self.open(n);
        let context = Context { reads: self.core.reads, system: Some("UTC"), origin: None, counter: Counter::PLAIN, known: self.metadata.is_some() };
        let block = self.blocks[n as usize].as_mut().ok_or_else(|| Error::unchecked("no object is open"))?;
        if n == PARAMETER && t.name == "COV_CONFIDENCE_METHOD" && t.kind == Kind::Entry { block.present(&["COV_CONFIDENCE"])?; }
        block.take(t, &context)
    }

    fn user(&mut self, t: &Token) -> Outcome<bool> {
        self.core.next = if self.core.xml { State::Own(PARTS) } else { State::Metadata };
        let user = self.user.get_or_insert_default();
        Block::adopt(&mut self.blocks[DETAIL as usize], &mut user.notes);
        if t.name == "COMMENT" { Ok(user.notes.add(t)) } else { user.take(t) }
    }

    /// Part of an XML message by its name.
    fn choose(&mut self, t: &Token) -> Outcome<bool> {
        let start = t.kind == Kind::Start;
        match t.name {
            "metadata" if start => self.core.next = State::Metadata,
            "relativeMetadataData" if t.kind == Kind::Stop => self.core.next = State::Metadata,
            "relativeMetadataData" if start => if self.metadata.is_some() { return Ok(false) } else { self.start_metadata()? },
            "metadata" if t.kind == Kind::Stop => {
                self.end_metadata()?;
                self.core.next = State::Structure;
            }
            "COMMENT" => {
                if let Some(comments) = &mut self.comments { return Ok(comments.add(t)); }
                if t.kind != Kind::Entry { return Ok(true); }
                let block = if std::mem::take(&mut self.first) { &mut self.relative } else { &mut self.metadata };
                block.as_mut().ok_or_else(|| Error::unchecked("comment without metadata"))?.notes.add(t);
            }
            _ if self.first => return Ok(false),
            "segment" => {}
            "relativeStateVector" => self.core.next = State::Metadata,
            "odParameters" | "additionalParameters" | "stateVector" | "covarianceMatrix" | "userDefinedParameters" => {
                self.comments.as_mut().ok_or_else(|| Error::unchecked("data without metadata"))?.closed = true;
                let part = match t.name {
                    "odParameters" => Some(DETERMINATIONS), "additionalParameters" => Some(PARAMETER), "stateVector" => Some(STATES),
                    "covarianceMatrix" => self.covariance_part(), _ => Some(USER),
                };
                if start && t.name == "userDefinedParameters" { self.user.get_or_insert_default(); }
                if !start { self.core.next = State::Structure; } else if let Some(part) = part { self.core.next = State::Own(part); }
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    /// The covariances of an object all have the same name in XML.
    fn covariance_part(&self) -> Option<u8> {
        let has = |n: u8| self.blocks[n as usize].is_some();
        if self.other_covariance().is_none() || self.blocks[COVARIANCE as usize].as_ref().is_some_and(|c| c.number("CR_R").is_none()) { return Some(COVARIANCE); }
        if !has(OTHER_COVARIANCE) { Some(OTHER_COVARIANCE) } else if !has(DETAIL) { Some(DETAIL) } else { None }
    }
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn after_header(&mut self) { self.core.next = State::Own(PARTS); }

    fn start_metadata(&mut self) -> Outcome {
        if self.metadata.is_some() { return Err(elsewhere()); }
        if self.first { self.relative = Some(Block::new(&RELATIVE)); }
        let mut metadata = Block::new(&METADATA);
        metadata.set("ORBIT_CENTER", Value::Center(Center::new("EARTH")));
        self.metadata = Some(metadata);
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        if self.complete && !self.core.xml {
            self.end_data()?;
            self.complete = false;
        }
        if self.metadata.is_none() { self.start_metadata()?; }
        self.core.next = State::Own(if self.core.xml { PARTS } else { GENERAL });
        let context = Context { reads: self.core.reads, system: Some("UTC"), origin: None, counter: Counter::PLAIN, known: true };
        let (relative, metadata) = (self.relative.as_mut().ok_or_else(|| Error::unchecked("no relative metadata"))?, self.metadata.as_mut().ok_or_else(|| Error::unchecked("no object is open"))?);
        if t.name == "COMMENT" && self.first && t.kind == Kind::Entry { return Ok(relative.notes.add(t)); }
        self.first = false;
        if t.name != "COMMENT" && relative.take_here(t, &context)? { return Ok(true); }
        if !metadata.take_here(t, &context)? { return Ok(false); }
        if t.kind == Kind::Entry && t.name == "OBJECT" { metadata.set("TIME_SYSTEM", Value::Choice("UTC")); }
        if t.kind == Kind::Entry && t.name == "ALT_COV_REF_FRAME" {
            let known = metadata.frame(t.name).is_some_and(|f| f.kind == Celestial && (f.name == "GCRF" || f.name == "EME2000" || f.name.contains("ITRF")));
            if !known || metadata.get("ALT_COV_TYPE").is_none() { return Err(t.wrong()); }
        }
        Ok(true)
    }

    fn end_metadata(&mut self) -> Outcome {
        let (relative, metadata) = (self.relative.as_mut().ok_or_else(|| Error::unchecked("no relative metadata"))?, self.metadata.as_ref().ok_or_else(|| Error::unchecked("no object is open"))?);
        metadata.require(&["OBJECT", "OBJECT_DESIGNATOR", "CATALOG_NAME", "OBJECT_NAME", "INTERNATIONAL_DESIGNATOR", "EPHEMERIS_NAME", "COVARIANCE_METHOD",
            "MANEUVERABLE", "REF_FRAME"])?;
        relative.require(&["TCA"])?;
        if relative.get("MISS_DISTANCE").is_none() { relative.set("MISS_DISTANCE", Value::Number(0.0)); }
        self.core.next = State::Structure;
        match (relative.text("SCREEN_TYPE"), relative.text("SCREEN_VOLUME_SHAPE")) {
            (Some("SHAPE"), shape) => {
                relative.present(&["SCREEN_ENTRY_TIME", "SCREEN_EXIT_TIME", "SCREEN_VOLUME_SHAPE"])?;
                relative.present(if shape == Some("SPHERE") { &["SCREEN_VOLUME_RADIUS"] } else { &["SCREEN_VOLUME_FRAME", "SCREEN_VOLUME_X", "SCREEN_VOLUME_Y", "SCREEN_VOLUME_Z"] })
            }
            (Some(_), _) => relative.present(&["SCREEN_PC_THRESHOLD"]),
            _ => Ok(()),
        }
    }

    fn start_data(&mut self) -> Outcome {
        (self.blocks[STATES as usize], self.blocks[COVARIANCE as usize]) = (Some(Block::new(&STATE)), Some(Block::new(&RTN)));
        self.comments = Some(Comments::default());
        self.core.next = State::Own(if self.core.xml { PARTS } else { GENERAL });
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        let Some(metadata) = self.metadata.take() else {
            (self.blocks, self.comments, self.user) = Default::default();
            return Ok(());
        };
        let [_, determination, parameters, state, covariance, other_covariance, covariance_details] = std::mem::take(&mut self.blocks);
        let state = state.ok_or_else(|| Error::unchecked("object without state vector"))?;
        state.require(&["X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"])?;
        match (metadata.text("ALT_COV_TYPE"), &covariance, &other_covariance) {
            (None, Some(c), _) | (Some("XYZ"), _, Some(c)) => c.table.keys[..21].iter().try_for_each(|k| c.require(&[k.name]))?,
            (Some(_), _, Some(c)) if let Some(Value::Numbers(v)) = c.get("CSIG3EIGVEC3") => if v.iter().any(|x| x.is_nan()) { return Err(missing("CSIG3EIGVEC3")); },
            _ => return Err(Error::unchecked("object without covariance")),
        }
        let user = self.user.take().filter(|u| !u.values.is_empty());
        if user.is_some() { for o in &mut self.objects { o.user = user.clone(); } }
        let comments = self.comments.take().unwrap_or_default().lines;
        self.objects.push(Object { metadata, comments, determination, parameters, state, covariance, other_covariance, covariance_details, user });
        Ok(())
    }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        match n { GENERAL => self.comment(t), USER => self.user(t), PARTS => self.choose(t), _ => self.part(n, t) }
    }
}
