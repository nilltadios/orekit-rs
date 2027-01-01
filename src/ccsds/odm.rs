//! Messages about one orbit: OPM with a state and manoeuvres, OMM with mean elements.
use super::block::{date, integer, number, upper, Block, Context, Key, Table, Type, Value};
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::times::Times;
use super::token::*;
use crate::reading::Reading;
use std::cell::Cell;
use super::dump::{Dump, Message};
use super::write::{unwritten, Writer};
use crate::errors::{Error, Orekit};
use super::Header;
use crate::math::fast;
use crate::orbits::{Anomaly, Keplerian};
use crate::time::{Epoch, Scale, Utc};
use crate::tle::Tle;

/// An orbit parameter message; `segments` are of the same shape as in [`Omm`]. Orekit accepts more than one in XML.
#[derive(Clone, Debug)]
pub struct Opm { pub header: Header, pub segments: Vec<Segment>, pub mu: f64 }

/// An orbit mean-elements message.
#[derive(Clone, Debug)]
pub struct Omm { pub header: Header, pub segments: Vec<Segment>, pub mu: f64 }

#[derive(Clone, Debug)]
pub struct Segment {
    pub metadata: Block,
    /// Only in an OPM.
    pub state: Option<Block>,
    pub elements: Option<Block>,
    pub spacecraft: Option<Block>,
    /// Only in an OMM.
    pub tle: Option<Block>,
    pub covariance: Option<Block>,
    pub maneuvers: Vec<Block>,
    pub user: Option<User>,
    /// That of the spacecraft parameters, or else the one given to the parser.
    pub mass: f64,
}

/// Parameters that are not part of the standard, in the order of the file.
#[derive(Clone, Debug, Default)]
pub struct User { pub(super) notes: Comments, pub values: Vec<(String, String)> }

/// Values for what a message does not say: the gravitational parameter (m³/s²), NaN if not known, and the mass (kg).
#[derive(Clone, Copy, Debug)]
pub struct Defaults { pub mu: f64, pub mass: f64 }

impl Message for Opm {
    fn dump(&self, out: &mut Dump) { dump(&self.header, &self.segments, self.mu, out) }

    /// As with Orekit, accelerations are left out and manoeuvres must have a duration and a change of mass.
    fn put(&self, out: &mut Writer) -> Outcome {
        out.start(&OPM, 18, 4000, &self.header)?;
        for s in &self.segments {
            s.write_metadata(out, &[])?;
            if let Some(b) = &s.state {
                out.enter("stateVector", "");
                out.comments(b.comments());
                out.required(b, &["EPOCH", "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"])?;
                out.exit();
            }
            if let Some(b) = &s.elements {
                out.enter("keplerianElements", "");
                out.comments(b.comments());
                out.required(b, &["SEMI_MAJOR_AXIS", "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE", "ARG_OF_PERICENTER"])?;
                out.required(b, &[if b.number("TRUE_ANOMALY").is_some() { "TRUE_ANOMALY" } else { "MEAN_ANOMALY" }, "GM"])?;
                out.exit();
            }
            s.write_spacecraft(out);
            s.write_covariance(out)?;
            for m in &s.maneuvers {
                out.enter("maneuverParameters", "");
                out.comments(m.comments());
                out.required(m, &["MAN_EPOCH_IGNITION", "MAN_DURATION", "MAN_DELTA_MASS", "MAN_REF_FRAME", "MAN_DV_1", "MAN_DV_2", "MAN_DV_3"])?;
                out.exit();
            }
            s.end(out);
        }
        out.end();
        Ok(())
    }
}

impl Message for Omm {
    fn dump(&self, out: &mut Dump) { dump(&self.header, &self.segments, self.mu, out) }

    /// As with Orekit, the anomaly is always called the mean one, and a message with TLE parameters must have BSTAR and the
    /// derivatives of the mean motion, while BTERM and AGOM are left out.
    fn put(&self, out: &mut Writer) -> Outcome {
        out.start(&OMM, 19, 4000, &self.header)?;
        for s in &self.segments {
            s.write_metadata(out, &["MEAN_ELEMENT_THEORY"])?;
            let theory = s.metadata.text("MEAN_ELEMENT_THEORY").unwrap_or_default();
            if let Some(b) = &s.elements {
                out.enter("meanElements", "");
                out.comments(b.comments());
                let size = if theory.contains("SGP") || theory.contains("SDP") { "MEAN_MOTION" } else { "SEMI_MAJOR_AXIS" };
                out.required(b, &["EPOCH", size, "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE", "ARG_OF_PERICENTER"])?;
                let anomaly = b.number("TRUE_ANOMALY").or(b.number("MEAN_ANOMALY")).ok_or_else(|| unwritten("MEAN_ANOMALY"))?;
                out.number("MEAN_ANOMALY", anomaly / crate::units::DEGREE, "deg");
                out.others(b, &["GM"]);
                out.exit();
            }
            s.write_spacecraft(out);
            if let Some(b) = &s.tle {
                out.enter("tleParameters", "");
                out.comments(b.comments());
                out.required(b, &["EPHEMERIS_TYPE", "CLASSIFICATION_TYPE", "NORAD_CAT_ID", "ELEMENT_SET_NO", "REV_AT_EPOCH"])?;
                out.number("BSTAR", b.number("BSTAR").ok_or_else(|| unwritten("BSTAR"))?, "");
                out.required(b, &["MEAN_MOTION_DOT", "MEAN_MOTION_DDOT"])?;
                out.exit();
            }
            s.write_covariance(out)?;
            s.end(out);
        }
        out.end();
        Ok(())
    }
}

fn dump(header: &Header, segments: &[Segment], mu: f64, out: &mut Dump) {
    out.header(header);
    for s in segments {
        out.block(&s.metadata);
        let parts = [&s.state, &s.elements, &s.spacecraft, &s.tle, &s.covariance];
        parts.into_iter().flatten().chain(&s.maneuvers).for_each(|b| out.block(b));
        if let Some(user) = &s.user { out.user(user); }
        out.section("body");
        out.number("mass", s.mass);
        out.number("mu", mu);
    }
}

const COMMON: [Key; 6] = [
    Key::new("TIME_SYSTEM", Type::TimeSystem), upper("OBJECT_NAME"), upper("OBJECT_ID"), Key::new("CENTER_NAME", Type::Center),
    Key::new("REF_FRAME", Type::Frame(&[Celestial])), upper("REF_FRAME_EPOCH"),
];
static OPM_METADATA: Table = Table::new("metadata", &COMMON);
const OMM_KEYS: [Key; 7] = {
    let [a, b, c, d, e, f] = COMMON;
    [a, b, c, d, e, f, upper("MEAN_ELEMENT_THEORY")]
};
static OMM_METADATA: Table = Table::new("metadata", &OMM_KEYS);

pub(super) static STATE: Table = Table::new("state vector", &[
    date("EPOCH"), number("X", "km"), number("Y", "km"), number("Z", "km"), number("X_DOT", "km/s"), number("Y_DOT", "km/s"), number("Z_DOT", "km/s"),
    number("X_DDOT", "km/s²"), number("Y_DDOT", "km/s²"), number("Z_DDOT", "km/s²"),
]);

static ELEMENTS: Table = Table::new("elements", &[
    date("EPOCH"), number("SEMI_MAJOR_AXIS", "km"), number("MEAN_MOTION", "rev/d").open(), number("ECCENTRICITY", "1"), number("INCLINATION", "°"),
    number("RA_OF_ASC_NODE", "°"), number("ARG_OF_PERICENTER", "°"), number("TRUE_ANOMALY", "°"), number("MEAN_ANOMALY", "°"), number("GM", "km³/s²"),
]);

static SPACECRAFT: Table = Table::new("spacecraft", &[
    number("MASS", "kg"), number("SOLAR_RAD_AREA", "m²"), number("SOLAR_RAD_COEFF", "1"), number("DRAG_AREA", "m²"), number("DRAG_COEFF", "1"),
]);

pub(super) static COVARIANCE: Table = Table::new("covariance", &[
    date("EPOCH"), Key::new("COV_REF_FRAME", Type::Frame(&[Celestial, Orbit, Spacecraft])),
    number("CX_X", "km²"), number("CY_X", "km²"), number("CY_Y", "km²"), number("CZ_X", "km²"), number("CZ_Y", "km²"), number("CZ_Z", "km²"),
    number("CX_DOT_X", "km²/s"), number("CX_DOT_Y", "km²/s"), number("CX_DOT_Z", "km²/s"), number("CX_DOT_X_DOT", "km²/s²"),
    number("CY_DOT_X", "km²/s"), number("CY_DOT_Y", "km²/s"), number("CY_DOT_Z", "km²/s"), number("CY_DOT_X_DOT", "km²/s²"), number("CY_DOT_Y_DOT", "km²/s²"),
    number("CZ_DOT_X", "km²/s"), number("CZ_DOT_Y", "km²/s"), number("CZ_DOT_Z", "km²/s"), number("CZ_DOT_X_DOT", "km²/s²"), number("CZ_DOT_Y_DOT", "km²/s²"),
    number("CZ_DOT_Z_DOT", "km²/s²"),
]);
static MANEUVER: Table = Table::new("maneuver", &[
    date("MAN_EPOCH_IGNITION").open(), number("MAN_DURATION", "s").open(), number("MAN_DELTA_MASS", "kg").open(),
    Key::new("MAN_REF_FRAME", Type::Frame(&[Celestial, Orbit])).open(),
    number("MAN_DV_1", "km/s").open(), number("MAN_DV_2", "km/s").open(), number("MAN_DV_3", "km/s").open(),
]);

static TLE: Table = Table::new("TLE parameters", &[
    integer("EPHEMERIS_TYPE"), Key::new("CLASSIFICATION_TYPE", Type::Character), integer("NORAD_CAT_ID"), integer("ELEMENT_SET_NO"), integer("REV_AT_EPOCH"),
    number("BSTAR", "1/ER"), number("BTERM", "m²/kg"), number("MEAN_MOTION_DOT", "2rev/d²"), number("MEAN_MOTION_DDOT", "6rev/d³"), number("AGOM", "m²/kg"),
]);

static OPM: Format = Format { root: "opm", version: "CCSDS_OPM_VERS", what: "an orbit parameter message", since: [3.0, 3.0], then: State::Metadata };
static OMM: Format = Format { root: "omm", version: "CCSDS_OMM_VERS", what: "an orbit mean-elements message", since: [3.0, 3.0], then: State::Metadata };

/// Blocks of a segment in the order of the text format, by their names in XML.
const OPM_PARTS: [&str; 6] = ["stateVector", "keplerianElements", "spacecraftParameters", "covarianceMatrix", "maneuverParameters", "userDefinedParameters"];
const OMM_PARTS: [&str; 5] = ["meanElements", "spacecraftParameters", "tleParameters", "covarianceMatrix", "userDefinedParameters"];
/// State that chooses the block by its name in XML.
const BLOCKS: u8 = 100;

struct Reader<'u> {
    core: Core<'u>,
    defaults: Defaults,
    parts: &'static [&'static str],
    metadata: Option<Block>,
    /// The blocks before the user-defined one; that of an OPM manoeuvre is the one being read.
    blocks: Vec<Option<Block>>,
    maneuvers: Vec<Block>,
    user: Option<User>,
    segments: Vec<Segment>,
    /// Gravitational parameters found in the message, and used for it.
    parsed: f64,
    /// Whether the centre is a body of which Orekit knows the gravitational parameter.
    known: bool,
}

impl Opm {
    /// Orekit forgets a manoeuvre without epoch, frame or velocity change at the end of the message, and so does the port.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Outcome<Self> { Self::read(bytes, times, defaults, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults, how: &mut Reading) -> Outcome<Self> {
        let (header, segments, mu) = Reader::run(bytes, times.into(), defaults, &OPM, &OPM_PARTS, how, &Cell::default())?;
        Ok(Self { header, segments, mu })
    }
}

impl Omm {
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults) -> Outcome<Self> { Self::read(bytes, times, defaults, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, defaults: Defaults, how: &mut Reading) -> Outcome<Self> {
        let (header, segments, mu) = Reader::run(bytes, times.into(), defaults, &OMM, &OMM_PARTS, how, &Cell::default())?;
        Ok(Self { header, segments, mu })
    }

    /// The elements for the SGP4 model, as Orekit's `generateTLE` makes them.
    pub fn tle(&self, utc: &Utc) -> Outcome<Tle> {
        let s = &self.segments[0];
        let tle = s.tle.as_ref().ok_or_else(|| Error::from(Orekit::CcsdsMissingOptionalValue))?;
        let elements = s.elements.as_ref().ok_or_else(|| Error::unchecked("no elements"))?;
        launch(s.metadata.text("OBJECT_ID").unwrap_or_default())?;
        // NaN stays, as in Orekit
        let number = |block: &Block, name| if let Some(Value::Number(v)) = block.get(name) { *v } else { 0.0 };
        let angle = |name| fast::normalize_angle(number(elements, name), std::f64::consts::PI);
        let id = |name| tle.integer(name).unwrap_or(0) as u32;
        // from other dates Orekit makes a model that has no states, or none
        let epoch = elements.date("EPOCH").filter(|d| !d.0.is_nan()).ok_or_else(|| Error::refused("an EPOCH that is not a number"))?;
        Ok(Tle {
            satellite: id("NORAD_CAT_ID"), epoch, epoch_utc: Scale::Utc(utc).to_date_time(epoch),
            mean_motion: number(elements, "MEAN_MOTION"), mean_motion_dot: number(tle, "MEAN_MOTION_DOT") / 2.0, mean_motion_ddot: number(tle, "MEAN_MOTION_DDOT") / 6.0,
            e: number(elements, "ECCENTRICITY"), i: number(elements, "INCLINATION"), pa: angle("ARG_OF_PERICENTER"), raan: angle("RA_OF_ASC_NODE"),
            mean_anomaly: if elements.get("TRUE_ANOMALY").is_some() { angle("TRUE_ANOMALY") } else { angle("MEAN_ANOMALY") },
            bstar: number(tle, "BSTAR"), element_number: id("ELEMENT_SET_NO"), revolution: id("REV_AT_EPOCH") as i32,
        })
    }
}

/// Year, number and piece of a launch, as in 1998-067A.
pub(super) fn launch(id: &str) -> Outcome<(i32, i32, &str)> {
    let parts = || {
        let (year, rest) = id.split_once('-')?;
        let (number, piece) = rest.split_at_checked(3)?;
        let digits = |t: &str, n| t.len() == n && t.bytes().all(|c| c.is_ascii_digit());
        let fits = digits(year, 4) && digits(number, 3) && (1..=3).contains(&piece.len()) && piece.bytes().all(|c| c.is_ascii_uppercase());
        if fits { Some((year.parse().ok()?, number.parse().ok()?, piece)) } else { None }
    };
    parts().ok_or_else(|| Error::new(Orekit::NotValidInternationalDesignator, [id.into()]))
}

impl Segment {
    /// Starts a segment; `more` are keys of only one kind of message.
    fn write_metadata(&self, out: &mut Writer, more: &[&str]) -> Outcome {
        let m = &self.metadata;
        out.mission_time(m.text("TIME_SYSTEM").ok_or_else(|| missing("TIME_SYSTEM"))?)?;
        out.enter("segment", "");
        out.enter("metadata", "");
        out.comments(m.comments());
        out.required(m, &["OBJECT_NAME", "OBJECT_ID", "CENTER_NAME", "REF_FRAME"])?;
        out.others(m, &["REF_FRAME_EPOCH"]);
        out.required(m, &["TIME_SYSTEM"])?;
        out.required(m, more)?;
        out.exit();
        out.enter("data", "");
        Ok(())
    }

    fn end(&self, out: &mut Writer) {
        out.user(self.user.as_ref(), "userDefinedParameters", "");
        out.exit();
        out.exit();
    }

    fn write_spacecraft(&self, out: &mut Writer) {
        let Some(b) = &self.spacecraft else { return };
        out.enter("spacecraftParameters", "");
        out.comments(b.comments());
        out.others(b, &["MASS", "SOLAR_RAD_AREA", "SOLAR_RAD_COEFF", "DRAG_AREA", "DRAG_COEFF"]);
        out.exit();
    }

    fn write_covariance(&self, out: &mut Writer) -> Outcome {
        let Some(b) = &self.covariance else { return Ok(()) };
        out.enter("covarianceMatrix", "");
        out.comments(b.comments());
        out.optional("COV_REF_FRAME", b.text("COV_REF_FRAME").or(self.metadata.text("REF_FRAME")));
        COVARIANCE.keys[2..].iter().try_for_each(|k| out.required(b, &[k.name]))?;
        out.exit();
        Ok(())
    }

    /// Position (m), velocity and acceleration of an OPM; the acceleration is zero if it is not given.
    pub fn state(&self) -> Option<(Epoch, [[f64; 3]; 3])> {
        let s = self.state.as_ref()?;
        let a = s.numbers(["X_DDOT", "Y_DDOT", "Z_DDOT"]);
        Some((s.date("EPOCH")?, [s.numbers(["X", "Y", "Z"]), s.numbers(["X_DOT", "Y_DOT", "Z_DOT"]), if a.iter().all(|v| v.is_nan()) { [0.0; 3] } else { a }]))
    }

    /// Orbital elements (m, rad).
    pub fn keplerian(&self) -> Option<Keplerian> {
        let e = self.elements.as_ref()?;
        let [a, ecc, i, pa, raan, true_anomaly, mean] = e.numbers(["SEMI_MAJOR_AXIS", "ECCENTRICITY", "INCLINATION", "ARG_OF_PERICENTER", "RA_OF_ASC_NODE", "TRUE_ANOMALY", "MEAN_ANOMALY"]);
        let (anomaly, kind) = if mean.is_nan() { (true_anomaly, Anomaly::True) } else { (mean, Anomaly::Mean) };
        Some(Keplerian { a, e: ecc, i, perigee: pa, node: raan, anomaly, kind })
    }

    /// Covariance of position (m) and velocity (m/s).
    pub fn covariance(&self) -> Option<[[f64; 6]; 6]> { self.covariance.as_ref().map(|c| c.symmetric(2)) }
}

impl<'u> Reader<'u> {
    fn run(bytes: &[u8], times: Times<'u>, defaults: Defaults, format: &'static Format, parts: &'static [&'static str], how: &'u mut Reading, noted: &'u Cell<&'static str>) -> Outcome<(Header, Vec<Segment>, f64)> {
        let mut r = Self {
            core: Core::new(bytes, format, times, how, noted), defaults, parts, metadata: None, blocks: vec![None; parts.len() - 1], maneuvers: Vec::new(), user: None,
            segments: Vec::new(), parsed: f64::NAN, known: false,
        };
        r.read(bytes)?;
        r.end_data()?;
        let mu = r.mu()?;
        Ok((r.core.finish_header(), r.segments, mu))
    }

    fn mu(&self) -> Outcome<f64> {
        let mu = if self.parsed.is_nan() { self.defaults.mu } else { self.parsed };
        if !mu.is_nan() { return Ok(mu); }
        // Orekit takes that of the centre from the ephemerides
        Err(if self.known { Error::refused("the gravitational parameter is not given") } else { Orekit::CcsdsUnknownGm.into() })
    }

    fn is_omm(&self) -> bool { self.parts.len() == OMM_PARTS.len() }

    fn new_block(&self, n: usize) -> Block {
        let table = match self.parts[n] {
            "stateVector" => &STATE, "spacecraftParameters" => &SPACECRAFT, "covarianceMatrix" => &COVARIANCE, "maneuverParameters" => &MANEUVER,
            "tleParameters" => &TLE,
            _ => &ELEMENTS,
        };
        let mut block = Block::new(table);
        if self.parts[n] == "tleParameters" {
            block.set("EPHEMERIS_TYPE", Value::Integer(0));
            block.set("CLASSIFICATION_TYPE", Value::Text("U".into()));
        }
        block
    }

    /// Comments found where nothing else followed belong to the next block. This does not go for the state vector.
    fn comments_before(&mut self, n: usize) -> Comments {
        let mut moved = Comments::default();
        if n > 0 && self.parts[n - 1] != "stateVector" { Block::adopt(&mut self.blocks[n - 1], &mut moved); }
        moved
    }

    fn context(&self) -> Context<'u> {
        Context::mission(self.core.reads, self.metadata.as_ref())
    }

    /// The part after the last one: values that are not part of the standard.
    fn user(&mut self, t: &Token) -> Outcome<bool> {
        if self.user.is_none() { self.user = Some(User { notes: self.comments_before(self.parts.len() - 1), values: Vec::new() }); }
        let user = self.user.get_or_insert_default();
        user.take(t)
    }

    /// Checks a finished segment and keeps it.
    fn check(&mut self, metadata: Block) -> Outcome<Segment> {
        let omm = self.is_omm();
        let mut blocks = std::mem::take(&mut self.blocks);
        self.blocks = vec![None; blocks.len()];
        let mut block = |name: &str| self.parts.iter().position(|p| *p == name).and_then(|i| blocks.get_mut(i)?.take());
        let (state, mut elements) = (block("stateVector"), block(if omm { "meanElements" } else { "keplerianElements" }));
        let (spacecraft, tle, mut covariance) = (block("spacecraftParameters"), block("tleParameters"), block("covarianceMatrix"));
        if let Some(e) = &mut elements {
            if let Some(s) = &state { if let Some(epoch) = s.date("EPOCH") { e.set("EPOCH", Value::Date(epoch)); } }
            else if !omm { return Err(Error::unchecked("elements without a state")); }
            if tle.is_some() {
                if e.get("GM").is_none() { e.set("GM", Value::Number(crate::tle::MU)); }
                if e.get("MEAN_MOTION").is_none() { return Err(Error::unchecked("MEAN_MOTION is missing")); }
                let (mu, [n]) = (e.number("GM").unwrap_or(f64::NAN), e.numbers(["MEAN_MOTION"]));
                e.set("SEMI_MAJOR_AXIS", Value::Number(fast::cbrt(mu / (n * n))));
                self.parsed = mu;
            } else if !omm {
                if e.get("GM").is_none() { e.set("GM", Value::Number(self.mu()?)); } else { self.parsed = e.number("GM").unwrap_or(f64::NAN); }
            }
        } else if tle.is_some() { return Err(Error::unchecked("TLE parameters without elements")); }
        // from here on as in `validate` of Orekit
        if !omm {
            let s = state.as_ref().ok_or_else(|| Error::unchecked("no state"))?;
            s.require(&["EPOCH"])?;
            s.require_sum(["X", "Y", "Z"], "{X|Y|Z}")?;
            s.require_sum(["X_DOT", "Y_DOT", "Z_DOT"], "{X|Y|Z}_DOT")?;
        }
        if let Some(e) = &elements {
            e.require(&["EPOCH", "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE", "ARG_OF_PERICENTER"])?;
            if e.number("TRUE_ANOMALY").is_none() { e.require(&["MEAN_ANOMALY"])?; }
            if !omm { e.require(&["SEMI_MAJOR_AXIS"])?; }
        } else if omm { return Err(missing("EPOCH")); }
        if let Some(s) = &spacecraft { s.require(&["MASS"])?; }
        if omm && let Some(e) = &elements { e.require(&[if tle.is_some() { "MEAN_MOTION" } else { "SEMI_MAJOR_AXIS" }])?; }
        if let Some(t) = &tle { check_tle(t)?; }
        let epoch = if omm { &elements } else { &state }.as_ref().and_then(|b| b.date("EPOCH")).ok_or_else(|| missing("EPOCH"))?;
        if let Some(c) = &mut covariance {
            c.set("EPOCH", Value::Date(epoch));
            c.require_all(2..23)?;
        }
        let mass = spacecraft.as_ref().and_then(|s| s.number("MASS")).unwrap_or(self.defaults.mass);
        let user = self.user.take().filter(|u| !u.values.is_empty());
        Ok(Segment { metadata, state, elements, spacecraft, tle, covariance, maneuvers: std::mem::take(&mut self.maneuvers), user, mass })
    }
}

impl User {
    pub(super) fn take(&mut self, t: &Token) -> Outcome<bool> {
        if t.kind == Kind::Raw { return Err(Error::unchecked("a line without a key after all others")); }
        let Some(name) = t.name.strip_prefix("USER_DEFINED_") else { return Ok(false) };
        if t.kind == Kind::Entry {
            self.notes.closed = true;
            let value = normalized(t.content);
            match self.values.iter_mut().find(|v| v.0 == name) { Some(v) => v.1 = value, None => self.values.push((name.to_string(), value)) }
        }
        Ok(true)
    }

    pub fn comments(&self) -> &[String] { &self.notes.lines }
}

fn check_tle(t: &Block) -> Outcome {
    for name in ["NORAD_CAT_ID", "ELEMENT_SET_NO", "REV_AT_EPOCH"] {
        if t.integer(name).is_none_or(|v| v < 0) { return Err(missing(name)); }
    }
    match t.integer("EPHEMERIS_TYPE") {
        Some(0 | 3) => t.require(&["MEAN_MOTION_DOT", "MEAN_MOTION_DDOT"]),
        Some(2) => t.require(&["BSTAR"]),
        Some(4) => t.require(&["BTERM", "AGOM"]),
        _ => Ok(()),
    }
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn start_metadata(&mut self) -> Outcome {
        // a second block belongs nowhere
        if self.metadata.is_some() { return Err(elsewhere()); }
        self.metadata = Some(Block::new(if self.is_omm() { &OMM_METADATA } else { &OPM_METADATA }));
        self.core.next = State::Metadata;
        Ok(())
    }

    fn metadata(&mut self, t: &Token) -> Outcome<bool> {
        if self.metadata.is_none() { self.start_metadata()?; }
        self.core.next = if self.core.xml { State::Structure } else { State::Own(0) };
        let context = self.context();
        self.metadata.as_mut().ok_or_else(|| Error::unchecked("no segment is open"))?.take(t, &context)
    }

    fn end_metadata(&mut self) -> Outcome {
        let context = self.context();
        let m = self.metadata.as_mut().ok_or_else(|| Error::unchecked("data without metadata"))?;
        if let Some(Value::Text(text)) = m.get("REF_FRAME_EPOCH") {
            let date = context.late_date(text)?;
            m.set("REF_FRAME_EPOCH", Value::Date(date));
        }
        m.require(&["TIME_SYSTEM", "OBJECT_NAME", "OBJECT_ID", "CENTER_NAME", "REF_FRAME"])?;
        self.known |= m.center("CENTER_NAME").is_some_and(|c| c.known);
        Ok(())
    }

    fn start_data(&mut self) -> Outcome {
        self.core.next = State::Own(if self.core.xml { BLOCKS } else { 0 });
        if self.is_omm() { self.blocks[0] = Some(self.new_block(0)); }
        Ok(())
    }

    fn end_data(&mut self) -> Outcome {
        let Some(metadata) = self.metadata.take() else { return Ok(()) };
        let segment = self.check(metadata)?;
        self.segments.push(segment);
        Ok(())
    }

    fn own(&mut self, n: u8, t: &Token) -> Outcome<bool> {
        if n == BLOCKS {
            let Some(i) = self.parts.iter().position(|p| *p == t.name) else { return Ok(false) };
            self.core.next = if t.kind == Kind::Start { State::Own(i as u8) } else { State::Structure };
            return Ok(true);
        }
        let i = n as usize;
        let last = i + 1 == self.parts.len();
        if !last && self.blocks[i].is_none() {
            if i == 0 {
                self.end_metadata()?;
                self.start_data()?;
            }
            let mut block = self.new_block(i);
            block.notes = self.comments_before(i);
            self.blocks[i] = Some(block);
        }
        self.core.next = if self.core.xml { State::Own(BLOCKS) } else if last { State::Unexpected } else { State::Own(n + 1) };
        if last { return self.user(t); }
        let context = self.context();
        let block = self.blocks[i].as_mut().ok_or_else(|| Error::unchecked("no block is open"))?;
        if !block.take(t, &context)? { return Ok(false); }
        for (one, other) in [("TRUE_ANOMALY", "MEAN_ANOMALY"), ("MEAN_ANOMALY", "TRUE_ANOMALY")] {
            if t.name == one && t.kind == Kind::Entry { block.clear(other); }
        }
        if self.parts[i] == "maneuverParameters" && block.require(&["MAN_EPOCH_IGNITION", "MAN_REF_FRAME", "MAN_DV_1", "MAN_DV_2", "MAN_DV_3"]).is_ok() {
            if !self.segments.is_empty() { return Err(Error::unchecked("manoeuvres in a second segment")); }
            self.maneuvers.extend(self.blocks[i].take());
        }
        Ok(true)
    }
}
