//! Orbit comprehensive messages: trajectories, covariances and manoeuvres of one object as tables, and what is known about it.
use super::block::{check_all, choice, date, free, integer, no_start, number, text, upper, Block, Context, Key, Table, Type, Value};
use super::dump::{Columns, Dump, Message};
use super::names::FrameKind::{Celestial, Orbit, Spacecraft};
use super::frames::{invalid, no_center};
use super::names::{Center, FrameName};
use super::ocm_states::geodetic;
use super::odm::User;
use super::times::{Counter, Times};
use super::token::*;
use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;
use std::cell::Cell;
use crate::units::{incompatible, Unit};
use super::write::{push_value, Writer};
use crate::ellipsoid::Ellipsoid;
use crate::ephemeris::push_number;
use super::Header;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Equinoctial, Keplerian};
use crate::time::Epoch;

#[derive(Clone, Debug)]
pub struct Ocm {
    pub header: Header,
    pub metadata: Block,
    pub trajectories: Vec<History>,
    pub physical: Option<Block>,
    /// Lower halves of covariance matrices by rows; the number of rows is that of the elements of COV_TYPE.
    pub covariances: Vec<History>,
    /// One column for each field in MAN_COMPOSITION that is neither a date nor DEPLOY_ID; ON is 1 and OFF is 0.
    pub maneuvers: Vec<History>,
    pub perturbations: Option<Block>,
    pub determination: Option<Block>,
    pub user: Option<User>,
    /// Gravitational parameter (m³/s²) of the perturbations, or else the one given to the reader; NaN if not known.
    pub mu: f64,
    given_mu: f64,
}

/// A table with a line for each date, in SI units.
#[derive(Clone, Debug)]
pub struct History {
    pub metadata: Block,
    pub epochs: Vec<Epoch>,
    pub values: Vec<f64>,
    pub width: usize,
    /// DEPLOY_ID of each manoeuvre, if there is such a field.
    pub deployed: Vec<String>,
}

/// Kinds of elements and their units.
const TYPES: [(&str, &[&str]); 15] = [
    ("ADBARV", &["°", "°", "°", "°", "km", "km/s"]), ("CARTP", &["km", "km", "km"]), ("CARTPV", &["km", "km", "km", "km/s", "km/s", "km/s"]),
    ("CARTPVA", &["km", "km", "km", "km/s", "km/s", "km/s", "km/s²", "km/s²", "km/s²"]), ("DELAUNAY", &["km²/s", "km²/s", "km²/s", "°", "°", "°"]),
    ("DELAUNAYMOD", &["√km", "√km", "√km", "°", "°", "°"]), ("EIGVAL3EIGVEC3", &["km", "km", "km", "1", "1", "1", "1", "1", "1", "1", "1", "1"]),
    ("EQUINOCTIAL", &["km", "1", "1", "°", "1", "1", "1"]), ("EQUINOCTIALMOD", &["km", "1", "1", "°", "1", "1", "1"]),
    ("GEODETIC", &["°", "°", "°", "°", "km", "km/s"]), ("KEPLERIAN", &["km", "1", "°", "°", "°", "°"]), ("KEPLERIANMEAN", &["km", "1", "°", "°", "°", "°"]),
    ("LDBARV", &["°", "°", "°", "°", "km", "km/s"]), ("ONSTATION", &["km", "1", "1", "1", "1", "°"]),
    ("POINCARE", &["°", "km/√s", "km/√s", "km²/s", "km/√s", "km/√s"]),
];
const ELEMENTS: [&str; 15] = names(TYPES);

/// What Orekit calls a kind of elements in its errors.
fn description(kind: &str) -> &'static str {
    match kind {
        "ADBARV" => "Spherical 6-element set (α,δ,β,A,r,v)",
        "CARTP" => "Cartesian 3-element position (X, Y, Z)",
        "CARTPV" => "Cartesian 6-element position and velocity (X, Y, Z, XD, YD, ZD)",
        "CARTPVA" => "Cartesian 9-element position, velocity and acceleration (X, Y, Z, XD, YD, ZD, XDD, YDD, ZDD)",
        "DELAUNAY" => "Delaunay elements (L, G, H, l, g, h)",
        "DELAUNAYMOD" => "Delaunay elements (Lm, Gm, Hm, lm, gm, hm)",
        "EIGVAL3EIGVEC3" => "12 elements eigenvalue/eigenvectors (EigMaj, EigMed, EigMin, EigVecMaj, EigVecMed, EigVecMin)",
        "EQUINOCTIAL" => "Equinoctial elements (a, af, ag, L=M+ω+frΩ, χ, ψ, fr)",
        "EQUINOCTIALMOD" => "Modified equinoctial elements (p=a(1−e²), af, ag, L'=υ+ω+frΩ, χ, ψ, fr)",
        "GEODETIC" => "Geodetic elements (λ, ΦGD, β, A, h, vre)",
        "KEPLERIAN" => "Keplerian 6-elemnt classical set (a, e, i, Ω, ω, ν)",
        "KEPLERIANMEAN" => "Keplerian 6-elemnt classical set (a, e, i, Ω, ω, M)",
        "LDBARV" => "Modified spherical 6-element set (λ, δ, β, A, r, v)",
        "ONSTATION" => "Geosynchronous on-station tailored set (a, ex, ey, ix, iy, λ)",
        "POINCARE" => "Canonical counterpart of equinoctial 6-element set (λM=M+ω+Ω, gp, hp, Lp, Gp, Hp)",
        _ => "",
    }
}

/// For elements from which Orekit makes no position, or that it makes from none.
pub(super) fn no_elements(kind: &str) -> Error { Error::new(Orekit::CcsdsUnsupportedElementSetType, [kind.into(), description(kind).into()]) }
const ORDERINGS: &[&str] = &["LTM", "UTM", "FULL", "LTMWCC", "UTMWCC"];

/// Fields of a manoeuvre and their units.
const FIELD_UNITS: [(&str, &str); 32] = [
    ("TIME_ABSOLUTE", "n/a"), ("TIME_RELATIVE", "s"), ("MAN_DURA", "s"), ("DELTA_MASS", "kg"), ("ACC_X", "km/s²"), ("ACC_Y", "km/s²"), ("ACC_Z", "km/s²"),
    ("ACC_INTERP", "n/a"), ("ACC_MAG_SIGMA", "%"), ("ACC_DIR_SIGMA", "°"), ("DV_X", "km/s"), ("DV_Y", "km/s"), ("DV_Z", "km/s"), ("DV_MAG_SIGMA", "%"),
    ("DV_DIR_SIGMA", "°"), ("THR_X", "N"), ("THR_Y", "N"), ("THR_Z", "N"), ("THR_EFFIC", "n/a"), ("THR_INTERP", "n/a"), ("THR_ISP", "s"), ("THR_MAG_SIGMA", "%"),
    ("THR_DIR_SIGMA", "°"), ("DEPLOY_ID", "n/a"), ("DEPLOY_DV_X", "km/s"), ("DEPLOY_DV_Y", "km/s"), ("DEPLOY_DV_Z", "km/s"), ("DEPLOY_MASS", "kg"),
    ("DEPLOY_DV_SIGMA", "%"), ("DEPLOY_DIR_SIGMA", "°"), ("DEPLOY_DV_RATIO", "n/a"), ("DEPLOY_DV_CDA", "m²"),
];
const FIELDS: [&str; 32] = names(FIELD_UNITS);

pub(super) const fn names<T: Copy, const N: usize>(of: [(&'static str, T); N]) -> [&'static str; N] {
    let mut names = [""; N];
    let mut i = 0;
    while i < N {
        names[i] = of[i].0;
        i += 1;
    }
    names
}

static METADATA: Table = Table::new("metadata", &[
    Key::new("TIME_SYSTEM", Type::TimeSystem), upper("OBJECT_NAME"),
    text("INTERNATIONAL_DESIGNATOR"), text("CATALOG_NAME"), text("OBJECT_DESIGNATOR"), Key::new("ALTERNATE_NAMES", Type::TextList), free("ORIGINATOR_POC"),
    free("ORIGINATOR_POSITION"), free("ORIGINATOR_PHONE"), free("ORIGINATOR_EMAIL"), free("ORIGINATOR_ADDRESS"), free("TECH_ORG"), free("TECH_POC"),
    free("TECH_POSITION"), free("TECH_PHONE"), free("TECH_EMAIL"), free("TECH_ADDRESS"), free("PREVIOUS_MESSAGE_ID"), free("NEXT_MESSAGE_ID"),
    free("ADM_MSG_LINK"), free("CDM_MSG_LINK"), free("PRM_MSG_LINK"), free("RDM_MSG_LINK"), free("TDM_MSG_LINK"), free("OPERATOR"), free("OWNER"),
    free("COUNTRY"), free("CONSTELLATION"), choice("OBJECT_TYPE", &["PAYLOAD", "ROCKET_BODY", "DEBRIS", "UNKNOWN", "OTHER"]), date("EPOCH_TZERO"),
    choice("OPS_STATUS", &["OPERATIONAL_MANEUVERABLE", "OPERATIONAL_NONMANEUVERABLE", "NONOPERATIONAL", "DEGRADED_OPERATIONS", "BACKUP_STORAGE_STANDBY", "EXTENDED_MISSION", "REENTRY_MODE", "DECAYED", "UNKNOWN", "DEAD", "OPERATIONAL", "PARTIALLY_OPERATIONAL", "BACKUP", "STANBY"]),
    choice("ORBIT_CATEGORY", &["EGO", "ESO", "GHO", "GEO", "GSO", "GTO", "HAO", "HEO", "IGO", "LEO", "LMO", "MEO", "MGO", "NSO", "UFO"]),
    Key::new("OCM_DATA_ELEMENTS", Type::Choices(&["ORB", "PHYS", "COV", "MAN", "PERT", "OD", "USER"])), number("SCLK_OFFSET_AT_EPOCH", "s"),
    number("SCLK_SEC_PER_SI_SEC", "s"), date("PREVIOUS_MESSAGE_EPOCH"), date("NEXT_MESSAGE_EPOCH"), date("START_TIME"), date("STOP_TIME"),
    number("TIME_SPAN", "d"), number("TAIMUTC_AT_TZERO", "s"), date("NEXT_LEAP_EPOCH"), number("NEXT_LEAP_TAIMUTC", "s"), number("UT1MUTC_AT_TZERO", "s"),
    free("EOP_SOURCE"), text("INTERP_METHOD_EOP"), free("CELESTIAL_SOURCE"),
]);

static TRAJECTORY: Table = Table::new("trajectory", &[
    free("TRAJ_ID"), free("TRAJ_PREV_ID"), free("TRAJ_NEXT_ID"), free("TRAJ_BASIS"), free("TRAJ_BASIS_ID"),
    choice("INTERPOLATION", &["HERMITE", "LAGRANGE", "LINEAR", "PROPAGATE"]), integer("INTERPOLATION_DEGREE"), free("PROPAGATOR"),
    Key::new("CENTER_NAME", Type::Center), Key::new("TRAJ_REF_FRAME", Type::Frame(&[Celestial])), date("TRAJ_FRAME_EPOCH"), date("USEABLE_START_TIME"),
    date("USEABLE_STOP_TIME"), integer("ORB_REVNUM").open(), integer("ORB_REVNUM_BASIS").open(), free("ORB_AVERAGING"), choice("TRAJ_TYPE", &ELEMENTS),
    Key::new("TRAJ_UNITS", Type::Units),
]);

static PHYSICAL: Table = Table::new("physical properties", &[
    free("MANUFACTURER"), free("BUS_MODEL"), Key::new("DOCKED_WITH", Type::FreeList), number("DRAG_CONST_AREA", "m²"), number("DRAG_COEFF_NOM", "1"),
    number("DRAG_UNCERTAINTY", "%"), number("INITIAL_WET_MASS", "kg"), number("WET_MASS", "kg"), number("DRY_MASS", "kg"),
    Key::new("OEB_PARENT_FRAME", Type::Frame(&[Celestial, Orbit])), date("OEB_PARENT_FRAME_EPOCH"), number("OEB_Q1", "1"), number("OEB_Q2", "1"),
    number("OEB_Q3", "1"), number("OEB_QC", "1"), number("OEB_MAX", "m"), number("OEB_INT", "m"), number("OEB_MIN", "m"), number("AREA_ALONG_OEB_MAX", "m²"),
    number("AREA_ALONG_OEB_INT", "m²"), number("AREA_ALONG_OEB_MIN", "m²"), number("AREA_MIN_FOR_PC", "m²"), number("AREA_MAX_FOR_PC", "m²"),
    number("AREA_TYP_FOR_PC", "m²"), number("RCS", "m²"), number("RCS_MIN", "m²"), number("RCS_MAX", "m²"), number("SRP_CONST_AREA", "m²"),
    number("SOLAR_RAD_COEFF", "1"), number("SOLAR_RAD_UNCERTAINTY", "%"), number("VM_ABSOLUTE", "1"), number("VM_APPARENT_MIN", "1"),
    number("VM_APPARENT", "1"), number("VM_APPARENT_MAX", "1"), number("REFLECTANCE", "1"), free("ATT_CONTROL_MODE"), free("ATT_ACTUATOR_TYPE"),
    number("ATT_KNOWLEDGE", "°"), number("ATT_CONTROL", "°"), number("ATT_POINTING", "°"), number("AVG_MANEUVER_FREQ", "#/yr"), number("MAX_THRUST", "N"),
    number("DV_BOL", "km/s"), number("DV_REMAINING", "km/s"), number("IXX", "kg.m²"), number("IYY", "kg.m²"), number("IZZ", "kg.m²"), number("IXY", "kg.m²"),
    number("IXZ", "kg.m²"), number("IYZ", "kg.m²"),
]);

static COVARIANCE: Table = Table::new("covariances", &[
    free("COV_ID"), free("COV_PREV_ID"), free("COV_NEXT_ID"), free("COV_BASIS"), free("COV_BASIS_ID"),
    Key::new("COV_REF_FRAME", Type::Frame(&[Celestial, Orbit])), date("COV_FRAME_EPOCH"), number("COV_SCALE_MIN", "1").open(),
    number("COV_SCALE_MAX", "1").open(), number("COV_CONFIDENCE", "%").open(), choice("COV_TYPE", &ELEMENTS), choice("COV_ORDERING", ORDERINGS),
    Key::new("COV_UNITS", Type::Units),
]);

static MANEUVER: Table = Table::new("maneuvers", &[
    free("MAN_ID"), free("MAN_PREV_ID"), free("MAN_NEXT_ID"),
    choice("MAN_BASIS", &["CANDIDATE", "PLANNED", "ANTICIPATED", "DETERMINED_TLM", "DETERMINED_OD", "SIMULATED", "OTHER"]), free("MAN_BASIS_ID"),
    free("MAN_DEVICE_ID"), date("MAN_PREV_EPOCH"), date("MAN_NEXT_EPOCH"), Key::new("MAN_PURPOSE", Type::FreeList).open(), free("MAN_PRED_SOURCE"),
    Key::new("MAN_REF_FRAME", Type::Frame(&[Celestial, Orbit])), date("MAN_FRAME_EPOCH"), Key::new("GRAV_ASSIST_NAME", Type::Center),
    choice("DC_TYPE", &["CONTINUOUS", "TIME", "TIME_AND_ANGLE"]).open(), date("DC_WIN_OPEN").open(), date("DC_WIN_CLOSE").open(),
    integer("DC_MIN_CYCLES").open(), integer("DC_MAX_CYCLES").open(), date("DC_EXEC_START").open(), date("DC_EXEC_STOP").open(), date("DC_REF_TIME").open(),
    number("DC_TIME_PULSE_DURATION", "s").open(), number("DC_TIME_PULSE_PERIOD", "s").open(), Key::new("DC_REF_DIR", Type::Vector("1")).open(),
    Key::new("DC_BODY_FRAME", Type::Frame(&[Spacecraft])).open(), Key::new("DC_BODY_TRIGGER", Type::Vector("1")).open(), number("DC_PA_START_ANGLE", "°").open(),
    number("DC_PA_STOP_ANGLE", "°").open(), Key::new("MAN_COMPOSITION", Type::Choices(&FIELDS)), Key::new("MAN_UNITS", Type::Units),
]);

static PERTURBATIONS: Table = Table::open("perturbations", &[
    free("ATMOSPHERIC_MODEL"), Key::new("GRAVITY_MODEL", Type::Gravity { raw: true }), number("EQUATORIAL_RADIUS", "km"), number("GM", "km³/s²"),
    Key::new("N_BODY_PERTURBATIONS", Type::Centers), number("CENTRAL_BODY_ROTATION", "°/s"), number("OBLATE_FLATTENING", "1"), free("OCEAN_TIDES_MODEL"),
    free("SOLID_TIDES_MODEL"), free("REDUCTION_THEORY"), free("ALBEDO_MODEL"), integer("ALBEDO_GRID_SIZE"),
    choice("SHADOW_MODEL", &["NONE", "CYLINDRICAL", "CONE", "DUAL_CONE"]), Key::new("SHADOW_BODIES", Type::Centers), free("SRP_MODEL"), free("SW_DATA_SOURCE"),
    date("SW_DATA_EPOCH"), free("SW_INTERP_METHOD").closing(), number("FIXED_GEOMAG_KP", "nT"), number("FIXED_GEOMAG_AP", "nT"),
    number("FIXED_GEOMAG_DST", "nT"), number("FIXED_F10P7", "SFU"), number("FIXED_F10P7_MEAN", "SFU"), number("FIXED_M10P7", "SFU"),
    number("FIXED_M10P7_MEAN", "SFU"), number("FIXED_S10P7", "SFU"), number("FIXED_S10P7_MEAN", "SFU"), number("FIXED_Y10P7", "SFU"),
    number("FIXED_Y10P7_MEAN", "SFU"),
]);

static DETERMINATION: Table = Table::open("orbit determination", &[
    free("OD_ID"), free("OD_PREV_ID"), Key::new("OD_METHOD", Type::OrbitMethod), date("OD_EPOCH"), number("DAYS_SINCE_FIRST_OBS", "d"),
    number("DAYS_SINCE_LAST_OBS", "d"), number("RECOMMENDED_OD_SPAN", "d"), number("ACTUAL_OD_SPAN", "d"), integer("OBS_AVAILABLE"), integer("OBS_USED"),
    integer("TRACKS_AVAILABLE"), integer("TRACKS_USED"), number("MAXIMUM_OBS_GAP", "d"), number("OD_EPOCH_EIGMAJ", "m"), number("OD_EPOCH_EIGINT", "m"),
    number("OD_EPOCH_EIGMIN", "m"), number("OD_MAX_PRED_EIGMAJ", "m"), number("OD_MIN_PRED_EIGMIN", "m"), number("OD_CONFIDENCE", "%"), number("GDOP", "1"),
    integer("SOLVE_N"), Key::new("SOLVE_STATES", Type::FreeList), integer("CONSIDER_N"), Key::new("CONSIDER_PARAMS", Type::FreeList), number("SEDR", "W/kg"),
    integer("SENSORS_N"), Key::new("SENSORS", Type::FreeList), number("WEIGHTED_RMS", "1"), Key::new("DATA_TYPES", Type::FreeList),
]);
pub(super) static FORMAT: Format = Format { root: "ocm", version: "CCSDS_OCM_VERS", what: "an orbit comprehensive message", since: [3.0, 3.0], then: State::Structure };

/// Names of the parts of a message in the text format, in small letters in XML; they are states of the reader by their places.
const PARTS: [&str; 7] = ["TRAJ", "COV", "MAN", "PHYS", "PERT", "OD", "USER"];
const TRAJECTORIES: usize = 0;
const COVARIANCES: usize = 1;
const MANEUVERS: usize = 2;
/// Keys are padded to this width.
pub(super) const WIDTH: usize = 24;
/// The first parts are tables, the next ones groups of keys.
const TABLES: usize = 3;
const USER: usize = 6;
/// State between the parts.
const BETWEEN: u8 = 10;

struct Reader<'u> {
    core: Core<'u>,
    metadata: Option<Block>,
    /// Trajectories, covariances and manoeuvres.
    histories: [Vec<History>; TABLES],
    /// Those that are being read, with what is in their lines, once that is known.
    open: [Option<(History, Vec<Field>)>; TABLES],
    /// How many covariances or manoeuvres were there before one that ends without a start.
    lost: [Option<usize>; TABLES],
    blocks: [Option<Block>; 3],
    user: Option<User>,
}

/// What a column of a line is.
#[derive(Clone, Copy)]
pub(super) enum Field {
    Date,
    /// Seconds from EPOCH_TZERO.
    Offset,
    /// A number to be multiplied by one factor after the other.
    Number { at: usize, factors: [f64; 2] },
    Switch { at: usize },
    Deployed,
    Unused,
}

impl Ocm {
    /// `mu` is a gravitational parameter for trajectories, NaN if not known. As in Orekit, a part without end is left out, and a
    /// trajectory with two ends is there twice. Keys after the first line of a table that change its columns are an error.
    pub fn parse<'u>(bytes: &[u8], times: impl Into<Times<'u>>, mu: f64) -> Outcome<Self> { Self::read(bytes, times, mu, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read<'u>(bytes: &[u8], times: impl Into<Times<'u>>, mu: f64, how: &mut Reading) -> Outcome<Self> {
        let noted = Cell::default();
        let mut r = Reader {
            core: Core::new(bytes, &FORMAT, times.into(), how, &noted), metadata: None, histories: Default::default(), open: Default::default(), lost: [None; TABLES], blocks: Default::default(), user: None,
        };
        r.read(bytes)?;
        let metadata = r.metadata.take().ok_or_else(|| Error::refused("message without data"))?;
        // one without end counts too
        let open = r.open[TRAJECTORIES].as_ref();
        open.map_or(Ok(()), |(h, _)| check_body(&h.metadata))?;
        let any_trajectory = open.is_some() || !r.histories[TRAJECTORIES].is_empty();
        let [trajectories, covariances, maneuvers] = r.histories;
        // Orekit would take it from a centre that it knows, and looks for it before it looks into the message, except for a trajectory without end
        let centers = || trajectories.iter().any(|t| t.metadata.center("CENTER_NAME").is_some_and(|c| c.body().is_some()));
        let given = if trajectories.is_empty() { r.blocks[1].as_ref().and_then(|p| p.number("GM")) } else { None };
        if any_trajectory && mu.is_nan() && given.is_none_or(f64::is_nan) && !centers() { return Err(Orekit::CcsdsUnknownGm.into()); }
        for (part, all) in [&trajectories, &covariances, &maneuvers].into_iter().enumerate() { check_all(all, r.lost[part], |h| plan(part, &h.metadata).map(|_| ()))?; }
        let [physical, perturbations, determination] = r.blocks;
        if let Some(d) = &determination { d.require(&["OD_ID", "OD_METHOD", "OD_EPOCH"])?; }
        let parsed = perturbations.as_ref().and_then(|p| p.number("GM")).filter(|_| any_trajectory);
        Ok(Self {
            header: r.core.finish_header(), metadata, physical, covariances, maneuvers, perturbations, determination, user: r.user.filter(|u| !u.values.is_empty()),
            mu: parsed.unwrap_or(if any_trajectory { mu } else { f64::NAN }), given_mu: mu, trajectories,
        })
    }

    /// Position (m), velocity and acceleration of a line of a trajectory, along the axes of TRAJ_REF_FRAME. As Orekit does,
    /// this takes the gravitational parameter that was given to the reader, not the one in the message, and sets what the
    /// message does not say to zero. Only for Cartesian, Keplerian, equinoctial and geodetic elements, the last ones on the ellipsoid given.
    pub fn state(&self, trajectory: &History, line: usize, body: Option<Ellipsoid>) -> Outcome<[f64; 9]> {
        let e = trajectory.row(line).ok_or_else(|| Error::unchecked("no such line"))?;
        let kind = trajectory.metadata.text("TRAJ_TYPE").unwrap_or_default();
        match (kind, e) {
            ("CARTP" | "CARTPV" | "CARTPVA", _) => Ok(std::array::from_fn(|i| e.get(i).copied().unwrap_or(0.0))),
            ("KEPLERIAN" | "KEPLERIANMEAN", &[a, ecc, i, node, perigee, anomaly]) => {
                let sort = if kind == "KEPLERIAN" { Anomaly::True } else { Anomaly::Mean };
                self.orbit(Keplerian::new([a, ecc, i, perigee, node, anomaly], sort))
            }
            ("EQUINOCTIAL" | "EQUINOCTIALMOD", &[size, ex, ey, longitude, hy, hx, sense]) => {
                if sense < 0.0 { return Err(Error::new(Orekit::CcsdsUnsupportedRetrogradeEquinoctial, [kind.into()])); }
                let (a, sort) = if kind == "EQUINOCTIAL" { (size, Anomaly::Mean) } else { (size / (1.0 - (ex * ex + ey * ey)), Anomaly::True) };
                self.orbit(Equinoctial::new([a, ex, ey, hx, hy, longitude], sort))
            }
            ("GEODETIC", &[a, b, c, d, e, f]) => Ok(geodetic([a, b, c, d, e, f], body.ok_or_else(|| Error::refused("geodetic coordinates need the size of the body"))?)),
            _ => Err(no_elements(kind)),
        }
    }

    fn orbit(&self, orbit: impl Elements) -> Outcome<[f64; 9]> {
        let mu = self.given_mu;
        if mu.is_nan() { return Err(Error::refused("the gravitational parameter is not known")); }
        orbit.check()?;
        let (p, v) = orbit.position_velocity(mu);
        let r2 = p.norm_sq();
        let a = p.scale(-mu / (r2 * r2.sqrt()));
        let [p, v, a] = [p, v, a].map(|v: Vector3| [v.x, v.y, v.z]);
        Ok(std::array::from_fn(|i| [p, v, a][i / 3][i % 3]))
    }

    /// All tables in the order trajectories, covariances, manoeuvres.
    pub fn histories(&self) -> impl Iterator<Item = &History> { self.trajectories.iter().chain(&self.covariances).chain(&self.maneuvers) }
}

impl History {
    pub fn row(&self, i: usize) -> Option<&[f64]> { self.values.get(i * self.width..(i + 1) * self.width) }

    pub(super) fn columns(&self) -> Columns<'_> { Columns { epochs: &self.epochs, kinds: &[], values: &self.values, width: self.width } }

    /// The column of a field of manoeuvres.
    pub fn column(&self, field: &str) -> Option<usize> { columns(self.metadata.get("MAN_COMPOSITION")).iter().position(|f| *f == field) }
}

/// Fields of manoeuvres that are numbers, each one once.
fn columns(composition: Option<&Value>) -> Vec<&'static str> {
    let Some(Value::Choices(names)) = composition else { return Vec::new() };
    let mut columns = Vec::new();
    for name in names.iter().filter(|n| !matches!(**n, "TIME_ABSOLUTE" | "TIME_RELATIVE" | "DEPLOY_ID")) { if !columns.contains(name) { columns.push(*name); } }
    columns
}

impl Message for Ocm {
    fn dump(&self, out: &mut Dump) {
        out.header(&self.header);
        out.block(&self.metadata);
        for h in self.histories() {
            out.block(&h.metadata);
            if !h.deployed.is_empty() { out.value("DEPLOY_ID", &Value::Texts(h.deployed.clone())); }
        }
        [&self.physical, &self.perturbations, &self.determination].into_iter().flatten().for_each(|b| out.block(b));
        if let Some(user) = &self.user { out.user(user); }
        out.section("body");
        out.number("mu", self.mu);
    }

    fn put(&self, out: &mut Writer) -> Outcome {
        let m = &self.metadata;
        let rows: usize = self.histories().map(|h| h.epochs.len()).sum();
        out.start(&FORMAT, WIDTH, 8000 + 150 * rows, &self.header)?;
        check_metadata(m)?;
        let zero = m.date("EPOCH_TZERO").ok_or_else(|| Error::unchecked("metadata without EPOCH_TZERO"))?;
        out.time_system(m.text("TIME_SYSTEM").unwrap_or("UTC"), Some(zero), counter(m))?;
        out.enter("segment", "");
        out.enter("metadata", "META");
        write_metadata(out, m)?;
        out.exit();
        out.enter("data", "");
        for t in &self.trajectories { write_trajectory(out, t, zero)?; }
        // the frame of the axes, or whatever it is, counts from a date only if it does not turn with the orbit
        // there is no frame if it was given without a name
        let with_epoch = |b: &Block, frame, epoch: &str| b.date(epoch).is_some_and(|e| e != zero) && b.frame(frame).is_none_or(|f| !matches!(f.kind, Orbit | Spacecraft));
        if let Some(p) = &self.physical {
            out.enter("phys", "PHYS");
            out.block(p, |name| name != "OEB_PARENT_FRAME_EPOCH" || with_epoch(p, "OEB_PARENT_FRAME", name));
            out.exit();
        }
        for c in &self.covariances { write_covariances(out, c, with_epoch(&c.metadata, "COV_REF_FRAME", "COV_FRAME_EPOCH"))?; }
        for m in &self.maneuvers { write_maneuvers(out, m, with_epoch(&m.metadata, "MAN_REF_FRAME", "MAN_FRAME_EPOCH"))?; }
        for (b, xml, text) in [(&self.perturbations, "pert", "PERT"), (&self.determination, "od", "OD")] {
            let Some(b) = b else { continue };
            out.enter(xml, text);
            out.block(b, |_| true);
            out.exit();
        }
        out.user(self.user.as_ref(), "user", "USER");
        out.exit();
        out.exit();
        out.end();
        Ok(())
    }

    fn columns(&self, i: usize) -> Option<Columns<'_>> {
        self.histories().nth(i).map(History::columns)
    }
}

/// What the clock of the satellite shows at EPOCH_TZERO, and how fast it runs.
fn counter(metadata: &Block) -> Counter {
    // not needed for the other time systems; looking for it for every line would take a while
    if metadata.time_system() != Some("SCLK") { return Counter::PLAIN; }
    Counter { start: metadata.number("SCLK_OFFSET_AT_EPOCH").unwrap_or(f64::NAN), drift: metadata.number("SCLK_SEC_PER_SI_SEC").unwrap_or(f64::NAN) - 1.0 }
}

pub(super) fn write_metadata(out: &mut Writer, m: &Block) -> Outcome {
    let near = |name, usual: f64| m.number(name).is_none_or(|v| v == usual || v.to_bits().abs_diff(usual.to_bits()) <= 1);
    let clock = !(near("SCLK_OFFSET_AT_EPOCH", 0.0) && near("SCLK_SEC_PER_SI_SEC", 1.0));
    out.comments(m.comments());
    for k in &METADATA.keys[1..] {
        match k.name {
            "EPOCH_TZERO" => { out.others(m, &["TIME_SYSTEM", k.name]); }
            "SCLK_OFFSET_AT_EPOCH" | "SCLK_SEC_PER_SI_SEC" if !clock => {}
            "SCLK_OFFSET_AT_EPOCH" if m.get(k.name).is_none() => out.number(k.name, 0.0, "s"),
            "SCLK_SEC_PER_SI_SEC" if m.get(k.name).is_none() => out.number(k.name, 1.0, "s"),
            "NEXT_LEAP_TAIMUTC" if m.get("NEXT_LEAP_EPOCH").is_none() => {}
            "NEXT_LEAP_TAIMUTC" => out.required(m, &[k.name])?,
            name => out.others(m, &[name]),
        }
    }
    Ok(())
}

/// `zero` is the date for which TRAJ_FRAME_EPOCH is not written.
pub(super) fn write_trajectory_metadata(out: &mut Writer, m: &Block, zero: Option<Epoch>) {
    let usual = m.text("INTERPOLATION") == Some("HERMITE") && m.integer("INTERPOLATION_DEGREE") == Some(3);
    let kind = m.text("TRAJ_TYPE").unwrap_or_default();
    out.comments(m.comments());
    for k in TRAJECTORY.keys {
        match k.name {
            "INTERPOLATION" | "INTERPOLATION_DEGREE" if usual => {}
            "TRAJ_FRAME_EPOCH" if m.date(k.name) == zero => {}
            "ORB_REVNUM_BASIS" if m.get("ORB_REVNUM").is_none() => {}
            "ORB_AVERAGING" => {}
            "TRAJ_TYPE" => {
                out.others(m, &[k.name]);
                if !matches!(kind, "CARTP" | "CARTPV" | "CARTPVA") { out.others(m, &["ORB_AVERAGING"]); }
            }
            name => out.others(m, &[name]),
        }
    }
}

/// A date and values in SI units.
pub(super) fn write_line(out: &mut Writer, epoch: Epoch, row: &[f64], units: &[Unit]) {
    out.row("trajLine", |out| {
        out.push_date(epoch);
        for (v, u) in row.iter().zip(units) {
            out.text.push(' ');
            push_value(&mut out.text, v / u.scale);
        }
    });
}

fn write_trajectory(out: &mut Writer, t: &History, zero: Epoch) -> Outcome {
    out.enter("traj", "TRAJ");
    write_trajectory_metadata(out, &t.metadata, Some(zero));
    let units = units(t.metadata.text("TRAJ_TYPE"))?;
    for (&epoch, row) in t.epochs.iter().zip(t.values.chunks_exact(t.width.max(1))) { write_line(out, epoch, row, &units); }
    out.exit();
    Ok(())
}

fn write_covariances(out: &mut Writer, c: &History, with_epoch: bool) -> Outcome {
    let m = &c.metadata;
    out.enter("cov", "COV");
    out.block(m, |name| name != "COV_FRAME_EPOCH" || with_epoch);
    let (units, ordering) = (units(m.text("COV_TYPE"))?, m.text("COV_ORDERING").unwrap_or_default());
    let n = units.len();
    let at = |i: usize, j: usize| i.max(j) * (i.max(j) + 1) / 2 + i.min(j);
    for (&epoch, row) in c.epochs.iter().zip(c.values.chunks_exact(c.width.max(1))) {
        out.row("covLine", |out| {
            out.push_date(epoch);
            for (i, j) in (0..n * n).map(|k| (k / n, k % n)) {
                let value = match ordering {
                    "LTM" if j > i => continue,
                    "UTM" if j < i => continue,
                    "LTMWCC" if j > i => row[at(i, j)] / (row[at(i, i)] * row[at(j, j)]).sqrt(),
                    "UTMWCC" if j < i => row[at(i, j)] / (row[at(i, i)] * row[at(j, j)]).sqrt(),
                    _ => row[at(i, j)] / units[j].scale / units[i].scale,
                };
                out.text.push(' ');
                push_value(&mut out.text, value);
            }
        });
    }
    out.exit();
    Ok(())
}

fn write_maneuvers(out: &mut Writer, h: &History, with_epoch: bool) -> Outcome {
    let m = &h.metadata;
    let turning = m.text("DC_TYPE") == Some("TIME_AND_ANGLE");
    out.enter("man", "MAN");
    out.block(m, |name| match name {
        "MAN_FRAME_EPOCH" => with_epoch,
        "DC_REF_DIR" | "DC_BODY_FRAME" | "DC_BODY_TRIGGER" | "DC_PA_START_ANGLE" | "DC_PA_STOP_ANGLE" => turning,
        _ => true,
    });
    let (fields, width) = plan(MANEUVERS, m)?;
    for (i, &epoch) in h.epochs.iter().enumerate() {
        let row = &h.values[i * width..(i + 1) * width];
        out.row("manLine", |out| for (k, field) in fields.iter().enumerate() {
            if k > 0 { out.text.push(' '); }
            match *field {
                Field::Date => out.push_rounded(epoch),
                // the clock of a satellite is read as if it showed seconds from EPOCH_TZERO, but not written so
                Field::Offset => out.push_shown(epoch),
                Field::Number { at, factors } => push_number(&mut out.text, row[at] / factors[0]),
                Field::Switch { at } => out.text.push_str(if row[at] == 1.0 { "ON" } else { "OFF" }),
                Field::Deployed => out.push_text(h.deployed.get(i).map_or("", |d| d)),
                Field::Unused => {}
            }
        });
    }
    out.exit();
    Ok(())
}

/// What holds for a trajectory if the message says nothing else.
fn usual_values(start: Value) -> Vec<(&'static str, Value)> {
    vec![
        ("INTERPOLATION", Value::Choice("HERMITE")), ("INTERPOLATION_DEGREE", Value::Integer(3)), ("ORB_AVERAGING", Value::Text("OSCULATING".into())),
        ("CENTER_NAME", Value::Center(Center::new("EARTH"))), ("TRAJ_REF_FRAME", Value::Frame(FrameName { name: "ICRF".into(), kind: Celestial })),
        ("TRAJ_FRAME_EPOCH", start), ("TRAJ_TYPE", Value::Choice("CARTPV")),
    ]
}

/// Metadata of a trajectory of which nothing is known.
pub(super) fn usual_trajectory(zero: Epoch) -> Block {
    let mut block = Block::new(&TRAJECTORY);
    for (name, value) in usual_values(Value::Date(zero)) { block.set(name, value); }
    block
}

/// Units of a kind of elements.
pub(super) fn units(kind: Option<&str>) -> Outcome<Vec<Unit>> {
    TYPES.iter().find(|t| Some(t.0) == kind).ok_or_else(|| Error::unchecked("no type of elements"))?.1.iter().map(|u| Unit::parse(u)).collect()
}

/// Checks that units are the usual ones of a kind of elements, which only may be written in another way.
fn check_units(given: Option<&Value>, kind: Option<&str>, usual: &[Unit]) -> Outcome {
    let (Some(Value::Texts(given)), Some(kind)) = (given, kind) else { return Ok(()) };
    if given.len() != usual.len() { return Err(Error::new(Orekit::WrongNbComponents, [description(kind).into(), usual.len().into(), given.len().into()])); }
    for (i, (name, usual)) in given.iter().zip(usual).enumerate() {
        if !same_unit(noted_unit(name)?.unwrap_or(Unit::ONE), *usual) {
            let usual = TYPES.iter().find(|t| t.0 == kind).map_or("", |t| t.1[i]);
            return Err(incompatible(if usual == "1" { "n/a" } else { usual }, name));
        }
    }
    Ok(())
}

/// A unit of a list that was read before, which is when it was refused, or noted, if a number in it is too large.
fn noted_unit(name: &str) -> Outcome<Option<Unit>> { read_unit(name, Some(&Cell::default())) }

fn same_unit(a: Unit, b: Unit) -> bool { a.same_dimension(&b) && a.same_scale(&b) }

/// What is in the lines of a table, and how many numbers each of them gives.
fn plan(part: usize, metadata: &Block) -> Outcome<(Vec<Field>, usize)> {
    let mut fields = vec![Field::Date];
    match part {
        TRAJECTORIES => {
            let kind = metadata.text("TRAJ_TYPE");
            let units = units(kind)?;
            check_units(metadata.get("TRAJ_UNITS"), kind, &units)?;
            if metadata.integer("ORB_REVNUM").is_some() { metadata.require(&["ORB_REVNUM_BASIS"])?; }
            fields.extend(units.iter().enumerate().map(|(at, u)| Field::Number { at, factors: [u.scale, 1.0] }));
            Ok((fields, units.len()))
        }
        COVARIANCES => {
            let kind = metadata.text("COV_TYPE");
            let units = units(kind)?;
            check_units(metadata.get("COV_UNITS"), kind, &units)?;
            let ordering = metadata.text("COV_ORDERING").unwrap_or_default();
            let n = units.len();
            for (row, column) in (0..n * n).map(|k| (k / n, k % n)) {
                let field = Field::Number { at: row.max(column) * (row.max(column) + 1) / 2 + row.min(column), factors: [units[column].scale, units[row].scale] };
                match ordering {
                    "LTM" if column > row => {}
                    "UTM" if column < row => {}
                    // correlations take the other half
                    "LTMWCC" if column > row => fields.push(Field::Unused),
                    "UTMWCC" if column < row => fields.push(Field::Unused),
                    _ => fields.push(field),
                }
            }
            Ok((fields, n * (n + 1) / 2))
        }
        _ => {
            check_maneuver(metadata)?;
            let Some(Value::Choices(names)) = metadata.get("MAN_COMPOSITION") else { return Err(missing("MAN_COMPOSITION")) };
            let columns = columns(metadata.get("MAN_COMPOSITION"));
            fields.clear();
            for name in names {
                let at = columns.iter().position(|c| c == name).unwrap_or(0);
                fields.push(match *name {
                    "TIME_ABSOLUTE" => Field::Date,
                    "TIME_RELATIVE" => Field::Offset,
                    "DEPLOY_ID" => Field::Deployed,
                    "ACC_INTERP" | "THR_INTERP" => Field::Switch { at },
                    name => Field::Number { at, factors: [field_unit(name)?.unwrap_or(Unit::ONE).scale, 1.0] },
                });
            }
            Ok((fields, columns.len()))
        }
    }
}

fn field_unit(name: &str) -> Outcome<Option<Unit>> { read_unit(FIELD_UNITS.iter().find(|f| f.0 == name).map_or("n/a", |f| f.1), None) }

fn check_metadata(m: &Block) -> Outcome {
    m.require(&["EPOCH_TZERO"])?;
    if m.date("NEXT_LEAP_EPOCH").is_some() { m.require(&["NEXT_LEAP_TAIMUTC"]) } else { Ok(()) }
}

/// Orekit makes an ellipsoid for geodetic coordinates as soon as a trajectory ends.
fn check_body(m: &Block) -> Outcome {
    if m.text("TRAJ_TYPE") != Some("GEODETIC") { return Ok(()); }
    match m.center("CENTER_NAME") { Some(c) if !c.known => return Err(no_center(&c.name)), None => return Err(no_center("No Orbit center name")), _ => {} }
    match m.frame("TRAJ_REF_FRAME") { Some(f) if f.kind != Celestial => Err(invalid(&f.name)), None => Err(invalid("No reference frame")), _ => Ok(()) }
}

fn check_maneuver(m: &Block) -> Outcome {
    m.require(&["MAN_ID", "MAN_DEVICE_ID"])?;
    let cycle = m.text("DC_TYPE");
    if cycle != Some("CONTINUOUS") {
        m.require(&["DC_WIN_OPEN", "DC_WIN_CLOSE", "DC_EXEC_START", "DC_EXEC_STOP", "DC_REF_TIME", "DC_TIME_PULSE_DURATION", "DC_TIME_PULSE_PERIOD"])?;
    }
    if cycle == Some("TIME_AND_ANGLE") { m.require(&["DC_REF_DIR", "DC_BODY_FRAME", "DC_BODY_TRIGGER", "DC_PA_START_ANGLE", "DC_PA_STOP_ANGLE"])?; }
    let Some(Value::Choices(names)) = m.get("MAN_COMPOSITION") else { return Err(missing("MAN_COMPOSITION")) };
    let is_time = |i: usize| matches!(names.get(i), Some(&("TIME_ABSOLUTE" | "TIME_RELATIVE")));
    let id = || m.text("MAN_ID").unwrap_or_default().into();
    if !is_time(0) { return Err(Error::new(Orekit::CcsdsManeuverMissingTime, [id()])); }
    if let Some(Value::Texts(units)) = m.get("MAN_UNITS") {
        let names = &names[if is_time(1) { 2 } else { 1 }..];
        if units.len() != names.len() { return Err(Error::new(Orekit::CcsdsManeuverUnitsWrongNbComponents, [id()])); }
        for (name, given) in names.iter().zip(units) {
            let fits = match (field_unit(name)?, noted_unit(given)?) { (None, None) => true, (Some(a), Some(b)) => same_unit(a, b), _ => false };
            if !fits { return Err(incompatible(FIELD_UNITS.iter().find(|f| f.0 == *name).map_or("n/a", |f| f.1), given)); }
        }
    }
    Ok(())
}

impl<'u> Reader<'u> {
    fn context(&self) -> Context<'u> {
        let m = self.metadata.as_ref();
        Context { reads: self.core.reads, system: m.and_then(Block::time_system), origin: m.and_then(|m| m.date("EPOCH_TZERO")), counter: m.map_or(Counter::PLAIN, counter), known: true }
    }

    /// Metadata of a table with the values that hold if the message says nothing else.
    fn new_history(&self, part: usize) -> Outcome<History> {
        let start = Value::Date(self.metadata.as_ref().and_then(|m| m.date("EPOCH_TZERO")).ok_or_else(|| Error::unchecked("data without metadata"))?);
        let orbital = || Value::Frame(FrameName { name: "TNW_INERTIAL".into(), kind: Orbit });
        let mut metadata = Block::new([&TRAJECTORY, &COVARIANCE, &MANEUVER][part]);
        let defaults = match part {
            TRAJECTORIES => usual_values(start),
            COVARIANCES => vec![("COV_REF_FRAME", orbital()), ("COV_FRAME_EPOCH", start), ("COV_TYPE", Value::Choice("CARTPV")), ("COV_ORDERING", Value::Choice("LTM"))],
            _ => vec![("MAN_REF_FRAME", orbital()), ("MAN_FRAME_EPOCH", start), ("DC_TYPE", Value::Choice("CONTINUOUS"))],
        };
        for (name, value) in defaults { metadata.set(name, value); }
        Ok(History::new(metadata))
    }

    fn between(&mut self, t: &Token) -> Outcome<bool> {
        let Some(part) = PARTS.iter().position(|p| *p == t.name || p.to_lowercase() == t.name) else { return Ok(false) };
        if t.kind == Kind::Start {
            if part < TABLES { self.open[part] = Some((self.new_history(part)?, Vec::new())); } else { self.prepare(part)?; }
            self.core.next = State::Own(part as u8);
        } else {
            if part < TABLES {
                let again = || self.histories[part].last().filter(|_| part == TRAJECTORIES).cloned();
                match self.open[part].take().map(|o| o.0).or_else(again) {
                    Some(history) => { check_body(&history.metadata)?; self.histories[part].push(history); }
                    None => no_start(self.histories[part].len(), &mut self.lost[part])?,
                }
            }
            self.core.next = State::Structure;
        }
        Ok(true)
    }

    /// Makes one of the groups of keys, if it is not there yet.
    fn prepare(&mut self, part: usize) -> Outcome {
        if part == USER {
            self.user.get_or_insert_default();
            return Ok(());
        }
        let block = &mut self.blocks[part - TABLES];
        if block.is_none() {
            let mut new = Block::new([&PHYSICAL, &PERTURBATIONS, &DETERMINATION][part - TABLES]);
            if let Some(epoch) = self.metadata.as_ref().and_then(|m| m.date("EPOCH_TZERO")) { new.set("OEB_PARENT_FRAME_EPOCH", Value::Date(epoch)); }
            *block = Some(new);
        }
        Ok(())
    }

    fn history(&mut self, part: usize, t: &Token) -> Outcome<bool> {
        let context = self.context();
        let (history, fields) = self.open[part].as_mut().ok_or_else(|| Error::unchecked("no table is open"))?;
        if !matches!(t.name, "" | "trajLine" | "covLine" | "manLine") || t.kind == Kind::Raw && self.core.xml {
            if history.metadata.table.position(t.name).is_none() && t.name != "COMMENT" { return Ok(false); }
            let taken = history.take(t, &context, &["TRAJ_TYPE", "COV_TYPE", "COV_ORDERING", "MAN_COMPOSITION"])?;
            // Orekit does not keep a frame that is not that of a spacecraft
            if history.metadata.frame("DC_BODY_FRAME").is_some_and(|f| f.kind != Spacecraft) { history.metadata.clear("DC_BODY_FRAME"); }
            return Ok(taken);
        }
        if !t.name.is_empty() && t.name != ["trajLine", "covLine", "manLine"][part] { return Ok(false); }
        if history.epochs.is_empty() {
            (*fields, history.width) = plan(part, &history.metadata)?;
            self.core.next = State::Own(BETWEEN);
        }
        if matches!(t.kind, Kind::Start | Kind::Stop) { return Ok(true); }
        history.push(t, t.content, fields, &context).map_err(|e| wrong_line(e, t, part, fields.len()))?;
        Ok(true)
    }
}

/// The error of a line of a table with `n` columns, whose number Orekit looks at first. It takes all dates that cannot be read for an error of the line only in a trajectory.
#[cold]
fn wrong_line(e: Error, t: &Token, part: usize, n: usize) -> Error {
    let text = normalized(t.content);
    if words(t.content).count() != n || part == TRAJECTORIES && is_elsewhere(&e) { t.wrong_line(&text) } else { in_line(e, t, &text) }
}

impl History {
    pub(super) fn new(metadata: Block) -> Self { Self { metadata, epochs: Vec::new(), values: Vec::new(), width: 0, deployed: Vec::new() } }

    /// Takes a key of the metadata; after the first line, it must not change those that say what is in the lines.
    pub(super) fn take(&mut self, t: &Token, context: &Context, shape: &[&str]) -> Outcome<bool> {
        let found = |b: &Block| -> Vec<Option<Value>> { shape.iter().map(|k| b.get(k).cloned()).collect() };
        let before = (!self.epochs.is_empty()).then(|| found(&self.metadata));
        let taken = self.metadata.take(t, context)?;
        if before.is_some_and(|b| b != found(&self.metadata)) { return Err(Error::refused(format!("{} after the first line of data is not supported", t.name))); }
        Ok(taken)
    }

    /// Takes the numbers of a line; the errors are those of what is in the fields, without the line.
    pub(super) fn push(&mut self, t: &Token, line: &str, fields: &[Field], context: &Context) -> Outcome {
        let (first, mut epoch) = (self.values.len(), None);
        self.values.resize(first + self.width, 0.0);
        let row = &mut self.values[first..];
        let mut words = words(line);
        let mut deployed = None;
        for field in fields {
            let word = words.next().ok_or_else(|| Error::unchecked("too few columns"))?;
            match *field {
                Field::Date => epoch = Some(context.late_date(word)?),
                Field::Offset => epoch = Some(context.reads.after(context.origin.ok_or_else(|| Error::unchecked("a time without EPOCH_TZERO"))?, plain_number(word)?)?),
                Field::Number { at, factors: [a, b] } => row[at] = plain_number(word)? * a * b,
                Field::Switch { at } => row[at] = match word { "ON" => 1.0, "OFF" => 0.0, _ => return Err(Error::new(Orekit::CcsdsUnexpectedKeyword, [t.line.into(), Part::File, word.into()])) },
                Field::Deployed => deployed = Some(word),
                Field::Unused => {}
            }
        }
        if words.next().is_some() { return Err(Error::unchecked("too many columns")); }
        self.epochs.push(epoch.ok_or_else(|| Error::unchecked("line without date"))?);
        self.deployed.extend(deployed.map(str::to_string));
        Ok(())
    }
}

impl<'u> Parser<'u> for Reader<'u> {
    fn core(&mut self) -> &mut Core<'u> { &mut self.core }

    fn start_metadata(&mut self) -> Outcome {
        if self.metadata.is_some() { return Err(elsewhere()); }
        let mut metadata = Block::new(&METADATA);
        for (name, value) in [("TIME_SYSTEM", Value::Choice("UTC")), ("SCLK_OFFSET_AT_EPOCH", Value::Number(0.0)), ("SCLK_SEC_PER_SI_SEC", Value::Number(1.0))] { metadata.set(name, value); }
        self.metadata = Some(metadata);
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
        if t.kind == Kind::Raw { return if part == USER { Err(Error::unchecked("a line without a key among user defined parameters")) } else { Ok(false) }; }
        if part == USER {
            let user = self.user.get_or_insert_default();
            return if t.name == "COMMENT" { Ok(t.kind != Kind::Entry || user.notes.add(t)) } else { user.take(t) };
        }
        let context = self.context();
        self.blocks[part - TABLES].as_mut().ok_or_else(|| Error::unchecked("no part is open"))?.take(t, &context)
    }
}
