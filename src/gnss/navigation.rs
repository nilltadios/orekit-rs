//! What RINEX navigation files hold besides orbits: header, details of the messages, and messages about the whole system.
use super::almanac::PI;
use super::header::{Program, Records};
use super::Messages;
use crate::time::Epoch;

/// A RINEX navigation file.
#[derive(Clone, Debug, Default)]
pub struct NavigationFile {
    pub header: NavigationHeader,
    /// Comments with the numbers of their lines.
    pub comments: Vec<(u32, String)>,
    pub messages: Messages,
    /// What the orbits do not need, for each of the messages with Keplerian elements, from GLONASS, and from SBAS.
    pub details: Vec<Details>,
    pub glonass: Vec<GlonassDetails>,
    pub sbas: Vec<SbasDetails>,
    pub notices: Vec<Notice>,
}

#[derive(Clone, Debug)]
pub struct NavigationHeader {
    pub version: f64,
    /// Letter of the satellite system, M for several.
    pub system: u8,
    pub program: Option<Program>,
    /// Ionosphere and offsets between time systems; only before version 4.
    pub ionosphere: Vec<IonosphereCorrection>,
    pub time: Vec<TimeCorrection>,
    /// Leap seconds since 1980, after the next change, and week and day of that change.
    pub leap_seconds: [i32; 4],
    pub doi: Option<String>,
    pub license: Option<String>,
    pub station: Option<String>,
    /// How many files were merged, -1 if not given.
    pub merged: i32,
    /// Number, type and version of the receiver, for files of version 4 that are written. As in Orekit, they are not taken from files.
    pub receiver: Option<[String; 3]>,
}

impl Default for NavigationHeader {
    fn default() -> Self {
        Self { version: f64::NAN, system: b'G', program: None, ionosphere: Vec::new(), time: Vec::new(), leap_seconds: [0; 4], doi: None, license: None, station: None, merged: -1, receiver: None }
    }
}

/// Coefficients of the ionosphere as broadcast: alpha and beta of Klobuchar, or three of NeQuick for `GAL`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IonosphereCorrection { pub system: &'static str, pub time_mark: char, pub coefficients: [[f64; 4]; 2] }

/// Offset (s) and rate between two time systems, such as `GPUT`.
#[derive(Clone, Debug, PartialEq)]
pub struct TimeCorrection { pub kind: String, pub date: Option<Epoch>, pub offset: [f64; 2], pub satellite: String, pub utc: i32 }

/// Contents of a message with Keplerian elements that neither orbit nor clock need; 0 where the message has nothing of the kind.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Details {
    /// Issue of data of the clock.
    pub clock_issue: i32,
    /// Codes on L2, and flag of P data on L2.
    pub codes: [i32; 2],
    pub fit_interval: i32,
    /// Indices of accuracy: URAI (ED, NED0, NED1, NED2), or SISAI of BeiDou (oe, ocb, oc1, oc2).
    pub accuracy: [i32; 4],
    /// Data source of Galileo, integrity of BeiDou, reference signal of NavIC, or flags of civil messages.
    pub flags: i32,
    /// Kind of BeiDou orbit: 1 geostationary, 2 inclined geosynchronous, 3 medium; -1 if unknown.
    pub orbit: i32,
    /// Index of signal monitoring accuracy of BeiDou.
    pub monitoring: i32,
    /// Corrections between signals (s). GPS and QZSS: L1C/A, L2C, L5I5, L5Q5, L1CD, L1CP. NavIC: S to L1P, L1D to L1P, L1P to S, L1D to S,
    /// group delay of S and L5. BeiDou: B1CD (CNV1) or B2AD (CNV2).
    pub corrections: [f64; 6],
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct GlonassDetails { pub status: i32, pub health: i32, /** Between L1 and L2 (s). */ pub group_delay: f64, pub accuracy: f64 }

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SbasDetails { pub accuracy: f64, /** Issue of data of navigation. */ pub issue: i32 }

/// A message about the whole system, from version 4 on.
#[derive(Clone, Debug, PartialEq)]
pub struct Notice {
    pub subject: Subject,
    /// The satellite that sent it.
    pub system: u8,
    pub prn: i32,
    /// Type of the message and its variant, such as `CNVX`.
    pub message: Option<String>,
    pub variant: Option<String>,
    pub date: Epoch,
    /// SI units and radians, in the order of the file; see [`Subject`].
    pub values: Vec<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Subject {
    /// Offset of one time system from another, by their two letters, with the names of SBAS and of the UTC, empty if not given: transmission, offset, rate, acceleration.
    TimeOffset { of: &'static str, from: &'static str, sbas: &'static str, utc: &'static str },
    /// Pole x and y with rates and accelerations, transmission, UT1-UTC with rate and acceleration.
    EarthOrientation,
    /// Alpha and beta; area `WIDE`, `JAPN` or empty.
    Klobuchar { area: &'static str },
    /// Three coefficients and flags.
    NeQuickG,
    /// Nine coefficients.
    Bdgim,
    /// Issue of data, alpha, beta, and limits of longitude and modified dip.
    NavicKlobuchar,
    /// Issue of data; for each of three regions, three coefficients, disturbance flag, and limits of longitude and modified dip.
    NavicNeQuickN,
    /// Peak of the F2 layer, solar and geomagnetic activity, all relative.
    GlonassCdms,
}

/// Seconds per semicircle to a power.
const SC: [f64; 4] = [1.0, 1.0 / PI, 1.0 / PI / PI, 1.0 / PI / PI / PI];
const DAY: f64 = 86400.0;
const DEGREE: f64 = 0.017453292519943295;
const ARC_SECOND: f64 = 4.84813681109536e-6;
/// Solar flux units, per degree and per square degree.
const FLUX: [f64; 3] = [1.0e-22, 1.0e-22 / DEGREE, 1.0e-22 / DEGREE / DEGREE];
const TECU: f64 = 1.0e16;
const POLE: [f64; 4] = [0.0, ARC_SECOND, 5.6112694572862956e-11, 6.494524834822102e-16];
const REGION: [[f64; 4]; 2] = [[FLUX[0], FLUX[1], FLUX[2], 1.0], [DEGREE; 4]];

impl Subject {
    /// Name used in descriptions; the order of these names is that of messages with the same date in a written file.
    pub(super) fn name(&self) -> &'static str {
        match self {
            Self::EarthOrientation => "earth orientation",
            Self::Bdgim => "ionosphere bdgim",
            Self::GlonassCdms => "ionosphere glonass cdms",
            Self::Klobuchar { .. } => "ionosphere klobuchar",
            Self::NavicKlobuchar => "ionosphere navic klobuchar",
            Self::NavicNeQuickN => "ionosphere navic nequick n",
            Self::NeQuickG => "ionosphere nequick",
            Self::TimeOffset { .. } => "time offset",
        }
    }

    /// Units of the fields by line, 0 for fields without a number. The first field of the first line is the date.
    pub(super) fn units(&self) -> &'static [[f64; 4]] {
        match self {
            Self::TimeOffset { .. } => &[[0.0; 4], [1.0; 4]],
            Self::EarthOrientation => &[POLE, POLE, [1.0, 1.0, 1.0 / DAY, 1.0 / (DAY * DAY)]],
            Self::Klobuchar { .. } => &[[0.0, SC[0], SC[1], SC[2]], [SC[3], SC[0], SC[1], SC[2]], [SC[3], 0.0, 0.0, 0.0]],
            Self::NeQuickG => &[[0.0, FLUX[0], FLUX[1], FLUX[2]], [1.0, 0.0, 0.0, 0.0]],
            Self::Bdgim => &[[0.0, TECU, TECU, TECU], [TECU; 4], [TECU, TECU, 0.0, 0.0]],
            Self::NavicKlobuchar => &[[0.0, 1.0, 0.0, 0.0], SC, SC, [DEGREE; 4]],
            Self::NavicNeQuickN => &[[0.0, 1.0, 0.0, 0.0], REGION[0], REGION[1], REGION[0], REGION[1], REGION[0], REGION[1]],
            Self::GlonassCdms => &[[0.0, 1.0, 1.0, 1.0]],
        }
    }
}

/// One of the names, `None` if it is not in the list.
pub(super) fn one_of(name: &str, names: &[&'static str]) -> Option<&'static str> { names.iter().find(|n| **n == name).copied() }

/// The first name by which a UTC is known, empty for an empty one.
pub(super) fn utc_name(name: &str) -> Option<&'static str> {
    one_of(if name == "UTCIRN" { "UTC(NPLI)" } else { name },
        &["", "UTC(USNO)", "UTC(SU)", "UTCGAL", "UTC(NTSC)", "UTC(NICT)", "UTC(CRL)", "UTC(NIST)", "UTC(NPLI)", "UTC(OP)"])
}

impl NavigationFile {
    /// Everything apart from the messages of satellites about themselves.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        let h = &self.header;
        r.add("version", &[&h.version, &(h.system as char)]);
        r.maybe("program", &h.program);
        for c in &h.ionosphere {
            r.add("ionospheric correction", &[&c.system, &(c.time_mark as i32)]);
            r.add("coefficients", &[&c.coefficients[0].as_slice(), &c.coefficients[1].as_slice()]);
        }
        for c in &h.time {
            r.add("time correction", &[&c.kind, &c.offset.as_slice(), &c.satellite, &c.utc]);
            r.maybe("time correction date", &c.date);
        }
        let [now, next, week, day] = &h.leap_seconds;
        r.add("leap seconds", &[now, next, week, day]);
        r.maybe("doi", &h.doi);
        r.maybe("license", &h.license);
        r.maybe("station", &h.station);
        r.add("merged files", &[&h.merged]);
        for (line, comment) in &self.comments { r.add("comment", &[&(*line as usize), comment]); }
        for n in &self.notices {
            let name = |s: &Option<String>| s.clone().unwrap_or_default();
            r.add(n.subject.name(), &[&(n.system as char), &n.prn, &name(&n.message), &name(&n.variant), &n.date, &n.values.as_slice()]);
            match n.subject {
                Subject::TimeOffset { of, from, sbas, utc } => r.add("time systems", &[&of, &from, &sbas, &utc]),
                Subject::Klobuchar { area } => r.add("area", &[&area]),
                _ => {}
            }
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The units of the rates of the pole, as Orekit has them: `tools/unit-values.sh`.
    #[test]
    fn units_of_the_pole() { assert_eq!(POLE.map(f64::to_bits), [0, 0x3ed455a5b2ff8f9d, 0x3dced928e20931da, 0x3cc7662451f27e90]); }
}
