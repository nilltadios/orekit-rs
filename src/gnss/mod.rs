//! Navigation satellites from the messages they broadcast: orbits, clocks, and RINEX navigation files.
//!
//! GPS, Galileo, BeiDou, QZSS and NavIC send Keplerian elements with corrections ([`Broadcast`]); SBAS and GLONASS send a
//! position with its derivatives ([`StateMessage`]). Almanacs give the same as the first kind, without corrections. Positions are Earth-fixed. Like Orekit, this takes the Earth-fixed frame of
//! each system as ITRF and treats geostationary BeiDou satellites like all others (finding F30).
//!
//! Also what goes with their signals: observations ([`observation`]), clocks ([`clock`]), antennas ([`antenna`]), how satellites turn ([`attitude`]), stations and biases ([`sinex`]), messages of receivers and correction services ([`rtcm`]), also from casters on the network ([`ntrip`]), subframes of GPS ([`subframe`]), and what is made of them: [`ambiguity`], [`slips`], [`smoothing`] and [`dop`].
mod almanac;
pub mod ambiguity;
pub mod antenna;
pub mod attitude;
pub mod clock;
mod clock_writer;
pub mod combination;
pub mod custom;
mod date;
pub mod dop;
pub mod factory;
pub mod frames;
pub mod glonass;
#[cfg(test)]
mod file_tests;
mod hatanaka;
pub(crate) mod header;
mod navigation;
mod navigation_writer;
pub mod ntrip;
pub mod observation;
mod observation_writer;
mod orbit;
pub mod partials;
mod rinex;
pub(crate) use rinex::{scanned, scanned_integer};
pub mod refit;
pub mod rtcm;
pub mod sinex;
pub mod slips;
pub mod smoothing;
pub mod subframe;
mod writer;
pub use date::{Calendar, GnssDate};
pub use navigation::{Details, GlonassDetails, IonosphereCorrection, NavigationFile, NavigationHeader, Notice, SbasDetails, Subject, TimeCorrection};
pub use header::{Field, ObsType, Program, Records, SatId};
pub use writer::{push_decimal, push_scientific, ReceiverClock};

use crate::analytical::{one_orbit, spread, Model};
use crate::errors::Error;
use crate::frames::Spin;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::Epoch;

const WEEK: f64 = 604800.0;
pub(crate) const SPEED_OF_LIGHT: f64 = 299792458.0;

/// In the order of the numbers used by the bridge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum System { Gps, Galileo, Beidou, Qzss, Navic }

impl System {
    pub fn from_id(id: i32) -> Option<Self> { [Self::Gps, Self::Galileo, Self::Beidou, Self::Qzss, Self::Navic].get(usize::try_from(id).ok()?).copied() }
    /// The letter used in satellite names.
    pub fn letter(self) -> char { ['G', 'E', 'C', 'J', 'I'][self as usize] }
    /// Central attraction (m^3/s^2) to use with the elements.
    pub fn mu(self) -> f64 { if matches!(self, Self::Galileo | Self::Beidou) { 3.986004418e14 } else { 3.986005e14 } }
    /// Earth rotation rate (rad/s) to use with the elements.
    pub(crate) fn earth_rate(self) -> f64 { if self == Self::Beidou { 7.2921150e-5 } else { 7.2921151467e-5 } }
    /// Seconds after which week numbers repeat.
    pub(crate) fn cycle(self) -> f64 { WEEK * match self { Self::Galileo => 4096.0, Self::Beidou => 8192.0, _ => 1024.0 } }
}

/// Which message; the same satellite can send several. `Unnamed` is what RINEX before version 4 gives for Galileo and BeiDou.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum Message { Unnamed, Lnav, Cnav, Cnv1, Cnv2, Cnv3, Inav, Fnav, D1, D2, L1nv }

/// Orbit and clock of one satellite, as broadcast; SI units and radians.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Broadcast {
    pub system: System,
    pub message: Message,
    pub prn: i32,
    /// Issue of data of the orbit.
    pub issue: i32,
    /// Reference dates of the orbit and of the clock, and transmission.
    pub toe: GnssDate, pub toc: GnssDate, pub sent: GnssDate,
    /// Semi-major axis, eccentricity, inclination, argument of perigee, node (from the Greenwich meridian at the start of the week)
    /// and mean anomaly.
    pub elements: [f64; 6],
    /// Rates of the semi-major axis, inclination and node.
    pub rates: [f64; 3],
    /// Correction of the mean motion and its rate.
    pub motion: [f64; 2],
    /// Cosine and sine terms, in twice the latitude argument, of the latitude argument, radius and inclination.
    pub harmonics: [[f64; 2]; 3],
    /// Clock offset, rate and half the acceleration.
    pub clock: [f64; 3],
    /// Group delay as Orekit's `getTgd` gives it: 0 for Galileo and BeiDou, whose two delays are in `delays`.
    pub tgd: f64,
    /// Galileo: E5a/E1 and E5b/E1. BeiDou: TGD1 and TGD2 (D1, D2), or B1Cp and B2ap. Otherwise 0.
    pub delays: [f64; 2],
    /// User range accuracy or its like (m); NaN if the message only has indices.
    pub accuracy: f64,
    pub health: f64,
}

/// Earth-fixed position, velocity and acceleration sent by an SBAS or GLONASS satellite; SI units.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StateMessage {
    pub prn: i32,
    /// GLONASS frequency channel.
    pub channel: i32,
    pub date: Epoch,
    /// Seconds in the week as in the file: transmission for SBAS, and for GLONASS the message frame, reduced to one day.
    pub time: f64,
    /// Coordinates, velocity and acceleration.
    pub state: [[f64; 3]; 3],
    /// Clock offset (s) and relative frequency offset, to be added.
    pub clock: [f64; 2],
    pub health: f64,
}

/// The messages of a file, in file order.
#[derive(Clone, Debug, Default)]
pub struct Messages {
    pub broadcasts: Vec<Broadcast>,
    pub glonass: Vec<StateMessage>,
    pub sbas: Vec<StateMessage>,
    /// The RINEX file ends within its last message. What it does not say has values of Orekit there, not of the satellite: an orbit of 26,000 km, 56 degrees inclination and
    /// almost no eccentricity, and 0 for most others (finding F32).
    pub unfinished: bool,
}

/// Lines ending in LF, CR or both.
pub(crate) struct Lines<'a>(pub &'a str);

impl<'a> Iterator for Lines<'a> {
    type Item = &'a str;
    fn next(&mut self) -> Option<&'a str> {
        if self.0.is_empty() { return None; }
        let end = line_end(self.0.as_bytes());
        let (line, rest) = self.0.split_at(end);
        self.0 = rest.strip_prefix("\r\n").or_else(|| rest.get(1..)).unwrap_or("");
        Some(line)
    }
}

/// Place of the first LF or CR, or the length of the text.
fn line_end(text: &[u8]) -> usize {
    let ends = |b: u8| (b == b'\n') as u8 | (b == b'\r') as u8;
    // blocks are compared all at once
    let whole = 32 * text.chunks_exact(32).take_while(|block| block.iter().fold(0, |any, &b| any | ends(b)) == 0).count();
    text[whole..].iter().position(|&b| ends(b) != 0).map_or(text.len(), |i| whole + i)
}

/// Brings a value into a range; NaN stays.
fn limited(x: f64, low: f64, high: f64) -> f64 { if x <= low { low } else if x >= high { high } else { x } }

/// Orbital elements, brought into the ranges that Orekit imposes. It also gives an orbit with an eccentricity of 1, which is none, unless that is one of its own errors.
fn limited_elements([a, e, i, perigee, node, anomaly]: [f64; 6]) -> Result<[f64; 6], Error> {
    let elements = [limited(a, 6378137.0, f64::INFINITY), limited(e, 0.0, 1.0), limited(i, 0.0, std::f64::consts::PI), perigee, node, anomaly];
    if e >= 1.0 {
        Keplerian::new(elements, Anomaly::Mean).check()?;
        return Err(Error::refused("an orbit that is not closed"));
    }
    Ok(elements)
}

impl Model for StateMessage {
    fn start(&self) -> Epoch { self.date }
    /// SBAS motion: constant acceleration. GLONASS satellites need [`glonass::propagate`] instead.
    #[inline(always)]
    fn states<const W: usize>(&self, dt: crate::math::lanes::Lanes<W>) -> [[f64; 6]; W] {
        let [p, v, a] = self.state;
        dt.0.map(|t| {
            let half: [f64; 3] = std::array::from_fn(|k| t * (0.5 * a[k]) + v[k]);
            std::array::from_fn(|k| if k < 3 { t * half[k] + p[k] } else { let k = k - 3; crate::math::vector::linear_combination([1.0, t], [half[k], 0.5 * a[k]]) })
        })
    }
}

/// States (x, y, z, vx, vy, vz) of every satellite at every date: `out` holds all dates of the first one, then of the second and
/// so on. Without `spins` they are Earth-fixed; `spins`, one per date, turns them into another frame.
pub fn propagate<M: Model>(satellites: &[M], dates: &[Epoch], spins: Option<&[Spin]>, out: &mut [[f64; 6]], threads: usize) {
    spread(satellites, out, dates.len(), threads, |satellite, out| {
        one_orbit(satellite, dates, out);
        for (s, spin) in out.iter_mut().zip(spins.unwrap_or_default()) {
            let (p, v) = spin.position_velocity(Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]));
            *s = [p.x, p.y, p.z, v.x, v.y, v.z];
        }
    });
}

/// Clock corrections (s) matching the inertial `states` that [`propagate`] gave: the broadcast polynomial, the relativistic effect
/// of the eccentricity, and the group delay.
pub fn clocks(satellites: &[Broadcast], dates: &[Epoch], states: &[[f64; 6]], out: &mut [[f64; 3]], threads: usize) {
    if dates.is_empty() { return; }
    let rows: Vec<_> = satellites.iter().zip(states.chunks(dates.len())).collect();
    spread(&rows, out, dates.len(), threads, |(b, states), out| {
        let [a0, a1, a2] = b.clock;
        for ((date, s), o) in dates.iter().zip(*states).zip(out) {
            let dt = wrapped(date.since(b.toc.date), b.system.cycle());
            let pv = Vector3::new(s[0], s[1], s[2]).dot(Vector3::new(s[3], s[4], s[5]));
            *o = [a0 + dt * (a1 + dt * a2), -2.0 * pv / (SPEED_OF_LIGHT * SPEED_OF_LIGHT), b.tgd];
        }
    });
}

/// Brings a time difference to within half a cycle of week numbers.
#[inline(always)]
fn wrapped(mut t: f64, cycle: f64) -> f64 {
    if t.is_infinite() { return f64::NAN; }
    while t > 0.5 * cycle { t -= cycle; }
    while t < -0.5 * cycle { t += cycle; }
    t
}
