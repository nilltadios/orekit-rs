//! Messages that receivers and correction services send: RTCM 3 and the state space representation (SSR) of the IGS. Ephemerides,
//! observations (MSM7), and corrections of orbits, clocks and signals.
//!
//! A field that says "no data" is not a number here, where Orekit loses the whole message (F113).
use super::almanac::PI;
use super::{limited, limited_elements, Broadcast, Calendar, GnssDate, SatId, StateMessage, System, WEEK};
use crate::errors::{Error, Orekit};
use crate::math::fast::{pow, scalb};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::collections::BTreeMap;

/// No data.
const NAN: f64 = f64::NAN;

/// Why a message cannot be read, small enough for each of its fields.
#[derive(Clone, Copy, Debug)]
pub(super) enum Failure {
    /// It ends too early.
    End,
    /// Not one of the messages known here; its number.
    Unknown(i32),
    /// More than 64 pairs of satellites and signals; their number.
    TooMany(u32),
    /// A week number needs a date to tell its cycle, see [`GnssDate::new`].
    Week,
}

impl From<Failure> for Error {
    #[cold]
    fn from(why: Failure) -> Self {
        match why {
            Failure::End => Orekit::EndOfEncodedMessage.into(),
            Failure::Unknown(number) => Self::new(Orekit::UnknownEncodedMessageNumber, [number.to_string().into()]),
            Failure::TooMany(pairs) => Self::new(Orekit::TooLargeDataType, [pairs.into()]),
            Failure::Week => Self::refused("the cycle of week numbers is not known"),
        }
    }
}

#[derive(Clone, Debug)]
pub enum Content {
    /// 1019 GPS, 1042 BeiDou, 1044 QZSS, 1045 and 1046 Galileo.
    Ephemeris(Ephemeris),
    /// 1020.
    Glonass(Box<Glonass>),
    /// 1077 GPS, 1087 GLONASS, 1097 Galileo, 1107 SBAS, 1117 QZSS, 1127 BeiDou.
    Observations(Observations),
    /// 1057, 1058 and 1060 GPS, 1063, 1064 and 1066 GLONASS, 1240, 1241 and 1243 Galileo, and those of the IGS from 21 to 127.
    Corrections(Corrections),
    /// 201 of the IGS.
    Ionosphere(Ionosphere),
}

/// An ephemeris that [`super::propagate`] understands, and what else is in the message; zero where it has no such field.
#[derive(Clone, Copy, Debug)]
pub struct Ephemeris { pub broadcast: Broadcast, pub clock_issue: i32, pub l2_codes: i32, pub l2p_flag: i32, pub fit_interval: i32, pub invalid: i32 }

/// The fields after the state of a GLONASS satellite, named as in its interface control document; times are in seconds.
#[derive(Clone, Copy, Debug)]
pub struct Glonass {
    /// Its date is not a number if the time is not one of a day.
    pub state: StateMessage,
    pub health_available: bool,
    pub p1: i32, pub tk: f64, pub bn: i32, pub p2: i32, pub p3: i32, pub p: i32, pub ln: [i32; 2], pub delta_tau: f64, pub en: i32, pub p4: i32, pub ft: i32,
    /// Accuracy of ranges (m).
    pub accuracy: f64,
    pub nt: i32, pub m: i32, pub additional: bool, pub na: i32, pub tau_c: f64, pub n4: i32, pub tau_gps: f64,
}

#[derive(Clone, Debug)]
pub struct Observations {
    pub system: u8, pub station: i32,
    /// Day of the week, for GLONASS.
    pub day: i32,
    /// Seconds in the week, or in the day for GLONASS.
    pub time: f64,
    pub more_follow: bool, pub issue: i32, pub clock_steering: i32, pub external_clock: i32, pub divergence_free: bool, pub smoothing: i32,
    /// Bits from the highest one, of satellites, signals, and pairs of both.
    pub masks: [u64; 3],
    pub cells: Vec<Cell>,
}

/// What was observed of a signal of a satellite. Times are ranges over the speed of light (s), rates in m/s.
#[derive(Clone, Copy, Debug)]
pub struct Cell {
    /// Its number is -1 if reserved; Orekit then uses the last one of the reserved ones for all (F114), and so it is here.
    pub satellite: SatId,
    /// Band and attribute, as in `1C`; `None` if reserved.
    pub signal: Option<[u8; 2]>,
    /// Whole milliseconds, the rest, and the rate, for all signals of the satellite.
    pub rough: [f64; 3],
    pub extended: i32,
    /// To be added to the rough ones: range, phase and rate.
    pub fine: [f64; 3],
    pub lock: i32, pub half_cycle: bool,
    /// Carrier to noise density (dB-Hz).
    pub strength: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Header {
    /// Seconds in the week, or in the day for GLONASS in RTCM, and between messages.
    pub time: f64, pub interval: f64,
    pub more_follow: i32, pub issue: i32, pub provider: i32, pub solution: i32,
    /// 1 for a regional reference frame.
    pub datum: i32,
}

#[derive(Clone, Debug)]
pub struct Corrections {
    pub header: Header,
    /// Whether biases of phases keep consistent, also for the Melbourne-Wübbena combination.
    pub consistent: [bool; 2],
    pub satellites: Vec<Correction>,
}

/// What a message corrects of a satellite, in SI units; not a number or empty for what is not in it.
#[derive(Clone, Debug)]
pub struct Correction {
    pub satellite: SatId, pub issue: i32,
    /// Radial, along and across the track, and their rates.
    pub orbit: [f64; 6],
    /// Offset of the clock times the speed of light, and its derivatives.
    pub clock: [f64; 3],
    pub fast_clock: f64,
    pub accuracy_index: i32,
    /// How many biases were sent, then those of codes (m) and phases by number of the signal.
    pub bias_count: i32, pub codes: BTreeMap<i32, f64>, pub phases: BTreeMap<i32, PhaseBias>,
    /// Yaw angle and rate.
    pub yaw: [f64; 2],
}

#[derive(Clone, Copy, Debug)]
pub struct PhaseBias { pub integer: bool, pub wide_lane: i32, pub discontinuities: i32, pub bias: f64 }

/// Vertical electron content in spherical harmonics (TECU).
#[derive(Clone, Debug)]
pub struct Ionosphere { pub header: Header, pub quality: f64, pub layers: Vec<Layer> }

/// Height (m), and cosine and sine terms by degree and order.
#[derive(Clone, Debug)]
pub struct Layer { pub height: f64, pub degree: usize, pub order: usize, pub cos: Vec<Vec<f64>>, pub sin: Vec<Vec<f64>> }

/// How the orbital elements are packed: bits and power of 2 of the terms in the radius, the same for the angles, and bits and
/// step (s) of the time.
type Packing = [(u32, i32); 3];
const GPS: Packing = [(16, -5), (16, -29), (16, 16)];
const GALILEO: Packing = [(16, -5), (16, -29), (14, 60)];
const BEIDOU: Packing = [(18, -6), (18, -31), (17, 8)];

const INTERVALS: [f64; 16] = [1.0, 2.0, 5.0, 10.0, 15.0, 30.0, 60.0, 120.0, 240.0, 300.0, 600.0, 900.0, 1800.0, 3600.0, 7200.0, 10800.0];
const GLONASS_ACCURACY: [f64; 16] = [1.0, 2.0, 2.5, 4.0, 5.0, 7.0, 10.0, 12.0, 14.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0];

/// Numbers, highest bit first.
pub(super) struct Bits<'a> { pub data: &'a [u8], pub at: usize }

impl Bits<'_> {
    fn take(&mut self, n: u32) -> Result<u64, Failure> {
        if n > 64 { return Err(Failure::TooMany(n)); }
        let mut value = 0;
        for _ in 0..n {
            let byte = self.data.get(self.at / 8).ok_or(Failure::End)?;
            value = value << 1 | (byte >> (7 - self.at % 8) & 1) as u64;
            self.at += 1;
        }
        Ok(value)
    }
    pub fn int(&mut self, n: u32) -> Result<i32, Failure> { Ok(self.take(n)? as i32) }
    fn flag(&mut self) -> Result<bool, Failure> { Ok(self.take(1)? != 0) }
    fn unsigned(&mut self, n: u32) -> Result<f64, Failure> { Ok(self.take(n)? as f64) }
    /// Two's complement, whose lowest number stands for no data.
    fn signed(&mut self, n: u32) -> Result<f64, Failure> {
        let (x, top) = (self.take(n)? as i64, 1 << (n - 1));
        Ok(if x == top { NAN } else { ((x ^ top) - top) as f64 })
    }
    /// The first bit is the sign.
    fn with_sign(&mut self, n: u32, power: i32) -> Result<f64, Failure> {
        let (x, top) = (self.take(n)? as i64, 1 << (n - 1));
        Ok(scalb(if x >= top { top - x } else { x } as f64, power))
    }
    fn scaled(&mut self, (n, power): (u32, i32)) -> Result<f64, Failure> { Ok(scalb(self.signed(n)?, power)) }
    /// From semicircles.
    fn angle(&mut self, n: u32, power: i32) -> Result<f64, Failure> { Ok(self.scaled((n, power))? * PI) }
    /// Coefficients of a clock, sent from the highest one down.
    fn polynomial(&mut self, [c, b, a]: [(u32, i32); 3]) -> Result<[f64; 3], Failure> {
        let (c, b, a) = (self.scaled(c)?, self.scaled(b)?, self.scaled(a)?);
        Ok([a, b, c])
    }
    fn millimetres(&mut self, n: u32, step: f64) -> Result<f64, Failure> { Ok(self.signed(n)? * step * 1.0e-3) }

    /// From the sine term of the radius to the rate of the node. Returns the time of ephemeris (s).
    fn elements(&mut self, [radius, angle, time]: Packing, b: &mut Broadcast) -> Result<f64, Failure> {
        b.harmonics[1][1] = self.scaled(radius)?;
        b.motion[0] = self.angle(16, -43)?;
        let anomaly = self.angle(32, -31)?;
        b.harmonics[0][0] = self.scaled(angle)?;
        let e = scalb(self.unsigned(32)?, -33);
        b.harmonics[0][1] = self.scaled(angle)?;
        let root = scalb(self.unsigned(32)?, -19);
        let seconds = self.unsigned(time.0)? * time.1 as f64;
        b.harmonics[2][0] = self.scaled(angle)?;
        let node = self.angle(32, -31)?;
        b.harmonics[2][1] = self.scaled(angle)?;
        let i = self.angle(32, -31)?;
        b.harmonics[1][0] = self.scaled(radius)?;
        let perigee = self.angle(32, -31)?;
        b.rates[2] = self.angle(24, -43)?;
        b.elements = limited_elements([root * root, e, i, perigee, node, anomaly]).unwrap_or([NAN; 6]);
        Ok(seconds)
    }

    fn orbit(&mut self) -> Result<[f64; 6], Failure> {
        Ok([self.millimetres(22, 0.1)?, self.millimetres(20, 0.4)?, self.millimetres(20, 0.4)?, self.millimetres(21, 0.001)?, self.millimetres(19, 0.004)?,
            self.millimetres(19, 0.004)?])
    }
    fn clock(&mut self) -> Result<[f64; 3], Failure> { Ok([self.millimetres(22, 0.1)?, self.millimetres(21, 0.001)?, self.millimetres(27, 0.00002)?]) }
}

/// Accuracy (m) of GPS, QZSS and BeiDou satellites by index.
fn range_accuracy(index: i32) -> f64 {
    match index { 1 => 2.8, 3 => 5.7, 5 => 11.3, 0..7 => pow(2.0, 0.5 * index as f64 + 1.0), 7..15 => pow(2.0, index as f64 - 2.0), _ => 8192.0 }
}

/// Of Galileo satellites; -1 if there is none.
fn galileo_accuracy(index: i32) -> f64 {
    let i = index as f64;
    match index {
        0..50 => 0.01 * i, 50..75 => 0.01 * (50.0 + 2.0 * (i - 50.0)), 75..100 => 1.0 + 0.04 * (i - 75.0), 100..126 => 2.0 + 0.16 * (i - 100.0),
        _ => -1.0,
    }
}

impl Content {
    /// A message of RTCM 3, without its frame (preamble, length and checksum), and its number. `rollover` tells cycles of week numbers, see
    /// [`GnssDate::new`].
    pub fn rtcm(data: &[u8], utc: &Utc, rollover: Option<i32>) -> Result<(i32, Self), Error> {
        let number = rtcm_number(data)?;
        let mut b = Bits { data, at: 12 };
        Ok((number, match number {
            1019 | 1042 | 1044..=1046 => Self::Ephemeris(ephemeris(&mut b, number, rollover)?),
            1020 => Self::Glonass(glonass(&mut b, utc)?.into()),
            1077..=1127 => Self::Observations(observations(&mut b, number)?),
            _ => Self::Corrections(corrections(&mut b, number)?),
        }))
    }

    /// A message of the IGS, without its frame, and its number.
    pub fn igs(data: &[u8]) -> Result<(i32, Self), Error> {
        let number = igs_number(data)?;
        let mut b = Bits { data, at: 23 };
        Ok((number, if number == 201 { Self::Ionosphere(ionosphere(&mut b)?) } else { Self::Corrections(igs_corrections(&mut b, number)?) }))
    }
}

/// The number of a message of RTCM 3, if it is one of those that can be read.
pub(super) fn rtcm_number(data: &[u8]) -> Result<i32, Error> {
    match (Bits { data, at: 0 }).int(12)? {
        number @ (1019 | 1020 | 1042 | 1044..=1046 | 1077 | 1087 | 1097 | 1107 | 1117 | 1127 | 1057 | 1058 | 1060 | 1063 | 1064 | 1066 | 1240 | 1241 | 1243) => Ok(number),
        number => Err(Failure::Unknown(number).into()),
    }
}

/// The same for one of the IGS.
pub(super) fn igs_number(data: &[u8]) -> Result<i32, Error> {
    // after the number of RTCM and the version
    match (Bits { data, at: 15 }).int(8)? {
        number if number == 201 || (21..=127).contains(&number) && (1..=7).contains(&(number % 20)) => Ok(number),
        number => Err(Failure::Unknown(number).into()),
    }
}

fn ephemeris(b: &mut Bits, number: i32, rollover: Option<i32>) -> Result<Ephemeris, Failure> {
    use super::Message::*;
    let (system, message, calendar) = match number {
        1019 => (System::Gps, Lnav, Calendar::Gps), 1044 => (System::Qzss, Lnav, Calendar::Gps), 1042 => (System::Beidou, D1, Calendar::Beidou),
        1045 => (System::Galileo, Fnav, Calendar::Galileo), _ => (System::Galileo, Inav, Calendar::Galileo),
    };
    let mut m = Broadcast { system, message, prn: 0, issue: 0, toe: GnssDate::NONE, toc: GnssDate::NONE, sent: GnssDate::NONE, elements: [0.0; 6], rates: [0.0; 3],
        motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock: [0.0; 3], tgd: 0.0, delays: [0.0; 2], accuracy: 0.0, health: 0.0 };
    let (mut clock_issue, mut l2_codes, mut l2p_flag, mut fit_interval, mut invalid) = (0, 0, 0, 0, 0);
    let (week, clock_time, time);
    match system {
        System::Gps => {
            m.prn = b.int(6)?;
            week = b.int(10)?;
            m.accuracy = range_accuracy(b.int(4)?);
            l2_codes = b.int(2)?;
            m.rates[1] = b.angle(14, -43)?;
            m.issue = b.int(8)?;
            clock_time = b.unsigned(16)? * 16.0;
            m.clock = b.polynomial([(8, -55), (16, -43), (22, -31)])?;
            clock_issue = b.int(10)?;
            time = b.elements(GPS, &mut m)?;
            m.tgd = b.scaled((8, -31))?;
            m.health = b.unsigned(6)?;
            l2p_flag = b.int(1)?;
            fit_interval = b.int(1)?;
        }
        System::Qzss => {
            m.prn = b.int(4)? + 192;
            clock_time = b.unsigned(16)? * 16.0;
            m.clock = b.polynomial([(8, -55), (16, -43), (22, -31)])?;
            m.issue = b.int(8)?;
            time = b.elements(GPS, &mut m)?;
            m.rates[1] = b.angle(14, -43)?;
            l2_codes = b.int(2)?;
            week = b.int(10)?;
            m.accuracy = range_accuracy(b.int(4)?);
            m.health = b.unsigned(6)?;
            m.tgd = b.scaled((8, -31))?;
            clock_issue = b.int(10)?;
            fit_interval = b.int(1)?;
        }
        System::Beidou => {
            m.prn = b.int(6)?;
            week = b.int(13)?;
            m.accuracy = range_accuracy(b.int(4)?);
            m.rates[1] = b.angle(14, -43)?;
            m.issue = b.int(5)?;
            clock_time = b.unsigned(17)? * 8.0;
            m.clock = b.polynomial([(11, -66), (22, -50), (24, -33)])?;
            clock_issue = b.int(5)?;
            time = b.elements(BEIDOU, &mut m)?;
            for d in &mut m.delays { *d = b.signed(10)? * 0.1 * 1.0e-9; }
            m.health = b.unsigned(1)?;
        }
        _ => {
            m.prn = b.int(6)?;
            week = b.int(12)?;
            m.issue = b.int(10)?;
            m.accuracy = galileo_accuracy(b.int(8)?);
            m.rates[1] = b.angle(14, -43)?;
            clock_time = b.unsigned(14)? * 60.0;
            m.clock = b.polynomial([(6, -59), (21, -46), (31, -34)])?;
            time = b.elements(GALILEO, &mut m)?;
            m.delays[0] = b.scaled((10, -32))?;
            if number == 1045 { (m.health, invalid) = (b.unsigned(2)?, b.int(1)?); } else {
                m.delays[1] = b.scaled((10, -32))?;
                // bits 7 and 8 for the health of E5b, 6 for its data, 1 and 2 for the health of E1b, 0 for its data
                let [e5b, e5b_data, e1b, e1b_data] = [b.int(2)?, b.int(1)?, b.int(2)?, b.int(1)?];
                m.health = (e5b << 7 | e5b_data << 6 | e1b << 1 | e1b_data) as f64;
            }
        }
    }
    let date = |week, seconds| GnssDate::new(week, seconds, calendar, rollover).map_err(|_| Failure::Week);
    m.toc = date(week, clock_time)?;
    // the week is found for the time as sent, which may be longer than a week
    m.toe = date(date(week, time)?.week as i32, limited(time, 0.0, WEEK))?;
    Ok(Ephemeris { broadcast: m, clock_issue, l2_codes, l2p_flag, fit_interval, invalid })
}

fn glonass(b: &mut Bits, utc: &Utc) -> Result<Glonass, Failure> {
    let (prn, channel, health) = (b.int(6)?, b.int(5)? - 7, b.unsigned(1)?);
    let (health_available, p1) = (b.flag()?, [0, 1800, 2700, 3600][b.int(2)? as usize]);
    let tk = b.unsigned(5)? * 3600.0 + b.unsigned(6)? * 60.0 + b.unsigned(1)? * 30.0;
    let (bn, p2, time) = (b.int(1)?, b.int(1)?, b.unsigned(7)? * 15.0 * 60.0);
    let mut state = [[0.0; 3]; 3];
    for k in 0..3 { for (row, n, power) in [(1, 24, -20), (0, 27, -11), (2, 5, -30)] { state[row][k] = b.with_sign(n, power)? * 1000.0; } }
    let (p3, drift, p, ln3, tau) = (4 + b.int(1)?, b.with_sign(11, -40)?, b.int(2)?, b.int(1)?, b.with_sign(22, -30)?);
    let (delta_tau, en, p4, ft) = (b.with_sign(5, -30)?, b.int(5)?, b.int(1)?, b.int(4)?);
    let (nt, m, additional, na) = (b.int(11)?, b.int(2)?, b.flag()?, b.int(11)?);
    let (tau_c, n4, tau_gps, ln5) = (b.with_sign(32, -31)?, b.int(5)?, b.with_sign(22, -31)?, b.int(1)?);
    let first = Date { year: 1996, month: 1, day: 1 }.j2000_day();
    let date = Date::from_j2000_day(first + 1461 * (n4 - 1) + nt - 1);
    let minutes = time as i32 / 60;
    // also the end of a day
    let date = if minutes <= 1440 {
        Scale::Utc(utc).to_epoch_from(&DateTime { date, hour: minutes / 60, minute: minutes % 60, second: TimeOffset::ZERO }, 180)
    } else { Epoch(TimeOffset::NAN) };
    let state = StateMessage { prn, channel, date, time, state, clock: [-tau, drift], health };
    Ok(Glonass { state, health_available, p1, tk, bn, p2, p3, p, ln: [ln3, ln5], delta_tau, en, p4, ft, accuracy: GLONASS_ACCURACY[ft as usize], nt, m, additional, na, tau_c, n4, tau_gps })
}

/// Signals by number, two letters for each from 1 to 32.
fn signals(system: u8) -> &'static [u8; 64] {
    match system {
        b'G' => b"--1C1P1W------2C2P2W--------2S2L2X--------5I5Q5X----------1S1L1X",
        b'R' => b"--1C1P--------2C2P----------------------------------------------",
        b'E' => b"--1C1A1B1X1Z--6C6A6B6X6Z--7I7Q7X--8I8Q8X--5I5Q5X----------------",
        b'S' => b"--1C--------------------------------------5I5Q5X----------------",
        b'J' => b"--1C------------6S6L6X------2S2L2X--------5I5Q5X----------1S1L1X",
        _ => b"--2I2Q2X------6I6Q6X------7I7Q7X--------------------------------",
    }
}

fn observations(b: &mut Bits, number: i32) -> Result<Observations, Failure> {
    // the first number of a satellite, and how many there are
    let (system, shift, count) = match number { 1077 => (b'G', 0, 63), 1087 => (b'R', 0, 24), 1097 => (b'E', 0, 52), 1107 => (b'S', 119, 39), 1117 => (b'J', 192, 10), _ => (b'C', 0, 64) };
    let station = b.int(12)?;
    let day = if number == 1087 { b.int(3)? } else { 0 };
    let time = b.unsigned(if number == 1087 { 27 } else { 30 })? * 1.0e-3;
    let (more_follow, issue) = (b.flag()?, b.int(3)?);
    b.take(7)?;
    let (clock_steering, external_clock, divergence_free, smoothing) = (b.int(2)?, b.int(2)?, b.flag()?, b.int(3)?);
    let (satellites, kinds) = (b.take(64)?, b.take(32)?);
    let pairs = satellites.count_ones() * kinds.count_ones();
    let mask = b.take(pairs)?;
    let ids: Vec<i16> = (1..=64).filter(|id| satellites >> (64 - id) & 1 == 1).map(|id| if id <= count { shift + id } else { -1 }).collect();
    let numbers: Vec<usize> = (0..32).filter(|id| kinds >> (31 - id) & 1 == 1).collect();
    let mut each = |n: usize, read: &mut dyn FnMut(&mut Bits) -> Result<f64, Failure>| (0..n).map(|_| read(b)).collect::<Result<Vec<f64>, _>>();
    let n = ids.len();
    let rough = [each(n, &mut |b| Ok(b.unsigned(8)? * 1.0e-3))?, each(n, &mut |b| Ok(b.unsigned(4)? - if number == 1087 { 7.0 } else { 0.0 }))?,
        each(n, &mut |b| Ok(scalb(b.unsigned(10)?, -10) * 1.0e-3))?, each(n, &mut |b| b.signed(14))?];
    let n = mask.count_ones() as usize;
    let fine = [each(n, &mut |b| Ok(b.scaled((20, -29))? * 1.0e-3))?, each(n, &mut |b| Ok(b.scaled((24, -31))? * 1.0e-3))?, each(n, &mut |b| b.unsigned(10))?,
        each(n, &mut |b| b.unsigned(1))?, each(n, &mut |b| Ok(scalb(b.unsigned(10)?, -4)))?, each(n, &mut |b| Ok(b.signed(15)? * 0.0001))?];
    let mut cells = Vec::with_capacity(n);
    for (i, &prn) in ids.iter().enumerate() {
        let of = ids.iter().rposition(|&other| other == prn).unwrap_or(i);
        for (j, &kind) in numbers.iter().enumerate() {
            if mask >> (pairs as usize - 1 - (i * numbers.len() + j)) & 1 == 0 { continue; }
            let (c, signal) = (cells.len(), [signals(system)[2 * kind], signals(system)[2 * kind + 1]]);
            cells.push(Cell { satellite: SatId { system, prn }, signal: (signal[0] != b'-').then_some(signal), rough: [rough[0][of], rough[2][of], rough[3][of]],
                extended: rough[1][of] as i32, fine: [fine[0][c], fine[1][c], fine[5][c]], lock: fine[2][c] as i32, half_cycle: fine[3][c] != 0.0, strength: fine[4][c] });
        }
    }
    Ok(Observations { system, station, day, time, more_follow, issue, clock_steering, external_clock, divergence_free, smoothing, masks: [satellites, kinds, mask], cells })
}

impl Correction {
    fn new(satellite: SatId) -> Self {
        Self { satellite, issue: 0, orbit: [NAN; 6], clock: [NAN; 3], fast_clock: NAN, accuracy_index: 0, bias_count: 0, codes: BTreeMap::new(), phases: BTreeMap::new(), yaw: [NAN; 2] }
    }
}

fn corrections(b: &mut Bits, number: i32) -> Result<Corrections, Failure> {
    let (system, time, id, issue) = match number { ..=1060 => (b'G', 20, 6, 8), ..=1066 => (b'R', 17, 5, 8), _ => (b'E', 20, 6, 10) };
    let (orbit, clock) = (!matches!(number, 1058 | 1064 | 1241), !matches!(number, 1057 | 1063 | 1240));
    let mut h = Header { time: b.unsigned(time)?, interval: INTERVALS[b.int(4)? as usize], more_follow: b.int(1)?, ..Header::default() };
    if orbit { h.datum = b.int(1)?; }
    (h.issue, h.provider, h.solution) = (b.int(4)?, b.int(16)?, b.int(4)?);
    let satellites = (0..b.take(6)?).map(|_| {
        let mut c = Correction::new(SatId { system, prn: b.int(id)? as i16 });
        if orbit { (c.issue, c.orbit) = (b.int(issue)?, b.orbit()?); }
        if clock { c.clock = b.clock()?; }
        Ok(c)
    }).collect::<Result<_, _>>()?;
    Ok(Corrections { header: h, consistent: [false; 2], satellites })
}

fn igs_header(b: &mut Bits) -> Result<Header, Failure> {
    Ok(Header { time: b.unsigned(20)?, interval: INTERVALS[b.int(4)? as usize], more_follow: b.int(1)?, issue: b.int(4)?, provider: b.int(16)?, solution: b.int(4)?, datum: 0 })
}

fn igs_corrections(b: &mut Bits, number: i32) -> Result<Corrections, Failure> {
    let (kind, (system, shift)) = (number % 20, [(b'G', 0), (b'R', 0), (b'E', 0), (b'J', 192), (b'C', 0), (b'S', 119)][number as usize / 20 - 1]);
    let mut header = igs_header(b)?;
    if kind == 1 || kind == 3 { header.datum = b.int(1)?; }
    let consistent = if kind == 6 { [b.flag()?, b.flag()?] } else { [false; 2] };
    let satellites = (0..b.take(6)?).map(|_| {
        let mut c = Correction::new(SatId { system, prn: b.int(6)? as i16 + shift });
        match kind {
            1 => (c.issue, c.orbit) = (b.int(8)?, b.orbit()?),
            2 => c.clock = b.clock()?,
            3 => (c.issue, c.orbit, c.clock) = (b.int(8)?, b.orbit()?, b.clock()?),
            4 => c.fast_clock = b.millimetres(22, 0.1)?,
            5 => {
                c.bias_count = b.int(5)?;
                for _ in 0..c.bias_count { c.codes.insert(b.int(5)?, b.signed(14)? * 0.01); }
            }
            6 => {
                c.bias_count = b.int(5)?;
                c.yaw = [b.unsigned(9)? / 256.0 * PI, b.signed(8)? / 8192.0 * PI];
                for _ in 0..c.bias_count {
                    let signal = b.int(5)?;
                    c.phases.insert(signal, PhaseBias { integer: b.flag()?, wide_lane: b.int(2)?, discontinuities: b.int(4)?, bias: b.signed(20)? * 0.0001 });
                }
            }
            _ => c.accuracy_index = b.int(6)?,
        }
        Ok(c)
    }).collect::<Result<_, _>>()?;
    Ok(Corrections { header, consistent, satellites })
}

fn ionosphere(b: &mut Bits) -> Result<Ionosphere, Failure> {
    let (header, quality) = (igs_header(b)?, b.unsigned(9)? * 0.05);
    let layers = (0..=b.take(2)?).map(|_| {
        let (height, degree, order) = (b.unsigned(8)? * 10.0 * 1000.0, b.int(4)? as usize + 1, b.int(4)? as usize + 1);
        let mut terms = |first| {
            let mut t = vec![vec![0.0; order + 1]; degree + 1];
            for m in first..=order { for row in t.iter_mut().skip(m) { row[m] = b.signed(16)? * 0.005; } }
            Ok(t)
        };
        Ok(Layer { height, degree, order, cos: terms(0)?, sin: terms(1)? })
    }).collect::<Result<_, _>>()?;
    Ok(Ionosphere { header, quality, layers })
}
