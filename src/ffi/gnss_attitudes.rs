//! Attitudes of navigation satellites.
use super::frames::text;
use crate::attitude::State;
use crate::bodies::{Body, Ephemeris, Moment};
use crate::gnss::attitude::{Block, Steering};
use crate::math::Vector3;
use crate::measurements::{Clock, Satellite};
use crate::time::Epoch;
use std::slice;

/// A model by number, in the order of `Block`, with its yaw rate (rad/s) and bias (rad).
#[repr(C)]
pub struct Law { kind: i32, rate: f64, bias: f64 }

impl Law {
    fn block(&self) -> Option<Block> {
        let Self { rate, bias, .. } = *self;
        Some(match self.kind {
            0 => Block::Generic, 1 => Block::GpsIIA { rate, bias }, 2 => Block::GpsIIF { rate, bias }, 3 => Block::GpsIIR { rate },
            4 => Block::Glonass { rate }, 5 => Block::Galileo { rate }, 6 => Block::BeidouGeo, 7 => Block::BeidouMeo,
            _ => return None,
        })
    }
}

/// The usual model for a type of satellite as named in antenna files. Returns 1 if there is none.
/// # Safety
/// `name` must point to `len` bytes, and `out` to a law.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_attitude_law(name: *const u8, len: usize, prn: i32, out: *mut Law) -> i32 {
    let (kind, rate, bias) = match Block::from_name(&unsafe { text(name, len) }, usize::try_from(prn).unwrap_or(0)) {
        Some(Block::Generic) => (0, 0.0, 0.0),
        Some(Block::GpsIIA { rate, bias }) => (1, rate, bias),
        Some(Block::GpsIIF { rate, bias }) => (2, rate, bias),
        Some(Block::GpsIIR { rate }) => (3, rate, 0.0),
        Some(Block::Glonass { rate }) => (4, rate, 0.0),
        Some(Block::Galileo { rate }) => (5, rate, 0.0),
        Some(Block::BeidouGeo) => (6, 0.0, 0.0),
        Some(Block::BeidouMeo) => (7, 0.0, 0.0),
        None => return 1,
    };
    unsafe { out.write(Law { kind, rate, bias }) };
    0
}

/// A state in GCRF, whose acceleration may be zero if there are no forces but the central attraction.
#[repr(C)]
pub struct Orbit { date: Epoch, state: [Vector3; 3] }

/// Attitudes of one satellite relative to GCRF (q0 to q3, rate, acceleration) at `n` dates, in this order; what is known of its turns
/// is kept from one to the next. Around each date the satellite moves on the orbit given with it. Not a number where there is no
/// attitude. Returns 1 for an unknown law.
/// # Safety
/// `dates`, `orbits` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_attitudes(ephemeris: &Ephemeris, law: &Law, mu: f64, n: usize, dates: *const Epoch, orbits: *const Orbit, out: *mut [f64; 10]) -> i32 {
    let (dates, orbits, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(orbits, n), slice::from_raw_parts_mut(out, n)) };
    let Some(block) = law.block() else { return 1 };
    let mut steering = Steering::new(block);
    let sun = |date| {
        let [position, velocity, acceleration] = ephemeris.motion(Body::Sun, Moment::new(date));
        position.x.is_finite().then_some(State { position, velocity, acceleration })
    };
    for ((&date, orbit), out) in dates.iter().zip(orbits).zip(out) {
        let [position, velocity, acceleration] = orbit.state;
        let start = Satellite { date: orbit.date, position, velocity, acceleration, mu, clock: Clock::PERFECT, elements: None };
        let satellite = |date: Epoch| {
            let Satellite { position: p, velocity, acceleration, .. } = start.after(date.since(orbit.date))?;
            let r2 = p.norm_sq();
            Some(State { position: p, velocity, acceleration: if acceleration.norm_sq() == 0.0 { p.scale(-mu / (r2 * r2.sqrt())) } else { acceleration } })
        };
        *out = steering.attitude(date, &satellite, &sun).map_or([f64::NAN; 10], |m| m.to_array());
    }
    0
}
