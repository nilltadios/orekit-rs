//! Attitudes of navigation satellites.
use super::field_frames::epoch;
use super::field_spacecraft::{read, CHOICES, GIVEN};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::frames::text;
use super::tree::Growing;
use crate::errors::Error;
use crate::attitude::State;
use crate::bodies::{Body, Center, Ephemeris, Moment};
use crate::gnss::attitude::{field::Navigator, Block, Steering};
use crate::math::Vector3;
use crate::measurements::{Clock, Satellite};
use crate::propagation::field::{Celestial, FieldLaw};
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// A model by number, in the order of `Block`, with its yaw rate (rad/s) and bias (rad).
#[repr(C)]
pub struct Law { kind: i32, rate: f64, bias: f64 }

pub(super) fn block(kind: i32, rate: f64, bias: f64) -> Option<Block> {
    Some(match kind {
        0 => Block::Generic, 1 => Block::GpsIIA { rate, bias }, 2 => Block::GpsIIF { rate, bias }, 3 => Block::GpsIIR { rate },
        4 => Block::Glonass { rate }, 5 => Block::Galileo { rate }, 6 => Block::BeidouGeo, 7 => Block::BeidouMeo,
        _ => return None,
    })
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
    let Some(block) = block(law.kind, law.rate, law.bias) else { return 1 };
    let mut steering = Steering::new(block);
    let sun = |date| {
        let [position, velocity, acceleration] = ephemeris.motion(Body::Sun, Moment::new(date));
        if position.x.is_finite() { Ok(State { position, velocity, acceleration }) } else { Err(Error::refused("the ephemeris has no Sun at this date")) }
    };
    for ((&date, orbit), out) in dates.iter().zip(orbits).zip(out) {
        let [position, velocity, acceleration] = orbit.state;
        let start = Satellite { date: orbit.date, position, velocity, acceleration, mu, clock: Clock::PERFECT, elements: None };
        let satellite = |date: Epoch| {
            let Satellite { position: p, velocity, acceleration, .. } = start.after(date.since(orbit.date)).ok_or_else(|| Error::refused("the orbit gives no place at this date"))?;
            let r2 = p.norm_sq();
            Ok(State { position: p, velocity, acceleration: if acceleration.norm_sq() == 0.0 { p.scale(-mu / (r2 * r2.sqrt())) } else { acceleration } })
        };
        *out = steering.attitude(date, &satellite, &sun).map_or([f64::NAN; 10], |m| m.to_array());
    }
    0
}

/// Attitudes of one satellite with derivatives at `n` dates, in this order: for each its state, of which only the path counts, as for `orekit_rs_field_spacecraft`, the date and what it is shifted by after the
/// numbers of the state. `frames` are the inertial frame of the law, that in which the ephemeris gives the Sun, and that of the results, 10 numbers each, which are not numbers where there is no attitude.
/// # Safety
/// The arrays must have as many items as said.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_gnss_attitudes(tree: &Growing, ephemeris: &'static Ephemeris, kind: i32, law: &Law, frames: &[i32; 3], n: usize, x: *const f64, dates: *const [[i64; 2]; 3], choices: *const [i32; CHOICES], out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, ephemeris: &'static Ephemeris, law: &Law, frames: &[i32; 3], n: usize, x: *const f64, dates: *const [[i64; 2]; 3], choices: *const [i32; CHOICES], out: *mut f64) {
        let (given, results) = ((GIVEN + 1) * T::SIZE, 10 * T::SIZE);
        let (x, dates, choices) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n)) };
        let tree = field_tree::<T>(growing);
        let [inertial, sun, to] = frames.map(|f| growing.frames[f as usize]);
        let sun = Celestial { ephemeris, center: Center::Sun, frame: sun };
        let navigator = Navigator::<T>::new(block(law.kind, law.rate, law.bias).expect("a law"), inertial, &sun);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut x = Numbers(&x[i * given..][..given]);
            let [path, turned, date] = dates[i].map(epoch);
            let state = read::<T>(growing, &mut x, [path, turned], &choices[i]);
            let at = FieldEpoch::from(date).shifted_by(x.next());
            let mut r = Results(out);
            match state.and_then(|s| navigator.attitude(&tree, &s.path, &at, to).ok()) { Some(a) => r.turn(a.stamped.turn), None => r.nothing::<T>(10) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, ephemeris, law, frames, n, x, dates, choices, out)) }
}
