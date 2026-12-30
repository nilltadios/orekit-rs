//! Manoeuvres and attitudes. An attitude is given by a number: 0 constant, 1 towards the point of the ellipsoid right
//! below, 2 towards the Earth's centre, 3 and up for the local axes of `AXES`. A rotation is the constant
//! attitude, or what follows the local axes. Axes that do not turn have 64 more. A manoeuvre with -1 follows the laws of `ffi::guidance`.
use super::events::Watched;
use super::frames::text;
use super::partials::Derivatives;
use super::{propagate_batch, Context, Job, Settings};
use super::tree::Place;
use crate::attitude::Attitude;
use crate::lof::{Axes, Lof};

/// Added to the numbers of axes that do not turn.
const INERTIAL: i32 = 64;
const AXES: [Axes; 8] = [Axes::Tnw, Axes::Qsw, Axes::LvlhCcsds, Axes::Vnc, Axes::Eqw, Axes::Ntw, Axes::Enu, Axes::Ned];
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::propagation::{attitude_in, Burn, Cost, Impulse, Maneuvers, Trigger, Watch};
use crate::time::Epoch;
use super::slice;

/// The attitude that laws give to the satellite, which only manoeuvres can have.
const SATELLITE: i32 = -1;

pub(super) fn attitude(id: i32, q: &[f64; 4], ellipsoid: Ellipsoid) -> Option<Attitude> {
    let q = Rotation::new(q[0], q[1], q[2], q[3]);
    Some(match id {
        0 => Attitude::Fixed(q),
        1 => Attitude::Nadir(ellipsoid),
        2 => Attitude::Centre(ellipsoid),
        _ => Attitude::Local(Lof { axes: *AXES.get(usize::try_from(id % INERTIAL).ok()?.checked_sub(3)?)?, inertial: id >= INERTIAL }, q),
    })
}

/// One manoeuvre of the satellite with number `satellite`.
#[repr(C)]
pub struct Maneuver {
    satellite: usize,
    /// Start of a burn and its duration (s), or when an impulse occurs. Instead of the duration, an impulse of kind 4 has the number of its detector.
    date: Epoch, duration: f64,
    /// Direction of thrust in the satellite frame, for burns.
    vector: Vector3,
    /// In N, for burns.
    thrust: f64,
    isp: f64,
    rotation: [f64; 4],
    /// Longest interval between checks and accuracy (s), for impulses at nodes and apsides.
    max_check: f64, threshold: f64,
    max_calls: u32,
    /// 0 for a burn, or an impulse at a date (1), at nodes (2), at apsides (3) or where a detector would stop the propagation (4).
    kind: i32,
    /// 0 all crossings, 1 ascending nodes or closest points, 2 the others.
    crossing: i32,
    attitude: i32,
    /// See `Cost::ALL`.
    cost: i32,
    /// Not 0 if a burn or an impulse takes the attitude of the satellite itself, which has to be the same law.
    own: i32,
    /// What an impulse is to do.
    aim: super::aims::Row,
    /// The name of a burn, or null.
    name: *const u8, length: usize,
}

/// The same as `orekit_rs_propagate`, with `count` manoeuvres. Returns -2 if one of them is not understood.
/// # Safety
/// As for `orekit_rs_propagate`; `maneuvers` must point to `count` manoeuvres.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_maneuvers(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, count: usize, maneuvers: *const Maneuver) -> i64 {
    unsafe { propagate_maneuvers(ctx, set, n, jobs, dates, epochs, out, calls, count, maneuvers, None, None) }
}

#[allow(clippy::too_many_arguments)]
pub(super) unsafe fn propagate_maneuvers(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, count: usize, maneuvers: *const Maneuver, derivatives: Option<Derivatives>, watch: Option<&Watched>) -> i64 {
    let maneuvers = if count == 0 { &[] } else { unsafe { slice::from_raw_parts(maneuvers, count) } };
    let Some(all) = collect(ctx, set, n, maneuvers) else { return -2 };
    unsafe { propagate_batch(ctx, set, n, jobs, dates, epochs, out, calls, &all, derivatives, watch) }
}

/// The manoeuvres of each of `n` satellites, or nothing if there are none at all; `None` if one is not understood.
pub(super) fn collect<'a>(ctx: &'a Context, set: &Settings, n: usize, maneuvers: &[Maneuver]) -> Option<Vec<Maneuvers<'a>>> {
    if maneuvers.is_empty() { return Some(Vec::new()); }
    let mut all = vec![Maneuvers { burns: Vec::new(), names: Vec::new(), impulses: Vec::new(), earth: &ctx.earth }; n];
    let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
    for m in maneuvers { add(&mut all, m, ellipsoid)?; }
    Some(all)
}

fn add(all: &mut [Maneuvers], m: &Maneuver, ellipsoid: Ellipsoid) -> Option<()> {
    let attitude = if m.attitude == SATELLITE { None } else { Some(attitude(m.attitude, &m.rotation, ellipsoid)?) };
    let cost = *Cost::ALL.get(usize::try_from(m.cost).ok()?)?;
    let satellite = all.get_mut(m.satellite)?;
    let watch = Watch { max_check: m.max_check, threshold: m.threshold, max_calls: m.max_calls,
        increasing: match m.crossing { 0 => None, 1 => Some(true), 2 => Some(false), _ => return None } };
    let trigger = match m.kind {
        0 => {
            satellite.names.push((!m.name.is_null()).then(|| unsafe { text(m.name, m.length) }.into_owned()));
            satellite.burns.push(Burn::new(m.date, m.duration, m.thrust, m.isp, m.vector, cost, attitude).in_own_attitude(m.own != 0));
            return Some(());
        }
        1 => Trigger::Date(m.date),
        2 => Trigger::Node(watch),
        3 => Trigger::Apside(watch),
        4 => Trigger::Detector(m.duration as usize),
        _ => return None,
    };
    satellite.impulses.push(Impulse { trigger, aim: super::aims::aim(&m.aim)?, isp: m.isp, cost, attitude, own: m.own != 0 });
    Some(())
}

/// Attitudes (q0 to q3) for `n` states in GCRF or, if `place` is not null, in its frame. Returns 1 for an unknown attitude, and 2 for one that does not fit
/// there. If `with_rate` is not 0, they are rounded as Orekit does when it computes the rate too.
/// # Safety
/// `rotation` must point to 4 doubles, `epochs` to `n` dates, `states` to `6n` doubles and `out` to `4n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_attitude(ctx: &Context, place: Option<&Place>, with_rate: i32, id: i32, rotation: *const [f64; 4], radius: f64, flattening: f64, n: usize,
    epochs: *const Epoch, states: *const [f64; 6], out: *mut Rotation) -> i32 {
    let Some(attitude) = attitude(id, unsafe { &*rotation }, Ellipsoid { radius, flattening }) else { return 1 };
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let seen = place.map(Place::seen);
    if seen.is_some_and(|seen| if with_rate != 0 { !seen.fits_with_rate(&attitude) } else { !seen.fits(&attitude) }) { return 2; }
    for ((&d, s), o) in epochs.iter().zip(states).zip(out) {
        *o = attitude_in(seen.as_ref(), &attitude, with_rate != 0, d, [Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5])], &ctx.earth);
    }
    0
}
