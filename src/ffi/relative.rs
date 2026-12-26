//! Motion close to a target for the C interface. `theory` is 0 for Clohessy-Wiltshire (axes QSW) and 1 for Yamanaka-Ankersen (axes LVLH_CCSDS); other
//! axes are given by the number of `AXES`, plus 16 for those taken as not rotating. States that do not exist are NaN.
use super::environment::fill;
use crate::lof::{Axes, Lof};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements};
use crate::relative::{coelliptic, football, in_frame, inertial_impulse, linear, maneuvers, rendezvous, Chaser, Circle, Orbit, State, Target, TearDrop, Theory};
use crate::time::Epoch;
use std::slice;

const AXES: [Axes; 10] = [Axes::Tnw, Axes::Qsw, Axes::Lvlh, Axes::LvlhCcsds, Axes::Vvlh, Axes::Vnc, Axes::Eqw, Axes::Ntw, Axes::Enu, Axes::Ned];
fn lof(id: i32) -> Option<Lof> { Some(Lof { axes: *AXES.get(usize::try_from(id & 15).ok()?)?, inertial: id >= 16 }) }
fn theory(id: i32) -> Theory { if id == 0 { Theory::ClohessyWiltshire } else { Theory::YamanakaAnkersen } }

/// An orbit at a date: `set` is 0 for a position and velocity, 1 for Keplerian, 2 for circular and 3 for equinoctial elements, with an angle that is 0 mean, 1 eccentric or 2 true.
#[repr(C)]
pub struct TargetIn { date: Epoch, mu: f64, elements: [f64; 6], set: i32, kind: i32 }
impl TargetIn { fn get(&self) -> Option<Target> { Target::new(self.date, self.mu, self.set, Anomaly::from_id(self.kind)?, self.elements) } }

type Coordinates = [Vector3; 2];
const NONE: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);

/// Where a chaser is and what its theory needs of the target: the mean motion or true anomaly.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ChaserIn { start: State, target: f64, open: f64 }
impl ChaserIn {
    pub(super) fn get(&self, id: i32) -> Chaser { Chaser { theory: theory(id), start: self.start, target: self.target, open: self.open } }
    pub(super) fn of(c: Chaser) -> Self { Self { start: c.start, target: c.target, open: c.open } }
}

/// Describes a chaser that starts in the axes of the theory, or in the inertial frame of the target if `inertial` is 1. Returns 1 if the orbit of the target does not exist.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_chaser(id: i32, target: &TargetIn, start: &State, inertial: i32, out: &mut ChaserIn) -> i32 {
    let make = || { let t = target.get()?; if inertial == 1 { Chaser::from_inertial(theory(id), &t, *start) } else { Some(Chaser::new(theory(id), &t, *start)) } };
    let Some(chaser) = make() else { return 1 };
    *out = ChaserIn::of(chaser);
    0
}

/// The chaser at the date of each target: position and velocity in the axes of the theory, then in the inertial frame of the target.
/// # Safety
/// `targets` must point to `n` orbits and `out` to `n` times 12 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_chaser_states(id: i32, chaser: &ChaserIn, n: usize, targets: *const TargetIn, out: *mut [Vector3; 4], threads: i32) {
    let (targets, chaser) = (unsafe { slice::from_raw_parts(targets, n) }, chaser.get(id));
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| {
        let Some(t) = targets[i].get() else { return [NONE; 4] };
        let local = chaser.at(&t);
        let inertial = chaser.to_inertial(&t, local);
        [local.0, local.1, inertial.0, inertial.1]
    });
}

/// Changes the velocity of the chaser at the date of the target, in the axes of the theory. Returns 1 if the orbit of the target does not exist or the impulse fails.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_chaser_impulse(id: i32, chaser: &mut ChaserIn, target: &TargetIn, impulse: &Vector3) -> i32 {
    let Some(t) = target.get() else { return 1 };
    let Some(next) = chaser.get(id).after_impulse(&t, *impulse) else { return 1 };
    *chaser = ChaserIn::of(next);
    0
}

/// Velocities at the start and end of `n` ways between two places given in `axes`; the velocities are in the axes of the theory. Returns 1 for a bad target or axes.
/// # Safety
/// `ends` must point to `n` pairs of states and `out` to `n` times 6 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_rendezvous(id: i32, target: &TargetIn, axes: i32, n: usize, ends: *const [State; 2], out: *mut Coordinates, threads: i32) -> i32 {
    let (Some(t), Some(axes)) = (target.get(), lof(axes)) else { return 1 };
    let ends = unsafe { slice::from_raw_parts(ends, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| rendezvous(theory(id), &t, axes, ends[i]).unwrap_or([NONE; 2]));
    0
}

/// Impulses at the first `n - 1` of `n` waypoints, in the axes of the theory and in the inertial frame of the target. `axes` are those of the waypoints and of the velocity
/// at the start. Returns 1 if there is no way.
/// # Safety
/// `waypoints` must point to `n` states and `out` to `n - 1` times 6 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_relative_maneuvers(id: i32, target: &TargetIn, axes: &[i32; 2], velocity: &Vector3, n: usize, waypoints: *const State, out: *mut Coordinates) -> i32 {
    let waypoints = unsafe { slice::from_raw_parts(waypoints, n) };
    let run = || {
        let t = target.get()?;
        let impulses = maneuvers(theory(id), &t, waypoints, lof(axes[0])?, *velocity, lof(axes[1])?)?;
        impulses.into_iter().zip(waypoints).map(|(dv, w)| Some([dv, inertial_impulse(theory(id).frame(), &t.at(w.date)?, dv)])).collect::<Option<Vec<_>>>()
    };
    let Some(all) = run() else { return 1 };
    unsafe { slice::from_raw_parts_mut(out, all.len()) }.copy_from_slice(&all);
    0
}

/// Writes waypoints if there are as many as expected. Returns 1 otherwise.
/// # Safety
/// `out` must point to `n` states.
unsafe fn write(waypoints: Option<Vec<State>>, n: usize, out: *mut State) -> i32 {
    let Some(w) = waypoints.filter(|w| w.len() == n) else { return 1 };
    unsafe { slice::from_raw_parts_mut(out, n) }.copy_from_slice(&w);
    0
}

/// `n` waypoints around a circle: `n - 1` is `points` times `revolutions`. `numbers` are the centre, radius, inclination, node, time of a revolution and first angle.
/// # Safety
/// `out` must point to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_circular_motion(date: &Epoch, numbers: &[f64; 8], points: u32, revolutions: u32, retrograde: i32, n: usize, out: *mut State) -> i32 {
    let &[x, y, z, radius, inclination, node, period, start] = numbers;
    if radius <= 0.0 || period <= 0.0 || points < 1 || revolutions < 1 { return 1; }
    let circle = Circle { center: Vector3::new(x, y, z), radius, inclination, node, period, start, points, revolutions, retrograde: retrograde == 1 };
    unsafe { write(Some(circle.waypoints(*date)), n, out) }
}

/// `n` waypoints on a line, at least 2, the ends of which are given; `count` is `n`, or 1 for the ends alone.
/// # Safety
/// `out` must point to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_linear_motion(ends: &[State; 2], count: usize, n: usize, out: *mut State) -> i32 {
    if count < 1 { return 1; }
    unsafe { write(Some(linear(ends[0], ends[1], count)), n, out) }
}

/// `count + 1` waypoints of drops. `numbers` are the mean motion of the target, where the chaser turns and where it is given an impulse (m along the radius) and the tolerance. Returns 1 if there is no such drop.
/// # Safety
/// `out` must point to `count + 1` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tear_drop(date: &Epoch, numbers: &[f64; 4], count: u32, iterations: u32, period: &mut f64, out: *mut State) -> i32 {
    let &[mean_motion, turn, maneuver, tolerance] = numbers;
    let drop = TearDrop { mean_motion, turn, maneuver, tolerance, count, iterations };
    let Some(p) = drop.period() else { return 1 };
    *period = p;
    unsafe { write(drop.waypoints(*date), count as usize + 1, out) }
}

/// Moves `n` states around the target from the first of `axes` to the second. Returns 1 for a bad target or axes.
/// # Safety
/// `states` must point to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_relative_axes(target: &TargetIn, axes: &[i32; 2], n: usize, states: *mut State) -> i32 {
    let states = unsafe { slice::from_raw_parts_mut(states, n) };
    let (Some(t), Some(from), Some(to)) = (target.get(), lof(axes[0]), lof(axes[1])) else { return 1 };
    if in_frame(from, to, &t, states).is_some() { 0 } else { 1 }
}

/// Orbits that stay close to the target. For `kind` 0, `numbers` are a distance behind it and an inclination, and `out` is the inertial position and velocity at `date`; for 1, half of the
/// height of the way around it, offsets across and along the orbit, drift per orbit and phase, and `out` are Keplerian elements with a true anomaly at the date of the target, which must
/// be given in Keplerian elements. Returns 1 if there is no such orbit.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_circumnavigation(kind: i32, target: &TargetIn, date: &Epoch, numbers: &[f64; 5], out: &mut [f64; 6]) -> i32 {
    let Some(t) = target.get() else { return 1 };
    *out = if kind == 0 {
        let Some((p, v)) = football(&t, *date, numbers[0], numbers[1]) else { return 1 };
        [p.x, p.y, p.z, v.x, v.y, v.z]
    } else {
        let Orbit::Keplerian(k) = t.orbit else { return 1 };
        let chaser = coelliptic(&k, *numbers);
        if chaser.refused() { return 1; }
        chaser.elements()
    };
    0
}
