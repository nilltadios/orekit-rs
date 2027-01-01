//! Chasers that are carried along a propagation of their target, for the C interface.
use super::events::{Grids, Watcher};
use super::flights::read_watches;
use super::maneuvers::{collect, Maneuver};
use super::relative::ChaserIn;
use super::{forces, Context, Job, Settings, Shared};
use crate::analytical::flight::Flight;
use crate::events::{fly, Watching};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::{propagate_watching, Failure, Forces, State, Steps, Variables};
use crate::relative::{Chaser, Escort, Target};
use crate::time::Epoch;
use crate::tle::ResonanceCursor;
use super::slice;

/// `count` chasers with the numbers of their theories, which are changed to how they move after the last impulse; and for each of them and then each of `dates` in the order of the propagation, where
/// to write position and velocity in the axes of its theory.
#[repr(C)]
pub struct Escorts { count: usize, theories: *const i32, chasers: *mut ChaserIn, dates: usize, epochs: *const Epoch, out: *mut [Vector3; 2] }

const NONE: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);

impl Escorts {
    unsafe fn chasers(&self) -> Vec<Chaser> {
        let (theories, chasers) = unsafe { (slice::from_raw_parts(self.theories, self.count), slice::from_raw_parts(self.chasers, self.count)) };
        theories.iter().zip(chasers).map(|(&id, c)| c.get(id)).collect()
    }
    unsafe fn epochs(&self) -> &[Epoch] { unsafe { slice::from_raw_parts(self.epochs, self.dates) } }

    /// Writes where the chasers are, given the target at each date.
    unsafe fn write(&self, escorts: &[Escort], targets: &[Option<Target>]) {
        let (chasers, out) = unsafe { (slice::from_raw_parts_mut(self.chasers, self.count), slice::from_raw_parts_mut(self.out, self.count * self.dates)) };
        for (chaser, escort) in chasers.iter_mut().zip(escorts) { *chaser = ChaserIn::of(*escort.last()); }
        for (rows, escort) in out.chunks_exact_mut(self.dates.max(1)).zip(escorts) {
            for (row, target) in rows.iter_mut().zip(targets) { *row = target.map_or([NONE; 2], |t| escort.on(t.date).at(&t).into()); }
        }
    }
}

/// Propagates one satellite numerically with chasers, whose impulses are those of `plan` with a chaser as their aim; the job gets the state at the end. Returns 0, 1 if the propagation fails, or for
/// what is not understood or cannot be used -1 for variables, -2 for manoeuvres, -3 for detectors and -4 for forces.
/// # Safety
/// As for `orekit_rs_propagate_events`, and the pointers in `escorts` must point to as many items as it says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_escort_numerical(ctx: &Context, set: &Settings, job: &mut Job, count: usize, plan: *const Maneuver, watcher: Option<&Watcher>, escorts: &Escorts) -> i32 {
    let Some(more) = (unsafe { forces::read(ctx, set, 1) }).filter(|all| all.iter().all(|o| o.plain().is_some())) else { return -4 };
    let (Some(variables), Some(shared)) = (Variables::from_ids(set.variables, set.angle), Shared::new(ctx, set, slice::from_ref(job), &more)) else { return -1 };
    let Some(maneuvers) = collect(ctx, set, 1, if count == 0 { &[] } else { unsafe { slice::from_raw_parts(plan, count) } }) else { return -2 };
    let (exact, orbits): (Grids, _) = (None, watcher.map(|w| unsafe { w.others.orbits() }));
    let watched = match (watcher, &orbits) {
        (Some(watcher), Some(orbits)) => match unsafe { watcher.read(&ctx.earth, &exact, orbits) } {
            Some((detectors, scene)) if Watching::new(&scene, None, &detectors).is_ok() => Some((detectors, scene)),
            _ => return -3,
        },
        _ => None,
    };
    let mut watching = watched.as_ref().and_then(|(detectors, scene)| Watching::new(scene, None, detectors).ok());
    let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
    let forces = Forces { more: more.first().map(|o| &o.more), ..shared.forces(job, maneuvers.first()) };
    let (epochs, chasers) = unsafe { (escorts.epochs(), escorts.chasers()) };
    let mut states: Vec<Option<State>> = vec![None; epochs.len()];
    let mut run = || {
        let y = variables.from_cartesian(&job.state, set.mu).ok().ok_or(Failure::Singular)?;
        let outcome = propagate_watching(&forces, variables, job.start, &y, job.end, &steps, epochs, |i, y| states[i] = Some(*y), watching.as_mut())?;
        let all = maneuvers.first().map_or_else(|| Some(chasers.iter().map(|&c| Escort::new(c, job.end >= job.start)).collect()),
            |m| Escort::numerical(&chasers, m, &outcome, variables, set.mu, job.start, job.end >= job.start));
        Ok::<_, Failure>((all.ok_or(Failure::Singular)?, variables.to_cartesian(&outcome.y, set.mu).ok().ok_or(Failure::Singular)?))
    };
    let Ok((all, end)) = run() else { return 1 };
    let target = |(y, &date): (&Option<State>, &Epoch)| { let [a, b, c, d, e, f, _] = (*y)?; Target::of(&Orbit::accept(variables, [a, b, c, d, e, f], [0.0; 6], set.mu), date) };
    let targets: Vec<_> = states.iter().zip(epochs).map(target).collect();
    unsafe { escorts.write(&all, &targets) };
    job.state = end;
    0
}

/// The same for the first of `flights`, a satellite on an analytical model, whose watches are as for `orekit_rs_flights_run`; it goes from `span[0]` to `span[1]`, and `end` gets the state there.
/// Returns 0, 1 if the propagation fails, or -1 for watches that are not understood.
/// # Safety
/// As above.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_escort_flight(ctx: &Context, flights: &mut Vec<Flight>, watcher: &Watcher, span: &[Epoch; 2], escorts: &Escorts, end: &mut State) -> i32 {
    let (orbits, exact) = (unsafe { watcher.others.orbits() }, None);
    let Some((code, scene)) = (unsafe { watcher.scene(&ctx.earth, &exact, &orbits) }) else { return -1 };
    let (Some((watches, _)), Some(flight)) = (read_watches(1, code, &scene), flights.first_mut()) else { return -1 };
    let [from, to] = *span;
    let Ok(flown) = fly(flight, &scene, None, &watches, Some(from), to, 0) else { return 1 };
    let chasers = unsafe { escorts.chasers() };
    let Some(all) = Escort::analytical(&chasers, &watches, &flown, to >= from) else { return 1 };
    let targets: Vec<_> = unsafe { escorts.epochs() }.iter().map(|&date| {
        // nothing after a stop
        let past = if to >= from { date > flown.end.date } else { date < flown.end.date };
        if past { return None; }
        let state = flight.at(date, &mut ResonanceCursor::default(), &|frame| frame.from_earth(&ctx.earth, date)).ok()?;
        Target::of(&state.orbit, date)
    }).collect();
    unsafe { escorts.write(&all, &targets) };
    *end = flown.end.row();
    0
}
