//! Motion without a central body for the C interface.
use super::bodies::{center, frame, FrameOf};
use super::control::{corrected, CorrectedRow, Correcting};
use super::maneuvers::{collect, Maneuver};
use super::three_body::{status, Constraint};
use super::tides::TideModels;
use super::events::{hand_over, EventRow, Grids, Watched, Watcher};
use super::{forces, Context, Job, Settings, Shared};
use crate::events::{Search, Watching};
use crate::math::Vector3;
use crate::propagation::{propagate_free_watching, propagate_free_watching_with_epoch, propagate_free_watching_with_partials, Arc, Failure, Forces, Free, Parameter, Patch, Plane, Pull, Shooting, State, Steps, Tangent};
use crate::time::Epoch;
use super::slice;
use std::sync::Mutex;

/// An acceleration: 0 the restricted three-body problem, with the mass ratio as `value`; 1 attraction of a body, 2 with its acceleration, 3 less that on the
/// origin of the frame, with its gravitational coefficient; 4 inertial forces, with the frame they refer to; 5 the same with the number `body` of a frame in the tree of the settings' place.
#[repr(C)]
pub struct PullOf { kind: i32, body: i32, value: f64, from: FrameOf }

/// How to move. `central` is the gravitational coefficient of the origin, or not a number for none. `tides` are those of the body to which the frame `tides_on` is fixed, or null. Attitudes of the manoeuvres,
/// all of satellite 0, are given in the frame `laws`. If the settings have a place, that has the frames of the motion and of the laws instead.
#[repr(C)]
pub struct FreeOf<'a> { frame: FrameOf, central: f64, stop: Option<&'a Plane>, count: usize, pulls: *const PullOf, tides: Option<&'a TideModels>, tides_on: FrameOf,
    laws: FrameOf, maneuver_count: usize, maneuvers: *const Maneuver }

// The bridge has the same number, in `RustFreeMotion.Motion`.
const _: () = assert!(size_of::<FreeOf>() == 248);

impl FreeOf<'_> {
    pub(super) unsafe fn maneuvers(&self) -> &[Maneuver] { if self.maneuver_count == 0 { &[] } else { unsafe { slice::from_raw_parts(self.maneuvers, self.maneuver_count) } } }
}

/// `None` if the settings have no ephemeris, or for anything unknown or that does not fit together.
pub(super) unsafe fn read<'a>(ctx: &'a Context, set: &'a Settings, free: &FreeOf<'a>, others: Forces<'a>) -> Option<Free<'a>> {
    let ephemeris = set.ephemeris?;
    let pulls = unsafe { slice::from_raw_parts(free.pulls, free.count) }.iter().map(|p| {
        let body = || center(p.body);
        Some(match p.kind {
            0 => Pull::Restricted { mu: p.value },
            1 => Pull::Absolute { body: body()?, gm: p.value },
            2 => Pull::Relative { body: body()?, gm: p.value },
            3 => Pull::Third { body: body()?, gm: p.value },
            4 => Pull::Inertial(frame(ephemeris, p.from)?),
            5 => Pull::InertialIn(set.place?.frame(p.body.into())?),
            _ => return None,
        })
    }).collect::<Option<Vec<_>>>()?;
    let central = Some(free.central).filter(|mu| !mu.is_nan());
    let mut read = match set.place {
        None => Free::new(ephemeris, frame(ephemeris, free.frame)?, pulls, others, central).ok()?,
        Some(place) => { let (tree, places) = place.parts(); Free::among(tree, places, pulls, others, central).ok()? }
    };
    read.stop = free.stop.copied();
    if let Some(tides) = free.tides { read.tides = Some((tides.with(&ctx.earth, Some(ephemeris)), frame(ephemeris, free.tides_on)?)); }
    if set.place.is_none() { read.set_laws(frame(ephemeris, free.laws)?).ok()?; }
    Some(read)
}

/// Follows the motion and writes what `orekit_rs_free_propagate` gives.
#[allow(clippy::too_many_arguments)]
fn follow<'a>(free: &'a Free<'a>, job: &Job, [min, max]: [f64; 2], mode: i32, parameters: &'a [Parameter], wanted: &[Epoch], out: &mut [f64], width: usize, watching: Option<&mut Watching<'a>>)
        -> Result<(), Failure> {
    let (sampled, last) = out.split_at_mut(width * wanted.len());
    let steps = Steps { min, max, absolute: job.absolute, relative: job.relative };
    let put = |out: &mut [f64], y: &State, t: Tangent| {
        out[..7].copy_from_slice(y);
        out[7..43].copy_from_slice(t.matrix().as_flattened());
        for (k, out) in out[43..].chunks_exact_mut(6).enumerate() { out.copy_from_slice(&t.column(k)); }
    };
    let (end, slope) = match mode {
        0 => {
            let end = propagate_free_watching(free, job.start, &job.state, job.end, &steps, wanted, |i, y| sampled[width * i..][..7].copy_from_slice(y), watching)?;
            last[8..15].copy_from_slice(&end.y);
            (end.t, end.slope)
        }
        1 => {
            let (tail, rest) = (&mut last[8..], &mut *sampled);
            let end = propagate_free_watching_with_partials(free, job.start, &job.state, parameters, job.end, &steps, wanted, |i, y, t| put(&mut rest[width * i..][..width], y, t), |y, t| put(tail, y, t), watching)?;
            (end.t, end.slope)
        }
        _ => {
            let end = propagate_free_watching_with_epoch(free, job.start, &job.state, job.end, &steps, wanted, |i, y| sampled[width * i..][..width].copy_from_slice(y), watching)?;
            last[8..].copy_from_slice(&end.y);
            (end.t, std::array::from_fn(|i| end.slope[i]))
        }
    };
    last[0] = end;
    last[1..8].copy_from_slice(&slope);
    Ok(())
}

/// Follows one spacecraft in a frame. The bodies of the settings attract as they do in propagations with an orbit, and `mu` is for relativity only. With `mode` 1, derivatives with
/// respect to the start and to `count` parameters (0 central attraction, 1 drag coefficient, 2 reflection coefficient, 3 and up the pulls, -1000 and down the thrust of the burns, and between them those
/// of the less common forces, as for `orekit_rs_propagate_partials`) follow each state, by rows and then as columns; with
/// `mode` 2 those with respect to the start and its date. `out` gets that for each date
/// that is reached, and then the time and the slope at the end before the state and derivatives there. Returns 0, 1 if the motion could not be followed, -1 for settings that do not fit, -4 for
/// less common forces that are not understood, -5 if Orekit's derivatives are not known here or -6 for detectors that cannot be used. Detectors in `watcher`, unless it is null, look for events as
/// for `orekit_rs_propagate_events`; `rows` and `found` get those, to be freed with `orekit_rs_events_free`.
/// # Safety
/// The pointers must point to as many items as the number before them says, `out` to `dates` times 7 numbers and the derivatives, and one more row that is 8 longer.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_free_propagate(ctx: &Context, set: &Settings, free: &FreeOf, job: &Job, mode: i32, count: usize, parameters: *const i32, dates: usize,
        epochs: *const Epoch, out: *mut f64, watcher: Option<&Watcher>, rows: &mut *mut EventRow, found: &mut i64) -> i32 {
    unsafe { orekit_rs_free_propagate_limited(ctx, set, free, job, mode, count, parameters, dates, epochs, out, watcher, rows, found, 0) }
}

/// A parameter by its number: those of the pulls come where burns are otherwise.
pub(super) fn parameter(p: i32) -> Option<Parameter> {
    Some(match p {
        0 => Parameter::CentralAttraction,
        1 => Parameter::DragCoefficient,
        2 => Parameter::ReflectionCoefficient,
        3..0x4000_0000 => Parameter::Pull(p as usize - 3),
        -1 => return None,
        ..=-1000 => Parameter::Thrust((-1000 - p) as usize),
        _ => super::partials::parameter(p)?,
    })
}

/// Like `orekit_rs_free_propagate`, with an optional limit on consecutive zeros of a detector.
/// # Safety
/// The same arguments and requirements as for `orekit_rs_free_propagate`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_free_propagate_limited(ctx: &Context, set: &Settings, free: &FreeOf, job: &Job, mode: i32, count: usize, parameters: *const i32, dates: usize,
        epochs: *const Epoch, out: *mut f64, watcher: Option<&Watcher>, rows: &mut *mut EventRow, found: &mut i64, zero_limit: usize) -> i32 {
    let codes = unsafe { slice::from_raw_parts(parameters, count) };
    let parameters: Option<Vec<Parameter>> = codes.iter().map(|&p| parameter(p)).collect();
    let Some(parameters) = parameters else { return -1 };
    let Some(more) = (unsafe { forces::read(ctx, set, 1) }) else { return -4 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job), &more) else { return -1 };
    let Some(maneuvers) = collect(ctx, set, 1, unsafe { free.maneuvers() }) else { return -1 };
    let Some(free) = (unsafe { read(ctx, set, free, shared.with(job, maneuvers.first(), more.first())) }) else { return -1 };
    let (exact, orbits): (Grids, _) = (None, watcher.map(|w| unsafe { w.others.orbits() }));
    // as for satellites with an orbit
    let quick = watcher.filter(|_| Search::quick(&ctx.earth, 100, job.end.since(job.start))).and_then(|_| super::events::grids(true, job.start.min(job.end), job.start.max(job.end)));
    let watched = match (watcher, &orbits) {
        (Some(watcher), Some(orbits)) => {
            let Some((detectors, scene)) = (unsafe { watcher.read_in(set.place, &ctx.earth, &exact, orbits) }) else { return -6 };
            let rough = quick.as_ref().map(|g| crate::events::Scene { grids: Some(g), ..scene });
            if !Watching::new(&scene, None, &detectors).is_ok_and(|mut w| free.allows(&mut w).is_ok()) { return -6; }
            Some(Watched { detectors, scene, rough, rows: Mutex::new(Vec::new()) })
        }
        _ => None,
    };
    let wanted = unsafe { slice::from_raw_parts(epochs, dates) };
    let width = 7 + match mode { 0 => 0, 1 => 36 + 6 * count, _ => 42 };
    let out = unsafe { slice::from_raw_parts_mut(out, width * dates + width + 8) };
    let mut run = |watching: Option<&mut _>| follow(&free, job, [set.min_step, set.max_step], mode, &parameters, wanted, out, width, watching);
    let outcome = match &watched { None => run(None), Some(watched) => watched.follow(0, job.start, |mut w| {
        if zero_limit != 0 && let Some(w) = &mut w { w.limit_zeros(zero_limit); }
        run(w)
    }) };
    if let Some(watched) = watched { *rows = hand_over(watched.rows.into_inner().unwrap(), found); }
    match outcome { Ok(()) => 0, Err(Failure::NoDerivatives) => -5, Err(_) => 1 }
}

/// Corrects the velocity at the start of the job so that it leads to `target`, in the frame of the motion: as `orekit_rs_lambert_correct`, with the settings and errors of `orekit_rs_free_propagate`.
/// # Safety
/// As for `orekit_rs_free_propagate`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_free_correct(ctx: &Context, set: &Settings, free: &FreeOf, job: &Job, target: &Vector3, how: &Correcting, watcher: Option<&Watcher>, out: &mut CorrectedRow) -> i32 {
    let Some(more) = (unsafe { forces::read(ctx, set, 1) }).filter(|all| all.iter().all(|o| o.plain().is_some())) else { return -4 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job), &more) else { return -1 };
    let Some(maneuvers) = collect(ctx, set, 1, unsafe { free.maneuvers() }) else { return -1 };
    let Some(free) = (unsafe { read(ctx, set, free, Forces { more: more.first().map(|o| &o.more), ..shared.forces(job, maneuvers.first()) }) }) else { return -1 };
    let (exact, orbits): (Grids, _) = (None, watcher.map(|w| unsafe { w.others.orbits() }));
    let watched = match (watcher, &orbits) {
        (Some(watcher), Some(orbits)) => match unsafe { watcher.read(&ctx.earth, &exact, orbits) } {
            Some((detectors, scene)) if Watching::new(&scene, None, &detectors).is_ok_and(|mut w| free.allows(&mut w).is_ok()) => Some((detectors, scene)),
            _ => return -6,
        },
        _ => None,
    };
    let mut watching = watched.as_ref().and_then(|(detectors, scene)| Watching::new(scene, None, detectors).ok());
    let [x, y, z, vx, vy, vz, mass] = job.state;
    let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
    let result = how.between([job.start, job.end], [Vector3::new(x, y, z), *target], mass).solve_free(&free, Vector3::new(vx, vy, vz), &steps, watching.as_mut());
    if let Err(Failure::NoDerivatives) = result { return -5; }
    *out = corrected(result);
    0
}

/// Moves `n + 1` patches until the `n` arcs between them join; each arc has its own settings, motion and job, as in `orekit_rs_free_propagate`.
/// Jobs give tolerances, areas and coefficients and the span for interpolation. States and dates come from the patches. `fixed` constraints keep a component as it
/// is, or the date if the component is -1; the others ask for a value. Returns 0, 1 if the motion could not be followed, 3 if the equations are singular, 4 if there are not enough variables, -1
/// for settings that do not fit, -4 for less common forces that are not understood or -5 if Orekit's derivatives are not known here.
/// # Safety
/// The pointers must point to as many items as the number before them says, `patches` to one more than `n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_free_shoot(ctx: &Context, n: usize, settings: *const Settings, motions: *const FreeOf, jobs: *const Job, patches: *mut Patch, fixed_count: usize,
        fixed: *const Constraint, wanted_count: usize, wanted: *const Constraint, units: &[f64; 2], tolerance: f64, iterations: i32) -> i32 {
    if n == 0 { return -1; }
    let (settings, motions, jobs) = unsafe { (slice::from_raw_parts(settings, n), slice::from_raw_parts(motions, n), slice::from_raw_parts(jobs, n)) };
    let (fixed, wanted) = unsafe { (slice::from_raw_parts(fixed, fixed_count), slice::from_raw_parts(wanted, wanted_count)) };
    if fixed.iter().any(|c| !c.fits(n, -1)) || wanted.iter().any(|c| !c.fits(n, 0)) { return -1; }
    let Some(more) = settings.iter().map(|set| unsafe { forces::read(ctx, set, 1) }).collect::<Option<Vec<_>>>() else { return -4 };
    let Some(maneuvers) = settings.iter().zip(motions).map(|(set, free)| collect(ctx, set, 1, unsafe { free.maneuvers() })).collect::<Option<Vec<_>>>() else { return -1 };
    let Some(shared) = settings.iter().zip(jobs).zip(&more).map(|((set, job), more)| Shared::new(ctx, set, slice::from_ref(job), more)).collect::<Option<Vec<_>>>() else { return -1 };
    let Some(motions) = (0..n).map(|i| {
        let others = Forces { more: more[i].first().map(|o| &o.more), ..shared[i].forces(&jobs[i], maneuvers[i].first()) };
        unsafe { read(ctx, &settings[i], &motions[i], others) }
    }).collect::<Option<Vec<_>>>() else { return -1 };
    let arcs: Vec<Arc> = motions.iter().zip(settings).zip(jobs).map(|((motion, set), job)| Arc {
        motion, steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative }
    }).collect();
    let dates: Vec<usize> = fixed.iter().filter(|c| c.component < 0).map(|c| c.patch as usize).collect();
    let fixed: Vec<_> = fixed.iter().filter(|c| c.component >= 0).map(|c| (c.patch as usize, c.component as usize)).collect();
    let wanted: Vec<_> = wanted.iter().map(|c| (c.patch as usize, c.component as usize, c.value)).collect();
    let shooting = Shooting { arcs: &arcs, fixed: &fixed, fixed_dates: &dates, wanted: &wanted, length: units[0], time: units[1], tolerance, iterations: iterations.max(0) as u32 };
    match shooting.correct(unsafe { slice::from_raw_parts_mut(patches, n + 1) }) { Err(crate::three_body::Error::Lost(Failure::NoDerivatives)) => -5, result => status(result) }
}
