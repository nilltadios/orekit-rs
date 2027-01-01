//! Optimal low thrust and corrected Lambert transfers for the C interface. States hold position, velocity, mass and the seven adjoint variables of these.
use super::environment::fill;
use super::events::{Grids, Watcher};
use super::maneuvers::{collect, Maneuver};
use super::{forces, Context, Job, Settings, Shared};
use crate::bodies::{Body, Ephemeris};
use crate::control::{Corrected, Correction, Cost, Dynamics, Equations, Method, Oblateness, Shooting, Shot, State, Term};
use super::errors::{forget, keep, note, Notes};
use crate::errors::Error;
use crate::events::Watching;
use crate::frames::Frame;
use crate::math::Vector3;
use crate::propagation::{Forces, Steps, Variables};
use crate::time::Epoch;
use super::slice;
use std::sync::atomic::{AtomicI64, Ordering};

/// Forces, cost and integration.
#[repr(C)]
pub struct ControlIn<'a> {
    /// Null if no other bodies attract.
    ephemeris: Option<&'a Ephemeris>,
    mu: f64, j2: f64, radius: f64, flow: f64, thrust: f64, weight: f64, max_check: f64, threshold: f64, min_step: f64, max_step: f64,
    /// Attracting bodies, bit i for body i.
    bodies: i32,
    /// 0 for no oblateness, 1 for an axis along z of GCRF, 2 for the axis of the Earth.
    axis: i32,
    /// Number of the cost in the order of `Cost`.
    cost: i32,
    max_calls: u32, threads: i32,
}

struct Setup { bodies: Vec<(Body, f64)>, cost: Cost }

impl ControlIn<'_> {
    /// `None` for an unknown cost or a weight that is refused, whose error is kept.
    fn setup(&self) -> Option<Setup> {
        let (thrust, weight) = (self.thrust, self.weight);
        let cost = match self.cost {
            0 => Cost::Duration { thrust }, 1 => Cost::EnergyWithoutMass, 2 => Cost::Energy, 3 => Cost::BoundedEnergy { thrust }, 4 => Cost::Fuel { thrust },
            5 => Cost::QuadraticFuel { thrust, weight }, 6 => Cost::BarrierFuel { thrust, weight }, _ => return None,
        };
        cost.check().map_err(keep).ok()?;
        let bodies = self.ephemeris.map_or(Vec::new(), |e| Body::ALL.into_iter().filter(|&b| self.bodies >> b as i32 & 1 != 0).map(|b| (b, e.gm(b))).collect());
        Some(Setup { bodies, cost })
    }
    fn dynamics<'b>(&'b self, ctx: &'b Context, setup: &'b Setup) -> Dynamics<'b> {
        Dynamics { mu: self.mu, bodies: self.ephemeris.map(|e| (e, setup.bodies.as_slice())),
            oblateness: (self.axis != 0).then_some(Oblateness { j2: self.j2, radius: self.radius, earth: (self.axis == 2).then_some(&ctx.earth) }),
            cost: setup.cost, flow: self.flow, detection: (self.max_check, self.threshold, self.max_calls) }
    }
    fn steps(&self, job: &ControlJob) -> Steps<7> { Steps { min: self.min_step, max: self.max_step, absolute: job.absolute, relative: job.relative } }
}

#[repr(C)]
pub struct ControlJob { start: Epoch, end: Epoch, state: State, absolute: [f64; 7], relative: [f64; 7] }

/// For `n` states: the rates of change of all variables, the Hamiltonian, the rate of change of the cost, and the functions whose sign changes with the control (NaN if
/// there are fewer than two). Returns 1 for an unknown cost or a bad weight.
/// # Safety
/// `epochs`, `states` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_control_rates(ctx: &Context, set: &ControlIn, n: usize, epochs: *const Epoch, states: *const State, out: *mut [f64; 18]) -> i32 {
    let Some(setup) = set.setup() else { return 1 };
    let dynamics = set.dynamics(ctx, &setup);
    let (epochs, states) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, set.threads, |i| {
        let (date, y) = (epochs[i], &states[i]);
        let mut row = [f64::NAN; 18];
        row[..14].copy_from_slice(&dynamics.rates(date, y));
        row[14] = dynamics.hamiltonian(date, y);
        row[15] = dynamics.running_cost(y);
        for k in 0..dynamics.switches() { row[16 + k] = dynamics.switch_function(k, y); }
        row
    });
    0
}

/// Integrates `n` states. For each, `out` gets the state at the end and then at each of `dates` dates, which must go from its start towards its end; NaN if that fails or
/// beyond its end. Returns the number of failures, whose reasons are noted, or -1 for an unknown cost or a bad weight.
/// # Safety
/// `jobs` must point to `n` jobs, `epochs` to `dates` dates and `out` to `n * (dates + 1)` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_control_paths(ctx: &Context, set: &ControlIn, n: usize, jobs: *const ControlJob, dates: usize, epochs: *const Epoch, out: *mut State) -> i64 {
    let Some(setup) = set.setup() else { return -1 };
    let dynamics = set.dynamics(ctx, &setup);
    let (jobs, wanted) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts(epochs, dates)) };
    let (failed, notes) = (AtomicI64::new(0), Notes::default());
    let mut rows: Vec<(usize, (&ControlJob, &mut [State]))> = jobs.iter().zip(unsafe { slice::from_raw_parts_mut(out, n * (dates + 1)) }.chunks_exact_mut(dates + 1)).enumerate().collect();
    let follow = |(i, (job, row)): &mut (usize, (&ControlJob, &mut [State]))| {
        row.fill([f64::NAN; 14]);
        let (last, sampled) = row.split_at_mut(1);
        match dynamics.propagate(job.start, &job.state, job.end, &set.steps(job), wanted, |i, y| sampled[i] = *y) {
            Ok(y) => last[0] = y,
            Err(why) => { notes.add(*i, why); row.fill([f64::NAN; 14]); failed.fetch_add(1, Ordering::Relaxed); }
        }
    };
    let share = n.div_ceil(set.threads.max(1) as usize).max(1);
    std::thread::scope(|s| for rows in rows.chunks_mut(share) { let follow = &follow; s.spawn(move || rows.iter_mut().for_each(follow)); });
    notes.tell();
    failed.into_inner()
}

/// How to look for the adjoint variables: see `Shooting`.
#[repr(C)]
pub struct ShootingIn { tolerances: [f64; 3], scales: [f64; 7], miss_scales: [f64; 2], factor: f64, singular: f64, max_iterations: i32 }

/// The states at both ends, the number of iterations, and 1 if the wanted state is reached, 0 if not or 2 if the search failed.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ShotOut { start: State, end: State, iterations: u32, status: i32 }

impl ShootingIn {
    fn search(&self, date: Epoch, [position, velocity]: [Vector3; 2]) -> Shooting {
        Shooting { date, position, velocity, tolerances: self.tolerances, max_iterations: self.max_iterations.max(0) as u32, scales: self.scales,
            miss_scales: self.miss_scales, factor: self.factor, singular: self.singular }
    }
}

fn result(shot: Result<Shot, ()>) -> ShotOut {
    match shot {
        Ok(s) => ShotOut { start: s.start, end: s.end, iterations: s.iterations, status: s.converged as i32 },
        Err(()) => ShotOut { start: [f64::NAN; 14], end: [f64::NAN; 14], iterations: 0, status: 2 },
    }
}

/// Looks for the adjoint variables at the start of each of `n` jobs that lead to the wanted position and velocity at its end, starting from those given. Returns 1 for an
/// unknown cost or a bad weight.
/// # Safety
/// `jobs`, `targets` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_control_shoot(ctx: &Context, set: &ControlIn, how: &ShootingIn, n: usize, jobs: *const ControlJob, targets: *const [Vector3; 2], out: *mut ShotOut) -> i32 {
    let Some(setup) = set.setup() else { return 1 };
    let dynamics = set.dynamics(ctx, &setup);
    let (jobs, targets) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts(targets, n)) };
    let notes = Notes::default();
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, set.threads, |i| {
        let (job, [position, velocity]) = (&jobs[i], targets[i]);
        result(how.search(job.end, [position, velocity]).solve(&dynamics, job.start, &job.state, &set.steps(job)).map_err(|why| notes.add(i, why)))
    });
    notes.tell();
    0
}

/// The velocities at both ends and the number of corrections, and 0 if they lead to the wanted position, 1 if not or if an event stops the motion before, or 2 if the motion fails or the
/// equations have no solution. What there is not is not a number.
pub(super) type CorrectedRow = [f64; 8];

/// How to correct: the largest miss in each coordinate (m), the smallest element to divide by, and the number of iterations.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Correcting { tolerance: f64, singular: f64, max_iterations: u32 }

impl Correcting {
    pub(super) fn between(&self, dates: [Epoch; 2], positions: [Vector3; 2], mass: f64) -> Correction {
        Correction { dates, positions, mass, tolerance: self.tolerance, max_iterations: self.max_iterations, singular: self.singular }
    }
}

pub(super) fn corrected<E>(result: Result<Corrected, E>) -> CorrectedRow {
    const NONE: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
    let (velocities, iterations, status) = result.map_or((None, f64::NAN, 2.0), |c| (c.velocities, c.iterations as f64, if c.velocities.is_some() { 0.0 } else { 1.0 }));
    let [a, b] = velocities.unwrap_or([NONE; 2]);
    [a.x, a.y, a.z, b.x, b.y, b.z, iterations, status]
}

/// Corrects the velocity at the start of each of `n` jobs so that they arrive at the wanted positions, with `count` manoeuvres on the way and while the detectors in `watcher`, unless it is null,
/// look for events, which may stop a satellite. Returns 1 for unknown variables or tides without an ephemeris, 2 for manoeuvres and 3 for detectors that are not understood or cannot be used,
/// 4 for forces that are unknown or have own values of their parameters, and 5 for forces whose derivatives are not known here.
/// # Safety
/// `jobs`, `targets` and `out` must point to `n` items and `plan` to `count`; `watcher` as for `orekit_rs_propagate_events`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_lambert_correct(ctx: &Context, set: &Settings, n: usize, jobs: *const Job, targets: *const Vector3, how: &Correcting, count: usize, plan: *const Maneuver,
    watcher: Option<&Watcher>, out: *mut CorrectedRow) -> i32 {
    let (jobs, targets) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts(targets, n)) };
    let Some(more) = (unsafe { forces::read(ctx, set, n) }) else { return 4 };
    if more.iter().any(|o| o.plain().is_none()) { return 4; }
    if more.iter().any(|o| !o.more.differentiable()) { return 5; }
    let (Some(variables), Some(shared)) = (Variables::from_ids(set.variables, set.angle), Shared::new(ctx, set, jobs, &more)) else { return 1 };
    let Some(maneuvers) = collect(ctx, set, n, if count == 0 { &[] } else { unsafe { slice::from_raw_parts(plan, count) } }) else { return 2 };
    let (exact, orbits): (Grids, _) = (None, watcher.map(|w| unsafe { w.others.orbits() }));
    let watched = match (watcher, &orbits) {
        (Some(watcher), Some(orbits)) => match unsafe { watcher.read(&ctx.earth, &exact, orbits) } {
            Some((detectors, scene)) if Watching::new(&scene, None, &detectors).is_ok() => Some((detectors, scene)),
            _ => return 3,
        },
        _ => None,
    };
    let notes = Notes::default();
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, set.threads, |i| {
        let job = &jobs[i];
        let [x, y, z, vx, vy, vz, mass] = job.state;
        let correction = how.between([job.start, job.end], [Vector3::new(x, y, z), targets[i]], mass);
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        let mut watching = watched.as_ref().and_then(|(detectors, scene)| Watching::new(scene, None, detectors).ok());
        corrected(correction.solve(&Forces { more: more.get(i).map(|o| &o.more), ..shared.forces(job, maneuvers.get(i)) }, variables, Vector3::new(vx, vy, vz), &steps, watching.as_mut()).map_err(|why| notes.add(i, why)))
    });
    notes.tell();
    0
}

/// In order: Kepler, single body, third body, J2, inertial. The frame is a number in the given tree.
#[repr(C)]
pub struct TermIn { kind: i32, frame: i32, gm: f64, radius: f64, j2: f64 }

fn read_terms(tree: &super::tree::Growing, frame: i32, terms: &[TermIn]) -> Option<(Frame, Vec<Term>)> {
    let get = |i: i32| tree.frames.get(i as usize).copied();
    let read = |&TermIn { kind, frame, gm, radius, j2 }: &TermIn| Some(match kind {
        0 => Term::Kepler(gm),
        1 => Term::Single { body: get(frame)?, gm },
        2 => Term::Third { body: get(frame)?, gm },
        3 => Term::J2 { axes: get(frame)?, gm, radius, j2 },
        4 => Term::Inertial(get(frame)?),
        _ => return None,
    });
    Some((get(frame)?, terms.iter().map(read).collect::<Option<Vec<_>>>()?))
}

/// Rates and both Hamiltonians. Only the cost and flow of the settings are used. Returns 1 for bad settings,
/// 2 for an unknown term or frame or a non-inertial reference. NaNs mark a refused state, whose reason is noted.
/// # Safety
/// `terms` points to `count` terms, `epochs`, `states` and `out` to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_control_equations(tree: &super::tree::Growing, frame: i32, set: &ControlIn, count: usize, terms: *const TermIn,
    n: usize, epochs: *const Epoch, states: *const State, out: *mut [f64; 16]) -> i32 {
    let Some(setup) = set.setup() else { return 1 };
    let Some((frame, terms)) = read_terms(tree, frame, unsafe { slice::from_raw_parts(terms, count) }) else { return 2 };
    let Ok(equations) = Equations::new(&tree.tree, frame, &terms, setup.cost, set.flow).map_err(keep) else { return 2 };
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    forget();
    for (i, ((&date, y), row)) in epochs.iter().zip(states).zip(out).enumerate() {
        let all = || Ok::<_, Error>((equations.rates(date, y)?, equations.hamiltonian(date, y)?, equations.provider_hamiltonian(date, y)?));
        match all() {
            Ok((rates, h, provider)) => { row[..14].copy_from_slice(&rates); (row[14], row[15]) = (h, provider); }
            Err(why) => { note(i, why); row.fill(f64::NAN); }
        }
    }
    0
}

/// Propagation or single shooting with explicit forces. Boundary frame numbers are in the same tree.
/// # Safety
/// `terms` points to `count` terms and `jobs` to `n` jobs. With `how`, `targets` and `shots` hold `n` items each.
/// Otherwise `epochs` holds `dates` dates and `paths` holds `n * (dates + 1)` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_control_transfer(tree: &super::tree::Growing, frame: i32, set: &ControlIn, count: usize, terms: *const TermIn,
    method: i32, n: usize, jobs: *const ControlJob, start: i32, end: i32, how: Option<&ShootingIn>, targets: *const [Vector3; 2], shots: *mut ShotOut,
    dates: usize, epochs: *const Epoch, paths: *mut State) -> i32 {
    let Some(setup) = set.setup() else { return 1 };
    let Some((frame, terms)) = read_terms(tree, frame, unsafe { slice::from_raw_parts(terms, count) }) else { return 2 };
    let Ok(equations) = Equations::new(&tree.tree, frame, &terms, setup.cost, set.flow).map_err(keep) else { return 2 };
    let method = match method {
        0 => Method::Midpoint, 1 => Method::ClassicalRungeKutta, 2 => Method::Luther,
        3 => Method::DormandPrince54, 4 => Method::DormandPrince853, _ => return 2,
    };
    let equations = equations.with_method(method).with_detection((set.max_check, set.threshold, set.max_calls));
    let jobs = unsafe { slice::from_raw_parts(jobs, n) };
    forget();
    if let Some(how) = how {
        let (Some(&from), Some(&to)) = (tree.frames.get(start as usize), tree.frames.get(end as usize)) else { return 2 };
        let (targets, shots) = unsafe { (slice::from_raw_parts(targets, n), slice::from_raw_parts_mut(shots, n)) };
        for (i, ((job, &[p, v]), shot)) in jobs.iter().zip(targets).zip(shots).enumerate() {
            let mut state = job.state;
            let [x, y, z, vx, vy, vz, ..] = state;
            let [a, b] = equations.boundary(from, job.start, Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
            state[..6].copy_from_slice(&[a.x, a.y, a.z, b.x, b.y, b.z]);
            let search = how.search(job.end, equations.boundary(to, job.end, p, v));
            *shot = result(search.solve_in(&equations, job.start, &state, &set.steps(job)).map_err(|why| note(i, why)));
        }
    } else {
        let (wanted, paths) = unsafe { (slice::from_raw_parts(epochs, dates), slice::from_raw_parts_mut(paths, n * (dates + 1))) };
        for (k, (job, row)) in jobs.iter().zip(paths.chunks_exact_mut(dates + 1)).enumerate() {
            row.fill([f64::NAN; 14]);
            match equations.propagate(job.start, &job.state, job.end, &set.steps(job), wanted, |i, y| row[i + 1] = *y) {
                Ok(last) => row[0] = last,
                Err(why) => { note(k, why); row.fill([f64::NAN; 14]); }
            }
        }
    }
    0
}
