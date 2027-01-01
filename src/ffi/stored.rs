//! Orbits kept for later questions, behind handles that `orekit_rs_stored_free` frees. A handle keeps what it is made of.
use super::covariance::{representation, Kind};
use super::errors::{forget, kept, note};
use super::interpolation::{between, list, orbits, Row, Samples, Use, NO_ROW};
use super::maneuvers::{collect, Maneuver};
use super::{Context, Job, Settings, Shared};
use crate::attitude::Motion;
use crate::errors::Error;
use crate::interpolation::Interpolator;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::{Steps, Variables};
use crate::stored::{Adapted, Chain, Covariances, Flight, J2Effect, Stored, Table};
use crate::time::Epoch;
use std::ptr::null_mut;
use super::slice;
use std::sync::Arc;

pub struct Handle(pub(super) Arc<dyn Stored + Send + Sync>);

fn handle(stored: Result<impl Stored + Send + Sync + 'static, Error>) -> *mut Handle { kept(stored).map_or(null_mut(), |s| Box::into_raw(Box::new(Handle(Arc::new(s))))) }

/// Propagates one satellite with its manoeuvres, which must have the number 0, keeping all steps. Null if that fails.
/// # Safety
/// As for `orekit_rs_propagate_maneuvers`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_flight(ctx: &Context, set: &Settings, job: &Job, count: usize, maneuvers: *const Maneuver) -> *mut Handle {
    let fly = || {
        let variables = Variables::from_ids(set.variables, set.angle).ok_or_else(misused)?;
        let maneuvers = collect(ctx, set, 1, unsafe { list(maneuvers, count) }).ok_or_else(misused)?;
        let shared = Shared::new(ctx, set, slice::from_ref(job), &[]).ok_or_else(misused)?;
        let first = if set.elements != 0 { job.state } else { variables.from_cartesian(&job.state, set.mu)? };
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        Flight::new(&shared.forces(job, maneuvers.first()), variables, job.start, &first, job.end, &steps).map_err(Error::from)
    };
    handle(fly())
}

/// Covariances for the dates of a table about `from`, given in between about `to`, with `step`, `nodes` and `orbit` as in
/// `orekit_rs_interpolate_covariances`.
#[repr(C)]
pub struct Matrices<'a> { matrices: *const Matrix6, from: &'a Kind, to: &'a Kind, nodes: &'a Use, orbit: &'a Use, step: i64 }

/// A table of orbits, with uses for the path, the mass and the attitude, and covariances or null. Null if Orekit refuses it.
/// # Safety
/// All pointers must hold as many values as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_table(s: &Samples, uses: &[Use; 3], threshold: f64, covariances: Option<&Matrices>) -> *mut Handle {
    let make = || {
        let [path, mass, attitude] = uses.each_ref().map(Use::nodes);
        let covariances = match covariances {
            None => None,
            Some(c) => Some(Covariances {
                matrices: unsafe { list(c.matrices, s.n) }.to_vec(), interpolator: i32::try_from(c.step).ok().and_then(|step| between(step, c.nodes, c.orbit)).ok_or_else(misused)?,
                from: unsafe { representation(c.from) }.ok_or_else(misused)?, to: unsafe { representation(c.to) }.ok_or_else(misused)?,
            }),
        };
        let attitudes: Vec<Motion> = unsafe { list(s.attitudes, s.n) }.iter().map(|a| Motion::from_slice(a)).collect();
        let interpolator = Interpolator { threshold, path: path.ok_or_else(misused)?, mass, attitude, extra: None };
        unsafe { Table::new(list(s.dates, s.n), &orbits(s.orbits, s.n).ok_or_else(misused)?, list(s.masses, s.n), &attitudes, interpolator, covariances) }
    };
    handle(make())
}

/// Stored orbits one after the other. Null without any.
/// # Safety
/// `parts` must point to `n` handles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_chain(n: usize, parts: *const &Handle) -> *mut Handle {
    handle(Chain::new(unsafe { list(parts, n) }.iter().map(|p| p.0.clone())))
}

/// The orbits at one date without and with a change, or without it and then the impulse (m/s, in the frame of the orbit)
/// that changes it if `direct` is 1.
#[repr(C)]
pub struct Change { date: Epoch, without: Row, with: Row, impulse: Vector3, radius: f64, mu: f64, j2: f64, before: i32, direct: i32 }

impl Change {
    pub(super) fn effect(&self) -> Result<J2Effect, Error> {
        let (without, before, field) = (self.without.made()?, self.before != 0, [self.radius, self.mu, self.j2]);
        if self.direct == 0 { return J2Effect::new(self.date, &without, &self.with.made()?, before, field); }
        let push = |_, o: Orbit| Orbit::from_motion(Variables::Cartesian, o.position, o.velocity + self.impulse, Vector3::ZERO, o.mu)?.convert(o.variables);
        J2Effect::of(self.date, &without, push, before, field)
    }
}

/// A stored orbit with the drift by J2 after `n` changes. Null if Orekit refuses an orbit.
/// # Safety
/// `changes` must point to `n` changes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_adapted(reference: &Handle, n: usize, changes: *const Change) -> *mut Handle {
    let effects: Result<Vec<_>, Error> = unsafe { list(changes, n) }.iter().map(Change::effect).collect();
    handle(effects.map(|effects| Adapted { reference: reference.0.clone(), effects }))
}

/// What the C interface does not know.
fn misused() -> Error { Error::refused("arguments that the interface does not know") }

/// The earliest and the latest date.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_stored_span(stored: &Handle, out: &mut [Epoch; 2]) { *out = stored.0.span().into(); }

/// Orbits at `n` dates; `others` gets the mass, its rate and the attitude, 12 values for each. Returns how many dates failed,
/// whose results are not numbers.
/// # Safety
/// All pointers must hold `n` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_states(stored: &Handle, n: usize, dates: *const Epoch, rows: *mut Row, others: *mut [f64; 12]) -> i64 {
    let (rows, others) = unsafe { (slice::from_raw_parts_mut(rows, n), slice::from_raw_parts_mut(others, n)) };
    forget();
    let mut failed = 0;
    for (i, ((&date, row), other)) in unsafe { list(dates, n) }.iter().zip(rows).zip(others).enumerate() {
        (*row, *other) = (NO_ROW, [f64::NAN; 12]);
        let s = match stored.0.at(date) { Ok(s) => s, Err(why) => { failed += 1; note(i, why); continue } };
        *row = Row::of(&s.orbit);
        (other[0], other[1]) = (s.mass, s.mass_rate);
        other[2..].copy_from_slice(&s.attitude.to_array());
    }
    failed
}

/// Covariances at `n` dates. Returns how many failed, whose results are not numbers.
/// # Safety
/// All pointers must hold `n` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_covariances(stored: &Handle, n: usize, dates: *const Epoch, out: *mut Matrix6) -> i64 {
    forget();
    let mut failed = 0;
    for (i, (&date, c)) in unsafe { list(dates, n).iter().zip(slice::from_raw_parts_mut(out, n)) }.enumerate() {
        let found = stored.0.covariance(date).and_then(|c| c.ok_or_else(|| Error::unchecked("there are no covariances")));
        *c = found.unwrap_or_else(|why| { failed += 1; note(i, why); [[f64::NAN; 6]; 6] });
    }
    failed
}

/// # Safety
/// `stored` must come from one of the functions above and not be freed yet.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stored_free(stored: *mut Handle) { if !stored.is_null() { drop(unsafe { Box::from_raw(stored) }); } }
