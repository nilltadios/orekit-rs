//! Semi-analytical propagation of mean elements.
use super::Context;
use crate::bodies::{Body, Ephemeris};
use crate::dsst::{propagate, Averaged, Elements, Forces, Harmonics, State};
use crate::propagation::Steps;
use crate::time::Epoch;
use std::slice;

/// Coefficients without normalization, by degree and order: `degree + 1` rows of `degree + 1`.
#[repr(C)]
pub struct Field { mu: f64, radius: f64, degree: i32, order: i32, c: *const f64, s: *const f64 }

impl Field {
    unsafe fn harmonics(&self) -> Harmonics {
        let width = self.degree as usize + 1;
        let rows = |all: *const f64| unsafe { slice::from_raw_parts(all, width * width) }.chunks(width).map(<[f64]>::to_vec).collect();
        Harmonics { mu: self.mu, radius: self.radius, degree: self.degree as usize, order: self.order as usize, c: rows(self.c), s: rows(self.s) }
    }
}

/// What all satellites have in common. Null for forces that are not wanted.
#[repr(C)]
pub struct Settings<'a> {
    mu: f64, zonal: Option<&'a Field>, tesseral: Option<&'a Field>, j2_squared: Option<&'a Field>, ephemeris: Option<&'a Ephemeris>,
    /// Turning rate of the Earth (rad/s).
    rate: f64,
    min_step: f64, max_step: f64,
    /// Attracting bodies, bit i for body i.
    bodies: i32,
}

/// One satellite; `state` (mean elements and mass) is replaced by the result.
#[repr(C)]
pub struct Job { start: Epoch, end: Epoch, state: State, absolute: State, relative: State }

unsafe fn with_forces<T>(ctx: &Context, set: &Settings, run: impl FnOnce(Forces) -> T) -> T {
    let [zonal, tesseral, j2_squared] = [set.zonal, set.tesseral, set.j2_squared].map(|f| f.map(|f| unsafe { f.harmonics() }));
    let bodies: Vec<_> = set.ephemeris.map_or(Vec::new(), |e| Body::ALL.into_iter().filter(|&b| set.bodies >> b as i32 & 1 != 0).map(|b| (b, e.gm(b))).collect());
    run(Forces { mu: set.mu, zonal: zonal.as_ref(), tesseral: tesseral.as_ref().map(|f| (f, set.rate)), j2_squared: j2_squared.as_ref(), earth: &ctx.earth,
        bodies: set.ephemeris.map(|e| (e, bodies.as_slice())) })
}

/// Rates of mean elements by all forces but the central attraction, at `n` dates; `first` holds the dates and elements that decide how
/// many terms count.
/// # Safety
/// All pointers must point to `n` items, and the settings must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_mean_rates(ctx: &Context, set: &Settings, n: usize, first: *const (Epoch, Elements), at: *const (Epoch, Elements), out: *mut Elements) {
    let (first, at, out) = unsafe { (slice::from_raw_parts(first, n), slice::from_raw_parts(at, n), slice::from_raw_parts_mut(out, n)) };
    unsafe { with_forces(ctx, set, |forces| for ((first, at), out) in first.iter().zip(at).zip(out) {
        *out = Averaged::new(forces, first.0, first.1).map_or([f64::NAN; 6], |a| a.perturbations(at.0, at.1));
    }) }
}

/// Propagates mean elements, and gives them at `m` dates between start and end too, not numbers outside. Returns how many failed.
/// # Safety
/// `jobs` must point to `n` satellites, `dates` to `m` dates and `out` to `n * m` states, and the settings must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagate_mean(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, m: usize, dates: *const Epoch, out: *mut State) -> i64 {
    let (jobs, dates, out) = unsafe { (slice::from_raw_parts_mut(jobs, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    out.fill([f64::NAN; 7]);
    let mut failed = 0;
    unsafe { with_forces(ctx, set, |forces| for (i, job) in jobs.iter_mut().enumerate().filter(|(_, j)| j.start != j.end) {
        let row = &mut out[i * m..][..m];
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        job.state = propagate(forces, job.start, &job.state, job.end, &steps, dates, |k, y| row[k] = *y).unwrap_or_else(|_| {
            row.fill([f64::NAN; 7]);
            failed += 1;
            [f64::NAN; 7]
        });
    }) }
    failed
}
