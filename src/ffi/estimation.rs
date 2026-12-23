//! Orbit determination.
use super::measurements::Measurement;
use super::{Context, Job, Settings, Shared};
use crate::ellipsoid::Ellipsoid;
use crate::estimation::{fit, Observation, Search, Unfit};
use std::slice;

/// Observed values, their standard deviations and weights.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Observed { value: [f64; 2], sigma: [f64; 2], weight: [f64; 2] }

/// The orbit that fits `n` measurements best: replaces the state of the job, whose end is not used, and neither are the states and
/// tolerances given with the measurements and the job. `search` holds the scale of positions, the error allowed in a step and the
/// threshold for the end of the search. `estimates` gets the estimated values and the residuals of each measurement, `summary` the
/// root mean square of the residuals and the covariance by rows, which is not a number if the measurements do not determine the orbit.
/// Returns the number of iterations, or -1 if there is no propagation, -2 if a signal cannot be followed, -3 if the measurements do not
/// determine the orbit, -4 after `most` iterations, or -5 for unknown measurements or none.
/// # Safety
/// `items`, `observed` and `estimates` must point to `n` items each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit(ctx: &Context, set: &Settings, job: &mut Job, search: &[f64; 3], most: i32, n: usize, items: *const Measurement,
    observed: *const Observed, estimates: *mut [f64; 4], summary: &mut [f64; 37]) -> i32 {
    let (items, observed, estimates) = unsafe { (slice::from_raw_parts(items, n), slice::from_raw_parts(observed, n), slice::from_raw_parts_mut(estimates, n)) };
    let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
    let observations: Option<Vec<Observation>> = items.iter().zip(observed).map(|(m, o)|
        Some(Observation { kind: m.kind()?, observer: m.observer(ellipsoid), date: m.date, value: o.value, sigma: o.sigma, weight: o.weight })).collect();
    let Some(observations) = observations else { return -5 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job)) else { return -1 };
    let search = Search { scale: search[0], tolerance: search[1], threshold: search[2], min_step: set.min_step, max_step: set.max_step, max_iterations: most.max(0) as usize };
    match fit(&shared.forces(job, None), &ctx.earth, job.start, &job.state, &observations, &search) {
        Ok(f) => {
            job.state = f.state;
            for ((o, [a, b]), [c, d]) in estimates.iter_mut().zip(f.estimates).zip(f.residuals) { *o = [a, b, c, d]; }
            summary[0] = f.rms;
            summary[1..].copy_from_slice(f.covariance.unwrap_or([[f64::NAN; 6]; 6]).as_flattened());
            f.iterations as i32
        }
        Err(e) => match e { Unfit::Propagation(_) => -1, Unfit::Measurement(_) => -2, Unfit::Singular => -3, Unfit::TooManyIterations => -4, Unfit::NoMeasurements => -5 },
    }
}
