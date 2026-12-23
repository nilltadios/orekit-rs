//! Orbit determination.
use super::measurements::Measurement;
use super::{Context, Job, Settings, Shared};
use crate::ellipsoid::Ellipsoid;
use crate::estimation::{fit, Guess, Observation, Search, Unfit};
use std::slice;

/// Observed values, their standard deviations and weights, and the numbers of their biases, or -1.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Observed { value: [f64; 2], sigma: [f64; 2], weight: [f64; 2], bias: [i32; 2] }

/// Scale of positions, the error allowed in a step and the threshold for the end; the largest number of iterations, whether to
/// find the drag and reflection coefficients, and how many biases to find.
#[repr(C)]
pub struct Wanted { scale: f64, tolerance: f64, threshold: f64, iterations: i32, drag: i32, reflection: i32, biases: i32 }

/// The orbit that fits `n` measurements best: replaces the state of the job, whose end is not used, and neither are the states and
/// tolerances given with the measurements and the job. `biases` holds first guess and scale of each bias. `estimates` gets the
/// estimated values and the residuals of each measurement, `summary` the root mean square of the residuals, the coefficients and biases, and the
/// covariance by rows, which is not a number if the measurements do not determine everything.
/// Returns the number of iterations, or -1 if there is no propagation, -2 if a signal cannot be followed, -3 if the measurements do not
/// determine the orbit, -4 after too many iterations, or -5 for unknown measurements or biases or no measurements.
/// # Safety
/// `items`, `observed` and `estimates` must point to `n` items each, and `biases` to as many as `wanted` says. With k coefficients
/// and biases, `summary` must have room for 1 + k + (6 + k)^2 numbers.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit(ctx: &Context, set: &Settings, job: &mut Job, wanted: &Wanted, biases: *const [f64; 2], n: usize, items: *const Measurement,
    observed: *const Observed, estimates: *mut [f64; 4], summary: *mut f64) -> i32 {
    let (items, observed, estimates) = unsafe { (slice::from_raw_parts(items, n), slice::from_raw_parts(observed, n), slice::from_raw_parts_mut(estimates, n)) };
    let biases: Vec<Guess> = unsafe { slice::from_raw_parts(biases, wanted.biases.max(0) as usize) }.iter().map(|&[value, scale]| Guess { value, scale }).collect();
    let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
    if observed.iter().any(|o| o.bias.iter().any(|&b| b >= wanted.biases)) { return -5; }
    let observations: Option<Vec<Observation>> = items.iter().zip(observed).map(|(m, o)| Some(Observation { kind: m.kind()?, observer: m.observer(ellipsoid),
        date: m.date, value: o.value, sigma: o.sigma, weight: o.weight, bias: o.bias.map(|b| usize::try_from(b).ok()) })).collect();
    let Some(observations) = observations else { return -5 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job)) else { return -1 };
    let search = Search { drag_coefficient: wanted.drag != 0, reflection_coefficient: wanted.reflection != 0, biases: &biases, scale: wanted.scale, tolerance: wanted.tolerance,
        threshold: wanted.threshold, min_step: set.min_step, max_step: set.max_step, max_iterations: wanted.iterations.max(0) as usize };
    match fit(&shared.forces(job, None), &ctx.earth, job.start, &job.state, &observations, &search) {
        Ok(f) => {
            job.state = f.state;
            for ((o, [a, b]), [c, d]) in estimates.iter_mut().zip(f.estimates).zip(f.residuals) { *o = [a, b, c, d]; }
            let k = f.parameters.len();
            let summary = unsafe { slice::from_raw_parts_mut(summary, 1 + k + (6 + k) * (6 + k)) };
            summary.fill(f64::NAN);
            for (s, x) in summary.iter_mut().zip([f.rms].into_iter().chain(f.parameters).chain(f.covariance.into_iter().flatten().flatten())) { *s = x; }
            f.iterations as i32
        }
        Err(e) => match e { Unfit::Propagation(_) => -1, Unfit::Measurement(_) => -2, Unfit::Singular => -3, Unfit::TooManyIterations => -4, Unfit::NoMeasurements => -5 },
    }
}
