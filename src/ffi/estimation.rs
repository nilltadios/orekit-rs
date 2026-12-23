//! Orbit determination.
use super::environment::{refraction, troposphere};
use super::maneuvers::{collect, Maneuver};
use super::measurements::Measurement;
use super::{Context, Job, Settings, Shared};
use crate::ellipsoid::Ellipsoid;
use crate::estimation::initial::{gauss, gibbs, gooding, herrick_gibbs, laplace, RangeGuess};
use crate::estimation::{fit, Filter, Guess, Limits, Method, Model, Observation, Outlier, Quantity, Spread, Unfit};
use crate::math::Vector3;
use crate::measurements::Correction;
use crate::time::Epoch;
use crate::troposphere::Weather;
use std::slice;

/// Observed values, their standard deviations and weights, and the numbers of their biases, or -1. `direct` is 0 for a
/// measurement from a station, 3 for a position in GCRF, 6 for position and velocity. `deviations` is that of an [`Outlier`], or 0 for none; `after` is negative if it is that of a filter
/// with expected deviations, and then stands for -1 - `after`. `effect` is 0 for no correction, 1 for the troposphere with a `model` as for `orekit_rs_troposphere`, of which only 1, 2 and 3 are possible,
/// and the wavelength in `given`, and 2 for refraction with `model` and `given` as for `orekit_rs_refraction`.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Observed { value: [f64; 6], sigma: [f64; 6], weight: [f64; 6], bias: [i32; 6], direct: i32, after: i32, deviations: f64, effect: i32, model: i32, given: [f64; 2], weather: Weather }

/// Scale of positions, the error allowed in a step, whether to find the drag and reflection coefficients, and how many biases to
/// find, with a first guess and the scale of each. Then the manoeuvres, and the numbers of at most two burns whose thrust is to be found, or -1.
#[repr(C)]
pub struct Wanted { scale: f64, tolerance: f64, drag: i32, reflection: i32, count: usize, biases: *const [f64; 2], maneuvers: usize, plan: *const Maneuver, thrusts: [i32; 2] }

/// Measurements: `states`, `near` and the kinds of direct ones are not used.
#[repr(C)]
pub struct Observations { count: usize, items: *const Measurement, observed: *const Observed }

/// Calls `run` with all this as Rust has it. Returns -1 if the tides lack an ephemeris and -5 for unknown measurements, biases, corrections or manoeuvres.
/// # Safety
/// The pointers must point to as many items as are counted.
unsafe fn with_model(ctx: &Context, set: &Settings, job: &Job, wanted: &Wanted, given: &Observations, run: impl FnOnce(&Model, &[Observation]) -> i32) -> i32 {
    let (items, observed) = unsafe { (slice::from_raw_parts(given.items, given.count), slice::from_raw_parts(given.observed, given.count)) };
    let biases: Vec<Guess> = unsafe { slice::from_raw_parts(wanted.biases, wanted.count) }.iter().map(|&[value, scale]| Guess { value, scale }).collect();
    let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
    let observations: Option<Vec<Observation>> = items.iter().zip(observed).map(|(m, o)| {
        let quantity = match o.direct {
            0 => Quantity::FromStation(m.kind(ellipsoid)?, m.observer(ellipsoid)),
            3 => Quantity::Position,
            6 => Quantity::PositionVelocity,
            _ => return None,
        };
        let bias = o.bias.map(|b| usize::try_from(b).ok());
        if bias.iter().flatten().any(|&b| b >= biases.len()) { return None; }
        let outlier = (o.deviations > 0.0).then(|| Outlier { deviations: o.deviations, after: if o.after < 0 { !o.after } else { o.after } as usize, expected: o.after < 0 });
        let [a, b] = o.given;
        let correction = match (o.effect, o.model) {
            (0, _) => None,
            (1, 1..=3) => Some(Correction::Troposphere(troposphere(o.model, a)?, o.weather)),
            (2, _) => Some(Correction::Refraction(refraction(o.model, a, b)?)),
            _ => return None,
        };
        Some(Observation { quantity, date: m.date, value: o.value, sigma: o.sigma, weight: o.weight, bias, correction, outlier })
    }).collect();
    let Some(observations) = observations else { return -5 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job)) else { return -1 };
    let thrusts: Vec<usize> = wanted.thrusts.iter().filter_map(|&i| usize::try_from(i).ok()).collect();
    let plan = if wanted.maneuvers == 0 { &[] } else { unsafe { slice::from_raw_parts(wanted.plan, wanted.maneuvers) } };
    let Some(all) = collect(ctx, set, 1, plan) else { return -5 };
    let maneuvers = all.first();
    if thrusts.iter().any(|&i| i >= maneuvers.map_or(0, |m| m.burns.len())) { return -5; }
    run(&Model { forces: &shared.forces(job, maneuvers), earth: &ctx.earth, min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance, scale: wanted.scale,
        drag_coefficient: wanted.drag != 0, reflection_coefficient: wanted.reflection != 0, thrusts: &thrusts, biases: &biases }, &observations)
}

/// -1 if there is no propagation, -2 if a signal cannot be followed, -3 if the measurements do not determine the orbit, -4 after too
/// many iterations, -5 for unknown measurements or biases or no measurements, -6 if the method is stuck, -7 if a covariance is negative.
fn code(e: Unfit) -> i32 {
    match e { Unfit::Propagation(_) => -1, Unfit::Measurement(_) => -2, Unfit::Singular => -3, Unfit::TooManyIterations => -4, Unfit::NoMeasurements => -5, Unfit::Stuck => -6, Unfit::Negative => -7 }
}

/// Writes numbers one after the other; those missing are not a number.
fn write(out: &mut [f64], numbers: impl IntoIterator<Item = f64>) {
    let mut numbers = numbers.into_iter();
    out.fill_with(|| numbers.next().unwrap_or(f64::NAN));
}

/// The orbit that fits measurements best: replaces the state of the job, whose end and tolerances are not used. With k coefficients and
/// biases, `summary` gets the root mean square of the residuals, the coefficients, thrusts and biases, and the covariance by rows, which is
/// not a number if the measurements do not determine everything; `estimates` gets six estimated values and six residuals for each measurement.
/// The residuals of outliers are not numbers. `method` is 0 for Gauss-Newton and 1 for Levenberg-Marquardt.
/// Returns the number of iterations or an error, see `code`.
/// # Safety
/// The pointers must point to as many items as are counted, `estimates` to one for each measurement, and `summary` to
/// 1 + k + (6 + k)^2 numbers.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit(ctx: &Context, set: &Settings, job: &mut Job, wanted: &Wanted, given: &Observations, method: i32, threshold: f64, iterations: i32, evaluations: i32,
    estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    let method = if method == 0 { Method::GaussNewton } else { Method::LevenbergMarquardt };
    let limits = Limits { threshold, iterations: iterations.max(0) as usize, evaluations: evaluations.max(0) as usize };
    let mut state = job.state;
    let result = unsafe { with_model(ctx, set, job, wanted, given, |model, observations| {
        let f = match fit(model, job.start, &job.state, observations, method, limits) { Ok(f) => f, Err(e) => return code(e) };
        state = f.state;
        for (i, (a, b)) in f.estimates.into_iter().zip(f.residuals).enumerate() { write(&mut *estimates.add(i), a.into_iter().chain(b)); }
        let k = f.parameters.len();
        write(slice::from_raw_parts_mut(summary, 1 + k + (6 + k) * (6 + k)), [f.rms].into_iter().chain(f.parameters).chain(f.covariance.into_iter().flatten().flatten()));
        f.iterations as i32
    }) };
    job.state = state;
    result
}

/// A Kalman filter over the measurements in the order given: an extended one if `spread` is null, otherwise an unscented one by Merwe with these alpha, beta and kappa, or by Julier
/// if alpha is 0. `first` holds the covariance of the first guess by rows and then what
/// each measurement adds to it. With k coefficients, thrusts and biases, `out` gets for each measurement position, velocity, mass, the k
/// coefficients, thrusts and biases, the covariance by rows, and six values as predicted and as corrected. Returns 0, or an error, see
/// `code`; then what was not reached is not a number. If `smoothed` is not null and there is no error, it gets position, velocity, coefficients, biases and their covariance at the
/// start and at each measurement, by all measurements.
/// # Safety
/// The pointers must point to as many items as are counted, `first` to 2 (6 + k)^2 numbers `out` to 19 + k + (6 + k)^2 for each measurement, and `smoothed` to (6 + k) (7 + k) for each measurement and the start.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_filter(ctx: &Context, set: &Settings, job: &Job, wanted: &Wanted, given: &Observations, spread: Option<&[f64; 3]>, first: *const f64, out: *mut f64, smoothed: *mut f64) -> i32 {
    unsafe { with_model(ctx, set, job, wanted, given, |model, observations| {
        let k = model.unknown_parameters();
        let (n, each) = (6 + k, 19 + k + (6 + k) * (6 + k));
        let matrices: Vec<Vec<f64>> = slice::from_raw_parts(first, 2 * n * n).chunks(n).map(<[f64]>::to_vec).collect();
        let mut out = slice::from_raw_parts_mut(out, each * observations.len()).chunks_mut(each);
        let mut filter = Filter::new(model, job.start, job.state, &matrices[..n], &matrices[n..]);
        if !smoothed.is_null() { filter.remember(); }
        let spread = spread.map(|&[alpha, beta, kappa]| if alpha == 0.0 { Spread::julier(n, kappa) } else { Spread::merwe(n, alpha, beta, kappa) });
        for o in observations {
            let f = match if let Some(s) = &spread { filter.update_unscented(o, s) } else { filter.update(o) } { Ok(f) => f, Err(e) => { out.for_each(|o| o.fill(f64::NAN)); return code(e) } };
            let Some(out) = out.next() else { return 0 };
            write(out, filter.state().iter().chain(filter.parameters()).copied().chain(filter.covariance().into_iter().flatten()).chain(f.predicted).chain(f.corrected));
        }
        if !smoothed.is_null() {
            let all = slice::from_raw_parts_mut(smoothed, n * (n + 1) * (observations.len() + 1));
            write(all, filter.smoothed().into_iter().flat_map(|s| s.values.into_iter().chain(s.covariance.into_iter().flatten())));
        }
        0
    }) }
}

/// Three observations: positions of the satellite for the methods 0 (Gibbs) and 1 (Herrick-Gibbs), otherwise the directions to it. `observers`
/// are the positions of the observer, or for method 2 (Laplace) its position, velocity and acceleration at the second date.
/// Methods 3 (Gauss) and 4 (Gooding), the latter with some full revolutions.
#[repr(C)]
pub struct Three { dates: [Epoch; 3], seen: [[f64; 3]; 3], observers: [[f64; 3]; 3], method: i32, posigrade: i32, revolutions: i32, unused: i32 }

/// Position and velocity at the second date for each of `n` triples, then three distances and the number of iterations of method 4; not
/// numbers where there is no orbit.
/// # Safety
/// `items` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_initial_orbits(mu: f64, n: usize, items: *const Three, out: *mut [f64; 10]) {
    for (item, out) in unsafe { slice::from_raw_parts(items, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        let vectors = |v: [[f64; 3]; 3]| v.map(|[x, y, z]| Vector3::new(x, y, z));
        let (dates, seen, observers) = (item.dates, vectors(item.seen), vectors(item.observers));
        let mut more = [f64::NAN; 4];
        let orbit = match item.method {
            0 => gibbs(mu, dates, seen),
            1 => herrick_gibbs(mu, dates, seen),
            2 => laplace(mu, dates, seen, observers),
            3 => gauss(mu, dates, seen, observers),
            _ => gooding(mu, dates, seen, observers, item.revolutions.max(0) as u32, item.posigrade != 0, &RangeGuess::USUAL).map(|f| {
                let [a, b, c] = f.ranges;
                more = [a, b, c, f.iterations as f64];
                (f.position, f.velocity)
            }),
        };
        let numbers = orbit.into_iter().flat_map(|(p, v)| [p.x, p.y, p.z, v.x, v.y, v.z]);
        write(&mut out[..6], numbers);
        out[6..].copy_from_slice(&more);
    }
}
