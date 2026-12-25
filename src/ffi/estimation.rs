//! Orbit determination.
use super::maneuvers::{collect, Maneuver};
use super::measurements::{some, Around, Effects, Measurement};
use super::frames::text;
use super::{dsst, forces, partials, Context, Job, Settings, Shared};
use crate::dsst::Kind as Elements;
use crate::ellipsoid::Ellipsoid;
use crate::estimation::initial::{gauss, gibbs, gooding, herrick_gibbs, laplace, RangeGuess};
use crate::estimation::{fit, fit_mean, Filter, Fit, Guess, Limits, MeanModel, MeanOrbits, Method, Model, Noise, Observation, Outlier, Quantity, Spread, Unfit};
use crate::lof::Lof;
use crate::math::polynomial::Polynomial;
use crate::math::Vector3;
use crate::measurements::{Corrections, Kind, PARAMETERS};
use crate::propagation::{Forces, Steps};
use crate::time::Epoch;
use std::slice;

/// Observed values, their standard deviations and weights, and the numbers of their biases, or -1. `direct` is 0 for a
/// measurement from a station, 1 for one of a signal from a satellite with the `state` of the measurement, 3 for a position in GCRF, 6 for position and velocity. `deviations` is that of an [`Outlier`], or 0 for none; `after` is negative if it is that of a filter
/// with expected deviations, and then stands for -1 - `after`. `found` has the numbers of those [`PARAMETERS`] that are to be found, or -1.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Observed { value: [f64; 6], sigma: [f64; 6], weight: [f64; 6], bias: [i32; 6], direct: i32, after: i32, deviations: f64, found: [i32; PARAMETERS] }

/// Scale of positions, the error allowed in a step, which parameters of the forces to find, by their numbers as in `partials`, and how many biases and [`PARAMETERS`] of the
/// observations to find, with a first guess, the scale, and the least and the largest value of each. Then the manoeuvres.
#[repr(C)]
pub struct Wanted { scale: f64, tolerance: f64, known: usize, parameters: *const i32, count: usize, others: *const [f64; 4], maneuvers: usize, plan: *const Maneuver }

impl Wanted {
    /// The numbers of the observations to find.
    /// # Safety
    /// There must be as many as are counted.
    unsafe fn guesses(&self) -> Vec<Guess> {
        unsafe { slice::from_raw_parts(self.others, self.count) }.iter().map(|&[value, scale, least, most]| Guess { limits: [least, most], ..Guess::new(value, scale) }).collect()
    }
}

/// Measurements; those that are direct have their dates only, and `near` is not used, nor the state of others from a station.
#[repr(C)]
pub struct Observations { count: usize, items: *const Measurement, observed: *const Observed, effects: Effects }

/// Noise that grows with the time since the measurement before: the name of a local orbital frame, and for each unknown the coefficients of a polynomial that gives the standard deviation.
#[repr(C)]
pub struct Growing { name: *const u8, length: usize, coefficients: *const f64, each: usize }

impl Growing {
    /// `None` for an unknown name.
    /// # Safety
    /// There must be so many coefficients for each of `n` unknowns.
    unsafe fn read(&self, n: usize) -> Option<(Lof, Vec<Polynomial>)> {
        let axes = Lof::from_name(&unsafe { text(self.name, self.length) })?;
        Some((axes, unsafe { slice::from_raw_parts(self.coefficients, n * self.each) }.chunks(self.each).map(|c| Polynomial::new(c.to_vec())).collect()))
    }
}

impl Observations {
    /// `None` for unknown measurements, or numbers beyond `others`.
    unsafe fn read<'a>(&self, all: &'a Around<'a>, others: usize, ellipsoid: Ellipsoid, mu: f64) -> Option<Vec<Observation<'a>>> {
        let (items, observed) = unsafe { (slice::from_raw_parts(self.items, self.count), slice::from_raw_parts(self.observed, self.count)) };
        items.iter().zip(observed).map(|(m, o)| {
            let kind = || m.near(o.value[0]).kind(ellipsoid, &all.moves);
            let quantity = match o.direct {
                0 => Quantity::FromStation(kind()?, m.observer(ellipsoid, &all.moves)),
                1 => if let Kind::OneWay(kind) = kind()? { Quantity::FromSatellite(kind, m.sender(mu), ellipsoid) } else { return None },
                3 => Quantity::Position,
                6 => Quantity::PositionVelocity,
                _ => return None,
            };
            let (bias, found) = (o.bias.map(|b| usize::try_from(b).ok()), o.found.map(|f| usize::try_from(f).ok()));
            let corrections = some(&all.corrections, m.effects);
            if bias.iter().chain(&found).flatten().any(|&i| i >= others) || !corrections.iter().all(|c| c.fits(others)) { return None; }
            let outlier = (o.deviations > 0.0).then_some(Outlier { deviations: o.deviations, after: if o.after < 0 { !o.after } else { o.after } as usize, expected: o.after < 0 });
            Some(Observation { quantity, date: m.date, value: o.value, sigma: o.sigma, weight: o.weight, clock: m.clocks[0], bias, found, corrections: Corrections { all: corrections, others: &[] }, outlier })
        }).collect()
    }
}

/// Calls `run` with all this as Rust has it. Returns -1 if the tides lack an ephemeris and -5 for unknown measurements, biases, corrections, manoeuvres, forces or parameters,
/// and -8 for laws that follow each other, or if `derivatives` are needed and those of a force are not known here.
/// # Safety
/// The pointers must point to as many items as are counted.
unsafe fn with_model(ctx: &Context, set: &Settings, job: &Job, wanted: &Wanted, given: &Observations, derivatives: bool, run: impl FnOnce(&Model, &[Observation]) -> i32) -> i32 {
    let others = unsafe { wanted.guesses() };
    let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
    let Some(parts) = (unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let observations = unsafe { given.read(&around, others.len(), ellipsoid, set.mu) };
    let Some(observations) = observations else { return -5 };
    let (Some(more), Some(parameters)) = (unsafe { forces::read(ctx, set, 1) }, unsafe { partials::read(wanted.known, wanted.parameters) }) else { return -5 };
    if more.iter().any(|m| m.guidance.is_some() || derivatives && !m.differentiable()) { return -8; }
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job), &more) else { return -1 };
    let plan = if wanted.maneuvers == 0 { &[] } else { unsafe { slice::from_raw_parts(wanted.plan, wanted.maneuvers) } };
    let Some(all) = collect(ctx, set, 1, plan) else { return -5 };
    let forces = Forces { more: more.first(), ..shared.forces(job, all.first()) };
    let model = Model { forces: &forces, earth: &ctx.earth, min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance, scale: wanted.scale,
        parameters: &parameters, others: &others };
    if parameters.iter().any(|&p| model.guess(p).is_none()) { return -5; }
    run(&model, &observations)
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

/// The orbit that fits measurements best: replaces the state of the job, whose end and tolerances are not used. With k parameters and
/// numbers of the observations, `summary` gets the root mean square of the residuals, these k numbers, and the covariance by rows, which is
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
    let result = unsafe { with_model(ctx, set, job, wanted, given, true, |model, observations| {
        let f = match fit(model, job.start, &job.state, observations, method, limits) { Ok(f) => f, Err(e) => return code(e) };
        state = f.state;
        report(f, estimates, summary)
    }) };
    job.state = state;
    result
}

/// # Safety
/// As for `orekit_rs_fit`.
unsafe fn report(f: Fit, estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    unsafe {
        for (i, (a, b)) in f.estimates.into_iter().zip(f.residuals).enumerate() { write(&mut *estimates.add(i), a.into_iter().chain(b)); }
        let k = f.parameters.len();
        write(slice::from_raw_parts_mut(summary, 1 + k + (6 + k) * (6 + k)), [f.rms].into_iter().chain(f.parameters).chain(f.covariance.into_iter().flatten().flatten()));
    }
    f.iterations as i32
}

/// The mean or osculating elements that fit measurements best, as `orekit_rs_fit`; of `wanted`, the tolerance and the manoeuvres are not used. The settings say of which kind the elements of the job are, and with which ones
/// the measurements are compared.
/// # Safety
/// As for `orekit_rs_fit`; the settings must be valid.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit_mean_orbit(ctx: &Context, set: &dsst::Settings, job: &mut dsst::Job, wanted: &Wanted, given: &Observations, method: i32, threshold: f64, iterations: i32, evaluations: i32,
    estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    let method = if method == 0 { Method::GaussNewton } else { Method::LevenbergMarquardt };
    let limits = Limits { threshold, iterations: iterations.max(0) as usize, evaluations: evaluations.max(0) as usize };
    let others = unsafe { wanted.guesses() };
    let (Some(parameters), Some(parts)) = (unsafe { partials::read(wanted.known, wanted.parameters) }, unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let Some(observations) = (unsafe { given.read(&around, others.len(), Ellipsoid { radius: set.radius, flattening: set.flattening }, set.mu) }) else { return -5 };
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let [given, kind] = [set.from_osculating, set.to_osculating].map(|k| if k != 0 { Elements::Osculating } else { Elements::Mean });
    let orbits = MeanOrbits { earth: &ctx.earth, forces: shared.forces(job), steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative }, given, kind,
        scale: wanted.scale, parameters: &parameters, others: &others };
    if parameters.iter().any(|&p| orbits.forces.value(p).is_none()) { return -5; }
    match fit_mean(&orbits, job.start, &job.state, &observations, method, limits) {
        Ok(f) => { job.state = f.state; unsafe { report(f, estimates, summary) } }
        Err(e) => code(e),
    }
}

/// As in `orekit_rs_filter`.
fn spread(&[alpha, beta, kappa]: &[f64; 3], n: usize) -> Spread { if alpha == 0.0 { Spread::julier(n, kappa) } else { Spread::merwe(n, alpha, beta, kappa) } }

/// A Kalman filter over the measurements in the order given: an extended one if `spread` is null, otherwise an unscented one by Merwe with these alpha, beta and kappa, or by Julier
/// if alpha is 0. `first` holds the covariance of the first guess by rows and then what
/// each measurement adds to it, unless `growing` is not null. With k parameters and numbers of the observations, `out` gets for each measurement position, velocity, mass, these k
/// numbers, the covariance by rows, and six values as predicted and as corrected. Returns 0, or an error, see
/// `code`; then what was not reached is not a number. If `smoothed` is not null and there is no error, it gets position, velocity, these numbers and their covariance at the
/// start and at each measurement, by all measurements.
/// # Safety
/// The pointers must point to as many items as are counted, `first` to 2 (6 + k)^2 numbers `out` to 19 + k + (6 + k)^2 for each measurement, and `smoothed` to (6 + k) (7 + k) for each measurement and the start.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_filter(ctx: &Context, set: &Settings, job: &Job, wanted: &Wanted, given: &Observations, spread: Option<&[f64; 3]>, first: *const f64, growing: Option<&Growing>, out: *mut f64, smoothed: *mut f64) -> i32 {
    unsafe { with_model(ctx, set, job, wanted, given, spread.is_none(), |model, observations| {
        let k = model.unknown_parameters();
        let (n, each) = (6 + k, 19 + k + (6 + k) * (6 + k));
        let matrices: Vec<Vec<f64>> = slice::from_raw_parts(first, 2 * n * n).chunks(n).map(<[f64]>::to_vec).collect();
        let mut out = slice::from_raw_parts_mut(out, each * observations.len()).chunks_mut(each);
        let growing = match growing.map(|g| g.read(n)) { None => None, Some(None) => return -5, Some(g) => g };
        let noise = growing.as_ref().map_or(Noise::Constant(&matrices[n..]), |(axes, deviations)| Noise::Growing(*axes, deviations));
        let mut filter = Filter::new(model, job.start, job.state, &matrices[..n], noise);
        if !smoothed.is_null() { filter.remember(); }
        let spread = spread.map(|s| self::spread(s, n));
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

/// A Kalman filter over mean elements, by the measurements in the order of time; see `orekit_rs_filter` for `spread`, `first`, which is about the mean elements, and `growing`.
/// Finds `count` parameters of the forces too, which are given as in `partials.rs`; with them there are n unknowns. `out` gets for each measurement the osculating elements, the correction of the n unknowns, its covariance by rows, and six values as predicted and as corrected;
/// `last` the date of the last one and the mean elements then, and `values` the parameters.
/// Returns 0, or an error, see `code`; then what was not reached is not a number.
/// # Safety
/// The settings must be valid, `parameters` and `values` must point to `count` numbers, `first` to 2 n^2, and `out` to 18 + n + n^2 for each measurement.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter_mean(ctx: &Context, set: &dsst::Settings, job: &dsst::Job, scale: f64, count: usize, parameters: *const i32,
    given: &Observations, spread: Option<&[f64; 3]>, first: *const f64, growing: Option<&Growing>, last: &mut (Epoch, [f64; 6]), values: *mut f64, out: *mut f64) -> i32 {
    let (n, Some(parameters)) = (6 + count, unsafe { partials::read(count, parameters) }) else { return -5 };
    let each = 18 + n + n * n;
    let (matrices, out, values) = unsafe { (slice::from_raw_parts(first, 2 * n * n), slice::from_raw_parts_mut(out, each * given.count), slice::from_raw_parts_mut(values, count)) };
    let matrices: Vec<Vec<f64>> = matrices.chunks(n).map(<[f64]>::to_vec).collect();
    out.fill(f64::NAN);
    let Some(parts) = (unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let Some(observations) = (unsafe { given.read(&around, 0, Ellipsoid { radius: set.radius, flattening: set.flattening }, set.mu) }) else { return -5 };
    let growing = match growing.map(|g| unsafe { g.read(n) }) { None => None, Some(None) => return -5, Some(g) => g };
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let model = MeanModel {
        earth: &ctx.earth, forces: shared.forces(job), steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative }, start: job.start,
        kind: if set.from_osculating != 0 { Elements::Osculating } else { Elements::Mean }, state: job.state, covariance: &matrices[..n], scale, parameters: &parameters,
        noise: growing.as_ref().map_or(Noise::Constant(&matrices[n..]), |(axes, deviations)| Noise::Growing(*axes, deviations)),
    };
    if parameters.iter().any(|&p| model.forces.value(p).is_none()) { return -5; }
    let result = model.filter(&observations, spread.map(|s| self::spread(s, n)).as_ref(), |i, f| {
        write(&mut out[i * each..][..each], f.elements.into_iter().chain(f.correction).chain(f.covariance.into_iter().flatten()).chain(f.values.predicted).chain(f.values.corrected));
    });
    match result { Ok((date, elements, found)) => { *last = (date, elements); values.copy_from_slice(&found); 0 } Err(e) => code(e) }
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
