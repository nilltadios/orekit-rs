//! Orbit determination.
use super::maneuvers::{collect, Maneuver};
use super::measurements::{some, Around, Effects, Measurement};
use super::fields::{for_kind, Numbers, Results, Row};
use super::frames::text;
use super::errors::keep;
use super::{dsst, forces, partials, Context, Job, Settings, Shared};
use crate::dsst::Kind as Elements;
use crate::ellipsoid::Ellipsoid;
use crate::estimation::initial::{field_herrick_gibbs, gauss, gibbs, gooding, herrick_gibbs, lambert, laplace, RangeGuess};
use crate::estimation::{fit, fit_mean, Errors, Filter, Fit, Guess, Known, Limits, Matrices, Measurement as Measured, MeanModel, MeanOrbits, Method, Model, Noise, Observation, Outlier, Quantity, Sought, Spread, Threshold, Unfit};
use crate::lof::Lof;
use crate::math::polynomial::Polynomial;
use crate::math::Vector3;
use crate::measurements::{Corrections, Kind, Link, OneWay, PARAMETERS};
use crate::propagation::{Forces, Steps};
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Observed values, their standard deviations and weights, and the numbers of their biases, or -1. `direct` is 0 for a
/// measurement from a station, 1 for one of a signal from a satellite with the `state` of the measurement, 2 for one between two satellites that are looked for, of which the second has the clock of the station, 3 for a position in GCRF, 6 for position and velocity. `deviations` is that of an [`Outlier`], or 0 for none; `after` is negative if it is that of a filter
/// with expected deviations, and then stands for -1 - `after`. `found` has the numbers of those [`PARAMETERS`] that are to be found, or -1. `of` has the number of the satellite, and of the other one. `covariance` is null, or that of the values with the squares of `sigma`.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Observed { value: [f64; 6], sigma: [f64; 6], weight: [f64; 6], bias: [i32; 6], direct: i32, after: i32, deviations: f64, found: [i32; PARAMETERS], of: [i32; 2], covariance: *const [[f64; 6]; 6] }

/// Scale of positions, the error allowed in a step, which parameters of the forces to find, by their numbers as in `partials`, and how many biases and [`PARAMETERS`] of the
/// observations to find, with a reference, the scale, the least and the largest value of each, and how many times the scale the first guess is away from the reference. Then the manoeuvres.
#[repr(C)]
pub struct Wanted { scale: f64, tolerance: f64, known: usize, parameters: *const i32, count: usize, others: *const [f64; 5], maneuvers: usize, plan: *const Maneuver }

impl Wanted {
    /// The numbers of the observations to find.
    /// # Safety
    /// There must be as many as are counted.
    unsafe fn guesses(&self) -> Vec<Guess> {
        unsafe { slice::from_raw_parts(self.others, self.count) }.iter().map(|&[value, scale, least, most, start]| Guess { value, scale, limits: [least, most], start }).collect()
    }
}

/// Measurements; those that are direct have their dates only, and `near` is not used, nor the state of others from a station. Some of them, one after the other, may count as one: see [`Together`].
#[repr(C)]
pub struct Observations { count: usize, items: *const Measurement, observed: *const Observed, effects: Effects, groups: usize, together: *const Together }

/// `count` observations from number `first` on that count as one measurement; `after` and `deviations` as for [`Observed`].
#[repr(C)]
pub struct Together { first: usize, count: usize, deviations: f64, after: i64 }

/// As in [`Observed`].
fn outlier(deviations: f64, after: i32) -> Option<Outlier> {
    (deviations > 0.0).then_some(Outlier { deviations, after: if after < 0 { !after } else { after } as usize, expected: after < 0 })
}

/// Noise that grows with the time since the measurement before: the name of a local orbital frame, or none if it is not about an orbit, and for each unknown the coefficients of a polynomial that gives the standard deviation.
#[repr(C)]
pub struct Growing { name: *const u8, length: usize, coefficients: *const f64, each: usize }

impl Growing {
    /// `None` for an unknown name, or if there is none.
    /// # Safety
    /// There must be so many coefficients for each of `n` unknowns.
    unsafe fn read(&self, n: usize) -> Option<(Lof, Vec<Polynomial>)> {
        let axes = Lof::from_name(&unsafe { text(self.name, self.length) })?;
        Some((axes, unsafe { self.polynomials(n) }))
    }

    /// # Safety
    /// As for [`Self::read`].
    unsafe fn polynomials(&self, n: usize) -> Vec<Polynomial> { unsafe { slice::from_raw_parts(self.coefficients, n * self.each) }.chunks(self.each).map(|c| Polynomial::new(c.to_vec())).collect() }
}

impl Observations {
    /// Calls `run` with the observations of one satellite or two. `None` if something is unknown.
    /// # Safety
    /// The pointers must point to as many items as are counted.
    pub(super) unsafe fn with<T>(&self, ellipsoid: Ellipsoid, mu: f64, satellites: usize, others: usize, run: impl FnOnce(&[Observation]) -> T) -> Option<T> {
        let parts = unsafe { self.effects.parts() }?;
        let around = unsafe { self.effects.all(&parts) }?;
        Some(run(&unsafe { self.read(&around, satellites, others, ellipsoid, mu) }?))
    }

    /// `None` for unknown measurements, or numbers beyond `satellites` and `others`.
    unsafe fn read<'a>(&self, all: &'a Around<'a>, satellites: usize, others: usize, ellipsoid: Ellipsoid, mu: f64) -> Option<Vec<Observation<'a>>> {
        let (items, observed) = unsafe { (slice::from_raw_parts(self.items, self.count), slice::from_raw_parts(self.observed, self.count)) };
        items.iter().zip(observed).map(|(m, o)| {
            let kind = || m.near(o.value[0]).kind(ellipsoid, &all.moves);
            let quantity = match o.direct {
                0 => Quantity::FromStation(kind()?, m.observer(ellipsoid, &all.moves)),
                1 => if let Kind::OneWay(kind) = kind()? { Quantity::FromSatellite(kind, m.sender(mu), ellipsoid) } else { return None },
                2 => Quantity::Between(match kind()? { Kind::OneWay(OneWay::Range) => Link::Range { two_way: m.two_way() }, Kind::OneWay(kind) => Link::OneWay(kind), _ => return None }, m.clock(1)),
                3 => Quantity::Position,
                6 => Quantity::PositionVelocity,
                _ => return None,
            };
            let (bias, found) = (o.bias.map(|b| usize::try_from(b).ok()), o.found.map(|f| usize::try_from(f).ok()));
            let corrections = some(&all.corrections, m.effects);
            if bias.iter().chain(&found).flatten().any(|&i| i >= others) || !corrections.iter().all(|c| c.fits(others)) { return None; }
            let of = o.of.map(|k| k as usize);
            if of.iter().any(|&k| k >= satellites) || o.direct == 2 && of[0] == of[1] { return None; }
            Some(Observation { quantity, date: m.date, value: o.value, sigma: o.sigma, weight: o.weight, covariance: unsafe { o.covariance.as_ref() }, of, clock: m.clock(0), bias, found, corrections: Corrections { all: corrections, others: &[] }, outlier: outlier(o.deviations, o.after) })
        }).collect()
    }

    /// The measurements that these observations are parts of. `None` if some do not follow one another.
    pub(super) unsafe fn together<'a>(&self, all: &'a [Observation<'a>]) -> Option<Vec<Measured<'a>>> {
        let mut measurements = Vec::with_capacity(all.len());
        let mut next = 0;
        for t in if self.groups == 0 { &[] } else { unsafe { slice::from_raw_parts(self.together, self.groups) } } {
            measurements.extend(all.get(next..t.first)?.iter().map(Measured::One));
            next = t.first.checked_add(t.count).filter(|_| t.count > 0)?;
            measurements.push(Measured::Together(all.get(t.first..next)?, outlier(t.deviations, t.after as i32)));
        }
        measurements.extend(all.get(next..)?.iter().map(Measured::One));
        Some(measurements)
    }
}

/// A satellite whose orbit is to be found: its forces, its first state in `job`, and what else to find. The numbers of the observations are those of the first one. The coordinates whose bits are set in
/// `fixed` are known. `names` has the rank of the name of each parameter among those of all satellites; those with the same name have the same value.
#[repr(C)]
pub struct Satellite<'a> { set: &'a Settings<'a>, job: *mut Job, wanted: &'a Wanted, names: *const i32, fixed: i64 }

/// Calls `run` with all this as Rust has it. Returns -1 if the tides lack an ephemeris and -5 for unknown measurements, biases, corrections, manoeuvres, forces or parameters,
/// and -8 for laws that follow each other, or if `derivatives` are needed and those of a force are not known here.
/// # Safety
/// The pointers must point to as many items as are counted.
unsafe fn with_models(ctx: &Context, satellites: &[Satellite], given: &Observations, derivatives: bool, run: impl FnOnce(&[Sought], &[Measured]) -> i32) -> i32 {
    let Some(one) = satellites.first() else { return -5 };
    let others = unsafe { one.wanted.guesses() };
    let ellipsoid = Ellipsoid { radius: one.set.radius, flattening: one.set.flattening };
    let Some(parts) = (unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let Some(observations) = (unsafe { given.read(&around, satellites.len(), others.len(), ellipsoid, one.set.mu) }) else { return -5 };
    let Some(measurements) = (unsafe { given.together(&observations) }) else { return -5 };

    // what the forces of each satellite are made of
    let mut read = Vec::with_capacity(satellites.len());
    for s in satellites {
        let (Some(more), Some(parameters)) = (unsafe { forces::read(ctx, s.set, 1) }, unsafe { partials::read(s.wanted.known, s.wanted.parameters) }) else { return -5 };
        if more.iter().any(|o| o.more.guidance.is_some() || derivatives && !o.more.differentiable()) { return -8; }
        let names: Vec<usize> = if parameters.is_empty() { Vec::new() } else { unsafe { slice::from_raw_parts(s.names, parameters.len()) }.iter().map(|n| *n as usize).collect() };
        let job = unsafe { &*s.job };
        let Some(shared) = Shared::new(ctx, s.set, slice::from_ref(job), &more) else { return -1 };
        read.push((more, parameters, names, job, shared));
    }
    let mut plans = Vec::with_capacity(satellites.len());
    for s in satellites {
        let plan = if s.wanted.maneuvers == 0 { &[] } else { unsafe { slice::from_raw_parts(s.wanted.plan, s.wanted.maneuvers) } };
        let Some(all) = collect(ctx, s.set, 1, plan) else { return -5 };
        plans.push(all);
    }
    let forces: Vec<Forces> = read.iter().zip(&plans).map(|((more, .., job, shared), plan)| shared.with(job, plan.first(), more.first())).collect();
    let models: Vec<Model> = satellites.iter().zip(&read).zip(&forces).map(|((s, (_, parameters, ..)), forces)| Model { forces, earth: &ctx.earth, min_step: s.set.min_step, max_step: s.set.max_step,
        tolerance: s.wanted.tolerance, scale: s.wanted.scale, parameters, others: &others }).collect();
    if models.iter().any(|m| m.parameters.iter().any(|&p| m.guess(p).is_none())) { return -5; }
    let sought: Vec<Sought> = satellites.iter().zip(&read).zip(&models).map(|((s, (_, _, names, job, _)), model)| Sought { model, start: job.start, state: job.state, found: std::array::from_fn(|c| s.fixed >> c & 1 == 0), names }).collect();
    run(&sought, &measurements)
}

/// -1 if there is no propagation, -2 if a signal cannot be followed, -3 if the measurements do not determine the orbit, -4 after too
/// many iterations, -5 for unknown measurements or biases or no measurements, -6 if the method is stuck, -7 if a covariance is negative.
fn code(e: Unfit) -> i32 {
    match e { Unfit::Propagation(_) | Unfit::NoDerivatives => -1, Unfit::Measurement(_) => -2, Unfit::Singular => -3, Unfit::TooManyIterations => -4, Unfit::NoMeasurements => -5, Unfit::Stuck => -6, Unfit::Negative => -7 }
}

/// The same for what follows the derivatives of an orbit: -8 if Orekit loses them on the way.
pub(super) fn code_with_derivatives(e: Unfit) -> i32 { if e == Unfit::NoDerivatives { -8 } else { code(e) } }

/// Writes numbers one after the other; those missing are not a number.
pub(super) fn write(out: &mut [f64], numbers: impl IntoIterator<Item = f64>) {
    let mut numbers = numbers.into_iter();
    out.fill_with(|| numbers.next().unwrap_or(f64::NAN));
}

/// How to look for the best orbits: `method` 0 is Gauss-Newton, with what is `known` unless that is null, and 1 Levenberg-Marquardt; the threshold is one for the scaled unknowns, or with `rms` for the root mean square.
/// If `learned` is not null, it gets a new [`Known`] with what is known afterwards.
#[repr(C)]
pub struct Search<'a> { method: i32, rms: i32, threshold: f64, iterations: i32, evaluations: i32, known: Option<&'a Known>, learned: *mut *mut Known }

impl Search<'_> {
    pub(super) fn read(&self) -> (Method<'_>, Limits) {
        (match self.known { _ if self.method != 0 => Method::LevenbergMarquardt, Some(known) => Method::Sequential(known), None => Method::GaussNewton },
            Limits { threshold: if self.rms != 0 { Threshold::Rms(self.threshold) } else { Threshold::Unknowns(self.threshold) }, iterations: self.iterations.max(0) as usize, evaluations: self.evaluations.max(0) as usize })
    }
}

/// See [`Known::from_covariance`]; null if there is nothing.
/// # Safety
/// `covariance` must point to n^2 numbers. The result must be given to [`orekit_rs_known_free`] once.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_known_from_covariance(n: usize, covariance: *const f64, symmetry: f64, least: f64) -> *mut Known {
    let rows: Vec<Vec<f64>> = unsafe { slice::from_raw_parts(covariance, n * n) }.chunks(n).map(<[f64]>::to_vec).collect();
    Known::from_covariance(&rows, symmetry, least).map_or(std::ptr::null_mut(), |k| Box::into_raw(Box::new(k)))
}

/// # Safety
/// `known` must come from here, and must not be used any more.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_known_free(known: *mut Known) { if !known.is_null() { drop(unsafe { Box::from_raw(known) }); } }

/// The orbits that fit measurements best: replaces the states of the jobs of `count` satellites, whose ends and tolerances are not used. With k coordinates to be found, p parameters of forces with different names, in the order in
/// which they first appear, and numbers of the observations, `summary` gets the root mean square of the residuals, these p numbers, and the covariance by rows, which is
/// not a number if the measurements do not determine everything; `estimates` gets six estimated values and six residuals for each observation.
/// The residuals of outliers are not numbers. For `way` see [`Search`].
/// Returns the number of iterations or an error, see `code_with_derivatives`.
/// # Safety
/// The pointers must point to as many items as are counted, `estimates` to one for each observation, and `summary` to
/// 1 + p + (k + p)^2 numbers.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit(ctx: &Context, count: usize, satellites: *const Satellite, given: &Observations, way: &Search, estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    let (method, limits) = way.read();
    let satellites = unsafe { slice::from_raw_parts(satellites, count) };
    let mut states = Vec::new();
    let result = unsafe { with_models(ctx, satellites, given, true, |sought, measurements| {
        let f = match fit(sought, measurements, method, limits) { Ok(f) => f, Err(e) => return code_with_derivatives(e) };
        states.clone_from(&f.states);
        report(f, sought.iter().flat_map(|s| s.found).filter(|f| *f).count(), estimates, summary, way.learned)
    }) };
    for (s, state) in satellites.iter().zip(states) { unsafe { (*s.job).state = state; } }
    result
}

/// # Safety
/// As for `orekit_rs_fit`; the covariance is about so many `coordinates` and the parameters.
unsafe fn report(f: Fit, coordinates: usize, estimates: *mut [f64; 12], summary: *mut f64, learned: *mut *mut Known) -> i32 {
    unsafe {
        if !learned.is_null() { *learned = Box::into_raw(Box::new(f.known)); }
        for (i, (a, b)) in f.estimates.into_iter().zip(f.residuals).enumerate() { write(&mut *estimates.add(i), a.into_iter().chain(b)); }
        let k = f.parameters.len();
        let all = coordinates + k;
        write(slice::from_raw_parts_mut(summary, 1 + k + all * all), [f.rms].into_iter().chain(f.parameters).chain(f.covariance.into_iter().flatten().flatten()));
    }
    f.iterations as i32
}

/// Writes how a measurement of so many numbers has corrected so many unknowns: the matrices one after the other, by rows. Those missing are not numbers.
pub(super) fn write_matrices(out: &mut [f64], m: Option<Matrices>, unknowns: usize, numbers: usize) {
    let (transition, sight, difference, gain) = m.map_or((None, None, None, None), |m| (m.transition, m.sight, Some(m.difference), Some(m.gain)));
    let mut rest = out;
    for (matrix, size) in [(transition, unknowns * unknowns), (sight, numbers * unknowns), (difference, numbers * numbers), (gain, unknowns * numbers)] {
        let (part, others) = std::mem::take(&mut rest).split_at_mut(size);
        write(part, matrix.into_iter().flatten().flatten());
        rest = others;
    }
}

/// How many numbers [`write_matrices`] writes.
pub(super) fn size_of_matrices(unknowns: usize, numbers: usize) -> usize { unknowns * unknowns + 2 * unknowns * numbers + numbers * numbers }

/// The mean or osculating elements that fit measurements best, as `orekit_rs_fit`; of `wanted`, the tolerance and the manoeuvres are not used. The settings say of which kind the elements of the job are, and with which ones
/// the measurements are compared.
/// # Safety
/// As for `orekit_rs_fit`; the settings must be valid.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit_mean_orbit(ctx: &Context, set: &dsst::Settings, job: &mut dsst::Job, wanted: &Wanted, given: &Observations, way: &Search,
    estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    let (method, limits) = way.read();
    let others = unsafe { wanted.guesses() };
    let (Some(parameters), Some(parts)) = (unsafe { partials::read(wanted.known, wanted.parameters) }, unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let Some(observations) = (unsafe { given.read(&around, 1, others.len(), Ellipsoid { radius: set.radius, flattening: set.flattening }, set.mu) }) else { return -5 };
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let [given, kind] = [set.from_osculating, set.to_osculating].map(|k| if k != 0 { Elements::Osculating } else { Elements::Mean });
    let found = shared.given(job, |forces| {
        let orbits = MeanOrbits { earth: &ctx.earth, forces, steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative }, given, kind,
            scale: wanted.scale, parameters: &parameters, others: &others };
        if parameters.iter().any(|&p| orbits.forces.value(p).is_none()) { return None; }
        Some(fit_mean(&orbits, job.start, &job.state, &observations, method, limits))
    });
    let Some(found) = found else { return -5 };
    match found {
        Ok(f) => { job.state = f.states[0]; unsafe { report(f, 6, estimates, summary, way.learned) } }
        Err(e) => code(e),
    }
}

/// How large the errors of a filter are at first and what each measurement adds to them, for each satellite about its coordinates that are looked for, its parameters and then the numbers of the observations.
/// `matrices` has for each satellite the covariance by rows and then what is added, and at the end the same about the numbers of the observations only if `separate` is not 0. `growing` is null, or has an item for
/// each of these, with no coefficients where the noise is that of `matrices`.
#[repr(C)]
pub struct Uncertain<'a> { matrices: *const f64, growing: *const Growing, separate: i64, pub(super) spread: Option<&'a [f64; 3]> }

/// What the matrices of an [`Uncertain`] are about, as Rust has them.
pub(super) struct Uncertainty { covariance: Vec<Vec<f64>>, noise: Vec<Vec<f64>>, growing: Option<(Option<Lof>, Vec<Polynomial>)> }

impl Uncertainty {
    pub(super) fn errors(&self) -> Errors<'_> {
        Errors { covariance: &self.covariance, noise: match &self.growing { None => Noise::Constant(&self.noise), Some((Some(axes), all)) => Noise::Growing(*axes, all), Some((None, all)) => Noise::Drifting(all) } }
    }
}

impl Uncertain<'_> {
    /// For matrices of these sizes. `None` for an unknown local orbital frame.
    pub(super) unsafe fn read(&self, sizes: &[usize]) -> Option<Vec<Uncertainty>> {
        let mut next = self.matrices;
        sizes.iter().enumerate().map(|(i, &n)| unsafe {
            let mut all: Vec<Vec<f64>> = if n == 0 { Vec::new() } else { slice::from_raw_parts(next, 2 * n * n).chunks(n).map(<[f64]>::to_vec).collect() };
            next = next.add(2 * n * n);
            let noise = all.split_off(n);
            let growing = if self.growing.is_null() { None } else { Some(&*self.growing.add(i)).filter(|g| g.each > 0) };
            let growing = match growing { None => None, Some(g) if g.length == 0 => Some((None, g.polynomials(n))), Some(g) => { let (axes, all) = g.read(n)?; Some((Some(axes), all)) } };
            Some(Uncertainty { covariance: all, noise, growing })
        }).collect()
    }
}

/// As in `orekit_rs_filter`.
pub(super) fn spread(&[alpha, beta, kappa]: &[f64; 3], n: usize) -> Spread { if alpha == 0.0 { Spread::julier(n, kappa) } else { Spread::merwe(n, alpha, beta, kappa) } }

/// A Kalman filter over the measurements in the order given: an extended one if the `spread` of its errors is null, otherwise an unscented one by Merwe with these alpha, beta and kappa, or by Julier
/// if alpha is 0. With k coordinates to be found and p parameters and numbers of the observations as for `orekit_rs_fit`, `out` gets for each measurement position, velocity and mass of each satellite, these p
/// numbers and the covariance by rows, in which the parameters of the forces are in the order of their names, and `estimates` six values as predicted and as corrected for each observation. Returns 0, or an error, see
/// `code_with_derivatives`; then what was not reached is not a number. If `smoothed` is not null and there is no error, it gets the k coordinates, these numbers and their covariance at the
/// start and at each measurement, by all measurements. `matrices` gets for each measurement of m numbers how the k + p unknowns have changed with those before, how the measurement changes with them, the covariance of its
/// difference from the prediction, and the gain, all by rows; what an unscented filter or an outlier lacks is not a number.
/// # Safety
/// The pointers must point to as many items as are counted, `out` to 7 n + p + (k + p)^2 numbers for each measurement and n satellites, `estimates` to one item for each observation, `matrices` to
/// (k + p + m)^2 numbers for each measurement, and `smoothed` to (k + p) (1 + k + p) for each measurement and the start.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter(ctx: &Context, count: usize, satellites: *const Satellite, given: &Observations, errors: &Uncertain, out: *mut f64, estimates: *mut [f64; 12], matrices: *mut f64, smoothed: *mut f64) -> i32 {
    unsafe { with_models(ctx, slice::from_raw_parts(satellites, count), given, errors.spread.is_none(), |sought, measurements| {
        let others = sought[0].model.others.len();
        let own = |s: &Sought| s.found.iter().filter(|f| **f).count() + s.model.parameters.len();
        let sizes: Vec<usize> = if errors.separate == 0 { sought.iter().map(|s| own(s) + others).collect() } else { sought.iter().map(own).chain([others]).collect() };
        let Some(read) = errors.read(&sizes) else { return -5 };
        let first: Vec<Errors> = read.iter().map(Uncertainty::errors).collect();
        let mut filter = Filter::new(sought, &first[..count], first.get(count).copied());
        let n = filter.covariance().len();
        let each = 7 * count + filter.parameters().len() + n * n;
        let mut out = slice::from_raw_parts_mut(out, each * measurements.len()).chunks_mut(each);
        let mut estimates = slice::from_raw_parts_mut(estimates, given.count).iter_mut();
        let width = |m: &Measured| m.parts().iter().map(|o| o.quantity.width()).sum::<usize>();
        let mut matrices = slice::from_raw_parts_mut(matrices, measurements.iter().map(|m| size_of_matrices(n, width(m))).sum());
        if !smoothed.is_null() { filter.remember(); }
        let spread = errors.spread.map(|s| self::spread(s, n));
        for m in measurements {
            let parts = match if let Some(s) = &spread { filter.update_unscented(m, s) } else { filter.update(m) } {
                Ok(f) => f,
                Err(e) => {
                    out.for_each(|o| o.fill(f64::NAN));
                    estimates.for_each(|o| o.fill(f64::NAN));
                    matrices.fill(f64::NAN);
                    return if spread.is_some() { code(e) } else { code_with_derivatives(e) };
                }
            };
            let Some(out) = out.next() else { return 0 };
            write(out, filter.states().iter().flatten().chain(filter.parameters()).copied().chain(filter.covariance().into_iter().flatten()));
            let (told, rest) = std::mem::take(&mut matrices).split_at_mut(size_of_matrices(n, width(m)));
            write_matrices(told, filter.matrices(), n, width(m));
            matrices = rest;
            for (f, o) in parts.into_iter().zip(&mut estimates) { write(o, f.predicted.into_iter().chain(f.corrected)); }
        }
        if !smoothed.is_null() {
            let all = slice::from_raw_parts_mut(smoothed, n * (n + 1) * (measurements.len() + 1));
            write(all, filter.smoothed().into_iter().flat_map(|s| s.values.into_iter().chain(s.covariance.into_iter().flatten())));
        }
        0
    }) }
}

/// A Kalman filter over mean elements, by the measurements in the order of time; see `orekit_rs_filter` for `spread`, `first`, which is about the mean elements, and `growing`.
/// Finds parameters of the forces and numbers of the observations too, as `wanted` says, whose tolerance and manoeuvres are not used; with them there are n unknowns. `out` gets for each measurement the osculating elements, the correction of the n unknowns, its covariance by rows, six values as predicted and as corrected, and the matrices as
/// `orekit_rs_filter` has them, in room for six numbers;
/// `last` the date of the last one and the mean elements then, and `values` the parameters and the numbers of the observations.
/// Returns 0, or an error, see `code`; then what was not reached is not a number.
/// # Safety
/// The settings must be valid, `values` must point to n - 6 numbers, `first` to 2 n^2, and `out` to 18 + n + n^2 + (n + 6)^2 for each measurement.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter_mean(ctx: &Context, set: &dsst::Settings, job: &dsst::Job, wanted: &Wanted,
    given: &Observations, spread: Option<&[f64; 3]>, first: *const f64, growing: Option<&Growing>, last: &mut (Epoch, [f64; 6]), values: *mut f64, out: *mut f64) -> i32 {
    let (others, Some(parameters)) = (unsafe { wanted.guesses() }, unsafe { partials::read(wanted.known, wanted.parameters) }) else { return -5 };
    let n = 6 + parameters.len() + others.len();
    let (own, each) = (18 + n + n * n, 18 + n + n * n + size_of_matrices(n, 6));
    let (matrices, out, values) = unsafe { (slice::from_raw_parts(first, 2 * n * n), slice::from_raw_parts_mut(out, each * given.count), slice::from_raw_parts_mut(values, n - 6)) };
    let matrices: Vec<Vec<f64>> = matrices.chunks(n).map(<[f64]>::to_vec).collect();
    out.fill(f64::NAN);
    let Some(parts) = (unsafe { given.effects.parts() }) else { return -5 };
    let Some(around) = (unsafe { given.effects.all(&parts) }) else { return -5 };
    let Some(observations) = (unsafe { given.read(&around, 1, others.len(), Ellipsoid { radius: set.radius, flattening: set.flattening }, set.mu) }) else { return -5 };
    let growing = match growing.map(|g| unsafe { g.read(n) }) { None => None, Some(None) => return -5, Some(g) => g };
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let result = shared.given(job, |forces| {
        let model = MeanModel { earth: &ctx.earth, forces, steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative }, start: job.start,
        kind: if set.from_osculating != 0 { Elements::Osculating } else { Elements::Mean }, state: job.state, covariance: &matrices[..n], scale: wanted.scale, parameters: &parameters, others: &others,
        noise: growing.as_ref().map_or(Noise::Constant(&matrices[n..]), |(axes, deviations)| Noise::Growing(*axes, deviations)),
        };
        if parameters.iter().any(|&p| model.forces.value(p).is_none()) { return None; }
        Some(model.filter(&observations, spread.map(|s| self::spread(s, n)).as_ref(), |i, f| {
            let (out, told) = out[i * each..][..each].split_at_mut(own);
            write_matrices(told, f.matrices, n, observations[i].quantity.width());
            write(out, f.elements.into_iter().chain(f.correction).chain(f.covariance.into_iter().flatten()).chain(f.values.predicted).chain(f.values.corrected));
        }))
    });
    let Some(result) = result else { return -5 };
    match result { Ok((date, elements, found)) => { *last = (date, elements); values.copy_from_slice(&found); 0 } Err(e) => code(e) }
}

/// Three observations: positions of the satellite for the methods 0 (Gibbs) and 1 (Herrick-Gibbs), otherwise the directions to it. `observers`
/// are the positions of the observer, or for method 2 (Laplace) its position, velocity and acceleration at the second date.
/// Methods 3 (Gauss), 4 (Gooding) and 5 (Lambert, which has only the first two positions), the last two with some full revolutions.
#[repr(C)]
pub struct Three { dates: [Epoch; 3], seen: [[f64; 3]; 3], observers: [[f64; 3]; 3], method: i32, posigrade: i32, revolutions: i32, unused: i32 }

/// Position and velocity at the second date, for method 5 at the first one, for each of `n` triples, then three distances and the number of iterations of method 4; not
/// numbers where there is no orbit. Keeps the last error.
/// # Safety
/// `items` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_initial_orbits(mu: f64, n: usize, items: *const Three, out: *mut [f64; 10]) {
    for (item, out) in unsafe { slice::from_raw_parts(items, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        let vectors = |v: [[f64; 3]; 3]| v.map(|[x, y, z]| Vector3::new(x, y, z));
        let (dates, seen, observers) = (item.dates, vectors(item.seen), vectors(item.observers));
        let mut more = [f64::NAN; 4];
        let orbit = match item.method {
            0 => gibbs(mu, dates, seen).map(Some),
            1 => herrick_gibbs(mu, dates, seen).map(Some),
            2 => laplace(mu, dates, seen, observers),
            3 => gauss(mu, dates, seen, observers),
            5 => lambert(mu, [dates[0], dates[1]], [seen[0], seen[1]], item.posigrade != 0, item.revolutions.max(0) as u32).map(Some),
            _ => gooding(mu, dates, seen, observers, item.revolutions.max(0) as u32, item.posigrade != 0, &RangeGuess::USUAL).map(|f| {
                let [a, b, c] = f.ranges;
                more = [a, b, c, f.iterations as f64];
                Some((f.position, f.velocity))
            }),
        };
        let numbers = orbit.unwrap_or_else(|why| { keep(why); None }).into_iter().flat_map(|(p, v)| [p.x, p.y, p.z, v.x, v.y, v.z]);
        write(&mut out[..6], numbers);
        out[6..].copy_from_slice(&more);
    }
}

/// Velocities by Herrick and Gibbs with derivatives, for `n` triples of dates, what these are shifted by, and positions; not numbers where there is no orbit. Keeps the last error.
/// # Safety
/// `dates` must point to three items for each, `x` to 12 numbers with derivatives, and `out` to 3.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_herrick_gibbs(mu: f64, kind: i32, n: usize, dates: *const [Epoch; 3], x: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(mu: f64, n: usize, dates: *const [Epoch; 3], x: *const f64, out: *mut f64) {
        let (dates, x) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(x, n * 12 * T::SIZE)) };
        for ((dates, x), out) in dates.iter().zip(x.chunks_exact(12 * T::SIZE)).zip(unsafe { slice::from_raw_parts_mut(out, n * 3 * T::SIZE) }.chunks_exact_mut(3 * T::SIZE)) {
            let (mut x, mut r) = (Numbers(x), Results(out));
            let dates = dates.map(|d| FieldEpoch::from(d).shifted_by(x.next::<T>()));
            match field_herrick_gibbs(mu, dates, [x.vector(), x.vector(), x.vector()]) { Ok((_, v)) => r.vector(v), Err(why) => { keep(why); r.nothing::<T>(3) } }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(mu, n, dates, x, out)) }
}
