//! Semi-analytical propagation of mean elements.
use super::errors::{forget, note};
use super::events::Reader;
use super::parameters::Out;
use super::partials::{number, read};
use super::tree::Place;
use super::{atmosphere, forces, Context};
use crate::atmosphere::{Atmosphere, Drag, SpaceWeather};
use crate::bodies::{Body, Ephemeris};
use crate::dsst::{propagate, propagate_with_partials, mean_elements, osculating_elements, Averaged, Central, Derivatives, Elements, Forces, Grid, Harmonics, Kind, Named, Partials, State};
use crate::ellipsoid::Ellipsoid;
use crate::propagation::{GravityFile, Steps, Sunlight};
use crate::time::Epoch;
use super::slice;
use std::sync::Arc;

/// Coefficients without normalization, by degree and order: `degree + 1` rows of `degree + 1`. With a file from `orekit_rs_varying_gravity_new`, only degree and order count.
#[repr(C)]
pub struct Field { mu: f64, radius: f64, degree: i32, order: i32, c: *const f64, s: *const f64, file: *const Arc<GravityFile> }

impl Field {
    pub(super) unsafe fn harmonics(&self) -> Harmonics {
        let width = self.degree as usize + 1;
        if let Some(file) = unsafe { self.file.as_ref() } { return Harmonics::of(file.clone(), self.degree as usize, self.order as usize); }
        let rows = |all: *const f64| unsafe { slice::from_raw_parts(all, width * width) }.chunks(width).map(<[f64]>::to_vec).collect();
        Harmonics { mu: self.mu, radius: self.radius, degree: self.degree as usize, order: self.order as usize, c: rows(self.c), s: rows(self.s), varying: None }
    }
}

/// What all satellites have in common. Null for forces that are not wanted.
#[repr(C)]
pub struct Settings<'a> {
    pub(super) mu: f64, zonal: Option<&'a Field>, tesseral: Option<&'a Field>, j2_squared: Option<&'a Field>, ephemeris: Option<&'a Ephemeris>,
    /// Selects NRLMSISE-00 for drag, null Harris-Priester, unless `air` says something else.
    weather: Option<&'a SpaceWeather>,
    /// Turning rate of the Earth (rad/s).
    rate: f64,
    /// Earth radius and flattening, for its shadow and for drag.
    pub(super) radius: f64, pub(super) flattening: f64,
    /// Exponent of the Harris-Priester day-night bulge.
    bulge: f64,
    pub(super) min_step: f64, pub(super) max_step: f64,
    /// Attracting bodies, bit i for body i.
    bodies: i32,
    /// Whether the elements given and wanted are osculating.
    pub(super) from_osculating: i32, pub(super) to_osculating: i32,
    /// How many dates of a step have short-period terms, or below zero the span (s) for one of them, or 0 as usual.
    grid: i32,
    /// An atmosphere as in `forces.rs`, or nothing. If it is not understood, or something for it is missing, results with drag are not numbers.
    air: *const i64, air_length: usize,
    /// The frame of the orbits if that is not GCRF, or null.
    pub(super) place: Option<&'a Place<'a>>,
}

pub(super) fn grid(given: i32) -> Grid { match given { 0 => Grid::default(), n @ 1.. => Grid::Points(n as usize), gap => Grid::Gap(-f64::from(gap)) } }

// The bridge has the same number, in `RustMeanElements.Settings`.
const _: () = assert!(size_of::<Settings>() == 136);

impl<'a> Settings<'a> {
    /// Of the elements that are given and wanted.
    pub(super) fn kinds(&self) -> [Kind; 2] { [self.from_osculating, self.to_osculating].map(|k| if k != 0 { Kind::Osculating } else { Kind::Mean }) }

    unsafe fn air(&'a self) -> Option<Atmosphere<'a>> {
        if self.air_length == 0 { return atmosphere(self.weather, self.ephemeris, self.bulge); }
        let ellipsoid = Ellipsoid { radius: self.radius, flattening: self.flattening };
        let read = forces::atmosphere(unsafe { slice::from_raw_parts(self.air, self.air_length) }, self.ephemeris, self.weather, ellipsoid);
        Some(read.unwrap_or(Atmosphere::Exponential { density: f64::NAN, altitude: 0.0, scale: 1.0 }))
    }
}

/// One satellite; `state` (elements and mass) is replaced by the result.
#[repr(C)]
pub struct Job { pub(super) start: Epoch, pub(super) end: Epoch, pub(super) state: State, pub(super) absolute: State, pub(super) relative: State,
    /// Cross section (m^2) and coefficient for sunlight, and for drag; no such force if the area is zero.
    area: f64, reflection: f64, drag_area: f64, drag_coefficient: f64,
    /// What the parameters are where that is not as usual, see [`Values`], or nothing. If it is not understood, results are not numbers.
    own: *const i64, own_length: usize }

impl Job {
    pub(super) fn has_values(&self) -> bool { self.own_length != 0 }
}

/// The central attraction of the zonal and the tesseral terms, of sunlight, of drag, and of a Newtonian attraction, each not a number if it is the usual one; a list of bodies with their own attraction and the central
/// one; the factors of drag and light, likewise; whether all parameters of one name have the same value; and a list of names, whether matrices have a column for them, and values, or not a number for those that
/// they have. With any of these, the parameters are joined.
struct Values { central: [Option<f64>; 5], bodies: Vec<(Body, [Option<f64>; 2])>, factors: [Option<f64>; 2], joined: bool, changes: Vec<(String, bool, f64)> }

impl Values {
    fn read(code: &[i64]) -> Option<Self> {
        let mut c = Reader::new(code, Ellipsoid { radius: 1.0, flattening: 0.0 });
        let own = |c: &mut Reader| c.double().map(|x| Some(x).filter(|x| !x.is_nan()));
        let central = [own(&mut c)?, own(&mut c)?, own(&mut c)?, own(&mut c)?, own(&mut c)?];
        let bodies = c.list(|c| Some((*Body::ALL.get(usize::try_from(c.int()?).ok()?)?, [own(c)?, own(c)?])))?;
        let all = Self { central, bodies, factors: [own(&mut c)?, own(&mut c)?], joined: c.flag()?, changes: c.list(|c| Some((c.text()?, c.flag()?, c.double()?)))? };
        c.at_end().then_some(all)
    }
}

/// What the forces on all satellites of a batch have in common.
pub(super) struct Shared<'a> { ctx: &'a Context, set: &'a Settings<'a>, zonal: Option<Harmonics>, tesseral: Option<Harmonics>, j2_squared: Option<Harmonics>, bodies: Vec<(Body, f64)>, air: Option<Atmosphere<'a>> }

impl<'a> Shared<'a> {
    pub(super) unsafe fn new(ctx: &'a Context, set: &'a Settings<'a>) -> Self {
        let [zonal, tesseral, j2_squared] = [set.zonal, set.tesseral, set.j2_squared].map(|f| f.map(|f| unsafe { f.harmonics() }));
        let bodies = set.ephemeris.map_or(Vec::new(), |e| Body::ALL.into_iter().filter(|&b| set.bodies >> b as i32 & 1 != 0).map(|b| (b, e.gm(b))).collect());
        Self { ctx, set, zonal, tesseral, j2_squared, bodies, air: unsafe { set.air() } }
    }

    pub(super) fn forces(&self, job: &Job) -> Forces<'_> {
        let (earth, &Settings { mu, radius, flattening, ephemeris, rate, .. }) = (&self.ctx.earth, self.set);
        Forces { mu, zonal: self.zonal.as_ref(), tesseral: self.tesseral.as_ref().map(|f| (f, rate)), j2_squared: self.j2_squared.as_ref(), earth: Some(earth),
            bodies: ephemeris.map(|e| (e, self.bodies.as_slice())),
            sunlight: ephemeris.filter(|_| job.area != 0.0).map(|e| (Sunlight { area: job.area, reflection: job.reflection, factor: 1.0, radius, flattening }, e)),
            drag: self.air.filter(|_| job.drag_area != 0.0).map(|atmosphere|
                Drag { atmosphere, earth, ellipsoid: Ellipsoid { radius, flattening }, area: job.drag_area, coefficient: job.drag_coefficient, factor: 1.0 }), central: Central::default(),
            seen: self.set.place.map(Place::seen), grid: grid(self.set.grid) }
    }

    /// Uses the forces on a satellite with their own values, before any are joined.
    pub(super) fn given<R>(&self, job: &Job, then: impl FnOnce(Forces) -> R) -> R { self.valued(job, |forces, _| then(forces)) }

    /// Uses those on a satellite as they are in a propagation.
    pub(super) fn with<R>(&self, job: &Job, then: impl FnOnce(Forces) -> R) -> R {
        self.valued(job, |forces, values| match values.filter(|v| v.joined || !v.changes.is_empty()) { None => then(forces), Some(v) => then(named(forces, v).forces()) })
    }

    fn valued<R>(&self, job: &Job, then: impl FnOnce(Forces, Option<&Values>) -> R) -> R {
        let mut forces = self.forces(job);
        if job.own_length == 0 { return then(forces, None); }
        let Some(values) = Values::read(unsafe { slice::from_raw_parts(job.own, job.own_length) }) else { return then(Forces { mu: f64::NAN, ..forces }, None) };
        let of = |body: Body, k: usize| values.bodies.iter().find(|b| b.0 == body).and_then(|b| b.1[k]);
        let bodies: Vec<_> = self.bodies.iter().map(|&(b, gm)| (b, of(b, 0).unwrap_or(gm))).collect();
        let by_bodies: Vec<_> = self.bodies.iter().map(|&(b, _)| of(b, 1).unwrap_or(forces.mu)).collect();
        let ([zonal, tesseral, sunlight, drag, newtonian], [of_drag, of_light]) = (values.central, values.factors);
        forces.bodies = forces.bodies.map(|(ephemeris, _)| (ephemeris, bodies.as_slice()));
        if let (Some(d), Some(factor)) = (&mut forces.drag, of_drag) { d.factor = factor; }
        if let (Some((s, _)), Some(factor)) = (&mut forces.sunlight, of_light) { s.factor = factor; }
        then(Forces { central: Central { zonal, tesseral, bodies: Some(&by_bodies), sunlight, drag, newtonian }, ..forces }, Some(&values))
    }
}

/// With joined parameters, and the changes of the values.
fn named<'b>(forces: Forces<'b>, values: &Values) -> Named<'b> {
    let mut named = Named::new(forces);
    named.join();
    for (name, selected, value) in &values.changes {
        named.select(name, *selected);
        if !value.is_nan() { named.set(name, *value); }
    }
    named
}

/// The parameters of all forces of one satellite, as `orekit_rs_named_parameters` gives them. Returns how many numbers these are, of which `out` gets as many as there is `room`.
/// # Safety
/// The settings must be valid, and `out` must point to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_mean_parameters(ctx: &Context, set: &Settings, job: &Job, out: *mut i64, room: usize) -> i64 {
    let shared = unsafe { Shared::new(ctx, set) };
    shared.valued(job, |forces, values| {
        let named = values.filter(|v| v.joined || !v.changes.is_empty()).map_or_else(|| Named::new(forces), |v| named(forces, v));
        let mut results = Out::default();
        for list in [named.parameters(), named.columns()] {
            results.int(list.len() as i64);
            for a in &list { results.int(number(a.parameter).into()); results.driver(&a.driver); }
        }
        unsafe { results.give(out, room) }
    })
}

/// Rates of mean elements by all forces but the central attraction, at `n` dates and states `at`. The starts of the jobs decide how many
/// terms count.
/// # Safety
/// All pointers must point to `n` items, and the settings must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_mean_rates(ctx: &Context, set: &Settings, n: usize, jobs: *const Job, at: *const (Epoch, State), out: *mut Elements) {
    let (jobs, at, out) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts(at, n), slice::from_raw_parts_mut(out, n)) };
    let shared = unsafe { Shared::new(ctx, set) };
    for ((job, at), out) in jobs.iter().zip(at).zip(out) {
        *out = shared.with(job, |forces| Averaged::new(forces, job.start, &job.state, false).map_or([f64::NAN; 6], |mut a| a.perturbations(at.0, &at.1)));
    }
}

/// Writes a matrix by rows and then 6 numbers for each parameter.
fn put(out: &mut [f64], partials: &Partials) {
    out[..36].copy_from_slice(partials.elements.as_flattened());
    out[36..].copy_from_slice(partials.parameters.as_flattened());
}

/// Those of the mean elements, and those of the short-period terms if there are any.
fn put_all(out: &mut [f64], d: &Derivatives) {
    let (mean, terms) = out.split_at_mut(36 + 6 * d.mean.parameters.len());
    put(mean, &d.mean);
    if let Some(t) = &d.terms { put(terms, t); }
}

/// Derivatives of these rates with the central attraction, and then of the short-period terms made at the start of the jobs, at `n` dates and states `at`: for each a matrix by
/// rows with respect to the elements, and 6 numbers for each of `count` parameters, which are given as in `partials.rs`. Not numbers if no force has one of them.
/// Returns -3 for an unknown parameter or too many.
/// # Safety
/// As for the rates. `parameters` must point to `count` numbers, and `out` to `2 * n * (36 + 6 * count)`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_mean_partials(ctx: &Context, set: &Settings, n: usize, jobs: *const Job, at: *const (Epoch, State), count: usize, parameters: *const i32, out: *mut f64) -> i64 {
    let Some(parameters) = (unsafe { read(count, parameters) }) else { return -3 };
    let size = 36 + 6 * count;
    let (jobs, at, out) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts(at, n), slice::from_raw_parts_mut(out, 2 * n * size)) };
    let shared = unsafe { Shared::new(ctx, set) };
    out.fill(f64::NAN);
    for ((job, (date, state)), out) in jobs.iter().zip(at).zip(out.chunks_exact_mut(2 * size)) {
        shared.with(job, |forces| {
            if !forces.have_derivatives(&parameters) { return; }
            let near = |short| Averaged::new(forces, job.start, &job.state, short);
            if let Some((mut mean, mut short)) = near(false).ok().zip(near(true).ok()) {
                let (rates, terms) = out.split_at_mut(size);
                put(rates, &mean.partials(*date, state, &parameters));
                put(terms, &short.changing_terms(job.start, &job.state, &parameters).partials(*date, state));
            }
        });
    }
    0
}

/// Propagates mean elements, and gives them, or osculating ones, with derivatives of the mean ones with respect to those at the start and to `count` parameters, which are given and
/// returned as above, for the end in `last` and for `m` dates in between in `partials`. For osculating elements the derivatives of the short-period terms with respect to the mean elements
/// at the same date follow each time. Returns how many failed, or -3 as above.
/// # Safety
/// As for `orekit_rs_propagate_mean`. `parameters` must point to `count` numbers, `last` to `n * (36 + 6 * count)`, or twice as many for
/// osculating elements, and `partials` to `m` times as many.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_mean_partials(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, m: usize, dates: *const Epoch, out: *mut State, count: usize, parameters: *const i32,
    last: *mut f64, partials: *mut f64) -> i64 {
    let Some(parameters) = (unsafe { read(count, parameters) }) else { return -3 };
    let kinds = set.kinds();
    let size = (36 + 6 * count) * if kinds[1] == Kind::Osculating { 2 } else { 1 };
    let (jobs, dates, out) = unsafe { (slice::from_raw_parts_mut(jobs, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    let (last, partials) = unsafe { (slice::from_raw_parts_mut(last, n * size), slice::from_raw_parts_mut(partials, n * m * size)) };
    out.fill([f64::NAN; 7]);
    last.fill(f64::NAN);
    partials.fill(f64::NAN);
    let shared = unsafe { Shared::new(ctx, set) };
    forget();
    let mut failed = 0;
    for (i, job) in jobs.iter_mut().enumerate() {
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        let result = shared.with(job, |forces| propagate_with_partials(forces, kinds, job.start, &job.state, job.end, &steps, dates, &parameters, |k, y, p| {
            out[i * m + k] = *y;
            put_all(&mut partials[(i * m + k) * size..][..size], p);
        }));
        job.state = match result {
            Ok((state, p)) => { put_all(&mut last[i * size..][..size], &p); state }
            Err(why) => { failed += 1; note(i, why); [f64::NAN; 7] }
        };
    }
    failed
}

/// Propagates mean elements, and gives them, or osculating ones, at `m` dates between start and end too, not numbers outside. Returns how many failed.
/// # Safety
/// `jobs` must point to `n` satellites, `dates` to `m` dates and `out` to `n * m` states, and the settings must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagate_mean(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, m: usize, dates: *const Epoch, out: *mut State) -> i64 {
    let (jobs, dates, out) = unsafe { (slice::from_raw_parts_mut(jobs, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    out.fill([f64::NAN; 7]);
    forget();
    let mut failed = 0;
    let (kinds, shared) = (set.kinds(), unsafe { Shared::new(ctx, set) });
    for (i, job) in jobs.iter_mut().enumerate().filter(|(_, j)| j.start != j.end) {
        let row = &mut out[i * m..][..m];
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        job.state = shared.with(job, |forces| propagate(forces, kinds, job.start, &job.state, job.end, &steps, dates, |k, y: &State| row[k] = *y)).unwrap_or_else(|why| {
            note(i, why);
            row.fill([f64::NAN; 7]);
            failed += 1;
            [f64::NAN; 7]
        });
    }
    failed
}

/// Changes the states at the start of `n` jobs from osculating to mean elements, or back; not numbers where that fails.
/// # Safety
/// `jobs` must point to `n` satellites, and the settings must be valid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_convert_mean(ctx: &Context, set: &Settings, to_osculating: i32, n: usize, jobs: *mut Job) {
    let shared = unsafe { Shared::new(ctx, set) };
    forget();
    for (i, job) in unsafe { slice::from_raw_parts_mut(jobs, n) }.iter_mut().enumerate() {
        let convert = if to_osculating != 0 { osculating_elements } else { mean_elements };
        job.state = shared.with(job, |forces| convert(forces, job.start, &job.state)).unwrap_or_else(|why| { note(i, why); [f64::NAN; 7] });
    }
}
