//! Interpolation between states and covariances, and orbits with the rates of their elements.
use super::covariance::{representation, Kind};
use super::errors::{forget, note};
use crate::attitude::Motion;
use crate::errors::Error;
use crate::covariance::{self, follow, Method, Representation, SmoothStep};
use crate::interpolation::{Found, Interpolator, Nodes, Path, Place, States};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use super::slice;

/// An orbit. As an argument it is made from `values` and `rates` if `from` is 0, from `place`, whose acceleration may be
/// zero for that of the central body, if it is 1, or from `values` without other forces if it is 2. Results have everything.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Row { set: i32, angle: i32, from: i32, forced: i32, mu: f64, values: [f64; 6], rates: [f64; 6], place: [Vector3; 3] }

pub(super) const NOTHING: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
pub(super) const NO_ROW: Row = Row { set: -1, angle: 0, from: 0, forced: 0, mu: f64::NAN, values: [f64::NAN; 6], rates: [f64::NAN; 6], place: [NOTHING; 3] };

impl Row {
    pub(super) fn orbit(&self) -> Option<Orbit> { self.made().ok() }

    pub(super) fn made(&self) -> Result<Orbit, Error> {
        let variables = Variables::from_ids(self.set, self.angle).ok_or_else(|| Error::unchecked("unknown elements"))?;
        let [p, v, a] = self.place;
        match self.from {
            1 => Orbit::from_motion(variables, p, v, a, self.mu),
            2 => Orbit::new(variables, self.values, self.mu),
            _ => Orbit::with_rates(variables, self.values, self.rates, self.mu),
        }
    }

    pub(super) fn of(o: &Orbit) -> Self {
        let set = match o.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 };
        let angle = o.variables.angle().map_or(0, id);
        // Orekit computes all of the place at once
        let place = o.acceleration().map_or([NOTHING; 3], |a| [o.position, o.velocity, a]);
        Self { set, angle, from: 0, forced: o.forced.into(), mu: o.mu, values: o.values, rates: o.rates, place }
    }
}

fn id(kind: Anomaly) -> i32 { match kind { Anomaly::Mean => 0, Anomaly::Eccentric => 1, Anomaly::True => 2 } }

/// # Safety
/// `rows` must point to `n` rows.
pub(super) unsafe fn orbits(rows: *const Row, n: usize) -> Option<Vec<Orbit>> { unsafe { slice::from_raw_parts(rows, n) }.iter().map(Row::orbit).collect() }

/// Orbits in other variables (0 Cartesian, 1 Keplerian, 2 circular, 3 equinoctial), `dt` seconds later, the angle and its
/// rate then being those of kind `angle`. Returns how many Orekit refuses, whose `set` is then -1.
/// # Safety
/// `rows` and `out` must point to `n` rows.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_orbits(n: usize, rows: *const Row, set: i32, angle: i32, dt: f64, out: *mut Row) -> i64 {
    let (rows, out) = unsafe { (slice::from_raw_parts(rows, n), slice::from_raw_parts_mut(out, n)) };
    let mut failed = 0;
    forget();
    for (i, (row, out)) in rows.iter().zip(out).enumerate() {
        let found = || -> Result<Row, Error> {
            let o = row.made()?.convert(Variables::from_ids(set, angle).ok_or_else(|| Error::refused("no such elements"))?)?;
            let o = if dt == 0.0 { o } else { o.shifted(dt)? };
            let mut row = Row::of(&o);
            if let (true, Some(kind)) = (o.variables != Variables::Cartesian, Anomaly::from_id(angle)) { ((row.values[5], row.rates[5]), row.angle) = (o.angle(kind)?, angle); }
            Ok(row)
        };
        *out = found().unwrap_or_else(|why| { failed += 1; note(i, why); NO_ROW });
    }
    failed
}

/// Without points, the values are not interpolated.
#[repr(C)]
pub struct Use { points: i64, derivatives: i64, threshold: f64 }

impl Use {
    pub(super) fn nodes(&self) -> Option<Nodes> {
        let derivatives = usize::try_from(self.derivatives).ok().filter(|&d| d <= 2)?;
        Some(Nodes { points: usize::try_from(self.points).ok().filter(|&n| n > 0)?, threshold: self.threshold, derivatives })
    }
}

/// States at `n` dates: orbits or, if that is null, positions; masses, attitudes and `width` other values, or null.
#[repr(C)]
pub struct Samples { pub(super) n: usize, pub(super) dates: *const Epoch, pub(super) orbits: *const Row, places: *const Place, pub(super) masses: *const f64, pub(super) attitudes: *const [f64; 10],
    extra: *const f64, width: usize }

/// # Safety
/// `p` must point to `n` values or be null, for none.
pub(super) unsafe fn list<'a, T>(p: *const T, n: usize) -> &'a [T] { if p.is_null() { &[] } else { unsafe { slice::from_raw_parts(p, n) } } }

/// Interpolates between states at `m` dates, as `uses` says for the path, the mass, the attitude and the other values.
/// Any of the results may be null. Returns how many dates failed, whose results are not numbers, or -1 for bad arguments.
/// # Safety
/// All pointers must hold as many values as said, `uses` four and `extra` `width` for each date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_interpolate_states(samples: &Samples, uses: &[Use; 4], threshold: f64, m: usize, dates: *const Epoch, orbits_out: *mut Row,
    places: *mut Place, masses: *mut f64, attitudes: *mut [f64; 10], extra: *mut f64) -> i64 {
    let s = samples;
    let [path, mass, attitude, other] = uses.each_ref().map(Use::nodes);
    let Some(path) = path else { return -1 };
    let orbits = if s.orbits.is_null() { None } else { let Some(o) = (unsafe { orbits(s.orbits, s.n) }) else { return -1 }; Some(o) };
    let motions: Vec<Motion> = unsafe { list(s.attitudes, s.n) }.iter().map(|a| Motion::from_slice(a)).collect();
    let states = unsafe {
        States {
            dates: list(s.dates, s.n), path: orbits.as_ref().map_or(Path::Places(list(s.places, s.n)), |o| Path::Orbits(o)),
            masses: list(s.masses, s.n), attitudes: &motions, extra: list(s.extra, s.n * s.width),
        }
    };
    let interpolator = Interpolator { threshold, path, mass, attitude, extra: other };
    forget();
    let mut failed = 0;
    let mut values = vec![f64::NAN; s.width];
    for (i, &date) in unsafe { list(dates, m) }.iter().enumerate() {
        let found = interpolator.state(&states, date, &mut values);
        let (row, place, mass, motion) = match &found {
            Ok((Found::Orbit(o), mass, motion)) => (Row::of(o), [NOTHING; 3], *mass, motion.to_array()),
            Ok((Found::Place(p), mass, motion)) => (NO_ROW, *p, *mass, motion.to_array()),
            Err(_) => (NO_ROW, [NOTHING; 3], f64::NAN, [f64::NAN; 10]),
        };
        if let Err(why) = found { failed += 1; values.fill(f64::NAN); note(i, why); }
        unsafe {
            if !orbits_out.is_null() { orbits_out.add(i).write(row); }
            if !places.is_null() { places.add(i).write(place); }
            if !masses.is_null() { masses.add(i).write(mass); }
            if !attitudes.is_null() { attitudes.add(i).write(motion); }
            if !extra.is_null() { slice::from_raw_parts_mut(extra.add(i * s.width), s.width).copy_from_slice(&values); }
        }
    }
    failed
}

/// `step` is explained below.
pub(super) fn between(step: i32, nodes: &Use, orbit: &Use) -> Option<covariance::Interpolator> {
    let method = match step { -1 => Method::Hermite, -2 => Method::Blend(SmoothStep::Quadratic), 0.. => Method::Blend(SmoothStep::Order(step as usize)), _ => return None };
    Some(covariance::Interpolator { method, nodes: nodes.nodes()?, orbit: orbit.nodes()? })
}

/// Interpolates between the covariances of `n` orbits at `m` dates. `step` is -1 for Hermite interpolation, -2 to blend with
/// the quadratic step, or `k` to blend with the step of order `2k + 1`. Returns how many dates failed, whose results are not
/// numbers and whose errors are noted, or -1 for bad arguments.
/// # Safety
/// All pointers must hold as many values as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_interpolate_covariances(n: usize, dates: *const Epoch, rows: *const Row, covariances: *const Matrix6, from: &Kind, to: &Kind,
    step: i32, nodes: &Use, orbit: &Use, m: usize, at: *const Epoch, orbits_out: *mut Row, out: *mut Matrix6) -> i64 {
    let (Some(interpolator), Some(from), Some(to)) = (between(step, nodes, orbit), unsafe { representation(from) }, unsafe { representation(to) }) else { return -1 };
    let Some(orbits) = (unsafe { orbits(rows, n) }) else { return -1 };
    let (dates, covariances, at) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(covariances, n), slice::from_raw_parts(at, m)) };
    let mut failed = 0;
    forget();
    for (i, &date) in at.iter().enumerate() {
        let found = interpolator.at(dates, &orbits, covariances, date, from, to).map_err(|e| note(i, e)).ok().map(|(o, c)| (Row::of(&o), c));
        if found.is_none() { failed += 1; }
        let (row, c) = found.unwrap_or((NO_ROW, [[f64::NAN; 6]; 6]));
        unsafe { orbits_out.add(i).write(row); out.add(i).write(c); }
    }
    failed
}

/// Moves the covariance at the first of `n` orbits to the others, one after the other, with two-body motion. `angles`
/// receives the kind of angle of each covariance. Returns how many are known, the others not being numbers, or -1 for bad
/// arguments.
/// # Safety
/// All pointers must hold `n` values; the first covariance is given.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_map_covariances(n: usize, dates: *const Epoch, rows: *const Row, about: &Kind, covariances: *mut Matrix6, angles: *mut i32) -> i64 {
    let (Some(about), Some(orbits)) = (unsafe { representation(about) }, unsafe { orbits(rows, n) }) else { return -1 };
    if n == 0 { return 0; }
    let (dates, all, angles) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(covariances, n), slice::from_raw_parts_mut(angles, n)) };
    all[1..].fill([[f64::NAN; 6]; 6]);
    angles.fill(0);
    let kind = |r: Representation| if let Representation::Inertial(v) = r { v.angle().map_or(0, id) } else { 0 };
    angles[0] = kind(about);
    let (first, mut known) = (all[0], 1);
    forget();
    let done = follow(&first, about, dates, &orbits, |c, about| {
        (all[known], angles[known]) = (c, kind(about));
        known += 1;
    });
    if let Err(e) = done { note(known, e); }
    known as i64
}
