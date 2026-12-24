//! State transition matrices of orbit models.
use super::Context;
use crate::analytical::partials::{brouwer_lyddane, eckstein_hechler, kepler, Rows, Start};
use crate::analytical::{spread, Rejected, Zonal};
use crate::math::Vector3;
use crate::time::Epoch;
use crate::tle::{partials, Sgp4, Tle};
use std::slice;

/// Position (m) and velocity (m/s) at the date of the first state, the central attraction that goes with them, and the drag coefficient M2.
#[repr(C)]
pub struct Orbit { state: [f64; 6], mu: f64, m2: f64, date: Epoch }

/// Derivatives of position and velocity by their values at the start, for `n` orbits at `m` dates each: two-body motion if `theory` is 0,
/// Brouwer-Lyddane if 1, Eckstein-Hechler if 2. If `drag` is not zero, which only Brouwer-Lyddane allows, there is a column for M2 too.
/// `field` holds the reference radius, the central attraction and un-normalized C20 to C60. `out` gets the rows of each matrix, all dates
/// of the first orbit first, NaN where there is no state; `status` gets 0 or the reason why an orbit has no model (`Rejected`).
/// Returns 0, or -1 for an unknown theory.
/// # Safety
/// `orbits` must point to `n` orbits, `dates` to `n * m` dates, `status` to `n` integers and `out` to 36 doubles, with `drag` 42, for every date.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_analytical_matrices(theory: i32, field: &[f64; 7], drag: i32, n: usize, orbits: *const Orbit, m: usize,
    dates: *const Epoch, out: *mut f64, status: *mut i32, threads: i32) -> i32 {
    let (orbits, dates) = unsafe { (slice::from_raw_parts(orbits, n), slice::from_raw_parts(dates, n * m)) };
    let status = unsafe { slice::from_raw_parts_mut(status, n) };
    let [radius, mu, c @ ..] = *field;
    let field = Zonal { radius, mu, c };
    let threads = threads.max(1) as usize;
    let start = |o: &Orbit| {
        let [x, y, z, vx, vy, vz] = o.state;
        Start { date: o.date, position: Vector3::new(x, y, z), velocity: Vector3::new(vx, vy, vz), mu: o.mu }
    };
    if drag != 0 {
        if theory != 1 { return -1; }
        let out = unsafe { slice::from_raw_parts_mut(out.cast::<Rows<7>>(), n * m) };
        all(orbits, dates, m, out, status, threads, |o, dates, out| brouwer_lyddane(&field, o.m2, &start(o), dates, out));
        return 0;
    }
    if !(0..3).contains(&theory) { return -1; }
    let out = unsafe { slice::from_raw_parts_mut(out.cast::<Rows<6>>(), n * m) };
    all(orbits, dates, m, out, status, threads, |o, dates, out| match theory {
        0 => { kepler(&start(o), dates, out); Ok(()) }
        1 => brouwer_lyddane(&field, o.m2, &start(o), dates, out),
        _ => eckstein_hechler(&field, &start(o), dates, out),
    });
    0
}

/// The same for SGP4 and SDP4: derivatives of position and velocity in TEME by their values at the epoch of every element set, with `drag` also by
/// its drag term, at `m` dates for each.
/// # Safety
/// `dates` must point to `m` dates for every set, `status` to an integer for each, and `out` to 36 doubles, with `drag` 42, for every date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_matrices(tles: &Vec<Sgp4>, drag: i32, m: usize, dates: *const Epoch, out: *mut f64, status: *mut i32, threads: i32) {
    let n = tles.len();
    let (dates, status) = unsafe { (slice::from_raw_parts(dates, n * m), slice::from_raw_parts_mut(status, n)) };
    let threads = threads.max(1) as usize;
    if drag != 0 { all(tles, dates, m, unsafe { slice::from_raw_parts_mut(out.cast::<Rows<7>>(), n * m) }, status, threads, partials::matrices) }
        else { all(tles, dates, m, unsafe { slice::from_raw_parts_mut(out.cast::<Rows<6>>(), n * m) }, status, threads, partials::matrices) }
}

/// Derivatives of position and velocity in TEME at `m` dates for each element set by the mean motion, eccentricity, inclination, argument of perigee, node and
/// mean anomaly of the elements that give the same state at that date; NaN where there are none.
/// # Safety
/// `dates` must point to `m` dates for every set, and `out` to 36 doubles for every date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_element_matrices(ctx: &Context, tles: &Vec<Sgp4>, m: usize, dates: *const Epoch, out: *mut Rows<6>, threads: i32) {
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, tles.len() * m), slice::from_raw_parts_mut(out, tles.len() * m)) };
    let utc = &ctx.earth.utc;
    let one = |model: &Sgp4, date: Epoch| {
        if date == model.tle().epoch { return partials::by_elements(model.tle()).ok(); }
        let (p, v) = model.at(date).ok()?;
        partials::by_elements(&Tle::from_state(model.tle(), date, p, v, utc, Tle::SEARCH).ok()?).ok()
    };
    let jobs: Vec<_> = tles.iter().zip(dates.chunks(m.max(1))).collect();
    spread(&jobs, out, m, threads.max(1) as usize, |(model, dates), out| for (out, &date) in out.iter_mut().zip(*dates) { *out = one(model, date).unwrap_or([[f64::NAN; 6]; 6]); });
}

/// Calls `one` with every item, its `m` dates, and their places in `out`.
fn all<T: Sync, const N: usize>(items: &[T], dates: &[Epoch], m: usize, out: &mut [Rows<N>], status: &mut [i32], threads: usize,
    one: impl Fn(&T, &[Epoch], &mut [Rows<N>]) -> Result<(), Rejected> + Sync) {
    if m == 0 { return; }
    let mut parts: Vec<_> = out.chunks_mut(m).zip(status).collect();
    let jobs: Vec<_> = items.iter().zip(dates.chunks(m)).collect();
    spread(&jobs, &mut parts, 1, threads, |(item, dates), part| {
        let (out, status) = &mut part[0];
        **status = match one(item, dates, out) {
            Ok(()) => 0,
            Err(e) => { out.fill([[f64::NAN; N]; 6]); e as i32 }
        };
    });
}
