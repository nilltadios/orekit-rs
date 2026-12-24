//! State transition matrices of orbit models.
use crate::analytical::partials::{brouwer_lyddane, eckstein_hechler, kepler, Start};
use crate::analytical::{spread, Rejected, Zonal};
use crate::math::Vector3;
use crate::time::Epoch;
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
    let run = Run { orbits, dates, m, status, threads: threads.max(1) as usize };
    let plain = || unsafe { slice::from_raw_parts_mut(out.cast::<[[f64; 6]; 6]>(), n * m) };
    match (theory, drag != 0) {
        (0, false) => run.all(plain(), |_, start, dates, out| { kepler(start, dates, out); Ok(()) }),
        (1, false) => run.all(plain(), |m2, start, dates, out| brouwer_lyddane(&field, m2, start, dates, out)),
        (1, true) => run.all(unsafe { slice::from_raw_parts_mut(out.cast::<[[f64; 7]; 6]>(), n * m) }, |m2, start, dates, out| brouwer_lyddane(&field, m2, start, dates, out)),
        (2, false) => run.all(plain(), |_, start, dates, out| eckstein_hechler(&field, start, dates, out)),
        _ => return -1,
    }
    0
}

struct Run<'a> { orbits: &'a [Orbit], dates: &'a [Epoch], m: usize, status: &'a mut [i32], threads: usize }

impl Run<'_> {
    fn all<const N: usize>(self, out: &mut [[[f64; N]; 6]], one: impl Fn(f64, &Start, &[Epoch], &mut [[[f64; N]; 6]]) -> Result<(), Rejected> + Sync) {
        let Self { orbits, dates, m, status, threads } = self;
        if m == 0 { return; }
        // each orbit with its own part of the output
        let mut parts: Vec<_> = out.chunks_mut(m).zip(status).collect();
        let jobs: Vec<_> = orbits.iter().zip(dates.chunks(m)).collect();
        spread(&jobs, &mut parts, 1, threads, |(o, dates), part| {
            let [x, y, z, vx, vy, vz] = o.state;
            let start = Start { date: o.date, position: Vector3::new(x, y, z), velocity: Vector3::new(vx, vy, vz), mu: o.mu };
            let (out, status) = &mut part[0];
            **status = match one(o.m2, &start, dates, out) {
                Ok(()) => 0,
                Err(e) => { out.fill([[f64::NAN; N]; 6]); e as i32 }
            };
        });
    }
}
