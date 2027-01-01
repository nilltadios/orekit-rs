//! Covariances of the state.
use crate::errors::Error;
use super::frames::text;
use super::matrices::{all, inertial};
use super::Context;
use crate::analytical::Zonal;
use crate::covariance::along::{self, Orbit, Own, Reference};
use crate::covariance::{convert, propagate, Place, Representation};
use crate::lof::Lof;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::gnss::Broadcast;
use crate::propagation::Variables;
use crate::time::Epoch;
use crate::tle::Sgp4;
use super::slice;

/// Variables (0 Cartesian, 1 Keplerian, 2 circular, 3 equinoctial), kind of angle, and the length of the name of a local
/// orbital frame as in Orekit's `LOFType`, or zero.
#[repr(C)]
pub struct Kind { set: i32, angle: i32, length: i64, name: *const u8 }

/// # Safety
/// `name` must point to `length` bytes.
pub(super) unsafe fn representation(k: &Kind) -> Option<Representation> {
    if k.length == 0 { return Variables::from_ids(k.set, k.angle).map(Representation::Inertial); }
    Lof::from_name(&unsafe { text(k.name, usize::try_from(k.length).ok()?) }).map(Representation::Local)
}

/// Propagates `n` covariances with the matrices `transitions`, unless that is null, then converts them, in place. `places`
/// holds the position, velocity and acceleration of each satellite after propagation; a zero acceleration stands for the
/// attraction of the central body. Returns how many could not be converted, which become NaN, or -1 for an unknown name.
/// # Safety
/// `transitions` and `covariances` must point to `36n` doubles, rows first, and `places` to `9n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_covariances(n: usize, places: *const [Vector3; 3], mu: f64, from: &Kind, to: &Kind, transitions: *const Matrix6, covariances: *mut Matrix6) -> i64 {
    let (Some(from), Some(to)) = (unsafe { representation(from) }, unsafe { representation(to) }) else { return -1 };
    let (places, all) = unsafe { (slice::from_raw_parts(places, n), slice::from_raw_parts_mut(covariances, n)) };
    if !transitions.is_null() {
        for (c, t) in all.iter_mut().zip(unsafe { slice::from_raw_parts(transitions, n) }) { *c = propagate(c, t); }
    }
    let mut failed = 0;
    for (c, &[position, velocity, acceleration]) in all.iter_mut().zip(places) {
        *c = convert(c, &Place { position, velocity, acceleration }, mu, from, to).unwrap_or_else(|_| { failed += 1; [[f64::NAN; 6]; 6] });
    }
    failed
}

/// An orbit as it is stored, with the numbers of [`Variables::from_ids`] and its elements (for a Cartesian orbit, equinoctial ones with the true longitude, or NaN), its position and velocity, the central attraction that goes with them, the drag coefficient M2 and the date.
#[repr(C)]
pub struct Given { set: i32, angle: i32, elements: [f64; 6], state: [f64; 6], mu: f64, m2: f64, date: Epoch }

/// Covariances of `n` orbits at their dates, propagated from their start to `m` dates each with the state transition matrices of a model: the theories are those of
/// `orekit_rs_analytical_matrices`, and the orbits osculating ones if `osculating` is not zero. A covariance about `about` is turned back to that at every date, then to `to`. `out`
/// gets all dates of the first orbit first, NaN where there is no covariance, `status` 0 or the reason why an orbit has no model. Returns 0, or -1 for an unknown number or name.
/// # Safety
/// `orbits`, `covariances` and `status` must point to `n` items, `dates` and `out` to `n * m`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_analytical_covariances(theory: i32, osculating: i32, field: &[f64; 7], n: usize, orbits: *const Given, m: usize, dates: *const Epoch,
    about: &Kind, to: &Kind, covariances: *const Matrix6, out: *mut Matrix6, status: *mut i32, threads: i32) -> i32 {
    let given = unsafe { slice::from_raw_parts(orbits, n) };
    let Some(orbits) = given.iter().map(Given::orbit).collect::<Option<Vec<_>>>() else { return -1 };
    if !(0..3).contains(&theory) { return -1; }
    let ([radius, mu, c @ ..], osculating) = (*field, osculating != 0);
    let (field, items) = (Zonal { radius, mu, c }, given.iter().zip(orbits).collect::<Vec<_>>());
    unsafe { carried(&items, m, dates, [about, to], covariances, out, status, threads, |r, (g, orbit), dates, out| match theory {
        0 => { along::kepler(r, orbit, g.date, dates, out); Ok(()) }
        1 => along::brouwer_lyddane(r, &field, g.m2, osculating, orbit, g.date, dates, out),
        _ => along::eckstein_hechler(r, &field, osculating, orbit, g.date, dates, out),
    }) }
}

/// The same for two-line elements, from their epoch, in TEME.
/// # Safety
/// As above, with one covariance and status for every element set.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_tles_covariances(tles: &Vec<Sgp4>, m: usize, dates: *const Epoch, about: &Kind, to: &Kind, covariances: *const Matrix6, out: *mut Matrix6,
    status: *mut i32, threads: i32) -> i32 {
    unsafe { carried(tles, m, dates, [about, to], covariances, out, status, threads, along::tle) }
}

/// The same for navigation satellites, from the reference date of their messages, in GCRF or with `eme2000` in EME2000. Also returns -1 if a message is not valid.
/// # Safety
/// As above; `messages` must point to `n` messages.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_gnss_covariances(ctx: &Context, n: usize, messages: *const Broadcast, eme2000: i32, m: usize, dates: *const Epoch, about: &Kind, to: &Kind,
    covariances: *const Matrix6, out: *mut Matrix6, status: *mut i32, threads: i32) -> i32 {
    let Some(messages) = (unsafe { super::gnss::broadcasts(messages, n) }) else { return -1 };
    let frame = inertial(eme2000);
    unsafe { carried(messages, m, dates, [about, to], covariances, out, status, threads, |r, b, dates, out| along::gnss(r, b, frame, &ctx.earth, dates, out)) }
}

impl Given {
    fn orbit(&self) -> Option<Orbit> {
        let own = match Variables::from_ids(self.set, self.angle)? {
            Variables::Cartesian => Own::Cartesian(self.elements[0].is_finite().then(|| Equinoctial::new(self.elements, Anomaly::True))),
            Variables::Keplerian(kind) => Own::Keplerian(Keplerian::new(self.elements, kind)),
            Variables::Circular(kind) => Own::Circular(Circular::new(self.elements, kind)),
            Variables::Equinoctial(kind) => Own::Equinoctial(Equinoctial::new(self.elements, kind)),
        };
        let [x, y, z, vx, vy, vz] = self.state;
        Some(Orbit { own, ..Orbit::cartesian(Vector3::new(x, y, z), Vector3::new(vx, vy, vz), self.mu) })
    }
}

/// Calls `one` with the covariance of every item, the item, its `m` dates and the places for the results.
/// # Safety
/// The pointers must be valid for one covariance and status for every item, and `m` dates and results.
#[allow(clippy::too_many_arguments)]
unsafe fn carried<A: Sync>(items: &[A], m: usize, dates: *const Epoch, kinds: [&Kind; 2], covariances: *const Matrix6, out: *mut Matrix6, status: *mut i32, threads: i32,
    one: impl Fn(Reference, &A, &[Epoch], &mut [Matrix6]) -> Result<(), Error> + Sync) -> i32 {
    let n = items.len();
    let [Some(about), Some(to)] = kinds.map(|k| unsafe { representation(k) }) else { return -1 };
    let (dates, covariances) = unsafe { (slice::from_raw_parts(dates, n * m), slice::from_raw_parts(covariances, n)) };
    let (out, status) = unsafe { (slice::from_raw_parts_mut(out, n * m), slice::from_raw_parts_mut(status, n)) };
    let items: Vec<_> = items.iter().zip(covariances).collect();
    all(&items, dates, m, out, status, threads.max(1) as usize, |(item, covariance), dates, out| one(Reference { covariance, about, to }, item, dates, out));
    0
}
