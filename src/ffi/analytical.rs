//! Analytical orbit models.
use crate::analytical::{propagate, spread, BrouwerLyddane, Circular, EcksteinHechler, Rejected, Search, Zonal};
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::Epoch;
use std::slice;

/// One orbit: elements with the anomaly or latitude argument last, the central attraction that goes with them, the
/// drag coefficient M2 (Brouwer-Lyddane only), the date, and the kind of the last element (0 mean, 1 eccentric, 2 true).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Orbit { elements: [f64; 6], mu: f64, m2: f64, start: Epoch, kind: i64 }

/// Models of a list of orbits, some of which may have been rejected.
pub enum Models {
    BrouwerLyddane(Vec<Result<BrouwerLyddane, Rejected>>),
    EcksteinHechler(Vec<Result<EcksteinHechler, Rejected>>),
}

/// Builds the models of `n` orbits: Brouwer-Lyddane from Keplerian elements if `theory` is 0, else Eckstein-Hechler
/// from circular elements. The elements are osculating ones if `osculating` is not zero. `field` holds the reference
/// radius, the central attraction and un-normalized C20 to C60. A negative `limit` stands for the usual `tolerance` and
/// limit. Writes the mean elements (NaN if rejected), with the kind of their last element, and 0 or the reason of
/// rejection (`Rejected`). Null if a kind is unknown.
/// # Safety
/// `field` must point to 7 doubles, `orbits` to `n` orbits, `mean` to `6n` doubles, `kinds` and `status` to `n` integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_new(theory: i32, osculating: i32, field: &[f64; 7], tolerance: f64, limit: i32, n: usize,
    orbits: *const Orbit, mean: *mut [f64; 6], kinds: *mut i32, status: *mut i32, threads: i32) -> *mut Models {
    let orbits = unsafe { slice::from_raw_parts(orbits, n) };
    if orbits.iter().any(|o| anomaly(o).is_none()) { return std::ptr::null_mut(); }
    let (mean, kinds, status) = unsafe { (slice::from_raw_parts_mut(mean, n), slice::from_raw_parts_mut(kinds, n), slice::from_raw_parts_mut(status, n)) };
    let [radius, mu, c @ ..] = *field;
    let field = Zonal { radius, mu, c };
    let search = |usual| if limit < 0 { usual } else { Search { tolerance, limit: limit as u32 } };
    let mut report = |i: usize, model: Result<([f64; 6], Anomaly), Rejected>| match model {
        Ok((m, kind)) => (mean[i], kinds[i], status[i]) = (m, kind as i32, 0),
        Err(e) => (mean[i], kinds[i], status[i]) = ([f64::NAN; 6], 0, e as i32),
    };
    let models = if theory == 0 {
        let search = search(BrouwerLyddane::SEARCH);
        let models = build(orbits, threads, |o, kind| {
            let k = Keplerian::new(o.elements, kind);
            if osculating != 0 { BrouwerLyddane::from_osculating(o.start, k, o.mu, &field, o.m2, search) } else { BrouwerLyddane::from_mean(o.start, k, &field, o.m2) }
        });
        for (i, m) in models.iter().enumerate() { report(i, m.map(|m| (m.mean().elements(), m.mean().kind))); }
        Models::BrouwerLyddane(models)
    } else {
        let search = search(EcksteinHechler::SEARCH);
        let models = build(orbits, threads, |o, kind| {
            let c = Circular::new(o.elements, kind);
            if osculating != 0 { EcksteinHechler::from_osculating(o.start, c, &field, search) } else { EcksteinHechler::from_mean(o.start, c, &field) }
        });
        for (i, m) in models.iter().enumerate() { report(i, m.map(|m| (m.mean().elements(), m.mean().kind))); }
        Models::EcksteinHechler(models)
    };
    Box::into_raw(Box::new(models))
}

fn anomaly(o: &Orbit) -> Option<Anomaly> { Anomaly::from_id(i32::try_from(o.kind).ok()?) }

fn build<M: Clone + Send>(orbits: &[Orbit], threads: i32, model: impl Fn(&Orbit, Anomaly) -> Result<M, Rejected> + Sync) -> Vec<Result<M, Rejected>> {
    let mut models = vec![Err(Rejected::NotConverged); orbits.len()];
    spread(orbits, &mut models, 1, threads.max(1) as usize, |o, out| if let Some(kind) = anomaly(o) { out[0] = model(o, kind) });
    models
}

/// # Safety
/// `models` must come from `orekit_rs_analytical_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_free(models: *mut Models) { drop(unsafe { Box::from_raw(models) }); }

/// States (x, y, z, vx, vy, vz) of every orbit at `m` dates, all dates of the first orbit first. Returns how many
/// states are NaN: those of rejected orbits, and those where the model has left its range.
/// # Safety
/// `dates` must point to `m` dates and `out` to 6 doubles per orbit and date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_states(models: &Models, m: usize, dates: *const Epoch, out: *mut [f64; 6], threads: i32) -> i64 {
    let dates = unsafe { slice::from_raw_parts(dates, m) };
    let threads = threads.max(1) as usize;
    let out = |n: usize| unsafe { slice::from_raw_parts_mut(out, n * m) };
    (match models {
        Models::BrouwerLyddane(models) => propagate(models, dates, out(models.len()), threads),
        Models::EcksteinHechler(models) => propagate(models, dates, out(models.len()), threads),
    }) as i64
}
