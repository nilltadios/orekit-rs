//! 2D short-term encounter probability of collision with derivatives, for the Java bridge.
use super::fields::{for_kind, Numbers, Results, Row};
use crate::collision::field::{FieldEncounter, FieldIntegrator, FieldProbability, IntegratorKind};
use crate::collision::Method;
use crate::math::special::field_erf;
use std::slice;

/// Five inputs per encounter: xm, ym, sigmaX, sigmaY, radius.
const GIVEN: usize = 5;
/// Four output slots per probability: ok flag (1 or 0), value, lower limit, upper limit.
const PROBABILITY: usize = 4;
/// Outputs per item in [`orekit_rs_field_collision_methods`]:
/// 6 default methods + 1 custom Laas + 1 custom Patera + squared Mahalanobis distance (ok, d2).
const RESULTS: usize = 8 * PROBABILITY + 2;
/// Plain double parameters per item: Laas absolute accuracy, Patera integrator relative accuracy, absolute accuracy.
const DOUBLES: usize = 3;
/// Plain integer parameters per item: Laas max terms, Patera integrator kind, min iterations, max iterations, max evaluations.
const INTS: usize = 5;

const METHODS: [Method; 6] = [
    Method::Chan1997,
    Method::Alfriend1999,
    Method::Alfriend1999Max,
    Method::Laas2015,
    Method::Alfano2005,
    Method::Patera2005,
];

const INTEGRATORS: [IntegratorKind; 4] = [
    IntegratorKind::Trapezoid,
    IntegratorKind::Simpson,
    IntegratorKind::MidPoint,
    IntegratorKind::Romberg,
];

/// Shared layout sizes for the Java bridge: 0 inputs, 1 results, 2 double params, 3 int params, 4 slots per probability.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_collision_count(what: i32) -> usize {
    [GIVEN, RESULTS, DOUBLES, INTS, PROBABILITY][what as usize]
}

fn put_probability<T: Row>(p: Option<FieldProbability<T>>, r: &mut Results) {
    match p {
        Some(p) => r.all([T::ONE, p.value, p.lower, p.upper]),
        None => {
            r.put(T::ZERO);
            r.nothing::<T>(3);
        }
    }
}

fn put_one<T: Row>(x: Option<T>, r: &mut Results) {
    match x {
        Some(v) => r.all([T::ONE, v]),
        None => {
            r.put(T::ZERO);
            r.nothing::<T>(1);
        }
    }
}

fn read_encounter<T: Row>(x: &mut Numbers) -> FieldEncounter<T> {
    let [xm, ym, sigma_x, sigma_y, radius] = x.some();
    FieldEncounter { x: xm, y: ym, sigma_x, sigma_y, radius }
}

/// Evaluates all six default 2D probability methods, custom `Laas2015`, custom `Patera2005`, and squared Mahalanobis distance
/// for `n` encounters of the given `FieldKind`.
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_collision_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_collision_methods(
    kind: i32,
    n: usize,
    x: *const f64,
    doubles: *const [f64; DOUBLES],
    ints: *const [i32; INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        doubles: *const [f64; DOUBLES],
        ints: *const [i32; INTS],
        out: *mut f64,
    ) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let doubles = unsafe { slice::from_raw_parts(doubles, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let e = read_encounter::<T>(&mut Numbers(&x[i * given..][..given]));
            let [laas_acc, rel_acc, abs_acc] = doubles[i];
            let [laas_terms, int_kind, min_it, max_it, max_eval] = ints[i];
            let mut r = Results(row);
            for method in METHODS {
                put_probability(e.probability(method), &mut r);
            }
            put_probability(e.laas(laas_acc, laas_terms), &mut r);
            let patera = usize::try_from(int_kind)
                .ok()
                .and_then(|k| INTEGRATORS.get(k).copied())
                .and_then(|k| FieldIntegrator::new(k, rel_acc, abs_acc, min_it, max_it))
                .and_then(|integrator| e.patera_with(integrator, max_eval));
            put_probability(patera, &mut r);
            put_one(e.squared_distance(), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, doubles, ints, out)) }
}

/// Evaluates a single default 2D method (`0..6` in `METHODS` order) on `n` encounters.
/// # Safety
/// `x` must point to `5 * n * T::SIZE` doubles and `out` to `4 * n * T::SIZE` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_collision_method(kind: i32, method: i32, n: usize, x: *const f64, out: *mut f64) -> i32 {
    let Some(&method) = usize::try_from(method).ok().and_then(|k| METHODS.get(k)) else { return 1 };
    unsafe fn run<T: Row>(method: Method, n: usize, x: *const f64, out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, PROBABILITY * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let e = read_encounter::<T>(&mut Numbers(&x[i * given..][..given]));
            let mut r = Results(row);
            put_probability(e.probability(method), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(method, n, x, out)) }
    0
}

/// Evaluates Hipparchus' `Erf.erf(T)` on `n` numbers, writing `[ok, erf(x)]` per item.
/// # Safety
/// `x` must point to `n * T::SIZE` doubles and `out` to `2 * n * T::SIZE` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_erf(kind: i32, n: usize, x: *const f64, out: *mut f64) {
    unsafe fn run<T: Row>(n: usize, x: *const f64, out: *mut f64) {
        let x = unsafe { slice::from_raw_parts(x, n * T::SIZE) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * 2 * T::SIZE) };
        for (i, row) in out.chunks_exact_mut(2 * T::SIZE).enumerate() {
            let v = T::read(&x[i * T::SIZE..]);
            let mut r = Results(row);
            put_one(field_erf(v), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, out)) }
}
