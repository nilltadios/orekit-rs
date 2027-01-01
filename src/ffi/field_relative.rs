//! C interface for Piece 3: field relative motion (`FieldClohessyWiltshire*` and `FieldYamanakaAnkersen*`).
use super::fields::{for_kind, Numbers, Results, Row};
use crate::coordinates::{FieldPlace, Triple};
use crate::lof::Lof;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::Variables;
use crate::relative::field::{
    cw_rendezvous, ya_rendezvous, FieldClohessyWiltshireMatrices, FieldClohessyWiltshireProvider,
    FieldYamanakaAnkersenMatrices, FieldYamanakaAnkersenProvider,
};
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use super::slice;

const CW_MAT_GIVEN: usize = 9;
const CW_MAT_RESULTS: usize = 43;
const YA_MAT_GIVEN: usize = 13;
const YA_MAT_RESULTS: usize = 27;
const PROV_GIVEN: usize = 53;
const PROV_RESULTS: usize = 33;
const PROV_INTS: usize = 12;
const RDV_GIVEN: usize = 34;
const RDV_RESULTS: usize = 7;
const RDV_INTS: usize = 5;

/// Sizes of inputs and results for the field relative-motion FFI functions.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_relative_count(what: i32) -> usize {
    match what {
        0 => CW_MAT_GIVEN,
        1 => CW_MAT_RESULTS,
        2 => YA_MAT_GIVEN,
        3 => YA_MAT_RESULTS,
        4 => PROV_GIVEN,
        5 => PROV_RESULTS,
        6 => PROV_INTS,
        7 => RDV_GIVEN,
        8 => RDV_RESULTS,
        9 => RDV_INTS,
        _ => 0,
    }
}

fn lof_of(code: i32) -> Option<Lof> {
    usize::try_from(code).ok().and_then(|k| Lof::ALL.get(k).copied())
}

fn epoch_of(parts: [i64; 2]) -> Epoch {
    Epoch(TimeOffset { seconds: parts[0], attos: parts[1] })
}

#[allow(clippy::too_many_arguments)]
fn build_orbit<T: Row>(
    values: [T; 6],
    rates: [T; 6],
    mu: T,
    date: Epoch,
    shift: T,
    way: i32,
    set: i32,
    angle: i32,
) -> Option<FieldOrbit<T>> {
    let variables = Variables::from_ids(set, angle)?;
    let at = FieldEpoch::from(date).shifted_by(shift);
    let elements = FieldElements { variables, values };
    match way {
        0 => FieldOrbit::new(elements, at, mu).ok(),
        1 => FieldOrbit::with_rates(elements, rates, at, mu).ok(),
        2 => {
            let place = FieldPlace {
                position: Triple([values[0], values[1], values[2]]),
                velocity: Triple([values[3], values[4], values[5]]),
                acceleration: Triple([rates[3], rates[4], rates[5]]),
            };
            FieldOrbit::from_place(variables, place, at, mu).ok()
        }
        _ => None,
    }
}

fn read_orbit<T: Row>(num: &mut Numbers<'_>, date: [i64; 2], way: i32, set: i32, angle: i32) -> Option<FieldOrbit<T>> {
    let values: [T; 6] = num.some();
    let rates: [T; 6] = num.some();
    let mu: T = num.next();
    let shift: T = num.next();
    build_orbit(values, rates, mu, epoch_of(date), shift, way, set, angle)
}

fn read_stamped<T: Row>(num: &mut Numbers<'_>, date: [i64; 2]) -> crate::coordinates::StampedPlace<T> {
    let shift: T = num.next();
    let p: [T; 3] = num.some();
    let v: [T; 3] = num.some();
    let a: [T; 3] = num.some();
    FieldPlace { position: Triple(p), velocity: Triple(v), acceleration: Triple(a) }
        .at(FieldEpoch::from(epoch_of(date)).shifted_by(shift))
}

fn put_mat<T: Row, const R: usize, const C: usize>(m: &[[T; C]; R], r: &mut Results<'_>) {
    for row in m {
        for &v in row {
            r.put(v);
        }
    }
}

fn put_stamped_opt<T: Row>(s: Option<crate::coordinates::StampedPlace<T>>, base: Epoch, r: &mut Results<'_>) {
    if let Some(s) = s {
        r.put(T::ONE);
        for v in s.place.position.0 { r.put(v); }
        for v in s.place.velocity.0 { r.put(v); }
        for v in s.place.acceleration.0 { r.put(v); }
        r.put(s.at.since(&FieldEpoch::from(base)));
    } else {
        r.put(T::ZERO);
        r.nothing::<T>(10);
    }
}

/// Evaluates `FieldClohessyWiltshireEquations` and `FieldClohessyWiltshireMatrices.transform` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_cw_matrices(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(n: usize, x: *const f64, dates: *const [i64; 2], out: *mut f64) {
        let (given, results) = (CW_MAT_GIVEN * T::SIZE, CW_MAT_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let dt: T = num.next();
            let mean_motion: T = num.next();
            let shift: T = num.next();
            let p: [T; 3] = num.some();
            let v: [T; 3] = num.some();
            let base = epoch_of(dates[i]);
            let pvt = FieldPlace::new(Triple(p), Triple(v)).at(FieldEpoch::from(base).shifted_by(shift));
            let m = FieldClohessyWiltshireMatrices::compute(dt, mean_motion);
            let t = m.transform_stamped(pvt);
            let mut r = Results(row);
            put_mat(&m.phi_rr, &mut r);
            put_mat(&m.phi_rv, &mut r);
            put_mat(&m.phi_vr, &mut r);
            put_mat(&m.phi_vv, &mut r);
            for c in t.place.position.0 { r.put(c); }
            for c in t.place.velocity.0 { r.put(c); }
            r.put(t.at.since(&FieldEpoch::from(base)));
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, out)) }
}

/// Evaluates `FieldYamanakaAnkersenEquations` and `FieldYamanakaAnkersenMatrices.transform` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_ya_matrices(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(n: usize, x: *const f64, dates: *const [i64; 2], out: *mut f64) {
        let (given, results) = (YA_MAT_GIVEN * T::SIZE, YA_MAT_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let dt: T = num.next();
            let a: T = num.next();
            let e: T = num.next();
            let nu0: T = num.next();
            let nu: T = num.next();
            let mu: T = num.next();
            let shift: T = num.next();
            let p: [T; 3] = num.some();
            let v: [T; 3] = num.some();
            let base = epoch_of(dates[i]);
            let pvt = FieldPlace::new(Triple(p), Triple(v)).at(FieldEpoch::from(base).shifted_by(shift));
            let m = FieldYamanakaAnkersenMatrices::compute(dt, a, e, nu0, nu, mu);
            let t = m.transform_stamped(pvt, nu0, nu, e, a, mu);
            let mut r = Results(row);
            put_mat(&m.in_plane, &mut r);
            put_mat(&m.out_plane, &mut r);
            for c in t.place.position.0 { r.put(c); }
            for c in t.place.velocity.0 { r.put(c); }
            r.put(t.at.since(&FieldEpoch::from(base)));
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, out)) }
}

/// Evaluates `FieldClohessyWiltshireProvider` and `FieldYamanakaAnkersenProvider` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_relative_provider(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [[i64; 2]; 4],
    ints: *const [i32; PROV_INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [[i64; 2]; 4],
        ints: *const [i32; PROV_INTS],
        out: *mut f64,
    ) {
        let (given, results) = (PROV_GIVEN * T::SIZE, PROV_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let d = dates[i];
            let p_i = ints[i];
            let [theory, inertial, op] = [p_i[0], p_i[1], p_i[2]];
            let t0 = read_orbit::<T>(&mut num, d[0], p_i[3], p_i[4], p_i[5]);
            let chaser = read_stamped::<T>(&mut num, d[1]);
            let up = read_orbit::<T>(&mut num, d[2], p_i[6], p_i[7], p_i[8]);
            let query = read_orbit::<T>(&mut num, d[3], p_i[9], p_i[10], p_i[11]);
            let extra_nu: T = num.next();

            let mut r = Results(row);
            let (Some(t0), Some(query)) = (t0, query) else {
                r.put(T::ZERO);
                r.nothing::<T>(PROV_RESULTS - 1);
                r.end();
                continue;
            };
            let chaser_base = epoch_of(d[1]);
            let query_base = epoch_of(d[3]);
            if theory == 0 {
                let prov = if op >= 3 {
                    let mut p = FieldClohessyWiltshireProvider::from_target(t0);
                    if op == 3 { p.set_initial_chaser_lof(chaser); }
                    Some(p)
                } else if inertial != 0 {
                    FieldClohessyWiltshireProvider::from_inertial(t0, chaser).ok()
                } else {
                    Some(FieldClohessyWiltshireProvider::new(t0, chaser))
                };
                let Some(mut prov) = prov else {
                    r.put(T::ZERO);
                    r.nothing::<T>(PROV_RESULTS - 1);
                    r.end();
                    continue;
                };
                if op == 1 {
                    let Some(up) = up else {
                        r.put(T::ZERO);
                        r.nothing::<T>(PROV_RESULTS - 1);
                        r.end();
                        continue;
                    };
                    prov.set_target_orbit(up);
                }
                let init = prov.initial_chaser_lof();
                r.put(T::ONE);
                for c in init.place.position.0 { r.put(c); }
                for c in init.place.velocity.0 { r.put(c); }
                for c in init.place.acceleration.0 { r.put(c); }
                r.put(init.at.since(&FieldEpoch::from(chaser_base)));
                put_stamped_opt(Some(prov.extract_chaser_pvt(&query)), query_base, &mut r);
                put_stamped_opt(prov.extract_chaser_pvt_inertial(&query).ok(), query_base, &mut r);
            } else {
                let prov = if op >= 3 {
                    let mut p = FieldYamanakaAnkersenProvider::from_target(t0);
                    if op == 3 { p.set_initial_chaser_lof(chaser); }
                    Some(p)
                } else if inertial != 0 {
                    FieldYamanakaAnkersenProvider::from_inertial(t0, chaser).ok()
                } else {
                    Some(FieldYamanakaAnkersenProvider::new(t0, chaser))
                };
                let Some(mut prov) = prov else {
                    r.put(T::ZERO);
                    r.nothing::<T>(PROV_RESULTS - 1);
                    r.end();
                    continue;
                };
                if op == 1 {
                    let Some(up) = up else {
                        r.put(T::ZERO);
                        r.nothing::<T>(PROV_RESULTS - 1);
                        r.end();
                        continue;
                    };
                    prov.set_target_orbit(up);
                } else if op == 2 && prov.set_target_true_anomaly(extra_nu).is_err() {
                    r.put(T::ZERO);
                    r.nothing::<T>(PROV_RESULTS - 1);
                    r.end();
                    continue;
                }
                let init = prov.initial_chaser_lof();
                r.put(T::ONE);
                for c in init.place.position.0 { r.put(c); }
                for c in init.place.velocity.0 { r.put(c); }
                for c in init.place.acceleration.0 { r.put(c); }
                r.put(init.at.since(&FieldEpoch::from(chaser_base)));
                put_stamped_opt(prov.extract_chaser_pvt(&query).ok(), query_base, &mut r);
                put_stamped_opt(prov.extract_chaser_pvt_inertial(&query).ok(), query_base, &mut r);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out)) }
}

/// Evaluates `FieldClohessyWiltshireRendezVous` and `FieldYamanakaAnkersenRendezVous` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_relative_rendezvous(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [[i64; 2]; 3],
    ints: *const [i32; RDV_INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [[i64; 2]; 3],
        ints: *const [i32; RDV_INTS],
        out: *mut f64,
    ) {
        let (given, results) = (RDV_GIVEN * T::SIZE, RDV_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let d = dates[i];
            let [theory, lof_code, way, set, angle] = ints[i];
            let target = read_orbit::<T>(&mut num, d[0], way, set, angle);
            let initial = read_stamped::<T>(&mut num, d[1]);
            let final_ = read_stamped::<T>(&mut num, d[2]);
            let mut r = Results(row);
            let res = target.and_then(|t| {
                let lof = lof_of(lof_code)?;
                if theory == 0 {
                    cw_rendezvous(initial, final_, lof, &t).ok()
                } else {
                    ya_rendezvous(initial, final_, lof, &t).ok()
                }
            });
            if let Some([v0, vf]) = res {
                r.put(T::ONE);
                for c in v0.0 { r.put(c); }
                for c in vf.0 { r.put(c); }
            } else {
                r.put(T::ZERO);
                r.nothing::<T>(6);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out)) }
}

/// Benchmarks CW or YA provider extraction across `n` target states (`theory`: 0 = CW, 1 = YA).
/// # Safety
/// `target_x` holds 14 scalars (orbit0), `chaser_x` holds 10 scalars (initial PVT in LOF), `dts` holds `n` shifts,
/// and `out` holds `6 * n * T::SIZE` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_relative_bench_provider(
    kind: i32,
    theory: i32,
    n: usize,
    target_x: *const f64,
    base_date: *const [i64; 2],
    chaser_x: *const f64,
    dts: *const f64,
    out: *mut f64,
) -> i32 {
    unsafe fn run<T: Row>(
        theory: i32,
        n: usize,
        target_x: *const f64,
        base_date: [i64; 2],
        chaser_x: *const f64,
        dts: *const f64,
        out: *mut f64,
    ) -> i32 {
        let target_x = unsafe { slice::from_raw_parts(target_x, 14 * T::SIZE) };
        let chaser_x = unsafe { slice::from_raw_parts(chaser_x, 10 * T::SIZE) };
        let dts = unsafe { slice::from_raw_parts(dts, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * 6 * T::SIZE) };
        let Some(target) = read_orbit::<T>(&mut Numbers(target_x), base_date, 0, 1, 2) else { return -1 };
        let chaser = read_stamped::<T>(&mut Numbers(chaser_x), base_date);
        if theory == 0 {
            let prov = FieldClohessyWiltshireProvider::new(target.clone(), chaser);
            for (i, row) in out.chunks_exact_mut(6 * T::SIZE).enumerate() {
                let Ok(st) = target.shifted(dts[i]) else { return -1 };
                let Ok(pv) = prov.extract_chaser_pvt_inertial(&st) else { return -1 };
                let mut r = Results(row);
                for c in pv.place.position.0 { r.put(c); }
                for c in pv.place.velocity.0 { r.put(c); }
                r.end();
            }
        } else {
            let prov = FieldYamanakaAnkersenProvider::new(target.clone(), chaser);
            for (i, row) in out.chunks_exact_mut(6 * T::SIZE).enumerate() {
                let Ok(st) = target.shifted(dts[i]) else { return -1 };
                let Ok(pv) = prov.extract_chaser_pvt_inertial(&st) else { return -1 };
                let mut r = Results(row);
                for c in pv.place.position.0 { r.put(c); }
                for c in pv.place.velocity.0 { r.put(c); }
                r.end();
            }
        }
        0
    }
    let date = unsafe { *base_date };
    unsafe { for_kind!(kind, run(theory, n, target_x, date, chaser_x, dts, out)) }
}
