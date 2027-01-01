//! 2D short-term encounter probability of collision, encounter frames, field LOF, field state covariance,
//! and encounter definitions with derivatives, for the Java bridge.
use super::fields::{for_kind, Numbers, Results, Row};
use super::errors::keep;
use super::Context;
use crate::ccsds::File;
use crate::collision::field::{
    FieldEncounter, FieldEncounterLof, FieldIntegrator, FieldProbability, FieldShortTermEncounter2D,
    FieldStateCovariance, IntegratorKind, DEFAULT_ZERO_THRESHOLD,
};
use crate::collision::{Method, Plane};
use crate::coordinates::FieldPlace;
use crate::errors::Error;
use crate::frames::FieldTransform;
use crate::lof::Lof;
use crate::math::special::field_erf;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use std::array::from_fn;
use super::slice;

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

/// Field LOF & EncounterLOF inputs: origin place (9) + other place (9) + vec3 (3) + mat3x3 (9).
const LOF_GIVEN: usize = 30;
/// Field LOF & EncounterLOF outputs:
/// lofA rot (1+4) + lofA tf (1+19) + lofA->lofB tf (1+19) + enc rot (1+4) + enc tf (1+19) + lofA->enc tf (1+19)
/// + enc proj mat (6) + enc proj vec (2) + enc proj mat3 (4).
const LOF_RESULTS: usize = 5 + 20 + 20 + 5 + 20 + 20 + 12;
const LOF_INTS: usize = 3;

/// FieldStateCovariance inputs: orbit values (6) + rates (6) + mu (1) + shift (1) + cov (36) + other place (9).
const COV_GIVEN: usize = 59;
/// FieldStateCovariance outputs: changeType (1+36) + toLof (1+36) + toEncounter (1+36) + toInertial (1+36) + encToLof (1+36)
/// + encToSameEnc (1+36) + encToEqualEnc (1+36) + encToOtherPlane (1+36).
const COV_RESULTS: usize = 8 * 37;
const COV_INTS: usize = 10;

/// FieldShortTermEncounter2D inputs:
/// ref orbit (values 6, rates 6, mu 1, shift 1) + ref cov (36)
/// + other orbit (values 6, rates 6, mu 1, shift 1) + other cov (36)
/// + ref_radius (1) + other_radius (1).
const ENC_GIVEN: usize = 14 + 36 + 14 + 36 + 2;
/// FieldShortTermEncounter2D outputs:
/// ctor ok (1) + time of closest approach since the first date (1) + relPV (1+6) + projFromInertial (1+6) + combTNW (1+36) + combEnc (1+36)
/// + projCov (1+4) + diagCov (1+4) + otherInPlane (1+2) + otherInRotPlane (1+2)
/// + miss (1+1) + d2 (1+1) + d (1+1) + duration (1+1)
/// + 6 default methods (24) + custom Laas (4) + custom Patera (4).
const ENC_RESULTS: usize = 1 + 1 + 7 + 7 + 37 + 37 + 5 + 5 + 3 + 3 + 2 + 2 + 2 + 2 + 6 * PROBABILITY + 2 * PROBABILITY;
/// Plain double params for encounter: tca_tolerance, zero_threshold, laas_acc, rel_acc, abs_acc.
const ENC_DOUBLES: usize = 5;
/// Plain int params for encounter:
/// ref orbit [way, set, angle] (3), ref cov [kind, set_or_lof, angle] (3),
/// other orbit [way, set, angle] (3), other cov [kind, set_or_lof, angle] (3),
/// [plane, laas_terms, int_kind, min_it, max_it, max_eval] (6).
const ENC_INTS: usize = 18;

/// CDM encounter outputs:
/// ctor ok (1) + attractions (2) + params (1+4) + miss (1+1) + d2 (1+1) + duration (1+1)
/// + 6 default methods (24) + custom Patera (4).
const CDM_RESULTS: usize = 1 + 2 + 5 + 2 + 2 + 2 + 6 * PROBABILITY + PROBABILITY;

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

/// Shared layout sizes for Piece 1 Java bridge: 0 inputs, 1 results, 2 double params, 3 int params, 4 slots per probability.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_collision_count(what: i32) -> usize {
    [GIVEN, RESULTS, DOUBLES, INTS, PROBABILITY][what as usize]
}

/// Shared layout sizes for Piece 2 Java bridge:
/// 0 LOF_GIVEN, 1 LOF_RESULTS, 2 LOF_INTS, 3 COV_GIVEN, 4 COV_RESULTS, 5 COV_INTS,
/// 6 ENC_GIVEN, 7 ENC_RESULTS, 8 ENC_DOUBLES, 9 ENC_INTS, 10 CDM_RESULTS.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_encounter_count(what: i32) -> usize {
    [
        LOF_GIVEN, LOF_RESULTS, LOF_INTS, COV_GIVEN, COV_RESULTS, COV_INTS,
        ENC_GIVEN, ENC_RESULTS, ENC_DOUBLES, ENC_INTS, CDM_RESULTS,
    ][what as usize]
}

fn put_probability<E, T: Row>(p: Result<FieldProbability<T>, E>, r: &mut Results) {
    match p {
        Ok(p) => r.all([T::ONE, p.value, p.lower, p.upper]),
        Err(_) => {
            r.put(T::ZERO);
            r.nothing::<T>(3);
        }
    }
}

fn put_one<E, T: Row>(x: Result<T, E>, r: &mut Results) {
    match x {
        Ok(v) => r.all([T::ONE, v]),
        Err(_) => {
            r.put(T::ZERO);
            r.nothing::<T>(1);
        }
    }
}

fn put_arr<E, T: Row, const N: usize>(x: Result<[T; N], E>, r: &mut Results) {
    match x {
        Ok(v) => {
            r.put(T::ONE);
            r.all(v);
        }
        Err(_) => {
            r.put(T::ZERO);
            r.nothing::<T>(N);
        }
    }
}

fn put_mat<E, T: Row, const R: usize, const C: usize>(m: Result<[[T; C]; R], E>, r: &mut Results) {
    match m {
        Ok(v) => {
            r.put(T::ONE);
            for row in v {
                r.all(row);
            }
        }
        Err(_) => {
            r.put(T::ZERO);
            r.nothing::<T>(R * C);
        }
    }
}

fn put_transform<E, T: Row>(t: Result<FieldTransform<T>, E>, r: &mut Results) {
    match t {
        Ok(t) => {
            r.put(T::ONE);
            r.place(t.place);
            r.turn(t.turn);
        }
        Err(_) => {
            r.put(T::ZERO);
            r.nothing::<T>(19);
        }
    }
}

fn read_encounter<T: Row>(x: &mut Numbers) -> FieldEncounter<T> {
    let [xm, ym, sigma_x, sigma_y, radius] = x.some();
    FieldEncounter { x: xm, y: ym, sigma_x, sigma_y, radius }
}

fn read_mat<T: Row, const R: usize, const C: usize>(x: &mut Numbers) -> [[T; C]; R] {
    from_fn(|_| x.some())
}

fn plane_of(code: i32) -> Plane {
    if code == 0 { Plane::Default } else { Plane::Valsecchi }
}

fn lof_of(code: i32) -> Option<Lof> {
    usize::try_from(code).ok().and_then(|k| Lof::ALL.get(k).copied())
}

fn unknown() -> Error { Error::told("no such variables, frame or integrator") }

fn integrator_of(code: i32) -> Result<IntegratorKind, Error> {
    usize::try_from(code).ok().and_then(|k| INTEGRATORS.get(k).copied()).ok_or_else(unknown)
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
) -> Result<FieldOrbit<T>, Error> {
    let variables = Variables::from_ids(set, angle).ok_or_else(unknown)?;
    let at = FieldEpoch::from(date).shifted_by(shift);
    let elements = FieldElements { variables, values };
    match way {
        0 => FieldOrbit::new(elements, at, mu),
        1 => FieldOrbit::with_rates(elements, rates, at, mu),
        _ => {
            let p = crate::coordinates::Triple([values[0], values[1], values[2]]);
            let v = crate::coordinates::Triple([values[3], values[4], values[5]]);
            let a = crate::coordinates::Triple([rates[3], rates[4], rates[5]]);
            FieldOrbit::from_place(variables, FieldPlace { position: p, velocity: v, acceleration: a }, at, mu)
        }
    }
}

fn build_covariance<T: Row>(
    matrix: [[T; 6]; 6],
    epoch: FieldEpoch<T>,
    cov_kind: i32,
    set_or_lof: i32,
    angle: i32,
    other: &FieldOrbit<T>,
) -> Result<FieldStateCovariance<T>, Error> {
    if cov_kind == 0 {
        let variables = Variables::from_ids(set_or_lof, angle).ok_or_else(unknown)?;
        Ok(FieldStateCovariance::in_inertial(matrix, epoch, variables))
    } else if cov_kind == 2 {
        Ok(FieldStateCovariance::in_encounter(matrix, epoch, FieldEncounterLof::new(plane_of(set_or_lof), other.place()?)))
    } else {
        let lof = lof_of(set_or_lof).ok_or_else(unknown)?;
        Ok(FieldStateCovariance::in_lof(matrix, epoch, lof))
    }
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
            let patera = integrator_of(int_kind)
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
            put_one(field_erf(v).ok_or(()), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, out)) }
}

/// Evaluates `LOFType` and `EncounterLOF` rotations, transforms, and collision-plane projections for `n` items.
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_encounter_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_lof(
    kind: i32,
    n: usize,
    x: *const f64,
    ints: *const [i32; LOF_INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(n: usize, x: *const f64, ints: *const [i32; LOF_INTS], out: *mut f64) {
        let (given, results) = (LOF_GIVEN * T::SIZE, LOF_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let origin: FieldPlace<T> = num.place();
            let other: FieldPlace<T> = num.place();
            let vec3 = num.vector();
            let mat3: [[T; 3]; 3] = read_mat(&mut num);
            let [lof_a, lof_b, plane_code] = ints[i];
            let lof_a = lof_of(lof_a).expect("LOF A");
            let lof_b = lof_of(lof_b).expect("LOF B");
            let enc = FieldEncounterLof::new(plane_of(plane_code), other);
            let mut r = Results(row);
            put_arr(lof_a.field_rotation(&origin).map(|q| q.0), &mut r);
            put_transform(lof_a.field_transform(&origin), &mut r);
            put_transform(lof_a.field_transform_to(lof_b, &origin), &mut r);
            put_arr(enc.rotation_from_inertial(origin).map(|q| q.0), &mut r);
            put_transform(enc.transform_from_inertial(origin), &mut r);
            put_transform(enc.transform_from_lof(lof_a, origin), &mut r);
            for prow in enc.projection_matrix() {
                r.all(prow);
            }
            r.all(enc.project_vector(vec3));
            for mrow in enc.project_matrix(&mat3) {
                r.all(mrow);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, ints, out)) }
}

/// Evaluates `FieldStateCovariance` type and frame conversions for `n` items.
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_encounter_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_covariance(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    ints: *const [i32; COV_INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [i64; 2],
        ints: *const [i32; COV_INTS],
        out: *mut f64,
    ) {
        let (given, results) = (COV_GIVEN * T::SIZE, COV_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let mut num = Numbers(&x[i * given..][..given]);
            let values: [T; 6] = num.some();
            let rates: [T; 6] = num.some();
            let mu: T = num.next();
            let shift: T = num.next();
            let mat: [[T; 6]; 6] = read_mat(&mut num);
            let other_pv: FieldPlace<T> = num.place();
            let date = Epoch(TimeOffset { seconds: dates[i][0], attos: dates[i][1] });
            let [way, set, angle, src_kind, src_set_or_lof, src_angle, tgt_set, tgt_angle, tgt_lof, plane_code] = ints[i];
            let mut r = Results(row);
            let Ok(orbit) = build_orbit(values, rates, mu, date, shift, way, set, angle) else {
                for _ in 0..COV_RESULTS / 37 {
                    put_mat::<(), T, 6, 6>(Err(()), &mut r);
                }
                r.end();
                continue;
            };
            let cov = build_covariance(mat, orbit.at, src_kind, src_set_or_lof, src_angle, &orbit).expect("covariance frame");
            let target_vars = Variables::from_ids(tgt_set, tgt_angle).expect("target variables");
            let target_lof = lof_of(tgt_lof).expect("target LOF");
            let enc = FieldEncounterLof::new(plane_of(plane_code), other_pv);
            put_mat(cov.change_type(&orbit, target_vars).map(|c| c.matrix), &mut r);
            put_mat(cov.change_frame_to_lof(&orbit, target_lof).map(|c| c.matrix), &mut r);
            let in_enc = cov.change_frame_to_encounter(&orbit, enc, false);
            put_mat(in_enc.clone().map(|c| c.matrix), &mut r);
            put_mat(cov.change_frame_to_inertial(&orbit).map(|c| c.matrix), &mut r);
            put_mat(in_enc.clone().and_then(|c| c.change_frame_to_lof(&orbit, target_lof)).map(|c| c.matrix), &mut r);
            for (plane, same) in [(plane_code, true), (plane_code, false), (1 - plane_code, false)] {
                let to = FieldEncounterLof::new(plane_of(plane), other_pv);
                put_mat(in_enc.clone().and_then(|c| c.change_frame_to_encounter(&orbit, to, same)).map(|c| c.matrix), &mut r);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out)) }
}

fn read_encounter_def<T: Row>(
    num: &mut Numbers,
    dates: [[i64; 2]; 2],
    tca_tolerance: f64,
    ints: &[i32; ENC_INTS],
) -> Result<FieldShortTermEncounter2D<T>, Error> {
    let ref_vals: [T; 6] = num.some();
    let ref_rates: [T; 6] = num.some();
    let ref_mu: T = num.next();
    let ref_shift: T = num.next();
    let ref_cov_mat: [[T; 6]; 6] = read_mat(num);
    let oth_vals: [T; 6] = num.some();
    let oth_rates: [T; 6] = num.some();
    let oth_mu: T = num.next();
    let oth_shift: T = num.next();
    let oth_cov_mat: [[T; 6]; 6] = read_mat(num);
    let ref_r: T = num.next();
    let oth_r: T = num.next();

    let ref_date = Epoch(TimeOffset { seconds: dates[0][0], attos: dates[0][1] });
    let oth_date = Epoch(TimeOffset { seconds: dates[1][0], attos: dates[1][1] });
    let ref_orbit = build_orbit(ref_vals, ref_rates, ref_mu, ref_date, ref_shift, ints[0], ints[1], ints[2])?;
    let oth_orbit = build_orbit(oth_vals, oth_rates, oth_mu, oth_date, oth_shift, ints[6], ints[7], ints[8])?;
    let ref_cov = build_covariance(ref_cov_mat, ref_orbit.at, ints[3], ints[4], ints[5], &oth_orbit)?;
    let oth_cov = build_covariance(oth_cov_mat, oth_orbit.at, ints[9], ints[10], ints[11], &ref_orbit)?;
    FieldShortTermEncounter2D::with_radii(
        ref_orbit, ref_cov, ref_r, oth_orbit, oth_cov, oth_r, plane_of(ints[12]), tca_tolerance,
    )
}

/// Evaluates all `FieldShortTermEncounter2DDefinition` methods and all 2D collision probability methods from encounters.
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_encounter_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_encounters(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [[i64; 2]; 2],
    doubles: *const [f64; ENC_DOUBLES],
    ints: *const [i32; ENC_INTS],
    out: *mut f64,
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [[i64; 2]; 2],
        doubles: *const [f64; ENC_DOUBLES],
        ints: *const [i32; ENC_INTS],
        out: *mut f64,
    ) {
        let (given, results) = (ENC_GIVEN * T::SIZE, ENC_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let doubles = unsafe { slice::from_raw_parts(doubles, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let [tca_tol, zero_tol, laas_acc, rel_acc, abs_acc] = doubles[i];
            let p_ints = &ints[i];
            let [laas_terms, int_kind, min_it, max_it, max_eval] = [p_ints[13], p_ints[14], p_ints[15], p_ints[16], p_ints[17]];
            let mut r = Results(row);
            let Ok(def) = read_encounter_def::<T>(&mut Numbers(&x[i * given..][..given]), dates[i], tca_tol, p_ints) else {
                r.put(T::ZERO);
                r.nothing::<T>(ENC_RESULTS - 1);
                r.end();
                continue;
            };
            r.put(T::ONE);
            r.put(def.tca.since_epoch(Epoch(TimeOffset { seconds: dates[i][0][0], attos: dates[i][0][1] })));
            put_arr(def.relative_pv().map(|pv| [pv.position.0[0], pv.position.0[1], pv.position.0[2], pv.velocity.0[0], pv.velocity.0[1], pv.velocity.0[2]]), &mut r);
            put_mat(def.projection_matrix_from_inertial(), &mut r);
            put_mat(def.combined_covariance_in_tnw().map(|c| c.matrix), &mut r);
            put_mat(def.combined_covariance_in_encounter().map(|c| c.matrix), &mut r);
            put_mat(def.projected_covariance(), &mut r);
            put_mat(def.projected_and_diagonalized_covariance(), &mut r);
            put_arr(def.other_position_in_plane(), &mut r);
            put_arr(def.other_position_in_rotated_plane(zero_tol), &mut r);
            put_one(def.miss_distance(), &mut r);
            put_one(def.squared_mahalanobis_distance(zero_tol), &mut r);
            put_one(def.mahalanobis_distance(zero_tol), &mut r);
            put_one(def.coppola_duration(), &mut r);
            for method in METHODS {
                put_probability(def.probability(method, zero_tol), &mut r);
            }
            put_probability(def.laas(laas_acc, laas_terms, zero_tol), &mut r);
            let patera = integrator_of(int_kind)
                .and_then(|k| FieldIntegrator::new(k, rel_acc, abs_acc, min_it, max_it))
                .and_then(|integrator| def.patera_with(integrator, max_eval, zero_tol));
            put_probability(patera, &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, doubles, ints, out)) }
}

/// Evaluates `FieldShortTermEncounter2D::to_encounter()` on `n` encounter items, writing
/// `[ok, x, y, sigma_x, sigma_y, miss, d2, duration, the matrix from the inertial axes to the plane by rows]` per item (plain `f64`).
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_encounter_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_encounter_to_plain(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [[i64; 2]; 2],
    doubles: *const [f64; ENC_DOUBLES],
    ints: *const [i32; ENC_INTS],
    out: *mut [f64; 14],
) {
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [[i64; 2]; 2],
        doubles: *const [f64; ENC_DOUBLES],
        ints: *const [i32; ENC_INTS],
        out: *mut [f64; 14],
    ) {
        let given = ENC_GIVEN * T::SIZE;
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let doubles = unsafe { slice::from_raw_parts(doubles, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n) };
        for i in 0..n {
            out[i] = [f64::NAN; 14];
            out[i][0] = 0.0;
            let [tca_tol, zero_tol, ..] = doubles[i];
            let Ok(def) = read_encounter_def::<T>(&mut Numbers(&x[i * given..][..given]), dates[i], tca_tol, &ints[i]) else {
                continue;
            };
            let Ok((passage, radius)) = def.to_encounter() else {
                continue;
            };
            out[i][0] = 1.0;
            if let Ok(e) = passage.encounter(radius, zero_tol) {
                out[i][1] = e.x;
                out[i][2] = e.y;
                out[i][3] = e.sigma_x;
                out[i][4] = e.sigma_y;
            }
            out[i][5] = passage.miss_distance();
            out[i][8..].copy_from_slice(passage.projection().unwrap_or([[f64::NAN; 3]; 2]).as_flattened());
            if let Ok(d2) = passage.squared_distance(zero_tol) {
                out[i][6] = d2;
            }
            if let Ok(dur) = passage.duration(radius) {
                out[i][7] = dur;
            }
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, doubles, ints, out)) }
}

/// Evaluates a single default 2D probability method (`0..6`) from `n` full encounter definitions (for timing).
/// # Safety
/// The arrays must have `n` items of the sizes returned by [`orekit_rs_field_encounter_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_encounter_method(
    kind: i32,
    method: i32,
    n: usize,
    x: *const f64,
    dates: *const [[i64; 2]; 2],
    doubles: *const [f64; ENC_DOUBLES],
    ints: *const [i32; ENC_INTS],
    out: *mut f64,
) -> i32 {
    let Some(&method) = usize::try_from(method).ok().and_then(|k| METHODS.get(k)) else { return 1 };
    unsafe fn run<T: Row>(
        method: Method,
        n: usize,
        x: *const f64,
        dates: *const [[i64; 2]; 2],
        doubles: *const [f64; ENC_DOUBLES],
        ints: *const [i32; ENC_INTS],
        out: *mut f64,
    ) {
        let (given, results) = (ENC_GIVEN * T::SIZE, PROBABILITY * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n) };
        let doubles = unsafe { slice::from_raw_parts(doubles, n) };
        let ints = unsafe { slice::from_raw_parts(ints, n) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * results) };
        for (i, row) in out.chunks_exact_mut(results).enumerate() {
            let [tca_tol, zero_tol, ..] = doubles[i];
            let mut r = Results(row);
            let prob = read_encounter_def::<T>(&mut Numbers(&x[i * given..][..given]), dates[i], tca_tol, &ints[i])
                .and_then(|def| def.probability(method, zero_tol));
            put_probability(prob, &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(method, n, x, dates, doubles, ints, out)) }
    0
}

/// Evaluates encounter parameters and all 2D probability methods (plus custom `Patera2005`) from a parsed CDM with field radii.
/// Returns 0 on success (encounter built from CDM), -1 if the file is not a CDM or cannot build a conjunction.
/// # Safety
/// `attractions` are those of the centers that the message names. `radii` must point to `2 * T::SIZE` doubles (`[primary_radius, secondary_radius]`) and `out` to `CDM_RESULTS * T::SIZE` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_cdm_encounter(
    ctx: &Context,
    file: &File,
    kind: i32,
    plane: i32,
    zero_threshold: f64,
    int_kind: i32,
    min_it: i32,
    max_it: i32,
    rel_acc: f64,
    abs_acc: f64,
    max_eval: i32,
    attractions: &[f64; 2],
    radii: *const f64,
    out: *mut f64,
) -> i32 {
    let File::Cdm(cdm) = file else { return -1 };
    unsafe fn run<T: Row>(
        ctx: &Context,
        cdm: &crate::ccsds::Cdm,
        plane: Plane,
        zero: f64,
        int_kind: i32,
        min_it: i32,
        max_it: i32,
        rel_acc: f64,
        abs_acc: f64,
        max_eval: i32,
        attractions: [f64; 2],
        radii: *const f64,
        out: *mut f64,
    ) -> i32 {
        let radii = unsafe { slice::from_raw_parts(radii, 2 * T::SIZE) };
        let mut num = Numbers(radii);
        let r1: T = num.next();
        let r2: T = num.next();
        let out = unsafe { slice::from_raw_parts_mut(out, CDM_RESULTS * T::SIZE) };
        let mut r = Results(out);
        let Ok(def) = FieldShortTermEncounter2D::from_cdm(cdm, &ctx.earth, attractions, r1 + r2, plane).map_err(keep) else {
            r.put(T::ZERO);
            r.nothing::<T>(CDM_RESULTS - 1);
            r.end();
            return -1;
        };
        r.put(T::ONE);
        r.all([def.reference.mu, def.other.mu]);
        put_arr(def.encounter_parameters(zero).map(|e| [e.x, e.y, e.sigma_x, e.sigma_y]), &mut r);
        put_one(def.miss_distance(), &mut r);
        put_one(def.squared_mahalanobis_distance(zero), &mut r);
        put_one(def.coppola_duration(), &mut r);
        for method in METHODS {
            put_probability(def.probability(method, zero), &mut r);
        }
        let patera = integrator_of(int_kind)
            .and_then(|k| FieldIntegrator::new(k, rel_acc, abs_acc, min_it, max_it))
            .and_then(|integrator| def.patera_with(integrator, max_eval, zero));
        put_probability(patera, &mut r);
        r.end();
        0
    }
    unsafe { for_kind!(kind, run(ctx, cdm, plane_of(plane), zero_threshold, int_kind, min_it, max_it, rel_acc, abs_acc, max_eval, *attractions, radii, out)) }
}

/// Evaluates a single default 2D probability method (`0..6`) from a parsed CDM with a field combined radius (for timing).
/// # Safety
/// `radius` must point to `T::SIZE` doubles and `out` to `4 * T::SIZE` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_cdm_method(
    ctx: &Context,
    file: &File,
    kind: i32,
    method: i32,
    radius: *const f64,
    out: *mut f64,
) -> i32 {
    let File::Cdm(cdm) = file else { return -1 };
    let Some(&method) = usize::try_from(method).ok().and_then(|k| METHODS.get(k)) else { return -1 };
    unsafe fn run<T: Row>(ctx: &Context, cdm: &crate::ccsds::Cdm, method: Method, radius: *const f64, out: *mut f64) -> i32 {
        let radius = T::read(unsafe { slice::from_raw_parts(radius, T::SIZE) });
        let out = unsafe { slice::from_raw_parts_mut(out, PROBABILITY * T::SIZE) };
        let mut r = Results(out);
        let Ok(def) = FieldShortTermEncounter2D::from_cdm(cdm, &ctx.earth, [3.986004418e14; 2], radius, Plane::Default).map_err(keep) else {
            put_probability::<(), T>(Err(()), &mut r);
            r.end();
            return -1;
        };
        put_probability(def.probability(method, DEFAULT_ZERO_THRESHOLD), &mut r);
        r.end();
        0
    }
    unsafe { for_kind!(kind, run(ctx, cdm, method, radius, out)) }
}
