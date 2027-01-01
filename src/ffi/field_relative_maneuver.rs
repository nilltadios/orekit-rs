//! C interface for relative motion with derivatives: maneuvers, forced motions, maneuver computer,
//! and natural circumnavigation (`FieldAbstractRelativeManeuver`, `FieldClohessyWiltshireManeuver`,
//! `FieldYamanakaAnkersenManeuver`, `FieldRelativeManeuverComputer`, `FieldCWTheory`,
//! `FieldYATheory`, `FieldCircularMotion`, `FieldLinearMotion`, `FieldTearDropMotion`,
//! `FieldCustomMotion`, `FieldCWNaturalCircumnavigation`, `FieldCoEllipticNaturalCircumnavigation`).
use super::fields::{for_kind, Numbers, Results, Row};
use crate::coordinates::{FieldPlace, StampedPlace, Triple};
use crate::lof::Lof;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::relative::field::{FieldClohessyWiltshireProvider, FieldYamanakaAnkersenProvider};
use crate::relative::field_maneuver::{
    convert_to_impulse_maneuver, forced_maneuvers, waypoints_in_lof, FieldCircularMotion,
    FieldCustomMotion, FieldLinearMotion, FieldNaturalCircumnavigation, FieldRelativeManeuver,
    FieldRelativeProviderKind, FieldTearDropMotion,
};
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use super::slice;

const MAN_GIVEN: usize = 56;
const MAN_DATES: usize = 5;
const MAN_INTS: usize = 11;
const MAN_OUT_INTS: usize = 7;
const MAN_OUT_DATES: usize = 4;
const MAN_RESULTS: usize = 56;

const MAX_WP: usize = 24;
const FORCED_GIVEN: usize = 94;
const FORCED_DATES: usize = 9;
const FORCED_INTS: usize = 10;
const FORCED_OUT_INTS: usize = 4;
const FORCED_OUT_DATES: usize = 2 * MAX_WP;
const FORCED_RESULTS: usize = 1 + 2 * MAX_WP * 10 + 3;

const MAX_MAN: usize = 12;
const COMP_GIVEN: usize = 112;
const COMP_DATES: usize = 10;
const COMP_INTS: usize = 16;
const COMP_OUT_INTS: usize = 6 + 2 * MAX_MAN;
const COMP_OUT_DATES: usize = 1 + 2 * MAX_MAN;
const COMP_RESULTS: usize = 17 + MAX_MAN * 4 + MAX_MAN * 6;

const NAT_GIVEN: usize = 20;
const NAT_DATES: usize = 2;
const NAT_INTS: usize = 6;
const NAT_OUT_INTS: usize = 5;
const NAT_OUT_DATES: usize = 2;
const NAT_RESULTS: usize = 27;

/// Sizes of inputs and results of the functions below.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_relative_maneuver_count(what: i32) -> usize {
    match what {
        0 => MAN_GIVEN,
        1 => MAN_DATES,
        2 => MAN_INTS,
        3 => MAN_OUT_INTS,
        4 => MAN_OUT_DATES,
        5 => MAN_RESULTS,
        6 => MAX_WP,
        7 => FORCED_GIVEN,
        8 => FORCED_DATES,
        9 => FORCED_INTS,
        10 => FORCED_OUT_INTS,
        11 => FORCED_OUT_DATES,
        12 => FORCED_RESULTS,
        13 => MAX_MAN,
        14 => COMP_GIVEN,
        15 => COMP_DATES,
        16 => COMP_INTS,
        17 => COMP_OUT_INTS,
        18 => COMP_OUT_DATES,
        19 => COMP_RESULTS,
        20 => NAT_GIVEN,
        21 => NAT_DATES,
        22 => NAT_INTS,
        23 => NAT_OUT_INTS,
        24 => NAT_OUT_DATES,
        25 => NAT_RESULTS,
        _ => 0,
    }
}

fn lof_of(code: i32) -> Option<Lof> {
    usize::try_from(code).ok().and_then(|k| Lof::ALL.get(k).copied())
}

fn lof_code(lof: Lof) -> i32 {
    Lof::ALL.iter().position(|&x| x == lof).map_or(-1, |i| i as i32)
}

fn epoch_of(parts: [i64; 2]) -> Epoch {
    Epoch(TimeOffset { seconds: parts[0], attos: parts[1] })
}

fn date_parts(e: Epoch) -> [i64; 2] {
    [e.0.seconds, e.0.attos]
}

fn vars_ids(v: Variables) -> (i32, i32) {
    let aid = |a: Anomaly| match a {
        Anomaly::Mean => 0,
        Anomaly::Eccentric => 1,
        Anomaly::True => 2,
    };
    match v {
        Variables::Cartesian => (0, -1),
        Variables::Keplerian(a) => (1, aid(a)),
        Variables::Circular(a) => (2, aid(a)),
        Variables::Equinoctial(a) => (3, aid(a)),
    }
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

fn read_stamped<T: Row>(num: &mut Numbers<'_>, date: [i64; 2]) -> StampedPlace<T> {
    let shift: T = num.next();
    let p: [T; 3] = num.some();
    let v: [T; 3] = num.some();
    let a: [T; 3] = num.some();
    FieldPlace { position: Triple(p), velocity: Triple(v), acceleration: Triple(a) }
        .at(FieldEpoch::from(epoch_of(date)).shifted_by(shift))
}

fn field_shift<T: Row>(at: &FieldEpoch<T>) -> T {
    at.since(&FieldEpoch::from(at.date))
}

fn put_stamped<T: Row>(s: StampedPlace<T>, date_slot: &mut [i64; 2], r: &mut Results<'_>) {
    *date_slot = date_parts(s.at.date);
    r.put(field_shift(&s.at));
    for c in s.place.position.0 { r.put(c); }
    for c in s.place.velocity.0 { r.put(c); }
    for c in s.place.acceleration.0 { r.put(c); }
}

fn put_stamped_nan<T: Row>(date_slot: &mut [i64; 2], r: &mut Results<'_>) {
    *date_slot = [0, 0];
    r.nothing::<T>(10);
}

/// Writes 17 field scalars for an orbit: date shift, stored `mu`, 6 stored elements, and PV+acc (9).
fn put_orbit<T: Row>(o: &FieldOrbit<T>, ids: &mut [i32], date_slot: &mut [i64; 2], r: &mut Results<'_>) {
    let (s, a) = vars_ids(o.variables);
    ids.copy_from_slice(&[s, a]);
    *date_slot = date_parts(o.at.date);
    r.put(field_shift(&o.at));
    r.put(o.mu);
    for v in o.values { r.put(v); }
    if let Ok(p) = o.place() {
        for c in p.position.0 { r.put(c); }
        for c in p.velocity.0 { r.put(c); }
        for c in p.acceleration.0 { r.put(c); }
    } else {
        r.nothing::<T>(9);
    }
}

fn put_orbit_nan<T: Row>(ids: &mut [i32], date_slot: &mut [i64; 2], r: &mut Results<'_>) {
    ids.fill(-1);
    *date_slot = [0, 0];
    r.nothing::<T>(17);
}

/// Builds waypoints and native LOF from the 80-scalar + 8-date forced-motion payload.
/// Returns `Some((native_lof, period_opt, waypoints_opt))` where `None` means constructor refused
/// and `waypoints_opt == None` means constructor succeeded (so `native_lof` exists) but `waypoints()` failed.
fn eval_forced<T: Row>(
    motion_kind: i32,
    native_lof_code: i32,
    param_a: i32,
    param_b: i32,
    flag: i32,
    payload_x: &[f64],
    payload_dates: &[[i64; 2]],
) -> Option<(Lof, Option<T>, Option<Vec<StampedPlace<T>>>)> {
    let mut num = Numbers(payload_x);
    match motion_kind {
        0 => {
            let start_shift: T = num.next();
            let center: [T; 3] = num.some();
            let radius: T = num.next();
            let inc: T = num.next();
            let raan: T = num.next();
            let duration: T = num.next();
            let start_angle: T = num.next();
            let start_date = FieldEpoch::from(epoch_of(payload_dates[0])).shifted_by(start_shift);
            let m = FieldCircularMotion::new(
                start_date,
                Triple(center),
                radius,
                inc,
                raan,
                duration,
                param_a,
                param_b,
                start_angle,
                flag != 0,
            ).ok()?;
            let wps = m.waypoints().ok();
            Some((m.lof(), None, wps))
        }
        1 => {
            let init_pvt = read_stamped::<T>(&mut num, payload_dates[0]);
            let final_pvt = read_stamped::<T>(&mut num, payload_dates[1]);
            let lof = lof_of(native_lof_code)?;
            let m = FieldLinearMotion::new(init_pvt, param_a, final_pvt, lof).ok()?;
            let wps = m.waypoints();
            Some((m.lof(), None, Some(wps)))
        }
        2 => {
            let mm: T = num.next();
            let turn: T = num.next();
            let man: T = num.next();
            let inj_shift: T = num.next();
            let tol: T = num.next();
            let inj_date = FieldEpoch::from(epoch_of(payload_dates[0])).shifted_by(inj_shift);
            let m = FieldTearDropMotion::new(mm, turn, man, param_a, inj_date).ok()?
                .with_tolerance(tol.value())
                .with_max_iterations(param_b);
            let period = m.compute_relative_orbital_period().ok();
            let wps = m.waypoints().ok();
            Some((m.lof(), period, wps))
        }
        3 => {
            let lof = lof_of(native_lof_code)?;
            let count = usize::try_from(param_a).ok()?.min(8);
            let mut pts = Vec::with_capacity(count);
            for k in 0..count {
                pts.push(read_stamped::<T>(&mut num, payload_dates[k]));
            }
            let m = FieldCustomMotion::new(pts, lof);
            let wps = m.waypoints();
            Some((m.lof(), None, Some(wps)))
        }
        _ => None,
    }
}

/// Evaluates `FieldClohessyWiltshireManeuver` and `FieldYamanakaAnkersenManeuver` (`init`, `resetState`,
/// stored provider state, and post-maneuver `extractChaserPVT` in LOF and inertial frame) on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_maneuver_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_relative_maneuver(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    ints: *const i32,
    out_ints: *mut i32,
    out_dates: *mut [i64; 2],
    out_x: *mut f64,
) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [i64; 2],
        ints: *const i32,
        out_ints: *mut i32,
        out_dates: *mut [i64; 2],
        out_x: *mut f64,
    ) {
        let (given, results) = (MAN_GIVEN * T::SIZE, MAN_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n * MAN_DATES) };
        let ints = unsafe { slice::from_raw_parts(ints, n * MAN_INTS) };
        let out_ints = unsafe { slice::from_raw_parts_mut(out_ints, n * MAN_OUT_INTS) };
        let out_dates = unsafe { slice::from_raw_parts_mut(out_dates, n * MAN_OUT_DATES) };
        let out_x = unsafe { slice::from_raw_parts_mut(out_x, n * results) };

        for i in 0..n {
            let mut num = Numbers(&x[i * given..][..given]);
            let d = &dates[i * MAN_DATES..][..MAN_DATES];
            let p = &ints[i * MAN_INTS..][..MAN_INTS];
            let oi = &mut out_ints[i * MAN_OUT_INTS..][..MAN_OUT_INTS];
            let od = &mut out_dates[i * MAN_OUT_DATES..][..MAN_OUT_DATES];
            let mut r = Results(&mut out_x[i * results..][..results]);

            let (theory, init_mode) = (p[0], p[1]);
            let t0 = read_orbit::<T>(&mut num, d[0], p[2], p[3], p[4]);
            let ch = read_stamped::<T>(&mut num, d[1]);
            let man_state = read_orbit::<T>(&mut num, d[2], p[5], p[6], p[7]);
            let dv: [T; 3] = num.some();
            let init_target_shift: T = num.next();
            let after_state = read_orbit::<T>(&mut num, d[4], p[8], p[9], p[10]);

            let init_target_date = FieldEpoch::from(epoch_of(d[3])).shifted_by(init_target_shift);

            let prov_opt: Option<FieldRelativeProviderKind<T>> = t0.and_then(|target| {
                if theory == 0 {
                    let prov = match init_mode {
                        0 => FieldClohessyWiltshireProvider::new(target, ch),
                        1 => FieldClohessyWiltshireProvider::from_inertial(target, ch).ok()?,
                        _ => FieldClohessyWiltshireProvider::from_target(target),
                    };
                    Some(FieldRelativeProviderKind::ClohessyWiltshire(prov))
                } else {
                    let prov = match init_mode {
                        0 => FieldYamanakaAnkersenProvider::new(target, ch),
                        1 => FieldYamanakaAnkersenProvider::from_inertial(target, ch).ok()?,
                        _ => FieldYamanakaAnkersenProvider::from_target(target),
                    };
                    Some(FieldRelativeProviderKind::YamanakaAnkersen(prov))
                }
            });

            let result = (|| -> Option<(FieldRelativeManeuver<T>, FieldRelativeProviderKind<T>, StampedPlace<T>)> {
                let mut prov = prov_opt?;
                let ms = man_state?;
                let mut man = FieldRelativeManeuver::single_date(ms.at, Triple(dv), prov.kind());
                man.init(&ms.at, &init_target_date);
                let updated = man.reset_state(&mut prov, &ms).ok()?;
                Some((man, prov, updated))
            })();

            if let Some((man, prov, updated)) = result {
                oi[0] = 1;
                oi[1] = i32::from(man.forward);
                oi[2] = lof_code(prov.lof());
                for c in man.delta_v.0 { r.put(c); }
                for c in updated.place.position.0 { r.put(c); }
                for c in updated.place.velocity.0 { r.put(c); }
                put_stamped(prov.initial_chaser_lof(), &mut od[0], &mut r);
                put_orbit(prov.target_orbit(), &mut oi[3..=4], &mut od[1], &mut r);

                if let Some(after) = after_state {
                    if let Ok(ex) = prov.extract_chaser_pvt(&after) {
                        oi[5] = 1;
                        put_stamped(ex, &mut od[2], &mut r);
                    } else {
                        oi[5] = 0;
                        put_stamped_nan::<T>(&mut od[2], &mut r);
                    }
                    if let Ok(ex) = prov.extract_chaser_pvt_inertial(&after) {
                        oi[6] = 1;
                        put_stamped(ex, &mut od[3], &mut r);
                    } else {
                        oi[6] = 0;
                        put_stamped_nan::<T>(&mut od[3], &mut r);
                    }
                } else {
                    oi[5] = 0;
                    oi[6] = 0;
                    put_stamped_nan::<T>(&mut od[2], &mut r);
                    put_stamped_nan::<T>(&mut od[3], &mut r);
                }
            } else {
                oi.fill(0);
                oi[2] = -1;
                oi[3] = -1;
                oi[4] = -1;
                od.fill([0, 0]);
                r.nothing::<T>(MAN_RESULTS);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out_ints, out_dates, out_x)) }
}

/// Evaluates `FieldCircularMotion`, `FieldLinearMotion`, `FieldTearDropMotion`, `FieldCustomMotion`,
/// and `waypoints(outputLof, targetOrbit)` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_maneuver_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_forced_motion(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    ints: *const i32,
    out_ints: *mut i32,
    out_dates: *mut [i64; 2],
    out_x: *mut f64,
) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [i64; 2],
        ints: *const i32,
        out_ints: *mut i32,
        out_dates: *mut [i64; 2],
        out_x: *mut f64,
    ) {
        let (given, results) = (FORCED_GIVEN * T::SIZE, FORCED_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n * FORCED_DATES) };
        let ints = unsafe { slice::from_raw_parts(ints, n * FORCED_INTS) };
        let out_ints = unsafe { slice::from_raw_parts_mut(out_ints, n * FORCED_OUT_INTS) };
        let out_dates = unsafe { slice::from_raw_parts_mut(out_dates, n * FORCED_OUT_DATES) };
        let out_x = unsafe { slice::from_raw_parts_mut(out_x, n * results) };

        for i in 0..n {
            let row_x = &x[i * given..][..given];
            let mut num = Numbers(row_x);
            let d = &dates[i * FORCED_DATES..][..FORCED_DATES];
            let p = &ints[i * FORCED_INTS..][..FORCED_INTS];
            let oi = &mut out_ints[i * FORCED_OUT_INTS..][..FORCED_OUT_INTS];
            let od = &mut out_dates[i * FORCED_OUT_DATES..][..FORCED_OUT_DATES];
            let mut r = Results(&mut out_x[i * results..][..results]);

            let target = read_orbit::<T>(&mut num, d[0], p[6], p[7], p[8]);
            let payload_x = &row_x[14 * T::SIZE..];
            let eval = eval_forced::<T>(p[0], p[1], p[3], p[4], p[5], payload_x, &d[1..]);

            if let Some((native_lof, period_opt, wps_opt)) = eval {
                oi[1] = lof_code(native_lof);
                if let Some(period) = period_opt {
                    r.put(period);
                } else {
                    r.nothing::<T>(1);
                }
                if let Some(wps) = wps_opt {
                    oi[0] = 1;
                    oi[2] = wps.len() as i32;
                    for k in 0..MAX_WP {
                        if k < wps.len() {
                            put_stamped(wps[k], &mut od[k], &mut r);
                        } else {
                            put_stamped_nan::<T>(&mut od[k], &mut r);
                        }
                    }
                    let conv = target
                        .as_ref()
                        .and_then(|t| lof_of(p[2]).and_then(|out_lof| waypoints_in_lof(&wps, native_lof, out_lof, t).ok()));
                    if let Some(cwps) = conv {
                        oi[3] = 1;
                        for k in 0..MAX_WP {
                            if k < cwps.len() {
                                put_stamped(cwps[k], &mut od[MAX_WP + k], &mut r);
                            } else {
                                put_stamped_nan::<T>(&mut od[MAX_WP + k], &mut r);
                            }
                        }
                    } else {
                        oi[3] = 0;
                        for k in 0..MAX_WP {
                            put_stamped_nan::<T>(&mut od[MAX_WP + k], &mut r);
                        }
                    }
                } else {
                    oi[0] = 0;
                    oi[2] = -1;
                    oi[3] = 0;
                    od.fill([0, 0]);
                    r.nothing::<T>(2 * MAX_WP * 10);
                }
                if p[0] == 0 {
                    let [radius, angle] = [4, 8].map(|k| Numbers(&payload_x[k * T::SIZE..]).next::<T>());
                    for c in FieldCircularMotion::circular_position(radius, angle).0 { r.put(c); }
                } else {
                    r.nothing::<T>(3);
                }
            } else {
                oi[0] = 0;
                oi[1] = -1;
                oi[2] = -1;
                oi[3] = 0;
                od.fill([0, 0]);
                r.nothing::<T>(FORCED_RESULTS);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out_ints, out_dates, out_x)) }
}

/// Evaluates `FieldRelativeManeuverComputer.forcedManeuvers`, `convertToImpulseManeuver`,
/// `FieldCWTheory`, and `FieldYATheory` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_maneuver_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_maneuver_computer(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    ints: *const i32,
    out_ints: *mut i32,
    out_dates: *mut [i64; 2],
    out_x: *mut f64,
) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [i64; 2],
        ints: *const i32,
        out_ints: *mut i32,
        out_dates: *mut [i64; 2],
        out_x: *mut f64,
    ) {
        let (given, results) = (COMP_GIVEN * T::SIZE, COMP_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n * COMP_DATES) };
        let ints = unsafe { slice::from_raw_parts(ints, n * COMP_INTS) };
        let out_ints = unsafe { slice::from_raw_parts_mut(out_ints, n * COMP_OUT_INTS) };
        let out_dates = unsafe { slice::from_raw_parts_mut(out_dates, n * COMP_OUT_DATES) };
        let out_x = unsafe { slice::from_raw_parts_mut(out_x, n * results) };

        for i in 0..n {
            let row_x = &x[i * given..][..given];
            let mut num = Numbers(row_x);
            let d = &dates[i * COMP_DATES..][..COMP_DATES];
            let p = &ints[i * COMP_INTS..][..COMP_INTS];
            let oi = &mut out_ints[i * COMP_OUT_INTS..][..COMP_OUT_INTS];
            let od = &mut out_dates[i * COMP_OUT_DATES..][..COMP_OUT_DATES];
            let mut r = Results(&mut out_x[i * results..][..results]);

            oi.fill(-1);
            oi[0] = 0;
            oi[4] = 0;
            od.fill([0, 0]);

            let target = read_orbit::<T>(&mut num, d[0], p[7], p[8], p[9]);
            let prov_init = read_orbit::<T>(&mut num, d[1], p[10], p[11], p[12]);
            let init_v: [T; 3] = num.some();
            let isp: T = num.next();
            let payload_x = &row_x[32 * T::SIZE..];

            let mut prov_opt = prov_init.map(|o| {
                if p[0] == 0 {
                    FieldRelativeProviderKind::ClohessyWiltshire(FieldClohessyWiltshireProvider::from_target(o))
                } else {
                    FieldRelativeProviderKind::YamanakaAnkersen(FieldYamanakaAnkersenProvider::from_target(o))
                }
            });

            let eval = eval_forced::<T>(p[2], p[3], p[4], p[5], p[6], payload_x, &d[2..]);

            let mans_opt = (|| -> Option<Vec<FieldRelativeManeuver<T>>> {
                let target = target.as_ref()?;
                let prov = prov_opt.as_mut()?;
                let lof_in = lof_of(p[1])?;
                let (native_lof, _, wps_opt) = eval?;
                let wps = wps_opt?;
                forced_maneuvers(Triple(init_v), lof_in, target, prov, &wps, native_lof).ok()
            })();

            // Always inspect provider's stored target orbit after forcedManeuvers (checks FieldYATheory side effect)
            if let Some(prov) = prov_opt.as_ref() {
                put_orbit(prov.target_orbit(), &mut oi[2..=3], &mut od[0], &mut r);
            } else {
                put_orbit_nan::<T>(&mut oi[2..=3], &mut od[0], &mut r);
            }

            if let Some(mut mans) = mans_opt {
                oi[0] = 1;
                oi[1] = mans.len() as i32;
                for k in 0..MAX_MAN {
                    if k < mans.len() {
                        oi[6 + k] = lof_code(mans[k].theory.lof());
                        let dt = mans[k].trigger_dates[0];
                        od[1 + k] = date_parts(dt.date);
                        r.put(field_shift(&dt));
                        for c in mans[k].delta_v.0 { r.put(c); }
                    } else {
                        r.nothing::<T>(4);
                    }
                }
                // Optional trigger mutation tests for convertToImpulseManeuver refusal
                if !mans.is_empty() {
                    if p[15] == 1 {
                        let extra = mans[0].trigger_dates[0].shifted_by(T::from(10.0));
                        mans[0].trigger_dates.push(extra);
                    } else if p[15] == 2 {
                        mans[0].trigger_dates.clear();
                    }
                }
                let imp_opt = target
                    .as_ref()
                    .and_then(|t| convert_to_impulse_maneuver(&mans, "this frame", p[13] != 0, p[14], t, isp).ok());
                if let Some(imps) = imp_opt {
                    oi[4] = 1;
                    oi[5] = imps.len() as i32;
                    for k in 0..MAX_MAN {
                        if k < imps.len() {
                            oi[6 + MAX_MAN + k] = imps[k].frame_id;
                            od[1 + MAX_MAN + k] = date_parts(imps[k].date.date);
                            r.put(field_shift(&imps[k].date));
                            for c in imps[k].delta_v.0 { r.put(c); }
                            r.put(imps[k].isp);
                            r.put(imps[k].v_exhaust);
                        } else {
                            r.nothing::<T>(6);
                        }
                    }
                } else {
                    oi[4] = 0;
                    oi[5] = -1;
                    r.nothing::<T>(MAX_MAN * 6);
                }
            } else {
                r.nothing::<T>(MAX_MAN * 4 + MAX_MAN * 6);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out_ints, out_dates, out_x)) }
}

/// Evaluates `FieldCWNaturalCircumnavigation` and `FieldCoEllipticNaturalCircumnavigation` on `n` cases.
/// # Safety
/// Buffers must hold `n` rows matching [`orekit_rs_field_relative_maneuver_count`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_natural_circumnavigation(
    kind: i32,
    n: usize,
    x: *const f64,
    dates: *const [i64; 2],
    ints: *const i32,
    out_ints: *mut i32,
    out_dates: *mut [i64; 2],
    out_x: *mut f64,
) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<T: Row>(
        n: usize,
        x: *const f64,
        dates: *const [i64; 2],
        ints: *const i32,
        out_ints: *mut i32,
        out_dates: *mut [i64; 2],
        out_x: *mut f64,
    ) {
        let (given, results) = (NAT_GIVEN * T::SIZE, NAT_RESULTS * T::SIZE);
        let x = unsafe { slice::from_raw_parts(x, n * given) };
        let dates = unsafe { slice::from_raw_parts(dates, n * NAT_DATES) };
        let ints = unsafe { slice::from_raw_parts(ints, n * NAT_INTS) };
        let out_ints = unsafe { slice::from_raw_parts_mut(out_ints, n * NAT_OUT_INTS) };
        let out_dates = unsafe { slice::from_raw_parts_mut(out_dates, n * NAT_OUT_DATES) };
        let out_x = unsafe { slice::from_raw_parts_mut(out_x, n * results) };

        for i in 0..n {
            let mut num = Numbers(&x[i * given..][..given]);
            let d = &dates[i * NAT_DATES..][..NAT_DATES];
            let p = &ints[i * NAT_INTS..][..NAT_INTS];
            let oi = &mut out_ints[i * NAT_OUT_INTS..][..NAT_OUT_INTS];
            let od = &mut out_dates[i * NAT_OUT_DATES..][..NAT_OUT_DATES];
            let mut r = Results(&mut out_x[i * results..][..results]);

            let target = read_orbit::<T>(&mut num, d[0], p[2], p[3], p[4]);
            let p0: T = num.next();
            let p1: T = num.next();
            let p2: T = num.next();
            let p3: T = num.next();
            let p4: T = num.next();
            let _p5: T = num.next();

            let nat_opt = target.and_then(|t| {
                if p[0] == 0 {
                    let start_date = FieldEpoch::from(epoch_of(d[1])).shifted_by(p0);
                    FieldNaturalCircumnavigation::cw(t, start_date, p1, p2).ok()
                } else {
                    FieldNaturalCircumnavigation::coelliptic(t, p0, p1, p2, p3, p4).ok()
                }
            });

            if let Some(nat) = nat_opt {
                oi[0] = 1;
                oi[3] = p[5];
                put_orbit(nat.chaser_orbit(), &mut oi[1..=2], &mut od[0], &mut r);
                let rel_opt = lof_of(p[1]).and_then(|out_lof| nat.chaser_relative_pv(out_lof).ok());
                if let Some(rel) = rel_opt {
                    oi[4] = 1;
                    put_stamped(rel, &mut od[1], &mut r);
                } else {
                    oi[4] = 0;
                    put_stamped_nan::<T>(&mut od[1], &mut r);
                }
            } else {
                oi[0] = 0;
                oi[1] = -1;
                oi[2] = -1;
                oi[3] = -1;
                oi[4] = 0;
                od.fill([0, 0]);
                r.nothing::<T>(NAT_RESULTS);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, run(n, x, dates, ints, out_ints, out_dates, out_x)) }
}
