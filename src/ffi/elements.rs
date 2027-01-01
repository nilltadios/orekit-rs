//! Orbital elements. `set` is 1 for Keplerian, 2 for circular and 3 for equinoctial elements; kinds of angle are 0 mean,
//! 1 eccentric and 2 true. Values that do not exist, such as elliptic elements of a hyperbola, are NaN.
use crate::math::Vector3;
use crate::orbits::cartesian::shifted;
use crate::orbits::{convert_anomaly, Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::time::TimeOffset;
use super::slice;

fn coordinates((p, v): (Vector3, Vector3)) -> [f64; 6] { [p.x, p.y, p.z, v.x, v.y, v.z] }

fn to_states<E: Elements>(kind: Anomaly, mu: f64, x: &[f64; 6]) -> [f64; 6] {
    let k = E::new(*x, kind);
    if k.refused() { [f64::NAN; 6] } else { coordinates(k.position_velocity(mu)) }
}

fn to_elements<E: Elements>(orbit: bool, kind: Anomaly, mu: f64, x: &[f64; 6]) -> [f64; 6] {
    let (p, v) = (Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5]));
    let k = if orbit { E::from_cartesian_orbit(p, v, mu, kind) } else { E::from_state(p, v, mu, kind) };
    k.map_or([f64::NAN; 6], |k| k.elements())
}

fn shift<E: Elements>(kind: Anomaly, mu: f64, x: &[f64; 7]) -> [f64; 12] {
    let k = E::new([x[0], x[1], x[2], x[3], x[4], x[5]], kind);
    if k.refused() { return [f64::NAN; 12]; }
    // Orekit goes through its exact durations
    let k = k.shifted(mu, TimeOffset::from_f64(x[6]).to_f64());
    let mut out = [0.0; 12];
    out[..6].copy_from_slice(&k.elements());
    out[5] = k.angle(kind);
    // Kepler's equation could not be solved
    if out[5].is_nan() { return [f64::NAN; 12]; }
    out[6..].copy_from_slice(&coordinates(k.position_velocity(mu)));
    out
}

/// The same for a position and velocity, which are also what the elements are.
fn shift_cartesian(_: Anomaly, mu: f64, x: &[f64; 7]) -> [f64; 12] {
    let moved = shifted(Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5]), mu, x[6]);
    let [a, b, c, d, e, f] = moved.map_or([f64::NAN; 6], coordinates);
    [a, b, c, d, e, f, a, b, c, d, e, f]
}

/// Converts the angles of `n` orbits. `input` holds ex, ey and the angle, with ex the eccentricity and ey unused for
/// Keplerian elements.
/// # Safety
/// `input` must point to `3n` doubles and `out` to `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_elements_angle(set: i32, from: i32, to: i32, n: usize, input: *const [f64; 3], out: *mut f64) -> i32 {
    let (Some(from), Some(to)) = (Anomaly::from_id(from), Anomaly::from_id(to)) else { return 1 };
    let convert = match set {
        1 => |from, x, e, _, to| convert_anomaly(from, x, e, to),
        2 => Circular::convert,
        3 => Equinoctial::convert,
        _ => return 1,
    };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (&[ex, ey, x], o) in input.iter().zip(out) { *o = convert(from, x, ex, ey, to); }
    0
}

/// Converts `n` orbits from elements to x, y, z, vx, vy, vz (`way` 0) or back (1; 2 rounds like Orekit's conversion of a
/// `CartesianOrbit`, with which its propagators start).
/// # Safety
/// `input` and `out` must each point to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_elements_convert(set: i32, way: i32, kind: i32, mu: f64, n: usize, input: *const [f64; 6], out: *mut [f64; 6]) -> i32 {
    fn run<E: Elements>(way: i32, kind: Anomaly, mu: f64, input: &[[f64; 6]], out: &mut [[f64; 6]]) {
        for (x, o) in input.iter().zip(out) { *o = if way == 0 { to_states::<E>(kind, mu, x) } else { to_elements::<E>(way == 2, kind, mu, x) }; }
    }
    let Some(kind) = Anomaly::from_id(kind) else { return 1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    match set {
        1 => run::<Keplerian>(way, kind, mu, input, out),
        2 => run::<Circular>(way, kind, mu, input, out),
        3 => run::<Equinoctial>(way, kind, mu, input, out),
        _ => return 1,
    }
    0
}

/// Partial derivatives of the elements of `n` orbits, six rows each, with respect to x, y, z, vx, vy and vz. The orbits are
/// given by their elements or, for `way` 2, by a position and velocity as in [`orekit_rs_elements_convert`].
/// # Safety
/// `input` must point to `6n` doubles and `out` to `36n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_elements_jacobian(set: i32, way: i32, kind: i32, mu: f64, n: usize, input: *const [f64; 6], out: *mut [[f64; 6]; 6]) -> i32 {
    fn one<E: Elements>(way: i32, kind: Anomaly, mu: f64, x: &[f64; 6]) -> Option<[[f64; 6]; 6]> {
        if way == 2 { return Some(E::jacobian_from_cartesian_orbit(Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5]), mu, kind).ok()?.matrix()); }
        let k = E::new(*x, kind);
        if k.refused() { return None; }
        let (p, v) = k.position_velocity(mu);
        Some(k.jacobian(kind, mu, p, v).matrix())
    }
    let Some(kind) = Anomaly::from_id(kind) else { return 1 };
    let one = match set { 1 => one::<Keplerian>, 2 => one::<Circular>, 3 => one::<Equinoctial>, _ => return 1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (x, o) in input.iter().zip(out) { *o = one(way, kind, mu, x).unwrap_or([[f64::NAN; 6]; 6]); }
    0
}

/// Two-body motion of `n` orbits, each given as six elements and a duration (s). Writes the new elements, then
/// x, y, z, vx, vy, vz. For `set` 0 the elements are x, y, z, vx, vy, vz themselves.
/// # Safety
/// `input` must point to `7n` doubles and `out` to `12n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_elements_shift(set: i32, kind: i32, mu: f64, n: usize, input: *const [f64; 7], out: *mut [f64; 12]) -> i32 {
    let Some(kind) = Anomaly::from_id(kind) else { return 1 };
    let shift = match set { 0 => shift_cartesian, 1 => shift::<Keplerian>, 2 => shift::<Circular>, 3 => shift::<Equinoctial>, _ => return 1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (x, o) in input.iter().zip(out) { *o = shift(kind, mu, x); }
    0
}
