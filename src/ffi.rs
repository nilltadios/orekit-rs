//! C interface used by the Java bridge (`bridge/`).
//!
//! Conventions: arrays are caller-allocated `f64` buffers; a non-zero return value is an error.
use crate::math::{fast, Convention, Rotation, Vector3};
use std::slice;

/// Bumped whenever a signature below changes; the Java side refuses a mismatched library.
pub const ABI_VERSION: i32 = 1;

#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_abi_version() -> i32 { ABI_VERSION }

/// Applies one-argument function `op` to `n` values.
/// # Safety
/// `x` and `out` must each point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_math1(op: i32, n: usize, x: *const f64, out: *mut f64) -> i32 {
    let f: fn(f64) -> f64 = match op {
        0 => fast::sin, 1 => fast::cos, 2 => fast::tan, 3 => fast::asin, 4 => fast::acos, 5 => fast::atan,
        6 => fast::exp, 7 => fast::log, 8 => fast::log10, 9 => fast::cbrt, 10 => fast::to_radians,
        11 => fast::to_degrees, 12 => |x| fast::sin_cos(x).0, 13 => |x| fast::sin_cos(x).1,
        14 => fast::rint, 15 => f64::floor, 16 => f64::ceil,
        _ => return 1,
    };
    let (x, out) = unsafe { (slice::from_raw_parts(x, n), slice::from_raw_parts_mut(out, n)) };
    for (o, &v) in out.iter_mut().zip(x) { *o = f(v); }
    0
}

/// Applies two-argument function `op` to `n` pairs.
/// # Safety
/// `x`, `y` and `out` must each point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_math2(op: i32, n: usize, x: *const f64, y: *const f64, out: *mut f64) -> i32 {
    let f: fn(f64, f64) -> f64 = match op {
        0 => fast::atan2, 1 => fast::pow, 2 => fast::hypot, 3 => fast::normalize_angle,
        _ => return 1,
    };
    let (x, y, out) = unsafe { (slice::from_raw_parts(x, n), slice::from_raw_parts(y, n), slice::from_raw_parts_mut(out, n)) };
    for i in 0..n { out[i] = f(x[i], y[i]); }
    0
}

/// Vector/rotation self-check: from 6 doubles (u, v) and an angle, writes 22 derived values.
/// # Safety
/// `input` must point to 7 doubles and `out` to 22.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geometry_probe(input: *const f64, out: *mut f64) {
    let (i, o) = unsafe { (slice::from_raw_parts(input, 7), slice::from_raw_parts_mut(out, 22)) };
    let (u, v) = (Vector3::new(i[0], i[1], i[2]), Vector3::new(i[3], i[4], i[5]));
    let r = Rotation::from_axis_angle(u, i[6], Convention::VectorOperator);
    let s = Rotation::between(u, v);
    let c = r.compose(s, Convention::FrameTransform);
    let d = r.compose_inverse(s, Convention::VectorOperator);
    let (x, a, b) = (u.cross(v), c.apply(v), d.apply_inverse(u));
    let l = Vector3::combine([i[6], 2.5, -1.25], [u, v, x]);
    o.copy_from_slice(&[u.dot(v), u.angle(v), u.alpha(), u.delta(), x.x, x.y, x.z, a.x, a.y, a.z, b.x, b.y, b.z,
        l.x, l.y, l.z, c.angle(), c.q0, c.q1, c.q2, c.q3, d.axis(Convention::VectorOperator).x]);
}
