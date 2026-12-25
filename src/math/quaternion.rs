//! Rotations by quaternions of numbers with derivatives, rounded as Hipparchus' `FieldRotation`.
use crate::frames::dual::Timed;
use crate::lof::Number;

pub(crate) fn revert<T: Number>([q0, q1, q2, q3]: [T; 4]) -> [T; 4] { [-q0, q1, q2, q3] }

/// The rotation `r` followed by `q`.
pub(crate) fn compose<T: Number>([q0, q1, q2, q3]: [T; 4], [r0, r1, r2, r3]: [T; 4]) -> [T; 4] {
    [r0 * q0 - (r1 * q1 + r2 * q2 + r3 * q3), r1 * q0 + r0 * q1 + (r2 * q3 - r3 * q2),
     r2 * q0 + r0 * q2 + (r3 * q1 - r1 * q3), r3 * q0 + r0 * q3 + (r1 * q2 - r2 * q1)]
}

pub(crate) fn apply<T: Number>([q0, q1, q2, q3]: [T; 4], [x, y, z]: [T; 3]) -> [T; 3] {
    let s = q1 * x + q2 * y + q3 * z;
    let turned = |a: T, b: T, q: T| (q0 * (a * q0 - b) + s * q) * 2.0 - a;
    [turned(x, q2 * z - q3 * y, q1), turned(y, q3 * x - q1 * z, q2), turned(z, q1 * y - q2 * x, q3)]
}

/// The change of frame `now` to a frame that turns at the constant `rate`, `dt` later.
pub(crate) fn turned<T: Timed>(now: [T; 4], rate: [T; 3], dt: T) -> [T; 4] {
    let size = (rate[0].square() + rate[1].square() + rate[2].square()).sqrt();
    // no turn at all, which can still change the sign of a zero
    if size.value() == 0.0 { return compose([T::ONE, T::ZERO, T::ZERO, T::ZERO], now); }
    let (s, c) = (size * dt * 0.5).sin_cos();
    let k = s.over(size);
    compose([c, k * rate[0], k * rate[1], k * rate[2]], now)
}
