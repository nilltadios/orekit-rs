//! Two-body motion from a position and velocity.
use super::smooth::no_change;
use crate::errors::Error;
use crate::math::fast::{asinh, cosh, pow, sin_cos, sinh};
use crate::math::Vector3;

/// Position and velocity `dt` seconds later, as from Orekit's `CartesianOrbit.shiftedBy` without other forces.
pub fn shifted(p: Vector3, v: Vector3, mu: f64, dt: f64) -> Result<(Vector3, Vector3), Error> {
    if dt == 0.0 { return Ok((p, v)); }
    let r = p.norm();
    let a = r / (2.0 - r * v.norm_sq() / mu);
    let sigma = p.dot(v) / mu.sqrt();
    let c0 = 1.0 - r / a;
    // the sign of `a` and the functions of the change of eccentric anomaly
    let (size, s, c) = if a >= 0.0 {
        let (s, c) = sin_cos(ellipse(sigma / a.sqrt(), c0, (mu / pow(a, 3.0)).sqrt() * dt)?);
        (a, s, c)
    } else {
        let h = hyperbola(sigma / (-a).sqrt(), c0, (mu / pow(-a, 3.0)).sqrt() * dt)?;
        (-a, sinh(h), cosh(h))
    };
    let f = 1.0 - a / r * (1.0 - c);
    let g = a * sigma / mu.sqrt() * (1.0 - c) + r * (size / mu).sqrt() * s;
    let q = Vector3::combine([f, g], [p, v]);
    let r1 = q.norm();
    let (df, dg) = (-(mu * size).sqrt() / (r1 * r) * s, 1.0 - a / r1 * (1.0 - c));
    Ok((q, Vector3::combine([df, dg], [p, v])))
}

/// Newton's method for a change of eccentric anomaly.
fn solve(open: bool, mut x: f64, step: impl Fn(f64) -> f64) -> Result<f64, Error> {
    for _ in 0..50 {
        let d = step(x);
        x -= d;
        if d.abs() <= 1e-10 { return Ok(x); }
    }
    Err(no_change(open))
}

fn ellipse(s0: f64, c0: f64, mean: f64) -> Result<f64, Error> {
    solve(false, mean, |x| { let (s, c) = sin_cos(x); (x + s0 * (1.0 - c) - c0 * s - mean) / (1.0 + s0 * s - c0 * c) })
}

fn hyperbola(s0: f64, c0: f64, mean: f64) -> Result<f64, Error> {
    /// Largest hyperbolic sine to start from.
    const LARGEST: f64 = 1.0e3;
    let sign = if mean == 0.0 || mean.is_nan() { mean } else { 1f64.copysign(mean) };
    solve(true, sign * sinh(mean).abs().min(LARGEST), |s| {
        let c = (1.0 + s * s).sqrt();
        (asinh(s) + s0 * (1.0 - c) - c0 * s + mean) / (1.0 / c - (s0 * s) / c - c0)
    }).map(asinh)
}
