//! Dormand-Prince 8(5,3) integration with adaptive steps, taking the same steps as Hipparchus.
use super::dp853::{A, C, E1, E2};
use crate::math::fast::pow;

/// Step size limits (s) and error tolerances for each component.
#[derive(Clone, Copy, Debug)]
pub struct Steps<const N: usize> { pub min: f64, pub max: f64, pub absolute: [f64; N], pub relative: [f64; N] }

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Failure {
    /// The tolerances need a step below the minimum; holds the step.
    StepTooSmall(f64),
    /// Not-a-number appeared before this time.
    NotANumber(f64),
}

const ORDER: f64 = 8.0;

/// Integrates y' = f(t, y) from 0 to `end`. Returns the final state and the number of calls to `f`.
pub fn integrate<const N: usize>(mut f: impl FnMut(f64, &[f64; N]) -> [f64; N], y0: &[f64; N], end: f64, steps: &Steps<N>)
    -> Result<([f64; N], u32), Failure> {
    let mut y = *y0;
    if end == 0.0 { return Ok((y, 0)); }
    let forward = end > 0.0;
    let past_end = |t: f64| if forward { t >= end } else { t <= end };
    let tolerance = |i: usize, scale: f64| steps.absolute[i] + steps.relative[i] * scale;
    let limit = |h: f64| -> Result<f64, Failure> {
        if h.abs() < steps.min { Err(Failure::StepTooSmall(h.abs())) } else { Ok(h.clamp(-steps.max, steps.max)) }
    };
    let growth = |error: f64| 10.0f64.min(0.2f64.max(0.9 * pow(error, -1.0 / ORDER)));

    let mut t = 0.0;
    let mut k = [[0.0; N]; 13];
    k[0] = f(t, &y);
    let mut calls = 1;
    let mut next = first_step(&mut f, &y, &k[0], forward, steps, std::array::from_fn(|i| tolerance(i, y[i].abs())));
    calls += 1;
    loop {
        // try steps until the error is acceptable
        let (h, error, y1) = loop {
            let mut h = next;
            if past_end(t + h) { h = end - t; }
            let mut y1 = y;
            for (s, row) in A.iter().enumerate() {
                y1 = weighted(&y, h, row, &k);
                // the last stage is the slope at the end of the step, only needed if it is accepted
                if s < 11 { k[s + 1] = f(t + h * C[s], &y1); calls += 1; }
            }
            let error = error(&k, &y, &y1, h, tolerance);
            if error.is_nan() { return Err(Failure::NotANumber(t + h)); }
            if error < 1.0 { break (h, error, y1); }
            next = limit(h * growth(error))?;
        };
        k[0] = f(t + h * C[11], &y1);
        calls += 1;
        t += h;
        y = y1;
        if (t - end).abs() < end.abs().next_up() - end.abs() { return Ok((y, calls)); }
        let scaled = h * growth(error);
        next = if past_end(t + scaled) && scaled.abs() < steps.min { scaled } else { limit(scaled)? };
        if past_end(t + next) { next = end - t; }
    }
}

/// y + h * (weighted sum of slopes).
#[inline(always)]
fn weighted<const N: usize>(y: &[f64; N], h: f64, row: &[(usize, f64)], k: &[[f64; N]; 13]) -> [f64; N] {
    let mut sum = k[row[0].0].map(|v| v * row[0].1);
    for &(s, w) in &row[1..] { for i in 0..N { sum[i] += k[s][i] * w; } }
    std::array::from_fn(|i| y[i] + h * sum[i])
}

#[inline(always)]
fn error<const N: usize>(k: &[[f64; N]; 13], y0: &[f64; N], y1: &[f64; N], h: f64, tolerance: impl Fn(usize, f64) -> f64) -> f64 {
    let (mut e1, mut e2) = (0.0, 0.0);
    let sum = |e: &[(usize, f64); 8], i: usize| e[1..].iter().fold(e[0].1 * k[0][i], |a, &(s, w)| a + w * k[s][i]);
    for i in 0..N {
        let tol = tolerance(i, y0[i].abs().max(y1[i].abs()));
        let (a, b) = (sum(&E1, i) / tol, sum(&E2, i) / tol);
        e1 += a * a;
        e2 += b * b;
    }
    let den = e1 + 0.01 * e2;
    h.abs() * e1 / (N as f64 * if den <= 0.0 { 1.0 } else { den }).sqrt()
}

/// First step size, from the sizes of the first and second derivatives relative to the tolerances.
fn first_step<const N: usize>(f: &mut impl FnMut(f64, &[f64; N]) -> [f64; N], y: &[f64; N], dy: &[f64; N], forward: bool,
    steps: &Steps<N>, scale: [f64; N]) -> f64 {
    let size = |v: &[f64; N]| (0..N).fold(0.0, |a, i| { let r = v[i] / scale[i]; a + r * r });
    let sign = |h: f64| if forward { h } else { -h };
    let (y2, dy2) = (size(y), size(dy));
    let h = if y2 < 1.0e-10 || dy2 < 1.0e-10 { 1.0e-6 } else { 0.01 * (y2 / dy2).sqrt() };
    let h = sign(if h > steps.max { steps.max } else { h });
    let dy1 = f(h, &std::array::from_fn(|i| y[i] + h * dy[i]));
    let ddy = size(&std::array::from_fn(|i| dy1[i] - dy[i])).sqrt() / h;
    let largest = dy2.sqrt().max(ddy);
    let h1 = if largest < 1.0e-15 { 1.0e-6f64.max(0.001 * h.abs()) } else { pow(0.01 / largest, 1.0 / ORDER) };
    sign((100.0 * h.abs()).min(h1).max(steps.min).min(steps.max))
}
