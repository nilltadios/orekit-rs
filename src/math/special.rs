//! The error function, with the rounding of Hipparchus' `Erf` and `Gamma`.
use super::fast::{exp, log};

const EPSILON: f64 = 1e-15;
const MAX_TERMS: u32 = 10_000;

/// Not a number where Hipparchus does not converge.
pub fn erf(x: f64) -> f64 {
    if x.abs() > 40.0 { return 1f64.copysign(x); }
    let p = half_gamma(x * x);
    if x < 0.0 { -p } else { p }
}

/// Regularized incomplete gamma function P(1/2, x).
fn half_gamma(x: f64) -> f64 {
    /// ln(gamma(1/2)) as from Hipparchus.
    const LOG_GAMMA: f64 = f64::from_bits(0x3fe2_50d0_48e7_a1bd);
    if x == 0.0 { return 0.0; }
    let front = exp(-x + (0.5 * log(x)) - LOG_GAMMA);
    if x >= 1.5 { return 1.0 - front * (1.0 / fraction(x)); }
    let (mut term, mut sum) = (2.0, 2.0);
    for n in 1..=MAX_TERMS {
        term *= x / (0.5 + n as f64);
        sum += term;
        if (term / sum).abs() <= EPSILON || sum.is_infinite() { return if sum.is_infinite() { 1.0 } else { front * sum }; }
    }
    f64::NAN
}

/// The continued fraction of Q(1/2, x), by the modified Lentz method.
fn fraction(x: f64) -> f64 {
    let not_zero = |v: f64| if v.abs() <= 1e-50 { 1e-50 } else { v };
    let mut h = not_zero(1.0 - 0.5 + x);
    let (mut c, mut d) = (h, 0.0);
    for n in 1..MAX_TERMS {
        let n = n as f64;
        let (a, b) = (((2.0 * n) + 1.0) - 0.5 + x, n * (0.5 - n));
        d = 1.0 / not_zero(a + b * d);
        c = not_zero(a + b / c);
        let change = c * d;
        h *= change;
        if h.is_infinite() || h.is_nan() { return f64::NAN; }
        if (change - 1.0).abs() < EPSILON { return h; }
    }
    f64::NAN
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_values() {
        for (x, y) in [(0.0, 0.0), (0.5, 0.520_499_877_813_046_5), (1.0, 0.842_700_792_949_714_9), (-2.0, -0.995_322_265_018_952_7), (50.0, 1.0)] {
            assert!((erf(x) - y).abs() < 1e-15, "{x}");
        }
    }
}
