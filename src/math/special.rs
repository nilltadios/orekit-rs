//! The error function, with the rounding of Hipparchus' `Erf` and `Gamma`.
use super::fast::{exp, log};
use super::gradient::Real;
use super::scalar::Scalar;

const EPSILON: f64 = 1e-15;
const MAX_TERMS: u32 = 10_000;

/// Not a number where Hipparchus does not converge.
pub fn erf(x: f64) -> f64 {
    if x.abs() > 40.0 { return 1f64.copysign(x); }
    let p = half_gamma(x * x);
    if x < 0.0 { -p } else { p }
}

/// Error function for numbers with derivatives, with the rounding of Hipparchus' `Erf.erf(T)` and `Gamma`.
/// `None` where Hipparchus fails to converge.
pub fn field_erf<T: Scalar>(x: T) -> Option<T> {
    if x.value().abs() > 40.0 {
        return Some(if x.value() > 0.0 { T::ONE } else { -T::ONE });
    }
    let ret = field_regularized_gamma_p(T::from(0.5), x.square(), EPSILON, MAX_TERMS as i32)?;
    Some(if x.value() < 0.0 { -ret } else { ret })
}

/// `Gamma.logGamma(a)` for `a = 0.5`, matching Hipparchus' `invGamma1pm1(a - 1).log1p().negate()`.
fn field_log_gamma_half<T: Scalar>(a: T) -> T {
    const A0: f64 = 0.611609510448141581788E-08;
    const A1: f64 = 0.624730830116465516210E-08;
    const B: [f64; 8] = [
        0.195755836614639731882E-09,
        -0.607761895722825260739E-07,
        0.992641840672773722196E-06,
        -0.643045481779353022248E-05,
        -0.851419432440314906588E-05,
        0.493944979382446875238E-03,
        0.266205348428949217746E-01,
        0.203610414066806987300E+00,
    ];
    const C: [f64; 14] = [
        -0.205633841697760710345015413002057E-06,
        0.113302723198169588237412962033074E-05,
        -0.125049348214267065734535947383309E-05,
        -0.201348547807882386556893914210218E-04,
        0.128050282388116186153198626328164E-03,
        -0.215241674114950972815729963053648E-03,
        -0.116516759185906511211397108401839E-02,
        0.721894324666309954239501034044657E-02,
        -0.962197152787697356211492167234820E-02,
        -0.421977345555443367482083012891874E-01,
        0.166538611382291489501700795102105E+00,
        -0.420026350340952355290039348754298E-01,
        -0.655878071520253881077019515145390E+00,
        -0.422784335098467139393487909917598E+00,
    ];
    let t = a - 1.0;
    let num = T::from(A0) + t * A1;
    let mut b = T::from(B[0]);
    for &coef in &B[1..] { b = t * b + coef; }
    b = t * b + 1.0;
    let mut c = T::from(C[0]) + t * (num / b);
    for &coef in &C[1..] { c = t * c + coef; }
    -(t * (c + 1.0)).log1p()
}

fn field_regularized_gamma_p<T: Scalar>(a: T, x: T, epsilon: f64, max_iterations: i32) -> Option<T> {
    if a.value().is_nan() || x.value().is_nan() || a.value() <= 0.0 || x.value() < 0.0 {
        return Some(T::ONE * f64::NAN);
    }
    if x.value() == 0.0 {
        return Some(T::ZERO);
    }
    if x.value() >= (a + 1.0).value() {
        return Some(T::ONE - field_regularized_gamma_q(a, x, epsilon, max_iterations)?);
    }
    let mut n = 0.0;
    let mut an = T::ONE / a;
    let mut sum = an;
    while Real::abs(an / sum).value() > epsilon && n < f64::from(max_iterations) && sum.value() < f64::INFINITY {
        n += 1.0;
        an = an * (x / (a + n));
        sum = sum + an;
    }
    if n >= f64::from(max_iterations) {
        None
    } else if sum.value().is_infinite() {
        Some(T::ONE)
    } else {
        Some((a * x.log() - field_log_gamma_half(a) - x).exp() * sum)
    }
}

fn field_regularized_gamma_q<T: Scalar>(a: T, x: T, epsilon: f64, max_iterations: i32) -> Option<T> {
    if a.value().is_nan() || x.value().is_nan() || a.value() <= 0.0 || x.value() < 0.0 {
        return Some(T::ONE * f64::NAN);
    }
    if x.value() == 0.0 {
        return Some(T::ONE);
    }
    if x.value() < (a + 1.0).value() {
        return Some(T::ONE - field_regularized_gamma_p(a, x, epsilon, max_iterations)?);
    }
    let cf = field_continued_fraction(
        x,
        epsilon,
        max_iterations,
        |n, x| x - a + (2.0 * f64::from(n) + 1.0),
        |n, _| (a - f64::from(n)) * f64::from(n),
    )?;
    let ret = T::ONE / cf;
    Some((a * x.log() - field_log_gamma_half(a) - x).exp() * ret)
}

fn field_continued_fraction<T: Scalar>(
    x: T,
    epsilon: f64,
    max_iterations: i32,
    get_a: impl Fn(i32, T) -> T,
    get_b: impl Fn(i32, T) -> T,
) -> Option<T> {
    const SMALL: f64 = 1e-50;
    let small_field = T::ONE * SMALL;
    let mut h_prev = get_a(0, x);
    if h_prev.value().abs() <= SMALL {
        h_prev = T::ONE * SMALL;
    }
    let mut n = 1;
    let mut d_prev = T::ZERO;
    let mut c_prev = h_prev;
    let mut h_n = h_prev;
    while n < max_iterations {
        let a = get_a(n, x);
        let b = get_b(n, x);
        let mut d_n = a + b * d_prev;
        if d_n.value().abs() <= SMALL {
            d_n = small_field;
        }
        let mut c_n = a + b / c_prev;
        if c_n.value().abs() <= SMALL {
            c_n = small_field;
        }
        d_n = d_n.inverse();
        let delta_n = c_n * d_n;
        h_n = h_prev * delta_n;
        if h_n.value().is_infinite() || h_n.value().is_nan() {
            return None;
        }
        if Real::abs(delta_n - 1.0).value() < epsilon {
            break;
        }
        d_prev = d_n;
        c_prev = c_n;
        h_prev = h_n;
        n += 1;
    }
    if n >= max_iterations { return None; }
    Some(h_n)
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

/// ln(gamma(x)) for x above 8, by the Lanczos approximation.
pub fn log_gamma(x: f64) -> f64 {
    const LANCZOS: [f64; 15] = [
        0.99999999999999709182, 57.156235665862923517, -59.597960355475491248, 14.136097974741747174, -0.49191381609762019978,
        0.33994649984811888699e-4, 0.46523628927048575665e-4, -0.98374475304879564677e-4, 0.15808870322491248884e-3, -0.21026444172410488319e-3,
        0.21743961811521264320e-3, -0.16431810653676389022e-3, 0.84418223983852743293e-4, -0.26190838401581408670e-4, 0.36899182659531622704e-5,
    ];
    const G: f64 = 607.0 / 128.0;
    let sum = (1..15).rev().fold(0.0, |sum, i| sum + LANCZOS[i] / (x + i as f64)) + LANCZOS[0];
    let t = x + G + 0.5;
    ((x + 0.5) * log(t)) - t + 0.5 * log(2.0 * std::f64::consts::PI) + log(sum / x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn known_values() {
        for (x, y) in [(0.0, 0.0), (0.5, 0.520_499_877_813_046_5), (1.0, 0.842_700_792_949_714_9), (-2.0, -0.995_322_265_018_952_7), (50.0, 1.0)] {
            assert!((erf(x) - y).abs() < 1e-15, "{x}");
            assert!((field_erf(x).unwrap() - y).abs() < 1e-15, "field {x}");
        }
        // d/dx erf(x) = 2 / sqrt(pi) * exp(-x^2)
        for x in [0.5, 1.5, -2.0] {
            let g = field_erf(Gradient::<1>::variable(0, x)).unwrap();
            let slope = 2.0 / std::f64::consts::PI.sqrt() * (-x * x).exp();
            assert!((g.d[0] - slope).abs() < 1e-14, "{x}: {} vs {slope}", g.d[0]);
        }
    }

    #[test]
    fn a_half_has_the_usual_gamma() { assert!((field_log_gamma_half(0.5) - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-16); }

    /// At a half it is the logarithm of the root of pi, and its slope that of the function.
    #[test]
    fn logarithm_of_gamma_at_a_half() {
        let found = field_log_gamma_half(Gradient::<1>::variable(0, 0.5));
        assert!((found.v - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-15, "{}", found.v);
        assert!((found.d[0] + 1.963_510_026_021_423_5).abs() < 1e-14, "{}", found.d[0]);
    }
}
