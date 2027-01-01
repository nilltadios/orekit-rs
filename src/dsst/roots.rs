//! Real roots of polynomials up to the fourth degree, as `DSSTSolarRadiationPressure` finds them. A leading zero makes the degree lower, and roots that are equal
//! are repeated.
use super::term::Term;
use std::f64::consts::PI;

fn is_zero<T: Term>(x: T) -> bool { x.value().abs() <= f64::from_bits(1) }

/// Roots of c[0] x^2 + c[1] x + c[2].
fn quadratic<T: Term>(c: [T; 3]) -> Vec<T> {
    if is_zero(c[0]) { return if is_zero(c[1]) { vec![] } else { vec![-(c[2] / c[1])] }; }
    let (b, c) = (c[1] / c[0] * -0.5, c[2] / c[0]);
    let d = b.square() - c;
    if d.value() < 0.0 { return vec![]; }
    if d.value() > 0.0 {
        let first = b + d.sqrt().copysign(b);
        let second = c / first;
        if first.value() > second.value() { vec![first, second] } else { vec![second, first] }
    } else { vec![b, b] }
}

fn cubic<T: Term>([a, b, c, d]: [T; 4]) -> Vec<T> {
    if is_zero(a) { return quadratic([b, c, d]); }
    let (b, c, d) = (-(b / (a * 3.0)), c / a, d / a);
    let b2 = b.square();
    let p = b2 - c / 3.0;
    let q = b * (b2 - c * 0.5) - d * 0.5;
    let discriminant = p * p * p - q * q;
    if discriminant.value() < 0.0 {
        let first = (q + (-discriminant).sqrt().copysign(q)).cbrt();
        let second = p / first;
        vec![if p.value() < 0.0 { b + q / (first * first + second * second - p) * 2.0 } else if p.value() > 0.0 { b + first + second } else { b + first }]
    } else if discriminant.value() > 0.0 {
        let (angle, size) = (discriminant.sqrt().atan2(q) / 3.0, p.sqrt() * 2.0);
        let third = T::constant(PI / 3.0);
        [angle, third + angle, third - angle].into_iter().enumerate().map(|(i, x)| { let part = size * x.sin_cos().1; if i == 0 { b + part } else { b - part } }).collect()
    } else {
        let root = q.cbrt();
        let (single, double) = (b + root * 2.0, b - root);
        if q.value() < 0.0 { vec![double, double, single] } else { vec![single, double, double] }
    }
}

pub(super) fn quartic<T: Term>([a, b, c, d, e]: [T; 5]) -> Vec<T> {
    if is_zero(a) { return cubic([b, c, d, e]); }
    let (b, c, d, e) = (b / a, c / a, d / a, e / a);
    let half = b * 0.5;
    let Some(&z) = cubic([T::ONE, -c, b * d - e * 4.0, e * (c * 4.0 - b * b) - d * d]).first() else { return vec![] };
    let p = (z + half * half - c).at_least(0.0).sqrt();
    let q = (z * 0.5 * (z * 0.5) - e).at_least(0.0).sqrt().copysign(half * z - d);
    let mut roots = quadratic([T::ONE, half - p, z * 0.5 - q]);
    roots.extend(quadratic([T::ONE, half + p, z * 0.5 + q]));
    roots
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn roots_change_with_the_coefficients() {
        // (x - r) (x - 1) (x + 2) (x + 5) with r near 3
        let r = Gradient::<1>::variable(0, 3.0);
        let found = quartic([Gradient::constant(1.0), -r + Gradient::constant(6.0), r * -6.0 + Gradient::constant(3.0), r * -3.0 + Gradient::constant(-10.0), r * 10.0]);
        assert_eq!(found.len(), 4);
        for (root, change) in [(3.0, 1.0), (1.0, 0.0), (-2.0, 0.0), (-5.0, 0.0)] { assert!(found.iter().any(|x| (x.v - root).abs() < 1e-12 && (x.d[0] - change).abs() < 1e-12), "{found:?}"); }
    }

    #[test]
    fn the_smallest_number_counts_as_zero() { assert_eq!([0.0, f64::from_bits(1), f64::from_bits(2), -f64::from_bits(1)].map(is_zero::<f64>), [true, true, false, true]); }
}
