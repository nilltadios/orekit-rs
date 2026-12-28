//! Mean, eccentric and true longitude or latitude arguments, for orbits described by the components `ex` and `ey` of an
//! eccentricity vector. Longitudes (equinoctial) and latitudes (circular) follow the same equations.
use super::Anomaly;
use crate::math::fast::{atan, sin_cos};
use crate::math::Vector3;

/// Converts an argument between kinds; NaN if Kepler's equation cannot be solved. `mean` gives the mean argument from the
/// eccentric one, ex sin and ey cos: the two sets of elements add these in a different order.
pub fn convert(from: Anomaly, x: f64, ex: f64, ey: f64, to: Anomaly, mean: fn(f64, f64, f64) -> f64) -> f64 {
    use Anomaly::*;
    if from == to { return x; }
    let eccentric = match from {
        Mean => mean_to_eccentric(ex, ey, x),
        Eccentric => x,
        True => true_to_eccentric(ex, ey, x, sin_cos(x)),
    };
    if to == Eccentric { return eccentric; }
    let (s, c) = sin_cos(eccentric);
    if to == Mean { return mean(eccentric, ex * s, ey * c); }
    let root = (1.0 - ex * ex - ey * ey).sqrt();
    eccentric + 2.0 * atan((ex * s - ey * c) / (root + 1.0 - ex * c - ey * s))
}

fn true_to_eccentric(ex: f64, ey: f64, x: f64, (s, c): (f64, f64)) -> f64 {
    let root = (1.0 - ex * ex - ey * ey).sqrt();
    x + 2.0 * atan((ey * c - ex * s) / (root + 1.0 + ex * c + ey * s))
}

fn mean_to_eccentric(ex: f64, ey: f64, mean: f64) -> f64 {
    let (mut x, mut ahead) = (mean, 0.0);
    for _ in 0..50 {
        let (s, c) = sin_cos(x);
        let f2 = ex * s - ey * c;
        let f1 = 1.0 - ex * c - ey * s;
        let f0 = ahead - f2;
        let f12 = 2.0 * f1;
        let shift = f0 * f12 / (f1 * f12 - f0 * f2);
        ahead -= shift;
        x = mean + ahead;
        if shift.abs() <= 1.0e-11 { return x; }
    }
    f64::NAN
}

/// Whether Kepler's equation can be solved for a mean argument. It cannot where the argument is so large that it is rounded by more than the search allows; what is far from that is not looked at.
pub(crate) fn solvable(ex: f64, ey: f64, mean: f64) -> bool {
    mean.abs() * f64::EPSILON < 1e-12 * (1.0 - (ex * ex + ey * ey).sqrt()) || !mean_to_eccentric(ex, ey, mean).is_nan()
}

/// The eccentric argument, its sine and cosine, and the rate of argument `x` in two-body motion with mean motion `n`.
pub fn locate(kind: Anomaly, x: f64, ex: f64, ey: f64, n: f64) -> (f64, (f64, f64), f64) {
    match kind {
        Anomaly::Mean => { let e = mean_to_eccentric(ex, ey, x); (e, sin_cos(e), n) }
        Anomaly::Eccentric => {
            let (s, c) = sin_cos(x);
            (x, (s, c), n * (1.0 / (1.0 - ex * c - ey * s)))
        }
        Anomaly::True => {
            let (s, c) = sin_cos(x);
            let open = 1.0 - ex * ex - ey * ey;
            let k = 1.0 + ex * c + ey * s;
            let e = true_to_eccentric(ex, ey, x, (s, c));
            (e, sin_cos(e), n * k * k / (open * open.sqrt()))
        }
    }
}

/// Partial derivatives of the argument of this kind, from those of the mean argument, ex and ey.
/// `s` and `c` belong to the eccentric argument.
pub fn partials(kind: Anomaly, ex: f64, ey: f64, (s, c): (f64, f64), [dx, dy, mean]: [Vector3; 3]) -> Vector3 {
    if kind == Anomaly::Mean { return mean; }
    let k = 1.0 / (1.0 - ex * c - ey * s);
    let eccentric = (mean + dx.scale(s) - dy.scale(c)).scale(k);
    if kind == Anomaly::Eccentric { return eccentric; }
    let (e_sin, e_cos) = (ex * s - ey * c, ex * c + ey * s);
    let e2 = ex * ex + ey * ey;
    let root = (1.0 - e2).sqrt();
    let wide = 1.0 + root;
    let d = wide - e_cos;
    let ct = (d * d + e_sin * e_sin) / 2.0;
    let ce = e_cos * wide - e2;
    let cx = ex * e_sin / root - ey + s * wide;
    let cy = ey * e_sin / root + ex - c * wide;
    eccentric.scale((ct + ce) / ct) + dx.scale(cx / ct) + dy.scale(cy / ct)
}
