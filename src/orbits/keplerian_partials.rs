//! Partial derivatives of Keplerian elements with respect to velocity.
use super::Keplerian;
use crate::math::fast::{cosh, sinh};
use crate::math::Vector3;

type SinCos = (f64, f64);

/// Partial derivatives of a, e, i, argument of perigee, node and mean anomaly for an ellipse. Not finite for circular
/// or equatorial orbits.
pub fn ellipse(k: &Keplerian, mu: f64, p: Vector3, v: Vector3, (si, ci): SinCos, (sp, cp): SinCos) -> [Vector3; 6] {
    let (a, e, up) = (k.a, k.e, Vector3::PLUS_K);
    let m = p.cross(v);
    let r = p.norm_sq().sqrt();
    let (sqrt_mu_a, sqrt_a_mu) = ((a * mu).sqrt(), (a / mu).sqrt());
    let two_a = 2.0 * a;
    let open = 1.0 - e * e;
    let rec = 1.0 / open.sqrt();
    let pv = p.dot(v);
    let (ce, se) = ((a - r) / (a * e), pv / (e * sqrt_mu_a));
    let da = v.scale(2.0 * (a * a) / mu);
    let factor = pv / two_a;
    let de = Vector3::combine([se / sqrt_mu_a, ce * 2.0 * r / mu, -factor * se / sqrt_mu_a], [p, v, da]);
    let coef = ce / (e * sqrt_mu_a);
    let d_eccentric = Vector3::combine([-se * 2.0 * r / (e * mu), coef, -factor * coef], [v, p, da]);
    // the direction of perigee and the one 90 degrees ahead, along the pole
    let s1 = -se * p.z / r - ce * v.z * sqrt_a_mu;
    let s3 = -se * v.z / (2.0 * sqrt_mu_a);
    let t1 = rec * (ce * p.z / r - se * v.z * sqrt_a_mu);
    let t3 = rec * (ce - e) * v.z / (2.0 * sqrt_mu_a);
    let t4 = rec * (e * si * cp * rec - v.z * sqrt_a_mu);
    let s = Vector3::combine([-se * sqrt_a_mu, s1, s3], [up, d_eccentric, da]);
    let t = Vector3::combine([rec * (ce - e) * sqrt_a_mu, t1, t3, t4], [up, d_eccentric, da, de]);
    let i1 = -si * rec / sqrt_mu_a;
    let di = Vector3::combine([i1, -i1 * m.z / two_a, i1 * m.z * e / open, ci * sp, ci * cp], [Vector3::new(-p.y, p.x, 0.0), da, de, s, t]);
    let dperigee = Vector3::combine([cp / si, -sp / si], [s, t]);
    let n = 1.0 / (mu * a * open * si * si);
    let dnode = Vector3::combine([-n * m.y, n * m.x], [Vector3::new(0.0, -p.z, p.y), Vector3::new(p.z, 0.0, -p.x)]);
    [da, de, di, dperigee, dnode, Vector3::combine([r / a, -se], [d_eccentric, de])]
}

/// The same for a hyperbola.
pub fn hyperbola(k: &Keplerian, mu: f64, p: Vector3, v: Vector3, (si, ci): SinCos) -> [Vector3; 6] {
    let (a, e) = (k.a, k.e);
    let momentum = p.cross(v);
    let r2 = p.norm_sq();
    let r = r2.sqrt();
    let abs_a = -a;
    let sqrt_mu_a = (abs_a * mu).sqrt();
    let pv = p.dot(v);
    let da = v.scale(-2.0 * (a * a) / mu);
    // momentum and its norm
    let m = momentum.norm();
    let o = 1.0 / m;
    let (dx, dy, dz) = (Vector3::new(0.0, -p.z, p.y), Vector3::new(p.z, 0.0, -p.x), Vector3::new(-p.y, p.x, 0.0));
    let dm = Vector3::combine([momentum.x * o, momentum.y * o, momentum.z * o], [dx, dy, dz]);
    let m_mu = m / mu;
    let dp = dm.scale(2.0 * m_mu);
    let parameter = m * m_mu;
    let half = 1.0 / (2.0 * abs_a * e);
    let de = Vector3::combine([half, -parameter / abs_a * half], [dp, da]);
    let i1 = 1.0 / (m * si);
    let di = Vector3::combine([ci * i1, -i1], [dm, dz]);
    // angle from the node, less the true anomaly
    let (c1, c2) = (p.y * o, -p.x * o);
    let c4 = -(momentum.x * c1 + momentum.y * c2) * o;
    let from_node = Vector3::combine([c1, c2, c4], [dx, dy, dm]).scale(p.z * (-1.0 / (r2 * si * si)));
    let re2 = r2 * e * e;
    let dre = Vector3::combine([m_mu, pv / mu], [p, dm]);
    let truth = Vector3::combine([-((pv * m_mu) / re2), (parameter - r) / re2], [dp, dre]);
    let dperigee = Vector3::combine([1.0, -1.0], [from_node, truth]);
    let o0 = i1 * i1;
    let dnode = Vector3::combine([momentum.x * o0, -momentum.y * o0], [dy, dx]);
    // Kepler's equation
    let s2a = pv / (2.0 * abs_a);
    let ux = 1.0 / (m * m + mu * abs_a).sqrt();
    let au = Vector3::combine([1.0 / sqrt_mu_a, -s2a / sqrt_mu_a], [p, da]);
    let bu = Vector3::combine([ux * mu / 2.0, m * ux], [da, dm]);
    let cu = Vector3::combine([ux, -(pv * ux) * ux], [p, bu]);
    [da.scale(-1.0), de, di, dperigee, dnode, Vector3::combine([1.0, -e / (1.0 + r / abs_a)], [au, cu])]
}

/// Partial derivatives of the eccentric and true anomalies from those of the mean anomaly and `de`, for an ellipse.
pub fn ellipse_anomalies(e: f64, (s, c): SinCos, mean: Vector3, de: Vector3) -> [Vector3; 2] {
    let k = 1.0 / (1.0 - e * c);
    let eccentric = (mean + de.scale(s)).scale(k);
    let epsilon = (1.0 - e * e).sqrt();
    [eccentric, eccentric.scale(epsilon * k) + de.scale(s * k / epsilon)]
}

/// The same for a hyperbola.
pub fn hyperbola_anomalies(e: f64, eccentric: f64, mean: Vector3, de: Vector3) -> [Vector3; 2] {
    let (s, c) = (sinh(eccentric), cosh(eccentric));
    let k = 1.0 / (e * c - 1.0);
    let row = (mean - de.scale(s)).scale(k);
    let epsilon = (e * e - 1.0).sqrt();
    [row, row.scale(epsilon * k) - de.scale(s * k / epsilon)]
}
