//! Partial derivatives of Keplerian elements.
use super::{Keplerian, Partials};
use crate::math::fast::{cosh, sinh};
use crate::math::Vector3;

type SinCos = (f64, f64);

/// Partial derivatives of a, e, i, argument of perigee, node and mean anomaly for an ellipse. Not finite for circular
/// or equatorial orbits.
#[inline(always)]
pub fn ellipse(k: &Keplerian, mu: f64, p: Vector3, v: Vector3, (si, ci): SinCos, (sp, cp): SinCos) -> Partials {
    let (a, e, up) = (k.a, k.e, Vector3::PLUS_K);
    let m = p.cross(v);
    let (r2, v2) = (p.norm_sq(), v.norm_sq());
    let r = r2.sqrt();
    let r3 = r * r2;
    let (sqrt_mu_a, sqrt_a_mu) = ((a * mu).sqrt(), (a / mu).sqrt());
    let two_a = 2.0 * a;
    let open = 1.0 - e * e;
    let rec = 1.0 / open.sqrt();
    let pv = p.dot(v);
    let (ce, se) = ((a - r) / (a * e), pv / (e * sqrt_mu_a));
    let (da_p, da) = (p.scale(2.0 * (a * a) / r3), v.scale(2.0 * (a * a) / mu));
    let factor = pv / two_a;
    let de_p = Vector3::combine([ce * v2 / (r * mu), se / sqrt_mu_a, -factor * se / sqrt_mu_a], [p, v, da_p]);
    let de = Vector3::combine([se / sqrt_mu_a, ce * 2.0 * r / mu, -factor * se / sqrt_mu_a], [p, v, da]);
    let coef = ce / (e * sqrt_mu_a);
    let d_eccentric_p = Vector3::combine([-se * v2 / (e * r * mu), coef, -factor * coef], [p, v, da_p]);
    let d_eccentric = Vector3::combine([-se * 2.0 * r / (e * mu), coef, -factor * coef], [v, p, da]);
    // the direction of perigee and the one 90 degrees ahead, along the pole
    let s1 = -se * p.z / r - ce * v.z * sqrt_a_mu;
    let s2 = -ce * p.z / r3;
    let s3 = -se * v.z / (2.0 * sqrt_mu_a);
    let t1 = rec * (ce * p.z / r - se * v.z * sqrt_a_mu);
    let t2 = rec * (-se * p.z / r3);
    let t3 = rec * (ce - e) * v.z / (2.0 * sqrt_mu_a);
    let t4 = rec * (e * si * cp * rec - v.z * sqrt_a_mu);
    let s_p = Vector3::combine([ce / r, s1, s2, s3], [up, d_eccentric_p, p, da_p]);
    let t_p = up.scale(rec * se / r) + Vector3::combine([t1, t2, t3, t4], [d_eccentric_p, p, da_p, de_p]);
    let s = Vector3::combine([-se * sqrt_a_mu, s1, s3], [up, d_eccentric, da]);
    let t = Vector3::combine([rec * (ce - e) * sqrt_a_mu, t1, t3, t4], [up, d_eccentric, da, de]);
    let i1 = -si * rec / sqrt_mu_a;
    let di = |own, da, de, s, t| Vector3::combine([i1, -i1 * m.z / two_a, i1 * m.z * e / open, ci * sp, ci * cp], [own, da, de, s, t]);
    let dperigee = |s, t| Vector3::combine([cp / si, -sp / si], [s, t]);
    let n = 1.0 / (mu * a * open * si * si);
    let dnode = |x: Vector3| Vector3::combine([-n * m.y, n * m.x], [Vector3::new(0.0, x.z, -x.y), Vector3::new(-x.z, 0.0, x.x)]);
    let mean = |d_eccentric, de| Vector3::combine([r / a, -se], [d_eccentric, de]);
    Partials {
        position: [da_p, de_p, di(Vector3::new(v.y, -v.x, 0.0), da_p, de_p, s_p, t_p), dperigee(s_p, t_p), dnode(v), mean(d_eccentric_p, de_p)],
        velocity: [da, de, di(Vector3::new(-p.y, p.x, 0.0), da, de, s, t), dperigee(s, t), dnode(-p), mean(d_eccentric, de)],
    }
}

/// The same for a hyperbola; those for the position are zero unless `BOTH`.
#[inline(always)]
pub fn hyperbola<const BOTH: bool>(k: &Keplerian, mu: f64, p: Vector3, v: Vector3, (si, ci): SinCos) -> Partials {
    let (a, e) = (k.a, k.e);
    let momentum = p.cross(v);
    let r2 = p.norm_sq();
    let r = r2.sqrt();
    let abs_a = -a;
    let sqrt_mu_a = (abs_a * mu).sqrt();
    let pv = p.dot(v);
    let m = momentum.norm();
    let o = 1.0 / m;
    let m_mu = m / mu;
    let parameter = m * m_mu;
    let half = 1.0 / (2.0 * abs_a * e);
    let i1 = 1.0 / (m * si);
    // angle from the node, less the true anomaly
    let (c1, c2) = (p.y * o, -p.x * o);
    let c4 = -(momentum.x * c1 + momentum.y * c2) * o;
    let c5 = -1.0 / (r2 * si * si);
    let c3 = -(momentum.x * c1 + momentum.y * c2);
    let re2 = r2 * e * e;
    let (sine, cosine) = ((pv * m_mu) / re2, (parameter - r) / re2);
    let o0 = i1 * i1;
    // Kepler's equation
    let s2a = pv / (2.0 * abs_a);
    let ux = 1.0 / (m * m + mu * abs_a).sqrt();
    // with respect to position or velocity, given the partial derivatives of `a` and the other one of the two vectors
    let half_rows = |da: Vector3, other: Vector3, position: bool| {
        // momentum and its norm
        let x = if position { v } else { -p };
        let (dx, dy, dz) = (Vector3::new(0.0, x.z, -x.y), Vector3::new(-x.z, 0.0, x.x), Vector3::new(x.y, -x.x, 0.0));
        let dm = Vector3::combine([momentum.x * o, momentum.y * o, momentum.z * o], [dx, dy, dz]);
        let dp = dm.scale(2.0 * m_mu);
        let de = Vector3::combine([half, -parameter / abs_a * half], [dp, da]);
        let di = Vector3::combine([ci * i1, -i1], [dm, dz]);
        let dre = Vector3::combine([m_mu, pv / mu], [other, dm]);
        let (from_node, truth) = if position {
            let along = Vector3::combine([c1, c2, c4, o], [dx, dy, dm, Vector3::new(-momentum.y, momentum.x, 0.0)]);
            (Vector3::combine([p.z * c5, c3 * c5], [along, Vector3::PLUS_K]), Vector3::combine([-sine, cosine, sine / r], [dp, dre, p]))
        } else { (Vector3::combine([c1, c2, c4], [dx, dy, dm]).scale(p.z * c5), Vector3::combine([-sine, cosine], [dp, dre])) };
        let dperigee = Vector3::combine([1.0, -1.0], [from_node, truth]);
        let dnode = Vector3::combine([momentum.x * o0, -momentum.y * o0], [dy, dx]);
        let au = Vector3::combine([1.0 / sqrt_mu_a, -s2a / sqrt_mu_a], [other, da]);
        let bu = Vector3::combine([ux * mu / 2.0, m * ux], [da, dm]);
        let cu = Vector3::combine([ux, -(pv * ux) * ux], [other, bu]);
        [da.scale(-1.0), de, di, dperigee, dnode, Vector3::combine([1.0, -e / (1.0 + r / abs_a)], [au, cu])]
    };
    Partials { position: if BOTH { half_rows(p.scale(-2.0 * (a * a) / (r * r2)), v, true) } else { [Vector3::ZERO; 6] },
        velocity: half_rows(v.scale(-2.0 * (a * a) / mu), p, false) }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// How the other anomalies change with the mean anomaly and the eccentricity.
    #[test]
    fn changes_of_anomalies_match_differences() {
        let (e, eccentric) = (0.3, 1.1f64);
        let mean = eccentric - e * eccentric.sin();
        let of = |mean: f64, e: f64| {
            let x = (0..50).fold(mean, |x, _| x - (x - e * x.sin() - mean) / (1.0 - e * x.cos()));
            [x, 2.0 * (((1.0 + e) / (1.0 - e)).sqrt() * (x / 2.0).tan()).atan()]
        };
        let [by_mean, by_e] = [[1e-5, 0.0], [0.0, 1e-5]].map(|[m, d]| { let (more, less) = (of(mean + m, e + d), of(mean - m, e - d)); [0, 1].map(|i| (more[i] - less[i]) / 2e-5) });
        let found = ellipse_anomalies(e, eccentric.sin_cos(), Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 0.0));
        for i in 0..2 { assert!((found[i].x - by_mean[i]).abs() < 1e-8 && (found[i].y - by_e[i]).abs() < 1e-8, "{i}"); }
    }
}
