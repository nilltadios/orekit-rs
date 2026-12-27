//! The gravity field's acceleration together with its derivatives with respect to position.
use super::{Gravity, GravityWork, SCALING};
use crate::math::fast::scalb;
use crate::math::Vector3;

/// Reusable work space, besides [`GravityWork`].
#[derive(Clone, Debug, Default)]
pub struct HessianWork {
    /// First derivatives with respect to the polar angle for the order above, second derivatives, n (n + 1) / r^2.
    d1: Vec<f64>, d2: Vec<f64>, nn_r2: Vec<f64>,
}

impl Gravity {
    /// [`Gravity::acceleration_by`] and its symmetric Jacobian, in the Earth-fixed frame.
    pub fn acceleration_and_jacobian(&self, mu: f64, cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork, h: &mut HessianWork) -> (Vector3, [[f64; 3]; 3]) {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.jacobian_avx2(mu, cs, p, w, h) };
        }
        self.jacobian_impl(mu, cs, p, w, h)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn jacobian_avx2(&self, mu: f64, cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork, h: &mut HessianWork) -> (Vector3, [[f64; 3]; 3]) { self.jacobian_impl(mu, cs, p, w, h) }

    #[inline(always)]
    fn jacobian_impl(&self, mu: f64, mut cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork, work: &mut HessianWork) -> (Vector3, [[f64; 3]; 3]) {
        let Vector3 { x, y, z } = p;
        let rho2 = x * x + y * y;
        let rho = rho2.sqrt();
        let r2 = rho2 + z * z;
        let r = r2.sqrt();
        let (t, u, t_u) = (z / r, rho / r, z / rho);
        let u2 = u * u;
        w.prepare(self.degree, self.order, self.ae / r, r, x / rho, y / rho);
        work.d1.clear();
        for v in [&mut work.d1, &mut work.d2, &mut work.nn_r2] { v.resize(self.degree + 1, 0.0); }
        for (n, (nn, n_r)) in work.nn_r2.iter_mut().zip(&w.n_r).enumerate() { *nn = n_r * (n + 1) as f64 / r; }

        let degree = self.degree;
        // gradient and lower half of the Hessian in distance, longitude and polar angle
        let (mut g, mut h) = ([0.0; 3], [0.0; 6]);
        let mut value = 0.0;
        for row in &self.rows {
            let m = row.m as f64;
            let len = row.g.len();
            let from = degree + 1 - len;
            let (p1, p2, a_r_n, n_r) = (&w.p1[from..][..len], &w.p2[from..][..len], &w.a_r_n[from..][..len], &w.n_r[from..][..len]);
            let (p0, d) = (&mut w.p0[from..][..len], &mut w.d[from..][..len]);
            let (d1, d2, nn_r2) = (&work.d1[from..][..len], &mut work.d2[from..][..len], &work.nn_r2[from..][..len]);
            let (gn, hn, e) = (&row.g[..len], &row.h[..len], &row.e[..len]);
            for k in 0..len { p0[k] = gn[k] * t * p1[k] - hn[k] * u2 * p2[k]; }
            if let Some(s) = row.sectorial { p0[0] = s; }
            let mt = m * t_u;
            for k in 0..len { d[k] = mt * p0[k] - e[k] * u * p1[k]; }
            for k in 0..len { d2[k] = m * (t_u * d[k] - p0[k] / u2) - e[k] * u * d1[k]; }
            if row.m <= self.order {
                // sums over the degree, each for C and S: value and polar derivative, the same times -n/r, and the other
                // second derivatives
                let (mut a, mut b, mut c) = ([0.0; 4], [0.0; 4], [0.0; 4]);
                let (now, rest) = cs.split_at(len);
                cs = rest;
                for k in 0..len {
                    let q = [a_r_n[k] * now[k][0], a_r_n[k] * now[k][1]];
                    let v = [p0[k] * q[0], p0[k] * q[1], d[k] * q[0], d[k] * q[1]];
                    let s = [nn_r2[k] * v[0], nn_r2[k] * v[1], d2[k] * q[0], d2[k] * q[1]];
                    for i in 0..4 { a[i] += v[i]; }
                    for i in 0..4 { b[i] -= n_r[k] * v[i]; }
                    for i in 0..4 { c[i] += s[i]; }
                }
                let (s, o) = (w.sin[row.m], w.cos[row.m]);
                value = value * u + s * a[1] + o * a[0];
                g[0] = g[0] * u + s * b[1] + o * b[0];
                g[1] = g[1] * u + m * (o * a[1] - s * a[0]);
                g[2] = g[2] * u + s * a[3] + o * a[2];
                h[0] = h[0] * u + s * c[1] + o * c[0];
                h[1] = h[1] * u + m * (o * b[1] - s * b[0]);
                h[2] = h[2] * u + s * b[3] + o * b[2];
                h[3] = h[3] * u - m * m * (s * a[1] + o * a[0]);
                h[4] = h[4] * u + m * (o * a[3] - s * a[2]);
                h[5] = h[5] * u + s * c[3] + o * c[2];
            }
            // orders m+1 and m+2 for the next row
            std::mem::swap(&mut w.p2, &mut w.p1);
            std::mem::swap(&mut w.p1, &mut w.p0);
            std::mem::swap(&mut work.d1, &mut w.d);
        }
        let mu_r = mu / r;
        let value = scalb(value, SCALING) * mu_r;
        let g = g.map(|v| scalb(v, SCALING));
        let h = h.map(|v| mu_r * scalb(v, SCALING));
        let g = [mu_r * g[0] - value / r, g[1] * mu_r, g[2] * mu_r];
        let h = [h[0] - 2.0 * g[0] / r, h[1] - g[1] / r, h[2] - g[2] / r, h[3], h[4], h[5]];
        to_cartesian(p, r, g, h)
    }
}

/// Converts a gradient with respect to distance, longitude and polar angle, and the lower half of the Hessian by rows,
/// as in Hipparchus' `SphericalCoordinates`.
fn to_cartesian(Vector3 { x, y, z }: Vector3, r: f64, g: [f64; 3], s: [f64; 6]) -> (Vector3, [[f64; 3]; 3]) {
    let (x2, y2, z2) = (x * x, y * y, z * z);
    let rho2 = x2 + y2;
    let rho = rho2.sqrt();
    let r2 = rho2 + z2;
    let j = [[x / r, y / r, z / r], [-y / rho2, x / rho2, 0.0], [x * z / (rho * r2), y * z / (rho * r2), -rho / r2]];
    let gradient = Vector3::new(
        g[0] * j[0][0] + g[1] * j[1][0] + g[2] * j[2][0],
        g[0] * j[0][1] + g[1] * j[1][1] + g[2] * j[2][1],
        g[0] * j[0][2] + g[2] * j[2][2]);
    let [s00, s10, s20, s11, s21, s22] = s;
    let hj = [
        [s00 * j[0][0] + s10 * j[1][0] + s20 * j[2][0], s00 * j[0][1] + s10 * j[1][1] + s20 * j[2][1], s00 * j[0][2] + s20 * j[2][2]],
        [s10 * j[0][0] + s11 * j[1][0] + s21 * j[2][0], s10 * j[0][1] + s11 * j[1][1] + s21 * j[2][1], 0.0],
        [s20 * j[0][0] + s21 * j[1][0] + s22 * j[2][0], s20 * j[0][1] + s21 * j[1][1] + s22 * j[2][1], s20 * j[0][2] + s22 * j[2][2]],
    ];
    let c00 = j[0][0] * hj[0][0] + j[1][0] * hj[1][0] + j[2][0] * hj[2][0];
    let c10 = j[0][1] * hj[0][0] + j[1][1] * hj[1][0] + j[2][1] * hj[2][0];
    let c20 = j[0][2] * hj[0][0] + j[2][2] * hj[2][0];
    let c11 = j[0][1] * hj[0][1] + j[1][1] * hj[1][1] + j[2][1] * hj[2][1];
    let c21 = j[0][2] * hj[0][1] + j[2][2] * hj[2][1];
    let c22 = j[0][2] * hj[0][2] + j[2][2] * hj[2][2];
    // second derivatives of the distance, longitude and polar angle
    let (xr3, yr3, zr3) = (x / r / r2, y / r / r2, z / r / r2);
    let (xp, yp) = (x / rho2, y / rho2);
    let rho_r2 = rho * r2;
    let rho2_r2 = rho * rho_r2;
    let rho_r4 = rho_r2 * r2;
    let rho3_r4 = rho_r4 * rho2;
    let k = 3.0 * rho2 + z2;
    let c00 = c00 + (g[0] * (y * yr3 + z * zr3) + g[1] * (2.0 * xp * yp) + g[2] * (z * (rho2_r2 - x2 * k) / rho3_r4));
    let c10 = c10 + (g[0] * (-x * yr3) + g[1] * (yp * yp - xp * xp) + g[2] * (-x * y * z * k / rho3_r4));
    let c20 = c20 + (g[0] * (-z * xr3) + g[2] * (x * (rho2 - z2) / rho_r4));
    let c11 = c11 + (g[0] * (x * xr3 + z * zr3) + g[1] * (-2.0 * xp * yp) + g[2] * (z * (rho2_r2 - y2 * k) / rho3_r4));
    let c21 = c21 + (g[0] * (-y * zr3) + g[2] * (y * (rho2 - z2) / rho_r4));
    let c22 = c22 + (g[0] * (x * xr3 + y * yr3) + g[2] * (2.0 * rho * zr3 / r));
    (gradient, [[c00, c10, c20], [c10, c11, c21], [c20, c21, c22]])
}
