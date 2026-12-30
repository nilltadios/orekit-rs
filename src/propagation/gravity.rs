//! Gravity field in normalized spherical harmonics, by the Holmes-Featherstone recursion.
mod field;
mod hessian;
pub use hessian::HessianWork;

use crate::math::fast::scalb;
use crate::math::Vector3;

/// Values are scaled by 2^-930 so that high orders do not underflow near the poles.
const SCALING: i32 = 930;

/// A fixed set of normalized coefficients, ready for evaluation.
#[derive(Clone, Debug)]
pub struct Gravity {
    pub degree: usize, pub order: usize,
    /// Reference radius (m) and central attraction (m^3/s^2).
    pub ae: f64, pub mu: f64,
    /// Orders from highest to lowest, in the order the recursion visits them.
    rows: Vec<Row>,
    /// C and S coefficients, in the order of [`Gravity::terms`].
    cs: Vec<[f64; 2]>,
}

/// Everything for one order m; entries are for degrees max(2, m) and up.
#[derive(Clone, Debug)]
struct Row {
    m: usize,
    /// P(m, m), where the recursion starts, if m >= 2.
    sectorial: Option<f64>,
    /// Recursion factors, zero at the sectorial entry.
    g: Vec<f64>, h: Vec<f64>, e: Vec<f64>,
}

/// Reusable work space, so that evaluation never allocates.
#[derive(Clone, Debug, Default)]
pub struct GravityWork { p0: Vec<f64>, p1: Vec<f64>, p2: Vec<f64>, d: Vec<f64>, a_r_n: Vec<f64>, n_r: Vec<f64>, cos: Vec<f64>, sin: Vec<f64> }

impl Gravity {
    /// `cs(n, m)` gives the normalized coefficients (C, S).
    pub fn new(degree: usize, order: usize, ae: f64, mu: f64, cs: impl Fn(usize, usize) -> [f64; 2]) -> Self {
        let mut field = Self::without_coefficients(degree, order, ae, mu);
        field.cs = field.terms().map(|(n, m)| cs(n, m)).collect();
        field
    }

    /// Only the factors of the recursion, for coefficients that change with time: see [`Gravity::acceleration_with`].
    pub fn without_coefficients(degree: usize, order: usize, ae: f64, mu: f64) -> Self {
        let mut sectorial = vec![scalb(1.0, -SCALING)];
        for m in 1..=degree {
            let f = if m == 1 { 3f64.sqrt() } else { ((2 * m + 1) as f64 / (2.0 * m as f64)).sqrt() };
            sectorial.push(f * sectorial[m - 1]);
        }
        let rows = (0..=degree).rev().map(|m| {
            let first = m.max(2);
            let j = if m == 0 { 2.0 } else { 1.0 };
            let f = |n: usize| ((n - m) as f64) * (n + m + 1) as f64;
            let row = |v: &dyn Fn(usize) -> f64| (first..=degree).map(|n| if n == m { 0.0 } else { v(n) }).collect::<Vec<_>>();
            Row {
                m, sectorial: (m >= 2).then(|| sectorial[m]),
                g: row(&|n| (2 * (m + 1)) as f64 / (j * f(n)).sqrt()),
                h: row(&|n| (((n + m + 2) * (n - m - 1)) as f64 / (j * f(n))).sqrt()),
                e: row(&|n| (f(n) / j).sqrt()),
            }
        }).collect();
        Self { degree, order, ae, mu, rows, cs: Vec::new() }
    }

    /// Degree and order of each coefficient, in the order they are stored.
    pub fn terms(&self) -> impl Iterator<Item = (usize, usize)> + use<> {
        let degree = self.degree;
        (0..=self.order.min(degree)).rev().flat_map(move |m| (m.max(2)..=degree).map(move |n| (n, m)))
    }

    /// C and S coefficients, in the order of [`Gravity::terms`].
    pub fn coefficients(&self) -> &[[f64; 2]] { &self.cs }

    /// Acceleration due to the non-central part of the field, at a position in the Earth-fixed frame.
    pub fn acceleration(&self, p: Vector3, w: &mut GravityWork) -> Vector3 { self.acceleration_with(&self.cs, p, w) }

    /// The same with other coefficients (C, S), in the order of [`Gravity::terms`].
    pub fn acceleration_with(&self, cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork) -> Vector3 { self.acceleration_by(self.mu, cs, p, w) }

    /// The same with another central attraction too.
    pub fn acceleration_by(&self, mu: f64, cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork) -> Vector3 {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.acceleration_avx2(mu, cs, p, w) };
        }
        self.acceleration_impl(mu, cs, p, w)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn acceleration_avx2(&self, mu: f64, cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork) -> Vector3 { self.acceleration_impl(mu, cs, p, w) }

    #[inline(always)]
    fn acceleration_impl(&self, mu: f64, mut cs: &[[f64; 2]], p: Vector3, w: &mut GravityWork) -> Vector3 {
        let Vector3 { x, y, z } = p;
        let r2 = x * x + y * y + z * z;
        let r = r2.sqrt();
        let rho2 = x * x + y * y;
        let rho = rho2.sqrt();
        let (t, u, t_u) = (z / r, rho / r, z / rho);
        let u2 = u * u;
        w.prepare(self.degree, self.order, self.ae / r, r, x / rho, y / rho);

        let degree = self.degree;
        let (mut value, mut dr, mut dl, mut dt) = (0.0, 0.0, 0.0, 0.0);
        for row in &self.rows {
            let m = row.m as f64;
            let len = row.g.len();
            let from = degree + 1 - len;
            let (p1, p2, a_r_n, n_r) = (&w.p1[from..], &w.p2[from..], &w.a_r_n[from..], &w.n_r[from..]);
            let (p1, p2, a_r_n, n_r) = (&p1[..len], &p2[..len], &a_r_n[..len], &n_r[..len]);
            let (p0, d) = (&mut w.p0[from..][..len], &mut w.d[from..][..len]);
            let (g, h, e) = (&row.g[..len], &row.h[..len], &row.e[..len]);
            for k in 0..len { p0[k] = g[k] * t * p1[k] - h[k] * u2 * p2[k]; }
            if let Some(s) = row.sectorial { p0[0] = s; }
            let mt = m * t_u;
            for k in 0..len { d[k] = mt * p0[k] - e[k] * u * p1[k]; }
            if row.m <= self.order {
                // sums over the degree: value C and S, latitude derivative C and S, radial derivative C and S
                let (mut a, mut b) = ([0.0; 4], [0.0; 2]);
                let (now, rest) = cs.split_at(len);
                cs = rest;
                for k in 0..len {
                    let q = [a_r_n[k] * now[k][0], a_r_n[k] * now[k][1]];
                    let v = [p0[k] * q[0], p0[k] * q[1], d[k] * q[0], d[k] * q[1]];
                    for i in 0..4 { a[i] += v[i]; }
                    for i in 0..2 { b[i] -= n_r[k] * v[i]; }
                }
                let (s, c) = (w.sin[row.m], w.cos[row.m]);
                value = value * u + s * a[1] + c * a[0];
                dr = dr * u + s * b[1] + c * b[0];
                dl = dl * u + m * (c * a[1] - s * a[0]);
                dt = dt * u + s * a[3] + c * a[2];
            }
            // orders m+1 and m+2 for the next row
            std::mem::swap(&mut w.p2, &mut w.p1);
            std::mem::swap(&mut w.p1, &mut w.p0);
        }
        let [value, dr, dl, dt] = [value, dr, dl, dt].map(|v| scalb(v, SCALING));
        let mu_r = mu / r;
        let dr = mu_r * dr - value * mu_r / r;
        let (dl, dt) = (dl * mu_r, dt * mu_r);
        // spherical to Cartesian gradient
        Vector3::new(
            dr * (x / r) + dl * (-y / rho2) + dt * (x * z / (rho * r2)),
            dr * (y / r) + dl * (x / rho2) + dt * (y * z / (rho * r2)),
            dr * (z / r) + dt * (-rho / r2))
    }

    /// Potential of the non-central part of the field (m2/s2), at a position in the Earth-fixed frame.
    pub fn potential(&self, p: Vector3, w: &mut GravityWork) -> f64 {
        let r = p.norm();
        let rho = (p.x * p.x + p.y * p.y).sqrt();
        let (t, u) = (p.z / r, rho / r);
        let u2 = u * u;
        w.prepare(self.degree, self.order, self.ae / r, r, p.x / rho, p.y / rho);
        let (mut value, mut cs) = (0.0, &self.cs[..]);
        for row in &self.rows {
            let first = self.degree + 1 - row.g.len();
            for (k, (g, h)) in row.g.iter().zip(&row.h).enumerate() {
                let n = first + k;
                w.p0[n] = g * t * w.p1[n] - h * u2 * w.p2[n];
            }
            if let Some(s) = row.sectorial { w.p0[first] = s; }
            if row.m <= self.order {
                let (now, rest) = cs.split_at(row.g.len());
                cs = rest;
                let mut sums = [0.0; 2];
                for ((p, a), k) in w.p0[first..].iter().zip(&w.a_r_n[first..]).zip(now) {
                    for i in 0..2 { sums[i] += p * a * k[i]; }
                }
                value = value * u + w.sin[row.m] * sums[1] + w.cos[row.m] * sums[0];
            }
            std::mem::swap(&mut w.p2, &mut w.p1);
            std::mem::swap(&mut w.p1, &mut w.p0);
        }
        self.mu * scalb(value, SCALING) / r
    }
}

impl GravityWork {
    /// Powers of the radius ratio, n/r, and cosines and sines of multiples of the longitude.
    fn prepare(&mut self, degree: usize, order: usize, a_r: f64, r: f64, cos: f64, sin: f64) {
        for v in [&mut self.p0, &mut self.p1, &mut self.p2, &mut self.d, &mut self.a_r_n, &mut self.n_r] {
            v.resize(degree + 1, 0.0);
        }
        // all of them: what is left in the others of a point that was not a number is multiplied by factors of zero, and would not be a number again
        for v in [&mut self.p0, &mut self.p1, &mut self.p2, &mut self.d] { v.fill(0.0); }
        self.cos.resize(order + 1, 0.0);
        self.sin.resize(order + 1, 0.0);
        self.a_r_n[0] = 1.0;
        if degree > 0 { self.a_r_n[1] = a_r; }
        for n in 2..=degree { self.a_r_n[n] = self.a_r_n[n / 2] * self.a_r_n[n - n / 2]; }
        for n in 0..=degree { self.n_r[n] = n as f64 / r; }
        let (c, s) = (&mut self.cos, &mut self.sin);
        (c[0], s[0]) = (1.0, 0.0);
        if order > 0 { (c[1], s[1]) = (cos, sin); }
        for m in 2..=order {
            let (p, q) = (m / 2, m - m / 2);
            (c[m], s[m]) = (c[p] * c[q] - s[p] * s[q], s[p] * c[q] + c[p] * s[q]);
        }
    }
}
