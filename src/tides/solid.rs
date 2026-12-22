//! Tides of the solid Earth: its deformation by the Sun and the Moon and by the motion of the pole.
use super::tables::{LOVE, PERMANENT_TIDE, SOLID};
use super::ARC_SECOND;
use crate::frames::poisson::Arguments;
use crate::math::Vector3;
use crate::propagation::Gravity;

type Table = [[f64; 5]; 5];

/// Changes of the gravity field up to degree and order 4.
#[derive(Clone, Debug)]
pub struct SolidTides {
    pub(super) field: Gravity,
    /// Taken off C20, because the main gravity field has it already.
    permanent: f64,
    pole: bool,
    /// Factors of the recursion for Legendre functions, by degree and order; the last ones by order.
    a: Table, b: Table, d: [f64; 4],
}

impl SolidTides {
    pub const TERMS: usize = 12;

    /// `ae` and `mu` are those of the main gravity field, and `zero_tide` tells whether it contains the permanent tide.
    /// `pole` adds the solid Earth pole tide.
    pub fn new(ae: f64, mu: f64, zero_tide: bool, pole: bool) -> Self {
        let table = |f: &dyn Fn(f64, f64) -> f64| std::array::from_fn(|n| std::array::from_fn(|m| if m < n { f(n as f64, m as f64) } else { 0.0 }));
        Self {
            field: Gravity::without_coefficients(4, 4, ae, mu), permanent: if zero_tide { PERMANENT_TIDE } else { 0.0 }, pole,
            a: table(&|n, m| ((2.0 * n - 1.0) * (2.0 * n + 1.0) / ((n - m) * (n + m))).sqrt()),
            b: table(&|n, m| ((2.0 * n + 1.0) * (n + m - 1.0) * (n - m - 1.0) / ((n - m) * (n + m) * (2.0 * n - 3.0))).sqrt()),
            d: std::array::from_fn(|m| ((2 * m + 1) as f64 / (2.0 * m as f64)).sqrt()),
        }
    }

    /// Normalized Legendre functions up to order 3 for the cosine `t` and sine `u` of the polar angle.
    fn legendre(&self, t: f64, u: f64) -> Table {
        let (a, b) = (&self.a, &self.b);
        let mut p = [[0.0; 5]; 5];
        p[0][0] = 1.0;
        p[1][0] = a[1][0] * t;
        p[1][1] = 3f64.sqrt() * u;
        for m in 2..4 {
            p[m][m - 1] = a[m][m - 1] * t * p[m - 1][m - 1];
            p[m][m] = self.d[m] * u * p[m - 1][m - 1];
        }
        for m in 0..4 {
            for n in m + 2..5 { p[n][m] = a[n][m] * t * p[n - 1][m] - b[n][m] * p[n - 2][m]; }
        }
        p
    }

    /// Adds the tide raised by one body, given its Earth-fixed position and gravitational coefficient (equations 6.6 and 6.7).
    fn raise(&self, position: Vector3, gm: f64, c: &mut Table, s: &mut Table) {
        let Vector3 { x, y, z } = position;
        let r = (x * x + y * y + z * z).sqrt();
        let rho = (x * x + y * y).sqrt();
        let p = self.legendre(z / r, rho / r);
        let (cos, sin) = (x / rho, y / rho);
        let ratio = self.field.ae / r;
        let mut start = gm / self.field.mu;
        let (mut cos_m, mut sin_m) = (1.0, 0.0);
        for m in 0..4 {
            let mut power = start;
            for n in m..4 {
                power *= ratio;
                if n < 2 { continue; }
                let k = power / (2 * n + 1) as f64 * p[n][m];
                let (k_cos, k_sin) = (k * cos_m, k * sin_m);
                let [real, imaginary, plus] = LOVE[n - 2][m];
                c[n][m] += real * k_cos + imaginary * k_sin;
                s[n][m] += real * k_sin - imaginary * k_cos;
                if n == 2 {
                    c[4][m] += plus * k_cos;
                    s[4][m] += plus * k_sin;
                }
            }
            (cos_m, sin_m) = (cos_m * cos - sin_m * sin, sin_m * cos + cos_m * sin);
            start *= ratio;
        }
    }

    /// Coefficients for the bodies (Earth-fixed position and gravitational coefficient) that raise the tides.
    pub(super) fn coefficients(&self, bodies: &[(Vector3, f64)], arguments: &Arguments, [m1, m2]: [f64; 2]) -> [[f64; 2]; Self::TERMS] {
        let (mut c, mut s) = ([[0.0; 5]; 5], [[0.0; 5]; 5]);
        for &(position, gm) in bodies { self.raise(position, gm, &mut c, &mut s); }
        let [c20, c21, s21, c22, s22] = SOLID.value(arguments);
        c[2][0] += c20;
        c[2][1] += c21;
        s[2][1] += s21;
        c[2][2] += c22;
        s[2][2] += s22;
        c[2][0] -= self.permanent;
        if self.pole {
            const FACTOR: f64 = -1.333e-9 / ARC_SECOND;
            c[2][1] += FACTOR * (m1 + 0.0115 * m2);
            s[2][1] += FACTOR * (m2 - 0.0115 * m1);
        }
        let mut out = [[0.0; 2]; Self::TERMS];
        for (o, (n, m)) in out.iter_mut().zip(self.field.terms()) { *o = [c[n][m], s[n][m]]; }
        out
    }
}
