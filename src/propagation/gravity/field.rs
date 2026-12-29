//! The gravity field's acceleration with derivatives.
use super::{Gravity, SCALING};
use crate::coordinates::Triple;
use crate::math::scalar::Scalar;
use std::array::from_fn;

impl Gravity {
    /// [`Gravity::acceleration_with`] with derivatives, which rounds in another way.
    pub fn field_acceleration<T: Scalar>(&self, mut coefficients: &[[f64; 2]], p: Triple<T>) -> Triple<T> {
        let ([x, y, z], degree) = (p.0, self.degree);
        let rho2 = x.square() + y.square();
        let rho = rho2.sqrt();
        let r2 = rho2 + z.square();
        let r = r2.sqrt();
        let (t, u, t_u) = (z / r, rho / r, z / rho);
        let u2 = u.square();
        let mut powers = vec![T::ONE; degree + 1];
        if degree > 0 { powers[1] = r.inverse() * self.ae; }
        for n in 2..=degree { powers[n] = powers[n / 2] * powers[n - n / 2]; }
        let mut turns = vec![[T::ONE, T::ZERO]; self.order + 1];
        if self.order > 0 { turns[1] = [x / rho, y / rho]; }
        for m in 2..=self.order {
            let ([cp, sp], [cq, sq]) = (turns[m / 2], turns[m - m / 2]);
            turns[m] = [cp * cq - sp * sq, sp * cq + cp * sq];
        }
        let [mut p0, mut p1, mut p2, mut d] = from_fn(|_| vec![T::ZERO; degree + 1]);
        let (mut value, mut dr, mut dl, mut dt) = (T::ZERO, T::ZERO, T::ZERO, T::ZERO);
        for row in &self.rows {
            let (m, from) = (row.m as f64, degree + 1 - row.g.len());
            for (k, n) in (from..=degree).enumerate() {
                match (k, row.sectorial) {
                    (0, Some(s)) => { p0[n] = T::from(s); d[n] = t_u * m * p0[n]; }
                    _ => {
                        p0[n] = t * row.g[k] * p1[n] - u2 * p2[n] * row.h[k];
                        d[n] = t_u * m * p0[n] - u * row.e[k] * p1[n];
                    }
                }
            }
            if row.m <= self.order {
                // sums over the degree: of the value and its slopes by the radius and the polar angle, for C and S
                let mut a = [[T::ZERO; 3]; 2];
                let (now, rest) = coefficients.split_at(row.g.len());
                coefficients = rest;
                for (n, now) in (from..=degree).zip(now) {
                    let over = r.inverse() * n as f64;
                    for (a, c) in a.iter_mut().zip(now) {
                        let q = powers[n] * *c;
                        let (v, slope) = (p0[n] * q, d[n] * q);
                        *a = [a[0] + v, a[1] - over * v, a[2] + slope];
                    }
                }
                let ([c, s], [ca, sa]) = (turns[row.m], a);
                value = value * u + s * sa[0] + c * ca[0];
                dr = dr * u + s * sa[1] + c * ca[1];
                dl = dl * u + (c * sa[0] - s * ca[0]) * m;
                dt = dt * u + s * sa[2] + c * ca[2];
            }
            std::mem::swap(&mut p2, &mut p1);
            std::mem::swap(&mut p1, &mut p0);
        }
        let [value, dr, dl, dt] = [value, dr, dl, dt].map(|v| v.scalb(SCALING));
        let mu_r = r.inverse() * T::from(self.mu);
        let dr = mu_r * dr - value * mu_r / r;
        let (dl, dt) = (dl * mu_r, dt * mu_r);
        let across = rho * r2;
        Triple([
            dr * (x / r) + dl * (-y / rho2) + dt * (x * z / across),
            dr * (y / r) + dl * (x / rho2) + dt * (y * z / across),
            dr * (z / r) + dt * (-rho / r2),
        ])
    }
}
