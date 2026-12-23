//! Tesseral harmonics in resonance with the orbit, as `DSSTTesseral` for mean elements.
use super::coefficients::{self, factorial, v, Newcomb, Powers};
use super::zonal::ratios;
use super::{hansen, Auxiliary, Context, Elements, Harmonics};
use crate::math::fast::{atan2, powi, scalb, sin_cos};
use crate::math::polynomial::Polynomial;
use crate::math::{Rotation, Vector3};
use std::collections::HashMap;
use std::f64::consts::TAU;

/// For orbits of about the size and shape of the first one, which decide what is in resonance and how many terms count.
pub struct Tesseral<'a> {
    field: &'a Harmonics,
    /// Turning rate of the Earth (rad/s).
    rate: f64,
    resonances: Vec<Resonance>, v: Vec<Vec<f64>>, jacobi: HashMap<[i32; 3], Polynomial>, gamma: HashMap<[i32; 3], f64>,
}

/// `j` revolutions of the satellite take about as long as `m` of the Earth. Hansen coefficients for s = 0, 1, ... and s = -1, -2, ...
struct Resonance { m: i32, j: i32, up: Vec<hansen::Tesseral>, down: Vec<hansen::Tesseral> }

impl<'a> Tesseral<'a> {
    /// `None` if the degree is too high for exact fractions.
    pub fn new(field: &'a Harmonics, rate: f64, first: &Auxiliary, mu: f64) -> Option<Self> {
        let degree = field.degree as i32;
        let e_powers = match first.e { e if e <= 0.005 => 3, e if e <= 0.02 => 4, e if e <= 0.1 => 7, e if e <= 0.2 => 10, e if e <= 0.3 => 12, e if e <= 0.4 => 15, _ => 20 };
        let period = period(first, mu);
        let ratio = period / (TAU / rate);
        let tolerance = 1.0 / f64::max(10.0, 864000.0 / period);
        let mut newcomb = Newcomb::default();
        let mut t = Self { field, rate, resonances: Vec::new(), v: v(field.degree + 1), jacobi: HashMap::new(), gamma: HashMap::new() };
        for m in 1..=field.order as i32 {
            let resonance = ratio * m as f64;
            let j = (resonance + 0.5).floor() as i32;
            if j < 1 || j > 12.min(degree + 4) || (resonance - j as f64).abs() > tolerance { continue; }
            let mut hansen = |s: i32| hansen::Tesseral::new(degree, s, j, m.max(2).max(s.abs()), e_powers / 2, |rho, sigma, n, s| newcomb.get(rho, sigma, n, s));
            let up = (0..=(e_powers + j).min(degree)).map(&mut hansen).collect::<Vec<_>>();
            let down = (1..=(e_powers - j).min(degree).max(0)).map(|s| hansen(-s)).collect::<Vec<_>>();
            t.resonances.push(Resonance { m, j, up, down });
        }
        let last = |all: fn(&Resonance) -> usize| t.resonances.iter().map(all).max().unwrap_or(0) as i32;
        let (up, down) = (last(|r| r.up.len()), last(|r| r.down.len()));
        for m in t.resonances.iter().map(|r| r.m) {
            for s in -down..up {
                for n in (s.abs()..=degree).step_by(2).filter(|&n| n >= m.max(2)) {
                    let key = [(n - m).min(n - s.abs()), (m - s).abs(), (m + s).abs()];
                    if !t.jacobi.contains_key(&key) { t.jacobi.insert(key, coefficients::jacobi(key[0], key[1], key[2])?); }
                    if -m < s && s <= m { t.gamma.insert([m, n, s], coefficients::factorials_ratio(m, n, s)?); }
                }
            }
        }
        Some(t)
    }

    /// `to_inertial` leads from the Earth-fixed frame to that of the orbit.
    pub fn rates(&self, x: &Auxiliary, mu: f64, to_inertial: Rotation) -> Elements {
        let c = Context::new(x, mu, self.field.radius, to_inertial.apply(Vector3::PLUS_K));
        let [xb, yb] = [Vector3::PLUS_I, Vector3::PLUS_J].map(|v| to_inertial.apply(v));
        let theta = atan2(-x.f.dot(yb) + x.g.dot(xb), x.f.dot(xb) + x.g.dot(yb));
        let ratio = period(x, mu) / (TAU / self.rate);
        let degree = self.field.degree as i32;
        let radii = ratios(c.r_a, self.field.degree);
        let powers = [Powers::new(x.k, x.h, 2 * self.field.degree + 13), Powers::new(c.alpha, c.beta, 2 * self.field.degree + 1)];

        let mut u = [0.0; 7];
        for m in self.resonances.iter().map(|r| r.m) {
            let j = ((ratio * m as f64 + 0.5).floor() as i32).max(1);
            // if the resonance has become another one, Orekit has the coefficients only if they were needed at the start too, for no higher order
            let Some(r) = self.resonances.iter().rfind(|r| r.j == j).filter(|r| r.m <= m) else { return [f64::NAN; 6] };
            let (sin, cos) = sin_cos(j as f64 * x.longitude - m as f64 * theta);
            let mut sums = [[0.0; 2]; 7];
            let mut add = |s: i32, hansen: &hansen::Tesseral| {
                let part = self.sum(m, j, s, &hansen.at(x.e * x.e, c.chi), x, &c, &radii, &powers, degree);
                for (sum, p) in sums.as_flattened_mut().iter_mut().zip(part.as_flattened()) { *sum += p; }
            };
            for (s, up) in r.up.iter().enumerate() {
                add(s as i32, up);
                if let Some(down) = s.checked_sub(1).and_then(|i| r.down.get(i)) { add(-(s as i32), down); }
            }
            for (u, [with_cos, with_sin]) in u.iter_mut().zip(sums) { *u += cos * with_cos + sin * with_sin; }
        }
        let [ua, uh, uk, ul, ual, ube, uga] = u;
        let (ua, uh, uk, ul, ual, ube, uga) = (ua * (-c.mu_a / x.a), uh * c.mu_a, uk * c.mu_a, ul * c.mu_a, ual * c.mu_a, ube * c.mu_a, uga * c.mu_a);

        let ag = c.alpha * uga - c.gamma * ual;
        let ab = c.alpha * ube - c.beta * ual;
        let bg = c.beta * uga - c.gamma * ube;
        let hk = x.h * uk - x.k * uh;
        let last = (x.p * ag - x.q * bg) * c.o_ab;
        let rest = hk - ab - ul;
        [c.ax2_a * ul, -(c.b_a * uh + x.h * last + x.k * c.b_ab1 * ul), c.b_a * uk + x.k * last - x.h * c.b_ab1 * ul,
            c.c_2ab * (x.q * rest - ag), c.c_2ab * (x.p * rest - bg), -c.ax2_a * ua + c.b_ab1 * (x.h * uh + x.k * uk) + last]
    }

    /// Derivatives of the potential with respect to a, h, k, the mean longitude, alpha, beta and gamma, as factors of the cosine and the sine.
    #[allow(clippy::too_many_arguments)]
    fn sum(&self, m: i32, j: i32, s: i32, hansen: &hansen::TesseralAt, x: &Auxiliary, c: &Context, radii: &[f64], [kh, ab]: &[Powers; 2], degree: i32) -> [[f64; 2]; 7] {
        let mut u = [[0.0; 2]; 7];
        // G and H from the powers of k + i h and of alpha + i beta
        let sign = |i: i32| if i < 0 { -1.0 } else { 1.0 };
        let to_j = (s - j).abs();
        let to_m = (s - m).abs();
        let g_h = |[c, sn]: [f64; 2], [ca, sa]: [f64; 2]| if s.abs() <= m {
            [c * ca - sign(s - j) * sn * sa, c * sa + sign(s - j) * sn * ca]
        } else {
            [c * ca + sign(s - j) * sign(s - m) * sn * sa, -sign(s - m) * c * sa + sign(s - j) * sn * ca]
        };
        let [g, h] = g_h(kh.get(to_j), ab.get(to_m));
        let by = [g_h(kh.by_h(to_j), ab.get(to_m)), g_h(kh.by_k(to_j), ab.get(to_m)), g_h(kh.get(to_j), ab.by_k(to_m)), g_h(kh.get(to_j), ab.by_h(to_m))];
        for n in (s.abs()..=degree).step_by(2).filter(|&n| n >= m.max(2)) {
            let index = n as usize;
            let (knj, slope) = hansen.get(n);
            let (inclination, inclination_slope) = self.inclination(m, n, s, c.gamma);
            let (jacobi, jacobi_slope) = value_and_slope(&self.jacobi[&[(n - m).min(n - s.abs()), (m - s).abs(), (m + s).abs()]], c.gamma);
            let (cnm, snm) = (self.field.c[index][m as usize], self.field.s[index][m as usize]);
            let parity = if s < 0 && s % 2 != 0 { -1.0 } else { 1.0 };
            let vmns = parity * factorial(n + s.abs()) * self.v[index][s.unsigned_abs() as usize] / factorial(n - m);
            let c0 = radii[index] * vmns;
            let c1 = c0 * inclination * jacobi;
            let c2 = c1 * knj;
            let mixed = |g: f64, h: f64| [g * cnm + h * snm, g * snm - h * cnm];
            let [with_cos, with_sin] = mixed(g, h);
            let twice = [2.0 * slope * with_cos, 2.0 * slope * with_sin];
            let of_a = (n + 1) as f64 * c2;
            let of_l = j as f64 * c2;
            let of_gamma = c0 * knj * (jacobi * inclination_slope + inclination * jacobi_slope);
            u[0][0] += of_a * with_cos;
            u[0][1] += of_a * with_sin;
            u[1][0] += c1 * (knj * (cnm * by[0][0] + snm * by[0][1]) + x.h * twice[0]);
            u[1][1] += c1 * (knj * (snm * by[0][0] - cnm * by[0][1]) + x.h * twice[1]);
            u[2][0] += c1 * (knj * (cnm * by[1][0] + snm * by[1][1]) + x.k * twice[0]);
            u[2][1] += c1 * (knj * (snm * by[1][0] - cnm * by[1][1]) + x.k * twice[1]);
            u[3][0] += of_l * with_sin;
            u[3][1] += -of_l * with_cos;
            for (i, [g, h]) in [(4, by[2]), (5, by[3])] {
                let [a, b] = mixed(g, h);
                u[i][0] += c2 * a;
                u[i][1] += c2 * b;
            }
            u[6][0] += of_gamma * with_cos;
            u[6][1] += of_gamma * with_sin;
        }
        u
    }

    /// Function of the inclination and its derivative with respect to gamma.
    fn inclination(&self, m: i32, n: i32, s: i32, gamma: f64) -> (f64, f64) {
        let t = 1.0 + gamma;
        let sign = if (m - s) & 1 == 0 { 1.0 } else { -1.0 };
        let (value, power) = if s <= -m { (sign * scalb(powi(t, -m as i64), s), -m) }
            else if s <= m { (sign * scalb(powi(t, s as i64), -m) * self.gamma[&[m, n, s]], s) }
            else { (scalb(powi(t, m as i64), -s), m) };
        (value, power as f64 * value / t)
    }
}

fn period(x: &Auxiliary, mu: f64) -> f64 { if x.a < 0.0 { f64::INFINITY } else { TAU / ((mu / x.a.abs()).sqrt() / x.a.abs()) } }

fn value_and_slope(p: &Polynomial, x: f64) -> (f64, f64) {
    let c = p.coefficients();
    let degree = c.len() - 1;
    let (mut value, mut slope) = (c[degree], c[degree] * degree as f64);
    for j in (1..degree).rev() {
        value = value * x + c[j];
        slope = slope * x + c[j] * j as f64;
    }
    if degree > 0 { value = value * x + c[0]; }
    (value, slope)
}
