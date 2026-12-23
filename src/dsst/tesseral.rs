//! Tesseral harmonics, as `DSSTTesseral`: the mean elements feel those in resonance with the orbit, the others give short-period terms.
use super::coefficients::{self, factorial, v, value_and_slope, Newcomb, Powers};
use super::zonal::ratios;
use super::{hansen, Auxiliary, Context, Elements, Harmonics};
use crate::math::fast::{atan2, powi, scalb, sin_cos};
use crate::math::gradient::Triple;
use crate::math::polynomial::Polynomial;
use crate::math::{Rotation, Vector3};
use std::collections::HashMap;
use std::f64::consts::TAU;

/// For orbits of about the size and shape of the first one, which decide what is in resonance and how many terms count. Results are not
/// numbers if the degree is too high for exact fractions.
pub struct Tesseral<'a> {
    field: &'a Harmonics,
    /// Turning rate of the Earth (rad/s).
    rate: f64,
    e_powers: i32,
    /// Orders in resonance, with the number of revolutions of the satellite that take about as long as so many of the Earth.
    resonances: Vec<(i32, i32)>,
    /// Hansen coefficients by s and j; all of them exist with short-period terms, and only those of the first resonances without.
    hansen: HashMap<[i32; 2], hansen::Tesseral>, newcomb: Newcomb, short: bool,
    tables: Tables,
}

/// Numbers made on demand.
struct Tables { v: Vec<Vec<f64>>, jacobi: HashMap<[i32; 3], Polynomial>, ratios: HashMap<[i32; 3], f64> }

/// What the sums need to know about an orbit: radii holds the powers of the Earth's radius over a, and powers those of k + i h and alpha + i beta.
struct Place<'a> { x: &'a Auxiliary, c: Context<f64>, radii: Vec<f64>, powers: [Powers<f64>; 2], field: &'a Harmonics }

impl<'a> Place<'a> {
    fn new(field: &'a Harmonics, x: &'a Auxiliary, mu: f64, pole: Vector3) -> Self {
        let c = Context::new(x, mu, field.radius, pole);
        Self { x, c, radii: ratios(c.r_a, field.degree), field, powers: [Powers::new(x.k, x.h, 2 * field.degree + 13), Powers::new(c.alpha, c.beta, 2 * field.degree + 1)] }
    }

    /// Rates by the derivatives of the potential that `Tables::sum` gives.
    fn rates(&self, [ua, uh, uk, ul, ual, ube, uga]: [f64; 7]) -> Elements {
        let Self { x, c, .. } = self;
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
}

/// Angle between the Earth and the equinoctial frame.
pub(super) fn turn(x: &Auxiliary, to_inertial: Rotation) -> f64 {
    let [xb, yb] = [Vector3::PLUS_I, Vector3::PLUS_J].map(|v| Triple::from(to_inertial.apply(v)));
    atan2(-x.f.dot(yb) + x.g.dot(xb), x.f.dot(xb) + x.g.dot(yb))
}

impl<'a> Tesseral<'a> {
    /// `short` if short-period terms are wanted too.
    pub fn new(field: &'a Harmonics, rate: f64, first: &Auxiliary, mu: f64, short: bool) -> Self {
        let e_powers = match first.e { e if e <= 0.005 => 3, e if e <= 0.02 => 4, e if e <= 0.1 => 7, e if e <= 0.2 => 10, e if e <= 0.3 => 12, e if e <= 0.4 => 15, _ => 20 };
        let period = period(first, mu);
        let ratio = period / (TAU / rate);
        let tolerance = 1.0 / f64::max(10.0, 864000.0 / period);
        let resonances = (1..=field.order as i32).filter_map(|m| {
            let resonance = ratio * m as f64;
            let j = (resonance + 0.5).floor() as i32;
            (j > 0 && j <= frequencies(field) && (resonance - j as f64).abs() <= tolerance).then_some((m, j))
        }).collect();
        let tables = Tables { v: v(field.degree + 1), jacobi: HashMap::new(), ratios: HashMap::new() };
        let mut t = Self { field, rate, e_powers, resonances, hansen: HashMap::new(), newcomb: Newcomb::default(), short, tables };
        if !short {
            for (m, j) in t.resonances.clone() { for s in t.range(j) { t.add_hansen(s, j, m); } }
        }
        t
    }

    /// The indices s for a resonance, in the order of the sum.
    fn range(&self, j: i32) -> Vec<i32> {
        let degree = self.field.degree as i32;
        (0..=(self.e_powers + j).min(degree)).flat_map(|s| [Some(s), Some(-s).filter(|_| s > 0 && s <= (self.e_powers - j).min(degree))]).flatten().collect()
    }

    fn add_hansen(&mut self, s: i32, j: i32, m: i32) {
        let Self { field, e_powers, newcomb, .. } = self;
        let new = hansen::Tesseral::new(field.degree as i32, s, j, m.max(2).max(s.abs()), *e_powers / 2, |rho, sigma, n, s| newcomb.get(rho, sigma, n, s));
        self.hansen.insert([s, j], new);
    }

    /// Sum over s of the derivatives of the potential for one angle. `None` without Hansen coefficients.
    fn sum(&mut self, m: i32, j: i32, range: &[i32], place: &Place) -> Option<[[f64; 2]; 7]> {
        let mut sums = [[0.0; 2]; 7];
        for &s in range {
            let key = [if j < 0 { -s } else { s }, j.abs()];
            if self.short && key[1] <= frequencies(self.field) && !self.hansen.contains_key(&key) { self.add_hansen(key[0], key[1], 0); }
            let hansen = self.hansen.get(&key)?.at(place.x.e * place.x.e, place.c.chi);
            let part = self.tables.sum(m, j, s, &hansen, place);
            for (sum, p) in sums.as_flattened_mut().iter_mut().zip(part.as_flattened()) { *sum += p; }
        }
        Some(sums)
    }

    /// `to_inertial` leads from the Earth-fixed frame to that of the orbit.
    pub fn rates(&mut self, x: &Auxiliary, mu: f64, to_inertial: Rotation) -> Elements {
        let place = Place::new(self.field, x, mu, to_inertial.apply(Vector3::PLUS_K));
        let theta = turn(x, to_inertial);
        let ratio = period(x, mu) / (TAU / self.rate);
        let mut u = [0.0; 7];
        for i in 0..self.resonances.len() {
            let m = self.resonances[i].0;
            // if the resonance has become another one, Orekit may lack coefficients
            let j = ((ratio * m as f64 + 0.5).floor() as i32).max(1);
            let Some(sums) = self.sum(m, j, &self.range(j), &place) else { return [f64::NAN; 6] };
            let (sin, cos) = sin_cos(j as f64 * x.longitude - m as f64 * theta);
            for (u, [with_cos, with_sin]) in u.iter_mut().zip(sums) { *u += cos * with_cos + sin * with_sin; }
        }
        place.rates(u)
    }

    /// Pairs (m, j) of the angles j L - m theta of the short-period terms, those that depend on the Earth's turning only first.
    pub fn angles(&self) -> Vec<(i32, i32)> {
        let (orders, last) = (1..=self.field.order as i32, frequencies(self.field));
        let others = orders.clone().flat_map(|m| (-last..=last).filter(move |&j| j != 0).map(move |j| (m, j))).filter(|a| !self.resonances.contains(a));
        orders.map(|m| (m, 0)).chain(others).collect()
    }

    /// Factors of the cosine and the sine of these angles, one after the other.
    pub fn short_period(&mut self, x: &Auxiliary, mu: f64, pole: Vector3) -> Vec<Elements> {
        let place = Place::new(self.field, x, mu, pole);
        let n = (mu / x.a.abs()).sqrt() / x.a.abs();
        let slower = 1.5 * n / x.a;
        let (degree, order) = (self.field.degree as i32, self.field.order as i32);
        self.angles().into_iter().flat_map(|(m, j)| {
            let last = if j == 0 { 4.min(degree - 2) } else { 4.min(order) };
            let range: Vec<i32> = (0..=last).flat_map(|s| [Some(s), Some(-s).filter(|_| s > 0)]).flatten().collect();
            let Some(sums) = self.sum(m, j, &range, &place) else { return [[f64::NAN; 6]; 2] };
            let [c, s] = [0, 1].map(|i| place.rates(sums.map(|u| u[i])));
            let time = 1.0 / (j as f64 * n - m as f64 * self.rate);
            let (mut by_cos, mut by_sin) = (s.map(|s| -s), c);
            by_cos[5] += slower * time * c[0];
            by_sin[5] += slower * time * s[0];
            [by_cos, by_sin].map(|by| by.map(|b| b * time))
        }).collect()
    }
}

/// Largest j.
fn frequencies(field: &Harmonics) -> i32 { 12.min(field.degree as i32 + 4) }

impl Tables {
    /// Derivatives of the potential with respect to a, h, k, the mean longitude, alpha, beta and gamma, as factors of the cosine and the sine.
    fn sum(&mut self, m: i32, j: i32, s: i32, hansen: &hansen::TesseralAt<f64>, place: &Place) -> [[f64; 2]; 7] {
        let Place { x, c, radii, powers: [kh, ab], field } = place;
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
        for n in (s.abs()..=field.degree as i32).step_by(2).filter(|&n| n >= m.max(2)) {
            let index = n as usize;
            let (knj, slope) = hansen.get(n);
            let (inclination, inclination_slope) = self.inclination(m, n, s, c.gamma);
            let (jacobi, jacobi_slope) = value_and_slope(self.jacobi((n - m).min(n - s.abs()), (m - s).abs(), (m + s).abs()), c.gamma);
            let (cnm, snm) = (field.c[index][m as usize], field.s[index][m as usize]);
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

    fn jacobi(&mut self, degree: i32, v: i32, w: i32) -> &Polynomial {
        self.jacobi.entry([degree, v, w]).or_insert_with(|| coefficients::jacobi(degree, v, w).unwrap_or(Polynomial::constant(f64::NAN)))
    }

    /// Function of the inclination and its derivative with respect to gamma.
    fn inclination(&mut self, m: i32, n: i32, s: i32, gamma: f64) -> (f64, f64) {
        let t = 1.0 + gamma;
        let sign = if (m - s) & 1 == 0 { 1.0 } else { -1.0 };
        let (value, power) = if s <= -m { (sign * scalb(powi(t, -m as i64), s), -m) }
            else if s <= m { (sign * scalb(powi(t, s as i64), -m) * *self.ratios.entry([m, n, s]).or_insert_with(|| coefficients::factorials_ratio(m, n, s).unwrap_or(f64::NAN)), s) }
            else { (scalb(powi(t, m as i64), -s), m) };
        (value, power as f64 * value / t)
    }
}

fn period(x: &Auxiliary, mu: f64) -> f64 { if x.a < 0.0 { f64::INFINITY } else { TAU / ((mu / x.a.abs()).sqrt() / x.a.abs()) } }
