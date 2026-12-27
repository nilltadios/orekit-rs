//! Tesseral harmonics, as `DSSTTesseral`: the mean elements feel those in resonance with the orbit, the others give short-period terms.
use super::coefficients::{self, factorial, v, value_and_slope, Newcomb, Powers};
use super::zonal::ratios;
use super::term::Term;
use super::field::Field;
use super::{hansen, Auxiliary, Context, Harmonics};
use crate::math::fast::scalb;
use crate::math::gradient::Triple;
use crate::math::polynomial::Polynomial;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use std::collections::HashMap;
use std::f64::consts::TAU;

/// For orbits of about the size and shape of the first one, which decide what is in resonance and how many terms count. Results are not
/// numbers if the degree is too high for exact fractions.
pub struct Tesseral<'a> {
    pub(super) field: Field<'a>,
    /// Turning rate of the Earth (rad/s).
    rate: f64,
    e_powers: i32,
    /// Orders in resonance, with the number of revolutions of the satellite that take about as long as so many of the Earth.
    resonances: Vec<(i32, i32)>,
    /// Hansen coefficients by s and j; all of them exist with short-period terms, and only those of the first resonances without.
    hansen: HashMap<[i32; 2], hansen::Tesseral>, newcomb: Newcomb, short: bool,
    /// Those for derivatives with their highest power of the squared eccentricity, if these are others: see [`super::Averaged::keep_reach`].
    former: Option<(i32, HashMap<[i32; 2], hansen::Tesseral>)>,
    tables: Tables,
}

/// Numbers made on demand.
struct Tables { v: Vec<Vec<f64>>, jacobi: HashMap<[i32; 3], Polynomial>, ratios: HashMap<[i32; 3], f64> }

/// What the sums need to know about an orbit: radii holds the powers of the Earth's radius over a, and powers those of k + i h and alpha + i beta.
struct Place<'a, T> { x: &'a Auxiliary<T>, c: Context<T>, radii: Vec<T>, powers: [Powers<T>; 2] }

impl<'a, T: Term> Place<'a, T> {
    fn new(field: &Harmonics, x: &'a Auxiliary<T>, mu: T, pole: Vector3) -> Self {
        let c = Context::new(x, mu, field.radius, pole);
        Self { x, c, radii: ratios(c.r_a, field.degree), powers: [Powers::new(x.k, x.h, 2 * field.degree + 13), Powers::new(c.alpha, c.beta, 2 * field.degree + 1)] }
    }

    /// Rates by the derivatives of the potential that `Tables::sum` gives. `mean` if they are not for short-period terms, which Orekit rounds in another order.
    fn rates(&self, [ua, uh, uk, ul, ual, ube, uga]: [T; 7], mean: bool) -> [T; 6] {
        let Self { x, c, .. } = self;
        let (ua, uh, uk, ul, ual, ube, uga) = (ua * (-c.mu_a / x.a), uh * c.mu_a, uk * c.mu_a, ul * c.mu_a, ual * c.mu_a, ube * c.mu_a, uga * c.mu_a);
        let ag = c.alpha * uga - c.gamma * ual;
        let ab = c.alpha * ube - c.beta * ual;
        let bg = c.beta * uga - c.gamma * ube;
        let hk = x.h * uk - x.k * uh;
        let last = (x.p * ag - x.q * bg) * c.o_ab;
        let rest = hk - ab - ul;
        let (by_a, by_e) = (-c.ax2_a * ua, c.b_ab1 * (x.h * uh + x.k * uk));
        let whole = |plain: T, derived: T| if mean { T::either(|| plain, || derived) } else { plain };
        [c.ax2_a * ul, -(c.b_a * uh + x.h * last + whole(x.k * c.b_ab1 * ul, ul * c.b_ab1 * x.k)), c.b_a * uk + x.k * last - whole(x.h * c.b_ab1 * ul, ul * x.h * c.b_ab1),
            c.c_2ab * (x.q * rest - ag), c.c_2ab * (x.p * rest - bg), whole(by_a + by_e + last, last + by_a + by_e)]
    }
}

/// Angle between the Earth and the equinoctial frame.
pub(super) fn turn<T: Term>(x: &Auxiliary<T>, to_inertial: Rotation) -> T {
    let [xb, yb] = [Vector3::PLUS_I, Vector3::PLUS_J].map(|v| Triple::from(to_inertial.apply(v)));
    (-x.f.dot(yb) + x.g.dot(xb)).atan2(x.f.dot(xb) + x.g.dot(yb))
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
        let mut t = Self { field: Field::new(field), rate, e_powers, resonances, hansen: HashMap::new(), newcomb: Newcomb::default(), short, former: None, tables };
        if !short {
            for (m, j) in t.resonances.clone() { for s in t.range(j) { let new = made(&t.field, &mut t.newcomb, t.e_powers / 2, [s, j], m); t.hansen.insert([s, j], new); } }
        }
        t
    }

    /// The indices s for a resonance, in the order of the sum.
    fn range(&self, j: i32) -> Vec<i32> {
        let degree = self.field.degree as i32;
        (0..=(self.e_powers + j).min(degree)).flat_map(|s| [Some(s), (s > 0 && s <= (self.e_powers - j).min(degree)).then_some(-s)]).flatten().collect()
    }

    /// The highest power of the squared eccentricity in the Hansen coefficients for derivatives.
    pub(super) fn squares(&self) -> i32 { self.former.as_ref().map_or(self.e_powers / 2, |f| f.0) }
    pub(super) fn keep_squares(&mut self, most: i32) { self.former = (most != self.e_powers / 2).then(|| (most, HashMap::new())); }

    /// Sum over s of the derivatives of the potential for one angle. `None` without Hansen coefficients.
    fn sum<T: Term>(&mut self, m: i32, j: i32, range: &[i32], place: &Place<T>) -> Option<[[T; 2]; 7]> {
        let mut sums = [[T::ZERO; 2]; 7];
        let Self { field, e_powers, hansen, newcomb, former, tables, .. } = self;
        let (squares, hansen) = match former { Some((squares, former)) if T::either(|| false, || true) => (*squares, former), _ => (*e_powers / 2, hansen) };
        for &s in range {
            let key = [if j < 0 { -s } else { s }, j.abs()];
            if self.short && key[1] <= frequencies(field) && !hansen.contains_key(&key) { hansen.insert(key, made(field, newcomb, squares, key, 0)); }
            let hansen = hansen.get(&key)?.at(place.x.e * place.x.e, place.c.chi);
            let part = tables.sum(field, m, j, s, &hansen, place);
            for (sum, p) in sums.as_flattened_mut().iter_mut().zip(part.as_flattened()) { *sum = *sum + *p; }
        }
        Some(sums)
    }

    /// `to_inertial` leads from the Earth-fixed frame to that of the orbit.
    pub(crate) fn rates<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, to_inertial: Rotation) -> [T; 6] {
        let place = Place::new(self.field.at(date, |m| m > 0), x, mu, to_inertial.apply(Vector3::PLUS_K));
        let theta = turn(x, to_inertial);
        let ratio = period(x, mu) / (TAU / self.rate);
        let mut u = [T::ZERO; 7];
        for i in 0..self.resonances.len() {
            let m = self.resonances[i].0;
            // if the resonance has become another one, Orekit may lack coefficients
            let j = ((ratio * m as f64 + 0.5).floor() as i32).max(1);
            let Some(sums) = self.sum(m, j, &self.range(j), &place) else { return [x.a * f64::NAN; 6] };
            let (sin, cos) = (x.longitude * j as f64 - theta * m as f64).sin_cos();
            for (u, [with_cos, with_sin]) in u.iter_mut().zip(sums) { *u = *u + (cos * with_cos + sin * with_sin); }
        }
        place.rates(u, true)
    }

    /// Pairs (m, j) of the angles j L - m theta of the short-period terms, those that depend on the Earth's turning only first.
    pub fn angles(&self) -> Vec<(i32, i32)> {
        let (orders, last) = (1..=self.field.order as i32, frequencies(&self.field));
        let others = orders.clone().flat_map(|m| (-last..=last).filter(move |&j| j != 0).map(move |j| (m, j))).filter(|a| !self.resonances.contains(a));
        orders.map(|m| (m, 0)).chain(others).collect()
    }

    /// Factors of the cosine and the sine of these angles, one after the other.
    pub(crate) fn short_period<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, pole: Vector3) -> Vec<[T; 6]> {
        let place = Place::new(self.field.at(date, |m| m > 0), x, mu, pole);
        let n = x.mean_motion(mu);
        let slower = n * 1.5 / x.a;
        let (degree, order) = (self.field.degree as i32, self.field.order as i32);
        self.angles().into_iter().flat_map(|(m, j)| {
            let last = if j == 0 { 4.min(degree - 2) } else { 4.min(order) };
            let range: Vec<i32> = (0..=last).flat_map(|s| [Some(s), (s > 0).then_some(-s)]).flatten().collect();
            let Some(sums) = self.sum(m, j, &range, &place) else { return [[x.a * f64::NAN; 6]; 2] };
            let [c, s] = [0, 1].map(|i| place.rates(sums.map(|u| u[i]), false));
            let time = (n * j as f64 - T::constant(m as f64 * self.rate)).inverse();
            let (mut by_cos, mut by_sin) = (s.map(|s| -s), c);
            by_cos[5] = by_cos[5] + slower * time * c[0];
            by_sin[5] = by_sin[5] + slower * time * s[0];
            [by_cos, by_sin].map(|by| by.map(|b| b * time))
        }).collect()
    }
}

/// Hansen coefficients for s and j.
fn made(field: &Harmonics, newcomb: &mut Newcomb, squares: i32, [s, j]: [i32; 2], m: i32) -> hansen::Tesseral {
    hansen::Tesseral::new(field.degree as i32, s, j, m.max(2).max(s.abs()), squares, |rho, sigma, n, s| newcomb.get(rho, sigma, n, s))
}

/// Largest j.
fn frequencies(field: &Harmonics) -> i32 { 12.min(field.degree as i32 + 4) }

impl Tables {
    /// Derivatives of the potential with respect to a, h, k, the mean longitude, alpha, beta and gamma, as factors of the cosine and the sine.
    fn sum<T: Term>(&mut self, field: &Harmonics, m: i32, j: i32, s: i32, hansen: &hansen::TesseralAt<T>, place: &Place<T>) -> [[T; 2]; 7] {
        let Place { x, c, radii, powers: [kh, ab] } = place;
        let mut u = [[T::ZERO; 2]; 7];
        // G and H from the powers of k + i h and of alpha + i beta
        let sign = |i: i32| if i < 0 { -1.0 } else { 1.0 };
        let to_j = (s - j).abs();
        let to_m = (s - m).abs();
        let g_h = |[c, sn]: [T; 2], [ca, sa]: [T; 2]| if s.abs() <= m {
            [c * ca - sn * sa * sign(s - j), c * sa + sn * ca * sign(s - j)]
        } else {
            [c * ca + sn * sa * (sign(s - j) * sign(s - m)), c * sa * -sign(s - m) + sn * ca * sign(s - j)]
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
            let mixed = |g: T, h: T| [g * cnm + h * snm, g * snm - h * cnm];
            let [with_cos, with_sin] = mixed(g, h);
            let twice = [slope * with_cos * 2.0, slope * with_sin * 2.0];
            let of_a = c2 * (n + 1) as f64;
            let of_l = c2 * j as f64;
            let of_gamma = c0 * knj * (jacobi * inclination_slope + inclination * jacobi_slope);
            let [of_h, of_k, of_alpha, of_beta] = by.map(|[g, h]| mixed(g, h));
            let terms = [[of_a * with_cos, of_a * with_sin],
                [c1 * (knj * of_h[0] + x.h * twice[0]), c1 * (knj * of_h[1] + x.h * twice[1])],
                [c1 * (knj * of_k[0] + x.k * twice[0]), c1 * (knj * of_k[1] + x.k * twice[1])],
                [of_l * with_sin, -of_l * with_cos],
                of_alpha.map(|a| c2 * a), of_beta.map(|b| c2 * b),
                [of_gamma * with_cos, of_gamma * with_sin]];
            for (u, t) in u.as_flattened_mut().iter_mut().zip(terms.as_flattened()) { *u = *u + *t; }
        }
        u
    }

    fn jacobi(&mut self, degree: i32, v: i32, w: i32) -> &Polynomial {
        self.jacobi.entry([degree, v, w]).or_insert_with(|| coefficients::jacobi(degree, v, w).unwrap_or(Polynomial::constant(f64::NAN)))
    }

    /// Function of the inclination and its derivative with respect to gamma.
    fn inclination<T: Term>(&mut self, m: i32, n: i32, s: i32, gamma: T) -> (T, T) {
        let t = gamma + T::ONE;
        let sign = if (m - s) & 1 == 0 { 1.0 } else { -1.0 };
        let (value, power) = if s <= -m { (t.powi(-m as i64) * scalb(sign, s), -m) }
            else if s <= m { (t.powi(s as i64) * scalb(sign, -m) * *self.ratios.entry([m, n, s]).or_insert_with(|| coefficients::factorials_ratio(m, n, s).unwrap_or(f64::NAN)), s) }
            else { (t.powi(m as i64) * scalb(1.0, -s), m) };
        (value, value * power as f64 / t)
    }
}

fn period<T: Term>(x: &Auxiliary<T>, mu: T) -> f64 { if x.a.value() < 0.0 { f64::INFINITY } else { let n = x.mean_motion(mu); T::either(|| n.under(TAU), || n.inverse() * TAU).value() } }
