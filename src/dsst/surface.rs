//! Drag and sunlight, averaged over an orbit by Gauss quadrature, as `AbstractGaussianContribution`, `DSSTAtmosphericDrag` and
//! `DSSTSolarRadiationPressure`. The short-period terms have the errors of Orekit's, see F94 in docs/UPSTREAM-FINDINGS.md.
use super::quadrature::RULES;
use super::zonal::rho_sigma;
use super::{Auxiliary, Elements, State};
use crate::bodies::{Body, Moment};
use crate::math::fast::{acos, atan, atan2, normalize_angle, sin_cos};
use crate::math::gradient::Triple;
use crate::math::polynomial::real_quartic_roots;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Equinoctial};
use crate::propagation::{Forces, Variables, Work};
use crate::time::Epoch;
use std::cmp::Ordering;
use std::f64::consts::PI;

/// Above this radius (m) there is no drag.
const TOP: f64 = 1000000.0 + 6378137.0;
/// Number of frequencies of the short-period terms.
const LAST: usize = 12;

/// One of the two forces, by itself.
pub struct Surface<'a> { force: Forces<'a>, work: Work,
    /// The quadrature, chosen when there is an effect for the first time.
    rule: Option<&'static [(f64, f64)]> }

/// What the acceleration at a place of the orbit does to the elements.
struct Orbit<'a> { x: &'a Auxiliary, date: Epoch, state: &'a State, mu: f64, n: f64, oo_a: f64, oo_ab: f64, co2ab: f64, oo_bpo: f64, ton2a: f64, oo_mu: f64 }

impl<'a> Surface<'a> {
    pub fn new(force: Forces<'a>) -> Self { Self { force, work: Work::default(), rule: None } }

    pub fn undecided(&self) -> bool { self.rule.is_none() }

    pub fn rates(&mut self, x: &Auxiliary, date: Epoch, state: &State) -> Elements {
        let [low, high] = self.limits(x, date, Equinoctial::convert(Anomaly::Mean, state[5], x.k, x.h, Anomaly::True));
        if low.partial_cmp(&high) != Some(Ordering::Less) { return [0.0; 6]; }
        let orbit = Orbit::new(x, date, state, self.force.mu);
        let finest = RULES[RULES.len() - 1];
        let mut mean = |rule| {
            let sum = integrate(rule, low, high, |l| orbit.effect(l, true, &self.force, &mut self.work));
            sum.map(|r| r * (1.0 / (2.0 * PI * x.b)))
        };
        if let Some(rule) = self.rule { return mean(rule); }
        let rates = mean(finest);
        let threshold = if self.force.drag.is_some() { 6.0e-10 } else { 1.0e-15 };
        let near = |other: Elements| (1..6).fold((rates[0] - other[0]).abs() / x.a, |max, i| f64::max(max, (rates[i] - other[i]).abs())) < threshold;
        self.rule = Some(RULES[..RULES.len() - 1].iter().copied().find(|rule| near(mean(rule))).unwrap_or(finest));
        rates
    }

    /// Terms of the difference between osculating and mean elements: a constant one, the factors of the true less the mean longitude and of its square, and then the factors of the
    /// cosine and the sine of j times the true longitude for j = 1, 2, ...
    pub fn short_period(&mut self, x: &Auxiliary, date: Epoch, state: &State, longitude: f64) -> Vec<Elements> {
        // Fourier coefficients of the rates
        let (mut c, mut s) = ([[0.0; 6]; LAST + 1], [[0.0; 6]; LAST + 1]);
        let orbit = Orbit::new(x, date, state, self.force.mu);
        let [low, high] = self.limits(x, date, longitude);
        if low < high {
            let rule = self.rule.unwrap_or(RULES[RULES.len() - 1]);
            let sum: [f64; 12 * (LAST + 1)] = integrate(rule, low, high, |l| {
                let effect = orbit.effect(l, false, &self.force, &mut self.work);
                let mut all = [0.0; 12 * (LAST + 1)];
                for (j, part) in all.chunks_mut(12).enumerate() {
                    let (sin, cos) = sin_cos(j as f64 * l);
                    for i in 0..6 { (part[i], part[i + 6]) = (cos * effect[i], sin * effect[i]); }
                }
                all
            });
            for (j, part) in sum.chunks(12).enumerate() { for i in 0..6 { (c[j][i], s[j][i]) = (1.0 / PI * part[i], 1.0 / PI * part[i + 6]); } }
        }

        let rho_sigma = rho_sigma(x, 3 * LAST);
        let (rho, sigma) = (|j: usize| rho_sigma[j][0], |j: usize| rho_sigma[j][1]);
        // their integrals over the mean longitude, once, and twice for the semi-major axis
        let (mut u1, mut v1) = ([[0.0; 2 * LAST + 1]; 6], [[0.0; 2 * LAST + 1]; 6]);
        for j in 1..=2 * LAST {
            for i in 0..if j <= LAST { 6 } else { 1 } {
                let (mut u, mut v) = if j <= LAST { (s[j][i], c[j][i]) } else { (0.0, 0.0) };
                for k in j.saturating_sub(LAST).max(1)..j {
                    u += c[j - k][i] * sigma(k) + s[j - k][i] * rho(k);
                    v += c[j - k][i] * rho(k) - s[j - k][i] * sigma(k);
                }
                for k in 1..=LAST.saturating_sub(j) {
                    u += -c[j + k][i] * sigma(k) + s[j + k][i] * rho(k);
                    v += c[j + k][i] * rho(k) + s[j + k][i] * sigma(k);
                }
                for k in 1..=LAST {
                    u += -c[k][i] * sigma(j + k) - s[k][i] * rho(j + k);
                    v += c[k][i] * rho(j + k) + s[k][i] * sigma(j + k);
                }
                (u1[i][j], v1[i][j]) = (u * -(1.0 / j as f64), v * (1.0 / j as f64));
                if i == 0 && j <= LAST { u1[0][0] += -u1[0][j] * rho(j) - v1[0][j] * sigma(j); }
            }
        }
        let (u, v) = (u1[0], v1[0]);
        let twice: Vec<[f64; 2]> = (0..=LAST).map(|j| {
            if j == 0 { return [0.0; 2]; }
            let (mut u2, mut v2) = (v[j], u[j]);
            for l in 1..j {
                u2 += u[j - l] * sigma(l) + v[j - l] * rho(l);
                v2 += u[j - l] * rho(l) - v[j - l] * sigma(l);
            }
            for l in 1..=LAST {
                u2 += -u[j + l] * sigma(l) + u[l] * sigma(j + l) + v[j + l] * rho(l) - v[l] * rho(j + l);
                // should be added to v2
                u2 += u[j + l] * rho(l) + u[l] * rho(j + l) + v[j + l] * sigma(l) + v[l] * sigma(j + l);
            }
            [u2 * -(1.0 / j as f64), v2 * (1.0 / j as f64)]
        }).collect();

        let slower = 1.0 / orbit.n;
        let to_longitude = 1.5 * slower / x.a;
        let mut centre = c[0].map(|c| -slower * c);
        centre[5] += to_longitude * u[0];
        let mut square = [0.0; 6];
        square[5] += -(to_longitude / 2.0) * c[0][0];
        let k20 = (1..=LAST).fold(0.0, |k20, k| k20 + (sigma(k) * sigma(k) + rho(k) * rho(k)) * (2.0 / (k * k) as f64));
        let mut constant = square.map(|s| -s * k20);
        let mut all = vec![constant, centre, square];
        for j in 1..=LAST {
            let (mut by_cos, mut by_sin): (Elements, Elements) = (std::array::from_fn(|i| slower * u1[i][j]), std::array::from_fn(|i| slower * v1[i][j]));
            by_cos[5] += -to_longitude * twice[j][0];
            by_sin[5] += -to_longitude * twice[j][1];
            for i in 0..6 { constant[i] -= by_cos[i] * rho(j) + by_sin[i] * sigma(j); }
            all.extend([by_cos, by_sin]);
        }
        all[0] = constant;
        all
    }

    /// Between which true longitude arguments the force acts; `longitude` is that of the satellite.
    fn limits(&self, x: &Auxiliary, date: Epoch, longitude: f64) -> [f64; 2] {
        let longitude = normalize_angle(longitude, 0.0);
        let all = [-PI + longitude, PI + longitude];
        let Some((light, ephemeris, _)) = &self.force.sunlight else {
            if x.a * (1.0 - x.e) > TOP { return [0.0; 2]; }
            if x.a * (1.0 + x.e) < TOP { return all; }
            let half = acos((x.a * (1.0 - x.e * x.e) / TOP - 1.0) / x.e);
            let perigee = atan2(x.h, x.k);
            return [perigee - half, perigee + half];
        };
        let sun = Triple::from(ephemeris.position(Body::Sun, Moment::new(date)).normalize());
        let (alpha, beta, gamma) = (sun.dot(x.f), sun.dot(x.g), sun.dot(x.w));
        if (gamma * x.a * (1.0 - x.e)).abs() >= light.radius { return all; }

        // the orbit may cross the Earth's shadow, a cylinder here
        let (beta2, h2, k2) = (beta * beta, x.h * x.h, x.k * x.k);
        let m = light.radius / (x.a * x.b);
        let m2 = m * m;
        let m4 = m2 * m2;
        let bb = alpha * beta + m2 * x.h * x.k;
        let b2 = bb * bb;
        let cc = alpha * alpha - beta2 + m2 * (k2 - h2);
        let dd = 1.0 - beta2 - m2 * (1.0 + h2);
        let roots = real_quartic_roots([
            4.0 * b2 + cc * cc,
            8.0 * bb * m2 * x.h + 4.0 * cc * m2 * x.k,
            -4.0 * b2 + 4.0 * m4 * h2 - 2.0 * cc * dd + 4.0 * m4 * k2,
            -8.0 * bb * m2 * x.h - 4.0 * dd * m2 * x.k,
            -4.0 * m4 * h2 + dd * dd,
        ]);
        if roots.is_empty() { return all; }
        let [mut from, mut to] = all;
        let (mut entry, mut exit) = (false, false);
        for cos in roots {
            let size = ((1.0 - cos) * (1.0 + cos)).sqrt();
            for sin in [-size, size] {
                let to_sun = alpha * cos + beta * sin;
                let range = 1.0 + x.k * cos + x.h * sin;
                if to_sun >= 0.0 || (1.0 - m2 * range * range - to_sun * to_sun).abs() >= 1.0e-6 { continue; }
                if m2 * range * (x.k * sin - x.h * cos) + to_sun * (alpha * sin - beta * cos) > 0.0 {
                    (exit, from) = (true, atan2(sin, cos));
                } else {
                    (entry, to) = (true, atan2(sin, cos));
                }
            }
        }
        if entry != exit { (from, to) = (-PI, PI); }
        if from > to { if to < 0.0 { to += 2.0 * PI; } else { from -= 2.0 * PI; } }
        [from, to]
    }
}

impl<'a> Orbit<'a> {
    fn new(x: &'a Auxiliary, date: Epoch, state: &'a State, mu: f64) -> Self {
        let n = (mu / x.a.abs()).sqrt() / x.a.abs();
        let oo_a = 1.0 / (mu * x.a).sqrt();
        let oo_ab = oo_a / x.b;
        Self { x, date, state, mu, n, oo_a, oo_ab, co2ab: x.c * oo_ab / 2.0, oo_bpo: 1.0 / (1.0 + x.b), ton2a: 2.0 / (n * n * x.a), oo_mu: 1.0 / mu }
    }

    fn true_to_mean(&self, l: f64) -> f64 {
        let x = self.x;
        let (sin, cos) = sin_cos(l);
        let l = l + 2.0 * atan((x.h * cos - x.k * sin) / (x.b + 1.0 + x.k * cos + x.h * sin));
        let (sin, cos) = sin_cos(l);
        l - x.k * sin + x.h * cos
    }

    /// Changes of the elements at a true longitude argument, weighted by the time spent there if `mean`.
    fn effect(&self, l: f64, mean: bool, force: &Forces, work: &mut Work) -> Elements {
        let x = self.x;
        // the satellite moves along its orbit, at the same date
        let dt = (self.true_to_mean(l) - x.longitude) / self.n;
        let mut there = *self.state;
        if dt != 0.0 { there[5] += dt * self.n; }
        let Some(there) = Variables::Equinoctial(Anomaly::Mean).to_cartesian(&there, self.mu) else { return [f64::NAN; 6] };
        let acceleration = force.acceleration(self.date, &there, work);

        let (sin, cos) = sin_cos(l);
        let ratio = x.b * x.b / (1.0 + x.h * sin + x.k * cos);
        let r = x.a * ratio;
        let (px, py) = (r * cos, r * sin);
        let speed = self.n * x.a / x.b;
        let (vx, vy) = (-speed * (x.h + sin), speed * (x.k + cos));
        let [f, g, w] = [x.f, x.g, x.w].map(Vector3::from);
        let velocity = Vector3::combine([vx, vy], [f, g]);
        let out = x.q * py - x.p * px;
        let by_h = Vector3::combine([(2.0 * vx * py - px * vy) * self.oo_mu, -(px * vx * self.oo_mu), x.k * out * self.oo_ab], [f, g, w]);
        let by_k = Vector3::combine([-(py * vy * self.oo_mu), (2.0 * px * vy - vx * py) * self.oo_mu, -(x.h * out * self.oo_ab)], [f, g, w]);
        let position = Vector3::combine([px, py], [f, g]);
        let both = Vector3::combine([x.k, -x.h], [by_h, by_k]);
        let by_longitude = Vector3::combine([-2.0 * self.oo_a, self.oo_bpo, out * self.oo_a], [position, both, w]);
        let effect = [velocity.scale(self.ton2a), by_k, by_h, w.scale(self.co2ab * px), w.scale(self.co2ab * py), by_longitude].map(|by| by.dot(acceleration));
        if mean { effect.map(|e| ratio * ratio * e) } else { effect }
    }
}

/// Integral with compensated summation.
fn integrate<const N: usize>(rule: &[(f64, f64)], low: f64, high: f64, mut f: impl FnMut(f64) -> [f64; N]) -> [f64; N] {
    let scale = (high - low) / 2.0;
    let middle = low + scale;
    let points = rule.iter().map(|&(p, w)| (-p, w)).chain(rule.iter().rev().copied());
    let (mut sum, mut lost) = ([0.0; N], [0.0; N]);
    for (i, (point, weight)) in points.enumerate() {
        let (value, weight) = (f(point * scale + middle), weight * scale);
        for j in 0..N {
            if i == 0 { sum[j] = weight * value[j]; continue; }
            let y = weight * value[j] - lost[j];
            let t = sum[j] + y;
            lost[j] = (t - sum[j]) - y;
            sum[j] = t;
        }
    }
    sum
}
