//! Drag and sunlight, averaged over an orbit by Gauss quadrature, as `AbstractGaussianContribution`, `DSSTAtmosphericDrag` and
//! `DSSTSolarRadiationPressure`. The short-period terms have the errors of Orekit's, see F94 in docs/UPSTREAM-FINDINGS.md.
use super::push::{parameter, Push, Pushed, Strength};
use super::quadrature::RULES;
use super::roots;
use super::term::Term;
use super::zonal::rho_sigma;
use super::{Auxiliary, Source};
use crate::bodies::{Body, Moment};
use crate::errors::Error;
use crate::math::fast::normalize_angle;
use crate::math::gradient::Triple;
use crate::orbits::Anomaly;
use crate::propagation::{Forces, Parameter, Variables, Work};
use crate::time::Epoch;
use std::array::from_fn;
use std::cmp::Ordering;
use std::f64::consts::PI;

/// Above this radius (m) there is no drag.
const TOP: f64 = 1000000.0 + 6378137.0;
/// Number of frequencies of the short-period terms.
const LAST: usize = 12;

/// One of the two forces, by itself.
pub struct Surface<'a> { force: Forces<'a>, work: Work, strength: Strength,
    /// The quadrature, chosen when there is an effect for the first time that the force has values everywhere.
    pub rule: Option<Rule> }

/// Places and weights.
pub(crate) type Rule = &'static [(f64, f64)];

/// A mean orbit: what depends on its elements, the mean longitude argument as it was given, and what else counts.
#[derive(Clone, Copy)]
pub(crate) struct Place<'a, T> { pub x: &'a Auxiliary<T>, pub longitude: T, pub date: Epoch, pub mass: f64,
    /// Those with respect to which derivatives are wanted.
    pub parameters: &'a [Parameter] }

/// What the acceleration at a place of the orbit does to the elements.
struct Orbit<'a, T> { x: &'a Auxiliary<T>, given: [T; 6], mu: T, n: T, oo_a: T, oo_ab: T, co2ab: T, oo_bpo: T, ton2a: T, oo_mu: T }

impl<T: Term> Place<'_, T> {
    fn given(&self) -> [T; 6] { let x = self.x; [x.a, x.k, x.h, x.q, x.p, self.longitude] }
}

impl<'a> Surface<'a> {
    pub fn new(force: Forces<'a>) -> Self {
        let (factor, coefficient, area) = force.sunlight.map(|(s, ..)| (s.factor, s.reflection, s.area)).or(force.drag.map(|d| (d.factor, d.coefficient, d.area))).unwrap_or_default();
        Self { force, work: Work::default(), strength: Strength { factor, coefficient, area }, rule: None }
    }

    /// Changes the value of a parameter, if the force has it.
    pub fn set(&mut self, parameter: Parameter, value: f64) {
        match (parameter, &self.force) {
            (Parameter::CentralAttraction, _) => self.force.mu = value,
            (Parameter::DragCoefficient, Forces { drag: Some(_), .. }) | (Parameter::ReflectionCoefficient, Forces { sunlight: Some(_), .. }) => self.strength.coefficient = value,
            (Parameter::DragFactor, Forces { drag: Some(_), .. }) | (Parameter::LightFactor, Forces { sunlight: Some(_), .. }) => self.strength.factor = value,
            _ => return,
        }
        let Strength { factor, coefficient, .. } = self.strength;
        if let Some(drag) = &mut self.force.drag { (drag.factor, drag.coefficient) = (factor, coefficient); }
        if let Some((light, ..)) = &mut self.force.sunlight { (light.factor, light.reflection) = (factor, coefficient); }
    }

    pub(super) fn source(&self) -> Source { if self.force.drag.is_some() { Source::Air } else { Source::Light } }

    pub fn undecided(&self) -> bool { self.rule.is_none() }

    /// Where the force acts.
    fn reach<T: Pushed>(&self, at: &Place<T>) -> Reach<T> {
        let Some((light, ephemeris, _)) = &self.force.sunlight else { return Reach::Air };
        let sun = Triple::from(self.force.seen.map_or_else(|| ephemeris.position(Body::Sun, Moment::new(at.date)), |seen| seen.body(Body::Sun, at.date))).normalize();
        Reach::Light { radius: light.radius, sun }
    }

    pub(super) fn rates<T: Pushed>(&mut self, at: &Place<T>) -> [T; 6] {
        let (reach, mu) = (self.reach(at), parameter(Parameter::CentralAttraction, self.force.mu, at.parameters));
        let limits = reach.limits(at.x, T::true_longitude(at.longitude, at.x.k, at.x.h));
        let mut push = Push::new(&self.force, self.strength, &mut self.work, at.date, at.mass, at.parameters);
        reach.rates(at.x, at.given(), mu, limits, &mut self.rule, &mut |elements, mu| T::acceleration(&mut push, elements, mu))
    }

    /// Why the force has no value at a place of this orbit, for the first where that is so. The short-period terms need it at other places than the rates.
    #[cold]
    pub(super) fn fault(&mut self, at: &Place<f64>, known: Option<f64>, short: bool) -> Option<Error> {
        if let Some((_, ephemeris, _)) = &self.force.sunlight && let Some(why) = ephemeris.fault(Body::Sun, Moment::new(at.date)) { return Some(why); }
        let (reach, mu) = (self.reach(at), self.force.mu);
        let longitude = known.unwrap_or_else(|| f64::true_longitude(at.longitude, at.x.k, at.x.h));
        let (mut push, mut lost) = (Push::new(&self.force, self.strength, &mut self.work, at.date, at.mass, &[]), None);
        let mut seen = |elements, mu| {
            let acceleration = f64::acceleration(&mut push, elements, mu);
            if acceleration.0[0].is_nan() { lost.get_or_insert(elements); }
            acceleration
        };
        if short { reach.short_period(at.x, at.given(), mu, longitude, self.rule, &mut seen); } else { reach.rates(at.x, at.given(), mu, reach.limits(at.x, longitude), &mut self.rule, &mut seen); }
        let [a, k, h, q, p, l] = lost?;
        match Variables::Equinoctial(Anomaly::Mean).to_cartesian(&[a, k, h, q, p, l, at.mass], mu) {
            Ok(there) => self.force.fault(at.date, &there, &mut self.work),
            Err(why) => Some(why),
        }
    }

    pub(super) fn short_period<T: Pushed>(&mut self, at: &Place<T>, longitude: T) -> Vec<[T; 6]> {
        let (reach, mu) = (self.reach(at), parameter(Parameter::CentralAttraction, self.force.mu, at.parameters));
        let mut push = Push::new(&self.force, self.strength, &mut self.work, at.date, at.mass, at.parameters);
        reach.short_period(at.x, at.given(), mu, longitude, self.rule, &mut |elements, mu| T::acceleration(&mut push, elements, mu))
    }
}

/// Which part of an orbit such a force acts on: the lower one, or all but the shadow of a body with this radius (m), for the direction to the Sun.
pub(crate) enum Reach<T> { Air, Light { radius: f64, sun: Triple<T> } }

impl<T: Term> Reach<T> {
    /// The mean rates of the elements. `given` are the elements with the mean longitude as Orekit has them for the acceleration, and `push` gives the acceleration at mean equinoctial elements for the attraction of the central body. The quadrature is chosen if there is
    /// no `known` one.
    pub fn rates(&self, x: &Auxiliary<T>, given: [T; 6], mu: T, [low, high]: [T; 2], known: &mut Option<Rule>, push: &mut impl FnMut([T; 6], T) -> Triple<T>) -> [T; 6] {
        if low.value().partial_cmp(&high.value()) != Some(Ordering::Less) { return [T::ZERO; 6]; }
        let orbit = Orbit::new(x, given, mu);
        let finest = RULES[RULES.len() - 1];
        let mut mean = |rule| {
            let sum = integrate(rule, low, high, |l| orbit.effect(l, true, push));
            let share = (x.b * (2.0 * PI)).inverse();
            sum.map(|r| r * share)
        };
        if let Some(rule) = *known { return mean(rule); }
        let rates = mean(finest);
        let threshold = if let Self::Air = self { 6.0e-10 } else { 1.0e-15 };
        let near = |other: [T; 6]| {
            let apart = |i: usize| (rates[i].value() - other[i].value()).abs();
            (1..6).fold(apart(0) / x.a.value(), |max, i| f64::max(max, apart(i))) < threshold
        };
        // where the force fails Orekit ends before it has chosen, also at a point of a coarser rule
        let none = |all: &[T; 6]| all.iter().any(|r| r.value().is_nan());
        if none(&rates) { return rates; }
        let mut chosen = finest;
        for &rule in &RULES[..RULES.len() - 1] {
            let other = mean(rule);
            if none(&other) { return other; }
            if near(other) { chosen = rule; break; }
        }
        *known = Some(chosen);
        rates
    }

    /// Terms of the difference between osculating and mean elements: a constant one, the factors of the true less the mean longitude and of its square, and then the factors of the
    /// cosine and the sine of j times the true longitude for j = 1, 2, ...
    pub fn short_period(&self, x: &Auxiliary<T>, given: [T; 6], mu: T, longitude: T, rule: Option<Rule>, push: &mut impl FnMut([T; 6], T) -> Triple<T>) -> Vec<[T; 6]> {
        // Fourier coefficients of the rates
        let (mut c, mut s) = ([[T::ZERO; 6]; LAST + 1], [[T::ZERO; 6]; LAST + 1]);
        let orbit = Orbit::new(x, given, mu);
        let [low, high] = self.limits(x, longitude);
        if low.value() < high.value() {
            let rule = rule.unwrap_or(RULES[RULES.len() - 1]);
            let sum: [T; 12 * (LAST + 1)] = integrate(rule, low, high, |l| {
                let effect = orbit.effect(l, false, push);
                let mut all = [T::ZERO; 12 * (LAST + 1)];
                for (j, part) in all.chunks_mut(12).enumerate() {
                    let (sin, cos) = (l * j as f64).sin_cos();
                    for i in 0..6 { (part[i], part[i + 6]) = (cos * effect[i], sin * effect[i]); }
                }
                all
            });
            for (j, part) in sum.chunks(12).enumerate() { for i in 0..6 { (c[j][i], s[j][i]) = (part[i] * (1.0 / PI), part[i + 6] * (1.0 / PI)); } }
        }

        let rho_sigma = rho_sigma(x, 3 * LAST);
        let (rho, sigma) = (|j: usize| rho_sigma[j][0], |j: usize| rho_sigma[j][1]);
        // their integrals over the mean longitude, once, and twice for the semi-major axis
        let (mut u1, mut v1) = ([[T::ZERO; 2 * LAST + 1]; 6], [[T::ZERO; 2 * LAST + 1]; 6]);
        for j in 1..=2 * LAST {
            for i in 0..if j <= LAST { 6 } else { 1 } {
                let (mut u, mut v) = if j <= LAST { (s[j][i], c[j][i]) } else { (T::ZERO, T::ZERO) };
                for k in j.saturating_sub(LAST).max(1)..j {
                    u = u + (c[j - k][i] * sigma(k) + s[j - k][i] * rho(k));
                    v = v + (c[j - k][i] * rho(k) - s[j - k][i] * sigma(k));
                }
                for k in 1..=LAST.saturating_sub(j) {
                    u = u + (-c[j + k][i] * sigma(k) + s[j + k][i] * rho(k));
                    v = v + (c[j + k][i] * rho(k) + s[j + k][i] * sigma(k));
                }
                for k in 1..=LAST {
                    u = u + (-c[k][i] * sigma(j + k) - s[k][i] * rho(j + k));
                    v = v + (c[k][i] * rho(j + k) + s[k][i] * sigma(j + k));
                }
                (u1[i][j], v1[i][j]) = (u * -(1.0 / j as f64), v * (1.0 / j as f64));
                if i == 0 && j <= LAST { u1[0][0] = u1[0][0] + (-u1[0][j] * rho(j) - v1[0][j] * sigma(j)); }
            }
        }
        let (u, v) = (u1[0], v1[0]);
        let twice: Vec<[T; 2]> = (0..=LAST).map(|j| {
            if j == 0 { return [T::ZERO; 2]; }
            let (mut u2, mut v2) = (v[j], u[j]);
            for l in 1..j {
                u2 = u2 + (u[j - l] * sigma(l) + v[j - l] * rho(l));
                v2 = v2 + (u[j - l] * rho(l) - v[j - l] * sigma(l));
            }
            for l in 1..=LAST {
                u2 = u2 + (-u[j + l] * sigma(l) + u[l] * sigma(j + l) + v[j + l] * rho(l) - v[l] * rho(j + l));
                // should be added to v2
                u2 = u2 + (u[j + l] * rho(l) + u[l] * rho(j + l) + v[j + l] * sigma(l) + v[l] * sigma(j + l));
            }
            [u2 * -(1.0 / j as f64), v2 * (1.0 / j as f64)]
        }).collect();

        let slower = orbit.n.inverse();
        let to_longitude = slower * 1.5 / x.a;
        let mut centre = c[0].map(|c| -slower * c);
        centre[5] = centre[5] + to_longitude * u[0];
        let mut square = [T::ZERO; 6];
        square[5] = square[5] + -(to_longitude / 2.0) * c[0][0];
        let k20 = (1..=LAST).fold(T::ZERO, |k20, k| k20 + (sigma(k) * sigma(k) + rho(k) * rho(k)) * (2.0 / (k * k) as f64));
        let mut constant = square.map(|s| -s * k20);
        let mut all = vec![constant, centre, square];
        for j in 1..=LAST {
            let (mut by_cos, mut by_sin): ([T; 6], [T; 6]) = (from_fn(|i| slower * u1[i][j]), from_fn(|i| slower * v1[i][j]));
            by_cos[5] = by_cos[5] + -to_longitude * twice[j][0];
            by_sin[5] = by_sin[5] + -to_longitude * twice[j][1];
            for i in 0..6 { constant[i] = constant[i] - (by_cos[i] * rho(j) + by_sin[i] * sigma(j)); }
            all.extend([by_cos, by_sin]);
        }
        all[0] = constant;
        all
    }

    /// Between which true longitude arguments the force acts; `longitude` is that of the satellite.
    pub fn limits(&self, x: &Auxiliary<T>, longitude: T) -> [T; 2] {
        let (one, pi) = (T::ONE, T::constant(PI));
        let longitude = longitude.moved_to(normalize_angle(longitude.value(), 0.0));
        let all = [longitude - pi, longitude + pi];
        let (perigee, apogee) = (x.a * (one - x.e), x.a * (one + x.e));
        let Self::Light { radius, sun } = self else {
            if perigee.value() > TOP { return [T::ZERO; 2]; }
            if apogee.value() < TOP { return all; }
            let half = ((x.a * (one - x.e * x.e) / TOP - one) / x.e).acos();
            let perigee = x.h.atan2(x.k);
            return [perigee - half, perigee + half];
        };
        let (alpha, beta, gamma) = (sun.dot(x.f), sun.dot(x.g), sun.dot(x.w));
        if (gamma * x.a * (one - x.e)).value().abs() >= *radius { return all; }

        // the orbit may cross the Earth's shadow, a cylinder here
        let (beta2, h2, k2) = (beta * beta, x.h * x.h, x.k * x.k);
        let m = T::either(|| T::constant(*radius) / (x.a * x.b), || (x.a * x.b / *radius).inverse());
        let m2 = m.square();
        let m4 = m2.square();
        let bb = alpha * beta + m2 * x.h * x.k;
        let b2 = bb * bb;
        let cc = alpha * alpha - beta2 + m2 * (k2 - h2);
        let dd = T::either(|| one - beta2 - m2 * (one + h2), || one - (beta2 + m2 * (h2 + one)));
        let roots = roots::quartic([
            b2 * 4.0 + cc * cc,
            bb * 8.0 * m2 * x.h + cc * 4.0 * m2 * x.k,
            T::either(|| b2 * -4.0 + m4 * 4.0 * h2 - cc * 2.0 * dd + m4 * 4.0 * k2, || m4 * h2 * 4.0 - cc * dd * 2.0 + m4 * k2 * 4.0 - b2 * 4.0),
            T::either(|| bb * -8.0 * m2 * x.h - dd * 4.0 * m2 * x.k, || -(x.h * m2 * bb * 8.0 + x.k * m2 * dd * 4.0)),
            T::either(|| m4 * -4.0 * h2 + dd * dd, || dd * dd - m4 * h2 * 4.0),
        ]);
        if roots.is_empty() { return all; }
        let [mut from, mut to] = all;
        let (mut entry, mut exit) = (false, false);
        for cos in roots {
            let size = ((one - cos) * (one + cos)).sqrt();
            for sin in [-size, size] {
                let to_sun = alpha * cos + beta * sin;
                let range = T::either(|| one + x.k * cos + x.h * sin, || cos * x.k + sin * x.h + one);
                let outside = T::either(|| one - m2 * range * range - to_sun * to_sun, || one - (range * range * m2 + to_sun * to_sun));
                if to_sun.value() >= 0.0 || outside.value().abs() >= 1.0e-6 { continue; }
                if (m2 * range * (x.k * sin - x.h * cos) + to_sun * (alpha * sin - beta * cos)).value() > 0.0 {
                    (exit, from) = (true, sin.atan2(cos));
                } else {
                    (entry, to) = (true, sin.atan2(cos));
                }
            }
        }
        if entry != exit { (from, to) = (-pi, pi); }
        if from.value() > to.value() { if to.value() < 0.0 { to = to + pi * 2.0; } else { from = from - pi * 2.0; } }
        [from, to]
    }
}

impl<'a, T: Term> Orbit<'a, T> {
    fn new(x: &'a Auxiliary<T>, given: [T; 6], mu: T) -> Self {
        let n = x.mean_motion(mu);
        let oo_a = (mu * x.a).sqrt().inverse();
        let oo_ab = oo_a / x.b;
        Self { x, given, mu, n, oo_a, oo_ab, co2ab: x.c * oo_ab / 2.0, oo_bpo: (x.b + T::ONE).inverse(),
            ton2a: T::either(|| (n * n * x.a).under(2.0), || (n * n * x.a / 2.0).inverse()), oo_mu: mu.inverse() }
    }

    fn true_to_mean(&self, l: T) -> T {
        let (x, one) = (self.x, T::ONE);
        let (sin, cos) = l.sin_cos();
        let l = l + ((x.h * cos - x.k * sin) / T::either(|| x.b + one + x.k * cos + x.h * sin, || x.b + x.k * cos + x.h * sin + one)).atan() * 2.0;
        let (sin, cos) = l.sin_cos();
        l - x.k * sin + x.h * cos
    }

    /// Changes of the elements at a true longitude argument, weighted by the time spent there if `mean`.
    fn effect(&self, l: T, mean: bool, push: &mut impl FnMut([T; 6], T) -> Triple<T>) -> [T; 6] {
        let (x, one) = (self.x, T::ONE);
        // the satellite moves along its orbit, at the same date
        let dt = (self.true_to_mean(l) - x.longitude) / self.n;
        let [a, k, h, q, p, longitude] = self.given;
        let size = a.abs();
        let there = if dt.is_zero() { longitude } else { longitude + dt * T::either(|| self.n, || (size.inverse() * self.mu).sqrt() / size) };
        let acceleration = push([a, k, h, q, p, there], self.mu);

        let (sin, cos) = l.sin_cos();
        let ratio = x.b * x.b / T::either(|| one + x.h * sin + x.k * cos, || x.h * sin + x.k * cos + one);
        let r = x.a * ratio;
        let (px, py) = (r * cos, r * sin);
        let speed = self.n * x.a / x.b;
        let (vx, vy) = (-(speed * (x.h + sin)), speed * (x.k + cos));
        let (f, g, w) = (x.f, x.g, x.w);
        let velocity = Triple::combine([vx, vy], [f, g]);
        let out = x.q * py - x.p * px;
        let by_h = Triple::combine3([(vx * py * 2.0 - px * vy) * self.oo_mu, -(px * vx * self.oo_mu), x.k * out * self.oo_ab], [f, g, w]);
        let by_k = Triple::combine3([-(py * vy * self.oo_mu), (px * vy * 2.0 - vx * py) * self.oo_mu, -(x.h * out * self.oo_ab)], [f, g, w]);
        let position = Triple::combine([px, py], [f, g]);
        let both = Triple::combine([x.k, -x.h], [by_h, by_k]);
        let by_longitude = Triple::combine3([self.oo_a * -2.0, self.oo_bpo, out * self.oo_a], [position, both, w]);
        let effect = [velocity.scale(self.ton2a), by_k, by_h, w.scale(self.co2ab * px), w.scale(self.co2ab * py), by_longitude].map(|by| by.dot(acceleration));
        if mean { let weight = ratio * ratio; effect.map(|e| weight * e) } else { effect }
    }
}

/// Integral with compensated summation.
fn integrate<T: Term, const N: usize>(rule: &[(f64, f64)], low: T, high: T, mut f: impl FnMut(T) -> [T; N]) -> [T; N] {
    let scale = (high - low) / 2.0;
    let middle = low + scale;
    let points = rule.iter().map(|&(p, w)| (-p, w)).chain(rule.iter().rev().copied());
    let (mut sum, mut lost) = ([T::ZERO; N], [T::ZERO; N]);
    for (i, (point, weight)) in points.enumerate() {
        let (value, weight) = (f(scale * point + middle), scale * weight);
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
