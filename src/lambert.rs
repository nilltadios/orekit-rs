//! Lambert's problem: the two-body orbits joining two positions in a given time (Izzo's method, 2014).
use crate::control::Lu;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::fast::{acos, asinh, exp, log, pow, powi};
use crate::math::gradient::{Gradient, Triple};
use crate::math::Vector3;
use crate::orbits::smooth::kepler_ahead_by;
use std::array::from_fn;
use std::f64::consts::PI;

/// When a search ends: with a last step below `relative * |x| + absolute`, or without a result after `most` steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Search { pub most: u32, pub absolute: f64, pub relative: f64 }

impl Default for Search { fn default() -> Self { Self { most: 2000, absolute: 1.0e-5, relative: 1.0e-7 } } }

/// Hipparchus's `Precision.EPSILON`, 2^-53.
const EPSILON: f64 = f64::EPSILON / 2.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Path { Low, High, MinimumEnergy }

/// What kind of orbit joins the positions without a full revolution.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape { Ellipse, Parabola, Hyperbola }

/// One solution: velocities at both ends, and the full revolutions in between.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transfer { pub revolutions: u32, pub path: Path, pub start: Vector3, pub end: Vector3 }

/// The geometry of one problem, in Izzo's scaled variables.
pub struct Lambert {
    sigma: f64, tau: f64, gamma: f64, rho: f64, zeta: f64,
    r: [f64; 2], radial: [Vector3; 2], along: [Vector3; 2],
    shortest: Path, shape: Shape, max_revolutions: u32, backward: bool, search: Search,
    /// 1 - sigma^2, 2 sigma^3, and the times of flight for x = 0 and x = 1.
    one_minus_sigma2: f64, two_sigma3: f64, tau_min_energy: f64, tau_parabolic: f64,
}

/// Ratios of successive terms of the hypergeometric series 2F1(3, 1; 5/2; z).
static RATIOS: [f64; 64] = {
    let mut r = [0.0; 64];
    let mut j = 1;
    while j < 64 { r[j] = ratio(j); j += 1; }
    r
};

const fn ratio(j: usize) -> f64 {
    let j = j as f64;
    (3.0 + j - 1.0) * (1.0 + j - 1.0) / ((2.5 + j - 1.0) * j)
}

/// Sums the series until three terms in a row no longer count; NaN if that never happens.
fn series(z: f64) -> f64 {
    let (mut term, mut sum, mut small) = (1.0, 1.0, 0);
    for j in 1..30000 {
        term *= RATIOS.get(j).copied().unwrap_or_else(|| ratio(j)) * z;
        small = if (term / sum).abs() < EPSILON { small + 1 } else { 0 };
        sum += term;
        if small >= 3 { return sum; }
    }
    f64::NAN
}

impl Lambert {
    /// Transfer from `p1` to `p2` in `dt` seconds, which may be negative. `posigrade` orbits have a positive z component
    /// of angular momentum. An error if the positions are aligned with the centre or the setup does not converge.
    pub fn new(mu: f64, posigrade: bool, p1: Vector3, p2: Vector3, dt: f64) -> Result<Self, Error> { Self::searching(Search::default(), mu, posigrade, [p1, p2], dt) }

    /// The same with other limits of the searches.
    pub fn searching(search: Search, mu: f64, posigrade: bool, [p1, p2]: [Vector3; 2], dt: f64) -> Result<Self, Error> {
        let r = [p1.norm(), p2.norm()];
        let distance = (p2 - p1).norm();
        let s = (r[0] + r[1] + distance) / 2.0;
        let tau = (2.0 * mu / (s * s * s)).sqrt() * dt;
        // not where it vanishes next to positions of 1e100 m
        if tau < 0.0 { return Ok(Self { backward: true, ..Self::searching(search, mu, posigrade, [p2, p1], -dt)? }); }
        let radial = [p1.normalize(), p2.normalize()];
        let normal = radial[0].cross(radial[1]);
        if r[0] == 0.0 || r[1] == 0.0 || normal.norm() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        let normal = normal.normalize();
        let mut sigma = (1.0 - crate::math::fast::min(1.0, distance / s)).sqrt();
        let mut along = if normal.z < 0.0 {
            sigma = -sigma;
            radial.map(|r| r.cross(normal))
        } else { radial.map(|r| normal.cross(r)) };
        if !posigrade {
            sigma = -sigma;
            along = along.map(|a| -a);
        }
        let tau_min_energy = acos(sigma) + sigma * (1.0 - sigma * sigma).sqrt();
        let rho = (r[0] - r[1]) / distance;
        let shortest = if (tau_min_energy - tau).abs() <= EPSILON { Path::MinimumEnergy } else if tau < tau_min_energy { Path::Low } else { Path::High };
        let past = tau - 2.0 / 3.0 * (1.0 - (sigma * sigma * sigma));
        let shape = if past.abs() <= EPSILON { Shape::Parabola } else if past > 0.0 { Shape::Ellipse } else { Shape::Hyperbola };
        let mut l = Self {
            sigma, tau, gamma: (mu * s / 2.0).sqrt(), rho, zeta: (1.0 - rho * rho).sqrt(), r, radial, along, shortest, shape, search,
            max_revolutions: crate::math::fast::min((tau / PI).floor(), i32::MAX as f64) as u32, backward: false,
            one_minus_sigma2: 1.0 - sigma * sigma, two_sigma3: 2.0 * sigma * sigma * sigma,
            tau_min_energy, tau_parabolic: 2.0 * (1.0 - (sigma * sigma * sigma)) / 3.0,
        };
        let n = l.max_revolutions;
        if n > 0 && tau < tau_min_energy + n as f64 * PI && l.shortest_time(n)? > tau { l.max_revolutions -= 1; }
        Ok(l)
    }

    pub fn max_revolutions(&self) -> u32 { self.max_revolutions }

    /// The kind of the orbit without a full revolution; others are ellipses.
    pub fn shape(&self) -> Shape { self.shape }

    /// All solutions, or those with this many full revolutions: the direct one, then the low and the high path for each number. If the search for one of them fails there
    /// are none. As in Orekit (F409) a negative time of flight gives all of them, whatever number is asked for.
    pub fn solutions(&self, revolutions: Option<u32>) -> Result<Vec<Transfer>, Error> {
        let turns = match revolutions.filter(|_| !self.backward) {
            Some(n) if n > self.max_revolutions => return self.not_possible(n),
            Some(n) => n..=n,
            None => 0..=self.max_revolutions,
        };
        turns.flat_map(|n| if n == 0 { vec![self.direct()] } else { self.with_revolutions(n).into() }).collect()
    }

    /// The transfer without a full revolution. An error if the search does not converge.
    pub fn direct(&self) -> Result<Transfer, Error> { self.transfer(self.guess(), 0, self.shortest) }

    /// The low and the high path with 1 to `max_revolutions()` revolutions.
    pub fn with_revolutions(&self, n: u32) -> [Result<Transfer, Error>; 2] {
        if n == 0 || n > self.max_revolutions { return [0; 2].map(|_| self.not_possible(n)); }
        let turns = n as f64 * PI;
        let bound = |ratio: f64| { let p = pow(ratio, 2.0 / 3.0); (p - 1.0) / (p + 1.0) };
        let (a, b) = (bound((turns + PI) / (8.0 * self.tau)), bound((8.0 * self.tau) / turns));
        [self.transfer(a.max(b), n, Path::Low), self.transfer(a.min(b), n, Path::High)]
    }

    #[cold]
    fn not_possible<T>(&self, revolutions: u32) -> Result<T, Error> { Err(Error::new(Orekit::LambertInvalidNumberOfRevolutions, [revolutions.into(), self.max_revolutions.into()])) }

    fn transfer(&self, guess: f64, revolutions: u32, path: Path) -> Result<Transfer, Error> {
        let x = self.find(guess, revolutions)?;
        let (y, sigma) = (self.y(x), self.sigma);
        let (minus, plus) = (sigma * y - x, sigma * y + x);
        let transverse = self.gamma * self.zeta * (y + sigma * x);
        let v = [self.gamma * (minus - self.rho * plus), -self.gamma * (minus + self.rho * plus)];
        let velocity = |i: usize| self.radial[i].scale(v[i] / self.r[i]) + self.along[i].scale(transverse / self.r[i]);
        let (start, end) = if self.backward { (velocity(1), velocity(0)) } else { (velocity(0), velocity(1)) };
        Ok(Transfer { revolutions, path, start, end })
    }

    fn guess(&self) -> f64 {
        let (tau, t0, t1) = (self.tau, self.tau_min_energy, self.tau_parabolic);
        if tau >= t0 { pow(t0 / tau, 2.0 / 3.0) - 1.0 }
        else if tau < t1 { 2.5 * t1 / tau * (t1 - tau) / (1.0 - powi(self.sigma, 5)) + 1.0 }
        else { exp(log(tau / t0) / log(t1 / t0) * log(2.0)) - 1.0 }
    }

    fn y(&self, x: f64) -> f64 { (1.0 - self.sigma * self.sigma * (1.0 - x * x)).sqrt() }

    /// Time of flight and its first three derivatives in x.
    #[inline]
    fn time(&self, x: f64, y: f64, turns: f64, tau: f64) -> (f64, impl Fn(f64) -> [f64; 3]) {
        let sigma = self.sigma;
        let w = 1.0 - x * x;
        // near the parabola the closed form loses accuracy: sqrt(0.6) < x < sqrt(1.4)
        let t = if turns == 0.0 && x > 0.7745966692414834 && x < 1.1832159566199232 {
            let eta = y - sigma * x;
            let q = (4.0 / 3.0) * series((1.0 - sigma - x * eta) / 2.0);
            (eta * eta * eta * q + 4.0 * sigma * eta) / 2.0 - tau
        } else {
            let psi = if (-1.0..1.0).contains(&x) { acos(x * y + sigma * w) } else if x > 1.0 { asinh((y - x * sigma) * (x * x - 1.0).sqrt()) } else { 0.0 };
            ((psi + turns) / w.abs().sqrt() - x + sigma * y) / w - tau
        };
        let derivatives = move |t: f64| {
            let ratio = sigma / y;
            let d1 = (3.0 * t * x - 2.0 + self.two_sigma3 * (x / y)) / w;
            let d2 = (3.0 * t + 5.0 * x * d1 + 2.0 * self.one_minus_sigma2 * powi(ratio, 3)) / w;
            let d3 = (7.0 * x * d2 + 8.0 * d1 - 6.0 * self.one_minus_sigma2 * powi(ratio, 5) * x) / w;
            [d1, d2, d3]
        };
        (t, derivatives)
    }

    /// Householder iteration for the x whose time of flight is `tau`.
    fn find(&self, mut x: f64, revolutions: u32) -> Result<f64, Error> {
        for _ in 0..self.search.most {
            let (f, derivatives) = self.time(x, self.y(x), revolutions as f64 * PI, self.tau);
            let [d1, d2, d3] = derivatives(f + self.tau);
            let next = x - f * ((d1 * d1 - (f * d2 / 2.0)) / (d1 * (d1 * d1 - f * d2) + (d3 * f * f / 6.0)));
            if (next - x).abs() < self.search.relative * x.abs() + self.search.absolute { return Ok(next); }
            if next.is_nan() { break; }
            x = next;
        }
        Err(Error::new(Orekit::LambertHouseholderDidNotConverge, [self.search.most.into()]))
    }

    /// Shortest time of flight with `n` revolutions, by Halley iteration on the derivative.
    fn shortest_time(&self, n: u32) -> Result<f64, Error> {
        let turns = n as f64 * PI;
        let mut x = 0.1;
        for _ in 0..self.search.most {
            let (t, derivatives) = self.time(x, self.y(x), turns, 0.0);
            let [d1, d2, d3] = derivatives(t);
            let next = x - 2.0 * d1 * d2 / (2.0 * d2 * d2 - d1 * d3);
            if (next - x).abs() < self.search.relative * x.abs() + self.search.absolute { return Ok(self.time(next, self.y(next), turns, 0.0).0); }
            if next.is_nan() { break; }
            x = next;
        }
        Err(Error::new(Orekit::LambertHouseholderDidNotConverge, [self.search.most.into()]))
    }
}

/// How the velocities at both ends (rows 1 to 3 and 4 to 6) of a transfer change with the date and position of the start (columns 1 to 4) and of the end. The transfer is
/// given by its start and the time of flight. An error if the motion cannot be computed or the positions do not determine the velocities.
pub fn jacobian(mu: f64, position: Vector3, velocity: Vector3, dt: f64) -> Result<[[f64; 8]; 6], Error> {
    let (p, v) = (Triple::variables(5, position), Triple::variables(1, velocity));
    let dt = Gradient::<8>::variable(4, dt) - Gradient::variable(0, 0.0);
    let (p2, v2) = kepler_ahead_by(p, v, Gradient::from(mu), |n| n * dt)?;
    let unit = |k: usize| from_fn(|i| if i == k { 1.0 } else { 0.0 });
    let known = [unit(0), p.0[0].d, p.0[1].d, p.0[2].d, unit(4), p2.0[0].d, p2.0[1].d, p2.0[2].d];
    let inverse = Lu::new(known, SINGULAR).ok_or(Hipparchus::SingularMatrix)?.solve(from_fn(unit));
    let wanted = [v.0[0].d, v.0[1].d, v.0[2].d, v2.0[0].d, v2.0[1].d, v2.0[2].d];
    Ok(wanted.map(|row| from_fn(|j| (0..8).fold(0.0, |sum, k| sum + row[k] * inverse[k][j]))))
}

/// Hipparchus' limit for a decomposition.
const SINGULAR: f64 = 1.0e-11;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbits::{Anomaly, Elements, Keplerian};

    #[test]
    fn finds_the_orbit_it_came_from() {
        let mu = 3.986004418e14;
        let k = Keplerian::new([9.0e6, 0.2, 0.9, 0.3, 1.1, 0.4], Anomaly::Mean);
        let dt = 2500.0;
        let ((p1, v1), (p2, v2)) = (k.position_velocity(mu), k.shifted(mu, dt).position_velocity(mu));
        let t = Lambert::new(mu, true, p1, p2, dt).unwrap().direct().unwrap();
        assert!((t.start - v1).norm() < 1.0e-6 && (t.end - v2).norm() < 1.0e-6, "{t:?}");
        assert!(0.6f64.sqrt() == 0.7745966692414834 && 1.4f64.sqrt() == 1.1832159566199232);
    }
}
