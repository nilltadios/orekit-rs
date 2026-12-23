//! Richardson's series of third order for halo orbits around L1 and L2.
use super::System;
use crate::math::fast::{cos, pow, sin_cos};
use crate::math::vector::linear_combination;
use crate::math::Vector3;
use std::f64::consts::PI;

/// The Lagrange point to stay near.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Near { L1, L2 }

/// The coefficients of the series for one Lagrange point, with the names of Richardson's paper (Analytic construction of periodic orbits
/// about the collinear points, 1980).
#[derive(Clone, Copy, Debug)]
pub struct Richardson {
    mu: f64,
    /// Distance of the point from the smaller body, with a sign in `side`.
    gamma: f64, side: f64, distance: f64, wp: f64, k: f64,
    a21: f64, a22: f64, a23: f64, a24: f64, a31: f64, a32: f64, b21: f64, b22: f64, b31: f64, b32: f64, d21: f64, d31: f64, d32: f64,
    s1: f64, s2: f64, l1: f64, l2: f64, delta: f64,
}

impl Richardson {
    pub fn new(system: &System, near: Near) -> Self {
        let mu = system.mu;
        let gamma = system.gammas[near as usize];
        let c = |order: f64| {
            let (sign, cube) = (pow(-1.0, order), gamma * gamma * gamma);
            let (first, apart) = match near { Near::L1 => (mu, 1.0 - gamma), Near::L2 => (sign * mu, 1.0 + gamma) };
            1.0 / cube * (first + sign * (1.0 - mu) * pow(gamma, order + 1.0) / pow(apart, order + 1.0))
        };
        let [c2, c3, c4] = [2.0, 3.0, 4.0].map(c);
        // the frequencies in the plane and out of it, equal for halo orbits
        let wp = (0.5 * (2.0 - c2 + (9.0 * c2 * c2 - 8.0 * c2).sqrt())).sqrt();
        let ld = wp;
        let k = (wp * wp + 1.0 + 2.0 * c2) / (2.0 * wp);
        let kk = k * k;
        let d1 = 3.0 * ld * ld * (k * (6.0 * ld * ld - 1.0) - 2.0 * ld) / k;
        let d2 = 8.0 * ld * ld * (k * (11.0 * ld * ld - 1.0) - 2.0 * ld) / k;
        let a21 = 3.0 * c3 * (kk - 2.0) / (4.0 * (1.0 + 2.0 * c2));
        let a22 = 3.0 * c3 / (4.0 * (1.0 + 2.0 * c2));
        let a23 = -3.0 * c3 * ld * (3.0 * k * k * k * ld - 6.0 * k * (k - ld) + 4.0) / (4.0 * k * d1);
        let a24 = -3.0 * c3 * ld * (2.0 + 3.0 * k * ld) / (4.0 * k * d1);
        let b21 = -3.0 * c3 * ld * (3.0 * k * ld - 4.0) / (2.0 * d1);
        let b22 = 3.0 * c3 * ld / d1;
        let d21 = -c3 / (2.0 * ld * ld);
        // parts that several coefficients share
        let first = 4.0 * c3 * (k * a23 - b21) + k * c4 * (4.0 + kk);
        let second = 4.0 * c3 * (k * a24 - b22) + k * c4;
        let third = c3 * (k * b22 + d21 - 2.0 * a24) - c4;
        let square = 9.0 * ld * ld + 1.0;
        let a31 = -9.0 * ld * first / (4.0 * d2) + (square - c2) / (2.0 * d2) * (2.0 * c3 * (2.0 * a23 - k * b21) + c4 * (2.0 + 3.0 * k * k));
        let a32 = -9.0 * ld * second / (4.0 * d2) - 3.0 * (square - c2) * third / (2.0 * d2);
        let b31 = 3.0 * 8.0 * ld * (3.0 * c3 * (k * b21 - 2.0 * a23) - c4 * (2.0 + 3.0 * k * k)) / (8.0 * d2) + 3.0 * ((square + 2.0 * c2) * first) / (8.0 * d2);
        let b32 = 9.0 * ld * third / d2 + 3.0 * ((square + 2.0 * c2) * second) / (8.0 * d2);
        let d31 = 3.0 / (64.0 * ld * ld) * (4.0 * c3 * a24 + c4);
        let d32 = 3.0 / (64.0 * ld * ld) * (4.0 * c3 * (a23 - d21) + c4 * (4.0 + kk));
        let below = 2.0 * ld * (ld * (1.0 + kk) - 2.0 * k);
        let s1 = (3.0 * c3 * (2.0 * a21 * (kk - 2.0) - a23 * (kk + 2.0) - 2.0 * k * b21) / 2.0 - 3.0 * c4 * (3.0 * k * k * k * k - 8.0 * k * k + 8.0) / 8.0) / below;
        let s2 = (3.0 * c3 * (2.0 * a22 * (kk - 2.0) + a24 * (kk + 2.0) + 2.0 * k * b22 + 5.0 * d21) / 2.0 + 3.0 * c4 * (12.0 - kk) / 8.0) / below;
        let l1 = -3.0 * c3 * (2.0 * a21 + a23 + 5.0 * d21) / 2.0 - 3.0 * c4 * (12.0 - kk) / 8.0 + 2.0 * ld * ld * s1;
        let l2 = 3.0 * c3 * (a24 - 2.0 * a22) / 2.0 + (9.0 * c4 / 8.0) + (2.0 * ld * ld * s2);
        let side = match near { Near::L1 => -gamma, Near::L2 => gamma };
        Self { mu, gamma, side, distance: system.distance, wp, k, a21, a22, a23, a24, a31, a32, b21, b22, b31, b32, d21, d31, d32, s1, s2, l1, l2, delta: wp * wp - c2 }
    }

    /// The size along z with that along x that belongs to it, and the factor for the frequency.
    fn halo_size(&self, height: f64) -> (f64, f64, f64) {
        let az = height / (self.gamma * self.distance);
        let ax = ((self.delta + self.l2 * az * az) / -self.l1).sqrt();
        (az, ax, self.frequency(ax, az))
    }

    fn frequency(&self, ax: f64, az: f64) -> f64 { 1.0 + self.s1 * ax * ax + self.s2 * az * az }

    fn place(&self, p: [f64; 3], v: [f64; 3]) -> [Vector3; 2] {
        let [x, y, z] = p.map(|c| c * self.gamma);
        let [vx, vy, vz] = v.map(|c| c * self.gamma);
        [Vector3::new(x + 1.0 - self.mu + self.side, y, z), Vector3::new(vx, vy, vz)]
    }

    /// Position and velocity on a halo orbit that reaches `height` (m) out of the plane, in the units of the problem, `time` after the point given by `phase`.
    /// Not a number for a height for which there is none.
    pub fn halo(&self, height: f64, northern: bool, time: f64, phase: f64) -> [Vector3; 2] {
        let Self { wp, k, a21, a22, a23, a24, a31, a32, b21, b22, b31, b32, d21, d31, d32, .. } = *self;
        let (az, ax, nu) = self.halo_size(height);
        let dm = if northern { 1.0 } else { -1.0 };
        let add = |(s, c): (f64, f64), (t, d): (f64, f64)| (linear_combination([s, c], [d, t]), linear_combination([c, -s], [d, t]));
        let one = sin_cos(wp * (nu * time) + phase);
        let two = add(one, one);
        let three = add(one, two);
        let [x2, y2] = [a23 * ax * ax - a24 * az * az, b21 * ax * ax - b22 * az * az];
        let [x3, y3] = [a31 * ax * ax * ax - a32 * ax * az * az, b31 * ax * ax * ax - b32 * ax * az * az];
        let z3 = dm * (d32 * az * ax * ax - d31 * az * az * az);
        let p = [
            a21 * ax * ax + a22 * az * az - ax * one.1 + x2 * two.1 + x3 * three.1,
            k * ax * one.0 + y2 * two.0 + y3 * three.0,
            dm * az * one.1 + dm * d21 * ax * az * (two.1 - 3.0) + z3 * three.1,
        ];
        let v = [
            ax * wp * nu * one.0 - 2.0 * x2 * wp * nu * two.0 - 3.0 * x3 * wp * nu * three.0,
            k * ax * wp * nu * one.1 + 2.0 * wp * nu * y2 * two.1 + 3.0 * wp * nu * y3 * three.1,
            -dm * az * wp * nu * one.0 - 2.0 * dm * d21 * ax * az * wp * nu * two.0 - 3.0 * z3 * wp * nu * three.0,
        ];
        self.place(p, v)
    }

    /// Period of that orbit.
    pub fn halo_period(&self, height: f64) -> f64 { (2.0 * PI / (self.wp * self.halo_size(height).2)).abs() }

    /// The same for an orbit in the plane that is `width` (m) wide along y, to first order.
    pub fn lyapunov(&self, width: f64, time: f64, phase: f64) -> [Vector3; 2] {
        let ax = width / (self.gamma * self.distance) / self.k;
        let nu = self.frequency(ax, 0.0);
        let c = cos(self.wp * (nu * time) + phase);
        self.place([-ax * c, 0.0, 0.0], [0.0, self.k * ax * self.wp * nu * c, 0.0])
    }

    /// Period of an orbit in the plane that is `width` (m) wide along x.
    pub fn lyapunov_period(&self, width: f64) -> f64 { (2.0 * PI / (self.wp * self.frequency(width / (self.gamma * self.distance), 0.0))).abs() }
}
