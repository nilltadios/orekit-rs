//! Height of the geoid above a reference ellipsoid.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::fast::{pow, powi, sin};
use crate::propagation::{Gravity, GravityWork};

/// A rotating ellipsoid whose surface has the same potential everywhere.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Reference {
    pub shape: Ellipsoid,
    /// Central attraction (m3/s2) and angular velocity (rad/s).
    pub mu: f64, pub spin: f64,
}

/// A gravity field without that of the reference ellipsoid.
#[derive(Clone, Debug)]
pub struct Geoid { reference: Reference, rest: Gravity }

impl Reference {
    /// Semi-minor axis, linear eccentricity, and ratio of centrifugal force to gravity.
    fn derived(&self) -> (f64, f64, f64) {
        let a = self.shape.radius;
        let b = a * (1.0 - self.shape.flattening);
        (b, (a * a - b * b).sqrt(), self.spin * self.spin * (a * a) * b / self.mu)
    }

    /// Gravity on the ellipsoid (m/s2), by Somigliana's formula.
    pub fn gravity(&self, latitude: f64) -> f64 {
        let (a, (b, linear, m)) = (self.shape.radius, self.derived());
        let (e, second) = (linear / a, linear / b);
        let equator = self.mu / (a * b) * (1.0 - 3.0 / 2.0 * m - 3.0 / 14.0 * second * m);
        let pole = self.mu / (a * a) * (1.0 + m + 3.0 / 7.0 * second * m);
        let k = (b * pole - a * equator) / (a * equator);
        let s = sin(latitude);
        let s2 = s * s;
        equator * (1.0 + k * s2) / (1.0 - e * e * s2).sqrt()
    }

    /// Normalized zonal coefficient of degree 2n.
    fn zonal(&self, n: usize) -> f64 {
        let (f, (_, linear, m)) = (self.shape.flattening, self.derived());
        let e = linear / self.shape.radius;
        let j2 = 2.0 / 3.0 * f - 1.0 / 3.0 * m - 1.0 / 3.0 * f * f + 2.0 / 21.0 * f * m;
        let c2 = -j2 / 5f64.sqrt();
        let sign = if n % 2 == 0 { 3.0 } else { -3.0 };
        let i = n as f64;
        sign * powi(e, 2 * n as i64) * (1.0 - i - pow(5.0, 3.0 / 2.0) * i * c2 / (e * e)) / (((2 * n + 1) * (2 * n + 3)) as f64 * ((4 * n + 1) as f64).sqrt())
    }
}

impl Geoid {
    /// `cs(n, m)` gives the normalized coefficients (C, S) of a field with reference radius `ae`.
    pub fn new(reference: Reference, degree: usize, order: usize, ae: f64, mu: f64, cs: impl Fn(usize, usize) -> [f64; 2]) -> Self {
        let rest = Gravity::new(degree, order, ae, mu, |n, m| {
            let [c, s] = cs(n, m);
            if m > 0 || n > 10 || n % 2 == 1 { return [c, s]; }
            // the reference raises the ratio of radii to half the degree
            [c - reference.mu / mu * powi(reference.shape.radius / ae, n as i64 / 2) * reference.zonal(n / 2), s]
        });
        Self { reference, rest }
    }

    /// Height (m) of the geoid above the ellipsoid.
    pub fn undulation(&self, latitude: f64, longitude: f64, work: &mut GravityWork) -> f64 {
        let p = self.reference.shape.position(&Geodetic::normalized(latitude, longitude, 0.0));
        self.rest.potential(p, work) / self.reference.gravity(latitude)
    }
}
