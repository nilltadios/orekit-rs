//! Height of the geoid above a reference ellipsoid, and points and lines over it, also with derivatives. The height itself counts as constant there, as in Orekit's `Geoid`: its slope is not
//! in the derivatives.
use crate::coordinates::Triple;
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::FieldStaticTransform;
use crate::math::fast::{pow, powi, sin};
use crate::math::field_line::FieldLine;
use crate::math::field_roots::solve;
use crate::math::line::Line;
use crate::math::roots::{self, Accuracy};
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::propagation::{Gravity, GravityWork};
use std::cell::RefCell;

/// The geoid is nowhere lower or higher than this (m).
const LOWEST: f64 = -150.0;
const HIGHEST: f64 = 100.0;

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
    pub const WGS84: Self = Self { shape: Ellipsoid::WGS84, mu: 3.986004418e14, spin: 7.292115e-5 };
    pub const GRS80: Self = Self { shape: Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257222101 }, mu: 3.986005e14, spin: 7.292115e-5 };
    pub const IERS96: Self = Self { shape: Ellipsoid { radius: 6378136.49, flattening: 1.0 / 298.25642 }, mu: 3.986004418e14, spin: 7.292115e-5 };
    pub const IERS2003: Self = Self { shape: Ellipsoid { radius: 6378136.6, flattening: 1.0 / 298.25642 }, mu: 3.986004418e14, spin: 7.292115e-5 };
    pub const IERS2010: Self = Self { shape: Ellipsoid { radius: 6378136.6, flattening: 1.0 / 298.25642 }, mu: 3.986004418e14, spin: 7.292115e-5 };

    /// From the center to a pole (m).
    pub fn polar_radius(&self) -> f64 { self.shape.radius - self.shape.flattening * self.shape.radius }

    /// Semi-minor axis, linear eccentricity, and ratio of centrifugal force to gravity.
    fn derived(&self) -> (f64, f64, f64) {
        let a = self.shape.radius;
        let b = a * (1.0 - self.shape.flattening);
        (b, (a * a - b * b).sqrt(), self.spin * self.spin * (a * a) * b / self.mu)
    }

    /// Gravity on the ellipsoid (m/s2), by Somigliana's formula, with the slip of Orekit in the values at the
    /// equator and the poles (F238 in docs/UPSTREAM-FINDINGS.md).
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

    /// Normalized zonal coefficient C of degree 2n in the potential of the ellipsoid, for `n` from 1.
    pub fn zonal(&self, n: usize) -> f64 {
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

    fn under<T: Scalar>(&self, p: &FieldGeodetic<T>, work: &mut GravityWork) -> f64 { self.undulation(p.latitude.value(), p.longitude.value(), work) }

    /// Geodetic coordinates of an Earth-fixed point, with the altitude above the geoid.
    pub fn geodetic(&self, p: Vector3, work: &mut GravityWork) -> Geodetic {
        let p = self.reference.shape.geodetic(p);
        Geodetic::normalized(p.latitude, p.longitude, p.altitude - self.undulation(p.latitude, p.longitude, work))
    }

    /// The Earth-fixed point at geodetic coordinates whose altitude is that above the geoid.
    pub fn position(&self, p: &Geodetic, work: &mut GravityWork) -> Vector3 {
        self.reference.shape.position(&Geodetic::normalized(p.latitude, p.longitude, p.altitude + self.undulation(p.latitude, p.longitude, work)))
    }

    /// The point of the geoid below an Earth-fixed one or above it.
    pub fn below(&self, p: Vector3, work: &mut GravityWork) -> Vector3 {
        let over = self.geodetic(p, work);
        self.position(&Geodetic::normalized(over.latitude, over.longitude, 0.0), work)
    }

    /// Where a line meets the geoid on the side of `close`, both Earth-fixed. None if it passes by or if the search fails.
    pub fn intersection(&self, line: &Line, close: Vector3, work: &mut GravityWork) -> Option<Geodetic> {
        // as in Orekit, which makes the line anew
        let line = Line::along(line.origin, line.direction);
        let line = if line.abscissa(close) < 0.0 { Line { direction: -line.direction, ..line } } else { line };
        let d2 = line.at(0.0).norm_sq();
        let square = |radius: f64| radius * radius - d2;
        let (low, high) = (square(self.reference.polar_radius() + LOWEST), square(self.reference.shape.radius + HIGHEST));
        if high < 0.0 { return None; }
        let abscissa = roots::solve(|x| self.geodetic(line.at(x), work).altitude, if low > 0.0 { low.sqrt() } else { 0.0 }, high.sqrt(), 1.0e-6, 100)?;
        Some(self.geodetic(line.at(abscissa), work))
    }

    /// [`Self::geodetic`] with derivatives.
    pub fn field_geodetic<T: Scalar>(&self, p: Triple<T>, work: &mut GravityWork) -> FieldGeodetic<T> {
        let p = self.reference.shape.field_geodetic(p);
        FieldGeodetic::normalized(p.latitude, p.longitude, p.altitude - self.under(&p, work))
    }

    /// [`Self::position`] with derivatives.
    pub fn field_position<T: Scalar>(&self, p: &FieldGeodetic<T>, work: &mut GravityWork) -> Triple<T> {
        self.reference.shape.field_position(&FieldGeodetic::normalized(p.latitude, p.longitude, p.altitude + self.under(p, work)))
    }

    /// Where a line meets the geoid on the side of `close`; both are given in another frame if there is a change `to_body` to the Earth-fixed one. None if the line passes by or if the search
    /// fails.
    pub fn field_intersection<T: Scalar>(&self, line: &FieldLine<T>, close: Triple<T>, to_body: Option<&FieldStaticTransform<T>>, work: &mut GravityWork) -> Option<FieldGeodetic<T>> {
        // Orekit makes the line anew also in the same frame
        let line = match to_body { Some(change) => change.line(line), None => FieldLine::through(line.origin, line.at_fixed(1.0e6)) }.ok()?;
        let close = to_body.map_or(close, |t| t.position(close));
        let line = if line.abscissa(close).value() < 0.0 { FieldLine { direction: -line.direction, ..line } } else { line };
        let d2 = line.at_fixed(0.0).norm_sq();
        let within = |radius: f64| -d2 + radius * radius;
        let (low, high) = (within(self.reference.polar_radius() + LOWEST), within(self.reference.shape.radius + HIGHEST));
        if high.value() < 0.0 { return None; }
        let low = if low.value() < 0.0 { T::ZERO } else { low.sqrt() };
        let work = RefCell::new(work);
        let at = |x: T| self.field_geodetic(line.at(x), &mut work.borrow_mut());
        let accuracy = Accuracy { relative: 1.0e-14, absolute: 1.0e-6, value: 1.0e-15 };
        Some(at(solve(|x| at(x).altitude, [low, high.sqrt()], accuracy, 100)?))
    }
}
