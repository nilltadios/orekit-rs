//! The Earth's ellipsoid: latitude, longitude and altitude, lines of sight, plane sections and lines of constant azimuth.
mod ellipse;
pub mod field;
pub(crate) mod lines;
mod loxodrome;
mod triaxial;
pub use ellipse::{Ellipse, Plane};
pub use loxodrome::{Loxodrome, LoxodromeArc};
pub use triaxial::Triaxial;

use crate::math::fast::{atan, atan2, hypot, normalize_angle, scalb, sin_cos};
use crate::math::Vector3;
use std::f64::consts::{FRAC_PI_2, PI};

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Ellipsoid { pub radius: f64, pub flattening: f64 }

/// Orekit normalizes a longitude twice for the point below a satellite. That turns the numbers next to -pi, which only the first time gives, to the other side.
pub(crate) fn again(longitude: f64) -> f64 { if longitude < -3.0 { normalize_angle(longitude, 0.0) } else { longitude } }

/// Geodetic coordinates (rad, m).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Geodetic { pub latitude: f64, pub longitude: f64, pub altitude: f64 }

impl Geodetic {
    /// Any angles, brought to the usual ranges.
    pub fn normalized(latitude: f64, longitude: f64, altitude: f64) -> Self {
        let p = Self { latitude: normalize_angle(latitude, FRAC_PI_2), longitude: normalize_angle(longitude, 0.0), altitude };
        // beyond the pole, which a latitude that is not a number is not
        if p.latitude > FRAC_PI_2 { Self { latitude: PI - p.latitude, longitude: normalize_angle(longitude + PI, 0.0), altitude } } else { p }
    }

    /// The local vertical, in the Earth-fixed frame.
    pub fn zenith(&self) -> Vector3 { Vector3::from_angles(self.longitude, self.latitude) }

    pub fn east(&self) -> Vector3 { let (s, c) = sin_cos(self.longitude); Vector3::new(-s, c, 0.0) }

    pub fn north(&self) -> Vector3 {
        let ((s, c), (sl, cl)) = (sin_cos(self.latitude), sin_cos(self.longitude));
        Vector3::new(-cl * s, -sl * s, c)
    }
}

impl Ellipsoid {
    pub const WGS84: Self = Self { radius: 6378137.0, flattening: 1.0 / 298.257223563 };

    pub fn position(&self, g: &Geodetic) -> Vector3 {
        let e2 = self.flattening * (2.0 - self.flattening);
        let ((sl, cl), (sp, cp)) = (sin_cos(g.longitude), sin_cos(g.latitude));
        let n = self.radius / (1.0 - e2 * sp * sp).sqrt();
        let r = (n + g.altitude) * cp;
        let ratio = 1.0 - self.flattening;
        Vector3::new(r * cl, r * sl, (ratio * ratio * n + g.altitude) * sp)
    }

    /// Where a line crosses the ellipsoid, on the side of `close`.
    pub fn crossing(&self, point: Vector3, direction: Vector3, close: Vector3) -> Option<Vector3> {
        let e2 = self.flattening * (2.0 - self.flattening);
        let g = 1.0 - self.flattening;
        let (g2, d) = (g * g, direction);
        let p = Vector3::combine([1.0, -point.dot(d) / d.norm_sq()], [point, d]);
        let d = d.scale(1.0 / d.norm_sq().sqrt());
        let a = 1.0 - e2 * (d.x * d.x + d.y * d.y);
        let b = -(g2 * (p.x * d.x + p.y * d.y) + p.z * d.z);
        let c = g2 * (p.x * p.x + p.y * p.y - self.radius * self.radius) + p.z * p.z;
        let (b2, ac) = (b * b, a * c);
        if b2 < ac { return None; }
        let s = (b2 - ac).sqrt();
        let near = if b < 0.0 { (b - s) / a } else { c / (b + s) };
        let far = c / (a * near);
        let start = (close - p).dot(d);
        Some(Vector3::combine([1.0, if (near - start).abs() < (far - start).abs() { near } else { far }], [p, d]))
    }

    /// The point of the surface right below an Earth-fixed position.
    pub fn below(&self, p: Vector3) -> Vector3 {
        let Geodetic { latitude, longitude, .. } = self.geodetic(p);
        self.position(&Geodetic { latitude, longitude: again(longitude), altitude: 0.0 })
    }

    /// Geodetic coordinates of an Earth-fixed position, by Fukushima's iteration (2006).
    pub fn geodetic(&self, p: Vector3) -> Geodetic {
        const THRESHOLD: f64 = 1.0e-4;
        let a = self.radius;
        let e2 = self.flattening * (2.0 - self.flattening);
        let g = 1.0 - self.flattening;
        let r2 = p.x * p.x + p.y * p.y;
        let (r, z) = (r2.sqrt(), p.z);
        // Orekit normalizes the angle, which turns pi, and the number before it, to the other side
        let longitude = match atan2(p.y, p.x) { l if l < 3.0 => l, l => normalize_angle(l, 0.0) };
        let (latitude, altitude) = if r <= THRESHOLD * z.abs() {
            // near the polar axis
            let osculating = a * a / (a * (1.0 - self.flattening));
            let dz = z - (a * e2 / g).copysign(-z);
            ((0.5 * PI - atan(r / dz.abs())).copysign(dz), hypot(dz, r) - osculating)
        } else if z.abs() <= THRESHOLD * r {
            // near the equator
            let osculating = a * a * (g * g) / a;
            let dr = r - a * e2;
            if dr >= 0.0 {
                (if dr == 0.0 { 0.0 } else { atan(z / dr) }, hypot(dr, z) - osculating)
            } else {
                let close = r / e2;
                let z_close = (g * (a * a - close * close).sqrt()).copysign(z);
                (atan((z_close - z) / (close - r)), -hypot(r - close, z - z_close))
            }
        } else { self.iterate(r, r2, z, e2, g) };
        Geodetic { latitude, longitude, altitude }
    }

    fn iterate(&self, r: f64, r2: f64, z: f64, e2: f64, g: f64) -> (f64, f64) {
        let a = self.radius;
        let accuracy = 1.0e-14 * a.max((r2 + z * z).sqrt());
        let c = a * e2;
        let abs_z = z.abs();
        let zc = g * abs_z;
        let (mut sn, mut cn) = (abs_z, g * r);
        let (mut sn2, mut cn2) = (sn * sn, cn * cn);
        let mut an2 = cn2 + sn2;
        let mut an = an2.sqrt();
        let (mut phi, mut h) = (f64::INFINITY, f64::INFINITY);
        for _ in 0..1000 {
            let (old_sn, old_cn, old_phi, old_h) = (sn, cn, phi, h);
            let an3 = an2 * an;
            let csncn = c * sn * cn;
            let bn = 1.5 * csncn * ((r * sn - zc * cn) * an - csncn);
            sn = (zc * an3 + c * sn2 * sn) * an3 - bn * sn;
            cn = (r * an3 - c * cn2 * cn) * an3 - bn * cn;
            if sn * old_sn < 0.0 || cn < 0.0 {
                while sn * old_sn < 0.0 || cn < 0.0 {
                    sn = (sn + old_sn) / 2.0;
                    cn = (cn + old_cn) / 2.0;
                }
            } else {
                // rescale to keep the products in range
                let exponent = |x: f64| (x.to_bits() >> 52 & 0x7ff) as i32 - 1023;
                let e = (exponent(sn) + exponent(cn)) / 2;
                sn = scalb(sn, -e);
                cn = scalb(cn, -e);
                sn2 = sn * sn;
                cn2 = cn * cn;
                an2 = cn2 + sn2;
                an = an2.sqrt();
                let cc = g * cn;
                h = (r * cc + abs_z * sn - a * g * an) / (an2 - e2 * cn2).sqrt();
                if (old_h - h).abs() < accuracy {
                    phi = atan(sn / cc).copysign(z);
                    if (old_phi - phi).abs() < 1.0e-15 { break; }
                }
            }
        }
        if phi.is_infinite() { phi = atan(sn / (g * cn)).copysign(z); }
        (phi, h)
    }
}
