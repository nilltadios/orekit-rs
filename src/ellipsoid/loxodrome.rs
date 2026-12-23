//! Lines of constant azimuth on an ellipsoid.
use super::{Ellipsoid, Geodetic};
use crate::math::fast::{atan2, cos, log, normalize_angle, sin, tan, TWO_PI};
use std::f64::consts::{FRAC_PI_2, PI};

/// A line that leaves `start` with an azimuth (rad, from north towards east) and keeps it, at some altitude.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Loxodrome { pub body: Ellipsoid, pub start: Geodetic, pub azimuth: f64, pub altitude: f64 }

/// The part of a [`Loxodrome`] between two points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoxodromeArc { pub line: Loxodrome, pub end: Geodetic, longitude: f64, pub length: f64 }

impl Ellipsoid {
    fn e2(&self) -> f64 { self.flattening * (2.0 - self.flattening) }

    /// Isometric latitude (rad), in which lines of constant azimuth are straight.
    pub fn isometric_latitude(&self, latitude: f64) -> f64 {
        if latitude.abs() <= 1.0e-12 { return 0.0; }
        let e = self.e2().sqrt();
        let s = e * sin(latitude);
        log(tan(PI / 4.0 + latitude / 2.0)) + (e / 2.0) * log((1.0 - s) / (1.0 + s))
    }

    /// Azimuth of the line of constant azimuth from one point to another (rad, 0 to 2 pi).
    pub fn azimuth(&self, from: &Geodetic, to: &Geodetic) -> f64 {
        let azimuth = atan2(shorter_way(from, to), self.isometric_latitude(to.latitude) - self.isometric_latitude(from.latitude));
        if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }
    }
}

/// Difference of longitude, at most half a turn.
fn shorter_way(from: &Geodetic, to: &Geodetic) -> f64 { normalize_angle(to.longitude, from.longitude) - from.longitude }

/// Quantities at the start of a line.
struct Curvature { e2: f64, semi_major: f64, root: f64, meridian: f64 }

impl Loxodrome {
    fn curvature(&self) -> Curvature {
        let (e2, s) = (self.body.e2(), sin(self.start.latitude));
        let t = 1.0 - e2 * s * s;
        let (root, semi_major) = (t.sqrt(), self.body.radius + self.altitude);
        Curvature { e2, semi_major, root, meridian: semi_major * (1.0 - e2) / (t * root) }
    }

    /// The point at some distance (m) along the line. The very start keeps its own altitude.
    pub fn at_distance(&self, distance: f64) -> Geodetic {
        if distance.abs() < 1e-9 { return self.start; }
        let Curvature { e2, semi_major, root, meridian } = self.curvature();
        let Geodetic { latitude: from, longitude, .. } = self.start;
        let c = cos(self.azimuth);
        if c.abs() < 1e-6 {
            return Geodetic::normalized(from, longitude + distance * sin(self.azimuth) * root / (semi_major * cos(from)), self.altitude);
        }
        let k = 0.75 * e2;
        let straight = from + distance * c / meridian;
        let step = meridian / ((1.0 - e2) * semi_major) * ((1.0 - k) * (straight - from) + k / 2.0 * (sin(2.0 * straight) - sin(2.0 * from)));
        let latitude = (from + step).clamp(-FRAC_PI_2, FRAC_PI_2);
        let turned = tan(self.azimuth) * (self.body.isometric_latitude(latitude) - self.body.isometric_latitude(from));
        Geodetic::normalized(latitude, longitude + turned, self.altitude)
    }
}

impl LoxodromeArc {
    /// Between two points, at the altitude halfway between theirs if none is given.
    pub fn new(body: Ellipsoid, start: Geodetic, end: Geodetic, altitude: Option<f64>) -> Self {
        let altitude = altitude.unwrap_or((start.altitude + end.altitude) / 2.0);
        let line = Loxodrome { body, start, azimuth: body.azimuth(&start, &end), altitude };
        let mut arc = Self { line, end, longitude: shorter_way(&start, &end), length: 0.0 };
        arc.length = arc.distance();
        arc
    }

    fn distance(&self) -> f64 {
        const THRESHOLD: f64 = 1e-6;
        let (from, to) = (self.line.start.latitude, self.end.latitude);
        let Curvature { e2, semi_major, root, meridian } = self.line.curvature();
        if (to - from).abs() < THRESHOLD { return semi_major / root * (cos(from) * self.longitude).abs(); }
        let k = 0.75 * e2;
        let t = 1.0 / (1.0 - k);
        let base = from + t * ((1.0 - e2) * semi_major / meridian * (to - from) + k / 2.0 * sin(from * 2.0));
        let wave = k / 2.0 * t;
        let mut latitude = to;
        for _ in 0..50 {
            let guess = latitude;
            latitude = base - wave * sin(2.0 * guess);
            if (latitude - guess).abs() < THRESHOLD { break; }
        }
        let body = &self.line.body;
        let azimuth = atan2(self.longitude, body.isometric_latitude(latitude) - body.isometric_latitude(from));
        meridian * ((latitude - from) / cos(azimuth)).abs()
    }

    /// The point a fraction of the way along.
    pub fn at_fraction(&self, fraction: f64) -> Geodetic {
        if fraction == 0.0 { self.line.start } else if fraction == 1.0 { self.end } else { self.line.at_distance(self.length * fraction) }
    }
}
