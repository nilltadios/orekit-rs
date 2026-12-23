//! Ways of an aircraft, ship or car over the Earth, given by points and dates, as Orekit's `WaypointPVBuilder`: straight, along rhumb lines
//! (`LoxodromeArc`) or along great circles. Positions and velocities are Earth-fixed.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ground::Station;
use crate::math::fast::{atan2, cos, log, normalize_angle, sin, sin_cos, tan, TWO_PI};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::{FRAC_PI_2, PI};

/// How to go from one point to the next.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Way { Straight, Loxodrome,
    /// On a sphere that has the geodetic latitudes and longitudes. The velocity is the way of the next second.
    GreatCircle }

/// Points by their dates. Before the first and after the last one there is nothing, or the vehicle stands still there.
#[derive(Clone, Debug)]
pub struct Waypoints { earth: Ellipsoid, points: Vec<(Epoch, Geodetic)>, legs: Vec<Leg>, waits_before: bool, waits_after: bool }

#[derive(Clone, Debug)]
enum Leg {
    Straight { start: Vector3, velocity: Vector3 },
    Loxodrome { arc: Loxodrome, duration: f64, speed: f64 },
    GreatCircle { axes: [Vector3; 2], phase: f64, length: f64, duration: f64, altitude: f64, climb: f64 },
}

impl Waypoints {
    /// Of two points with the same date the later one counts. `None` without any point, or if there is no single great circle between two of them.
    pub fn new(earth: Ellipsoid, way: Way, points: &[(Epoch, Geodetic)], waits_before: bool, waits_after: bool) -> Option<Self> {
        let mut sorted: Vec<(Epoch, Geodetic)> = Vec::with_capacity(points.len());
        for p in points {
            match sorted.binary_search_by(|q| q.0.cmp(&p.0)) { Ok(i) => sorted[i].1 = p.1, Err(i) => sorted.insert(i, *p) }
        }
        if sorted.is_empty() { return None; }
        let legs = sorted.windows(2).map(|w| Leg::new(&earth, way, w[0].1, w[1].1, w[1].0.since(w[0].0))).collect::<Option<_>>()?;
        Some(Self { earth, points: sorted, legs, waits_before, waits_after })
    }

    /// Position and velocity; `None` at dates that are not covered.
    pub fn at(&self, date: Epoch) -> Option<[Vector3; 2]> {
        let still = |p: &Geodetic| Some([self.earth.position(p), Vector3::ZERO]);
        let (first, last) = (&self.points[0], &self.points[self.points.len() - 1]);
        if date < first.0 { return if self.waits_before { still(&first.1) } else { None }; }
        if date >= last.0 { return if self.waits_after || date == last.0 { still(&last.1) } else { None }; }
        let i = self.points.partition_point(|p| p.0 <= date) - 1;
        Some(self.legs[i].at(&self.earth, date.since(self.points[i].0)))
    }
}

impl Leg {
    fn new(earth: &Ellipsoid, way: Way, from: Geodetic, to: Geodetic, duration: f64) -> Option<Self> {
        Some(match way {
            Way::Straight => {
                let start = earth.position(&from);
                Self::Straight { start, velocity: (earth.position(&to) - start).scale(1.0 / duration) }
            }
            Way::Loxodrome => {
                let arc = Loxodrome::new(earth, from, to);
                Self::Loxodrome { arc, duration, speed: arc.length / duration }
            }
            Way::GreatCircle => {
                let [a, b] = [from, to].map(|p| {
                    let ((st, ct), (sp, cp)) = (sin_cos(p.longitude), sin_cos(0.5 * PI - p.latitude));
                    Vector3::new(ct * sp, st * sp, cp)
                });
                let pole = a.cross(b);
                if pole.norm() == 0.0 { return None; }
                let x = pole.orthogonal();
                let axes = [x, pole.cross(x).normalize()];
                let phase = |v: Vector3| PI + atan2(-v.dot(axes[1]), -v.dot(axes[0]));
                let start = phase(a);
                Self::GreatCircle { axes, phase: start, length: phase(b) - start, duration, altitude: from.altitude, climb: (to.altitude - from.altitude) / duration }
            }
        })
    }

    /// `d` seconds after the start.
    fn at(&self, earth: &Ellipsoid, d: f64) -> [Vector3; 2] {
        match *self {
            Self::Straight { start, velocity } => [start + velocity.scale(d), velocity],
            Self::Loxodrome { ref arc, duration, speed } => {
                let point = arc.at(d / duration);
                let p = earth.position(&point);
                let station = Station::new(earth, point.latitude, point.longitude, point.altitude);
                let ((sa, ca), (se, ce)) = (sin_cos(arc.azimuth), sin_cos(0.0));
                let ahead = Vector3::new(speed * ce * sa, speed * ce * ca, speed * se);
                let next = earth.geodetic(station.rotation.apply_inverse(ahead - station.rotation.apply(station.offset)));
                [p, earth.position(&Geodetic::normalized(next.latitude, next.longitude, next.altitude)) - p]
            }
            Self::GreatCircle { axes, phase, length, duration, altitude, climb } => {
                let place = |angle: f64, altitude: f64| {
                    let (s, c) = sin_cos(angle);
                    let v = Vector3::combine([c, s], axes);
                    earth.position(&Geodetic::normalized(0.5 * PI - v.angle(Vector3::PLUS_K), atan2(v.y, v.x), altitude))
                };
                let now = phase + d / duration * length;
                let p = place(now, altitude + d * climb);
                [p, place(now + length / duration, altitude + (d + 1.0) * climb) - p]
            }
        }
    }
}

/// A line that crosses all meridians at the same angle, from one point to another, at the mean of their altitudes. By series, as in Orekit.
#[derive(Clone, Copy, Debug)]
pub struct Loxodrome { earth: Ellipsoid, from: Geodetic, to: Geodetic, altitude: f64, pub azimuth: f64, /// Metres.
    pub length: f64 }

/// Below this difference of latitudes (rad) the way follows a parallel.
const SAME_LATITUDE: f64 = 1e-6;

impl Loxodrome {
    pub fn new(earth: &Ellipsoid, from: Geodetic, to: Geodetic) -> Self {
        let turn = normalize_angle(to.longitude, from.longitude) - from.longitude;
        let azimuth = atan2(turn, isometric_latitude(earth, to.latitude) - isometric_latitude(earth, from.latitude));
        let mut arc = Self { earth: *earth, from, to, altitude: (from.altitude + to.altitude) / 2.0, azimuth: if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }, length: 0.0 };
        arc.length = arc.measure(turn);
        arc
    }

    /// Square of the eccentricity, equatorial radius at the altitude of the line, and radius of the meridian and another factor where it starts.
    fn curvature(&self) -> [f64; 4] {
        let e2 = eccentricity_squared(&self.earth);
        let s = sin(self.from.latitude);
        let t2 = 1.0 - e2 * s * s;
        let t3 = t2.sqrt();
        let a = self.earth.radius + self.altitude;
        [e2, a, a * (1.0 - e2) / (t2 * t3), t3]
    }

    fn measure(&self, turn: f64) -> f64 {
        let (start, end) = (self.from.latitude, self.to.latitude);
        let [e2, a, meridian, t3] = self.curvature();
        if (end - start).abs() < SAME_LATITUDE { return a / t3 * (cos(start) * turn).abs(); }
        let e34 = 0.75 * e2;
        let half = e34 / 2.0;
        let t6 = 1.0 / (1.0 - e34);
        let t7 = (1.0 - e2) * a / meridian;
        let t8 = start + t6 * (t7 * (end - start) + half * sin(start * 2.0));
        let t9 = half * t6;
        let mut latitude = end;
        for _ in 0..50 {
            let guess = latitude;
            latitude = t8 - t9 * sin(2.0 * guess);
            if (latitude - guess).abs() < SAME_LATITUDE { break; }
        }
        let azimuth = atan2(turn, isometric_latitude(&self.earth, latitude) - isometric_latitude(&self.earth, start));
        meridian * ((latitude - start) / cos(azimuth)).abs()
    }

    /// The point after a part of the way, which may also be before its start or beyond its end.
    pub fn at(&self, fraction: f64) -> Geodetic {
        if fraction == 0.0 { self.from } else if fraction == 1.0 { self.to } else { self.after(self.length * fraction) }
    }

    /// The point after some metres.
    pub fn after(&self, distance: f64) -> Geodetic {
        if distance.abs() < 1e-9 { return self.from; }
        let start = self.from.latitude;
        let [e2, a, meridian, t3] = self.curvature();
        let c = cos(self.azimuth);
        let (latitude, longitude) = if c.abs() < 1e-6 {
            (start, self.from.longitude + distance * sin(self.azimuth) * t3 / (a * cos(start)))
        } else {
            let e34 = 0.75 * e2;
            let half = e34 / 2.0;
            let t4 = meridian / ((1.0 - e2) * a);
            let first = start + distance * c / meridian;
            let latitude = start + t4 * ((1.0 - e34) * (first - start) + half * (sin(2.0 * first) - sin(2.0 * start)));
            let latitude = if latitude < -FRAC_PI_2 { -FRAC_PI_2 } else if latitude > FRAC_PI_2 { FRAC_PI_2 } else { latitude };
            (latitude, self.from.longitude + tan(self.azimuth) * (isometric_latitude(&self.earth, latitude) - isometric_latitude(&self.earth, start)))
        };
        Geodetic::normalized(latitude, longitude, self.altitude)
    }
}

fn eccentricity_squared(earth: &Ellipsoid) -> f64 { earth.flattening * (2.0 - earth.flattening) }

/// The latitude that a Mercator map shows as a length.
fn isometric_latitude(earth: &Ellipsoid, latitude: f64) -> f64 {
    if latitude.abs() <= 1e-12 { return 0.0; }
    let e = eccentricity_squared(earth).sqrt();
    let s = e * sin(latitude);
    log(tan(PI / 4.0 + latitude / 2.0)) + e / 2.0 * log((1.0 - s) / (1.0 + s))
}
