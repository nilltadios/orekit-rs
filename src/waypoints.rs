//! Ways of an aircraft, ship or car over the Earth, given by points and dates, as Orekit's `WaypointPVBuilder`: straight, along rhumb lines
//! (`LoxodromeArc`) or along great circles. Positions and velocities are Earth-fixed.
use crate::ellipsoid::{Ellipsoid, Geodetic, LoxodromeArc};
use crate::ground::Station;
use crate::math::fast::{atan2, sin_cos};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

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
    Loxodrome { arc: LoxodromeArc, duration: f64, speed: f64 },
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
                let arc = LoxodromeArc::new(*earth, from, to, None);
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
                let point = arc.at_fraction(d / duration);
                let p = earth.position(&point);
                let station = Station::new(earth, point.latitude, point.longitude, point.altitude);
                let ((sa, ca), (se, ce)) = (sin_cos(arc.line.azimuth), sin_cos(0.0));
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
