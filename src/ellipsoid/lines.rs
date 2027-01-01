//! Lines and points above an ellipsoid: where a line of sight meets the ground, the point below a satellite, the lowest point of
//! a segment. Points and lines are given in any frame, with its change `to_body` to the frame of the ellipsoid.
use super::{Ellipse, Ellipsoid, Geodetic, Triaxial};
use crate::errors::{Error, Hipparchus, Orekit, Part};
use crate::frames::{Chain, FullTransform, StaticTransform};
use crate::math::fast::{atan2, hypot};
use crate::math::line::Line;
use crate::math::roots::solve;
use crate::math::vector::linear_combination;
use crate::math::Vector3;

/// `None` in the frame of the ellipsoid itself, where a change would turn some minus zeros into zeros, and the center to the other pole.
fn change(to_body: &StaticTransform) -> Option<&StaticTransform> { (*to_body != StaticTransform::IDENTITY).then_some(to_body) }

/// The error of a search for a zero between two arguments where the two values are not on both sides of it, or are no numbers.
#[cold]
pub(crate) fn not_between([low, high]: [f64; 2], first: f64, last: f64) -> Error { Error::new(Hipparchus::NotBracketingInterval, [low, high, first, last].map(Part::from)) }

impl Ellipsoid {
    pub fn polar_radius(&self) -> f64 { self.radius * (1.0 - self.flattening) }

    /// Section through the axis and the horizontal direction (`x`, `y`), of length `r`.
    fn meridian(&self, p: Vector3, r: f64) -> Ellipse {
        let u = if r == 0.0 { Vector3::PLUS_I } else { Vector3::new(p.x / r, p.y / r, 0.0) };
        Ellipse { center: Vector3::ZERO, u, v: Vector3::PLUS_K, a: self.radius, b: self.polar_radius() }
    }

    /// Where a line meets the ellipsoid, in its frame: the point nearest to `close`, or `None` if it passes by.
    pub fn intersection(&self, line: &Line, close: Vector3, to_body: &StaticTransform) -> Option<Vector3> {
        let change = change(to_body);
        let (origin, direction) = change.map_or((line.origin, line.direction), |c| (c.position(line.origin), c.rotation.apply(line.direction)));
        let line = Line::along(origin, direction);
        let (Vector3 { x, y, z }, Vector3 { x: dx, y: dy, z: dz }) = (line.origin, line.direction);
        let g = 1.0 - self.flattening;
        let (e2, g2) = (self.flattening * (2.0 - self.flattening), g * g);
        // the abscissas k solve a k^2 - 2 b k + c = 0
        let a = 1.0 - e2 * (dx * dx + dy * dy);
        let b = -(g2 * (x * dx + y * dy) + z * dz);
        let c = g2 * (x * x + y * y - self.radius * self.radius) + z * z;
        let ac = a * c;
        if b * b < ac { return None; }
        let s = (b * b - ac).sqrt();
        let first = if b < 0.0 { (b - s) / a } else { c / (b + s) };
        let second = c / (a * first);
        let wanted = line.abscissa(change.map_or(close, |c| c.position(close)));
        Some(line.at(if (first - wanted).abs() < (second - wanted).abs() { first } else { second }))
    }

    /// Geodetic coordinates of a point that lies on the ellipsoid.
    pub fn on_surface(&self, p: Vector3) -> Geodetic {
        let g = 1.0 - self.flattening;
        Geodetic::normalized(atan2(p.z, g * g * (p.x * p.x + p.y * p.y).sqrt()), atan2(p.y, p.x), 0.0)
    }

    /// The point of the ellipsoid closest to a point, in the frame of the latter.
    pub fn project(&self, p: Vector3, to_body: &StaticTransform) -> Vector3 {
        let change = change(to_body);
        let p = change.map_or(p, |c| c.position(p));
        let r = hypot(p.x, p.y);
        let meridian = self.meridian(p, r);
        let ground = meridian.to_space(meridian.project([r, p.z]));
        change.map_or(ground, |c| c.inverse().position(ground))
    }

    /// The same for a moving point, given by position, velocity and acceleration. Not numbers at the center.
    pub fn project_moving(&self, state: [Vector3; 3], to_body: &FullTransform) -> [Vector3; 3] {
        // no change of frame, which would turn some minus zeros into zeros
        let same = *to_body == FullTransform::IDENTITY;
        let state = if same { state } else { to_body.apply(state) };
        let p = state[0];
        let meridian = self.meridian(p, hypot(p.x, p.y));
        let [ground, v, a] = meridian.project_moving(state);
        // the second principal section, across the meridian
        let u = meridian.u;
        let (r, z) = (linear_combination([ground.x, ground.y], [u.x, u.y]), ground.z);
        let zenith = Vector3::combine([r * meridian.b / meridian.a, z * meridian.a / meridian.b], [u, Vector3::PLUS_K]).normalize();
        let north = zenith.cross(Vector3::new(-u.y, u.x, 0.0));
        let Ok(Some(across)) = Triaxial::from(*self).plane_section(ground, north) else { return [Vector3::new(f64::NAN, f64::NAN, f64::NAN); 3] };
        let [_, v2, a2] = across.project_moving(state);
        let ground = [ground, v + v2, a + a2];
        if same { ground } else { to_body.inverse().apply(ground) }
    }

    /// The lowest point of the segment between two points in the frame of the ellipsoid. An error if the search fails.
    pub fn lowest_between(&self, from: Vector3, to: Vector3) -> Result<Geodetic, Error> {
        let delta = to - from;
        let at = |k: f64| self.geodetic(Vector3::combine([1.0 - k, k], [from, to]));
        let climb = |p: &Geodetic| delta.dot(p.zenith());
        let first = at(0.0);
        if climb(&first) >= 0.0 { return Ok(first); }
        let last = at(1.0);
        if climb(&last) <= 0.0 { return Ok(last); }
        solve(|k| climb(&at(k)), 0.0, 1.0, 1e-14, 1000).map(at).ok_or_else(|| not_between([0.0, 1.0], climb(&first), climb(&last)))
    }

    /// The point of a line at an altitude, on the same side as `close`, in the frame of the line. An error if the line never gets there.
    pub fn at_altitude(&self, line: &Line, altitude: f64, close: Vector3, to_body: &StaticTransform) -> Result<Vector3, Error> {
        let r = altitude + self.radius;
        let delta = r * r - line.origin.norm_sq();
        if delta < 0.0 { return Err(Error::new(Orekit::LineNeverCrossesAltitude, [altitude.into()])); }
        let mut k = delta.sqrt().copysign(line.abscissa(close));
        let change = change(to_body);
        let direction = change.map_or(line.direction, |c| c.rotation.apply(line.direction));
        for _ in 0..100 {
            let p = line.at(k);
            let ground = self.geodetic(change.map_or(p, |c| c.position(p)));
            let missing = altitude - ground.altitude;
            if missing.abs() <= 1.0e-6 { return Ok(p); }
            k += missing / ground.zenith().dot(direction);
        }
        Err(Hipparchus::ConvergenceFailed.into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const STILL: StaticTransform = StaticTransform::IDENTITY;

    #[test]
    fn sight_ground_and_limb_fit_together() {
        let earth = Ellipsoid::WGS84;
        let satellite = Vector3::new(5e6, 4e6, 3.5e6);
        let ground = earth.project(satellite, &STILL);
        let g = earth.geodetic(ground);
        assert!(g.altitude.abs() < 1e-8);
        let hit = earth.intersection(&Line::through(satellite, ground).unwrap(), satellite, &STILL).unwrap();
        assert!((hit - ground).norm() < 1e-7);
        // the limb is where the line of sight is horizontal
        let limb = Triaxial::from(earth).limb(satellite, Vector3::new(0.0, 0.0, 1e8)).unwrap();
        assert!((satellite - limb).normalize().dot(earth.geodetic(limb).zenith()).abs() < 1e-14);
        assert!(earth.intersection(&Line::through(satellite, limb.scale(1.0001)).unwrap(), satellite, &STILL).is_none());
        let high = earth.at_altitude(&Line::through(ground, satellite).unwrap(), 1e5, satellite, &STILL).unwrap();
        assert!((earth.geodetic(high).altitude - 1e5).abs() < 1e-6);
    }

    #[test]
    fn a_ground_point_moves_with_its_satellite() {
        let earth = Ellipsoid::WGS84;
        let state = [Vector3::new(5e6, 4e6, 3.5e6), Vector3::new(-3e3, 5e3, 4e3), Vector3::new(-5.0, -4.0, -3.0)];
        let at = |t: f64| earth.project(Vector3::combine([1.0, t, t * t / 2.0], state), &STILL);
        let [p, v, a] = earth.project_moving(state, &FullTransform::IDENTITY);
        assert!((p - at(0.0)).norm() < 1e-8);
        assert!(((at(1.0) - at(-1.0)).scale(0.5) - v).norm() < 1e-2);
        assert!((at(1.0) + at(-1.0) - p.scale(2.0) - a).norm() < 1e-2);
    }
}
