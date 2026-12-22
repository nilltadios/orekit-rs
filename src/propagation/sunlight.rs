//! Pressure of sunlight, with the shadow of an ellipsoidal Earth.
use super::{Action, Event};
use crate::ellipsoid::Ellipsoid;
use crate::math::fast::{acos, asin};
use crate::math::vector::linear_combination;
use crate::math::Vector3;

/// Sunlight on a sphere, or any satellite described by one coefficient.
#[derive(Clone, Copy, Debug)]
pub struct Sunlight {
    /// Cross section (m^2) and reflection coefficient.
    pub area: f64, pub reflection: f64,
    /// Equatorial radius (m) and flattening of the Earth, for its shadow.
    pub radius: f64, pub flattening: f64,
}

pub(crate) const SUN_RADIUS: f64 = 6.957e8;
/// Pressure 4.56e-6 N/m^2 at the reference distance.
const REFERENCE: f64 = 4.56e-6 * 149597870000.0 * 149597870000.0;
const MARGIN: f64 = 1.0e-10;

/// Angles seen from the satellite: between the centres of the Sun and the Earth, radius of the Earth towards the
/// Sun, radius of the Sun.
pub struct Angles { pub separation: f64, pub earth: f64, pub sun: f64 }

impl Sunlight {
    /// Entering the umbra and the penumbra; the integration restarts at both, where the force has a corner.
    pub const EVENTS: [Event; 2] = [Event { max_check: 60.0, threshold: 1.0e-7, max_calls: 100, action: Action::ResetDerivatives }; 2];

    /// Zero when event 0 (umbra) or 1 (penumbra) occurs.
    pub fn switch(event: usize, a: &Angles) -> f64 {
        if event == 0 { a.separation - a.earth + a.sun + -MARGIN } else { a.separation - a.earth - a.sun + MARGIN }
    }

    /// Acceleration for positions in an inertial frame.
    pub fn acceleration(&self, p: Vector3, sun: Vector3, angles: &Angles, mass: f64) -> Vector3 {
        let from_sun = p - sun;
        let r2 = from_sun.norm_sq();
        let pressure = lit_fraction(angles) * REFERENCE / r2;
        from_sun.scale(pressure / r2.sqrt()).scale(1.0 * self.area * self.reflection / mass)
    }

    /// Both positions are Earth-fixed.
    pub fn angles(&self, satellite: Vector3, sun: Vector3) -> Angles {
        Self::hidden(&Ellipsoid { radius: self.radius, flattening: self.flattening }, SUN_RADIUS, satellite, sun)
    }

    /// The same for any ellipsoid that may hide a body of some radius; both positions are in the frame of the ellipsoid.
    pub(crate) fn hidden(by: &Ellipsoid, radius: f64, satellite: Vector3, sun: Vector3) -> Angles {
        let limb = Self::limb(by, satellite, sun);
        let (to_sun, to_limb) = (satellite - sun, satellite - limb);
        let radius = asin(radius / to_sun.norm());
        if radius.is_nan() { return Angles { separation: std::f64::consts::PI, earth: 0.0, sun: 0.0 }; }
        Angles { separation: to_sun.angle(satellite), earth: to_limb.angle(satellite), sun: radius }
    }

    /// Point of the Earth's limb seen by `observer` nearest to the direction of `outside`; NaN from inside the Earth.
    fn limb(body: &Ellipsoid, observer: Vector3, outside: Vector3) -> Vector3 {
        let (a, c) = (body.radius, body.radius * (1.0 - body.flattening));
        let scaled = |p: Vector3| Vector3::new(p.x / a, p.y / a, p.z / c);
        let s = scaled(observer);
        if s.x * s.x + s.y * s.y + s.z * s.z <= 1.0 { return Vector3::new(f64::NAN, f64::NAN, f64::NAN); }
        // ellipse where the plane of the observer, the centre and `outside` cuts the Earth
        let normal = observer.cross(outside);
        let u = normal.orthogonal();
        let v = normal.cross(u).normalize();
        let (us, vs) = (scaled(u), scaled(v));
        let alpha = us.x * us.x + us.y * us.y + us.z * us.z;
        let beta = vs.x * vs.x + vs.y * vs.y + vs.z * vs.z;
        let gamma = linear_combination([us.x, us.y, us.z], [vs.x, vs.y, vs.z]);
        let tan = if gamma.abs() < f64::MIN_POSITIVE { 0.0 } else {
            let d = beta - alpha;
            let root = (d * d + 4.0 * gamma * gamma).sqrt();
            -2.0 * gamma / if d >= 0.0 { d + root } else { d - root }
        };
        let tan2 = tan * tan;
        let cos2 = 1.0 / (1.0 + tan2);
        let sin2 = tan2 * cos2;
        let cos_sin = tan * cos2;
        let cos = cos2.sqrt();
        let sin = tan * cos;
        let twice = 2.0 * gamma * cos_sin;
        let l = (1.0 / (alpha * cos2 + beta * sin2 + twice)).sqrt();
        let m = (1.0 / (alpha * sin2 + beta * cos2 - twice)).sqrt();
        let (ex, ey, a, b) = if l > m { (Vector3::combine([cos, sin], [u, v]), Vector3::combine([-sin, cos], [u, v]), l, m) }
            else { (Vector3::combine([sin, -cos], [u, v]), Vector3::combine([cos, sin], [u, v]), m, l) };
        // the two tangent points, in coordinates where the ellipse is a unit circle
        let (x, y) = (observer.dot(ex) / a, observer.dot(ey) / b);
        let r2 = y * y + x * x;
        let g = 1.0 - y * y;
        let root = (r2 - 1.0).sqrt();
        let signed = root.copysign(y);
        let (p1, p2) = if x > 0.0 {
            let s = x + y.abs() * root;
            ((s / r2, (y - x * signed) / r2), (g / s, (x * y + signed) / s))
        } else {
            let s = x - y.abs() * root;
            ((g / s, (x * y - signed) / s), (s / r2, (y + x * signed) / r2))
        };
        let [t1, t2] = [p1, p2].map(|(x, y)| Vector3::combine([1.0, a * x, b * y], [Vector3::ZERO, ex, ey]));
        if t1.distance(outside) <= t2.distance(outside) { t1 } else { t2 }
    }
}

/// Fraction of the Sun's disk that is visible.
fn lit_fraction(a: &Angles) -> f64 {
    let (d, earth, sun) = (a.separation, a.earth, a.sun);
    if d - earth + sun <= MARGIN { return 0.0; }
    if d - earth - sun >= -MARGIN || d.is_nan() { return 1.0; }
    let d2 = d * d;
    let half = 1.0 / (2.0 * d);
    let (sun2, earth2) = (sun * sun, earth * earth);
    let difference = earth2 - sun2;
    let (a1, a2) = ((d2 - difference) * half, (d2 + difference) * half);
    let below_one = 1.0f64.next_down();
    let clamp = |x: f64| below_one.min((-below_one).max(x));
    let p1 = sun2 * acos(clamp(a1 / sun)) - a1 * f64::MIN_POSITIVE.max(sun2 - a1 * a1).sqrt();
    let p2 = earth2 * acos(clamp(a2 / earth)) - a2 * f64::MIN_POSITIVE.max(earth2 - a2 * a2).sqrt();
    1.0 - (p1 + p2) / (std::f64::consts::PI * sun2)
}
