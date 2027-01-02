//! Pressure of sunlight, with the shadow of an ellipsoidal Earth.
use super::{Action, Event};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::ellipsoid::Ellipsoid;
use crate::math::gradient::{Real, Triple};
use crate::math::Vector3;

/// Sunlight on a sphere, or any satellite described by one coefficient.
#[derive(Clone, Copy, Debug)]
pub struct Sunlight {
    /// Cross section (m^2) and reflection coefficient.
    pub area: f64, pub reflection: f64,
    /// By which all pressure of light is multiplied; usually 1.
    pub factor: f64,
    /// Equatorial radius (m) and flattening of the Earth, for its shadow.
    pub radius: f64, pub flattening: f64,
}

pub(crate) const SUN_RADIUS: f64 = 6.957e8;
/// Pressure 4.56e-6 N/m^2 at the reference distance.
const REFERENCE: f64 = 4.56e-6 * 149597870000.0 * 149597870000.0;
const MARGIN: f64 = 1.0e-10;

/// Angles seen from the satellite: between the centres of the Sun and the Earth, radius of the Earth towards the
/// Sun, radius of the Sun.
pub struct Angles<T = f64> { pub separation: T, pub earth: T, pub sun: T }

impl Angles {
    /// Where nothing hides the Sun.
    pub(crate) const OPEN: Self = Self { separation: std::f64::consts::PI, earth: 0.0, sun: 0.0 };
}

impl Sunlight {
    /// Entering the umbra and the penumbra; the integration restarts at both, where the force has a corner.
    pub const EVENTS: [Event; 2] = [Event { max_check: 60.0, threshold: 1.0e-7, max_calls: 100, action: Action::ResetDerivatives }; 2];

    /// Zero when event 0 (umbra) or 1 (penumbra) occurs.
    pub(crate) fn switch<T: Real>(event: usize, a: &Angles<T>) -> T {
        let g = a.separation - a.earth;
        if event == 0 { g + a.sun + T::constant(-MARGIN) } else { g - a.sun + T::constant(MARGIN) }
    }

    /// Acceleration for positions in an inertial frame.
    pub fn acceleration(&self, p: Vector3, sun: Vector3, angles: &Angles, mass: f64) -> Vector3 {
        let [x, y, z] = Self::flux((p - sun).into(), angles).0;
        Vector3::new(x, y, z).scale(self.factor * self.area * self.reflection / mass)
    }

    /// Pressure at a position relative to the Sun, along the light.
    pub(crate) fn flux<T: Real>(from_sun: Triple<T>, angles: &Angles<T>) -> Triple<T> {
        let r2 = from_sun.norm_sq();
        from_sun.scale(lit_fraction(angles) * REFERENCE / r2 / r2.sqrt())
    }

    /// Both positions are Earth-fixed.
    pub fn angles(&self, satellite: Vector3, sun: Vector3) -> Angles { self.angles_of(satellite.into(), sun.into()) }

    pub(crate) fn angles_of<T: Real>(&self, satellite: Triple<T>, sun: Triple<T>) -> Angles<T> {
        Self::hidden(&Ellipsoid { radius: self.radius, flattening: self.flattening }, SUN_RADIUS, satellite, sun)
    }

    /// The same for any ellipsoid that may hide a body of some radius; both positions are in the frame of the ellipsoid.
    pub(crate) fn hidden<T: Real>(by: &Ellipsoid, radius: f64, satellite: Triple<T>, sun: Triple<T>) -> Angles<T> {
        let limb = Self::limb(by, satellite, sun);
        let (to_sun, to_limb) = (satellite - sun, satellite - limb);
        let radius = to_sun.norm().under(radius).asin();
        // in full light inside the Sun, but Orekit looks for the limb first: there is none from inside the ellipsoid, from a place that is no number, or if the Sun is its centre
        if radius.value().is_nan() && !limb.0[0].value().is_nan() && !satellite.norm().value().is_nan() { return Angles { separation: T::constant(std::f64::consts::PI), earth: T::ZERO, sun: T::ZERO }; }
        Angles { separation: to_sun.angle(satellite), earth: to_limb.angle(satellite), sun: radius }
    }

    /// Whether a place has no limb of the body, since it is inside.
    pub(crate) fn is_inside<T: Real>(body: &Ellipsoid, Triple([x, y, z]): Triple<T>) -> bool {
        let (a, c) = (body.radius, body.radius * (1.0 - body.flattening));
        let [x, y, z] = [x / a, y / a, z / c];
        (x * x + y * y + z * z).value() <= 1.0
    }

    /// Why Orekit finds no limb from a place: it is inside the body, or in line with its centre and what it hides. With a place that is no number it goes on.
    #[cold]
    pub(crate) fn no_limb(body: &Ellipsoid, satellite: Vector3) -> Option<Error> {
        if Self::is_inside::<f64>(body, satellite.into()) { Some(Orekit::PointInsideEllipsoid.into()) } else { (!satellite.x.is_nan()).then(|| Hipparchus::ZeroNorm.into()) }
    }
    /// The same for the body of this force.
    pub(crate) fn dark(&self, satellite: Vector3) -> Option<Error> { Self::no_limb(&Ellipsoid { radius: self.radius, flattening: self.flattening }, satellite) }

    /// Point of the Earth's limb seen by `observer` nearest to the direction of `outside`; NaN from inside the Earth.
    fn limb<T: Real>(body: &Ellipsoid, observer: Triple<T>, outside: Triple<T>) -> Triple<T> {
        if Self::is_inside(body, observer) { return Triple([T::constant(f64::NAN); 3]); }
        let (a, c) = (body.radius, body.radius * (1.0 - body.flattening));
        let scaled = |Triple([x, y, z]): Triple<T>| [x / a, y / a, z / c];
        let squares = |[x, y, z]: [T; 3]| x * x + y * y + z * z;
        // ellipse where the plane of the observer, the centre and `outside` cuts the Earth
        let normal = observer.cross(outside);
        let u = normal.orthogonal();
        let v = normal.cross(u).normalize();
        let (us, vs) = (scaled(u), scaled(v));
        let (alpha, beta) = (squares(us), squares(vs));
        let gamma = T::combine3(us, vs);
        let tan = if gamma.value().abs() < f64::MIN_POSITIVE { T::ZERO } else {
            let d = beta - alpha;
            let root = (d * d + gamma * gamma * 4.0).sqrt();
            gamma * -2.0 / if d.value() >= 0.0 { d + root } else { d - root }
        };
        let tan2 = tan * tan;
        let cos2 = (tan2 + T::ONE).inverse();
        let sin2 = tan2 * cos2;
        let cos_sin = tan * cos2;
        let cos = cos2.sqrt();
        let sin = tan * cos;
        let twice = gamma * cos_sin * 2.0;
        let l = (T::ONE / (alpha * cos2 + beta * sin2 + twice)).sqrt();
        let m = (T::ONE / (alpha * sin2 + beta * cos2 - twice)).sqrt();
        let (ex, ey, a, b) = if l.value() > m.value() { (Triple::combine([cos, sin], [u, v]), Triple::combine([-sin, cos], [u, v]), l, m) }
            else { (Triple::combine([sin, -cos], [u, v]), Triple::combine([cos, sin], [u, v]), m, l) };
        // the two tangent points, in coordinates where the ellipse is a unit circle
        let (x, y) = (observer.dot(ex) / a, observer.dot(ey) / b);
        let r2 = y * y + x * x;
        let g = T::ONE - y * y;
        let root = (r2 - T::ONE).sqrt();
        let signed = root.copysign(y);
        let (p1, p2) = if x.value() > 0.0 {
            let s = x + y.abs() * root;
            ((s / r2, (y - x * signed) / r2), (g / s, (x * y + signed) / s))
        } else {
            let s = x - y.abs() * root;
            ((g / s, (x * y - signed) / s), (s / r2, (y + x * signed) / r2))
        };
        let [t1, t2] = [p1, p2].map(|(x, y)| Triple(std::array::from_fn(|i| T::combine3([T::ONE, a * x, b * y], [T::ZERO, ex.0[i], ey.0[i]]))));
        if t1.distance(outside).value() <= t2.distance(outside).value() { t1 } else { t2 }
    }
}

/// Fraction of the Sun's disk that is visible.
pub(crate) fn lit_fraction<T: Real>(a: &Angles<T>) -> T {
    let (d, earth, sun) = (a.separation, a.earth, a.sun);
    let (dv, earth_v, sun_v) = (d.value(), earth.value(), sun.value());
    if dv - earth_v + sun_v <= MARGIN { return T::ZERO; }
    if dv - earth_v - sun_v >= -MARGIN || dv.is_nan() { return T::ONE; }
    let d2 = d * d;
    let half = (d * 2.0).inverse();
    let (sun2, earth2) = (sun * sun, earth * earth);
    let difference = earth2 - sun2;
    let (a1, a2) = ((d2 - difference) * half, (d2 + difference) * half);
    let below_one = 1.0f64.next_down();
    let clamp = |x: T| x.at_least(-below_one).at_most(below_one);
    let p1 = sun2 * clamp(a1 / sun).acos() - a1 * (sun2 - a1 * a1).at_least(f64::MIN_POSITIVE).sqrt();
    let p2 = earth2 * clamp(a2 / earth).acos() - a2 * (earth2 - a2 * a2).at_least(f64::MIN_POSITIVE).sqrt();
    T::ONE - (p1 + p2) / (sun2 * std::f64::consts::PI)
}
