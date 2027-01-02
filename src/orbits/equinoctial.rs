//! Equinoctial elements, regular for circular and equatorial orbits (except retrograde equatorial ones).
use super::{argument, orbit::is_fall, mean_motion, Anomaly, Elements, Keplerian, Partials, Response};
use crate::math::fast::{atan2, sin_cos, tan};
use crate::math::matrix::least_squares;
use crate::math::Vector3;
use std::f64::consts::PI;

/// Semi-major axis (m), eccentricity vector (ex, ey), inclination vector (hx, hy) and longitude argument (rad),
/// for elliptic orbits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Equinoctial { pub a: f64, pub ex: f64, pub ey: f64, pub hx: f64, pub hy: f64, pub longitude: f64, pub kind: Anomaly }

impl Equinoctial {
    /// Converts a longitude argument.
    pub fn convert(from: Anomaly, x: f64, ex: f64, ey: f64, to: Anomaly) -> f64 {
        argument::convert(from, x, ex, ey, to, |x, ex_sin, ey_cos| x - ex_sin + ey_cos)
    }

    /// The same orbit from Keplerian elements, rounded as in Orekit; not a number for retrograde equatorial orbits.
    pub fn from_keplerian(k: &Keplerian, kind: Anomaly) -> Self {
        let ((s, c), (sn, cn)) = (sin_cos(k.perigee + k.node), sin_cos(k.node));
        let t = if (k.i - PI).abs() < 1.0e-10 { f64::NAN } else { tan(0.5 * k.i) };
        let (ex, ey) = (k.e * c, k.e * s);
        let longitude = Self::convert(Anomaly::True, k.perigee + k.node + k.angle(Anomaly::True), ex, ey, kind);
        Self { a: k.a, ex, ey, hx: cn * t, hy: sn * t, longitude, kind }
    }

    /// Position and velocity where the eccentric longitude argument has this sine and cosine.
    fn place(&self, mu: f64, (s, c): (f64, f64)) -> (Vector3, Vector3) {
        let Self { a, ex, ey, hx, hy, .. } = *self;
        let (hx2, hy2) = (hx * hx, hy * hy);
        let h = 1.0 / (1.0 + hx2 + hy2);
        let u = Vector3::new((1.0 + hx2 - hy2) * h, 2.0 * hx * hy * h, -2.0 * hy * h);
        let v = Vector3::new(u.y, (1.0 - hx2 + hy2) * h, 2.0 * hx * h);
        let (exey, ex2, ey2) = (ex * ey, ex * ex, ey * ey);
        let beta = 1.0 / (1.0 + (1.0 - (ex2 + ey2)).sqrt());
        let e_cos = ex * c + ey * s;
        let x = a * ((1.0 - beta * ey2) * c + beta * exey * s - ex);
        let y = a * ((1.0 - beta * ex2) * s + beta * exey * c - ey);
        let factor = (mu / a).sqrt() / (1.0 - e_cos);
        let dx = factor * (-s + beta * ey * e_cos);
        let dy = factor * (c - beta * ex * e_cos);
        (u.scale(x) + v.scale(y), u.scale(dx) + v.scale(dy))
    }

    /// Acceleration if the elements have these rates, that of the mean longitude argument last.
    pub(crate) fn acceleration(&self, mu: f64, rates: &[f64; 6]) -> Vector3 {
        let (p, v) = self.position_velocity(mu);
        let r2 = p.norm_sq();
        let central = p.scale(-mu / (r2 * r2.sqrt()));
        let mut other = *rates;
        other[5] -= mean_motion(self.a, mu);
        if other[..5].iter().all(|r| *r == 0.0) && other[5].abs() <= 1e-15 { return central; }
        let partials = self.jacobian(Anomaly::Mean, mu, p, v).matrix();
        let mut columns: [[f64; 6]; 6] = std::array::from_fn(|j| std::array::from_fn(|i| partials[i][j]));
        let mut change = [0.0; 6];
        if !least_squares(&mut columns, &mut other, &mut change, 0.0) { return central.scale(f64::NAN); }
        central + Vector3::new(change[3], change[4], change[5])
    }

    /// Partial derivatives with the mean longitude argument.
    #[inline(always)]
    fn mean_partials(&self, mu: f64, p: Vector3, v: Vector3) -> Partials {
        let Self { a, ex, ey, hx, hy, .. } = *self;
        let sqrt_mu_a = (a * mu).sqrt();
        let epsilon = (1.0 - (ex * ex + ey * ey)).sqrt();
        let beta = 1.0 / (1.0 + epsilon);
        let (hx2, hy2, hxhy) = (hx * hx, hy * hy, hx * hy);
        // equinoctial frame
        let f = Vector3::new(1.0 - hy2 + hx2, 2.0 * hxhy, -2.0 * hy).normalize();
        let g = Vector3::new(2.0 * hxhy, 1.0 + hy2 - hx2, 2.0 * hx).normalize();
        let w = p.cross(v).normalize();
        let (x, y, dx, dy) = (p.dot(f), p.dot(g), v.dot(f), v.dot(g));
        let d = (hx * y - hy * x) / sqrt_mu_a;
        let ex_v = Vector3::combine([(2.0 * x * dy - dx * y) / mu, -y * dy / mu, -ey * d / epsilon], [g, f, w]);
        let ey_v = Vector3::combine([(2.0 * dx * y - x * dy) / mu, -x * dx / mu, ex * d / epsilon], [f, g, w]);
        let h = (1.0 + hx2 + hy2) / (2.0 * sqrt_mu_a * epsilon);
        let longitude = Vector3::combine([-2.0 / sqrt_mu_a, ex * beta, -ey * beta, d], [p, ey_v, ex_v, w]);
        let velocity = [v.scale(2.0 * (a * a) / mu), ex_v, ey_v, w.scale(h * x), w.scale(h * y), longitude];
        // the velocity, as ex and ey change at the same place
        let r2 = p.norm_sq();
        let r3 = r2.sqrt() * r2;
        let ratio = epsilon * beta;
        let c1 = a / (sqrt_mu_a * epsilon);
        let c2 = a * sqrt_mu_a * beta / r3;
        let c3 = sqrt_mu_a / (r3 * epsilon);
        let v_ex = Vector3::combine([c1 * dx * dy - c2 * ey * x - c3 * x * y, -c1 * dx * dx - c2 * ey * y + c3 * x * x], [f, g]);
        let v_ey = Vector3::combine([c1 * dy * dy + c2 * ex * x - c3 * y * y, -c1 * dx * dy + c2 * ex * y + c3 * x * y], [f, g]);
        let d1 = -a * ratio / r3;
        let d2 = (hy * dx - hx * dy) / (sqrt_mu_a * epsilon);
        let l = -ratio / sqrt_mu_a;
        let position = [p.scale(2.0 * (a * a) / r3), Vector3::combine([ex * d1, -ey * d2, epsilon / sqrt_mu_a], [p, w, v_ey]),
            Vector3::combine([ey * d1, ex * d2, -epsilon / sqrt_mu_a], [p, w, v_ex]), w.scale(-h * dx), w.scale(-h * dy),
            Vector3::combine([-1.0 / sqrt_mu_a, d2, l * ex, l * ey], [v, w, v_ex, v_ey])];
        Partials { position, velocity }
    }
}

impl Elements for Equinoctial {
    fn new([a, ex, ey, hx, hy, longitude]: [f64; 6], kind: Anomaly) -> Self { Self { a, ex, ey, hx, hy, longitude, kind } }
    fn elements(&self) -> [f64; 6] { [self.a, self.ex, self.ey, self.hx, self.hy, self.longitude] }
    fn refused(&self) -> bool { self.ex * self.ex + self.ey * self.ey >= 1.0 }
    fn angle(&self, kind: Anomaly) -> f64 { Self::convert(self.kind, self.longitude, self.ex, self.ey, kind) }

    fn from_state(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Option<Self> {
        if is_fall(p, v) { return None; }
        let r = p.norm();
        let energy = r * v.norm_sq() / mu;
        let a = r / (2.0 - energy);
        if a <= 0.0 { return None; }
        let w = p.cross(v).normalize();
        let d = 1.0 / (1.0 + w.z);
        let (c, s) = ((p.x - d * p.z * w.x) / r, (p.y - d * p.z * w.y) / r);
        let (e_sin, e_cos) = (p.dot(v) / (mu * a).sqrt(), energy - 1.0);
        let e2 = e_cos * e_cos + e_sin * e_sin;
        let (f, g) = (e_cos - e2, (1.0 - e2).sqrt() * e_sin);
        let k = Self { a, ex: a * (f * c + g * s) / r, ey: a * (f * s - g * c) / r, hx: -d * w.y, hy: d * w.x, longitude: atan2(s, c), kind: Anomaly::True };
        Some(Self { longitude: k.angle(kind), kind, ..k })
    }

    fn from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Option<Self> {
        let w = p.cross(v).normalize();
        let (hx, hy) = if w.x * w.x + w.y * w.y == 0.0 && w.z < 0.0 { (f64::NAN, f64::NAN) } else { (-w.y / (1.0 + w.z), w.x / (1.0 + w.z)) };
        Some(Self { hx, hy, ..Self::from_state(p, v, mu, kind)? })
    }

    fn jacobian(&self, kind: Anomaly, mu: f64, p: Vector3, v: Vector3) -> Partials {
        self.mean_partials(mu, p, v).with_argument(kind, self.ex, self.ey, || sin_cos(self.angle(Anomaly::Eccentric)))
    }

    fn jacobian_from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Option<Partials> {
        let k = Self::from_cartesian_orbit(p, v, mu, Anomaly::True)?;
        let (p, v) = k.position_velocity(mu);
        // Orekit refuses a motion along a straight line, whose momentum has no direction
        if p.cross(v) == Vector3::ZERO { return None; }
        Some(k.jacobian(kind, mu, p, v))
    }

    fn position_velocity(&self, mu: f64) -> (Vector3, Vector3) { self.place(mu, sin_cos(self.angle(Anomaly::Eccentric))) }

    fn shifted(&self, mu: f64, dt: f64) -> Self {
        if dt == 0.0 { return *self; }
        Self { longitude: self.angle(Anomaly::Mean) + dt * mean_motion(self.a, mu), kind: Anomaly::Mean, ..*self }
    }

    fn response(&self, mu: f64) -> Response {
        let (_, at, rate) = argument::locate(self.kind, self.longitude, self.ex, self.ey, (mu / self.a).sqrt() / self.a);
        let (position, velocity) = self.place(mu, at);
        let mut partials = self.mean_partials(mu, position, velocity).velocity;
        partials[5] = argument::partials(self.kind, self.ex, self.ey, at, [partials[1], partials[2], partials[5]]);
        Response { position, velocity, partials, rate }
    }
}
