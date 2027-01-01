//! Circular elements, regular for circular orbits that are not equatorial.
use super::{argument, orbit::is_fall, mean_motion, Anomaly, Elements, Equinoctial, Keplerian, Partials, Response};
use crate::frames::dual::Dual;
use crate::math::fast::{atan, atan2, sin_cos, tan};
use crate::math::Vector3;
use std::f64::consts::PI;

/// Semi-major axis (m), eccentricity vector (ex, ey) from the ascending node, inclination, right ascension of the
/// ascending node and latitude argument (rad), for elliptic orbits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circular { pub a: f64, pub ex: f64, pub ey: f64, pub i: f64, pub node: f64, pub latitude: f64, pub kind: Anomaly }

impl Circular {
    /// Converts a latitude argument.
    pub fn convert(from: Anomaly, x: f64, ex: f64, ey: f64, to: Anomaly) -> f64 {
        argument::convert(from, x, ex, ey, to, |x, ex_sin, ey_cos| x + (ey_cos - ex_sin))
    }

    /// The equinoctial elements without their longitude argument. NaN for retrograde equatorial orbits, as in Orekit.
    pub(super) fn equinoctial(&self, (s, c): (f64, f64)) -> Equinoctial {
        let Self { a, ex, ey, i, .. } = *self;
        let t = if (i - PI).abs() < 1.0e-10 { f64::NAN } else { tan(i / 2.0) };
        Equinoctial { a, ex: ex * c - ey * s, ey: ey * c + ex * s, hx: c * t, hy: s * t, longitude: f64::NAN, kind: Anomaly::Eccentric }
    }

    /// The same orbit from equinoctial elements with the true longitude argument, given its inclination.
    pub(crate) fn from_equinoctial(q: &Equinoctial, i: f64, kind: Anomaly) -> Self {
        let h = (q.hx * q.hx + q.hy * q.hy).sqrt();
        let node = atan2(q.hy, q.hx);
        let (s, c) = if h == 0.0 { sin_cos(node) } else { (q.hy / h, q.hx / h) };
        let (ex, ey) = (q.ex * c + q.ey * s, q.ey * c - q.ex * s);
        let latitude = Self::convert(Anomaly::True, q.longitude - node, ex, ey, kind);
        Self { a: q.a, ex, ey, i, node, latitude, kind }
    }

    /// The same orbit from Keplerian elements, rounded as in Orekit.
    pub fn from_keplerian(k: &Keplerian, kind: Anomaly) -> Self { Self::from_equinoctial(&Equinoctial::from_keplerian(k, Anomaly::True), k.i, kind) }

    /// Partial derivatives with the mean latitude argument; those for the position are zero unless `BOTH`.
    #[inline(always)]
    fn mean_partials<const BOTH: bool>(&self, mu: f64, p: Vector3, vel: Vector3, (sr, cr): (f64, f64)) -> Partials {
        let Self { a, ex, ey, .. } = *self;
        let pv = p.dot(vel);
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        let k = 1.0 / (mu * a).sqrt();
        let (a_r, a_r2) = (a / r, a / r2);
        let e2 = ex * ex + ey * ey;
        let epsilon = (1.0 - e2).sqrt();
        let beta = 1.0 / (1.0 + epsilon);
        let (e_cos, e_sin) = (1.0 - r / a, pv * k);
        let (si, ci) = sin_cos(self.i);
        let m = 1.0 / p.cross(vel).norm();
        let msq = m * m;
        // position (u, v) in the orbital plane, from the ascending node
        let u = p.x * cr + p.y * sr;
        let cv = -p.x * sr + p.y * cr;
        let v = cv * ci + p.z * si;
        let (cof1, cof2) = (a_r2 * (e_cos - e2), a_r2 * epsilon * e_sin);
        let cle = u / a + ex - e_sin * beta * ey;
        let sle = v / a + ey + e_sin * beta * ex;
        let m1 = beta * e_cos;
        let m2 = 1.0 - m1 * e_cos;
        let m3 = (u * ey - v * ex) + e_sin * beta * (u * ex + v * ey);
        let m4 = -sle + cle * e_sin * beta;
        let m5 = cle + sle * e_sin * beta;
        // terms of p and vel in the position in the orbital plane and in the latitude argument, for either half
        let cross = -2.0 * a_r2 * e_sin * k;
        let c1 = [[a_r2 * (2.0 * e_sin * e_sin + 1.0 - e_cos) / r2, cross], [cross, 2.0 / mu]];
        let cross = a_r2 * (1.0 - e2 - e_sin * e_sin) * k / epsilon;
        let c2 = [[a_r2 * e_sin * (e_sin * e_sin - (1.0 - e2)) / (r2 * epsilon), cross], [cross, e_sin / (mu * epsilon)]];
        let cross = (m1 * m2 / epsilon - 1.0) * k;
        let c3 = [[(2.0 * m3 / r + a_r * e_sin + m1 * e_sin * (1.0 + m1 - (1.0 + a_r) * m2) / epsilon) / r2, cross],
            [cross, (2.0 * m3 + e_sin * a + m1 * e_sin * r * (e_cos * beta * 2.0 - a_r * m2) / epsilon) / mu]];
        let half_rows = |position: bool, da: Vector3| {
            let (x, dn) = if position { (vel, Vector3::combine([vel.norm_sq(), -pv], [p, vel])) } else { (-p, Vector3::combine([r2, -pv], [vel, p])) };
            // unit momentum
            let dwx = Vector3::combine([m, -msq * sr * si], [Vector3::new(0.0, x.z, -x.y), dn]);
            let dwy = Vector3::combine([m, msq * cr * si], [Vector3::new(-x.z, 0.0, x.x), dn]);
            let dwz = Vector3::combine([m, -msq * ci], [Vector3::new(x.y, -x.x, 0.0), dn]);
            let di = Vector3::combine([sr * ci, -cr * ci, -si], [dwx, dwy, dwz]);
            let dnode = Vector3::combine([sr / si, cr / si], [dwy, dwx]);
            let (u1, u2) = (cv * cr / si, cv * sr / si);
            let (v1, v2) = (-u * cr * ci / si + sr * p.z, -u * sr * ci / si - cr * p.z);
            let (du, dv) = if position {
                (Vector3::combine([u1, u2, 1.0], [dwx, dwy, Vector3::new(cr, sr, 0.0)]),
                    Vector3::combine([v1, v2, cv, 1.0], [dwx, dwy, dwz, Vector3::new(-sr * ci, cr * ci, si)]))
            } else { (Vector3::combine([u1, u2], [dwx, dwy]), Vector3::combine([v1, v2, cv], [dwx, dwy, dwz])) };
            let row = usize::from(!position);
            let (dc1, dc2) = (Vector3::combine(c1[row], [p, vel]), Vector3::combine(c2[row], [p, vel]));
            let dex = Vector3::combine([u, v, cof1, cof2], [dc1, dc2, du, dv]);
            let dey = Vector3::combine([v, -u, cof1, -cof2], [dc1, dc2, dv, du]);
            let latitude = Vector3::combine([c3[row][0], c3[row][1], m4, m5, -sle / a, cle / a], [p, vel, dex, dey, du, dv]);
            [da, dex, dey, di, dnode, latitude]
        };
        Partials { position: if BOTH { half_rows(true, p.scale(2.0 * a_r * a_r2)) } else { [Vector3::ZERO; 6] }, velocity: half_rows(false, vel.scale(2.0 * (a * a) / mu)) }
    }

    /// The latitude argument from the mean one, which grows at `rate`.
    /// Orekit shifts these orbits with numbers that carry derivatives, which round differently and may iterate longer.
    fn latitude_from_mean(&self, mean: f64, rate: f64) -> f64 {
        let (ex, ey) = (self.ex, self.ey);
        if self.kind == Anomaly::Mean { return mean; }
        let mean = Dual { v: mean, d: rate };
        let (mut x, mut ahead) = (mean, Dual::constant(0.0));
        for _ in 0..50 {
            let (s, c) = x.sin_cos();
            let f2 = s * ex - c * ey;
            let f1 = c * -ex - s * ey + Dual::constant(1.0);
            let f0 = ahead - f2;
            let f12 = f1 * 2.0;
            let shift = (f0 * f12).over(f1 * f12 - f0 * f2);
            ahead = ahead - shift;
            x = mean + ahead;
            let small = |a: f64, b: f64| a.abs() <= (b * 1.0e-13).abs();
            if shift.v.abs() + shift.d.abs() <= 1.0e-11 || small(shift.v, ahead.v) && small(shift.d, ahead.d) {
                if self.kind == Anomaly::Eccentric { return x.v; }
                let (s, c) = sin_cos(x.v);
                let root = (-(ex * ex) - ey * ey + 1.0).sqrt();
                return x.v + 2.0 * atan((ex * s - ey * c) * (1.0 / (root + 1.0 - ex * c - ey * s)));
            }
        }
        f64::NAN
    }
}

impl From<&Equinoctial> for Circular {
    fn from(q: &Equinoctial) -> Self {
        let i = 2.0 * atan((q.hx * q.hx + q.hy * q.hy).sqrt());
        Self::from_equinoctial(&Equinoctial { longitude: q.angle(Anomaly::True), ..*q }, i, Anomaly::True)
    }
}

impl From<&Circular> for Equinoctial {
    fn from(c: &Circular) -> Self { Self { longitude: c.angle(Anomaly::True) + c.node, kind: Anomaly::True, ..c.equinoctial(sin_cos(c.node)) } }
}

impl Elements for Circular {
    fn new([a, ex, ey, i, node, latitude]: [f64; 6], kind: Anomaly) -> Self { Self { a, ex, ey, i, node, latitude, kind } }
    fn elements(&self) -> [f64; 6] { [self.a, self.ex, self.ey, self.i, self.node, self.latitude] }
    fn refused(&self) -> bool { self.ex * self.ex + self.ey * self.ey >= 1.0 }
    fn angle(&self, kind: Anomaly) -> f64 { Self::convert(self.kind, self.latitude, self.ex, self.ey, kind) }

    fn from_state(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Option<Self> {
        if is_fall(p, v) { return None; }
        let up = Vector3::PLUS_K;
        let r = p.norm();
        let energy = r * v.norm_sq() / mu;
        let a = r / (2.0 - energy);
        if !(a > 0.0) { return None; }
        let momentum = p.cross(v);
        let i = momentum.angle(up);
        let node = up.cross(momentum).alpha();
        let ((sr, cr), (si, ci)) = (sin_cos(node), sin_cos(i));
        let x = (p.x * cr + p.y * sr) / a;
        let y = ((p.y * cr - p.x * sr) * ci + p.z * si) / a;
        let (e_sin, e_cos) = (p.dot(v) / (mu * a).sqrt(), energy - 1.0);
        let e2 = e_cos * e_cos + e_sin * e_sin;
        let (f, g) = (e_cos - e2, (1.0 - e2).sqrt() * e_sin);
        let a_r = a / r;
        let k = a_r * a_r;
        let (ex, ey) = (k * (f * x + g * y), k * (f * y - g * x));
        let beta = 1.0 / (1.0 + (1.0 - ex * ex - ey * ey).sqrt());
        let eccentric = atan2(y + ey + e_sin * beta * ex, x + ex - e_sin * beta * ey);
        let latitude = Self::convert(Anomaly::Eccentric, eccentric, ex, ey, Anomaly::True);
        Some(Self { a, ex, ey, i, node, latitude: Self::convert(Anomaly::True, latitude, ex, ey, kind), kind })
    }

    fn from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Option<Self> {
        Some(Self::from_equinoctial(&Equinoctial::from_cartesian_orbit(p, v, mu, Anomaly::True)?, Vector3::PLUS_K.angle(p.cross(v)), kind))
    }

    fn jacobian(&self, kind: Anomaly, mu: f64, p: Vector3, v: Vector3) -> Partials {
        self.mean_partials::<true>(mu, p, v, sin_cos(self.node)).with_argument(kind, self.ex, self.ey, || sin_cos(self.angle(Anomaly::Eccentric)))
    }

    fn position_velocity(&self, mu: f64) -> (Vector3, Vector3) {
        let longitude = self.angle(Anomaly::Eccentric) + self.node;
        Equinoctial { longitude, ..self.equinoctial(sin_cos(self.node)) }.position_velocity(mu)
    }

    fn shifted(&self, mu: f64, dt: f64) -> Self {
        if dt == 0.0 { return *self; }
        let n = mean_motion(self.a, mu);
        Self { latitude: self.latitude_from_mean(self.angle(Anomaly::Mean) + n * dt, n), ..*self }
    }

    fn response(&self, mu: f64) -> Response {
        let node = sin_cos(self.node);
        let (eccentric, at, rate) = argument::locate(self.kind, self.latitude, self.ex, self.ey, (mu / self.a).sqrt() / self.a);
        let (position, velocity) = Equinoctial { longitude: eccentric + self.node, ..self.equinoctial(node) }.position_velocity(mu);
        let mut partials = self.mean_partials::<false>(mu, position, velocity, node).velocity;
        partials[5] = argument::partials(self.kind, self.ex, self.ey, at, [partials[1], partials[2], partials[5]]);
        Response { position, velocity, partials, rate }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An eccentricity of exactly one is no circle any more.
    #[test]
    fn a_parabola_is_refused() {
        let of = |ex: f64, ey: f64| Circular::new([7e6, ex, ey, 1.0, 0.0, 0.0], Anomaly::True).refused();
        assert_eq!([of(0.0, 0.5), of(0.0, 1.0), of(-1.0, 0.0), of(1.0, 1.0)], [false, true, true, true]);
    }
}
