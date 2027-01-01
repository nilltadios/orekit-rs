//! A satellite that moves by its equinoctial elements, with derivatives.
use super::forced::Rates;
use super::partials::{number, V};
use crate::errors::Error;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::orbits::smooth::{argument, Origin, Settling};
use crate::orbits::Anomaly;
use std::array::from_fn;

/// See [`crate::orbits::Equinoctial`].
#[derive(Clone, Copy)]
pub(super) struct Ellipse<const N: usize> { pub a: Gradient<N>, pub e: [Gradient<N>; 2], pub h: [Gradient<N>; 2], pub longitude: Gradient<N>, pub kind: Anomaly, pub mu: f64,
    /// If other forces act.
    pub rates: Option<Rates<N>> }

impl<const N: usize> Ellipse<N> {
    /// Not a number for a hyperbola and for retrograde equatorial orbits.
    pub fn new(p: V<N>, v: V<N>, mu: f64) -> Self {
        let r = p.norm();
        let energy = r * v.norm_sq() / number(mu);
        let a = r / (-energy).plus(2.0);
        let [wx, wy, wz] = p.cross(v).normalize().0;
        let above = wz.plus(1.0);
        let h = if wx.v * wx.v + wy.v * wy.v == 0.0 && wz.v < 0.0 { [number(f64::NAN); 2] } else { [-wy / above, wx / above] };

        let ([x, y, z], d) = (p.0, Gradient::ONE / (Gradient::ONE + wz));
        let (c, s) = ((x - d * z * wx) / r, (y - d * z * wy) / r);
        let (e_sin, e_cos) = (p.dot(v) / (a * mu).sqrt(), energy - Gradient::ONE);
        let e2 = e_cos.square() + e_sin.square();
        let (f, g) = (e_cos - e2, (-e2).plus(1.0).sqrt() * e_sin);
        Self { a, e: [a * (f * c + g * s) / r, a * (f * s - g * c) / r], h, longitude: s.atan2(c), kind: Anomaly::True, mu, rates: None }
    }

    pub fn angle(&self, kind: Anomaly) -> Result<Gradient<N>, Error> { argument(Origin::Longitude, self.kind, self.longitude, self.e[0], self.e[1], kind) }

    /// Two-body motion.
    pub fn shifted(self, dt: Gradient<N>) -> Result<Self, Error> {
        Ok(Self { longitude: self.angle(Anomaly::Mean)? + self.mean_motion() * dt, kind: Anomaly::Mean, rates: None, ..self })
    }

    pub fn mean_motion(&self) -> Gradient<N> {
        let size = self.a.abs();
        (size.inverse() * self.mu).sqrt() / size
    }

    /// Position and velocity. An error if Kepler's equation cannot be solved.
    pub fn place(&self) -> Result<(V<N>, V<N>), Error> {
        let (one, a, [ex, ey], [hx, hy]) = (Gradient::ONE, self.a, self.e, self.h);
        let (hx2, hy2) = (hx.square(), hy.square());
        let h = one / (hx2.plus(1.0) + hy2);
        let u = [(hx2.plus(1.0) - hy2) * h, hx * hy * h * 2.0, hy * -2.0 * h];
        let v = [u[1], (hy2 - hx2).plus(1.0) * h, hx * h * 2.0];
        let (ex2, exey, ey2) = (ex.square(), ex * ey, ey.square());
        let beta = one / (one - (ex2 + ey2)).sqrt().plus(1.0);
        let (s, c) = self.angle(Anomaly::Eccentric)?.sin_cos();
        let e_cos = ex * c + ey * s;
        let x = a * ((one - beta * ey2) * c + beta * exey * s - ex);
        let y = a * ((one - beta * ex2) * s + beta * exey * c - ey);
        let factor = (number(self.mu) / a).sqrt() / (one - e_cos);
        let (dx, dy) = (factor * (-s + beta * ey * e_cos), factor * (c - beta * ex * e_cos));
        let along = |x: Gradient<N>, y: Gradient<N>| Triple(from_fn(|i| x * u[i] + y * v[i]));
        Ok((along(x, y), along(dx, dy)))
    }
}
