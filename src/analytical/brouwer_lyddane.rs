//! Brouwer-Lyddane model: zonal terms to degree 5, any ellipse, and drag through Phipps' coefficient M2.
//!
//! The reference carries derivatives through this model, but position and velocity use only the values. Those still
//! round differently from plain doubles: a quotient is a product with the inverse. The rates of the elements are there for whole orbits only.
use crate::orbits::{beyond_hyperbola, negative_eccentricity, wrong_conic};
use crate::analytical::too_eccentric;
use crate::errors::Error;
use super::dual::Flow;
use super::{inclination_vector, mean_elements, true_to_eccentric, Model, Search, Zonal};
use crate::math::fast::{acos, atan, cbrt, cos, exp, powi, sin, sin_cos, TWO_PI};
use crate::frames::dual::Timed;
use crate::math::lanes::Lanes;
use crate::math::scalar::Derivative1;
use crate::math::Vector3;
use crate::orbits::smooth::anomaly;
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::Epoch;
use std::f64::consts::PI;

const MAX_ECCENTRICITY: f64 = 0.999999;

/// Elements with or without their rates.
trait Drifting<const W: usize>: Flow<W> {
    fn atan2(self, x: Self) -> Self;
    fn acos(self) -> Self;
    /// For a mean anomaly within half a turn.
    fn true_anomaly(e: Self, mean: Self) -> Self;
}

impl<const W: usize> Drifting<W> for Lanes<W> {
    #[inline(always)] fn atan2(self, x: Self) -> Self { self.atan2(x) }
    #[inline(always)] fn acos(self) -> Self { self.map(acos) }
    #[inline(always)] fn true_anomaly(e: Self, mean: Self) -> Self { true_anomaly(e, mean) }
}

impl Drifting<1> for Derivative1<f64> {
    fn atan2(self, x: Self) -> Self { Timed::atan2(self, x) }
    fn acos(self) -> Self { crate::math::gradient::Real::acos(self) }
    fn true_anomaly(e: Self, mean: Self) -> Self { anomaly(Anomaly::Mean, mean, e, Anomaly::True) }
}

/// Terms in cos 2g, sin g, cos 3g and the like, where g is the argument of perigee.
type Harmonics = [f64; 3];

#[derive(Clone, Copy, Debug)]
pub struct BrouwerLyddane {
    start: Epoch,
    mu: f64,
    mean: Keplerian,
    mean_anomaly: f64,
    m2: f64,
    /// Mean motion, then the rates of anomaly, perigee and node relative to it.
    n0: f64,
    rates: [f64; 3],
    /// Rates of a and e per unit of M2.
    drag: [f64; 2],
    /// sqrt(1 - e^2), its square, its cube, and itself + 1 / (1 + itself).
    eta: [f64; 4],
    // long-period terms
    e_long: Harmonics,
    i_long: Harmonics,
    l_cos: f64,
    h_long: Harmonics,
    z_long: Harmonics,
    // factors of the short-period terms
    sin2: f64,
    cos2: f64,
    a_short: f64,
    e_short: f64,
    e_mixed: f64,
    i_short: f64,
    l_short: f64,
    z_l: f64,
    z_short: [f64; 3],
    half_i: (f64, f64),
}

impl BrouwerLyddane {
    pub const SEARCH: Search = Search { tolerance: 1.0e-13, limit: 200 };

    /// The model with these mean elements at `start`. `m2` (rad/s^2) is 0 without drag.
    pub fn from_mean(start: Epoch, mean: Keplerian, field: &Zonal, m2: f64) -> Result<Self, Error> {
        check(&mean)?;
        let e = mean.e;
        if e >= 1.0 { return Err(too_eccentric(e)); }
        let e2 = e * e;
        let n2 = 1.0 - e2;
        let n = n2.sqrt();
        let n3 = n2 * n;
        let t8 = n + 1.0 / (1.0 + n);
        let n0 = (field.mu / mean.a).sqrt() / mean.a;

        // gamma' of degree 2 to 5
        let [c20, c30, c40, c50, _] = field.c;
        let q = field.radius / mean.a;
        let (mut ql, mut nl) = (q * q, n2 * n2);
        let y2 = -0.5 * c20 * ql / nl;
        let y22 = y2 * y2;
        (ql, nl) = (ql * q, nl * n2);
        let y3 = c30 * ql / nl;
        (ql, nl) = (ql * q, nl * n2);
        let y4 = 0.375 * c40 * ql / nl;
        (ql, nl) = (ql * q, nl * n2);
        let y5 = c50 * ql / nl;

        let (si, ci) = sin_cos(mean.i);
        let ci2 = ci * ci;
        let sin2 = 1.0 - ci2;
        let cos2 = 3.0 * ci2 - 1.0;

        // secular rates
        let l_rate = 1.5 * y2 * n * (cos2 + 0.0625 * y2 * (-15.0 + n * (16.0 + 25.0 * n)
            + ci2 * (30.0 - n * (96.0 + 90.0 * n) + ci2 * (105.0 + n * (144.0 + 25.0 * n)))))
            + 0.9375 * y4 * n * e2 * (3.0 - ci2 * (30.0 - 35.0 * ci2));
        let g_rate = 1.5 * y2 * (5.0 * ci2 - 1.0)
            + 0.09375 * y22 * (-35.0 + n * (24.0 + 25.0 * n) + ci2 * (90.0 - n * (192.0 + 126.0 * n) + ci2 * (385.0 + n * (360.0 + 45.0 * n))))
            + 0.3125 * y4 * (21.0 - 9.0 * n2 + ci2 * (-270.0 + 126.0 * n2 + ci2 * (385.0 - 189.0 * n2)));
        let h_rate = (-3.0 * y2 + 0.375 * y22 * (-5.0 + n * (12.0 + 9.0 * n) - ci2 * (35.0 + n * (36.0 + 5.0 * n)))
            + 1.25 * y4 * (5.0 - 3.0 * n2) * (3.0 - 7.0 * ci2)) * ci;
        let coef = -4.0 / (3.0 * n0 * (1.0 + l_rate));

        // long-period terms
        let (fs12, fs13, fs14) = (y3 / y2, 10.0 * y4 / (3.0 * y2), y5 / y2);
        let ct = ci2 * inverse_critical(ci);
        let ca = 1.0 - ci2 * (11.0 + 40.0 * ct);
        let cb = 1.0 - ci2 * (3.0 + 8.0 * ct);
        let cc = 1.0 - ci2 * (9.0 + 24.0 * ct);
        let cd = 1.0 - ci2 * (5.0 + 16.0 * ct);
        let ce = 1.0 - ci2 * (33.0 + 200.0 * ct);
        let cf = 1.0 - ci2 * (9.0 + 40.0 * ct);
        let p = 1.0 + ct * (8.0 + 20.0 * ct);
        let (p_2, p_4, p_10) = (1.0 + 2.0 * p, 1.0 + 4.0 * p, 1.0 + 10.0 * p);
        let e34 = 4.0 + 3.0 * e2;
        let ratio = ci / (1.0 + ci);
        let q1 = 0.125 * (y2 * ca - fs13 * cb);
        let q2 = 0.125 * e2 * ci * (y2 * p_10 - fs13 * p_2);
        let q5 = 0.25 * (fs12 + 0.3125 * e34 * fs14 * cc);
        let p2 = 0.46875 * p_2 * e * ci * si * e34 * fs14;
        let p3 = 0.15625 * e * si * fs14 * cc;
        let kf = 35.0 / 1152.0;
        let p4 = kf * e * fs14 * cd;
        let p5 = 2.0 * kf * e * e2 * ci * si * fs14 * p_4;
        let e_long = [e * n2 * q1, n2 * si * q5, -3.0 * e * n2 * si * p4];

        let (si2, ci_2) = sin_cos(0.5 * mean.i);
        let mixed = ci * (2.0 - 5.0 * ci);
        Ok(Self {
            start, mu: field.mu, mean, mean_anomaly: mean.angle(Anomaly::Mean), m2, n0,
            rates: [1.0 + l_rate, g_rate, h_rate],
            drag: [coef * mean.a, coef * e * n2],
            eta: [n, n2, n3, t8],
            e_long,
            i_long: [-e * q1 / si, -e * ci * q5, -3.0 * e2 * ci * p4],
            l_cos: e_long[1] + 3.0 * e * n2 * p3,
            h_long: [-si * q2, e * ci * q5 + si * p2, -e2 * ci * p4 - si * p5],
            z_long: [
                (n3 - 1.0) * q1 - q2 + 25.0 * e2 * ci2 * ct * ct * (y2 - 0.2 * fs13) - 0.0625 * e2 * (y2 * ce - fs13 * cf),
                e * si * (t8 + ratio) * q5 + (11.0 + 3.0 * (e2 - n3)) * p3 + (1.0 - ci) * p2,
                si * p4 * (3.0 * (n3 - 1.0) - e2 * (2.0 + ratio)) - (1.0 - ci) * p5,
            ],
            sin2, cos2,
            a_short: y2 / n2,
            e_short: 0.5 * y2,
            e_mixed: n2 * sin2,
            i_short: 0.5 * y2 * ci * si,
            l_short: 0.25 * y2 * n3,
            z_l: 1.0 / n3,
            z_short: [6.0 * (1.0 + mixed), 3.0 + mixed, 0.25 * y2],
            half_i: (si2, ci_2),
        })
    }

    /// The model whose osculating elements at `start` are these. `orbit_mu` is the attraction that goes with them,
    /// normally the one of the field.
    pub fn from_osculating(start: Epoch, orbit: Keplerian, orbit_mu: f64, field: &Zonal, m2: f64, search: Search) -> Result<Self, Error> {
        Self::from_mean(start, Self::mean_of(start, orbit, equinoctial(&orbit), orbit_mu, field, m2, search)?.0, field, m2)
    }

    /// Mean elements for an osculating orbit, given as it is and as equinoctial elements with the true longitude argument. Also gives
    /// the mean elements in the latter form, unless they are those given.
    pub(super) fn mean_of(start: Epoch, orbit: Keplerian, target: [f64; 6], orbit_mu: f64, field: &Zonal, m2: f64, search: Search) -> Result<(Keplerian, Option<[f64; 6]>), Error> {
        check(&orbit)?;
        let theory = |(mean, _)| {
            let k = Self::from_mean(start, mean, field, m2)?.osculating(0.0);
            check(&k)?;
            Ok(equinoctial(&k))
        };
        mean_elements("Brouwer-Lyddane", (orbit, None), target, field.radius, search, theory, |x| {
            let (p, v) = state(x, orbit_mu);
            Ok((Keplerian::from_state(p, v, orbit_mu, Anomaly::Eccentric)?, Some(x)))
        })
    }

    /// Mean elements at the start.
    pub fn mean(&self) -> Keplerian { self.mean }

    /// Osculating elements `dt` seconds after the start.
    pub fn osculating(&self, dt: f64) -> Keplerian {
        Keplerian::new(self.elements::<Lanes<1>, 1>(Lanes([dt])).map(|x| x.0[0]), Anomaly::Mean)
    }

    /// The same with the rates of the elements.
    pub(crate) fn drifting(&self, dt: f64) -> [[f64; 6]; 2] {
        let elements: [Derivative1<f64>; 6] = self.elements(Lanes([dt]));
        [elements.map(|x| x.v), elements.map(|x| x.d)]
    }

    /// Osculating a, e, i, argument of perigee, node and mean anomaly.
    #[inline(always)]
    fn elements<T: Drifting<W>, const W: usize>(&self, dt: Lanes<W>) -> [T; 6] {
        let Self { mean, eta: [n, n2, n3, t8], sin2, cos2, .. } = *self;
        let turn = dt * self.n0;
        let dt_m2 = dt * self.m2;
        let ap = T::new(dt_m2, self.m2) * self.drag[0] + mean.a;
        let ep = T::new(dt_m2, self.m2) * self.drag[1] + mean.e;
        let ep = ep.with(ep.value().map(|e| e.clamp(0.0, MAX_ECCENTRICITY)));
        let gp = T::new((mean.perigee + self.rates[1] * turn).normalize_angle(0.0), self.rates[1] * self.n0);
        let hp = T::new((mean.node + self.rates[2] * turn).normalize_angle(0.0), self.rates[2] * self.n0);
        let lp = T::new((self.mean_anomaly + self.rates[0] * turn + dt * dt_m2).normalize_angle(0.0), self.rates[0] * self.n0 + 2.0 * dt_m2.0[0]);

        // long-period corrections
        let (sg, cg) = gp.sin_cos();
        let (s2g, c2g) = (gp * 2.0).sin_cos();
        let (s3g, c3g) = (gp * 3.0).sin_cos();
        let sum = |[a, b, c]: Harmonics, x: T, y: T, z: T| x * a + y * b + z * c;
        let e1 = sum(self.e_long, c2g, sg, s3g);
        let mut i1 = sg * self.i_long[1] + s3g * self.i_long[2];
        // infinite or undefined for equatorial orbits, where the term is left out
        if self.i_long[0].is_finite() { i1 = i1 + c2g * self.i_long[0]; }
        let el1 = (s2g * self.e_long[0] - cg * self.l_cos - c3g * self.e_long[2]) * n;
        let h1 = sum(self.h_long, s2g, cg, c3g);
        let z1 = sum(self.z_long, s2g, cg, c3g);

        // short-period corrections
        let f = T::true_anomaly(ep, lp);
        let (sf, cf) = f.sin_cos();
        let (esf, ecf) = (ep * sf, ep * cf);
        let p1 = ecf + 1.0;
        let cube = p1 * p1 * p1;
        let g2 = gp * 2.0;
        let (s21, c21) = (g2 + f).sin_cos();
        let (s22, c22) = (g2 + f * 2.0).sin_cos();
        let (s23, c23) = (g2 + f * 3.0).sin_cos();
        let (ec21, es21, ec23, es23) = (ep * c21, ep * s21, ep * c23, ep * s23);
        let w17 = f + esf - lp;
        let w20 = cf * ((ecf + 3.0) * ecf + 3.0);
        let w21 = (s22 + es21) * 3.0 + es23;
        let w22 = p1 * (ecf + 2.0) * (1.0 / n2);
        let sin2_3 = 3.0 * sin2;
        let a2 = ap * self.a_short * ((cube - n3) * cos2 + cube * c22 * sin2_3);
        let e2 = ((w20 + ep * t8) * cos2 + (w20 + ep * c22) * sin2_3 - (ec21 * 3.0 + ec23) * self.e_mixed) * self.e_short;
        let i2 = ((c22 + ec21) * 3.0 + ec23) * self.i_short;
        let el2 = -(((w22 + 1.0) * sf * (2.0 * sin2) + (-(w22 - 1.0) * s21 + (w22 + 1.0 / 3.0) * s23) * sin2_3) * self.l_short);
        let h2 = (w21 - w17 * 6.0) * self.i_short;
        let [z17, z21, zy] = self.z_short;
        let z2 = -(ep * el2 * (t8 - 1.0) * self.z_l + (w17 * z17 - w21 * z21) * zy);

        // Lyddane's combination, regular for small eccentricity and inclination
        let (si2, ci2) = self.half_i;
        let de = ep + e1 + e2;
        let dl = el1 + el2;
        let dh = (h1 + h2) * (1.0 / (2.0 * ci2));
        let di = (i1 + i2) * (0.5 * ci2) + si2;
        let z = lp + gp + hp + z1 + z2;
        let ((sl, cl), (sh, ch)) = (lp.sin_cos(), hp.sin_cos());
        let l = (de * sl + dl * cl).atan2(de * cl - dl * sl);
        let i = (-((di * di + dh * dh) * 2.0) + 1.0).acos();
        let h = (di * sh + dh * ch).atan2(di * ch - dh * sh);
        [ap + a2, (de * de + dl * dl).sqrt(), i, z - l - h, h, l]
    }
}

impl Model for BrouwerLyddane {
    fn start(&self) -> Epoch { self.start }

    #[inline(always)]
    fn states<const W: usize>(&self, dt: Lanes<W>) -> [[f64; 6]; W] {
        let elements: [Lanes<W>; 6] = self.elements(dt);
        std::array::from_fn(|i| {
            let k = Keplerian::new(elements.map(|x| x.0[i]), Anomaly::Mean);
            if check(&k).is_err() { return [f64::NAN; 6]; }
            let (p, v) = k.position_velocity(self.mu);
            [p.x, p.y, p.z, v.x, v.y, v.z]
        })
    }
}

/// Whether these are elements of an orbit.
pub(crate) fn check(k: &Keplerian) -> Result<(), Error> {
    if k.a * (1.0 - k.e) < 0.0 { return Err(wrong_conic(k.a, k.e)); }
    if k.e < 0.0 { return Err(negative_eccentricity(k.e)); }
    if k.a <= 0.0 {
        let truth = k.angle(Anomaly::True);
        if 1.0 + k.e * cos(truth) <= 0.0 { return Err(beyond_hyperbola(truth, k.e)); }
    }
    Ok(())
}

pub(crate) fn equinoctial(k: &Keplerian) -> [f64; 6] {
    let perigee = k.perigee + k.node;
    let [hx, hy] = inclination_vector(k.i, k.node);
    [k.a, k.e * cos(perigee), k.e * sin(perigee), hx, hy, perigee + k.angle(Anomaly::True)]
}

/// Position and velocity for equinoctial elements with true longitude argument.
pub(crate) fn state([a, ex, ey, hx, hy, l]: [f64; 6], mu: f64) -> (Vector3, Vector3) {
    let (hx2, hy2) = (hx * hx, hy * hy);
    let f = 1.0 / (1.0 + hx2 + hy2);
    let u = [(1.0 + hx2 - hy2) * f, 2.0 * hx * hy * f, -2.0 * hy * f];
    let v = [u[1], (1.0 - hx2 + hy2) * f, 2.0 * hx * f];
    let (exey, ex2, ey2) = (ex * ey, ex * ex, ey * ey);
    let beta = 1.0 / (1.0 + (1.0 - (ex2 + ey2)).sqrt());
    let (s, c) = sin_cos(true_to_eccentric(ex, ey, l));
    let ecs = ex * c + ey * s;
    let x = a * ((1.0 - beta * ey2) * c + beta * exey * s - ex);
    let y = a * ((1.0 - beta * ex2) * s + beta * exey * c - ey);
    let factor = (mu / a).sqrt() / (1.0 - ecs);
    let dx = factor * (-s + beta * ey * ecs);
    let dy = factor * (c - beta * ex * ecs);
    let plane = |x: f64, y: f64| Vector3::new(x * u[0] + y * v[0], x * u[1] + y * v[1], x * u[2] + y * v[2]);
    (plane(x, y), plane(dx, dy))
}

/// Phipps' bounded replacement for 1 / (1 - 5 cos^2 i), infinite at the critical inclination.
fn inverse_critical(ci: f64) -> f64 {
    const BETA: f64 = 100.0 / 2048.0;
    let x = 1.0 - 5.0 * ci * ci;
    let x2 = x * x;
    let (mut sum, mut factorial, mut sign) = (0.0, 1.0, 1.0);
    for i in 0..=12 {
        factorial *= (i + 1) as f64;
        sum += sign * powi(BETA, i) * powi(x2, i) / factorial;
        sign = -sign;
    }
    let product = (0..=10).fold(1.0, |p, i| p * (1.0 + exp(-((1 << i) as f64) * BETA * x2)));
    BETA * x * sum * product
}

/// True anomaly for a mean anomaly within half a turn, `orbits::convert_anomaly` with the rounding of derivatives.
#[inline(always)]
fn true_anomaly<const W: usize>(e: Lanes<W>, mean: Lanes<W>) -> Lanes<W> {
    const K1: f64 = 3.0 * PI + 2.0;
    const K2: f64 = PI - 1.0;
    const K3: f64 = 6.0 * PI - 1.0;
    const A: f64 = 3.0 * K2 * K2 / K1;
    const B: f64 = K3 * K3 / (6.0 * K1);
    let m = mean - ((mean + PI) * (1.0 / TWO_PI)).map(f64::floor) * TWO_PI;
    let left = m.lt(Lanes::splat(0.0));
    let w = left.pick(m + PI, -m + PI);
    let q = w * A * (1.0 / (-w + B));
    let mut x = m + e * left.pick(q - PI - m, -q - m + PI);
    let near = m.abs().lt(Lanes::splat(1.0 / 6.0));
    if near.any() {
        let small = Lanes(std::array::from_fn(|i| {
            let m = m.0[i];
            if m.abs() < f64::MIN_POSITIVE { m } else if m.abs() < 1.0 / 6.0 { m + e.0[i] * (cbrt(m * 6.0) - m) } else { 0.0 }
        }));
        x = near.pick(small, x);
    }
    let e1 = -e + 1.0;
    // near perigee of a very eccentric orbit, E - e sin(E) loses digits
    let safe = Lanes::splat(0.1).le(e1 + x * x / 6.0);
    for _ in 0..2 {
        let (s, c) = x.sin_cos();
        let (fdd, fddd) = (e * s, e * c);
        let (mut f, mut fd) = (x - fdd - m, -fddd + 1.0);
        if !safe.all() {
            let half = (x * 0.5).sin_cos().0;
            f = safe.pick(f, Lanes(std::array::from_fn(|i| minus_e_sin(e.0[i], x.0[i]))) - m);
            fd = safe.pick(fd, e1 + e * (half * half) * 2.0);
        }
        let dee = f * fd * (1.0 / (f * fdd * 0.5 - fd * fd));
        let w = fd + dee * (fdd + dee * (fddd * (1.0 / 3.0))) * 0.5;
        let fd = fd + dee * (fdd + dee * fddd * 0.5);
        x = x - (f - dee * (fd - w)) * (1.0 / fd);
    }
    x = x + mean - m;
    let beta = e * (1.0 / ((-(e * e) + 1.0).sqrt() + 1.0));
    let (s, c) = x.sin_cos();
    x + (beta * s * (1.0 / -(beta * c - 1.0))).map(atan) * 2.0 + (mean - mean.normalize_angle(0.0))
}

/// x - e sin(x) without cancellation.
fn minus_e_sin(e: f64, x: f64) -> f64 {
    let mut sum = (-e + 1.0) * sin(x);
    let square = -(x * x);
    let (mut term, mut d, mut last) = (x, 0.0, f64::NAN);
    while !(sum == last || sum.is_nan()) {
        d += 2.0;
        term *= square * (1.0 / (d * (d + 1.0)));
        last = sum;
        sum -= term;
    }
    sum
}
