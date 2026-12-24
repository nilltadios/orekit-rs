//! See [`crate::analytical::BrouwerLyddane`].
use super::{mean_elements, normalized, number, state, Keplerian, State, Timely};
use crate::analytical::{Rejected, Search, Zonal};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{exp, powi};
use crate::math::gradient::{Gradient, Real};
use crate::orbits::smooth::{anomaly, Settling, Smooth};
use crate::orbits::Anomaly;

const MAX_ECCENTRICITY: f64 = 0.999999;

/// The names are those of the model for plain numbers.
pub struct Model<const N: usize> {
    mean: Keplerian<N>,
    mean_anomaly: Gradient<N>,
    n0: Gradient<N>,
    rates: [Gradient<N>; 3],
    drag: [Gradient<N>; 2],
    eta: [Gradient<N>; 4],
    y2: Gradient<N>,
    si: Gradient<N>,
    ci: Gradient<N>,
    sin2: Gradient<N>,
    cos2: Gradient<N>,
    e_long: [Gradient<N>; 3],
    i_long: [Gradient<N>; 3],
    l_cos: Gradient<N>,
    h_long: [Gradient<N>; 3],
    z_long: [Gradient<N>; 3],
}

impl<const N: usize> Model<N> {
    /// The model whose osculating state at the start is this one. Drag has no effect at the start.
    pub fn from_osculating(start: State<N>, mu: f64, field: &Zonal, search: Search) -> Result<Self, Rejected> {
        let orbit = Keplerian::from_state(start, mu);
        let theory = |mean: &Keplerian<N>| {
            let k = Self::from_mean(*mean, field, false)?.osculating(0.0, Gradient::ZERO);
            k.check()?;
            Ok(k.equinoctial())
        };
        let mean = mean_elements(orbit, orbit.equinoctial(), field.radius, search, theory, |x| Keplerian::from_state(state(x, mu), mu))?;
        Self::from_mean(mean, field, true)
    }

    /// Without what `moves` the orbit, it holds at the start only.
    pub fn from_mean(mean: Keplerian<N>, field: &Zonal, moves: bool) -> Result<Self, Rejected> {
        let one = Gradient::ONE;
        let (a, e) = (mean.a, mean.e);
        if e.v >= 1.0 { return Err(Rejected::TooEccentric); }
        let e2 = e.square();
        let n2 = one - e2;
        let n = n2.sqrt();
        let n3 = n2 * n;
        let t8 = n + (one + n).inverse();

        // gamma' of degree 2 to 5
        let q = (a / field.radius).inverse();
        let (mut ql, mut nl) = (q.square(), n2.square());
        let y2 = ql * (-0.5 * field.c[0]) / nl;
        let y22 = y2.square();
        let [y3, y4, y5] = [field.c[1], 0.375 * field.c[2], field.c[3]].map(|c| { (ql, nl) = (ql * q, nl * n2); ql * c / nl });

        let (si, ci) = mean.i.sin_cos();
        let ci2 = ci.square();
        let sin2 = one - ci2;
        let cos2 = ci2 * 3.0 - one;

        // secular rates
        let secular = || {
            let n0 = (number(field.mu) / a).sqrt() / a;
            let l_rate = {
                let a = (n * (n * 25.0).plus(16.0)).plus(-15.0);
                let b = (-(n * (n * 90.0).plus(96.0))).plus(30.0);
                let c = (n * (n * 25.0).plus(144.0)).plus(105.0);
                y2 * n * 1.5 * (cos2 + y2 * 0.0625 * (a + ci2 * (b + ci2 * c))) + y4 * n * e2 * 0.9375 * ((ci2 * 35.0).plus(-30.0) * ci2).plus(3.0)
            };
            let g_rate = {
                let a = ((n * 25.0).plus(24.0) * n).plus(-35.0);
                let b = (-((n * 126.0).plus(192.0) * n)).plus(90.0);
                let c = ((n * 45.0).plus(360.0) * n).plus(385.0);
                let [d, e, f] = [(-9.0, 21.0), (126.0, -270.0), (-189.0, 385.0)].map(|(f, c)| (n2 * f).plus(c));
                y2 * 1.5 * (ci2 * 5.0 - one) + y22 * 0.09375 * (a + ci2 * (b + ci2 * c)) + y4 * 0.3125 * (d + ci2 * (e + ci2 * f))
            };
            let h_rate = {
                let a = ((n * 9.0).plus(12.0) * n).plus(-5.0);
                let b = ((n * 5.0).plus(36.0) * n).plus(35.0);
                ci * (y2 * -3.0 + y22 * 0.375 * (a - ci2 * b) + y4 * 1.25 * (n2 * 3.0).plus(-5.0) * (ci2 * 7.0).plus(-3.0))
            };
            let coef = (n0 * (one + l_rate) * 3.0).inverse() * -4.0;
            (n0, [l_rate, g_rate, h_rate], [coef * a, coef * e * n2])
        };
        let (n0, rates, drag) = if moves { secular() } else { (Gradient::ZERO, [Gradient::ZERO; 3], [Gradient::ZERO; 2]) };

        // long-period terms
        let (fs12, fs13, fs14) = (y3 / y2, y4 * 10.0 / (y2 * 3.0), y5 / y2);
        let ct = ci2 * inverse_critical(ci);
        let [ca, cb, cc, cd, ce, cf] = [(40.0, 11.0), (8.0, 3.0), (24.0, 9.0), (16.0, 5.0), (200.0, 33.0), (40.0, 9.0)].map(|(f, c)| one - ci2 * (ct * f).plus(c));
        let p = one + ct * (ct * 20.0).plus(8.0);
        let [p_2, p_4, p_10] = [2.0, 4.0, 10.0].map(|f| one + p * f);
        let e34 = (e2 * 3.0).plus(4.0);
        let (ratio, rest) = (ci / (one + ci), one - ci);
        let q1 = (y2 * ca - fs13 * cb) * 0.125;
        let q2 = (y2 * p_10 - fs13 * p_2) * e2 * ci * 0.125;
        let q5 = (fs12 + e34 * fs14 * cc * 0.3125) * 0.25;
        let p2 = p_2 * e * ci * si * e34 * fs14 * 0.46875;
        let p3 = e * si * fs14 * cc * 0.15625;
        let kf = 35.0 / 1152.0;
        let p4 = e * fs14 * cd * kf;
        let p5 = e * e2 * ci * si * fs14 * p_4 * (2.0 * kf);
        let e_long = [e * n2 * q1, n2 * si * q5, e * n2 * si * p4 * -3.0];
        let less = n3 - one;
        Ok(Self {
            mean, mean_anomaly: mean.angle(Anomaly::Mean), n0,
            rates, drag,
            eta: [n, n2, n3, t8],
            y2, si, ci, sin2, cos2, e_long,
            i_long: [-(e * q1 / si), -(e * ci * q5), e2 * ci * p4 * -3.0],
            l_cos: e_long[1] + e * n2 * p3 * 3.0,
            h_long: [-(si * q2), e * ci * q5 + si * p2, -(e2 * ci * p4 + si * p5)],
            z_long: [
                q1 * less - q2 + e2 * ci2 * ct * ct * (y2 - fs13 * 0.2) * 25.0 - e2 * (y2 * ce - fs13 * cf) * 0.0625,
                e * si * (t8 + ratio) * q5 + ((e2 - n3) * 3.0).plus(11.0) * p3 + rest * p2,
                si * p4 * (less * 3.0 - e2 * ratio.plus(2.0)) - rest * p5,
            ],
        })
    }

    /// Osculating elements `dt` seconds after the start. Orekit's numbers also have time derivatives here, which position and velocity
    /// do not use; those numbers divide by multiplying with the inverse.
    pub fn osculating(&self, dt: f64, m2: Gradient<N>) -> Keplerian<N> {
        let Self { ref mean, eta: [n, n2, n3, t8], y2, si, ci, sin2, cos2, .. } = *self;
        let one = Gradient::ONE;
        let over = |x: Gradient<N>, y: Gradient<N>| x * y.inverse();
        let dt = number(dt);
        let (turn, dt_m2) = (dt * self.n0, dt * m2);
        let a = dt_m2 * self.drag[0] + mean.a;
        let e = (dt_m2 * self.drag[1] + mean.e).at_most(MAX_ECCENTRICITY).at_least(0.0);
        let g = normalized(mean.perigee + self.rates[1] * turn, 0.0);
        let h = normalized(mean.node + self.rates[2] * turn, 0.0);
        let l = normalized(self.mean_anomaly + (self.rates[0] + one) * turn + dt * dt_m2, 0.0);

        // long-period corrections
        let ((sg, cg), (s2g, c2g), (s3g, c3g)) = (g.sin_cos(), (g * 2.0).sin_cos(), (g * 3.0).sin_cos());
        let e1 = c2g * self.e_long[0] + sg * self.e_long[1] + s3g * self.e_long[2];
        let mut i1 = sg * self.i_long[1] + s3g * self.i_long[2];
        // infinite or undefined for equatorial orbits, where the term is left out
        if self.i_long[0].v.is_finite() { i1 = i1 + c2g * self.i_long[0]; }
        let l1 = (s2g * self.e_long[0] - cg * self.l_cos - c3g * self.e_long[2]) * n;
        let [h1, z1] = [self.h_long, self.z_long].map(|[a, b, c]| s2g * a + cg * b + c3g * c);

        // short-period corrections
        let f = anomaly(Anomaly::Mean, Timely(l), Timely(e), Anomaly::True).0 + (l - normalized(l, 0.0));
        let (sf, cf) = f.sin_cos();
        let (esf, ecf) = (e * sf, e * cf);
        let open = ecf.plus(1.0);
        let cube = open.square() * open;
        let g2 = g * 2.0;
        let [(s21, c21), (s22, c22), (s23, c23)] = [f, f * 2.0, f * 3.0].map(|f| (g2 + f).sin_cos());
        let (ec21, es21, ec23, es23) = (e * c21, e * s21, e * c23, e * s23);
        let w17 = f + esf - l;
        let w20 = cf * (ecf.plus(3.0) * ecf).plus(3.0);
        let w21 = (s22 + es21) * 3.0 + es23;
        let w22 = over(open * ecf.plus(2.0), n2);
        let a2 = over(a * y2, n2) * ((cube - n3) * cos2 + c22 * cube * sin2 * 3.0);
        let e2 = ((w20 + e * t8) * cos2 + (w20 + e * c22) * (sin2 * 3.0) - (ec21 * 3.0 + ec23) * (sin2 * n2)) * (y2 * 0.5);
        let i2 = ((c22 + ec21) * 3.0 + ec23) * (y2 / 2.0 * ci * si);
        let l2 = -((w22.plus(1.0) * sf * sin2 * 2.0 + (-w22.plus(-1.0) * s21 + w22.plus(1.0 / 3.0) * s23) * (sin2 * 3.0)) * (y2 / 4.0 * n3));
        let h2 = (w21 - w17 * 6.0) * y2 * ci * si * 0.5;
        let mixed = one + ci * (ci * -5.0).plus(2.0);
        let z2 = -(over(e * l2 * (t8 - one), n3) + (w17 * mixed * 6.0 - w21 * mixed.plus(2.0)) * (y2 / 4.0));

        // Lyddane's combination, regular for small eccentricity and inclination
        let (si2, ci2) = (mean.i / 2.0).sin_cos();
        let (de, dl) = (e + e1 + e2, l1 + l2);
        let dh = over(h1 + h2, ci2 * 2.0);
        let di = (i1 + i2) * ci2 * 0.5 + si2;
        let z = l + g + h + z1 + z2;
        let ((sl, cl), (sh, ch)) = (l.sin_cos(), h.sin_cos());
        let anomaly = (de * sl + dl * cl).atan2(de * cl - dl * sl);
        let i = (-((di.square() + dh.square()) * 2.0)).plus(1.0).acos();
        let node = (di * sh + dh * ch).atan2(di * ch - dh * sh);
        Keplerian { a: a + a2, e: (de.square() + dl.square()).sqrt(), i, perigee: z - anomaly - node, node, anomaly, kind: Anomaly::Mean }
    }
}

/// Phipps' bounded replacement for 1 / (1 - 5 cos^2 i).
fn inverse_critical<const N: usize>(ci: Gradient<N>) -> Gradient<N> {
    const BETA: f64 = 100.0 / 2048.0;
    let x = (ci.square() * -5.0).plus(1.0);
    let x2 = x.square();
    let (mut sum, mut factorial, mut sign) = (Gradient::ZERO, 1.0, 1.0);
    for i in 0..=12 {
        factorial *= (i + 1) as f64;
        let power = if i == 0 { Gradient::ONE } else { let p = powi(x2.v, i - 1); Smooth::compose(x2, p * x2.v, i as f64 * p) };
        sum = sum + power * powi(BETA, i) * sign / factorial;
        sign = -sign;
    }
    let xb = x2 * BETA;
    let product = (0..=10).fold(Gradient::ONE, |p, i| { let y = xb * -((1 << i) as f64); let e = exp(y.v); p * Smooth::compose(y, e, e).plus(1.0) });
    x * BETA * sum * product
}
