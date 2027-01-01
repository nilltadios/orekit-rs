//! The model of Brouwer and Lyddane with derivatives, as `FieldBrouwerLyddanePropagator`: zonal terms to degree 5, any ellipse, and drag by the coefficient M2 of Phipps.
use super::zonal::{Averaged, Theory};
use super::{Error, Orekit};
use crate::analytical::Zonal;
use crate::math::fast;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::scalar::{Derivative1, Scalar};
use crate::orbits::field::{normalize_angle, FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::FieldEpoch;

pub type BrouwerLyddane<T> = Averaged<T, Model<T>>;

/// Mean elements with all that follows from them.
#[derive(Clone, Debug)]
pub struct Model<T> {
    mean: FieldOrbit<T>, m2: T,
    /// Mean motion, then the rates of anomaly, perigee and node relative to it.
    n0: T, rates: [T; 3],
    /// Rates of a and e per unit of M2.
    drag: [T; 2],
    /// sqrt(1 - e^2), its square, its cube, and itself + 1 / (1 + itself).
    eta: [T; 4],
    // long-period terms: in cos 2g, sin g, cos 3g and the like, where g is the argument of perigee
    e_long: [T; 3], i_long: [T; 3], l_cos: T, h_long: [T; 3], z_long: [T; 3],
    // what the short-period terms need
    y2: T, si: T, ci: T, sin2: T, cos2: T,
}

/// Phipps' bounded replacement for 1 / (1 - 5 cos^2 i), infinite at the critical inclination.
fn inverse_critical<T: Scalar>(ci: T) -> T {
    const BETA: f64 = 100.0 / 2048.0;
    let x = ci.square() * -5.0 + 1.0;
    let x2 = x.square();
    let xb = x2 * BETA;
    let (mut sum, mut factorial, mut sign) = (T::ZERO, 1.0, 1.0);
    for i in 0..=12 {
        factorial *= f64::from(i + 1);
        sum = sum + Scalar::powi(x2, i) * fast::powi(BETA, i64::from(i)) * sign / factorial;
        sign = -sign;
    }
    let product = (0..=10).fold(T::ONE, |p, i| p * (T::ONE + Scalar::exp(xb * -f64::from(1 << i))));
    x * BETA * sum * product
}

impl<T: Scalar> Theory<T> for Model<T> {
    const VARIABLES: Variables = Variables::Keplerian(Anomaly::Eccentric);
    const TRIES: u32 = 200;
    const NAME: &str = "Brouwer-Lyddane";
    fn mean_variables(osculating: Variables) -> Variables { osculating }

    fn new(mean: FieldOrbit<T>, field: &Zonal, mu: T, m2: T) -> Result<Self, Error> {
        let one = T::ONE;
        let [a, e, i, ..] = mean.values;
        if e.value() >= 1.0 { return Err(Error::new(Orekit::TooLargeEccentricityForPropagationModel, [e.value().into()])); }
        let e2 = e.square();
        let n2 = one - e2;
        let n = n2.sqrt();
        let n3 = n2 * n;
        let t8 = n + (one + n).inverse();
        let n0 = (mu / a).sqrt() / a;

        // gamma' of degree 2 to 5
        let [c20, c30, c40, c50, _] = field.c;
        let q = (a / field.radius).inverse();
        let (mut ql, mut nl) = (q.square(), n2.square());
        let y2 = ql * (-0.5 * c20) / nl;
        let y22 = y2.square();
        (ql, nl) = (ql * q, nl * n2);
        let y3 = ql * c30 / nl;
        (ql, nl) = (ql * q, nl * n2);
        let y4 = ql * (0.375 * c40) / nl;
        (ql, nl) = (ql * q, nl * n2);
        let y5 = ql * c50 / nl;

        let (si, ci) = i.sin_cos();
        let ci2 = ci.square();
        let sin2 = one - ci2;
        let cos2 = ci2 * 3.0 - one;

        // secular rates
        let l21 = n * (n * 25.0 + 16.0) - 15.0 + ci2 * (-(n * (n * 90.0 + 96.0)) + 30.0 + ci2 * (n * (n * 25.0 + 144.0) + 105.0));
        let l_rate = y2 * n * 1.5 * (cos2 + y2 * 0.0625 * l21) + y4 * n * e2 * 0.9375 * ((ci2 * 35.0 - 30.0) * ci2 + 3.0);
        let g21 = (n * 25.0 + 24.0) * n + -35.0 + ci2 * (-((n * 126.0 + 192.0) * n) + 90.0 + ci2 * ((n * 45.0 + 360.0) * n + 385.0));
        let g31 = n2 * -9.0 + 21.0 + ci2 * (n2 * 126.0 + -270.0 + ci2 * (n2 * -189.0 + 385.0));
        let g_rate = y2 * 1.5 * (ci2 * 5.0 - one) + y22 * 0.09375 * g21 + y4 * 0.3125 * g31;
        let h21 = (n * 9.0 + 12.0) * n + -5.0 - ci2 * ((n * 5.0 + 36.0) * n + 35.0);
        let h_rate = ci * (y2 * -3.0 + y22 * 0.375 * h21 + y4 * 1.25 * (n2 * 3.0 - 5.0) * (ci2 * 7.0 - 3.0));
        let coef = (n0 * (one + l_rate) * 3.0).inverse() * -4.0;

        // long-period terms
        let (fs12, fs13, fs14) = (y3 / y2, y4 * 10.0 / (y2 * 3.0), y5 / y2);
        let ct = ci2 * inverse_critical(ci);
        let c = |x: f64, y: f64| one - ci2 * (ct * x + y);
        let (ca, cb, cc, cd, ce, cf) = (c(40.0, 11.0), c(8.0, 3.0), c(24.0, 9.0), c(16.0, 5.0), c(200.0, 33.0), c(40.0, 9.0));
        let p = one + ct * (ct * 20.0 + 8.0);
        let (p_2, p_4, p_10) = (one + p * 2.0, one + p * 4.0, one + p * 10.0);
        let e34 = e2 * 3.0 + 4.0;
        let ratio = ci / (one + ci);
        let rest = one - ci;
        let q1 = (y2 * ca - fs13 * cb) * 0.125;
        let q2 = (y2 * p_10 - fs13 * p_2) * e2 * ci * 0.125;
        let q5 = (fs12 + e34 * fs14 * cc * 0.3125) * 0.25;
        let p2 = p_2 * e * ci * si * e34 * fs14 * 0.46875;
        let p3 = e * si * fs14 * cc * 0.15625;
        let kf = 35.0 / 1152.0;
        let p4 = e * fs14 * cd * kf;
        let p5 = e * e2 * ci * si * fs14 * p_4 * (2.0 * kf);
        let e_long = [e * n2 * q1, n2 * si * q5, e * n2 * si * p4 * -3.0];
        Ok(Self {
            n0, rates: [l_rate, g_rate, h_rate], drag: [coef * a, coef * e * n2], eta: [n, n2, n3, t8],
            e_long,
            i_long: [-(e * q1 / si), -(e * ci * q5), e2 * ci * p4 * -3.0],
            l_cos: e_long[1] + e * n2 * p3 * 3.0,
            h_long: [-(si * q2), e * ci * q5 + si * p2, -(e2 * ci * p4 + si * p5)],
            z_long: [
                q1 * (n3 - one) - q2 + e2 * ci2 * ct * ct * (y2 - fs13 * 0.2) * 25.0 - e2 * (y2 * ce - fs13 * cf) * 0.0625,
                e * si * (t8 + ratio) * q5 + ((e2 - n3) * 3.0 + 11.0) * p3 + rest * p2,
                si * p4 * ((n3 - one) * 3.0 - e2 * (ratio + 2.0)) - rest * p5,
            ],
            y2, si, ci, sin2, cos2, mean, m2,
        })
    }

    fn osculating(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error> { self.orbit(at, mu) }

    /// The orbit has the rates of its elements.
    fn orbit(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error> {
        let elements = self.elements(at)?;
        FieldOrbit::with_rates(FieldElements { variables: Variables::Keplerian(Anomaly::Mean), values: elements.map(|x| T::whole(x.v)) }, elements.map(|x| T::whole(x.d)), *at, mu)
    }
}

impl<T: Scalar> Model<T> {
    /// Osculating a, e, i, argument of perigee, node and mean anomaly, with their rates.
    fn elements(&self, at: &FieldEpoch<T>) -> Result<[Derivative1<T::Part>; 6], Error> {
        type By<T> = Derivative1<<T as Scalar>::Part>;
        const MAX_ECCENTRICITY: f64 = 0.999999;
        let one = T::ONE;
        let [a, e, i, perigee, node, _] = self.mean.values;
        let mean_anomaly = self.mean.angle(Anomaly::Mean)?;
        let Self { n0, rates: [l_rate, g_rate, h_rate], eta: [n, n2, n3, t8], y2, si, ci, sin2, cos2, .. } = *self;
        let more = |x: By<T>, c: T| Derivative1 { v: x.v + c.part(), ..x };
        let times = |x: By<T>, c: T| x.times(c.part());
        let over = |x: By<T>, c: T| x.times(c.part().inverse());
        let dt = Derivative1::<T::Part>::variable(at.since(&self.mean.at).part());
        let turn = T::whole(times(dt, n0).v);
        let dt_m2 = times(dt, self.m2);
        let dt2_m2 = dt * dt_m2;
        let ap = more(times(dt_m2, self.drag[0]), a);
        let ep = more(times(dt_m2, self.drag[1]), e);
        let ep = if ep.v.value() >= MAX_ECCENTRICITY { By::<T>::from(MAX_ECCENTRICITY) } else if ep.v.value() <= 0.0 { By::<T>::from(0.0) } else { ep };
        let angle = |x: T, rate: T| Derivative1 { v: normalize_angle(x, T::ZERO).part(), d: rate.part() };
        let gp = angle(perigee + g_rate * turn, g_rate * n0);
        let hp = angle(node + h_rate * turn, h_rate * n0);
        let lp = angle(mean_anomaly + (l_rate + one) * turn + T::whole(dt2_m2.v), (l_rate + one) * n0 + T::whole((dt_m2 * 2.0).v));

        // long-period corrections
        let (sg, cg) = gp.sin_cos();
        let (s2g, c2g) = (gp * 2.0).sin_cos();
        let (s3g, c3g) = (gp * 3.0).sin_cos();
        let sum = |k: [T; 3], x: By<T>, y: By<T>, z: By<T>| times(x, k[0]) + times(y, k[1]) + times(z, k[2]);
        let e1 = sum(self.e_long, c2g, sg, s3g);
        let mut i1 = times(sg, self.i_long[1]) + times(s3g, self.i_long[2]);
        // infinite or undefined for equatorial orbits, where the term is left out
        if self.i_long[0].value().is_finite() { i1 = i1 + times(c2g, self.i_long[0]); }
        let el1 = times(times(s2g, self.e_long[0]) - times(cg, self.l_cos) - times(c3g, self.e_long[2]), n);
        let h1 = sum(self.h_long, s2g, cg, c3g);
        let z1 = sum(self.z_long, s2g, cg, c3g);

        // short-period corrections
        let turns = T::whole(lp.v) - normalize_angle(T::whole(lp.v), T::ZERO);
        let f = more(crate::orbits::smooth::anomaly_on(false, Anomaly::Mean, lp, ep, Anomaly::True)?, turns);
        let (sf, cf) = f.sin_cos();
        let (esf, ecf) = (ep * sf, ep * cf);
        let p1 = ecf + 1.0;
        let cube = p1.square() * p1;
        let g2 = gp * 2.0;
        let (s21, c21) = (g2 + f).sin_cos();
        let (s22, c22) = (g2 + f * 2.0).sin_cos();
        let (s23, c23) = (g2 + f * 3.0).sin_cos();
        let (ec21, es21, ec23, es23) = (ep * c21, ep * s21, ep * c23, ep * s23);
        let w17 = f + esf - lp;
        let w20 = cf * ((ecf + 3.0) * ecf + 3.0);
        let w21 = (s22 + es21) * 3.0 + es23;
        let w22 = over(p1 * (ecf + 2.0), n2);
        let (si_2, ci_2) = (i / 2.0).sin_cos();
        let less = |x: By<T>, c: T| Derivative1 { v: x.v - c.part(), ..x };
        let a2 = over(times(ap, y2), n2) * (times(less(cube, n3), cos2) + times(c22 * cube, sin2) * 3.0);
        let e2 = times(times(w20 + times(ep, t8), cos2) + times(w20 + ep * c22, sin2 * 3.0) - times(ec21 * 3.0 + ec23, sin2 * n2), y2 * 0.5);
        let i2 = times((c22 + ec21) * 3.0 + ec23, y2 / 2.0 * ci * si);
        let el2 = -times(times((w22 + 1.0) * sf, sin2) * 2.0 + times(-(w22 - 1.0) * s21 + (w22 + 1.0 / 3.0) * s23, sin2 * 3.0), y2 / 4.0 * n3);
        let h2 = times(times(times(w21 - w17 * 6.0, y2), ci), si) / 2.0;
        let ttt = one + ci * (ci * -5.0 + 2.0);
        let z2 = -(over(times(ep * el2, t8 - one), n3) + times(times(w17, ttt) * 6.0 - times(w21, ttt + 2.0), y2 / 4.0));

        // Lyddane's combination, regular for small eccentricity and inclination
        let de = ep + e1 + e2;
        let dl = el1 + el2;
        let dh = over(h1 + h2, ci_2 * 2.0);
        let di = more(times(i1 + i2, ci_2) / 2.0, si_2);
        let z = lp + gp + hp + z1 + z2;
        let ((sl, cl), (sh, ch)) = (lp.sin_cos(), hp.sin_cos());
        let l = (de * sl + dl * cl).atan2(de * cl - dl * sl);
        let i = crate::math::gradient::Real::acos(-((di.square() + dh.square()) * 2.0) + 1.0);
        let h = (di * sh + dh * ch).atan2(di * ch - dh * sh);
        Ok([ap + a2, (de.square() + dl.square()).sqrt(), i, z - l - h, h, l])
    }
}
