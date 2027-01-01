//! See [`crate::analytical::EcksteinHechler`].
use crate::orbits::not_closed;
use crate::analytical::too_eccentric;
use crate::errors::{Error, Orekit};
use super::moving::Moving;
use super::{mean_elements, normalized, Circular, Equinoctial, State, Timely, Varying};
use crate::analytical::{Search, Zonal};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::Triple;
use crate::orbits::smooth::Settling;
use crate::orbits::Anomaly;
use std::f64::consts::PI;
use std::ops::Mul;

impl<T: Varying> Mul<T> for Timely<T> { type Output = Self; #[inline(always)] fn mul(self, b: T) -> Self { Self(self.0 * b) } }

/// What the elements need of a number: with its time derivative, or without it, as long as only the values are of interest.
trait Flow<T: Varying>: Timed + Mul<T, Output = Self> {
    fn new(v: T, d: T) -> Self;
    fn now(self) -> T;
    fn shift(self, b: T) -> Self;
}

impl<T: Varying> Flow<T> for Moving<T> {
    fn new(v: T, d: T) -> Self { Self { v, d } }
    fn now(self) -> T { self.v }
    fn shift(self, b: T) -> Self { Moving::shift(self, b) }
}

impl<T: Varying> Flow<T> for Timely<T> {
    fn new(v: T, _: T) -> Self { Self(v) }
    fn now(self) -> T { self.0 }
    fn shift(self, b: T) -> Self { Self(self.0 + b) }
}

/// The names are those of the model for plain numbers.
pub struct Model<T: Varying> {
    mean: Circular<T>,
    mean_latitude: T,
    n: T,
    perigee_rate: T,
    node_rate: T,
    latitude_rate: T,
    eps1: T,
    eps2: T,
    kh: T,
    kl: T,
    a: [T; 9],
    ex: [T; 5],
    ey: [T; 5],
    node: [T; 5],
    i: [T; 5],
    latitude: [T; 5],
}

/// Of an inclination and the square of its sine: the theory does not hold close to the equator nor to the critical inclination.
pub(crate) fn allowed(i: f64, s2: f64) -> Result<(), Error> {
    if s2 < 1.0e-10 { return Err(Error::new(Orekit::AlmostEquatorialOrbit, [i.to_degrees().into()])); }
    if (s2 - 4.0 / 5.0).abs() < 1.0e-3 { return Err(Error::new(Orekit::AlmostCriticallyInclinedOrbit, [i.to_degrees().into()])); }
    Ok(())
}

impl<T: Varying> Model<T> {
    /// The model whose osculating state at the start is this one.
    pub fn from_osculating(start: State<T>, mu: f64, field: &Zonal, search: Search) -> Result<Self, Error> {
        let orbit = Circular::from_state(start, mu)?;
        let mean = mean_elements("Eckstein-Hechler", orbit, orbit.equinoctial()?, field.radius, search, 1.0, |mean| Self::elements_for(*mean, field), Circular::from_equinoctial)?;
        Self::from_mean(mean, field, true)
    }

    /// Osculating elements at the date of these mean ones.
    pub fn elements_for(mean: Circular<T>, field: &Zonal) -> Result<Equinoctial<T>, Error> {
        let found = Self::from_mean(mean, field, false)?.at_start();
        if found.ex.value() * found.ex.value() + found.ey.value() * found.ey.value() >= 1.0 { return Err(not_closed("FieldCircularOrbit")); }
        found.equinoctial()
    }

    /// Without what `moves` the orbit, it holds at the start only.
    pub fn from_mean(mean: Circular<T>, field: &Zonal, moves: bool) -> Result<Self, Error> {
        let one = T::ONE;
        let Circular { a, ex, ey, i, .. } = mean;
        let q = T::from(field.radius) / a;
        let mut ql = q;
        let [g2, g3, g4, g5, g6] = field.c.map(|c| { ql = ql * q; ql * c });
        let (s1, c1) = i.sin_cos();
        let s2 = s1 * s1;
        let s4 = s2 * s2;
        let s6 = s2 * s4;
        allowed(i.value(), s2.value())?;
        let e = (ex.square() + ey.square()).sqrt().value();
        if e > 0.1 { return Err(too_eccentric(e)); }
        let poly = |x: T, f: f64, c: f64| (x * f).plus(c);

        let rdpom = g2 * -0.75 * poly(s2, -5.0, 4.0);
        let q = s1 * 3.0 / (rdpom * 8.0);
        let eps2 = q * g3 * poly(s2, -5.0, 4.0) - q * g5 * (s2 * -35.0 + s4 * 26.25).plus(10.0);
        let rdl = (g2 * -1.50 * poly(s2, -4.0, 3.0)).plus(1.0);
        let secular = || {
            let rdpomp = g4 * 7.5 * (poly(s2, -31.0 / 8.0, 1.0) + s4 * (49.0 / 16.0))
                - g6 * 13.125 * (one - s2 * 8.0 + s4 * (129.0 / 8.0) - s6 * (297.0 / 32.0));
            let q = T::from(3.0) / (rdpom * 32.0);
            let eps1 = q * g4 * s2 * poly(s2, -35.0, 30.0) - q * 175.0 * g6 * s2 * (s2 * -3.0 + s4 * 2.0625).plus(1.0);
            let node_rate = c1 * (g2 * 1.50 - g2 * 2.25 * g2 * poly(s2, -19.0 / 6.0, 2.5) + g4 * 0.9375 * poly(s2, 7.0, -4.0)
                + g6 * 3.28125 * (poly(s2, -9.0, 2.0) + s4 * 8.25));
            let latitude_rate = rdl + g2 * 2.25 * (g2 * (poly(s2, -263.0 / 12.0, 9.0) + s4 * (341.0 / 24.0)))
                + g4 * (15.0 / 16.0) * (poly(s2, -31.0, 8.0) + s4 * 24.5)
                + g6 * (105.0 / 32.0) * (poly(s2, 25.0, -10.0 / 3.0) - s4 * 48.75 + s6 * 27.5);
            ((T::from(field.mu) / a).sqrt() / a, eps1, [rdpom + rdpomp, node_rate, latitude_rate])
        };
        let (n, eps1, [perigee_rate, node_rate, latitude_rate]) = if moves { secular() } else { (T::ZERO, T::ZERO, [T::ZERO; 3]) };

        // periodic terms
        let qq = g2 / rdl * -1.5;
        let qa = g2 * 0.75 * g2 * s2;
        let qb = g4 * 0.25 * s2;
        let qc = g6 * (105.0 / 16.0) * s2;
        let qd = g3 * -0.75 * s1;
        let qe = g5 * 3.75 * s1;
        let kh = T::from(0.375) / rdpom;
        let (third, fourth) = (qq * (7.0 / 12.0) * s2, qq * (17.0 / 8.0) * s2);
        let q = -(c1 * qq);
        let p = qq * 0.5 * s1 * c1;
        Ok(Self {
            mean, mean_latitude: mean.angle(Anomaly::Mean)?,
            n, perigee_rate, node_rate, latitude_rate, eps1, eps2, kh, kl: kh / s1,
            a: [
                qq * poly(s2, -3.5, 2.0),
                qq * poly(s2, -2.5, 2.0),
                qd * poly(s2, -5.0, 4.0) + qe * (s4 * 2.625 + s2 * -3.5).plus(1.0),
                qq * s2 + qa * 7.0 * poly(s2, -3.0, 2.0) + qb * poly(s2, -17.5, 15.0) + qc * (poly(s2, 3.0, -1.0) - s4 * (33.0 / 16.0)),
                qq * 3.5 * s2,
                qd * (5.0 / 3.0) * s2 + qe * (7.0 / 6.0) * s2 * poly(s2, -1.125, 1.0),
                qa * s2 + qb * 4.375 * s2 + qc * 0.75 * (s4 * 1.1 - s2),
                qe * (21.0 / 80.0) * s4,
                qc * (-11.0 / 80.0) * s4,
            ],
            ex: [qq * poly(s2, -1.25, 1.0), qq * 0.5 * poly(s2, -5.0, 3.0), qq * poly(s2, -1.5, 2.0), third, fourth],
            ey: [qq * poly(s2, -1.75, 1.0), qq * poly(s2, -3.0, 1.0), qq * poly(s2, 2.0, -1.5), third, fourth],
            node: [q * 3.5, q * -2.5, q * -0.5, q * (7.0 / 6.0),
                g3 * c1 * poly(s2, -15.0, 4.0) - g5 * 2.5 * c1 * (poly(s2, -42.0, 4.0) + s4 * 52.5)],
            i: [p, -p, p, p * (7.0 / 3.0), -g3 * c1 * poly(s2, -5.0, 4.0) + g5 * 2.5 * c1 * (poly(s2, -14.0, 4.0) + s4 * 10.5)],
            latitude: [qq * poly(s2, -77.0 / 8.0, 7.0), qq * poly(s2, 55.0 / 8.0, -7.50), qq * poly(s2, 1.25, -0.5), qq * poly(s2, 77.0 / 24.0, -7.0 / 6.0),
                g3 * (poly(s2, 53.0, -4.0) + s4 * -57.5) + g5 * 2.5 * (poly(s2, -96.0, 4.0) + (s4 * 269.5 - s6 * 183.75))],
        })
    }

    /// Osculating elements at the start.
    pub fn at_start(&self) -> Circular<T> {
        let [a, ex, ey, i, node, latitude] = self.elements::<Timely<T>>(0.0).map(Flow::now);
        Circular { a, ex, ey, i, node, latitude, kind: Anomaly::Mean }
    }

    /// Osculating a, ex, ey, i, node and mean latitude argument `dt` seconds after the start.
    fn elements<X: Flow<T>>(&self, dt: f64) -> [X; 6] {
        let Self { ref mean, n, eps1, eps2, .. } = *self;
        let one = T::ONE;
        let turn = X::new(T::from(dt), one) * n;
        let (sx, cx) = (turn * self.perigee_rate).sin_cos();
        let x = cx * mean.ex + sx * (eps2 - (one - eps1) * mean.ey);
        let y = (sx * (eps1.plus(1.0) * mean.ex) + cx * (mean.ey - eps2)).shift(eps2);
        let angle = |start: T, rate: T| X::new(normalized(start + rate * turn.now(), PI), rate * n);
        let node = angle(mean.node, self.node_rate);
        let latitude = angle(self.mean_latitude, self.latitude_rate);

        let (s1, c1) = latitude.sin_cos();
        let next = |(s, c): (X, X)| (c * s1 + s * c1, c * c1 - s * s1);
        let (s2, c2) = next((s1, c1));
        let (s3, c3) = next((s2, c2));
        let (s4, c4) = next((s3, c3));
        let (s5, c5) = next((s4, c4));
        let c6 = c5 * c1 - s5 * s1;
        let (qh, ql) = (y.shift(-eps2) * self.kh, x * self.kl);
        let ([xc1, xc2, xc3, xc4], [xs1, xs2, xs3, xs4]) = ([c1, c2, c3, c4].map(|c| x * c), [s1, s2, s3, s4].map(|s| x * s));
        let ([yc1, yc2, yc3, yc4], [ys1, ys2, ys3, ys4]) = ([c1, c2, c3, c4].map(|c| y * c), [s1, s2, s3, s4].map(|s| y * s));
        let sum3 = xc3 + ys3;
        let sum = |x: [X; 5], k: [T; 5]| x[0] * k[0] + x[1] * k[1] + x[2] * k[2] + x[3] * k[3] + x[4] * k[4];

        let k = self.a;
        let a = xc1 * k[0] + ys1 * k[1] + s1 * k[2] + c2 * k[3] + sum3 * k[4] + s3 * k[5] + c4 * k[6] + s5 * k[7] + c6 * k[8];
        [
            a.shift(one) * mean.a,
            sum([c1, xc2, ys2, c3, xc4 + ys4], self.ex) + x,
            sum([s1, xs2, yc2, s3, xs4 - yc4], self.ey) + y,
            sum([ys1, xc1, c2, sum3, qh], self.i).shift(mean.i),
            sum([xs1, yc1, s2, yc3 - xs3, ql], self.node) + node,
            sum([xs1, yc1, s2, xs3 - yc3, ql], self.latitude) + latitude,
        ]
    }

    /// Position and its time derivative `dt` seconds after the start.
    pub fn state(&self, dt: f64) -> State<T> {
        let [a, ex, ey, i, node, latitude] = self.elements::<Moving<T>>(dt);
        let ((so, co), (si, ci)) = (node.sin_cos(), i.sin_cos());
        let (s, c) = eccentric_sin_cos(latitude, ex, ey);
        let (ex2, ey2, exy) = (ex * ex, ey * ey, ex * ey);
        let beta = (-(ex2 + ey2).plus(-1.0)).sqrt().plus(1.0).inverse();
        let (bx2, by2, bxy) = (beta * ex2, beta * ey2, beta * exy);
        let x = a * (bxy * s - (ex + by2.plus(-1.0) * c));
        let y = a * (bxy * c - (ey + bx2.plus(-1.0) * s));
        let p = [x * co - y * (ci * so), x * so + y * (ci * co), y * si];
        [Triple(p.map(|p| p.v)), Triple(p.map(|p| p.d))]
    }
}

/// Sine and cosine of the eccentric latitude argument.
fn eccentric_sin_cos<T: Varying>(mean: Moving<T>, ex: Moving<T>, ey: Moving<T>) -> (Moving<T>, Moving<T>) {
    let zero = Moving { v: T::ZERO, d: T::ZERO };
    let (one, mut above) = (Moving { v: T::ONE, ..zero }, zero);
    let (mut s, mut c) = mean.sin_cos();
    for _ in 0..50 {
        let f2 = ex * s - ey * c;
        let f1 = one - ex * c - ey * s;
        let f0 = above - f2;
        let f12 = f1 * 2.0;
        let shift = (f0 * f12).over(f1 * f12 - f0 * f2);
        above = above - shift;
        (s, c) = (mean + above).sin_cos();
        if !(shift.value().abs() > 1.0e-12) { break; }
    }
    (s, c)
}
