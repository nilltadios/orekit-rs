//! See [`crate::analytical::EcksteinHechler`].
use super::{mean_elements, normalized, number, Circular, State, Timely};
use crate::analytical::{Rejected, Search, Zonal};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::orbits::smooth::Smooth;
use crate::orbits::Anomaly;
use std::f64::consts::PI;
use std::ops::{Add, Mul, Neg, Sub};

/// A number and its time derivative, both with their other derivatives, rounded like Hipparchus' `FieldUnivariateDerivative2`.
#[derive(Clone, Copy)]
struct Moving<const N: usize> { v: Gradient<N>, d: Gradient<N> }

impl<const N: usize> Add for Moving<N> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: self.d + b.d } } }
impl<const N: usize> Sub for Moving<N> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: self.d - b.d } } }
impl<const N: usize> Neg for Moving<N> { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self { v: -self.v, d: -self.d } } }
impl<const N: usize> Mul<f64> for Moving<N> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<const N: usize> Mul<Gradient<N>> for Moving<N> { type Output = Self; #[inline(always)] fn mul(self, b: Gradient<N>) -> Self { Self { v: self.v * b, d: self.d * b } } }
impl<const N: usize> Mul for Moving<N> {
    type Output = Self;
    #[inline(always)] fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: Gradient::combine([self.d, self.v], [b.v, b.d]) } }
}

impl<const N: usize> Moving<N> {
    fn over(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        Self { v: self.v * inverse, d: Gradient::combine([self.d, -self.v], [b.v, b.d]) * (inverse * inverse) }
    }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); Self { v: s, d: self.d / (s * 2.0) } }
    fn inverse(self) -> Self { let v = self.v.inverse(); Self { v, d: -self.d * (v * v) } }
    fn plus(self, b: f64) -> Self { self.shift(number(b)) }
}

impl<const N: usize> Mul<Gradient<N>> for Timely<N> { type Output = Self; #[inline(always)] fn mul(self, b: Gradient<N>) -> Self { Self(self.0 * b) } }

/// What the elements need of a number: with its time derivative, or without it, as long as only the values are of interest.
trait Flow<const N: usize>: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Mul<Gradient<N>, Output = Self> {
    fn new(v: Gradient<N>, d: Gradient<N>) -> Self;
    fn value(self) -> Gradient<N>;
    fn sin_cos(self) -> (Self, Self);
    fn shift(self, b: Gradient<N>) -> Self;
}

impl<const N: usize> Flow<N> for Moving<N> {
    fn new(v: Gradient<N>, d: Gradient<N>) -> Self { Self { v, d } }
    fn value(self) -> Gradient<N> { self.v }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.v.sin_cos(); (Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d }) }
    fn shift(self, b: Gradient<N>) -> Self { Self { v: self.v + b, d: self.d } }
}

impl<const N: usize> Flow<N> for Timely<N> {
    fn new(v: Gradient<N>, _: Gradient<N>) -> Self { Self(v) }
    fn value(self) -> Gradient<N> { self.0 }
    fn sin_cos(self) -> (Self, Self) { Timed::sin_cos(self) }
    fn shift(self, b: Gradient<N>) -> Self { Self(self.0 + b) }
}

/// The names are those of the model for plain numbers.
pub struct Model<const N: usize> {
    mean: Circular<N>,
    mean_latitude: Gradient<N>,
    n: Gradient<N>,
    perigee_rate: Gradient<N>,
    node_rate: Gradient<N>,
    latitude_rate: Gradient<N>,
    eps1: Gradient<N>,
    eps2: Gradient<N>,
    kh: Gradient<N>,
    kl: Gradient<N>,
    a: [Gradient<N>; 9],
    ex: [Gradient<N>; 5],
    ey: [Gradient<N>; 5],
    node: [Gradient<N>; 5],
    i: [Gradient<N>; 5],
    latitude: [Gradient<N>; 5],
}

impl<const N: usize> Model<N> {
    /// The model whose osculating state at the start is this one.
    pub fn from_osculating(start: State<N>, mu: f64, field: &Zonal, search: Search) -> Result<Self, Rejected> {
        let orbit = Circular::from_state(start, mu)?;
        let theory = |mean: &Circular<N>| {
            let [a, ex, ey, i, node, latitude] = Self::from_mean(*mean, field)?.elements::<Timely<N>>(0.0).map(Flow::value);
            if ex.v * ex.v + ey.v * ey.v >= 1.0 { return Err(Rejected::NotElliptic); }
            Circular { a, ex, ey, i, node, latitude, kind: Anomaly::Mean }.equinoctial()
        };
        let mean = mean_elements(orbit, orbit.equinoctial()?, field.radius, search, theory, Circular::from_equinoctial)?;
        Self::from_mean(mean, field)
    }

    fn from_mean(mean: Circular<N>, field: &Zonal) -> Result<Self, Rejected> {
        let one = Gradient::ONE;
        let Circular { a, ex, ey, i, .. } = mean;
        let q = number(field.radius) / a;
        let mut ql = q;
        let [g2, g3, g4, g5, g6] = field.c.map(|c| { ql = ql * q; ql * c });
        let (s1, c1) = i.sin_cos();
        let s2 = s1 * s1;
        let s4 = s2 * s2;
        let s6 = s2 * s4;
        if s2.v < 1.0e-10 { return Err(Rejected::AlmostEquatorial); }
        if (s2.v - 4.0 / 5.0).abs() < 1.0e-3 { return Err(Rejected::AlmostCriticalInclination); }
        if (ex.square() + ey.square()).sqrt().v > 0.1 { return Err(Rejected::TooEccentric); }
        let poly = |x: Gradient<N>, f: f64, c: f64| (x * f).plus(c);

        // secular terms
        let rdpom = g2 * -0.75 * poly(s2, -5.0, 4.0);
        let rdpomp = g4 * 7.5 * (poly(s2, -31.0 / 8.0, 1.0) + s4 * (49.0 / 16.0))
            - g6 * 13.125 * (one - s2 * 8.0 + s4 * (129.0 / 8.0) - s6 * (297.0 / 32.0));
        let q = number(3.0) / (rdpom * 32.0);
        let eps1 = q * g4 * s2 * poly(s2, -35.0, 30.0) - q * 175.0 * g6 * s2 * (s2 * -3.0 + s4 * 2.0625).plus(1.0);
        let q = s1 * 3.0 / (rdpom * 8.0);
        let eps2 = q * g3 * poly(s2, -5.0, 4.0) - q * g5 * (s2 * -35.0 + s4 * 26.25).plus(10.0);
        let node_rate = c1 * (g2 * 1.50 - g2 * 2.25 * g2 * poly(s2, -19.0 / 6.0, 2.5) + g4 * 0.9375 * poly(s2, 7.0, -4.0)
            + g6 * 3.28125 * (poly(s2, -9.0, 2.0) + s4 * 8.25));
        let rdl = (g2 * -1.50 * poly(s2, -4.0, 3.0)).plus(1.0);
        let latitude_rate = rdl + g2 * 2.25 * (g2 * (poly(s2, -263.0 / 12.0, 9.0) + s4 * (341.0 / 24.0)))
            + g4 * (15.0 / 16.0) * (poly(s2, -31.0, 8.0) + s4 * 24.5)
            + g6 * (105.0 / 32.0) * (poly(s2, 25.0, -10.0 / 3.0) - s4 * 48.75 + s6 * 27.5);

        // periodic terms
        let qq = g2 / rdl * -1.5;
        let qa = g2 * 0.75 * g2 * s2;
        let qb = g4 * 0.25 * s2;
        let qc = g6 * (105.0 / 16.0) * s2;
        let qd = g3 * -0.75 * s1;
        let qe = g5 * 3.75 * s1;
        let kh = number(0.375) / rdpom;
        let (third, fourth) = (qq * (7.0 / 12.0) * s2, qq * (17.0 / 8.0) * s2);
        let q = -(c1 * qq);
        let p = qq * 0.5 * s1 * c1;
        Ok(Self {
            mean, mean_latitude: mean.angle(Anomaly::Mean)?,
            n: (number(field.mu) / a).sqrt() / a,
            perigee_rate: rdpom + rdpomp,
            node_rate, latitude_rate, eps1, eps2, kh, kl: kh / s1,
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

    /// Osculating a, ex, ey, i, node and mean latitude argument `dt` seconds after the start.
    fn elements<T: Flow<N>>(&self, dt: f64) -> [T; 6] {
        let Self { ref mean, n, eps1, eps2, .. } = *self;
        let one = Gradient::ONE;
        let turn = T::new(number(dt), one) * n;
        let (sx, cx) = (turn * self.perigee_rate).sin_cos();
        let x = cx * mean.ex + sx * (eps2 - (one - eps1) * mean.ey);
        let y = (sx * (eps1.plus(1.0) * mean.ex) + cx * (mean.ey - eps2)).shift(eps2);
        let angle = |start: Gradient<N>, rate: Gradient<N>| T::new(normalized(start + rate * turn.value(), PI), rate * n);
        let node = angle(mean.node, self.node_rate);
        let latitude = angle(self.mean_latitude, self.latitude_rate);

        let (s1, c1) = latitude.sin_cos();
        let next = |(s, c): (T, T)| (c * s1 + s * c1, c * c1 - s * s1);
        let (s2, c2) = next((s1, c1));
        let (s3, c3) = next((s2, c2));
        let (s4, c4) = next((s3, c3));
        let (s5, c5) = next((s4, c4));
        let c6 = c5 * c1 - s5 * s1;
        let (qh, ql) = (y.shift(-eps2) * self.kh, x * self.kl);
        let ([xc1, xc2, xc3, xc4], [xs1, xs2, xs3, xs4]) = ([c1, c2, c3, c4].map(|c| x * c), [s1, s2, s3, s4].map(|s| x * s));
        let ([yc1, yc2, yc3, yc4], [ys1, ys2, ys3, ys4]) = ([c1, c2, c3, c4].map(|c| y * c), [s1, s2, s3, s4].map(|s| y * s));
        let sum3 = xc3 + ys3;
        let sum = |x: [T; 5], k: [Gradient<N>; 5]| x[0] * k[0] + x[1] * k[1] + x[2] * k[2] + x[3] * k[3] + x[4] * k[4];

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
    pub fn state(&self, dt: f64) -> State<N> {
        let [a, ex, ey, i, node, latitude] = self.elements::<Moving<N>>(dt);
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
fn eccentric_sin_cos<const N: usize>(mean: Moving<N>, ex: Moving<N>, ey: Moving<N>) -> (Moving<N>, Moving<N>) {
    let zero = Moving { v: Gradient::ZERO, d: Gradient::ZERO };
    let (one, mut above) = (Moving { v: Gradient::ONE, ..zero }, zero);
    let (mut s, mut c) = mean.sin_cos();
    for _ in 0..50 {
        let f2 = ex * s - ey * c;
        let f1 = one - ex * c - ey * s;
        let f0 = above - f2;
        let f12 = f1 * 2.0;
        let shift = (f0 * f12).over(f1 * f12 - f0 * f2);
        above = above - shift;
        (s, c) = (mean + above).sin_cos();
        if !(shift.v.v.abs() > 1.0e-12) { break; }
    }
    (s, c)
}
