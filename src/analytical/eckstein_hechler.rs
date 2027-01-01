//! Eckstein-Hechler model: zonal terms to degree 6, for nearly circular orbits away from the equator and the critical
//! inclination. Velocity is the derivative of position.
use crate::orbits::not_closed;
use crate::analytical::too_eccentric;
use crate::errors::{Error, Orekit};
use super::dual::{motion, Dual, Flow};
use super::{inclination_vector, mean_elements, true_to_eccentric, Model, Search, Zonal};
use crate::math::fast::{atan, atan2, sin_cos};
use crate::math::lanes::{Lanes, Mask};
use crate::math::second::Second;
use crate::orbits::smooth::{no_argument, Origin};
use crate::orbits::Anomaly;
use crate::time::Epoch;
use std::f64::consts::PI;

/// Circular elements: semi-major axis (m), eccentricity vector relative to the ascending node, inclination, right
/// ascension of the ascending node and latitude argument (rad).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circular { pub a: f64, pub ex: f64, pub ey: f64, pub i: f64, pub node: f64, pub latitude: f64, pub kind: Anomaly }

impl Circular {
    pub fn new([a, ex, ey, i, node, latitude]: [f64; 6], kind: Anomaly) -> Self { Self { a, ex, ey, i, node, latitude, kind } }
    pub fn elements(&self) -> [f64; 6] { [self.a, self.ex, self.ey, self.i, self.node, self.latitude] }

    fn from_equinoctial([a, ex, ey, hx, hy, l]: [f64; 6]) -> Self {
        let h = (hx * hx + hy * hy).sqrt();
        let node = atan2(hy, hx);
        let (s, c) = if h == 0.0 { sin_cos(node) } else { (hy / h, hx / h) };
        Self { a, ex: ex * c + ey * s, ey: ey * c - ex * s, i: 2.0 * atan(h), node, latitude: l - node, kind: Anomaly::True }
    }

    fn equinoctial(&self) -> Result<[f64; 6], Error> {
        let (s, c) = sin_cos(self.node);
        let [hx, hy] = inclination_vector(self.i, self.node);
        Ok([self.a, self.ex * c - self.ey * s, self.ey * c + self.ex * s, hx, hy, self.true_latitude()? + self.node])
    }

    pub(super) fn mean_latitude(&self) -> f64 {
        let eccentric = match self.kind {
            Anomaly::Mean => return self.latitude,
            Anomaly::Eccentric => self.latitude,
            Anomaly::True => true_to_eccentric(self.ex, self.ey, self.latitude),
        };
        let (s, c) = sin_cos(eccentric);
        eccentric + (self.ey * c - self.ex * s)
    }

    fn true_latitude(&self) -> Result<f64, Error> {
        let (ex, ey) = (self.ex, self.ey);
        let eccentric = match self.kind {
            Anomaly::True => return Ok(self.latitude),
            Anomaly::Eccentric => self.latitude,
            Anomaly::Mean => mean_to_eccentric(ex, ey, self.latitude)?,
        };
        let (s, c) = sin_cos(eccentric);
        Ok(eccentric + 2.0 * atan((ex * s - ey * c) / ((1.0 - ex * ex - ey * ey).sqrt() + 1.0 - ex * c - ey * s)))
    }
}

/// Kepler's equation for latitude arguments.
fn mean_to_eccentric(ex: f64, ey: f64, mean: f64) -> Result<f64, Error> {
    let (mut x, mut above) = (mean, 0.0);
    for _ in 0..50 {
        let (s, c) = sin_cos(x);
        let f2 = ex * s - ey * c;
        let f1 = 1.0 - ex * c - ey * s;
        let f0 = above - f2;
        let f12 = 2.0 * f1;
        let shift = f0 * f12 / (f1 * f12 - f0 * f2);
        above -= shift;
        x = mean + above;
        if shift.abs() <= 1.0e-11 { return Ok(x); }
    }
    Err(no_argument(Origin::Latitude))
}

#[derive(Clone, Copy, Debug)]
pub struct EcksteinHechler {
    start: Epoch,
    mean: Circular,
    mean_latitude: f64,
    /// Mean motion, then the rates of perigee, node and latitude argument relative to it.
    n: f64,
    perigee_rate: f64,
    node_rate: f64,
    latitude_rate: f64,
    eps1: f64,
    eps2: f64,
    kh: f64,
    kl: f64,
    // factors of the periodic terms of each element
    a: [f64; 9],
    ex: [f64; 5],
    ey: [f64; 5],
    node: [f64; 5],
    i: [f64; 5],
    latitude: [f64; 5],
}

fn closed(c: &Circular) -> Result<(), Error> { if c.ex * c.ex + c.ey * c.ey >= 1.0 { Err(not_closed("CircularOrbit")) } else { Ok(()) } }

impl EcksteinHechler {
    pub const SEARCH: Search = Search { tolerance: 1.0e-11, limit: 100 };

    /// The model with these mean elements at `start`.
    pub fn from_mean(start: Epoch, mean: Circular, field: &Zonal) -> Result<Self, Error> {
        closed(&mean)?;
        Self::with(start, mean, field)
    }

    /// The same for elements that come from another orbit, which Orekit takes without a look at whether they belong to an ellipse.
    pub(crate) fn with(start: Epoch, mean: Circular, field: &Zonal) -> Result<Self, Error> {
        let e2 = mean.ex * mean.ex + mean.ey * mean.ey;
        let [c20, c30, c40, c50, c60] = field.c;
        let q = field.radius / mean.a;
        let mut ql = q * q;
        let g2 = c20 * ql;
        ql *= q;
        let g3 = c30 * ql;
        ql *= q;
        let g4 = c40 * ql;
        ql *= q;
        let g5 = c50 * ql;
        ql *= q;
        let g6 = c60 * ql;

        let (s1, c1) = sin_cos(mean.i);
        let s2 = s1 * s1;
        let s4 = s2 * s2;
        let s6 = s2 * s4;
        if s2 < 1.0e-10 { return Err(Error::new(Orekit::AlmostEquatorialOrbit, [mean.i.to_degrees().into()])); }
        if (s2 - 4.0 / 5.0).abs() < 1.0e-3 { return Err(Error::new(Orekit::AlmostCriticallyInclinedOrbit, [mean.i.to_degrees().into()])); }
        if e2.sqrt() > 0.1 { return Err(too_eccentric(e2.sqrt())); }

        // secular terms
        let rdpom = -0.75 * g2 * (4.0 - 5.0 * s2);
        let rdpomp = 7.5 * g4 * (1.0 - 31.0 / 8.0 * s2 + 49.0 / 16.0 * s4) - 13.125 * g6 * (1.0 - 8.0 * s2 + 129.0 / 8.0 * s4 - 297.0 / 32.0 * s6);
        let q = 3.0 / (32.0 * rdpom);
        let eps1 = q * g4 * s2 * (30.0 - 35.0 * s2) - 175.0 * q * g6 * s2 * (1.0 - 3.0 * s2 + 2.0625 * s4);
        let q = 3.0 * s1 / (8.0 * rdpom);
        let eps2 = q * g3 * (4.0 - 5.0 * s2) - q * g5 * (10.0 - 35.0 * s2 + 26.25 * s4);
        let node_rate = c1 * (1.50 * g2 - 2.25 * g2 * g2 * (2.5 - 19.0 / 6.0 * s2) + 0.9375 * g4 * (7.0 * s2 - 4.0)
            + 3.28125 * g6 * (2.0 - 9.0 * s2 + 8.25 * s4));
        let rdl = 1.0 - 1.50 * g2 * (3.0 - 4.0 * s2);
        let latitude_rate = rdl + 2.25 * g2 * g2 * (9.0 - 263.0 / 12.0 * s2 + 341.0 / 24.0 * s4)
            + 15.0 / 16.0 * g4 * (8.0 - 31.0 * s2 + 24.5 * s4) + 105.0 / 32.0 * g6 * (-10.0 / 3.0 + 25.0 * s2 - 48.75 * s4 + 27.5 * s6);

        // periodic terms
        let qq = -1.5 * g2 / rdl;
        let qa = 0.75 * g2 * g2 * s2;
        let qb = 0.25 * g4 * s2;
        let qc = 105.0 / 16.0 * g6 * s2;
        let qd = -0.75 * g3 * s1;
        let qe = 3.75 * g5 * s1;
        let kh = 0.375 / rdpom;
        let q = -qq * c1;
        let p = 0.5 * qq * s1 * c1;
        let (third, fourth) = (qq * 7.0 / 12.0 * s2, qq * 17.0 / 8.0 * s2);
        Ok(Self {
            start, mean, mean_latitude: mean.mean_latitude(),
            n: (field.mu / mean.a).sqrt() / mean.a,
            perigee_rate: rdpom + rdpomp,
            node_rate, latitude_rate, eps1, eps2, kh, kl: kh / s1,
            a: [
                qq * (2.0 - 3.5 * s2),
                qq * (2.0 - 2.5 * s2),
                qd * (4.0 - 5.0 * s2) + qe * (2.625 * s4 - 3.5 * s2 + 1.0),
                qq * s2 + qa * 7.0 * (2.0 - 3.0 * s2) + qb * (15.0 - 17.5 * s2) + qc * (3.0 * s2 - 1.0 - 33.0 / 16.0 * s4),
                qq * 3.5 * s2,
                qd * 5.0 / 3.0 * s2 + qe * 7.0 / 6.0 * s2 * (1.0 - 1.125 * s2),
                qa * s2 + qb * 4.375 * s2 + qc * 0.75 * (1.1 * s4 - s2),
                qe * 21.0 / 80.0 * s4,
                qc * -11.0 / 80.0 * s4,
            ],
            ex: [qq * (1.0 - 1.25 * s2), qq * 0.5 * (3.0 - 5.0 * s2), qq * (2.0 - 1.5 * s2), third, fourth],
            ey: [qq * (1.0 - 1.75 * s2), qq * (1.0 - 3.0 * s2), qq * (2.0 * s2 - 1.5), third, fourth],
            node: [3.5 * q, -2.5 * q, -0.5 * q, 7.0 / 6.0 * q,
                g3 * c1 * (4.0 - 15.0 * s2) - 2.5 * g5 * c1 * (4.0 - 42.0 * s2 + 52.5 * s4)],
            i: [p, -p, p, p * 7.0 / 3.0, -g3 * c1 * (4.0 - 5.0 * s2) + 2.5 * g5 * c1 * (4.0 - 14.0 * s2 + 10.5 * s4)],
            latitude: [qq * (7.0 - 77.0 / 8.0 * s2), qq * (55.0 / 8.0 * s2 - 7.50), qq * (1.25 * s2 - 0.5), qq * (77.0 / 24.0 * s2 - 7.0 / 6.0),
                g3 * (53.0 * s2 - 4.0 - 57.5 * s4) + 2.5 * g5 * (4.0 - 96.0 * s2 + 269.5 * s4 - 183.75 * s6)],
        })
    }

    /// The model whose osculating elements at `start` are these.
    pub fn from_osculating(start: Epoch, orbit: Circular, field: &Zonal, search: Search) -> Result<Self, Error> {
        closed(&orbit)?;
        Self::of(start, orbit, field, search)
    }

    /// The same for elements that come from another orbit, see [`Self::with`].
    pub(crate) fn of(start: Epoch, orbit: Circular, field: &Zonal, search: Search) -> Result<Self, Error> {
        Self::with(start, Self::mean_of(start, orbit, orbit.equinoctial()?, field, search)?, field)
    }

    /// Mean elements for an osculating orbit, given as it is and as equinoctial elements with the true longitude argument.
    pub(super) fn mean_of(start: Epoch, orbit: Circular, target: [f64; 6], field: &Zonal, search: Search) -> Result<Circular, Error> {
        let theory = |mean| {
            let c = Self::with(start, mean, field)?.osculating(0.0);
            closed(&c)?;
            c.equinoctial()
        };
        mean_elements("Eckstein-Hechler", orbit, target, field.radius, search, theory, |x| Ok(Circular::from_equinoctial(x)))
    }

    /// Mean elements at the start.
    pub fn mean(&self) -> Circular { self.mean }

    /// Osculating elements `dt` seconds after the start.
    pub fn osculating(&self, dt: f64) -> Circular { Circular::new(self.elements::<Dual<1>, 1>(Lanes([dt])).map(|x| x.v.0[0]), Anomaly::Mean) }

    /// Osculating a, ex, ey, i, node and mean latitude argument.
    #[inline(always)]
    fn elements<T: Flow<W>, const W: usize>(&self, dt: Lanes<W>) -> [T; 6] {
        let Self { mean, n, eps1, eps2, .. } = *self;
        let turn = T::new(dt * n, n);
        let (sx, cx) = (turn * self.perigee_rate).sin_cos();
        let exm = cx * mean.ex + sx * (eps2 - (1.0 - eps1) * mean.ey);
        let eym = sx * ((1.0 + eps1) * mean.ex) + cx * (mean.ey - eps2) + eps2;
        let angle = |start: f64, rate: f64| T::new((start + rate * turn.value()).normalize_angle(PI), rate * n);
        let node = angle(mean.node, self.node_rate);
        let latitude = angle(self.mean_latitude, self.latitude_rate);

        let (s1, c1) = latitude.sin_cos();
        let next = |(s, c): (T, T)| (c * s1 + s * c1, c * c1 - s * s1);
        let (s2, c2) = next((s1, c1));
        let (s3, c3) = next((s2, c2));
        let (s4, c4) = next((s3, c3));
        let (s5, c5) = next((s4, c4));
        let c6 = c5 * c1 - s5 * s1;
        let (qh, ql) = ((eym - eps2) * self.kh, exm * self.kl);
        let (xc1, xs1, yc1, ys1) = (exm * c1, exm * s1, eym * c1, eym * s1);
        let (xc2, xs2, yc2, ys2) = (exm * c2, exm * s2, eym * c2, eym * s2);
        let (xc3, xs3, yc3, ys3) = (exm * c3, exm * s3, eym * c3, eym * s3);
        let (xc4, xs4, yc4, ys4) = (exm * c4, exm * s4, eym * c4, eym * s4);
        let sum3 = xc3 + ys3;
        let sum = |x: [T; 5], k: [f64; 5]| x[0] * k[0] + x[1] * k[1] + x[2] * k[2] + x[3] * k[3] + x[4] * k[4];

        let k = self.a;
        let a = xc1 * k[0] + ys1 * k[1] + s1 * k[2] + c2 * k[3] + sum3 * k[4] + s3 * k[5] + c4 * k[6] + s5 * k[7] + c6 * k[8];
        [
            (a + 1.0) * mean.a,
            sum([c1, xc2, ys2, c3, xc4 + ys4], self.ex) + exm,
            sum([s1, xs2, yc2, s3, xs4 - yc4], self.ey) + eym,
            sum([ys1, xc1, c2, sum3, qh], self.i) + mean.i,
            sum([xs1, yc1, s2, yc3 - xs3, ql], self.node) + node,
            sum([xs1, yc1, s2, xs3 - yc3, ql], self.latitude) + latitude,
        ]
    }

    #[inline(always)]
    fn position<T: Flow<W>, const W: usize>(&self, dt: Lanes<W>) -> [T; 3] {
        let [a, ex, ey, i, node, latitude]: [T; 6] = self.elements(dt);
        let ((so, co), (si, ci)) = (node.sin_cos(), i.sin_cos());
        let (s, c) = eccentric_sin_cos(latitude, ex, ey);
        let (ex2, ey2, exy) = (ex.square(), ey.square(), ex * ey);
        let beta = ((-(ex2 + ey2 - 1.0)).sqrt() + 1.0).reciprocal();
        let (bx2, by2, bxy) = (beta * ex2, beta * ey2, beta * exy);
        let x = a * (bxy * s - (ex + (by2 - 1.0) * c));
        let y = a * (bxy * c - (ey + (bx2 - 1.0) * s));
        [x * co - y * (ci * so), x * so + y * (ci * co), y * si]
    }

    /// Position, velocity and acceleration some seconds after the start; NaN where the model leaves its range.
    pub(crate) fn motion(&self, dt: f64) -> crate::attitude::State { motion(self.position::<Second, 1>(Lanes([dt]))) }
}

impl Model for EcksteinHechler {
    fn start(&self) -> Epoch { self.start }

    #[inline(always)]
    fn states<const W: usize>(&self, dt: Lanes<W>) -> [[f64; 6]; W] {
        let p: [Dual<W>; 3] = self.position(dt);
        std::array::from_fn(|i| [p[0].v.0[i], p[1].v.0[i], p[2].v.0[i], p[0].d.0[i], p[1].d.0[i], p[2].d.0[i]])
    }
}

/// Sine and cosine of the eccentric latitude argument.
#[inline(always)]
fn eccentric_sin_cos<T: Flow<W>, const W: usize>(mean: T, ex: T, ey: T) -> (T, T) {
    let mut above = T::constant(0.0);
    let (mut s, mut c) = mean.sin_cos();
    let mut running = Mask::<W>::all_set();
    for _ in 0..50 {
        let f2 = ex * s - ey * c;
        let f1 = T::constant(1.0) - ex * c - ey * s;
        let f0 = above - f2;
        let f12 = f1 * 2.0;
        let shift = f0 * f12 / (f1 * f12 - f0 * f2);
        above = above - shift;
        let (s_next, c_next) = (mean + above).sin_cos();
        // finished dates keep their result while others go on
        (s, c) = (T::pick(running, s_next, s), T::pick(running, c_next, c));
        running = running & shift.value().abs().gt(Lanes::splat(1.0e-12));
        if !running.any() { break; }
    }
    (s, c)
}
