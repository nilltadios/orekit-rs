//! Mean elements by least squares, as Orekit's `LeastSquaresConverter`. The theories are evaluated with derivatives, at the date of the
//! elements alone, and Orekit rounds that differently from its theories for plain numbers.
use super::{Place, Request, Unfit};
use crate::analytical::Zonal;
use crate::dsst::{self, position_velocity, Averaged};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::levenberg_marquardt::Sample;
use crate::math::Vector3;
use crate::orbits::smooth::{anomaly, argument, Origin, Settling, Smooth};
use crate::orbits::Anomaly;
use crate::time::{Epoch, Scale, Utc};
use crate::tle::{at_epoch, MU};
use std::f64::consts::{PI, TAU};
use std::ops::{Add, Mul, Neg, Sub};

/// How mean elements become osculating ones.
#[derive(Clone, Copy)]
pub enum Theory<'a> {
    /// With the drag coefficient M2, which changes nothing at the date of the elements.
    BrouwerLyddane(Zonal),
    EcksteinHechler(Zonal),
    /// SGP4 or SDP4, in TEME and always with their attraction. A drag term would change nothing at the date of the elements.
    Sgp4(&'a Utc),
    /// With the attraction of the forces, for a satellite of this mass (kg). Drag is possible only in the Harris-Priester atmosphere. Orekit begins at the place that belongs to the equinoctial elements of the orbit.
    Dsst(dsst::Forces<'a>, f64),
}

#[derive(Clone, Copy, Debug)]
pub struct Mean {
    pub position: Vector3, pub velocity: Vector3,
    /// Root mean square of the residuals, with their weights.
    pub rms: f64,
    pub iterations: usize,
}

/// Looks for the mean orbit, as position and velocity, whose osculating one is given, until no residual changes by more than `threshold`.
pub fn mean_elements(theory: &Theory, osculating: &Place, threshold: f64, iterations: usize) -> Result<Mean, Unfit> {
    let (p, v) = (osculating.position, osculating.velocity);
    let osculating = &Place { mu: match theory { Theory::Sgp4(_) => MU, Theory::Dsst(f, _) => f.mu, _ => osculating.mu }, ..*osculating };
    if let Theory::Dsst(f, _) = theory && !f.have_derivatives(&[]) { return Err(Unfit::NoOrbit); }
    let mut averaged = None;
    let request = Request { threshold, iterations, only_positions: false };
    let model = |x: &[f64], _: &[Place]| {
        let mean = [0, 3].map(|i| Triple::variables(i, Vector3::new(x[i], x[i + 1], x[i + 2])));
        let [p, v] = theory.osculating(mean, osculating.mu, osculating.date, &mut averaged)?;
        let all = [p.0, v.0].concat();
        Some((all.iter().map(|g| g.v).collect(), (0..6).map(|j| all.iter().map(|g| g.d[j]).collect()).collect()))
    };
    let (Sample { point: x, residuals, .. }, _, iterations) = request.search(&[p.x, p.y, p.z, v.x, v.y, v.z], std::slice::from_ref(osculating), model)?;
    Ok(Mean { position: Vector3::new(x[0], x[1], x[2]), velocity: Vector3::new(x[3], x[4], x[5]), rms: super::rms(&residuals), iterations })
}

/// Osculating position and velocity of a mean orbit, each number with its derivatives with respect to the mean position and velocity after it. `None` where the theory does not hold.
pub(crate) fn with_derivatives(theory: &Theory, mean: &Place) -> Option<[[f64; 7]; 6]> {
    let [p, v] = theory.osculating([Triple::variables(0, mean.position), Triple::variables(3, mean.velocity)], mean.mu, mean.date, &mut None)?;
    let row = |g: G| std::array::from_fn(|i| if i == 0 { g.v } else { g.d[i - 1] });
    Some([p.0[0], p.0[1], p.0[2], v.0[0], v.0[1], v.0[2]].map(row))
}

type G = Gradient<6>;
/// Position and velocity.
type State = [Triple<G>; 2];

impl<'a> Theory<'a> {
    /// What DSST decides once for all evaluations is kept in `averaged`.
    fn osculating(&self, mean: State, mu: f64, date: Epoch, averaged: &mut Option<Averaged<'a>>) -> Option<State> {
        let mean = Keplerian::from_state(mean, mu)?;
        match self {
            Self::BrouwerLyddane(field) => brouwer_lyddane(&mean, field)?.state(field.mu),
            Self::EcksteinHechler(field) => eckstein_hechler(Circular::from_keplerian(&mean)?, field)?.state(field.mu),
            Self::Sgp4(utc) => {
                let Keplerian { a, e, i, perigee, node, .. } = mean;
                at_epoch([a, e, i, perigee, node, mean.angle(Anomaly::Mean)], &Scale::Utc(utc).to_date_time(date))
            }
            Self::Dsst(forces, mass) => {
                let Keplerian { a, e, i, perigee, node, .. } = mean;
                let [hx, hy] = inclination_vector(i, node)?;
                let (s, c) = (perigee + node).sin_cos();
                let longitudes = [Anomaly::Mean, Anomaly::Eccentric, Anomaly::True].map(|kind| perigee + node + mean.angle(kind));
                let elements = [a, e * c, e * s, hx, hy];
                let first = || Averaged::with(*forces, None, date, &std::array::from_fn(|i| if i < 5 { elements[i].v } else if i == 5 { longitudes[0].v } else { *mass }));
                let osculating = averaged.get_or_insert_with(first).osculating(date, elements, e, longitudes, *mass)?;
                let shape = osculating[1].v * osculating[1].v + osculating[2].v * osculating[2].v;
                (shape < 1.0).then(|| position_velocity(osculating, number(forces.mu)).into())
            }
        }
    }
}

/// The value of a number that also has a time derivative, as in Hipparchus' `FieldUnivariateDerivative1`: it divides by
/// multiplying with the inverse.
#[derive(Clone, Copy, Debug)]
struct Timely(G);

impl Add for Timely { type Output = Self; fn add(self, b: Self) -> Self { Self(self.0 + b.0) } }
impl Sub for Timely { type Output = Self; fn sub(self, b: Self) -> Self { Self(self.0 - b.0) } }
impl Neg for Timely { type Output = Self; fn neg(self) -> Self { Self(-self.0) } }
impl Mul for Timely { type Output = Self; fn mul(self, b: Self) -> Self { Self(self.0 * b.0) } }
impl Mul<f64> for Timely { type Output = Self; fn mul(self, b: f64) -> Self { Self(self.0 * b) } }

impl Number for Timely {
    const ZERO: Self = Self(G::ZERO);
    const ONE: Self = Self(G::ONE);
    fn value(self) -> f64 { self.0.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self { Self(G::combine([a.0, b.0], [x.0, y.0])) }
    fn square(self) -> Self { Self(self.0.square()) }
    fn sqrt(self) -> Self { Self(self.0.sqrt()) }
    fn inverse(self) -> Self { Self(self.0.inverse()) }
}

impl Timed for Timely {
    fn constant(v: f64) -> Self { Self(number(v)) }
    fn over(self, b: Self) -> Self { Self(self.0 * b.0.inverse()) }
    fn atan(self) -> Self { Self(self.0.atan()) }
    fn atan2(self, x: Self) -> Self { Self(self.0.atan2(x.0)) }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.0.sin_cos(); (Self(s), Self(c)) }
    fn copysign(self, sign: f64) -> Self { Self(Timed::copysign(self.0, sign)) }
    fn scalb(self, n: i32) -> Self { Self(self.0.scalb(n)) }
}

impl Smooth for Timely {
    fn compose(self, v: f64, slope: f64) -> Self { Self(Smooth::compose(self.0, v, slope)) }
    fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }
}

impl Settling for Timely {
    fn size(self) -> f64 { self.0.size() }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.0.is_small(base.0, threshold) }
}

fn number(v: f64) -> G { <G as Timed>::constant(v) }

fn normalized(x: G, center: f64) -> G { x.plus(-((x.plus(PI).plus(-center) / TAU).v.floor() * TAU)) }

/// The components of the inclination vector.
fn inclination_vector(i: G, node: G) -> Option<[G; 2]> {
    if (i.v - PI).abs() < 1.0e-10 { return None; }
    let (s, c) = node.sin_cos();
    let t = (i / 2.0).tan();
    Some([c * t, s * t])
}

/// Elements of an ellipse with an anomaly of this kind.
struct Keplerian { a: G, e: G, i: G, perigee: G, node: G, anomaly: G, kind: Anomaly }

impl Keplerian {
    fn from_state([p, v]: State, mu: f64) -> Option<Self> {
        let (mu, k) = (number(mu), Triple::from(Vector3::PLUS_K));
        let momentum = p.cross(v);
        let m2 = momentum.norm_sq();
        let i = momentum.angle(k);
        let [x, y, _] = k.cross(momentum).0;
        let node = y.atan2(x);
        let r = p.norm_sq().sqrt();
        let ratio = r * v.norm_sq() / mu;
        let a = r / (-ratio).plus(2.0);
        if a.v <= 0.0 { return None; }
        let (es, ec) = (p.dot(v) / (a * mu).sqrt(), ratio.plus(-1.0));
        let e = (es * es + ec * ec).sqrt();
        let eccentric = es.atan2(ec);
        let (s, c) = node.sin_cos();
        let line = Triple([c, s, G::ZERO]);
        let (px, py) = (p.dot(line), p.dot(momentum.cross(line)) / m2.sqrt());
        let perigee = py.atan2(px) - anomaly(Anomaly::Eccentric, eccentric, e, Anomaly::True);
        Some(Self { a, e, i, perigee, node, anomaly: eccentric, kind: Anomaly::Eccentric })
    }

    fn angle(&self, kind: Anomaly) -> G { anomaly(self.kind, self.anomaly, self.e, kind) }

    fn state(&self, mu: f64) -> Option<State> {
        let Self { a, e, i, perigee, node, .. } = *self;
        if a.v <= 0.0 || e.v > 1.0 { return None; }
        let ((sn, cn), (sp, cp), (si, ci)) = (node.sin_cos(), perigee.sin_cos(), i.sin_cos());
        let (cc, cs, sc, ss) = (cn * cp, cn * sp, sn * cp, sn * sp);
        let axes = [Triple([cc - ci * ss, sc + ci * cs, si * sp]), Triple([-(cs + ci * sc), ci * cc - ss, si * cp])];
        let width = ((-e).plus(1.0) * e.plus(1.0)).sqrt();
        let (s, c) = self.angle(Anomaly::Eccentric).sin_cos();
        let factor = (number(mu) / a).sqrt() / (-e * c).plus(1.0);
        Some([Triple::combine([a * (c - e), a * s * width], axes), Triple::combine([-s * factor, c * width * factor], axes)])
    }
}

/// Circular elements with a latitude argument of this kind.
struct Circular { a: G, ex: G, ey: G, i: G, node: G, latitude: G, kind: Anomaly }

impl Circular {
    fn from_keplerian(k: &Keplerian) -> Option<Self> {
        let [hx, hy] = inclination_vector(k.i, k.node)?;
        let h = (hx.square() + hy.square()).sqrt();
        let node = hy.atan2(hx);
        let (sn, cn) = if h.v == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };
        let perigee = k.perigee + k.node;
        let (s, c) = perigee.sin_cos();
        let (x, y) = (k.e * c, k.e * s);
        Some(Self { a: k.a, ex: x * cn + y * sn, ey: y * cn - x * sn, i: k.i, node, latitude: perigee + k.angle(Anomaly::True) - node, kind: Anomaly::True })
    }

    fn angle(&self, kind: Anomaly) -> Option<G> { argument(Origin::Latitude, self.kind, self.latitude, self.ex, self.ey, kind) }

    fn state(&self, mu: f64) -> Option<State> {
        let (sn, cn) = self.node.sin_cos();
        let (ex, ey) = (self.ex * cn - self.ey * sn, self.ey * cn + self.ex * sn);
        let [hx, hy] = inclination_vector(self.i, self.node)?;
        let (sl, cl) = (self.angle(Anomaly::Eccentric)? + self.node).sin_cos();
        let (hx2, hy2) = (hx * hx, hy * hy);
        let f = (hx2.plus(1.0) + hy2).inverse();
        let u = [(hx2.plus(1.0) - hy2) * f, hx * 2.0 * hy * f, hy * -2.0 * f];
        let v = [u[1], (hy2 - hx2).plus(1.0) * f, hx * f * 2.0];
        let (exey, ex2, ey2) = (ex * ey, ex.square(), ey.square());
        let beta = (-(ex2 + ey2)).plus(1.0).sqrt().plus(1.0).inverse();
        let ecs = ex * cl + ey * sl;
        let x = self.a * ((-beta * ey2).plus(1.0) * cl + beta * exey * sl - ex);
        let y = self.a * ((-beta * ex2).plus(1.0) * sl + beta * exey * cl - ey);
        let factor = (number(mu) / self.a).sqrt() / (-ecs).plus(1.0);
        let (dx, dy) = (factor * (beta * ey * ecs - sl), factor * (cl - beta * ex * ecs));
        let plane = |x: G, y: G| Triple(std::array::from_fn(|i| x * u[i] + y * v[i]));
        Some([plane(x, y), plane(dx, dy)])
    }
}

/// See [`crate::analytical::EcksteinHechler`].
fn eckstein_hechler(mean: Circular, field: &Zonal) -> Option<Circular> {
    let latitude = mean.angle(Anomaly::Mean)?;
    let Circular { a, ex, ey, i, node, .. } = mean;
    let q = number(field.radius) / a;
    let mut ql = q;
    let [g2, g3, g4, g5, g6] = field.c.map(|c| { ql = ql * q; ql * c });
    let (s1, c1) = i.sin_cos();
    let s2 = s1 * s1;
    let s4 = s2 * s2;
    let s6 = s2 * s4;
    if s2.v < 1.0e-10 || (s2.v - 4.0 / 5.0).abs() < 1.0e-3 || (ex.square() + ey.square()).sqrt().v > 0.1 { return None; }
    let poly = |x: G, f: f64, c: f64| (x * f).plus(c);

    let rdpom = g2 * -0.75 * poly(s2, -5.0, 4.0);
    let q = s1 * 3.0 / (rdpom * 8.0);
    let eps2 = q * g3 * poly(s2, -5.0, 4.0) - q * g5 * (s2 * -35.0 + s4 * 26.25).plus(10.0);
    let rdl = (g2 * -1.50 * poly(s2, -4.0, 3.0)).plus(1.0);
    let qq = g2 / rdl * -1.5;
    let qa = g2 * 0.75 * g2 * s2;
    let qb = g4 * 0.25 * s2;
    let qc = g6 * (105.0 / 16.0) * s2;
    let qd = g3 * -0.75 * s1;
    let qe = g5 * 3.75 * s1;
    let kh = number(0.375) / rdpom;
    let kl = kh / s1;

    // mean elements, moved around the centre that the odd zonal harmonics give
    let y = ey - eps2 + eps2;
    let x = ex;
    let (node, l) = (normalized(node, PI), normalized(latitude, PI));
    let (sl1, cl1) = l.sin_cos();
    let next = |(s, c): (G, G)| (c * sl1 + s * cl1, c * cl1 - s * sl1);
    let (sl2, cl2) = next((sl1, cl1));
    let (sl3, cl3) = next((sl2, cl2));
    let (sl4, cl4) = next((sl3, cl3));
    let (sl5, cl5) = next((sl4, cl4));
    let cl6 = cl5 * cl1 - sl5 * sl1;
    let (qh, ql) = ((y - eps2) * kh, x * kl);
    let ([xc1, xc2, xc3, xc4], [xs1, xs2, xs3, xs4]) = ([cl1, cl2, cl3, cl4].map(|c| x * c), [sl1, sl2, sl3, sl4].map(|s| x * s));
    let ([yc1, yc2, yc3, yc4], [ys1, ys2, ys3, ys4]) = ([cl1, cl2, cl3, cl4].map(|c| y * c), [sl1, sl2, sl3, sl4].map(|s| y * s));

    let da = xc1 * (qq * poly(s2, -3.5, 2.0)) + ys1 * (qq * poly(s2, -2.5, 2.0))
        + sl1 * (qd * poly(s2, -5.0, 4.0) + qe * (s4 * 2.625 + s2 * -3.5).plus(1.0))
        + cl2 * (qq * s2 + qa * 7.0 * poly(s2, -3.0, 2.0) + qb * poly(s2, -17.5, 15.0) + qc * (poly(s2, 3.0, -1.0) - s4 * (33.0 / 16.0)))
        + (xc3 + ys3) * (qq * 3.5 * s2)
        + sl3 * (qd * (5.0 / 3.0) * s2 + qe * (7.0 / 6.0) * s2 * poly(s2, -1.125, 1.0))
        + cl4 * (qa * s2 + qb * 4.375 * s2 + qc * 0.75 * (s4 * 1.1 - s2))
        + sl5 * (qe * (21.0 / 80.0) * s4) + cl6 * (qc * (-11.0 / 80.0) * s4);
    let (third, fourth) = (qq * (7.0 / 12.0) * s2, qq * (17.0 / 8.0) * s2);
    let dx = cl1 * (qq * poly(s2, -1.25, 1.0)) + xc2 * (qq * 0.5 * poly(s2, -5.0, 3.0)) + ys2 * (qq * poly(s2, -1.5, 2.0)) + cl3 * third + (xc4 + ys4) * fourth;
    let dy = sl1 * (qq * poly(s2, -1.75, 1.0)) + xs2 * (qq * poly(s2, -3.0, 1.0)) + yc2 * (qq * poly(s2, 2.0, -1.5)) + sl3 * third + (xs4 - yc4) * fourth;
    let q = -(c1 * qq);
    let dn = xs1 * (q * 3.5) + yc1 * (q * -2.5) + sl2 * (q * -0.5) + (yc3 - xs3) * (q * (7.0 / 6.0))
        + ql * (g3 * c1 * poly(s2, -15.0, 4.0) - g5 * 2.5 * c1 * (poly(s2, -42.0, 4.0) + s4 * 52.5));
    let q = qq * 0.5 * s1 * c1;
    let di = ys1 * q + xc1 * -q + cl2 * q + (xc3 + ys3) * (q * (7.0 / 3.0))
        + qh * (-g3 * c1 * poly(s2, -5.0, 4.0) + g5 * 2.5 * c1 * (poly(s2, -14.0, 4.0) + s4 * 10.5));
    let dl = xs1 * (qq * poly(s2, -77.0 / 8.0, 7.0)) + yc1 * (qq * poly(s2, 55.0 / 8.0, -7.50)) + sl2 * (qq * poly(s2, 1.25, -0.5))
        + (xs3 - yc3) * (qq * poly(s2, 77.0 / 24.0, -7.0 / 6.0))
        + ql * (g3 * (poly(s2, 53.0, -4.0) + s4 * -57.5) + g5 * 2.5 * (poly(s2, -96.0, 4.0) + (s4 * 269.5 - s6 * 183.75)));
    let found = Circular { a: da.plus(1.0) * a, ex: dx + x, ey: dy + y, i: di + i, node: dn + node, latitude: dl + l, kind: Anomaly::Mean };
    (found.ex.v * found.ex.v + found.ey.v * found.ey.v < 1.0).then_some(found)
}

/// See [`crate::analytical::BrouwerLyddane`].
fn brouwer_lyddane(mean: &Keplerian, field: &Zonal) -> Option<Keplerian> {
    const MAX_ECCENTRICITY: f64 = 0.999999;
    let (a, e) = (mean.a, mean.e);
    if e.v >= 1.0 { return None; }
    let e2 = e.square();
    let n2 = G::ONE - e2;
    let n = n2.sqrt();
    let n3 = n2 * n;
    let t8 = n + n.plus(1.0).inverse();

    // gamma' of degree 2 to 5
    let q = (a / field.radius).inverse();
    let (mut ql, mut nl) = (q.square(), n2.square());
    let y2 = ql * (-0.5 * field.c[0]) / nl;
    let [y3, y4, y5] = [field.c[1], 0.375 * field.c[2], field.c[3]].map(|c| { (ql, nl) = (ql * q, nl * n2); ql * c / nl });

    let (si, ci) = mean.i.sin_cos();
    let ci2 = ci.square();
    let sin2 = G::ONE - ci2;
    let cos2 = ci2 * 3.0 - G::ONE;

    // long-period terms
    let (fs12, fs13, fs14) = (y3 / y2, y4 * 10.0 / (y2 * 3.0), y5 / y2);
    let ct = ci2 * inverse_critical(ci);
    let [ca, cb, cc, cd, ce, cf] = [(40.0, 11.0), (8.0, 3.0), (24.0, 9.0), (16.0, 5.0), (200.0, 33.0), (40.0, 9.0)].map(|(f, c)| G::ONE - ci2 * (ct * f).plus(c));
    let p = (ct * (ct * 20.0).plus(8.0)).plus(1.0);
    let [p_2, p_4, p_10] = [2.0, 4.0, 10.0].map(|f| (p * f).plus(1.0));
    let e34 = (e2 * 3.0).plus(4.0);
    let (ratio, rest) = (ci / ci.plus(1.0), G::ONE - ci);
    let q1 = (y2 * ca - fs13 * cb) * 0.125;
    let q2 = (y2 * p_10 - fs13 * p_2) * e2 * ci * 0.125;
    let q5 = (fs12 + e34 * fs14 * cc * 0.3125) * 0.25;
    let p2 = p_2 * e * ci * si * e34 * fs14 * 0.46875;
    let p3 = e * si * fs14 * cc * 0.15625;
    let kf = 35.0 / 1152.0;
    let p4 = e * fs14 * cd * kf;
    let p5 = e * e2 * ci * si * fs14 * p_4 * (2.0 * kf);
    let e_long = [e * n2 * q1, n2 * si * q5, e * n2 * si * p4 * -3.0];
    let i_long = [-(e * q1 / si), -(e * ci * q5), e2 * ci * p4 * -3.0];
    let l_cos = e_long[1] + e * n2 * p3 * 3.0;
    let h_long = [-(si * q2), e * ci * q5 + si * p2, -(e2 * ci * p4 + si * p5)];
    let less = n3 - G::ONE;
    let z_long = [
        q1 * less - q2 + e2 * ci2 * ct * ct * (y2 - fs13 * 0.2) * 25.0 - e2 * (y2 * ce - fs13 * cf) * 0.0625,
        e * si * (t8 + ratio) * q5 + ((e2 - n3) * 3.0).plus(11.0) * p3 + rest * p2,
        si * p4 * (less * 3.0 - e2 * ratio.plus(2.0)) - rest * p5,
    ];

    // from here on Orekit's numbers also have time derivatives
    let over = |x: G, y: G| x * y.inverse();
    let e = if e.v > MAX_ECCENTRICITY { number(MAX_ECCENTRICITY) } else { e };
    let [g, h, l] = [mean.perigee, mean.node, mean.angle(Anomaly::Mean)].map(|x| normalized(x, 0.0));
    let ((sg, cg), (s2g, c2g), (s3g, c3g)) = (g.sin_cos(), (g * 2.0).sin_cos(), (g * 3.0).sin_cos());
    let e1 = c2g * e_long[0] + sg * e_long[1] + s3g * e_long[2];
    let mut i1 = sg * i_long[1] + s3g * i_long[2];
    if i_long[0].v.is_finite() { i1 = i1 + c2g * i_long[0]; }
    let l1 = (s2g * e_long[0] - cg * l_cos - c3g * e_long[2]) * n;
    let [h1, z1] = [h_long, z_long].map(|[a, b, c]| s2g * a + cg * b + c3g * c);

    // short-period terms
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
    let da = over(a * y2, n2) * ((cube - n3) * cos2 + c22 * cube * sin2 * 3.0);
    let e_short = ((w20 + e * t8) * cos2 + (w20 + e * c22) * (sin2 * 3.0) - (ec21 * 3.0 + ec23) * (sin2 * n2)) * (y2 * 0.5);
    let i_short = ((c22 + ec21) * 3.0 + ec23) * (y2 / 2.0 * ci * si);
    let l_short = -((w22.plus(1.0) * sf * sin2 * 2.0 + (-w22.plus(-1.0) * s21 + w22.plus(1.0 / 3.0) * s23) * (sin2 * 3.0)) * (y2 / 4.0 * n3));
    let h_short = (w21 - w17 * 6.0) * y2 * ci * si * 0.5;
    let mixed = (ci * (ci * -5.0).plus(2.0)).plus(1.0);
    let z_short = -(over(e * l_short * (t8 - G::ONE), n3) + (w17 * mixed * 6.0 - w21 * mixed.plus(2.0)) * (y2 / 4.0));

    // Lyddane's combination
    let (si2, ci2) = (mean.i / 2.0).sin_cos();
    let (de, dl) = (e + e1 + e_short, l1 + l_short);
    let dh = over(h1 + h_short, ci2 * 2.0);
    let di = (i1 + i_short) * ci2 * 0.5 + si2;
    let z = l + g + h + z1 + z_short;
    let ((sl, cl), (sh, ch)) = (l.sin_cos(), h.sin_cos());
    let anomaly = (de * sl + dl * cl).atan2(de * cl - dl * sl);
    let i = crate::math::gradient::Real::acos((-((di.square() + dh.square()) * 2.0)).plus(1.0));
    let node = (di * sh + dh * ch).atan2(di * ch - dh * sh);
    Some(Keplerian { a: a + da, e: (de.square() + dl.square()).sqrt(), i, perigee: z - anomaly - node, node, anomaly, kind: Anomaly::Mean })
}

/// Phipps' bounded replacement for 1 / (1 - 5 cos^2 i).
fn inverse_critical(ci: G) -> G {
    use crate::math::fast::{exp, powi};
    const BETA: f64 = 100.0 / 2048.0;
    let x = (ci.square() * -5.0).plus(1.0);
    let x2 = x.square();
    let (mut sum, mut factorial, mut sign) = (G::ZERO, 1.0, 1.0);
    for i in 0..=12 {
        factorial *= (i + 1) as f64;
        let power = if i == 0 { G::ONE } else { let p = powi(x2.v, i - 1); Smooth::compose(x2, p * x2.v, i as f64 * p) };
        sum = sum + power * powi(BETA, i) * sign / factorial;
        sign = -sign;
    }
    let xb = x2 * BETA;
    let product = (0..=10).fold(G::ONE, |p, i| { let y = xb * -((1 << i) as f64); let e = exp(y.v); p * Smooth::compose(y, e, e).plus(1.0) });
    x * BETA * sum * product
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbits::Orbit;
    use crate::propagation::Variables;

    #[test]
    fn mean_orbits_lead_back_to_the_osculating_one() {
        let field = Zonal { radius: 6378136.3, mu: 3.986004415e14, c: [-1.0826e-3, 2.532e-6, 1.6199e-6, 2.277e-7, -5.4e-7] };
        let o = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.4e6, 0.02, 1.2, 0.5, 2.0, 3.0], field.mu).unwrap();
        let place = Place { date: Epoch::J2000, position: o.position, velocity: o.velocity, mu: field.mu };
        let harmonics = dsst::Harmonics { mu: field.mu, radius: field.radius, degree: 2, order: 0, c: vec![vec![1.0], vec![0.0; 2], vec![field.c[0], 0.0, 0.0]], s: vec![vec![0.0; 3]; 3] };
        let forces = dsst::Forces { mu: field.mu, zonal: Some(&harmonics), tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None };
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        for theory in [Theory::BrouwerLyddane(field), Theory::EcksteinHechler(field), Theory::Sgp4(&utc), Theory::Dsst(forces, 1000.0)] {
            let mean = mean_elements(&theory, &place, 1e-6, 100).unwrap();
            assert!(mean.rms < 1e-5 && (100.0..2e4).contains(&(mean.position - o.position).norm()));
            let [p, _] = theory.osculating([mean.position, mean.velocity].map(Triple::from), if let Theory::Sgp4(_) = theory { MU } else { field.mu }, place.date, &mut None).unwrap();
            assert!((Vector3::new(p.0[0].v, p.0[1].v, p.0[2].v) - o.position).norm() < 1e-4);
        }
        let low = Place { position: o.position.scale(0.1), ..place };
        assert!(mean_elements(&Theory::EcksteinHechler(field), &low, 1e-6, 100).is_err());
    }
}
