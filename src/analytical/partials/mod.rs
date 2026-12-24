//! Derivatives of the states that the analytical models give: by the position and velocity at the start, and by the drag
//! coefficient M2.
//!
//! They come from models written again for numbers that carry derivatives, because Orekit rounds those differently from its
//! models for plain numbers. As there, the state at the start is always taken for an osculating one.
mod brouwer_lyddane;
mod eckstein_hechler;
pub(crate) mod moving;

use super::{BrouwerLyddane, EcksteinHechler, Rejected, Search, Zonal};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::Vector3;
use crate::orbits::smooth::{anomaly, argument, ellipse_ahead, hyperbola_ahead, Origin, Smooth};
use crate::orbits::Anomaly;
use crate::time::Epoch;
use std::f64::consts::{PI, TAU};
use std::ops::{Add, Mul, Neg, Sub};

/// Position and velocity at a date, and the central attraction that goes with them.
#[derive(Clone, Copy, Debug)]
pub struct Start { pub date: Epoch, pub position: Vector3, pub velocity: Vector3, pub mu: f64 }

/// Derivatives of position and velocity: a row for each of their six components, with a column for each variable.
pub type Rows<const N: usize> = [[f64; N]; 6];

/// Two-body motion. All these functions write the derivatives at every date by position and velocity at the start, and NaN for a date
/// without a state. They answer like a harvester in Orekit that is asked for these dates one after the other: it keeps the
/// matrix of the last date it could compute, at first the identity for the start, and clears it when a later date fails.
pub fn kepler(start: &Start, dates: &[Epoch], out: &mut [Rows<6>]) {
    let state = start.state();
    rows(start, dates, out, |dt| {
        if dt == 0.0 { return Some(state); }
        kepler_ahead(state[0], state[1], number(start.mu), dt).map(|(p, v)| [p, v])
    });
}

/// The Brouwer-Lyddane model with the drag coefficient `m2` (rad/s^2), by which `N` = 7 gives the derivatives in a last column.
pub fn brouwer_lyddane<const N: usize>(field: &Zonal, m2: f64, start: &Start, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Rejected> {
    const { assert!(N == 6 || N == 7) };
    let model = brouwer_lyddane::Model::from_osculating(start.state(), start.mu, field, BrouwerLyddane::SEARCH)?;
    let m2 = if N == 7 { Gradient::variable(6, m2) } else { number(m2) };
    rows(start, dates, out, |dt| model.osculating(dt, m2).state(field.mu).ok());
    Ok(())
}

pub fn eckstein_hechler(field: &Zonal, start: &Start, dates: &[Epoch], out: &mut [Rows<6>]) -> Result<(), Rejected> {
    // a smaller tolerance than for plain numbers
    let search = Search { tolerance: 1.0e-13, ..EcksteinHechler::SEARCH };
    let model = eckstein_hechler::Model::from_osculating(start.state(), start.mu, field, search)?;
    rows(start, dates, out, |dt| Some(model.state(dt)));
    Ok(())
}

impl Start {
    pub(crate) fn state<const N: usize>(&self) -> State<N> { [Triple::variables(0, self.position), Triple::variables(3, self.velocity)] }
}

pub(crate) fn rows<const N: usize>(start: &Start, dates: &[Epoch], out: &mut [Rows<N>], mut state: impl FnMut(f64) -> Option<State<N>>) {
    let (mut last, mut rows) = (start.date, std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 })));
    for (out, &date) in out.iter_mut().zip(dates) {
        if date != last {
            let dt = start.date.shifted(date.since(start.date)).since(start.date);
            let Some([p, v]) = state(dt) else { (*out, rows) = ([[f64::NAN; N]; 6], [[0.0; N]; 6]); continue };
            // Orekit adds the derivatives to zero, which leaves no negative zeros
            rows = std::array::from_fn(|i| if i < 3 { p.0[i] } else { v.0[i - 3] }.d.map(|d| 0.0 + d));
            last = date;
        }
        *out = rows;
    }
}

/// Two-body motion with numbers that carry derivatives.
fn kepler_ahead<T: Real + Smooth>(p: Triple<T>, v: Triple<T>, mu: T, dt: f64) -> Option<(Triple<T>, Triple<T>)> {
    let r = p.norm();
    let a = r / (-(r * v.norm_sq() / mu)).plus(2.0);
    let open = a.value() < 0.0;
    let size = if open { -a } else { a };
    let sigma = p.dot(v) / mu.sqrt();
    let c0 = (-(r / a)).plus(1.0);
    let s0 = sigma / size.sqrt();
    let mean = (mu / (size * size * size)).sqrt() * dt;
    let (s, c) = if open { Smooth::sinh_cosh(hyperbola_ahead(s0, c0, mean)?) } else { ellipse_ahead(s0, c0, mean)?.sin_cos() };
    let rest = (-c).plus(1.0);
    let f = (-(a / r * rest)).plus(1.0);
    let g = a * sigma / mu.sqrt() * rest + r * (size / mu).sqrt() * s;
    let q = Triple::combine([f, g], [p, v]);
    let r1 = q.norm();
    let (df, dg) = (-((mu * size).sqrt() / (r1 * r) * s), (-(a / r1 * rest)).plus(1.0));
    Some((q, Triple::combine([df, dg], [p, v])))
}

/// Position and velocity.
pub(crate) type State<const N: usize> = [Triple<Gradient<N>>; 2];

pub(crate) fn number<const N: usize>(v: f64) -> Gradient<N> { <Gradient<N> as Timed>::constant(v) }

pub(crate) fn normalized<const N: usize>(x: Gradient<N>, center: f64) -> Gradient<N> { x.plus(-((x.plus(PI).plus(-center) / TAU).v.floor() * TAU)) }

/// The value of a number that also has a time derivative, as in Hipparchus' `FieldUnivariateDerivative1`: it divides by
/// multiplying with the inverse.
#[derive(Clone, Copy, Debug)]
struct Timely<const N: usize>(Gradient<N>);

impl<const N: usize> Add for Timely<N> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self(self.0 + b.0) } }
impl<const N: usize> Sub for Timely<N> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self(self.0 - b.0) } }
impl<const N: usize> Neg for Timely<N> { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self(-self.0) } }
impl<const N: usize> Mul for Timely<N> { type Output = Self; #[inline(always)] fn mul(self, b: Self) -> Self { Self(self.0 * b.0) } }
impl<const N: usize> Mul<f64> for Timely<N> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { Self(self.0 * b) } }

impl<const N: usize> Number for Timely<N> {
    const ZERO: Self = Self(Gradient::ZERO);
    const ONE: Self = Self(Gradient::ONE);
    fn value(self) -> f64 { self.0.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self { Self(Gradient::combine([a.0, b.0], [x.0, y.0])) }
    fn square(self) -> Self { Self(self.0.square()) }
    fn sqrt(self) -> Self { Self(self.0.sqrt()) }
    fn inverse(self) -> Self { Self(self.0.inverse()) }
}

impl<const N: usize> Timed for Timely<N> {
    fn constant(v: f64) -> Self { Self(number(v)) }
    fn over(self, b: Self) -> Self { Self(self.0 * b.0.inverse()) }
    fn atan(self) -> Self { Self(self.0.atan()) }
    fn atan2(self, x: Self) -> Self { Self(self.0.atan2(x.0)) }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.0.sin_cos(); (Self(s), Self(c)) }
    fn copysign(self, sign: f64) -> Self { Self(Timed::copysign(self.0, sign)) }
    fn scalb(self, n: i32) -> Self { Self(self.0.scalb(n)) }
}

impl<const N: usize> Smooth for Timely<N> {
    fn compose(self, v: f64, slope: f64) -> Self { Self(Smooth::compose(self.0, v, slope)) }
    fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }
    fn size(self) -> f64 { self.0.size() }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.0.is_small(base.0, threshold) }
}

/// Semi-major axis, eccentricity vector, inclination vector and true longitude argument.
pub(crate) type Equinoctial<const N: usize> = [Gradient<N>; 6];

/// Mean elements for which `theory` gives the osculating ones; see [`super::mean_elements`]. Only the values decide when it stops.
pub(crate) fn mean_elements<const N: usize, E>(osculating: E, target: Equinoctial<N>, radius: f64, search: Search,
    theory: impl Fn(&E) -> Result<Equinoctial<N>, Rejected>, convert: impl Fn(&Equinoctial<N>) -> E) -> Result<E, Rejected> {
    let [a, ex, ey, hx, hy, _] = target.map(|x| x.v);
    if a < radius { return Err(Rejected::BelowReferenceRadius); }
    let length = |x: f64, y: f64| (crate::math::fast::hypot(x, y) + 1.0) * search.tolerance;
    let (e, h) = (length(ex, ey), length(hx, hy));
    let small = [a.abs() * search.tolerance, e, e, h, h, PI * search.tolerance];
    let (mut x, mut mean) = (target, osculating);
    for _ in 0..search.limit {
        let now = theory(&mean)?;
        let mut delta: Equinoctial<N> = std::array::from_fn(|i| target[i] - now[i]);
        delta[5] = normalized(delta[5], 0.0);
        if delta.iter().zip(small).all(|(d, s)| d.v.abs() < s) { return Ok(mean); }
        for (x, d) in x.iter_mut().zip(delta) { *x = *x + d; }
        if x[1].v * x[1].v + x[2].v * x[2].v >= 1.0 { return Err(Rejected::NotElliptic); }
        mean = convert(&x);
    }
    Err(Rejected::NotConverged)
}

/// The components of the inclination vector.
fn inclination_vector<const N: usize>(i: Gradient<N>, node: Gradient<N>) -> [Gradient<N>; 2] {
    if (i.v - PI).abs() < 1.0e-10 { return [number(f64::NAN); 2]; }
    let (s, c) = node.sin_cos();
    let t = (i / 2.0).tan();
    [c * t, s * t]
}

/// Elements of an ellipse with an anomaly of this kind.
#[derive(Clone, Copy)]
pub(crate) struct Keplerian<const N: usize> { pub a: Gradient<N>, pub e: Gradient<N>, pub i: Gradient<N>, pub perigee: Gradient<N>, pub node: Gradient<N>, anomaly: Gradient<N>, kind: Anomaly }

impl<const N: usize> Keplerian<N> {
    /// The elements of an open orbit, which has no model, are of no use.
    pub fn from_state([p, v]: State<N>, mu: f64) -> Self {
        let (mu, k) = (number(mu), Triple::from(Vector3::PLUS_K));
        let momentum = p.cross(v);
        let m2 = momentum.norm_sq();
        let i = momentum.angle(k);
        let [x, y, _] = k.cross(momentum).0;
        let node = y.atan2(x);
        let r = p.norm_sq().sqrt();
        let ratio = r * v.norm_sq() / mu;
        let a = r / (-ratio).plus(2.0);
        let (es, ec) = (p.dot(v) / (a * mu).sqrt(), ratio.plus(-1.0));
        let e = (es * es + ec * ec).sqrt();
        let eccentric = es.atan2(ec);
        let (s, c) = node.sin_cos();
        let line = Triple([c, s, Gradient::ZERO]);
        let (px, py) = (p.dot(line), p.dot(momentum.cross(line)) / m2.sqrt());
        let perigee = py.atan2(px) - anomaly(Anomaly::Eccentric, eccentric, e, Anomaly::True);
        Self { a, e, i, perigee, node, anomaly: eccentric, kind: Anomaly::Eccentric }
    }

    pub fn angle(&self, kind: Anomaly) -> Gradient<N> { anomaly(self.kind, self.anomaly, self.e, kind) }

    /// Whether these are elements of an orbit.
    fn check(&self) -> Result<(), Rejected> {
        if (self.a * (-self.e).plus(1.0)).v < 0.0 { return Err(Rejected::ConicMismatch); }
        if self.a.v <= 0.0 && (self.e * self.angle(Anomaly::True).sin_cos().1).plus(1.0).v <= 0.0 { return Err(Rejected::AnomalyOutOfRange); }
        Ok(())
    }

    pub fn equinoctial(&self) -> Equinoctial<N> {
        let perigee = self.perigee + self.node;
        let (s, c) = perigee.sin_cos();
        let [hx, hy] = inclination_vector(self.i, self.node);
        [self.a, self.e * c, self.e * s, hx, hy, perigee + self.angle(Anomaly::True)]
    }

    fn state(&self, mu: f64) -> Result<State<N>, Rejected> {
        self.check()?;
        let Self { a, e, i, perigee, node, .. } = *self;
        if a.v <= 0.0 { return Err(Rejected::NotElliptic); }
        let ((sn, cn), (sp, cp), (si, ci)) = (node.sin_cos(), perigee.sin_cos(), i.sin_cos());
        let (cc, cs, sc, ss) = (cn * cp, cn * sp, sn * cp, sn * sp);
        let axes = [Triple([cc - ci * ss, sc + ci * cs, si * sp]), Triple([-(cs + ci * sc), ci * cc - ss, si * cp])];
        let width = ((-e).plus(1.0) * e.plus(1.0)).sqrt();
        let (s, c) = self.angle(Anomaly::Eccentric).sin_cos();
        let factor = (number(mu) / a).sqrt() / (-e * c).plus(1.0);
        Ok([Triple::combine([a * (c - e), a * s * width], axes), Triple::combine([-s * factor, c * width * factor], axes)])
    }
}

/// Equinoctial elements for position and velocity.
pub(crate) fn equinoctial_from_state<const N: usize>([p, v]: State<N>, mu: f64) -> Result<Equinoctial<N>, Rejected> {
    let (one, mu) = (Gradient::ONE, number(mu));
    let (r, v2) = (p.norm(), v.norm_sq());
    let ratio = r * v2 / mu;
    let a = r / (-ratio).plus(2.0);
    if a.v < 0.0 { return Err(Rejected::NotElliptic); }
    let [wx, wy, wz] = p.cross(v).normalize().0;
    let ([x, y, z], d) = (p.0, one / (one + wz));
    let (c, s) = ((x - d * z * wx) / r, (y - d * z * wy) / r);
    let (es, ec) = (p.dot(v) / (a * mu).sqrt(), ratio.plus(-1.0));
    let e2 = ec.square() + es.square();
    let (f, g) = (ec - e2, (-e2).plus(1.0).sqrt() * es);
    let (ex, ey) = (a * (f * c + g * s) / r, a * (f * s - g * c) / r);
    let (hx, hy) = if wx.v * wx.v + wy.v * wy.v == 0.0 && wz.v < 0.0 { (number(f64::NAN), number(f64::NAN)) }
        else { (-wy / wz.plus(1.0), wx / wz.plus(1.0)) };
    Ok([a, ex, ey, hx, hy, s.atan2(c)])
}

/// Position and velocity for equinoctial elements.
pub(crate) fn state<const N: usize>(&[a, ex, ey, hx, hy, l]: &Equinoctial<N>, mu: f64) -> State<N> {
    let one = Gradient::ONE;
    let eccentric = argument(Origin::Longitude, Anomaly::True, l, ex, ey, Anomaly::Eccentric).expect("needs no search");
    let (sl, cl) = eccentric.sin_cos();
    let (hx2, hy2) = (hx.square(), hy.square());
    let f = one / (hx2.plus(1.0) + hy2);
    let u = [(hx2.plus(1.0) - hy2) * f, hx * hy * f * 2.0, hy * -2.0 * f];
    let v = [u[1], (hy2 - hx2).plus(1.0) * f, hx * f * 2.0];
    let (exey, ex2, ey2) = (ex * ey, ex.square(), ey.square());
    let beta = one / (one - (ex2 + ey2)).sqrt().plus(1.0);
    let ecs = ex * cl + ey * sl;
    let x = a * ((one - beta * ey2) * cl + beta * exey * sl - ex);
    let y = a * ((one - beta * ex2) * sl + beta * exey * cl - ey);
    let factor = (number(mu) / a).sqrt() / (one - ecs);
    let (dx, dy) = (factor * (beta * ey * ecs - sl), factor * (cl - beta * ex * ecs));
    let plane = |x: Gradient<N>, y: Gradient<N>| Triple(std::array::from_fn(|i| x * u[i] + y * v[i]));
    [plane(x, y), plane(dx, dy)]
}

/// Circular elements with a latitude argument of this kind.
#[derive(Clone, Copy)]
struct Circular<const N: usize> { a: Gradient<N>, ex: Gradient<N>, ey: Gradient<N>, i: Gradient<N>, node: Gradient<N>, latitude: Gradient<N>, kind: Anomaly }

impl<const N: usize> Circular<N> {
    fn from_state(state: State<N>, mu: f64) -> Result<Self, Rejected> {
        let elements = equinoctial_from_state(state, mu)?;
        Ok(Self::new(&elements, |_| Triple::from(Vector3::PLUS_K).angle(state[0].cross(state[1]))))
    }

    fn from_equinoctial(elements: &Equinoctial<N>) -> Self { Self::new(elements, |h| h.atan() * 2.0) }

    /// `i` gives the inclination, if need be from the length of the inclination vector.
    fn new(&[a, ex, ey, hx, hy, l]: &Equinoctial<N>, i: impl Fn(Gradient<N>) -> Gradient<N>) -> Self {
        let h = (hx.square() + hy.square()).sqrt();
        let node = hy.atan2(hx);
        let (s, c) = if h.v == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };
        Self { a, ex: ex * c + ey * s, ey: ey * c - ex * s, i: i(h), node, latitude: l - node, kind: Anomaly::True }
    }

    fn angle(&self, kind: Anomaly) -> Result<Gradient<N>, Rejected> {
        argument(Origin::Latitude, self.kind, self.latitude, self.ex, self.ey, kind).ok_or(Rejected::EccentricLatitude)
    }

    fn equinoctial(&self) -> Result<Equinoctial<N>, Rejected> {
        let (s, c) = self.node.sin_cos();
        let [hx, hy] = inclination_vector(self.i, self.node);
        Ok([self.a, self.ex * c - self.ey * s, self.ey * c + self.ex * s, hx, hy, self.angle(Anomaly::True)? + self.node])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analytical::Model;
    use crate::math::lanes::Lanes;
    use crate::orbits::{self, Elements};

    const EARTH: Zonal = Zonal { radius: 6378136.46, mu: 3.986004415e14, c: [-1.08262631303e-3, 2.53248017972e-6, 1.61994537014e-6, 2.27888264414e-7, -5.40618601332e-7] };

    fn values(c: &Circular<6>) -> [f64; 6] { [c.a, c.ex, c.ey, c.i, c.node, c.latitude].map(|x| x.v) }

    /// Compares with differences of the states that `model` gives for a start, seconds and M2.
    fn check<const N: usize>(start: &Start, m2: f64, rows: &Rows<N>, dt: f64, model: impl Fn(&Start, f64, f64) -> [f64; 6]) {
        for j in 0..N {
            let h = [10.0, 10.0, 10.0, 0.01, 0.01, 0.01, 1e-3 * m2][j];
            let shifted = |h: f64| {
                let (mut s, mut m2) = (*start, m2);
                match j { 0 => s.position.x += h, 1 => s.position.y += h, 2 => s.position.z += h, 3 => s.velocity.x += h, 4 => s.velocity.y += h, 5 => s.velocity.z += h, _ => m2 += h }
                model(&s, dt, m2)
            };
            let (a, b) = (shifted(h), shifted(-h));
            let size = (0..3).fold(0.0, |m: f64, i| m.max(rows[i][j].abs()));
            for i in 0..3 { assert!((rows[i][j] - (a[i] - b[i]) / (2.0 * h)).abs() < 1e-5 * size, "row {i}, column {j}"); }
        }
    }

    #[test]
    fn derivatives_match_differences() {
        let (dt, m2) = (20000.0, 1e-12);
        let k = orbits::Keplerian::new([7.4e6, 0.02, 1.2, 0.5, 2.0, 3.0], Anomaly::Mean);
        let (position, velocity) = k.position_velocity(EARTH.mu);
        let start = Start { date: Epoch::J2000, position, velocity, mu: EARTH.mu };
        let dates = [start.date, start.date.shifted(dt)];
        let mut out = [[[0.0; 6]; 6]; 2];
        kepler(&start, &dates, &mut out);
        assert_eq!(out[0][0], [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        check(&start, 0.0, &out[1], dt, |s, dt, _| {
            let (p, v) = orbits::cartesian::shifted(s.position, s.velocity, s.mu, dt).unwrap();
            [p.x, p.y, p.z, v.x, v.y, v.z]
        });
        eckstein_hechler(&EARTH, &start, &dates, &mut out).unwrap();
        check(&start, 0.0, &out[1], dt, |s, dt, _| {
            let [a, ex, ey, i, node, l] = values(&Circular::<6>::from_state(s.state(), s.mu).unwrap());
            let c = super::super::Circular::new([a, ex, ey, i, node, l], Anomaly::True);
            EcksteinHechler::from_osculating(s.date, c, &EARTH, EcksteinHechler::SEARCH).unwrap().states(Lanes([dt]))[0]
        });
        let mut out = [[[0.0; 7]; 6]; 2];
        brouwer_lyddane(&EARTH, m2, &start, &dates, &mut out).unwrap();
        check(&start, m2, &out[1], dt, |s, dt, m2| {
            let k = orbits::Keplerian::from_state(s.position, s.velocity, s.mu, Anomaly::Mean).unwrap();
            BrouwerLyddane::from_osculating(s.date, k, s.mu, &EARTH, m2, BrouwerLyddane::SEARCH).unwrap().states(Lanes([dt]))[0]
        });
    }

    #[test]
    fn orbits_without_a_model_are_refused() {
        let k = orbits::Keplerian::new([5.0e6, 0.02, 1.2, 0.5, 2.0, 3.0], Anomaly::Mean);
        let (position, velocity) = k.position_velocity(EARTH.mu);
        let start = Start { date: Epoch::J2000, position, velocity, mu: EARTH.mu };
        assert_eq!(eckstein_hechler(&EARTH, &start, &[], &mut []), Err(Rejected::BelowReferenceRadius));
    }
}
