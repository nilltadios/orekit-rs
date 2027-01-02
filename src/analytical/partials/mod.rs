//! Derivatives of the states that the analytical models give: by the position and velocity at the start, and by the drag
//! coefficient M2.
//!
//! They come from models written again for numbers that carry derivatives, because Orekit rounds those differently from its
//! models for plain numbers. As there, the state at the start is always taken for an osculating one.
pub(crate) mod brouwer_lyddane;
pub(crate) mod eckstein_hechler;
pub(crate) mod moving;

use crate::orbits::{beyond_hyperbola, not_closed, wrong_conic};
use crate::analytical::{above, not_found};
use crate::errors::{Error, Orekit};
use super::{BrouwerLyddane, EcksteinHechler, Search, Zonal};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::scalar::{Derivative1, Scalar};
use crate::math::Vector3;
use crate::orbits::smooth::{anomaly, argument, kepler_ahead, Origin, Settling, Smooth};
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
/// matrix of the last date it could compute, at first the identity for the start, and clears it when a later date fails. An
/// Orekit propagation does not ask it for dates at which the model for plain numbers fails already.
pub fn kepler(start: &Start, dates: &[Epoch], out: &mut [Rows<6>]) {
    let state = start.state();
    rows(start, dates, out, |dt| {
        if dt == 0.0 { return Some(state); }
        kepler_ahead(state[0], state[1], number(start.mu), dt).map(|(p, v)| [p, v]).ok()
    });
}

/// The Brouwer-Lyddane model with the drag coefficient `m2` (rad/s^2), by which `N` = 7 gives the derivatives in a last column.
pub fn brouwer_lyddane<const N: usize>(field: &Zonal, m2: f64, start: &Start, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Error> {
    const { assert!(N == 6 || N == 7) };
    let model = brouwer_lyddane::Model::from_osculating(start.state(), start.mu, field, BrouwerLyddane::SEARCH)?;
    let m2 = if N == 7 { Gradient::variable(6, m2) } else { number(m2) };
    rows(start, dates, out, |dt| model.osculating(dt, m2).state(field.mu).ok());
    Ok(())
}

pub fn eckstein_hechler(field: &Zonal, start: &Start, dates: &[Epoch], out: &mut [Rows<6>]) -> Result<(), Error> {
    // a smaller tolerance than for plain numbers
    let search = Search { tolerance: 1.0e-13, ..EcksteinHechler::SEARCH };
    let model = eckstein_hechler::Model::from_osculating(start.state(), start.mu, field, search)?;
    rows(start, dates, out, |dt| Some(model.state(dt)));
    Ok(())
}

impl Start {
    pub(crate) fn state<const N: usize>(&self) -> State<Gradient<N>> { [Triple::variables(0, self.position), Triple::variables(3, self.velocity)] }
}

pub(crate) fn rows<const N: usize>(start: &Start, dates: &[Epoch], out: &mut [Rows<N>], mut state: impl FnMut(f64) -> Option<State<Gradient<N>>>) {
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

/// Numbers with derivatives of any kind, as opposed to plain ones.
pub(crate) trait Varying: Scalar {}
impl<const N: usize> Varying for Gradient<N> {}
impl<T: Scalar> Varying for Derivative1<T> {}

/// Position and velocity.
pub(crate) type State<T> = [Triple<T>; 2];

pub(crate) fn number<const N: usize>(v: f64) -> Gradient<N> { <Gradient<N> as Timed>::constant(v) }

pub(crate) fn normalized<T: Varying>(x: T, center: f64) -> T { x.plus(-((x.plus(PI).plus(-center) / TAU).value().floor() * TAU)) }

/// The value of a number that also has a time derivative, as in Hipparchus' `FieldUnivariateDerivative1`: it divides by
/// multiplying with the inverse.
#[derive(Clone, Copy, Debug)]
struct Timely<T>(T);

impl<T: Varying> Add for Timely<T> { type Output = Self; #[inline(always)] fn add(self, b: Self) -> Self { Self(self.0 + b.0) } }
impl<T: Varying> Sub for Timely<T> { type Output = Self; #[inline(always)] fn sub(self, b: Self) -> Self { Self(self.0 - b.0) } }
impl<T: Varying> Neg for Timely<T> { type Output = Self; #[inline(always)] fn neg(self) -> Self { Self(-self.0) } }
impl<T: Varying> Mul for Timely<T> { type Output = Self; #[inline(always)] fn mul(self, b: Self) -> Self { Self(self.0 * b.0) } }
impl<T: Varying> Mul<f64> for Timely<T> { type Output = Self; #[inline(always)] fn mul(self, b: f64) -> Self { Self(self.0 * b) } }

impl<T: Varying> Number for Timely<T> {
    const ZERO: Self = Self(T::ZERO);
    const ONE: Self = Self(T::ONE);
    fn value(self) -> f64 { self.0.value() }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self { Self(T::combine([a.0, b.0], [x.0, y.0])) }
    fn square(self) -> Self { Self(self.0.square()) }
    fn sqrt(self) -> Self { Self(self.0.sqrt()) }
    fn inverse(self) -> Self { Self(self.0.inverse()) }
}

impl<T: Varying> Timed for Timely<T> {
    fn constant(v: f64) -> Self { Self(T::from(v)) }
    fn over(self, b: Self) -> Self { Self(self.0 * b.0.inverse()) }
    fn atan(self) -> Self { Self(self.0.atan()) }
    fn atan2(self, x: Self) -> Self { Self(self.0.atan2(x.0)) }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.0.sin_cos(); (Self(s), Self(c)) }
    fn copysign(self, sign: f64) -> Self { Self(Timed::copysign(self.0, sign)) }
    fn scalb(self, n: i32) -> Self { Self(self.0.scalb(n)) }
}

impl<T: Varying> Smooth for Timely<T> {
    fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }
    fn cbrt(self) -> Self { Self(Smooth::cbrt(self.0)) }
    fn tanh(self) -> Self { Self(Smooth::tanh(self.0)) }
    fn sinh_cosh(self) -> (Self, Self) { let (s, c) = Smooth::sinh_cosh(self.0); (Self(s), Self(c)) }
    fn sinh(self) -> Self { Self(Smooth::sinh(self.0)) }
    fn asinh(self) -> Self { Self(Smooth::asinh(self.0)) }
}

impl<T: Varying> Settling for Timely<T> {
    fn size(self) -> f64 { self.0.size() }
    fn is_small(self, base: Self, threshold: f64) -> bool { self.0.is_small(base.0, threshold) }
}

/// Semi-major axis, eccentricity vector, inclination vector and true longitude argument.
pub(crate) type Equinoctial<T> = [T; 6];

/// Mean elements for which `theory` gives the osculating ones; see [`super::mean_elements`]. Only the values decide when it stops. The differences count `damping`
/// times, which is 1 if nothing else is said.
#[allow(clippy::too_many_arguments)]
pub(crate) fn mean_elements<T: Varying, E>(name: &str, osculating: E, target: Equinoctial<T>, radius: f64, search: Search, damping: f64,
    theory: impl Fn(&E) -> Result<Equinoctial<T>, Error>, convert: impl Fn(&Equinoctial<T>) -> E) -> Result<E, Error> {
    let [a, ex, ey, hx, hy, _] = target.map(T::value);
    above(a, radius)?;
    let length = |x: f64, y: f64| (crate::math::fast::hypot(x, y) + 1.0) * search.tolerance;
    let (e, h) = (length(ex, ey), length(hx, hy));
    let small = [a.abs() * search.tolerance, e, e, h, h, PI * search.tolerance];
    let (mut x, mut mean) = (target, osculating);
    for _ in 0..search.limit {
        let now = theory(&mean)?;
        let mut delta: Equinoctial<T> = std::array::from_fn(|i| target[i] - now[i]);
        delta[5] = normalized(delta[5], 0.0);
        if delta.iter().zip(small).all(|(d, s)| d.value().abs() < s) { return Ok(mean); }
        for (x, d) in x.iter_mut().zip(delta) { *x = *x + d * damping; }
        if x[1].value() * x[1].value() + x[2].value() * x[2].value() >= 1.0 { return Err(not_closed("FieldEquinoctialOrbit")); }
        mean = convert(&x);
    }
    Err(not_found(name, search.limit))
}

/// The components of the inclination vector.
pub(crate) fn inclination_vector<T: Varying>(i: T, node: T) -> [T; 2] {
    if (i.value() - PI).abs() < 1.0e-10 { return [T::from(f64::NAN); 2]; }
    let (s, c) = node.sin_cos();
    let t = (i / 2.0).tan();
    [c * t, s * t]
}

/// Elements of an ellipse with an anomaly of this kind.
#[derive(Clone, Copy)]
pub(crate) struct Keplerian<T> { pub a: T, pub e: T, pub i: T, pub perigee: T, pub node: T, pub anomaly: T, pub kind: Anomaly }

impl<T: Varying> Keplerian<T> {
    /// The elements of an open orbit, which has no model, are of no use.
    pub fn from_state([p, v]: State<T>, mu: f64) -> Self {
        let (mu, k) = (T::from(mu), Triple::from(Vector3::PLUS_K));
        let momentum = p.cross(v);
        let m2 = momentum.norm_sq();
        let i = momentum.angle(k);
        let [x, y, _] = k.cross(momentum).0;
        let node = y.atan2(x);
        let r = p.norm_sq().sqrt();
        let ratio = r * v.norm_sq() / mu;
        let a = r / (-ratio).plus(2.0);
        let (es, ec) = (p.dot(v) / (a * mu).sqrt(), ratio.plus(-1.0));
        // of a hyperbola only the eccentricity is a number, for the error of a theory that does not hold for it
        let e = if a.value() > 0.0 { (es * es + ec * ec).sqrt() } else { (-(m2 / (a * mu))).plus(1.0).sqrt() };
        let eccentric = es.atan2(ec);
        let (s, c) = node.sin_cos();
        let line = Triple([c, s, T::ZERO]);
        let (px, py) = (p.dot(line), p.dot(momentum.cross(line)) / m2.sqrt());
        let perigee = py.atan2(px) - anomaly(Anomaly::Eccentric, eccentric, e, Anomaly::True);
        Self { a, e, i, perigee, node, anomaly: eccentric, kind: Anomaly::Eccentric }
    }

    pub fn angle(&self, kind: Anomaly) -> T { anomaly(self.kind, self.anomaly, self.e, kind) }

    /// Whether these are elements of an orbit.
    pub(crate) fn check(&self) -> Result<(), Error> {
        if (self.a * (-self.e).plus(1.0)).value() < 0.0 { return Err(wrong_conic(self.a.value(), self.e.value())); }
        if self.a.value() <= 0.0 && (self.e * self.angle(Anomaly::True).sin_cos().1).plus(1.0).value() <= 0.0 { return Err(beyond_hyperbola(self.angle(Anomaly::True).value(), self.e.value())); }
        Ok(())
    }

    pub fn equinoctial(&self) -> Equinoctial<T> {
        let perigee = self.perigee + self.node;
        let (s, c) = perigee.sin_cos();
        let [hx, hy] = inclination_vector(self.i, self.node);
        [self.a, self.e * c, self.e * s, hx, hy, perigee + self.angle(Anomaly::True)]
    }

    pub fn state(&self, mu: f64) -> Result<State<T>, Error> {
        self.check()?;
        let Self { a, e, i, perigee, node, .. } = *self;
        if a.value() <= 0.0 { return Err(Error::refused("no derivatives on a hyperbola")); }
        let ((sn, cn), (sp, cp), (si, ci)) = (node.sin_cos(), perigee.sin_cos(), i.sin_cos());
        let (cc, cs, sc, ss) = (cn * cp, cn * sp, sn * cp, sn * sp);
        let axes = [Triple([cc - ci * ss, sc + ci * cs, si * sp]), Triple([-(cs + ci * sc), ci * cc - ss, si * cp])];
        let width = ((-e).plus(1.0) * e.plus(1.0)).sqrt();
        let (s, c) = self.angle(Anomaly::Eccentric).sin_cos();
        let factor = (T::from(mu) / a).sqrt() / (-e * c).plus(1.0);
        Ok([Triple::combine([a * (c - e), a * s * width], axes), Triple::combine([-s * factor, c * width * factor], axes)])
    }
}

/// Equinoctial elements for position and velocity.
pub(crate) fn equinoctial_from_state<T: Varying>([p, v]: State<T>, mu: f64) -> Result<Equinoctial<T>, Error> {
    let (one, mu) = (T::ONE, T::from(mu));
    let (r, v2) = (p.norm(), v.norm_sq());
    let ratio = r * v2 / mu;
    let a = r / (-ratio).plus(2.0);
    if a.value() < 0.0 { return Err(not_closed("FieldEquinoctialParametersConverter")); }
    let [wx, wy, wz] = p.cross(v).normalize().0;
    let ([x, y, z], d) = (p.0, one / (one + wz));
    let (c, s) = ((x - d * z * wx) / r, (y - d * z * wy) / r);
    let (es, ec) = (p.dot(v) / (a * mu).sqrt(), ratio.plus(-1.0));
    let e2 = ec.square() + es.square();
    let (f, g) = (ec - e2, (-e2).plus(1.0).sqrt() * es);
    let (ex, ey) = (a * (f * c + g * s) / r, a * (f * s - g * c) / r);
    let (hx, hy) = if wx.value() * wx.value() + wy.value() * wy.value() == 0.0 && wz.value() < 0.0 { (T::from(f64::NAN), T::from(f64::NAN)) }
        else { (-wy / wz.plus(1.0), wx / wz.plus(1.0)) };
    Ok([a, ex, ey, hx, hy, s.atan2(c)])
}

/// Position and velocity for equinoctial elements.
pub(crate) fn state<T: Varying>(&[a, ex, ey, hx, hy, l]: &Equinoctial<T>, mu: f64) -> State<T> {
    let one = T::ONE;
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
    let factor = (T::from(mu) / a).sqrt() / (one - ecs);
    let (dx, dy) = (factor * (beta * ey * ecs - sl), factor * (cl - beta * ex * ecs));
    let plane = |x: T, y: T| Triple(std::array::from_fn(|i| x * u[i] + y * v[i]));
    [plane(x, y), plane(dx, dy)]
}

/// Circular elements with a latitude argument of this kind.
#[derive(Clone, Copy)]
pub(crate) struct Circular<T> { pub a: T, pub ex: T, pub ey: T, pub i: T, pub node: T, pub latitude: T, pub kind: Anomaly }

impl<T: Varying> Circular<T> {
    pub fn from_state(state: State<T>, mu: f64) -> Result<Self, Error> {
        let elements = equinoctial_from_state(state, mu).map_err(|why| if why.is(Orekit::HyperbolicOrbitNotHandledAs) { not_closed("FieldCircularOrbit") } else { why })?;
        Ok(Self::new(&elements, |_| Triple::from(Vector3::PLUS_K).angle(state[0].cross(state[1]))))
    }

    pub fn from_equinoctial(elements: &Equinoctial<T>) -> Self { Self::new(elements, |h| h.atan() * 2.0) }

    /// `i` gives the inclination, if need be from the length of the inclination vector.
    fn new(&[a, ex, ey, hx, hy, l]: &Equinoctial<T>, i: impl Fn(T) -> T) -> Self {
        let h = (hx.square() + hy.square()).sqrt();
        let node = hy.atan2(hx);
        let (s, c) = if h.value() == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };
        Self { a, ex: ex * c + ey * s, ey: ey * c - ex * s, i: i(h), node, latitude: l - node, kind: Anomaly::True }
    }

    pub fn angle(&self, kind: Anomaly) -> Result<T, Error> {
        argument(Origin::Latitude, self.kind, self.latitude, self.ex, self.ey, kind)
    }

    fn equinoctial(&self) -> Result<Equinoctial<T>, Error> {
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

    fn values(c: &Circular<Gradient<6>>) -> [f64; 6] { [c.a, c.ex, c.ey, c.i, c.node, c.latitude].map(|x| x.v) }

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
            let [a, ex, ey, i, node, l] = values(&Circular::<Gradient<6>>::from_state(s.state(), s.mu).unwrap());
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
        assert!(eckstein_hechler(&EARTH, &start, &[], &mut []).unwrap_err().is(Orekit::TrajectoryInsideBrillouinSphere));
    }
}
