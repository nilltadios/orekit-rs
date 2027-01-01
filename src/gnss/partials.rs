//! Derivatives of the states of navigation satellites by position and velocity at the reference date, by the corrections that
//! are broadcast, and by the Keplerian elements.
use crate::orbits::wrong_conic;
use crate::errors::{Error, Hipparchus};
use super::refit::{mismatched, Orbiting};
use super::{wrapped, Broadcast};
use crate::analytical::partials::moving::{self, Moving};
use crate::analytical::partials::{number, rows, Rows, Start, State};
use crate::coordinates::FieldPlace;
use crate::frames::dual::{exponent, Timed};
use crate::frames::{gcrf_to_eme2000, Chain, Earth, FullTransform, Spin, StaticTransform};
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::smooth::{anomaly, Settling, Smooth};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;
use std::ops::{Add, Mul, Neg, Sub};

/// The inertial frame of the states.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Inertial { Gcrf, Eme2000 }

/// How many parameters there are besides position and velocity, in the order of Orekit's `NonKeplerianDriversFactory`: seconds in the
/// week, rate of the semi-major axis, correction of the mean motion and its rate, rates of inclination and node, cosine and sine terms of
/// latitude argument, radius and inclination, and three of the clock, which move nothing.
pub const PARAMETERS: usize = 15;
/// Those that move the satellite.
type Corrections<T> = [T; 12];

/// The matrices by position and velocity at the reference date, `N` = 6, or also by all parameters, `N` = 21. The columns of the latter
/// hold the Keplerian elements, not the start, as Orekit does (finding F262).
pub fn matrices<const N: usize>(message: &Broadcast, frame: Inertial, earth: &Earth, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Error> {
    matrices_of(&(*message).into(), frame, earth, dates, out)
}

/// The same for a satellite that may have got another state on the way.
pub fn matrices_of<const N: usize>(&Orbiting { ref message, mu }: &Orbiting, frame: Inertial, earth: &Earth, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Error> {
    const { assert!(N == 6 || N == 6 + PARAMETERS) };
    let (date, down) = (message.toe.date, frame.below_gcrf());
    let back = frame.from_earth(earth, date);
    let [x, y, z, vx, vy, vz] = message.states_with(mu, Lanes([0.0]))[0];
    let (position, velocity) = back.position_velocity(Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
    let start = Start { date, position, velocity, mu };
    let elements = elements(message, mu, start.state::<N>(), Frozen::new(earth.gcrf_to_itrf(date, None), down))?;
    let corrections = message.corrections(|i, v| if N == 6 { number(v) } else { Gradient::variable(6 + i, v) });
    let found = Orbiting { message: Broadcast { elements: elements.map(|x| x.v), ..*message }, mu };
    rows(&start, dates, out, |dt| {
        let state = turn(&frame.from_earth(earth, date.shifted(dt)), fixed_by(mu, message, elements, &corrections, dt));
        has_orbit(&state, &found, frame, earth, date.shifted(dt)).then_some(state.map(Triple))
    });
    Ok(())
}

/// Whether Orekit finds the Keplerian orbit with this position and velocity, which it makes of numbers with derivatives. For some extreme hyperbolas it does not, as in
/// [`Orbiting::whole_orbit_at`], but these numbers are others than the plain ones: they follow from the elements that were found for the start.
fn has_orbit<const N: usize>(state: &[[Gradient<N>; 3]; 2], found: &Orbiting, frame: Inertial, earth: &Earth, date: Epoch) -> bool {
    let ([p, v], mu) = (state.map(|x| Triple(x.map(|x| number::<1>(x.v)))), found.mu);
    // the ratio is 2 for a parabola
    if p.norm().v * v.norm_sq().v < 1.999 * mu { return true; }
    let s = found.message.motion_with(mu, date.since(found.message.toe.date));
    let [.., a] = earth.gcrf_to_itrf_full(date).inverse().apply([s.position, s.velocity, s.acceleration]);
    let a = frame.below_gcrf().map_or(a, |down| down.rotation.apply(a));
    let place = FieldPlace { position: p, velocity: v, acceleration: Triple::from(a) };
    FieldOrbit::from_place(Variables::Keplerian(Anomaly::Eccentric), place, date.into(), number(mu)).ok().is_some()
}

/// The derivatives of position and velocity at the reference date by the six elements of the message.
pub fn by_elements(&Orbiting { ref message, mu }: &Orbiting, frame: Inertial, earth: &Earth) -> Rows<6> {
    let elements = from_fn(|i| Gradient::variable(i, message.elements[i]));
    let [p, v] = turn(&frame.from_earth(earth, message.toe.date), fixed_by(mu, message, elements, &message.corrections(|_, v| number(v)), 0.0));
    from_fn(|i| if i < 3 { p[i] } else { v[i - 3] }.d)
}

impl Inertial {
    /// The way from GCRF.
    pub(super) fn below_gcrf(self) -> Option<Spin> {
        match self { Self::Gcrf => None, Self::Eme2000 => Some(Spin { rotation: gcrf_to_eme2000(), rate: Vector3::ZERO }) }
    }

    /// The way from the Earth-fixed frame.
    pub(crate) fn from_earth(self, earth: &Earth, date: Epoch) -> Spin {
        let up = earth.gcrf_to_itrf(date, None).inverse();
        self.below_gcrf().map_or(up, |down| up.then(&down))
    }

    /// The same with accelerations.
    pub(crate) fn from_earth_full(self, earth: &Earth, date: Epoch) -> FullTransform {
        let up = earth.gcrf_to_itrf_full(date).inverse();
        self.below_gcrf().map_or(up, |down| up.then(&StaticTransform { translation: Vector3::ZERO, rotation: down.rotation }.into()))
    }
}

/// The Earth-fixed frame stopped at the reference date.
pub(crate) struct Frozen { pub from_inertial: Spin, pub from_earth: Spin }

impl Frozen {
    /// `down` leads from GCRF to the inertial frame, of which this frame is a child.
    pub fn new(to_earth: Spin, down: Option<Spin>) -> Self { Self::apart(to_earth, to_earth, down) }

    /// The same if the way from the Earth-fixed frame is wanted for another date, to which `later` leads.
    pub fn apart(to_earth: Spin, later: Spin, down: Option<Spin>) -> Self {
        let there = down.map_or(to_earth, |down| down.inverse().then(&to_earth));
        let from_inertial = Spin { rotation: there.rotation, rate: Vector3::ZERO };
        Self { from_inertial, from_earth: later.inverse().then(&down.map_or(from_inertial, |down| down.then(&from_inertial))) }
    }
}

impl Broadcast {
    pub(super) fn corrections<T>(&self, new: impl Fn(usize, f64) -> T) -> Corrections<T> {
        let ([a, i, node], [dn, dn_rate], [[uc, us], [rc, rs], [ic, is]]) = (self.rates, self.motion, self.harmonics);
        let values = [self.toe.seconds, a, dn, dn_rate, i, node, uc, us, rc, rs, ic, is];
        from_fn(|k| new(k, values[k]))
    }
}

/// Earth-fixed position and velocity, as in [`super::orbit`], from the elements in the order of the message, with this central attraction.
pub(super) fn fixed_by<T: moving::Base>(mu: f64, message: &Broadcast, [a, e, i, perigee, node, mean]: [T; 6], parameters: &Corrections<T>, dt: f64) -> [[T; 3]; 2] {
    let [time, a_rate, dn, dn_rate, i_rate, node_rate, uc, us, rc, rs, ic, is] = *parameters;
    let earth_rate = message.system.earth_rate();
    let t = Moving { v: T::constant(wrapped(dt, message.system.cycle())), d: T::ONE };
    let size = if a.value().is_sign_negative() { -a } else { a };
    let n = (t * (dn_rate * 0.5)).shift(dn).shift((size.inverse() * mu).sqrt().over(size));
    let e = Moving { v: e, d: T::ZERO };
    let x = anomaly(Anomaly::Mean, (t * n).shift(mean), e, Anomaly::Eccentric);
    let latitude = anomaly(Anomaly::Eccentric, x, e, Anomaly::True).shift(perigee);
    let (s2, c2) = (latitude * 2.0).sin_cos();
    let wave = |c: T, s: T| c2 * c + s2 * s;
    let (su, cu) = (latitude + wave(uc, us)).sin_cos();
    let r = (x.sin_cos().1 * -e).plus(1.0) * (t * a_rate).shift(a) + wave(rc, rs);
    let (si, ci) = ((t * i_rate).shift(i) + wave(ic, is)).sin_cos();
    let (x, y) = (cu * r, su * r);
    let (sn, cn) = (t * (node_rate - T::constant(earth_rate))).shift(node - time * earth_rate).sin_cos();
    let p = [x * cn - y * sn * ci, x * sn + y * cn * ci, y * si];
    [p.map(|p| p.v), p.map(|p| p.d)]
}

/// Position and velocity in another frame.
pub(super) fn turn<T: moving::Base>(spin: &Spin, [p, v]: [[T; 3]; 2]) -> [[T; 3]; 2] {
    let q = spin.rotation;
    // constants with derivatives give the signs of zeros that Orekit has
    let [q0, q1, q2, q3] = [q.q0, q.q1, q.q2, q.q3].map(T::constant);
    let apply = |[x, y, z]: [T; 3]| {
        let s = x * q1 + y * q2 + z * q3;
        let turned = |a: T, b: T, k: T| ((a * q0 - b) * q0 + s * k) * 2.0 - a;
        [turned(x, z * q2 - y * q3, q1), turned(y, x * q3 - z * q1, q2), turned(z, y * q1 - x * q2, q3)]
    };
    let ([x, y, z], v) = (apply(p), apply(v));
    let [wx, wy, wz] = [spin.rate.x, spin.rate.y, spin.rate.z].map(T::constant);
    let across = [T::combine([wy, -wz], [z, y]), T::combine([wz, -wx], [x, z]), T::combine([wx, -wy], [y, x])];
    [[x, y, z], from_fn(|i| v[i] - across[i])]
}

/// The Keplerian elements that give an inertial state at the reference date with the corrections of the message, with their derivatives.
fn elements<const N: usize>(message: &Broadcast, mu: f64, state: State<Gradient<N>>, frozen: Frozen) -> Result<[Gradient<N>; 6], Error> {
    let target = turn(&frozen.from_inertial, state.map(|t| t.0));
    let mut elements = first_guess(message, mu, target);
    // on an orbit that is almost a straight line, rounding can take the eccentricity above 1
    if mismatched(elements[0].v, elements[1].v) { return Err(wrong_conic(elements[0].v, elements[1].v)); }
    // the derivatives by the corrections are left out here
    let corrections = message.corrections(|_, v| <Nested<N> as moving::Base>::constant(v));
    for _ in 0..100 {
        let variables = from_fn(|i| Nested { v: elements[i], d: from_fn(|k| if k == i { Gradient::ONE } else { Gradient::ZERO }) });
        let now = turn(&frozen.from_earth, fixed_by(mu, message, variables, &corrections, 0.0));
        let rest: [Gradient<N>; 6] = from_fn(|i| target[i / 3][i % 3] - now[i / 3][i % 3].v);
        let step = solve(from_fn(|j| from_fn(|i| now[i / 3][i % 3].d[j])), rest).ok_or(Hipparchus::SingularMatrix)?;
        let mut factor = 1.0;
        let next = loop {
            let next: [Gradient<N>; 6] = from_fn(|i| elements[i] + step[i] * factor);
            if next[0].v < 0.0 || next[1].v < 0.0 || next[1].v >= 1.0 { factor *= 0.5; } else { break next; }
        };
        elements = next;
        let length = |rest: &[Gradient<N>]| (rest[0].v * rest[0].v + rest[1].v * rest[1].v + rest[2].v * rest[2].v).sqrt();
        if length(&rest[..3]) < 1.0e-6 && length(&rest[3..]) < 1.0e-9 { break; }
    }
    Ok(elements)
}

/// Elements that take the position and velocity in the stopped frame for an orbit without corrections of its rates.
fn first_guess<const N: usize>(message: &Broadcast, mu: f64, [p, v]: [[Gradient<N>; 3]; 2]) -> [Gradient<N>; 6] {
    let [_, _, _, _, _, _, uc, us, _, _, ic, is] = message.corrections(|i, v| if N == 6 { number(v) } else { Gradient::variable(6 + i, v) });
    let (p, v) = (Triple(p), Triple(v));
    let r = p.norm();
    let normal = p.cross(v).normalize();
    let [nx, ny, cos_i] = normal.0;
    let i = normal.angle(Triple::from(Vector3::PLUS_K));
    let q = hypot(nx, ny);
    let (c, s) = (-ny / q, nx / q);
    let [px, py, _] = p.0;
    let u = ((py * c - px * s) / cos_i).atan2(px * c + py * s);
    let mut latitude = u;
    for _ in 0..100 {
        let last = latitude;
        let (s2, c2) = (latitude * 2.0).sin_cos();
        latitude = u - (c2 * uc + s2 * us);
        if (latitude.v - last.v).abs() <= 1.0e-12 { break; }
    }
    let (s2, c2) = (latitude * 2.0).sin_cos();
    let i = i - (c2 * ic + s2 * is);
    let node = s.atan2(c).plus(message.system.earth_rate() * message.toe.seconds);
    let mu = number(mu);
    let ratio = r * v.norm_sq() / mu;
    let a = r / (-ratio).plus(2.0);
    let (ec, es) = (ratio.plus(-1.0), p.dot(v) / (mu * a).sqrt());
    let e = hypot(ec, es);
    let x = es.atan2(ec);
    [a, e, i, latitude - x, node, x - e * x.sin_cos().0]
}

fn hypot<const N: usize>(x: Gradient<N>, y: Gradient<N>) -> Gradient<N> {
    let (ex, ey) = (exponent(x.v), exponent(y.v));
    let size = |x: Gradient<N>| if x.v.is_sign_negative() { -x } else { x };
    if ex > ey + 27 { return size(x); }
    if ey > ex + 27 { return size(y); }
    let middle = (ex + ey) / 2;
    let (x, y) = (x.scalb(-middle), y.scalb(-middle));
    (x * x + y * y).sqrt().scalb(middle)
}

/// Solves a linear system, given by the columns of its matrix, with reflections.
fn solve<const N: usize>(mut m: [[Gradient<N>; 6]; 6], mut y: [Gradient<N>; 6]) -> Option<[Gradient<N>; 6]> {
    let mut diagonal = [Gradient::ZERO; 6];
    for k in 0..6 {
        let norm = (k..6).fold(Gradient::ZERO, |sum, i| sum + m[k][i].square()).sqrt();
        let a = if m[k][k].v > 0.0 { -norm } else { norm };
        if a.v.abs() <= 1.0e-12 { return None; }
        diagonal[k] = a;
        m[k][k] = m[k][k] - a;
        let axis = m[k];
        for column in &mut m[k + 1..] {
            let along = (k..6).fold(Gradient::ZERO, |sum, i| sum - column[i] * axis[i]) / (a * axis[k]);
            for i in k..6 { column[i] = column[i] - along * axis[i]; }
        }
    }
    for k in 0..6 {
        let along = (k..6).fold(Gradient::ZERO, |sum, i| sum + y[i] * m[k][i]) / (diagonal[k] * m[k][k]);
        for i in k..6 { y[i] = y[i] + along * m[k][i]; }
    }
    for k in (0..6).rev() {
        y[k] = y[k] / diagonal[k];
        for i in 0..k { y[i] = y[i] - y[k] * m[k][i]; }
    }
    Some(y)
}

/// A number with derivatives by the six elements, which carry derivatives in turn; rounded like Hipparchus' `FieldGradient`.
#[derive(Clone, Copy)]
struct Nested<const N: usize> { v: Gradient<N>, d: [Gradient<N>; 6] }

impl<const N: usize> Nested<N> {
    /// A function of this number, given its value and derivative here.
    fn chain(self, v: Gradient<N>, slope: Gradient<N>) -> Self { Self { v, d: self.d.map(|d| slope * d) } }
}

impl<const N: usize> Add for Nested<N> { type Output = Self; fn add(self, b: Self) -> Self { Self { v: self.v + b.v, d: from_fn(|i| self.d[i] + b.d[i]) } } }
impl<const N: usize> Sub for Nested<N> { type Output = Self; fn sub(self, b: Self) -> Self { Self { v: self.v - b.v, d: from_fn(|i| self.d[i] - b.d[i]) } } }
impl<const N: usize> Neg for Nested<N> { type Output = Self; fn neg(self) -> Self { Self { v: -self.v, d: self.d.map(|d| -d) } } }
impl<const N: usize> Mul<f64> for Nested<N> { type Output = Self; fn mul(self, b: f64) -> Self { Self { v: self.v * b, d: self.d.map(|d| d * b) } } }
impl<const N: usize> Mul for Nested<N> { type Output = Self; fn mul(self, b: Self) -> Self { Self { v: self.v * b.v, d: from_fn(|i| self.d[i] * b.v + self.v * b.d[i]) } } }

impl<const N: usize> Number for Nested<N> {
    const ZERO: Self = Self { v: Gradient::ZERO, d: [Gradient::ZERO; 6] };
    const ONE: Self = Self { v: Gradient::ONE, d: [Gradient::ZERO; 6] };
    fn value(self) -> f64 { self.v.v }
    fn combine([a, b]: [Self; 2], [x, y]: [Self; 2]) -> Self {
        Self { v: Gradient::combine([a.v, b.v], [x.v, y.v]), d: from_fn(|i| combine4([a.v, a.d[i], b.v, b.d[i]], [x.d[i], x.v, y.d[i], y.v])) }
    }
    fn square(self) -> Self { self.chain(self.v.square(), self.v * 2.0) }
    fn sqrt(self) -> Self { let s = self.v.sqrt(); self.chain(s, (s + s).inverse()) }
    fn inverse(self) -> Self { let v = self.v.inverse(); self.chain(v, -v.square()) }
}

impl<const N: usize> moving::Base for Nested<N> {
    fn constant(v: f64) -> Self { Self { v: number(v), ..Self::ZERO } }
    fn over(self, b: Self) -> Self {
        let inverse = b.v.inverse();
        let square = inverse * inverse;
        Self { v: self.v * inverse, d: from_fn(|i| (self.d[i] * b.v - self.v * b.d[i]) * square) }
    }
    fn cbrt(self) -> Self { let c = Smooth::cbrt(self.v); self.chain(c, (c.square() * 3.0).inverse()) }
    fn atan(self) -> Self { self.chain(Timed::atan(self.v), self.v.square().plus(1.0).inverse()) }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = Timed::sin_cos(self.v); (self.chain(s, c), self.chain(c, -s)) }
}

/// Sum of four products, compensated.
fn combine4<const N: usize>(a: [Gradient<N>; 4], b: [Gradient<N>; 4]) -> Gradient<N> {
    use crate::math::vector::linear_combination;
    Gradient { v: linear_combination(a.map(|a| a.v), b.map(|b| b.v)),
        d: from_fn(|k| linear_combination::<8>(from_fn(|i| if i % 2 == 0 { a[i / 2].v } else { a[i / 2].d[k] }), from_fn(|i| if i % 2 == 0 { b[i / 2].d[k] } else { b[i / 2].v }))) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analytical::Model;
    use crate::frames::{Conventions, Eop};
    use crate::gnss::{GnssDate, Message, System};
    use crate::time::Utc;

    const STACK: usize = 32 << 20;

    /// The eccentricity found from the state of this almost straight orbit is above 1 by rounding, which Orekit refuses.
    #[test]
    fn almost_straight_orbit_is_refused() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let toe = GnssDate { week: 0, date: Epoch::J2000, seconds: 302400.0 };
        let elements = [26345272.77435343, 0.9999999999999999, 1.4882642663214942, 3.6656204458369643, 5.293200419440687, 0.8568265241324716];
        let message = Broadcast { system: System::Gps, message: Message::Lnav, prn: 1, issue: 0, toe, toc: toe, sent: toe, elements,
            rates: [0.0; 3], motion: [0.0; 2], harmonics: [[0.0; 2]; 3], clock: [0.0; 3], tgd: 0.0, delays: [0.0; 2], accuracy: 0.0, health: 0.0 };
        assert!(matrices(&message, Inertial::Gcrf, &earth, &[toe.date], &mut [[[0.0; 6]; 6]]).unwrap_err().is(crate::errors::Orekit::OrbitAEMismatchWithConicType));
    }

    /// Without optimization the numbers with 21 times 6 derivatives need more stack than a test has.
    #[test]
    fn derivatives_match_differences() { std::thread::Builder::new().stack_size(STACK).spawn(check_derivatives).unwrap().join().unwrap(); }

    /// By an element, the state changes at any date as the matrix says for the change of the start.
    fn check_derivatives() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let toe = GnssDate { week: 0, date: Epoch::J2000, seconds: 302400.0 };
        let message = Broadcast { system: System::Gps, message: Message::Lnav, prn: 1, issue: 0, toe, toc: toe, sent: toe, elements: [2.656e7, 0.01, 0.96, 1.0, 2.0, 3.0],
            rates: [0.01, 3e-10, -8e-9], motion: [4e-9, 1e-14], harmonics: [[1e-6, 8e-6], [200.0, 50.0], [1e-7, -1e-7]], clock: [0.0; 3], tgd: 0.0, delays: [0.0; 2], accuracy: 0.0, health: 0.0 };
        let date = toe.date.shifted(5000.0);
        for frame in [Inertial::Gcrf, Inertial::Eme2000] {
            let (mut out, mut narrow) = ([[[0.0; 21]; 6]; 2], [[[0.0; 6]; 6]; 2]);
            matrices(&message, frame, &earth, &[toe.date, date], &mut out).unwrap();
            matrices(&message, frame, &earth, &[toe.date, date], &mut narrow).unwrap();
            let start = by_elements(&message.into(), frame, &earth);
            let spin = frame.from_earth(&earth, date);
            let position = |m: Broadcast| { let [x, y, z, ..] = m.states(Lanes([5000.0]))[0]; spin.position(Vector3::new(x, y, z)) };
            let check = |found: [f64; 3], change: &dyn Fn(&mut Broadcast, f64), h: f64| {
                let [mut above, mut below] = [message; 2];
                change(&mut above, h);
                change(&mut below, -h);
                let d = (position(above) - position(below)).scale(0.5 / h);
                let [x, y, z] = found;
                assert!((Vector3::new(x, y, z) - d).norm() < 1e-5 * d.norm(), "{found:?} {d:?}");
            };
            for (j, h) in [10.0, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6].into_iter().enumerate() {
                check(from_fn(|i| (0..6).map(|k| out[1][i][k] * start[k][j]).sum()), &|m, h| m.elements[j] += h, h);
            }
            type Change = fn(&mut Broadcast, f64);
            let changes: [(Change, f64); 12] = [(|m, h| m.toe.seconds += h, 0.1), (|m, h| m.rates[0] += h, 1e-3), (|m, h| m.motion[0] += h, 1e-10), (|m, h| m.motion[1] += h, 1e-14),
                (|m, h| m.rates[1] += h, 1e-10), (|m, h| m.rates[2] += h, 1e-10), (|m, h| m.harmonics[0][0] += h, 1e-6), (|m, h| m.harmonics[0][1] += h, 1e-6), (|m, h| m.harmonics[1][0] += h, 1.0),
                (|m, h| m.harmonics[1][1] += h, 1.0), (|m, h| m.harmonics[2][0] += h, 1e-6), (|m, h| m.harmonics[2][1] += h, 1e-6)];
            for (j, (change, h)) in changes.into_iter().enumerate() { check(from_fn(|i| out[1][i][6 + j]), &change, h); }
            for (wide, narrow) in out[1].iter().zip(narrow[1]) {
                assert_eq!(wide[18..], [0.0; 3]);
                for k in 0..6 { assert!((wide[k] - narrow[k]).abs() <= 1e-9 * narrow[k].abs().max(1e-3)); }
            }
        }
    }
}
