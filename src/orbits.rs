//! Orbital elements and two-body motion.
pub(crate) mod argument;
pub(crate) mod cartesian;
mod any;
mod blend;
mod circular;
mod equinoctial;
pub mod field;
mod keplerian_partials;
pub mod walker;
mod orbit;
pub(crate) mod smooth;
pub use blend::{blend, field_blend};
pub use circular::Circular;
pub use equinoctial::Equinoctial;
pub use orbit::Orbit;
pub(crate) use orbit::is_fall;

use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::fast::{self, asinh, atan, atan2, cbrt, normalize_angle, sin, sin_cos, sinh, tanh};
use crate::math::lanes::{sum_of_products, Lanes};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

/// Which angle gives the position along the orbit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Anomaly { Mean, Eccentric, True }

impl Anomaly {
    pub fn from_id(id: i32) -> Option<Self> { [Self::Mean, Self::Eccentric, Self::True].get(usize::try_from(id).ok()?).copied() }
}

/// Converts an anomaly (rad) between kinds for eccentricity `e`; above 1 the orbit is hyperbolic.
pub fn convert_anomaly(from: Anomaly, value: f64, e: f64, to: Anomaly) -> f64 {
    use Anomaly::*;
    if from == to { return value; }
    let open = e > 1.0;
    let eccentric = match from {
        Eccentric => value,
        Mean if open => hyperbolic_from_mean(e, value),
        Mean => eccentric_from_mean(e, value),
        True => {
            let (s, c) = sin_cos(value);
            if open { asinh((e * e - 1.0).sqrt() * s / (1.0 + e * c)) } else { eccentric_from_true(e, value, (s, c)) }
        }
    };
    match to {
        Eccentric => eccentric,
        Mean if open => e * sinh(eccentric) - eccentric,
        Mean => eccentric - e * sin(eccentric),
        True if open => 2.0 * atan(((e + 1.0) / (e - 1.0)).sqrt() * tanh(0.5 * eccentric)),
        True => {
            let beta = e / (1.0 + ((1.0 - e) * (1.0 + e)).sqrt());
            let (s, c) = sin_cos(eccentric);
            eccentric + 2.0 * atan(beta * s / (1.0 - beta * c))
        }
    }
}

fn eccentric_from_true(e: f64, value: f64, (s, c): (f64, f64)) -> f64 {
    let beta = e / (1.0 + (1.0 - e * e).sqrt());
    value - 2.0 * atan(beta * s / (1.0 + beta * c))
}

// constants of the starting value for Kepler's equation
const K1: f64 = 3.0 * PI + 2.0;
const K2: f64 = PI - 1.0;
const K3: f64 = 6.0 * PI - 1.0;
const A: f64 = 3.0 * K2 * K2 / K1;
const B: f64 = K3 * K3 / (6.0 * K1);

/// Solves Kepler's equation with a good start and two corrections of high order (Odell and Gooding, 1986).
fn eccentric_from_mean(e: f64, mean: f64) -> f64 {
    let m = normalize_angle(mean, 0.0);
    let mut x = if m.abs() < 1.0 / 6.0 {
        m + e * (cbrt(6.0 * m) - m)
    } else if m < 0.0 {
        let w = PI + m;
        m + e * (A * w / (B - w) - PI - m)
    } else {
        let w = PI - m;
        m + e * (PI - A * w / (B - w) - m)
    };
    let e1 = 1.0 - e;
    // near perigee of a very eccentric orbit, E - e sin(E) loses digits
    let safe = e1 + x * x / 6.0 >= 0.1;
    for _ in 0..2 {
        let (s, c) = sin_cos(x);
        let (fdd, fddd) = (e * s, e * c);
        let (f, fd) = if safe { ((x - fdd) - m, 1.0 - fddd) } else {
            let s = sin(0.5 * x);
            (minus_e_sin(e, x) - m, e1 + 2.0 * e * s * s)
        };
        let dee = f * fd / (0.5 * f * fdd - fd * fd);
        let w = fd + 0.5 * dee * (fdd + dee * fddd / 3.0);
        let fd = fd + dee * (fdd + 0.5 * dee * fddd);
        x -= (f - dee * (fd - w)) / fd;
    }
    x + (mean - m)
}

/// x - e sin(x) without cancellation.
fn minus_e_sin(e: f64, x: f64) -> f64 {
    let mut sum = (1.0 - e) * sin(x);
    let square = -x * x;
    let (mut term, mut d) = (x, 0.0);
    loop {
        d += 2.0;
        term *= square / (d * (d + 1.0));
        let last = sum;
        sum -= term;
        if sum == last || sum.is_nan() { return sum; }
    }
}

/// The hyperbolic Kepler equation (Gooding and Odell, 1988).
fn hyperbolic_from_mean(e: f64, mean: f64) -> f64 {
    let l = mean / e;
    if l == 0.0 { return 0.0; }
    let g = 1.0 / e;
    let g1 = 1.0 - g;
    let cl = (1.0 + l * l).sqrt();
    let al = asinh(l);
    let w = g * g * al / (cl * cl * cl);
    let s = 1.0 - g / cl;
    let mut s = l + g * al / cbrt(s * s * s + w * l * (1.5 - (4.0 / 3.0) * g));
    for _ in 0..2 {
        let s0 = s * s;
        let s1 = s0 + 1.0;
        let s2 = s1.sqrt();
        let s3 = s1 * s2;
        let fdd = g * s / s3;
        let fddd = g * (1.0 - 2.0 * s0) / (s1 * s3);
        let (f, fd) = if s0 / 6.0 + g1 >= 0.5 { ((s - g * asinh(s)) - l, 1.0 - g / s2) } else {
            let t = s / (1.0 + (1.0 + s * s).sqrt());
            let square = t * t;
            let mut x = s * (g1 + g * square);
            let mut term = 2.0 * g * t;
            let mut odd = 1.0;
            loop {
                odd += 2.0;
                term *= square;
                let last = x;
                x -= term / odd;
                if x == last || x.is_nan() { break; }
            }
            (x - l, (s0 / (s2 + 1.0) + g1) / s2)
        };
        let ds = f * fd / (0.5 * f * fdd - fd * fd);
        let next = s + ds;
        if s == next { break; }
        let f = f + ds * (fd + 0.5 * ds * (fdd + ds / 3.0 * fddd));
        let fd = fd + ds * (fdd + 0.5 * ds * fddd);
        s = next - f / fd;
    }
    asinh(s)
}

/// Orbital elements: five constants of two-body motion and an angle of some kind along the orbit.
pub trait Elements: Copy {
    fn new(elements: [f64; 6], kind: Anomaly) -> Self;
    fn elements(&self) -> [f64; 6];
    /// What Orekit says if it does not build the orbit.
    fn check(&self) -> Result<(), Error>;
    /// Whether Orekit refuses to build the orbit.
    fn refused(&self) -> bool { self.check().is_err() }
    /// The angle converted to another kind.
    fn angle(&self, kind: Anomaly) -> f64;
    /// Elements of the orbit through a position and velocity, for central attraction `mu`, if these elements can
    /// describe it.
    fn from_state(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Result<Self, Error>;
    /// The same, rounded as when Orekit converts a `CartesianOrbit` instead of coordinates.
    fn from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Result<Self, Error> { Self::from_state(p, v, mu, kind) }
    fn position_velocity(&self, mu: f64) -> (Vector3, Vector3);
    /// What Orekit makes of a `CartesianOrbit`: elements with the kind of angle it keeps, and the position and velocity it then gives.
    fn converted(p: Vector3, v: Vector3, mu: f64) -> Result<(Self, [Vector3; 2]), Error> {
        let k = Self::from_cartesian_orbit(p, v, mu, Anomaly::True)?;
        let (p, v) = k.position_velocity(mu);
        Ok((k, [p, v]))
    }
    /// The same orbit `dt` seconds later, with the kind of angle Orekit then uses.
    fn shifted(&self, mu: f64, dt: f64) -> Self;
    /// What Orekit says if its search for the angle that belongs to a mean one has no result.
    fn unsolved() -> Error;
    fn response(&self, mu: f64) -> Response;
    /// Partial derivatives with this kind of angle, given the position and velocity of these elements.
    fn jacobian(&self, kind: Anomaly, mu: f64, p: Vector3, v: Vector3) -> Partials;
    /// The same for the orbit through a position and velocity, rounded as when Orekit converts a `CartesianOrbit`.
    fn jacobian_from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Result<Partials, Error> {
        let k = Self::from_cartesian_orbit(p, v, mu, Anomaly::True)?;
        let (p, v) = k.position_velocity(mu);
        Ok(k.jacobian(kind, mu, p, v))
    }
}

/// Partial derivatives of each element with respect to position and to velocity.
#[derive(Clone, Copy, Debug)]
pub struct Partials { pub position: [Vector3; 6], pub velocity: [Vector3; 6] }

impl Partials {
    /// Replaces the mean argument by another kind; `at` gives the sine and cosine of the eccentric one.
    fn with_argument(mut self, kind: Anomaly, ex: f64, ey: f64, at: impl FnOnce() -> (f64, f64)) -> Self {
        if kind != Anomaly::Mean {
            let at = at();
            for half in [&mut self.position, &mut self.velocity] { half[5] = argument::partials(kind, ex, ey, at, [half[1], half[2], half[5]]); }
        }
        self
    }

    /// One row for each element; columns for x, y, z, vx, vy, vz.
    pub fn matrix(&self) -> [[f64; 6]; 6] {
        std::array::from_fn(|i| { let (p, v) = (self.position[i], self.velocity[i]); [p.x, p.y, p.z, v.x, v.y, v.z] })
    }
}

/// What integrating elements needs to know at one point of an orbit.
#[derive(Clone, Copy, Debug)]
pub struct Response {
    pub position: Vector3,
    pub velocity: Vector3,
    /// Partial derivatives of each element with respect to velocity.
    pub partials: [Vector3; 6],
    /// Rate of the angle in two-body motion (rad/s).
    pub rate: f64,
}

/// What Orekit says of circular and equinoctial elements for an orbit that is not closed, from this class of its orbits.
#[cold]
pub(crate) fn not_closed(class: &str) -> Error { Error::new(Orekit::HyperbolicOrbitNotHandledAs, [format!("org.orekit.orbits.{class}").into()]) }

/// For a semi-major axis and an eccentricity that do not belong to the same kind of orbit.
#[cold]
pub(crate) fn wrong_conic(a: f64, e: f64) -> Error { Error::new(Orekit::OrbitAEMismatchWithConicType, [a.into(), e.into()]) }

#[cold]
pub(crate) fn negative_eccentricity(e: f64) -> Error { Error::new(Orekit::InvalidParameterRange, ["eccentricity".into(), e.into(), 0.0.into(), f64::INFINITY.into()]) }

/// For a true anomaly that a hyperbola does not reach.
#[cold]
pub(crate) fn beyond_hyperbola(truth: f64, e: f64) -> Error {
    let most = fast::acos(-1.0 / e);
    Error::new(Orekit::OrbitAnomalyOutOfHyperbolicRange, [truth.into(), e.into(), (-most).into(), most.into()])
}

/// For the angle of Cartesian coordinates, for which Orekit has no function.
#[cold]
pub(crate) fn no_angle() -> Error { Error::unchecked("Cartesian coordinates have no angle") }

/// Mean motion (rad/s).
pub(crate) fn mean_motion(a: f64, mu: f64) -> f64 { let a = a.abs(); (mu / a).sqrt() / a }

/// Keplerian elements: semi-major axis (m, negative for a hyperbola), eccentricity, inclination, argument of
/// perigee, right ascension of the ascending node and anomaly (rad).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Keplerian { pub a: f64, pub e: f64, pub i: f64, pub perigee: f64, pub node: f64, pub anomaly: f64, pub kind: Anomaly }

impl Keplerian {
    /// The same with the mean anomaly.
    pub(crate) fn with_mean(self) -> Self { Self { anomaly: self.angle(Anomaly::Mean), kind: Anomaly::Mean, ..self } }

    /// Position and velocity where the sines and cosines of the node, perigee and inclination are given, and of the
    /// eccentric anomaly for an ellipse or the true anomaly for a hyperbola.
    fn place(&self, mu: f64, directions: [(f64, f64); 3], (s, c): (f64, f64)) -> (Vector3, Vector3) {
        let axes = axes(directions);
        let (a, e) = (self.a, self.e);
        let (p, v) = if a > 0.0 {
            let width = ((1.0 - e) * (1.0 + e)).sqrt();
            let factor = (mu / a).sqrt() / (1.0 - e * c);
            ([a * (c - e), a * s * width], [-s * factor, c * width * factor])
        } else {
            let f = a * (1.0 - e * e);
            let (r, speed) = (f / (1.0 + e * c), (mu / f).sqrt());
            ([r * c, r * s], [-speed * s, speed * (e + c)])
        };
        (Vector3::combine(p, axes), Vector3::combine(v, axes))
    }

    fn directions(&self) -> [(f64, f64); 3] { [sin_cos(self.node), sin_cos(self.perigee), sin_cos(self.i)] }
}

/// Unit vectors towards perigee and 90 degrees ahead of it.
fn axes([(sr, cr), (sp, cp), (si, ci)]: [(f64, f64); 3]) -> [Vector3; 2] {
    let (crcp, crsp, srcp, srsp) = (cr * cp, cr * sp, sr * cp, sr * sp);
    [Vector3::new(crcp - ci * srsp, srcp + ci * crsp, si * sp), Vector3::new(-crsp - ci * srcp, -srsp + ci * crcp, si * cp)]
}

impl Elements for Keplerian {
    fn unsolved() -> Error { smooth::no_hyperbola() }
    fn converted(p: Vector3, v: Vector3, mu: f64) -> Result<(Self, [Vector3; 2]), Error> { Ok((Self::from_cartesian_orbit(p, v, mu, Anomaly::Eccentric)?, [p, v])) }
    fn new([a, e, i, perigee, node, anomaly]: [f64; 6], kind: Anomaly) -> Self { Self { a, e, i, perigee, node, anomaly, kind } }
    fn elements(&self) -> [f64; 6] { [self.a, self.e, self.i, self.perigee, self.node, self.anomaly] }
    fn angle(&self, kind: Anomaly) -> f64 { convert_anomaly(self.kind, self.anomaly, self.e, kind) }

    fn check(&self) -> Result<(), Error> {
        let (a, e) = (self.a, self.e);
        if a * (1.0 - e) < 0.0 { return Err(wrong_conic(a, e)); }
        if e < 0.0 { return Err(negative_eccentricity(e)); }
        // Orekit takes a semi-major axis that is not a number for one of a hyperbola here
        if a <= 0.0 || a.is_nan() {
            // at an eccentricity of 1 the semi-major axis decides which equation holds: that of a hyperbola leads to its very end, and that of an ellipse to the far end of the same turn
            let truth = if e != 1.0 || self.kind == Anomaly::True || self.anomaly == 0.0 { self.angle(Anomaly::True) } else if a < 0.0 { PI.copysign(self.anomaly) } else { PI * (2.0 * (self.anomaly / (2.0 * PI)).floor() + 1.0) };
            if 1.0 + e * fast::cos(truth) <= 0.0 { return Err(beyond_hyperbola(truth, e)); }
        }
        Ok(())
    }

    fn from_state(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Result<Self, Error> {
        let up = Vector3::new(0.0, 0.0, 1.0);
        let momentum = p.cross(v);
        let m2 = momentum.norm_sq();
        // straight up or down
        if m2 == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }
        let i = momentum.angle(up);
        let node = up.cross(momentum).alpha();
        let r = p.norm_sq().sqrt();
        let energy = r * v.norm_sq() / mu;
        let a = r / (2.0 - energy);
        let mu_a = mu * a;
        let c = energy - 1.0;
        let (e, eccentric) = if a > 0.0 {
            let s = p.dot(v) / mu_a.sqrt();
            ((s * s + c * c).sqrt(), atan2(s, c))
        } else {
            let s = p.dot(v) / (-mu_a).sqrt();
            ((1.0 - m2 / mu_a).sqrt(), fast::log((c + s) / (c - s)) / 2.0)
        };
        let towards_node = Vector3::from_angles(node, 0.0);
        let x = p.dot(towards_node);
        let y = p.dot(momentum.cross(towards_node)) / m2.sqrt();
        let truth = convert_anomaly(Anomaly::Eccentric, eccentric, e, Anomaly::True);
        let anomaly = if kind == Anomaly::True { truth } else { convert_anomaly(Anomaly::Eccentric, eccentric, e, kind) };
        Ok(Self { a, e, i, perigee: atan2(y, x) - truth, node, anomaly, kind })
    }

    fn jacobian(&self, kind: Anomaly, mu: f64, p: Vector3, v: Vector3) -> Partials {
        let ellipse = self.a > 0.0;
        let mut partials = if ellipse { keplerian_partials::ellipse(self, mu, p, v, sin_cos(self.i), sin_cos(self.perigee)) }
            else { keplerian_partials::hyperbola::<true>(self, mu, p, v, sin_cos(self.i)) };
        if kind == Anomaly::Mean { return partials; }
        let eccentric = self.angle(Anomaly::Eccentric);
        for half in [&mut partials.position, &mut partials.velocity] {
            let [e, t] = if ellipse { keplerian_partials::ellipse_anomalies(self.e, sin_cos(eccentric), half[5], half[1]) }
                else { keplerian_partials::hyperbola_anomalies(self.e, eccentric, half[5], half[1]) };
            half[5] = if kind == Anomaly::Eccentric { e } else { t };
        }
        partials
    }

    fn jacobian_from_cartesian_orbit(p: Vector3, v: Vector3, mu: f64, kind: Anomaly) -> Result<Partials, Error> {
        Ok(Self::from_state(p, v, mu, Anomaly::Eccentric)?.jacobian(kind, mu, p, v))
    }

    fn position_velocity(&self, mu: f64) -> (Vector3, Vector3) {
        let kind = if self.a > 0.0 { Anomaly::Eccentric } else { Anomaly::True };
        self.place(mu, self.directions(), sin_cos(self.angle(kind)))
    }

    fn shifted(&self, mu: f64, dt: f64) -> Self {
        if dt == 0.0 { return *self; }
        Self { anomaly: self.angle(Anomaly::Mean) + mean_motion(self.a, mu) * dt, kind: Anomaly::Mean, ..*self }
    }

    fn response(&self, mu: f64) -> Response {
        let (e, kind, ellipse) = (self.e, self.kind, self.a > 0.0);
        let directions = self.directions();
        let truth = if ellipse && kind == Anomaly::Mean { (f64::NAN, f64::NAN) } else { sin_cos(self.angle(Anomaly::True)) };
        let eccentric = if ellipse && kind == Anomaly::True { eccentric_from_true(e, self.anomaly, truth) } else { self.angle(Anomaly::Eccentric) };
        let at = if ellipse { sin_cos(eccentric) } else { truth };
        let (position, velocity) = self.place(mu, directions, at);
        let [_, perigee, inclination] = directions;
        let mut partials = if ellipse { keplerian_partials::ellipse(self, mu, position, velocity, inclination, perigee).velocity }
            else { keplerian_partials::hyperbola::<false>(self, mu, position, velocity, inclination).velocity };
        let n = mean_motion(self.a, mu);
        if kind == Anomaly::Mean { return Response { position, velocity, partials, rate: n }; }
        let anomalies = if ellipse { keplerian_partials::ellipse_anomalies(e, at, partials[5], partials[1]) }
            else { keplerian_partials::hyperbola_anomalies(e, eccentric, partials[5], partials[1]) };
        let open = (1.0 - e * e).abs();
        let k = 1.0 + e * truth.1;
        let rate;
        (partials[5], rate) = if kind == Anomaly::Eccentric { (anomalies[0], n * k / open) } else { (anomalies[1], n * k * k / (open * open.sqrt())) };
        Response { position, velocity, partials, rate }
    }
}

/// States (x, y, z, vx, vy, vz) of many orbits, each with its own start, at many dates: `out` holds all dates of the
/// first orbit, then of the second and so on.
pub fn propagate_kepler(orbits: &[(Epoch, Keplerian)], mu: f64, dates: &[Epoch], out: &mut [[f64; 6]], threads: usize) {
    if dates.is_empty() { return; }
    let share = orbits.len().div_ceil(threads.max(1)).max(1);
    std::thread::scope(|s| {
        for (orbits, out) in orbits.chunks(share).zip(out.chunks_mut(share * dates.len())) {
            let mut work = move || for ((start, k), row) in orbits.iter().zip(out.chunks_mut(dates.len())) { one_orbit(*start, k, mu, dates, row); };
            if threads > 1 { s.spawn(work); } else { work(); }
        }
    });
}

fn one_orbit(start: Epoch, k: &Keplerian, mu: f64, dates: &[Epoch], out: &mut [[f64; 6]]) {
    let mean = Keplerian { anomaly: k.angle(Anomaly::Mean), kind: Anomaly::Mean, ..*k };
    let mut done = 0;
    if k.a > 0.0 {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            #[target_feature(enable = "avx2")]
            fn avx2(start: Epoch, k: &Keplerian, mu: f64, dates: &[Epoch], out: &mut [[f64; 6]]) -> usize { ellipse::<4>(start, k, mu, dates, out) }
            // SAFETY: AVX2 was detected
            done = unsafe { avx2(start, &mean, mu, dates, out) };
        }
        if done == 0 { done = ellipse::<4>(start, &mean, mu, dates, out); }
    }
    for (&d, o) in dates.iter().zip(out).skip(done) {
        let (p, v) = mean.shifted(mu, d.since(start)).position_velocity(mu);
        *o = [p.x, p.y, p.z, v.x, v.y, v.z];
    }
}

/// `position_velocity` for `W` dates at a time; returns how many dates were done.
#[inline(always)]
fn ellipse<const W: usize>(start: Epoch, k: &Keplerian, mu: f64, dates: &[Epoch], out: &mut [[f64; 6]]) -> usize {
    let [u, v] = axes(k.directions());
    let (a, e, n) = (k.a, k.e, mean_motion(k.a, mu));
    let width = ((1.0 - e) * (1.0 + e)).sqrt();
    let speed = (mu / a).sqrt();
    for (dates, out) in dates.chunks_exact(W).zip(out.chunks_exact_mut(W)) {
        let mean = k.anomaly + n * Lanes::<W>(std::array::from_fn(|i| dates[i].since(start)));
        let (s, c) = eccentric_lanes(e, mean).sin_cos();
        let factor = speed / (1.0 - e * c);
        let (x, y) = (a * (c - e), a * s * width);
        let (dx, dy) = (-s * factor, c * width * factor);
        let r = [sum_of_products(x, u.x, y, v.x), sum_of_products(x, u.y, y, v.y), sum_of_products(x, u.z, y, v.z),
            sum_of_products(dx, u.x, dy, v.x), sum_of_products(dx, u.y, dy, v.y), sum_of_products(dx, u.z, dy, v.z)];
        for (i, o) in out.iter_mut().enumerate() { *o = std::array::from_fn(|j| r[j].0[i]); }
    }
    dates.len() / W * W
}

/// `eccentric_from_mean` for `W` anomalies.
#[inline(always)]
fn eccentric_lanes<const W: usize>(e: f64, mean: Lanes<W>) -> Lanes<W> {
    let m = mean.normalize_angle(0.0);
    let near = m.abs().lt(Lanes::splat(1.0 / 6.0));
    let left = m.lt(Lanes::splat(0.0));
    let w = left.pick(PI + m, PI - m);
    let q = A * w / (B - w);
    let mut x = m + e * left.pick(q - PI - m, PI - q - m);
    if near.any() {
        let small = Lanes(std::array::from_fn(|i| if m.0[i].abs() < 1.0 / 6.0 { cbrt(6.0 * m.0[i]) } else { 0.0 }));
        x = near.pick(m + e * (small - m), x);
    }
    let e1 = 1.0 - e;
    if !Lanes::splat(0.1).le(e1 + x * x / 6.0).all() { return mean.map(|v| eccentric_from_mean(e, v)); }
    for _ in 0..2 {
        let (s, c) = x.sin_cos();
        let (fdd, fddd) = (e * s, e * c);
        let (f, fd) = ((x - fdd) - m, 1.0 - fddd);
        let dee = f * fd / (0.5 * f * fdd - fd * fd);
        let w = fd + 0.5 * dee * (fdd + dee * fddd / 3.0);
        let fd = fd + dee * (fdd + 0.5 * dee * fddd);
        x = x - (f - dee * (fd - w)) / fd;
    }
    x + (mean - m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn elements_survive_a_round_trip() {
        let mu = 3.986004418e14;
        for (a, e) in [(7e6, 0.001), (2.6e7, 0.7), (-3e7, 1.4)] {
            let k = Keplerian::new([a, e, 0.9, 0.4, 1.1, 0.3], Anomaly::True);
            let (p, v) = k.position_velocity(mu);
            let back = Keplerian::from_state(p, v, mu, Anomaly::True).unwrap();
            for (x, y) in k.elements().into_iter().zip(back.elements()) { assert!((x - y).abs() < 1e-10 * x.abs().max(1.0), "{x} {y}"); }
        }
    }

    #[test]
    fn mean_anomaly_solves_keplers_equation() {
        for e in [0.0, 0.3, 0.9, 0.999, 1.001, 3.0] {
            for i in -20..=20 {
                let m = i as f64 * 0.3;
                let x = convert_anomaly(Anomaly::Mean, m, e, Anomaly::Eccentric);
                assert!((convert_anomaly(Anomaly::Eccentric, x, e, Anomaly::Mean) - m).abs() < 1e-13 * (1.0 + m.abs()));
            }
        }
    }

    #[test]
    fn an_eccentricity_of_1_is_the_end_of_a_hyperbola_and_no_error_of_an_ellipse() {
        for m in [-400.0, -0.7, 1e-4, 0.3, 90.0] {
            let check = |a| Keplerian::new([a, 1.0, 0.9, 0.4, 1.1, m], Anomaly::Mean).check();
            assert!(check(-3e7).unwrap_err().is(Orekit::OrbitAnomalyOutOfHyperbolicRange));
            assert!(check(3e7).is_ok());
            // as Orekit says with an axis that is not a number, for which it solves the equation of an ellipse
            let far = PI * if m < 0.0 { if m < -1.0 { -127.0 } else { -1.0 } } else if m > 1.0 { 29.0 } else { 1.0 };
            assert_eq!(check(f64::NAN).unwrap_err(), beyond_hyperbola(far, 1.0), "{m}");
        }
    }
}
