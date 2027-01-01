//! Conversions between the kinds of angle of an orbit for numbers that carry derivatives, which Orekit rounds differently
//! from those for plain numbers.
use super::{Anomaly, A, B};
use crate::errors::{Error, Orekit};
use crate::frames::dual::{Dual, Timed};
use crate::math::fast;
use crate::math::gradient::{Real, Triple};
use crate::math::scalar::Scalar;
use std::f64::consts::{PI, TAU};

/// Numbers for which an iteration can tell when to end.
pub(crate) trait Settling: Timed {
    /// Sum of the sizes of the value and the derivatives.
    fn size(self) -> f64;
    fn is_small(self, base: Self, threshold: f64) -> bool;
    fn plus(self, b: f64) -> Self { self + Self::constant(b) }
}

/// Numbers with first derivatives.
pub(crate) trait Smooth: Settling {
    /// self / b
    fn over_plain(self, b: f64) -> Self;
    fn cbrt(self) -> Self;
    fn tanh(self) -> Self;
    fn sinh_cosh(self) -> (Self, Self);
    fn sinh(self) -> Self;
    fn asinh(self) -> Self;
}

impl Smooth for Dual {
    fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }
    fn cbrt(self) -> Self { let c = fast::cbrt(self.v); self.compose(c, 1.0 / (3.0 * c * c)) }
    fn tanh(self) -> Self { let t = fast::tanh(self.v); self.compose(t, 1.0 - t * t) }
    fn sinh_cosh(self) -> (Self, Self) {
        let (s, c) = fast::sinh_cosh(self.v);
        (self.compose(s, c), self.compose(c, s))
    }
    fn sinh(self) -> Self { self.compose(fast::sinh(self.v), fast::cosh(self.v)) }
    fn asinh(self) -> Self { self.compose(fast::asinh(self.v), 1.0 / (self.v * self.v + 1.0).sqrt()) }
}

impl Settling for Dual {
    fn plus(self, b: f64) -> Self { Self { v: self.v + b, ..self } }
    fn size(self) -> f64 { self.v.abs() + self.d.abs() }
    fn is_small(self, base: Self, threshold: f64) -> bool {
        let small = |x: f64, y: f64| x.abs() <= (y * threshold).abs();
        small(self.v, base.v) && small(self.d, base.d)
    }
}

impl<T: Scalar> Settling for T {
    fn size(self) -> f64 { Scalar::size(self) }
    fn is_small(self, base: Self, threshold: f64) -> bool { Scalar::is_small(self, base, threshold) }
    // leaves derivatives of -0.0
    fn plus(self, b: f64) -> Self { self + b }
}

impl<T: Scalar> Smooth for T {
    fn over_plain(self, b: f64) -> Self { self / b }
    fn cbrt(self) -> Self { Scalar::cbrt(self) }
    fn tanh(self) -> Self { Scalar::tanh(self) }
    fn sinh_cosh(self) -> (Self, Self) { Scalar::sinh_cosh(self) }
    fn sinh(self) -> Self { Scalar::sinh(self) }
    fn asinh(self) -> Self { Scalar::asinh(self) }
}

/// The two sets of elements whose angle starts from a fixed direction; they add terms in a different order.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Origin { Longitude, Latitude }

/// Converts a longitude or latitude argument.
pub(crate) fn argument<T: Settling>(origin: Origin, from: Anomaly, x: T, ex: T, ey: T, to: Anomaly) -> Result<T, Error> {
    use Anomaly::*;
    if from == to { return Ok(x); }
    let eccentric = match from {
        Mean => argument_from_mean(origin, ex, ey, x)?,
        Eccentric => x,
        True => {
            let (s, c) = x.sin_cos();
            let open = root(ex, ey).plus(1.0);
            let width = if origin == Origin::Longitude { open + ex * c + ey * s } else { open + (ex * c + ey * s) };
            x + (ey * c - ex * s).over(width).atan() * 2.0
        }
    };
    if to == Eccentric { return Ok(eccentric); }
    let (s, c) = eccentric.sin_cos();
    Ok(match (to, origin) {
        (Mean, Origin::Longitude) => eccentric - ex * s + ey * c,
        (Mean, Origin::Latitude) => eccentric - (ex * s - ey * c),
        _ => eccentric + (ex * s - ey * c).over(root(ex, ey).plus(1.0) - ex * c - ey * s).atan() * 2.0,
    })
}

fn root<T: Settling>(ex: T, ey: T) -> T { (-ex.square() - ey.square()).plus(1.0).root() }

fn argument_from_mean<T: Settling>(origin: Origin, ex: T, ey: T, mean: T) -> Result<T, Error> {
    let (mut x, mut ahead) = (mean, T::ZERO);
    for _ in 0..50 {
        let (s, c) = x.sin_cos();
        let f2 = ex * s - ey * c;
        let f1 = if origin == Origin::Longitude { -(ex * c + ey * s) } else { -ex * c - ey * s }.plus(1.0);
        let f0 = ahead - f2;
        let f12 = f1 * 2.0;
        let shift = (f0 * f12).over(f1 * f12 - f0 * f2);
        ahead = ahead - shift;
        x = mean + ahead;
        if shift.size() <= 1.0e-11 || shift.is_small(ahead, 1.0e-13) { return Ok(x); }
    }
    Err(no_argument(origin))
}

/// The steps of a search that Orekit gives up, and those of its series for a hyperbola, which ends after so many if it deals with what is not a number.
const STEPS: [usize; 2] = [50, 1_000_000];

/// Kepler's equation for this argument has no solution that Orekit finds.
#[cold]
pub(crate) fn no_argument(origin: Origin) -> Error {
    Error::new(if origin == Origin::Longitude { Orekit::UnableToComputeEccentricLongitudeArgument } else { Orekit::UnableToComputeEccentricLatitudeArgument }, [STEPS[0].into()])
}

/// The same for the anomaly of a hyperbola.
#[cold]
pub(crate) fn no_hyperbola() -> Error { Error::new(Orekit::UnableToComputeHyperbolicEccentricAnomaly, [STEPS[1].into()]) }

/// The same for the change of the eccentric anomaly with time.
#[cold]
pub(crate) fn no_change(open: bool) -> Error {
    Error::new(if open { Orekit::UnableToComputeHyperbolicEccentricAnomaly } else { Orekit::UnableToComputeEllipticEccentricAnomaly }, [STEPS[0].into()])
}

/// Converts an anomaly; above an eccentricity of 1 the orbit is hyperbolic. Not a number if the equation of a hyperbola cannot be solved.
pub(crate) fn anomaly<T: Smooth>(from: Anomaly, x: T, e: T, to: Anomaly) -> T { anomaly_on(e.value() > 1.0, from, x, e, to).unwrap_or(T::constant(f64::NAN)) }

/// The same for an ellipse or, if it is open, a hyperbola, whose equation may have no solution.
pub(crate) fn anomaly_on<T: Smooth>(open: bool, from: Anomaly, x: T, e: T, to: Anomaly) -> Result<T, Error> {
    use Anomaly::*;
    if from == to { return Ok(x); }
    let beta = || e.over((-e.square()).plus(1.0).root().plus(1.0));
    let eccentric = match from {
        Eccentric => x,
        Mean if open => hyperbolic_from_mean(e, x)?,
        Mean => eccentric_from_mean(e, x),
        True => {
            let (s, c) = x.sin_cos();
            if open { ((e.square().plus(-1.0)).root() * s).over((e * c).plus(1.0)).asinh() }
                else { let beta = beta(); x - (beta * s).over((beta * c).plus(1.0)).atan() * 2.0 }
        }
    };
    Ok(match to {
        Eccentric => eccentric,
        Mean if open => e * eccentric.sinh() - eccentric,
        Mean => eccentric - e * eccentric.sin_cos().0,
        True if open => (e.plus(1.0).over(e.plus(-1.0)).root() * (eccentric * 0.5).tanh()).atan() * 2.0,
        True => {
            let (s, c) = eccentric.sin_cos();
            let beta = beta();
            eccentric + (beta * s).over(-(beta * c).plus(-1.0)).atan() * 2.0
        }
    })
}

fn eccentric_from_mean<T: Smooth>(e: T, mean: T) -> T {
    let m = mean.plus(-(mean.plus(PI).over_plain(TAU).value().floor() * TAU));
    let mut x = if m.value().abs() < 1.0 / 6.0 {
        if m.value().abs() < f64::MIN_POSITIVE { m } else { m + e * ((m * 6.0).cbrt() - m) }
    } else if m.value() < 0.0 {
        let w = m.plus(PI);
        m + e * ((w * A).over((-w).plus(B)).plus(-PI) - m)
    } else {
        let w = (-m).plus(PI);
        m + e * (-(w * A).over((-w).plus(B)) - m).plus(PI)
    };
    let e1 = (-e).plus(1.0);
    let safe = e1.value() + x.value() * x.value() / 6.0 >= 0.1;
    for _ in 0..2 {
        let (s, c) = x.sin_cos();
        let (fdd, fddd) = (e * s, e * c);
        let (f, fd) = if safe { (x - fdd - m, (-fddd).plus(1.0)) } else {
            let s = (x * 0.5).sin_cos().0;
            (minus_e_sin(e, x) - m, e1 + e * s.square() * 2.0)
        };
        let dee = (f * fd).over(f * fdd * 0.5 - fd.square());
        let w = fd + dee * (fdd + dee * fddd.over_plain(3.0)) * 0.5;
        let fd = fd + dee * (fdd + dee * fddd * 0.5);
        x = x - (f - dee * (fd - w)).over(fd);
    }
    x + mean - m
}

/// x - e sin(x) without cancellation.
fn minus_e_sin<T: Smooth>(e: T, x: T) -> T {
    let mut sum = (-e).plus(1.0) * x.sin_cos().0;
    let square = -x.square();
    let (mut term, mut d) = (x, 0.0);
    loop {
        d += 2.0;
        term = term * square.over_plain(d * (d + 1.0));
        let last = sum;
        sum = sum - term;
        if sum.value() == last.value() || sum.value().is_nan() { return sum; }
    }
}

fn hyperbolic_from_mean<T: Smooth>(e: T, mean: T) -> Result<T, Error> {
    let l = mean.over(e);
    // with derivatives, it is not zero
    if l.size() == 0.0 { return Ok(T::ZERO); }
    let g = e.inverse();
    let g1 = T::ONE - g;
    let cl = l.square().plus(1.0).root();
    let al = l.asinh();
    let w = (g.square() * al).over(cl * cl * cl);
    let s = T::ONE - g.over(cl);
    let mut s = l + (g * al).over((s.square() * s + w * l * (T::constant(1.5) - T::constant(4.0).over_plain(3.0) * g)).cbrt());
    for _ in 0..2 {
        let s0 = s.square();
        let s1 = s0.plus(1.0);
        let s2 = s1.root();
        let s3 = s1 * s2;
        let fdd = (g * s).over(s3);
        let fddd = (g * (T::ONE - s0 * 2.0)).over(s1 * s3);
        let (f, fd) = if (s0.over_plain(6.0) + g1).value() >= 0.5 { (s - g * s.asinh() - l, T::ONE - g.over(s2)) } else {
            let t = s.over((s * s).plus(1.0).root().plus(1.0));
            let square = t.square();
            let mut x = s * (g1 + g * square);
            let (mut term, mut odd) = (g * 2.0 * t, 1.0);
            loop {
                odd += 2.0;
                term = term * square;
                let last = x;
                x = x - term.over(T::constant(odd));
                if x.value() == last.value() { break; }
                if x.value().is_nan() { return Err(no_hyperbola()); }
            }
            (x - l, (s0.over(s2.plus(1.0)) + g1).over(s2))
        };
        let ds = (f * fd).over(f * 0.5 * fdd - fd * fd);
        let next = s + ds;
        if s.value() == next.value() { break; }
        let f = f + ds * (fd + ds * (fdd + ds.over(T::constant(3.0)) * fddd) * 0.5);
        let fd = fd + ds * (fdd + ds * 0.5 * fddd);
        s = next - f.over(fd);
    }
    Ok(s.asinh())
}

/// Newton's method for a change of eccentric anomaly.
fn solve<T: Smooth>(open: bool, mut x: T, step: impl Fn(T) -> T) -> Result<T, Error> {
    for _ in 0..50 {
        let d = step(x);
        x = x - d;
        if d.size() <= 1e-10 || d.is_small(x, 1e-13) { return Ok(x); }
    }
    Err(no_change(open))
}

/// Change of the eccentric anomaly of an ellipse for a change of its mean anomaly.
fn ellipse_ahead<T: Smooth>(s0: T, c0: T, mean: T) -> Result<T, Error> {
    solve(false, mean, |x| {
        let (s, c) = x.sin_cos();
        (x + s0 * (-c).plus(1.0) - c0 * s - mean).over((s0 * s - c0 * c).plus(1.0))
    })
}

/// The same for a hyperbola.
fn hyperbola_ahead<T: Smooth>(s0: T, c0: T, mean: T) -> Result<T, Error> {
    /// Largest hyperbolic sine to start from.
    const LARGEST: f64 = 1.0e3;
    let start = mean.sinh();
    let start = if start.value().abs() > LARGEST { T::constant(LARGEST.copysign(mean.value())) } else { start };
    solve(true, start, |s| {
        let c = (s * s).plus(1.0).root();
        (s.asinh() + s0 * (-c).plus(1.0) - c0 * s + mean).over(c.inverse() - (s0 * s).over(c) - c0)
    }).map(T::asinh)
}

/// Two-body motion with numbers that carry derivatives.
pub(crate) fn kepler_ahead<T: Real + Smooth>(p: Triple<T>, v: Triple<T>, mu: T, dt: f64) -> Result<(Triple<T>, Triple<T>), Error> { kepler_ahead_by(p, v, mu, |n| n * dt) }

/// The same for a time that `ahead` multiplies the mean motion by.
pub(crate) fn kepler_ahead_by<T: Real + Smooth>(p: Triple<T>, v: Triple<T>, mu: T, ahead: impl Fn(T) -> T) -> Result<(Triple<T>, Triple<T>), Error> {
    let r = p.norm();
    let a = r / (-(r * v.norm_sq() / mu)).plus(2.0);
    let open = !(a.value() >= 0.0);
    let size = if open { -a } else { a };
    let sigma = p.dot(v) / mu.sqrt();
    let c0 = (-(r / a)).plus(1.0);
    let s0 = sigma / size.sqrt();
    let mean = ahead((mu / (size * size * size)).sqrt());
    let (s, c) = if open { hyperbola_ahead(s0, c0, mean)?.sinh_cosh() } else { ellipse_ahead(s0, c0, mean)?.sin_cos() };
    let rest = (-c).plus(1.0);
    let f = (-(a / r * rest)).plus(1.0);
    let g = a * sigma / mu.sqrt() * rest + r * (size / mu).sqrt() * s;
    let q = Triple::combine([f, g], [p, v]);
    let r1 = q.norm();
    let (df, dg) = (-((mu * size).sqrt() / (r1 * r) * s), (-(a / r1 * rest)).plus(1.0));
    Ok((q, Triple::combine([df, dg], [p, v])))
}
