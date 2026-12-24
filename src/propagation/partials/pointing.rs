//! Derivatives of the attitude laws that point at the ground. Orekit writes the ellipsoid a second time for them, and the
//! two differ in the last bits.
use crate::attitude::{towards, Attitude};
use crate::ellipsoid::Ellipsoid;
use crate::forces::Satellite;
use crate::math::fast::{atan, scalb, sin_cos};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use crate::lof::Number;
use std::array::from_fn;
use std::f64::consts::PI;

/// Quaternion from GCRF to the axes of a satellite, whose first six variables are position and velocity; `to_earth` leads to the Earth-fixed frame, if
/// the attitude depends on that. `moving` as Orekit computes it together with its rate, which is so only for the satellite in `EpochDerivativesEquations`.
pub(crate) fn attitude<const N: usize>(law: &Attitude, p: Vector3, v: Vector3, to_earth: Rotation, moving: bool) -> [Gradient<N>; 4] {
    let (p, v) = (Triple::variables(0, p), Triple::variables(3, v));
    match law {
        Attitude::Local(axes, offset) => {
            quaternion_of(axes.quaternion(p.0, v.0), |q| offset.compose(q, Convention::VectorOperator))
        }
        Attitude::Fixed(q) => [q.q0, q.q1, q.q2, q.q3].map(Gradient::constant),
        Attitude::Nadir(earth) => quaternion(earth, true, p, v, to_earth, moving),
        Attitude::Centre(earth) => quaternion(earth, false, p, v, to_earth, moving),
    }
}

/// The same for a satellite that may move without a central body; it leads from the frame of its state.
pub(crate) fn turning<const N: usize>(law: &Attitude, s: &Satellite, to_earth: Rotation, moving: bool) -> [Gradient<N>; 4] {
    match s.seen { None => attitude(law, s.p, s.v, to_earth, moving), Some(seen) => seen.varied(law, s.date, s.p, s.v, to_earth, moving) }
}

/// What a constant rotation makes of a quaternion that varies.
pub(crate) fn quaternion_of<const N: usize>(q: [Gradient<N>; 4], turn: impl Fn(Rotation) -> Rotation) -> [Gradient<N>; 4] {
    let at = |of: &dyn Fn(Gradient<N>) -> f64| { let [a, b, c, d] = q.map(of); turn(Rotation::new(a, b, c, d)) };
    let value = at(&|g| g.v);
    let d: [Rotation; N] = from_fn(|i| at(&|g| g.d[i]));
    let part = |of: fn(&Rotation) -> f64| Gradient { v: of(&value), d: from_fn(|i| of(&d[i])) };
    [part(|q| q.q0), part(|q| q.q1), part(|q| q.q2), part(|q| q.q3)]
}

/// Quaternion of [`Attitude::Centre`] as Orekit finds it without an orbit: it takes the position in GCRF for the Earth-fixed one (F233).
pub(crate) fn centre_unturned<const N: usize>(earth: &Ellipsoid, p: Vector3, v: Vector3, q: Rotation) -> [Gradient<N>; 4] {
    let (p, v) = (Triple::variables(0, p), Triple::variables(3, v));
    towards(Gradient::moved(central(earth, p), |u| q.apply_inverse(u), |u| q.apply_inverse(u)), p, v, false)
}

/// Point of the ellipsoid towards the centre from an Earth-fixed one.
fn central<const N: usize>(earth: &Ellipsoid, fixed: Triple<Gradient<N>>) -> Triple<Gradient<N>> {
    let ([x, y, z], a) = (fixed.0, earth.radius);
    fixed.scale(Triple([x / a, y / a, z / (a * (1.0 - earth.flattening))]).norm().inverse())
}

/// Quaternion of [`Attitude::Nadir`] or else `Centre`; `q` leads to the Earth-fixed frame.
fn quaternion<const N: usize>(earth: &Ellipsoid, nadir: bool, p: Triple<Gradient<N>>, v: Triple<Gradient<N>>, q: Rotation, moving: bool) -> [Gradient<N>; 4] {
    let fixed = Gradient::moved(p, |u| q.apply(u), |u| q.apply(u));
    let target = if nadir { below(earth, fixed, moving) } else { central(earth, fixed) };
    towards(Gradient::moved(target, |u| q.apply_inverse(u), |u| q.apply_inverse(u)), p, v, moving)
}

fn arc<const N: usize>(x: Gradient<N>) -> Gradient<N> { let k = 1.0 / (1.0 + x.v * x.v); Gradient { v: atan(x.v), d: x.d.map(|d| k * d) } }

fn sin_cos_of<const N: usize>(x: Gradient<N>) -> [Gradient<N>; 2] {
    let (s, c) = sin_cos(x.v);
    [Gradient { v: s, d: x.d.map(|d| d * c) }, Gradient { v: c, d: x.d.map(|d| -d * s) }]
}

fn plus<const N: usize>(x: Gradient<N>, c: f64) -> Gradient<N> { Gradient { v: x.v + c, d: x.d } }

/// Point of the ellipsoid right below an Earth-fixed one. For a target that is `moving`, Orekit divides by multiplying with inverses.
fn below<const N: usize>(earth: &Ellipsoid, p: Triple<Gradient<N>>, moving: bool) -> Triple<Gradient<N>> {
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let g = 1.0 - earth.flattening;
    let [x, y, z] = p.0;
    let longitude = {
        let inverse = 1.0 / (y.v * y.v + x.v * x.v);
        Gradient { v: crate::math::fast::atan2(y.v, x.v), d: from_fn(|i| (x.v * y.d[i] - x.d[i] * y.v) * inverse) }
    };
    let latitude = latitude(earth.radius, e2, g, (x * x + y * y).sqrt(), z, |a, b| if moving { a * b.inverse() } else { a / b });
    let ([sl, cl], [sp, cp]) = (sin_cos_of(longitude), sin_cos_of(latitude));
    let n = (-plus(sp * sp * e2, -1.0)).sqrt().inverse() * earth.radius;
    let r = n * cp;
    Triple([r * cl, r * sl, sp * (n * (g * g))])
}

/// See [`Ellipsoid::geodetic`].
fn latitude<const N: usize>(a: f64, e2: f64, g: f64, r: Gradient<N>, z: Gradient<N>, over: impl Fn(Gradient<N>, Gradient<N>) -> Gradient<N>) -> Gradient<N> {
    const THRESHOLD: f64 = 1.0e-4;
    if r.v <= THRESHOLD * z.v.abs() {
        let dz = plus(z, -(a * e2 / g).copysign(-z.v));
        return plus(-arc(over(r, dz.abs())), PI * 0.5).copysign(dz);
    }
    if z.v.abs() <= THRESHOLD * r.v {
        let dr = plus(r, -(a * e2));
        if dr.v == 0.0 { return Gradient::ZERO; }
        if dr.v > 0.0 { return arc(over(z, dr)); }
        let close = over(r, Gradient::constant(e2));
        let z_close = (plus(-(close * close), a * a).sqrt() * g).copysign(z);
        return arc(over(z_close - z, close - r));
    }
    let accuracy = 1.0e-14 * a;
    let c = a * e2;
    let abs_z = z.abs();
    let zc = abs_z * g;
    let (mut sn, mut cn) = (abs_z, r * g);
    let (mut sn2, mut cn2) = (sn * sn, cn * cn);
    let mut an2 = cn2 + sn2;
    let mut an = an2.sqrt();
    let (mut phi, mut h) = (None::<Gradient<N>>, f64::INFINITY);
    for _ in 0..1000 {
        let (old_sn, old_cn, old_phi, old_h) = (sn, cn, phi, h);
        let an3 = an2 * an;
        let csncn = sn * cn * c;
        let bn = csncn * 1.5 * ((r * sn - zc * cn) * an - csncn);
        sn = (zc * an3 + sn2 * sn * c) * an3 - bn * sn;
        cn = (r * an3 - cn2 * cn * c) * an3 - bn * cn;
        if sn.v * old_sn.v < 0.0 || cn.v < 0.0 {
            while sn.v * old_sn.v < 0.0 || cn.v < 0.0 {
                sn = (sn + old_sn) * 0.5;
                cn = (cn + old_cn) * 0.5;
            }
        } else {
            let exponent = |x: f64| (x.to_bits() >> 52 & 0x7ff) as i32 - 1023;
            let e = (exponent(sn.v) + exponent(cn.v)) / 2;
            let rescale = |x: Gradient<N>| Gradient { v: scalb(x.v, -e), d: x.d.map(|d| scalb(d, -e)) };
            sn = rescale(sn);
            cn = rescale(cn);
            sn2 = sn.square();
            cn2 = cn.square();
            an2 = cn2 + sn2;
            an = an2.sqrt();
            let cc = cn * g;
            h = (r.v * cc.v + abs_z.v * sn.v - an.v * (a * g)) * (1.0 / (an2.v - cn2.v * e2).sqrt());
            if (old_h - h).abs() < accuracy {
                let new = arc(over(sn, cc)).copysign(z);
                phi = Some(new);
                if old_phi.is_some_and(|old| (old.v - new.v).abs() < 1.0e-15) { break; }
            }
        }
    }
    phi.unwrap_or_else(|| arc(over(sn, cn * g)).copysign(z))
}
