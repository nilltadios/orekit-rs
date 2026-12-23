//! Derivatives of the attitude laws that point at the ground. Orekit writes the ellipsoid a second time for them, and the
//! two differ in the last bits.
use crate::attitude::towards;
use crate::ellipsoid::Ellipsoid;
use crate::math::fast::{atan, scalb, sin_cos};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Rotation, Vector3};
use crate::lof::Number;
use std::array::from_fn;
use std::f64::consts::PI;

type Real7 = Gradient<7>;

/// Quaternion of [`crate::attitude::Attitude::Nadir`] or else `Centre`; `q` leads to the Earth-fixed frame.
pub(super) fn quaternion(earth: &Ellipsoid, nadir: bool, p: Vector3, v: Vector3, q: Rotation) -> [Real7; 4] {
    let (p, v) = (Triple::variables(0, p), Triple::variables(3, v));
    let fixed = linear(p, |u| q.apply(u));
    let target = if nadir { below(earth, fixed) } else {
        let ([x, y, z], a) = (fixed.0, earth.radius);
        fixed.scale(Triple([x / a, y / a, z / (a * (1.0 - earth.flattening))]).norm().inverse())
    };
    towards(linear(target, |u| q.apply_inverse(u)), p, v)
}

/// A constant linear map, which does the same to the derivatives.
fn linear(u: Triple<Real7>, map: impl Fn(Vector3) -> Vector3) -> Triple<Real7> {
    let at = |of: &dyn Fn(Real7) -> f64| { let [x, y, z] = u.0.map(of); map(Vector3::new(x, y, z)) };
    let value = at(&|g| g.v);
    let d: [Vector3; 7] = from_fn(|i| at(&|g| g.d[i]));
    Triple([Gradient { v: value.x, d: d.map(|d| d.x) }, Gradient { v: value.y, d: d.map(|d| d.y) }, Gradient { v: value.z, d: d.map(|d| d.z) }])
}

fn arc(x: Real7) -> Real7 { let k = 1.0 / (1.0 + x.v * x.v); Gradient { v: atan(x.v), d: x.d.map(|d| k * d) } }

fn sin_cos_of(x: Real7) -> [Real7; 2] {
    let (s, c) = sin_cos(x.v);
    [Gradient { v: s, d: x.d.map(|d| d * c) }, Gradient { v: c, d: x.d.map(|d| -d * s) }]
}

fn plus(x: Real7, c: f64) -> Real7 { Gradient { v: x.v + c, d: x.d } }

/// Point of the ellipsoid right below an Earth-fixed one.
fn below(earth: &Ellipsoid, p: Triple<Real7>) -> Triple<Real7> {
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let g = 1.0 - earth.flattening;
    let [x, y, z] = p.0;
    let longitude = {
        let inverse = 1.0 / (y.v * y.v + x.v * x.v);
        Gradient { v: crate::math::fast::atan2(y.v, x.v), d: from_fn(|i| (x.v * y.d[i] - x.d[i] * y.v) * inverse) }
    };
    let latitude = latitude(earth.radius, e2, g, (x * x + y * y).sqrt(), z);
    let ([sl, cl], [sp, cp]) = (sin_cos_of(longitude), sin_cos_of(latitude));
    let n = (-plus(sp * sp * e2, -1.0)).sqrt().inverse() * earth.radius;
    let r = n * cp;
    Triple([r * cl, r * sl, sp * (n * (g * g))])
}

/// See [`Ellipsoid::geodetic`].
fn latitude(a: f64, e2: f64, g: f64, r: Real7, z: Real7) -> Real7 {
    const THRESHOLD: f64 = 1.0e-4;
    if r.v <= THRESHOLD * z.v.abs() {
        let dz = plus(z, -(a * e2 / g).copysign(-z.v));
        return plus(-arc(r / dz.abs()), PI * 0.5).copysign(dz);
    }
    if z.v.abs() <= THRESHOLD * r.v {
        let dr = plus(r, -(a * e2));
        if dr.v == 0.0 { return Gradient::ZERO; }
        if dr.v > 0.0 { return arc(z / dr); }
        let close = r / e2;
        let z_close = (plus(-(close * close), a * a).sqrt() * g).copysign(z);
        return arc((z_close - z) / (close - r));
    }
    let accuracy = 1.0e-14 * a;
    let c = a * e2;
    let abs_z = z.abs();
    let zc = abs_z * g;
    let (mut sn, mut cn) = (abs_z, r * g);
    let (mut sn2, mut cn2) = (sn * sn, cn * cn);
    let mut an2 = cn2 + sn2;
    let mut an = an2.sqrt();
    let (mut phi, mut h) = (None::<Real7>, f64::INFINITY);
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
            let rescale = |x: Real7| Gradient { v: scalb(x.v, -e), d: x.d.map(|d| scalb(d, -e)) };
            sn = rescale(sn);
            cn = rescale(cn);
            sn2 = sn.square();
            cn2 = cn.square();
            an2 = cn2 + sn2;
            an = an2.sqrt();
            let cc = cn * g;
            h = (r.v * cc.v + abs_z.v * sn.v - an.v * (a * g)) * (1.0 / (an2.v - cn2.v * e2).sqrt());
            if (old_h - h).abs() < accuracy {
                let new = arc(sn / cc).copysign(z);
                phi = Some(new);
                if old_phi.is_some_and(|old| (old.v - new.v).abs() < 1.0e-15) { break; }
            }
        }
    }
    phi.unwrap_or_else(|| arc(sn / (cn * g)).copysign(z))
}
