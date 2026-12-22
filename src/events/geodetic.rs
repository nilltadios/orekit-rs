//! Geodetic coordinates that change with time, rounded as Orekit does when it differentiates.
use crate::ellipsoid::Ellipsoid;
use crate::frames::dual::{exponent, Dual};
use crate::math::fast::sin_cos;
use crate::math::Vector3;
use std::f64::consts::PI;

pub(super) fn dual(p: Vector3, v: Vector3) -> [Dual; 3] { [(p.x, v.x), (p.y, v.y), (p.z, v.z)].map(|(v, d)| Dual { v, d }) }

/// Geodetic latitude of an Earth-fixed point. The altitude plays no part, except in the end of the iteration.
pub(super) fn latitude(earth: &Ellipsoid, [x, y, z]: [Dual; 3]) -> Dual {
    const THRESHOLD: f64 = 1.0e-4;
    let (a, g) = (earth.radius, 1.0 - earth.flattening);
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let r = (x * x + y * y).sqrt();
    let k = Dual::constant;
    if r.v <= THRESHOLD * z.v.abs() {
        let dz = z - k((a * e2 / g).copysign(-z.v));
        (-r.over(dz.copysign(1.0)).atan() + k(PI) * 0.5).copysign(dz.v)
    } else if z.v.abs() <= THRESHOLD * r.v {
        let dr = r - k(a * e2);
        if dr.v == 0.0 { return k(0.0); }
        if dr.v > 0.0 { return z.over(dr).atan(); }
        let close = r * (1.0 / e2);
        let z_close = ((-(close * close) + k(a * a)).sqrt() * g).copysign(z.v);
        (z_close - z).over(close - r).atan()
    } else { iterate(a, e2, g, r, z) }
}

fn iterate(a: f64, e2: f64, g: f64, r: Dual, z: Dual) -> Dual {
    // the version without derivatives accepts larger changes of altitude far from the Earth
    let accuracy = 1.0e-14 * a;
    let c = a * e2;
    let abs_z = z.copysign(1.0);
    let zc = abs_z * g;
    let (mut sn, mut cn) = (abs_z, r * g);
    let (mut sn2, mut cn2) = (sn * sn, cn * cn);
    let mut an2 = cn2 + sn2;
    let mut an = an2.sqrt();
    let (mut phi, mut h) = (None, f64::INFINITY);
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
            continue;
        }
        let e = (exponent(sn.v) + exponent(cn.v)) / 2;
        (sn, cn) = (sn.scalb(-e), cn.scalb(-e));
        (sn2, cn2) = (sn.square(), cn.square());
        an2 = cn2 + sn2;
        an = an2.sqrt();
        let cc = cn * g;
        h = (r.v * cc.v + abs_z.v * sn.v - an.v * (a * g)) * (1.0 / (an2.v - cn2.v * e2).sqrt());
        if (old_h - h).abs() < accuracy {
            let latitude = sn.over(cc).atan().copysign(z.v);
            phi = Some(latitude);
            if old_phi.is_some_and(|old: Dual| (old.v - latitude.v).abs() < 1.0e-15) { return latitude; }
        }
    }
    phi.unwrap_or_else(|| sn.over(cn * g).atan().copysign(z.v))
}

/// The point of the ellipsoid below an Earth-fixed position.
pub(super) fn below(earth: &Ellipsoid, p: Vector3) -> Vector3 {
    let p = dual(p, Vector3::ZERO);
    let ((sp, cp), (sl, cl)) = (sin_cos(latitude(earth, p).v), sin_cos(p[1].atan2(p[0]).v));
    let (e2, g) = (earth.flattening * (2.0 - earth.flattening), 1.0 - earth.flattening);
    let n = 1.0 / (-(sp * sp * e2 - 1.0)).sqrt() * earth.radius;
    let r = (n + 0.0) * cp;
    Vector3::new(r * cl, r * sl, sp * (0.0 + n * (g * g)))
}
