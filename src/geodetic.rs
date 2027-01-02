//! Geodetic coordinates that change with time, rounded as Orekit does when it differentiates.
use crate::ellipsoid::{again, Ellipsoid};
use crate::frames::dual::{exponent, Dual, Timed};
use crate::math::fast::{normalize_angle, sin_cos};
use crate::math::gradient::Gradient;
use crate::lof::Number;
use crate::math::second::Second;
use crate::math::Vector3;
use std::f64::consts::PI;

pub(crate) fn dual(p: Vector3, v: Vector3) -> [Dual; 3] { [(p.x, v.x), (p.y, v.y), (p.z, v.z)].map(|(v, d)| Dual { v, d }) }

/// Geodetic latitude of an Earth-fixed point. The altitude plays no part, except in the end of the iteration.
pub(crate) fn latitude<T: Timed>(earth: &Ellipsoid, p: [T; 3]) -> T { solve(earth, p, false).0 }

/// Latitude, longitude and altitude of an Earth-fixed point.
pub(crate) fn coordinates<T: Timed>(earth: &Ellipsoid, p: [T; 3]) -> [T; 3] {
    let (latitude, altitude) = solve(earth, p, true);
    [latitude, p[1].atan2(p[0]), altitude]
}

/// Latitude, longitude and altitude with the angles in their usual ranges. Beyond a pole the longitude is that on the other side.
pub(crate) fn normalized<const N: usize>([mut latitude, mut longitude, altitude]: [Gradient<N>; 3]) -> [Gradient<N>; 3] {
    latitude.v = normalize_angle(latitude.v, PI / 2.0);
    if latitude.v > PI / 2.0 {
        latitude = Gradient { v: PI - latitude.v, d: latitude.d.map(|d| -d) };
        longitude.v += PI;
    }
    longitude.v = normalize_angle(longitude.v, 0.0);
    [latitude, longitude, altitude]
}

/// Square root of the sum of the squares.
fn hypot<T: Timed>(x: T, y: T) -> T {
    let (a, b) = (exponent(x.value()), exponent(y.value()));
    if a > b + 27 { return x.copysign(1.0); }
    if b > a + 27 { return y.copysign(1.0); }
    let middle = (a + b) / 2;
    let (x, y) = (x.scalb(-middle), y.scalb(-middle));
    (x * x + y * y).root().scalb(middle)
}

/// Latitude, and the altitude if `high`, else zero.
fn solve<T: Timed>(earth: &Ellipsoid, [x, y, z]: [T; 3], high: bool) -> (T, T) {
    const THRESHOLD: f64 = 1.0e-4;
    let (a, g) = (earth.radius, 1.0 - earth.flattening);
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let r = (x * x + y * y).root();
    let k = T::constant;
    if r.value() <= THRESHOLD * z.value().abs() {
        let dz = z - k((a * e2 / g).copysign(-z.value()));
        let altitude = || hypot(dz, r) - k(a * a / (a * g));
        ((-r.over(dz.copysign(1.0)).atan() + k(PI) * 0.5).copysign(dz.value()), if high { altitude() } else { T::ZERO })
    } else if z.value().abs() <= THRESHOLD * r.value() {
        let dr = r - k(a * e2);
        if dr.value() >= 0.0 {
            let altitude = if high { hypot(dr, z) - k(a * a * (g * g) / a) } else { T::ZERO };
            return (if dr.value() == 0.0 { k(0.0) } else { z.over(dr).atan() }, altitude);
        }
        let close = r * (1.0 / e2);
        let z_close = ((-(close * close) + k(a * a)).root() * g).copysign(z.value());
        ((z_close - z).over(close - r).atan(), if high { -hypot(r - close, z - z_close) } else { T::ZERO })
    } else { iterate(a, e2, g, r, z, high) }
}

fn iterate<T: Timed>(a: f64, e2: f64, g: f64, r: T, z: T, high: bool) -> (T, T) {
    // the version without derivatives accepts larger changes of altitude far from the Earth
    let accuracy = 1.0e-14 * a;
    let c = a * e2;
    let abs_z = z.copysign(1.0);
    let zc = abs_z * g;
    let (mut sn, mut cn) = (abs_z, r * g);
    let (mut sn2, mut cn2) = (sn * sn, cn * cn);
    let mut an2 = cn2 + sn2;
    let mut an = an2.root();
    let (mut phi, mut h) = (None, f64::INFINITY);
    // the altitude as it was last computed in the loop
    let above = |sn: T, cn: T, cn2: T, an2: T, an: T| if high {
        (r * (cn * g) + abs_z * sn - an * (a * g)).over((an2 - cn2 * e2).root())
    } else { T::ZERO };
    for _ in 0..1000 {
        let (old_sn, old_cn, old_phi, old_h) = (sn, cn, phi, h);
        let an3 = an2 * an;
        let csncn = sn * cn * c;
        let bn = csncn * 1.5 * ((r * sn - zc * cn) * an - csncn);
        sn = (zc * an3 + sn2 * sn * c) * an3 - bn * sn;
        cn = (r * an3 - cn2 * cn * c) * an3 - bn * cn;
        if sn.value() * old_sn.value() < 0.0 || cn.value() < 0.0 {
            while sn.value() * old_sn.value() < 0.0 || cn.value() < 0.0 {
                sn = (sn + old_sn) * 0.5;
                cn = (cn + old_cn) * 0.5;
            }
            continue;
        }
        let e = (exponent(sn.value()) + exponent(cn.value())) / 2;
        (sn, cn) = (sn.scalb(-e), cn.scalb(-e));
        (sn2, cn2) = (sn.square(), cn.square());
        an2 = cn2 + sn2;
        an = an2.root();
        let cc = cn * g;
        h = (r.value() * cc.value() + abs_z.value() * sn.value() - an.value() * (a * g)) * (1.0 / (an2.value() - cn2.value() * e2).sqrt());
        if (old_h - h).abs() < accuracy {
            let latitude = sn.over(cc).atan().copysign(z.value());
            phi = Some(latitude);
            if old_phi.is_some_and(|old: T| (old.value() - latitude.value()).abs() < 1.0e-15) { return (latitude, above(sn, cn, cn2, an2, an)); }
        }
    }
    (phi.unwrap_or_else(|| sn.over(cn * g).atan().copysign(z.value())), above(sn, cn, cn2, an2, an))
}

/// The point of the ellipsoid below an Earth-fixed position.
pub(crate) fn below(earth: &Ellipsoid, p: Vector3) -> Vector3 {
    let p = dual(p, Vector3::ZERO);
    let ((sp, cp), (sl, cl)) = (sin_cos(latitude(earth, p).v), sin_cos(again(normalize_angle(p[1].atan2(p[0]).v, 0.0))));
    let (e2, g) = (earth.flattening * (2.0 - earth.flattening), 1.0 - earth.flattening);
    let n = 1.0 / (-(sp * sp * e2 - 1.0)).sqrt() * earth.radius;
    let r = (n + 0.0) * cp;
    Vector3::new(r * cl, r * sl, sp * (0.0 + n * (g * g)))
}

/// The same with its derivatives, for a position that has them.
pub(crate) fn moving_below(earth: &Ellipsoid, p: [Second; 3]) -> [Second; 3] {
    let longitude = longitude(p);
    position(earth, [latitude(earth, p), Second { v: again(longitude.v), ..longitude }, Second::ZERO])
}

/// Geodetic longitude of an Earth-fixed position, below pi.
pub(crate) fn longitude([x, y, _]: [Second; 3]) -> Second {
    let longitude = y.atan2(x);
    Second { v: normalize_angle(longitude.v, 0.0), ..longitude }
}

/// Earth-fixed position of geodetic coordinates.
pub(crate) fn position<T: Timed>(earth: &Ellipsoid, [latitude, longitude, altitude]: [T; 3]) -> [T; 3] {
    let ((sp, cp), (sl, cl)) = (latitude.sin_cos(), longitude.sin_cos());
    let (e2, g) = (earth.flattening * (2.0 - earth.flattening), 1.0 - earth.flattening);
    let n = (-(sp * sp * e2 - T::ONE)).sqrt().inverse() * earth.radius;
    let r = (n + altitude) * cp;
    [r * cl, r * sl, sp * (altitude + n * (g * g))]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Beyond a pole the longitude is that on the other side.
    #[test]
    fn across_a_pole() {
        let [latitude, longitude, _] = normalized([Gradient::<1>::variable(0, 1.6), Gradient::constant(0.5), Gradient::constant(0.0)]);
        assert_eq!((latitude.v, latitude.d, longitude.v), (PI - 1.6, [-1.0], normalize_angle(0.5 + PI, 0.0)));
    }

    /// A length far smaller than the other still counts.
    #[test]
    fn lengths_of_different_sizes() { assert_eq!(hypot(1.0, 1.0 / f64::from(1 << 22)), crate::math::fast::hypot(1.0, 1.0 / f64::from(1 << 22))); assert_ne!(hypot(1.0, 1.0 / f64::from(1 << 22)), 1.0); }
}
