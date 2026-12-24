//! SGP4 and SDP4 with derivatives, at the epoch of the elements only and without what grows with time, as Orekit's `FieldTLEPropagator`, `FieldSGP4` and `FieldDeepSDP4`.
use super::deep::{sky, Body, Sky};
use super::model::{A3OVK2, CK2, EARTH_RADIUS, XKE};
use super::MU;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{normalize_angle, sin_cos};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::orbits::smooth::{Settling, Smooth};
use crate::time::DateTime;
use std::f64::consts::{PI, TAU};

/// Elements without the terms of short period, and sine and cosine of the inclination.
struct Slow<const N: usize> { a: Gradient<N>, e: Gradient<N>, i: Gradient<N>, turn: (Gradient<N>, Gradient<N>), perigee: Gradient<N>, node: Gradient<N>, longitude: Gradient<N> }

/// Osculating position and velocity in TEME for mean Keplerian elements with the mean anomaly. `None` if the eccentricity is too large.
pub(crate) fn at_epoch<const N: usize>([a, e, i, perigee, node, anomaly]: [Gradient<N>; 6], bstar: f64, epoch: &DateTime) -> Option<[Triple<Gradient<N>>; 2]> {
    let [perigee, node, anomaly] = [perigee, node, anomaly].map(|x| normalized(x, PI));
    let n = (a.inverse() * MU).sqrt() / a * 60.0;
    let a1 = semi_major_axis(n);
    let turn = i.sin_cos();
    let (e2, theta2) = (e.square(), turn.1 * turn.1);
    let beta2 = (-e2).plus(1.0);
    let beta = beta2.sqrt();
    let t = (theta2 * 3.0).plus(-1.0) * (1.5 * CK2) / (beta * beta2);
    let delta = t / (a1 * a1);
    let a0 = a1 * (-(delta * ((delta * (134.0 / 81.0)).plus(1.0) * delta).plus(1.0 / 3.0))).plus(1.0);
    let delta = t / (a0 * a0);
    let (n, a) = (n / delta.plus(1.0), a0 / (-delta).plus(1.0));

    if TAU / (n.v * 1440.0) >= 1.0 / 6.4 { return deep(Slow { a, e, i, turn, perigee, node, longitude: anomaly }, [n, e2, beta2, beta], &sky(epoch)).osculating(); }
    let mut slow = Slow { a, e, i, turn, perigee, node, longitude: anomaly };
    let height = ((a * (-e).plus(1.0)).plus(-1.0) * EARTH_RADIUS).v;
    if bstar != 0.0 && height >= 220.0 {
        // terms that cancel, but for rounding of the derivatives
        let near = (a.plus(-(1.0 + 78.0 / EARTH_RADIUS))).inverse();
        let eta = a * e * near;
        let (eta2, eeta) = (eta.square(), e * eta);
        let coefficient = (near * near).square() * 1.880279159015270643865e-9;
        let (s, c) = anomaly.sin_cos();
        let open = (eta * c).plus(1.0);
        let factor = if e.v <= 1e-4 { Gradient::ZERO } else { coefficient * bstar / eeta * -(2.0 / 3.0) };
        let change = factor * (open.square() * open - open * open * open);
        let c5 = coefficient / Real::abs((-eta2).plus(1.0)).pow(3.5) * 2.0 * a * beta2 * ((eta2 + eeta) * 2.75 + eeta * eta2).plus(1.0);
        slow.longitude = anomaly + change;
        slow.perigee = perigee - change;
        slow.e = e - c5 * bstar * (slow.longitude.sin_cos().0 - s);
    }
    if slow.e.v < 1e-6 { slow.e = <Gradient<N> as Real>::constant(1e-6); }
    slow.longitude = slow.longitude + slow.perigee + node;
    slow.osculating()
}

fn normalized<const N: usize>(x: Gradient<N>, center: f64) -> Gradient<N> { Gradient { v: normalize_angle(x.v, center), ..x } }

fn semi_major_axis<const N: usize>(n: Gradient<N>) -> Gradient<N> { let x = n.inverse() * XKE; (x * x).cbrt() }

/// The Moon and the Sun, and resonances. The longitude is the mean anomaly before, `[n, e2, beta2, beta]` the mean motion, e^2, 1 - e^2 and its root.
fn deep<const N: usize>(mean: Slow<N>, [n, e2, beta2, beta]: [Gradient<N>; 4], sky: &Sky) -> Slow<N> {
    let Slow { e, i, perigee, node, longitude: anomaly, .. } = mean;
    let mut l = anomaly;
    let to = -node + <Gradient<N> as Real>::constant(sky.greenwich);
    if (0.00826..=0.00924).contains(&n.v) && e.v >= 0.5 {
        l = (anomaly + node + node).plus(-(sky.greenwich + sky.greenwich)) + to + to;
    } else if n.v < 0.0052359877 && n.v > 0.0034906585 {
        l = (anomaly + node + perigee).plus(-sky.greenwich) + to + -perigee;
    }

    let [sun, moon] = [0, 1].map(|k| {
        let zm = sky.anomalies[k];
        let b = &sky.bodies[k];
        let (s, c) = sin_cos(zm + sin_cos(zm).0 * (2.0 * b.ze));
        pull(b, &mean, [n, e2, beta2, beta], [s * s * 0.5 - 0.25, s * c * -0.5, s])
    });
    let [by_e, by_i, by_l, by_g, by_h]: [Gradient<N>; 5] = std::array::from_fn(|k| sun[k] + moon[k]);
    let mut i = i + by_i;
    let (si, ci) = i.sin_cos();
    let mut perigee = perigee + by_g;
    i = normalized(i, 0.0);
    let node = if i.v.abs() >= 0.2 {
        let change = by_h / si;
        perigee = perigee - ci * change;
        node + change
    } else {
        let (s, c) = node.sin_cos();
        let k = by_i * ci + si;
        let change = normalized((by_h * c + k * s).atan2(-by_h * s + k * c) - node, 0.0);
        perigee = perigee + (-node * si * by_i - ci * change);
        node + change
    };
    Slow { a: semi_major_axis(n), e: e + by_e, i, turn: i.sin_cos(), perigee, node, longitude: l + by_l + perigee + node }
}

/// Changes of e, i, mean anomaly, argument of perigee and node (times the sine of the inclination) by one body, for functions of its anomaly.
fn pull<const N: usize>(b: &Body, mean: &Slow<N>, [n, e2, beta2, beta]: [Gradient<N>; 4], [f2, f3, f4]: [f64; 3]) -> [Gradient<N>; 5] {
    let ((si, ci), (sg, cg), (sq, cq)) = (mean.turn, mean.perigee.sin_cos(), mean.node.sin_cos());
    let (sh, ch) = (sq * b.cosh - cq * b.sinh, cq * b.cosh + sq * b.sinh);
    let a1 = ch * b.cosg + sh * b.sing * b.cosi;
    let a3 = ch * -b.sing + sh * b.cosg * b.cosi;
    let a7 = -sh * b.cosg + ch * b.cosi * b.sing;
    let a9 = sh * b.sing + ch * b.cosi * b.cosg;
    let (a8, a10) = (b.sing * b.sini, b.cosg * b.sini);
    let (a2, a4) = (ci * a7 + si * a8, ci * a9 + si * a10);
    let (a5, a6) = (-si * a7 + ci * a8, -si * a9 + ci * a10);
    let (x1, x2) = (a1 * cg + a2 * sg, a3 * cg + a4 * sg);
    let (x3, x4) = (-a1 * sg + a2 * cg, -a3 * sg + a4 * cg);
    let (x5, x6, x7, x8) = (a5 * sg, a6 * sg, a5 * cg, a6 * cg);
    let z31 = x1.square() * 12.0 - x3.square() * 3.0;
    let z32 = x1 * x2 * 24.0 - x3 * x4 * 6.0;
    let z33 = x2.square() * 12.0 - x4.square() * 3.0;
    let z11 = a1 * -6.0 * a5 + e2 * (x1 * x7 * -24.0 + x3 * x5 * -6.0);
    let z12 = (a1 * a6 + a3 * a5) * -6.0 + e2 * ((x2 * x7 + x1 * x8) * -24.0 + (x3 * x6 + x4 * x5) * -6.0);
    let z13 = a3 * a6 * -6.0 + e2 * (x2 * x8 * -24.0 - x4 * x6 * 6.0);
    let z21 = a2 * a5 * 6.0 + e2 * (x1 * x5 * 24.0 - x3 * x7 * 6.0);
    let z22 = (a4 * a5 + a2 * a6) * 6.0 + e2 * ((x2 * x5 + x1 * x6) * 24.0 - (x4 * x7 + x3 * x8) * 6.0);
    let z23 = a4 * a6 * 6.0 + e2 * (x2 * x6 * 24.0 - x4 * x8 * 6.0);
    let s3 = n.inverse() * b.cc;
    let s2 = beta.inverse() * (s3 * -0.5);
    let s4 = s3 * beta;
    let s1 = mean.e * s4 * -15.0;
    let twice = |z: Gradient<N>, own: Gradient<N>| { let z = z + own * e2; z + z + beta2 * own };
    let z1 = twice((a1.square() + a2.square()) * 3.0, z31);
    let z2 = twice((a1 * a3 + a2 * a4) * 6.0, z32);
    let z3 = twice((a3.square() + a4.square()) * 3.0, z33);
    [
        s1 * (x2 * x3 + x1 * x4) * 2.0 * f2 + s1 * (x2 * x4 - x1 * x3) * 2.0 * f3,
        s2 * z12 * 2.0 * f2 + s2 * (z13 - z11) * 2.0 * f3,
        s3 * z2 * -2.0 * f2 + s3 * (z3 - z1) * -2.0 * f3 + s3 * (e2 * -9.0).plus(-21.0) * b.ze * -2.0 * f4,
        s4 * z32 * 2.0 * f2 + s4 * (z33 - z31) * 2.0 * f3 + s4 * b.ze * -18.0 * f4,
        s2 * z22 * -2.0 * f2 + s2 * (z23 - z21) * -2.0 * f3,
    ]
}

impl<const N: usize> Slow<N> {
    fn osculating(self) -> Option<[Triple<Gradient<N>>; 2]> {
        let Self { a, e, i, turn: (si, ci), perigee, node, longitude } = self;
        let (s, c) = perigee.sin_cos();
        let ax = e * c;
        let t = (a * (-(e * e)).plus(1.0)).inverse();
        let ay = e * s + t * (si * (0.25 * A3OVK2));
        let longitude = longitude + t * (si * (0.125 * A3OVK2) * ((ci * 5.0).plus(3.0) / ci.plus(1.0))) * ax;
        let mean = normalized(longitude - node, PI);
        if e.v > 1.0 - 1e-6 { return None; }
        let mut x = mean;
        let (mut s, mut c, mut e_cos, mut e_sin);
        let mut round = 0;
        loop {
            (s, c) = x.sin_cos();
            (e_cos, e_sin) = (ax * c + ay * s, ax * s - ay * c);
            let f = mean - x + e_sin;
            if f.v.abs() < 1e-12 { break; }
            let slope = (-e_cos).plus(1.0);
            let step = f / slope;
            let most = Real::abs(e) * 1.25;
            x = x + if round == 0 && step.v > most.v { most } else if round == 0 && step.v < -most.v { -most } else { f / (slope + e_sin * 0.5 * step) };
            round += 1;
            if round == 10 { break; }
        }
        let open = (-(ax.square() + ay.square())).plus(1.0);
        let (p, r, width) = (a * open, a * (-e_cos).plus(1.0), open.sqrt());
        let (ratio, t) = (a / r, e_sin / width.plus(1.0));
        let (su, cu) = (ratio * (s - ay - ax * t), ratio * (c - ax + ay * t));
        let (s2, c2) = (su * cu * 2.0, (cu * cu * 2.0).plus(-1.0));
        let t1 = p.inverse() * CK2;
        let t2 = t1 / p;
        let theta2 = ci.square();
        let (x3thm1, x1mth2, x7thm1) = ((theta2 * 3.0).plus(-1.0), (-theta2).plus(1.0), (theta2 * 7.0).plus(-1.0));
        let radius = r * (t2 * width * x3thm1 * -1.5).plus(1.0) + t1 * x1mth2 * c2 * 0.5;
        let (su, cu) = (su.atan2(cu) - t2 * x7thm1 * s2 * 0.25).sin_cos();
        let (sn, cn) = (node + t2 * ci * s2 * 1.5).sin_cos();
        let (si, ci) = (i + t2 * ci * si * c2 * 1.5).sin_cos();
        let (mx, my) = (-sn * ci, cn * ci);
        let out = Triple([mx * su + cn * cu, my * su + sn * cu, si * su]);
        let along = Triple([mx * cu - cn * su, my * cu - sn * su, si * cu]);
        let root = a.sqrt();
        let n = (a * root).inverse() * XKE;
        let vr = root * (e_sin / r) * XKE - n * t1 * x1mth2 * s2;
        let vt = p.sqrt() / r * XKE + n * t1 * (x1mth2 * c2 + x3thm1 * 1.5);
        let velocity: [Gradient<N>; 3] = std::array::from_fn(|k| (vr * out.0[k] + vt * along.0[k]) * (1000.0 * EARTH_RADIUS / 60.0));
        Some([out.scale(radius * (1000.0 * EARTH_RADIUS)), Triple(velocity)])
    }
}
