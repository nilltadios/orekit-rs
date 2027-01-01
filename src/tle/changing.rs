//! SGP4 and SDP4 with derivatives, at the epoch of the elements only and without what grows with time or drag, as Orekit's `FieldTLEPropagator`, `FieldSGP4` and `FieldDeepSDP4`.
//! Least squares need it many times, and the whole models of [`super::partials`] would compute much more.
use super::deep::{sky, Sky};
use super::model::{CK2, XKE};
use super::partials::deep::{effects, pull, Place, Slow};
use super::partials::Now;
use super::MU;
use crate::analytical::partials::normalized;
use crate::errors::Error;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::orbits::smooth::{Settling, Smooth};
use crate::time::DateTime;
use std::f64::consts::{PI, TAU};

/// Osculating position and velocity in TEME for mean Keplerian elements with the mean anomaly. An error if the eccentricity is too large.
pub(crate) fn at_epoch<const N: usize>([a, e, i, perigee, node, anomaly]: [Gradient<N>; 6], epoch: &DateTime) -> Result<[Triple<Gradient<N>>; 2], Error> {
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

    if TAU / (n.v * 1440.0) >= 1.0 / 6.4 {
        let place = Place { e, i, turn, perigee: perigee.sin_cos(), node: node.sin_cos(), n, e2, beta2, beta };
        return Ok(deep(Slow { xll: anomaly, omgadf: perigee, xnode: node, em: e, xinc: i, xn: n }, &place, &sky(epoch)).state()?);
    }
    let e = if e.v < 1e-6 { <Gradient<N> as Real>::constant(1e-6) } else { e };
    Ok(Now { a, e, i, omega: perigee, xl: anomaly + perigee + node, xnode: node, cosi0: turn.1, sini0: turn.0 }.state()?)
}

fn semi_major_axis<const N: usize>(n: Gradient<N>) -> Gradient<N> { let x = n.inverse() * XKE; (x * x).cbrt() }

/// The Moon and the Sun, and resonances.
fn deep<const N: usize>(mut s: Slow<Gradient<N>>, place: &Place<Gradient<N>>, sky: &Sky) -> Now<Gradient<N>> {
    let Slow { xll: anomaly, omgadf: perigee, xnode: node, xn: n, .. } = s;
    let to = -node + <Gradient<N> as Real>::constant(sky.greenwich);
    if (0.00826..=0.00924).contains(&n.v) && s.em.v >= 0.5 {
        s.xll = (anomaly + node + node).plus(-(sky.greenwich + sky.greenwich)) + to + to;
    } else if n.v < 0.0052359877 && n.v > 0.0034906585 {
        s.xll = (anomaly + node + perigee).plus(-sky.greenwich) + to + -perigee;
    }
    let [sun, moon] = [0, 1].map(|k| effects(&pull(&sky.bodies[k], place), sky.anomalies[k], sky.bodies[k].ze));
    s.change(std::array::from_fn(|k| sun[k] + moon[k]));
    s.now(semi_major_axis(n))
}
