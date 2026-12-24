//! The orbit model shared by all messages with Keplerian elements. Velocity is the derivative of position, carried along.
use super::{wrapped, Broadcast};
use crate::analytical::dual::Dual;
use crate::analytical::Model;
use crate::math::fast::{cbrt, TWO_PI};
use crate::math::lanes::{Lanes, Mask};
use crate::time::Epoch;
use std::array::from_fn;
use std::f64::consts::PI;

impl Model for Broadcast {
    fn start(&self) -> Epoch { self.toe.date }

    #[inline(always)]
    fn states<const W: usize>(&self, dt: Lanes<W>) -> [[f64; 6]; W] { self.states_with(self.system.mu(), dt) }
}

impl Broadcast {
    /// The states for another central attraction than the one of the system.
    #[inline(always)]
    pub(super) fn states_with<const W: usize>(&self, mu: f64, dt: Lanes<W>) -> [[f64; 6]; W] {
        let [a, e, i, perigee, node, anomaly] = self.elements;
        let [a_rate, i_rate, node_rate] = self.rates;
        let [dn, dn_rate] = self.motion;
        let earth_rate = self.system.earth_rate();
        let mean_motion = (mu / a.abs()).sqrt() / a.abs();
        let beta = e * (1.0 / ((-(e * e) + 1.0).sqrt() + 1.0));

        let t = Dual::new(dt.map(|t| wrapped(t, self.system.cycle())), 1.0);
        let n = t * (dn_rate * 0.5) + dn + mean_motion;
        let x = eccentric(e, t * n + anomaly);
        let (s, c) = x.sin_cos();
        let truth = x + atan(s * beta / -(c * beta - 1.0)) * 2.0;
        let latitude = truth + perigee;
        let (s2, c2) = (latitude * 2.0).sin_cos();
        let [latitude_wave, radius_wave, i_wave] = self.harmonics.map(|[cos, sin]| c2 * cos + s2 * sin);
        let (su, cu) = (latitude + latitude_wave).sin_cos();
        let r = (c * -e + 1.0) * (t * a_rate + a) + radius_wave;
        let (si, ci) = (t * i_rate + i + i_wave).sin_cos();
        let (x, y) = (cu * r, su * r);
        let (sn, cn) = (t * (node_rate - earth_rate) + (node - earth_rate * self.toe.seconds)).sin_cos();
        let p = [x * cn - y * sn * ci, x * sn + y * cn * ci, y * si];
        // Orekit also differentiates the root of 1 - e^2, although e does not change
        let rooted = e != 1.0;
        from_fn(|i| from_fn(|k| if k < 3 { p[k].v.0[i] } else if rooted { p[k - 3].d.0[i] } else { f64::NAN }))
    }
}

/// Solves Kepler's equation like `orbits::convert_anomaly`, with the rounding of derivatives.
#[inline(always)]
fn eccentric<const W: usize>(e: f64, mean: Dual<W>) -> Dual<W> {
    const K1: f64 = 3.0 * PI + 2.0;
    const K2: f64 = PI - 1.0;
    const K3: f64 = 6.0 * PI - 1.0;
    const A: f64 = 3.0 * K2 * K2 / K1;
    const B: f64 = K3 * K3 / (6.0 * K1);
    let m = Dual { v: mean.v - ((mean.v + PI) * (1.0 / TWO_PI)).map(f64::floor) * TWO_PI, d: mean.d };
    let left = m.v.lt(Lanes::splat(0.0));
    let w = pick(left, m + PI, -m + PI);
    let q = w * A / (-w + B);
    let mut x = m + pick(left, q - PI - m, -q - m + PI) * e;
    let near = m.v.abs().lt(Lanes::splat(1.0 / 6.0));
    if near.any() {
        // away from the lanes that need it, any argument other than 0 will do
        let cube = Dual { v: near.pick(m.v, Lanes::splat(1.0)), d: m.d } * 6.0;
        let root = cube.v.map(cbrt);
        let root = Dual { v: root, d: 1.0 / (3.0 * (root * root)) * cube.d };
        x = pick(near, pick(m.v.abs().lt(Lanes::splat(f64::MIN_POSITIVE)), m, m + (root - m) * e), x);
    }
    // near perigee of a very eccentric orbit, E - e sin(E) loses digits
    let e1 = -e + 1.0;
    x = if Lanes::splat(0.1).le(e1 + x.v * x.v / 6.0).all() { improved(e, m, x, false) } else {
        let lane = |x: Dual<W>, i: usize| Dual { v: Lanes([x.v.0[i]]), d: Lanes([x.d.0[i]]) };
        let one: [Dual<1>; W] = from_fn(|i| {
            let (m, x) = (lane(m, i), lane(x, i));
            let safe = e1 + x.v.0[0] * x.v.0[0] / 6.0 >= 0.1;
            improved(e, m, x, !safe)
        });
        Dual { v: Lanes(from_fn(|i| one[i].v.0[0])), d: Lanes(from_fn(|i| one[i].d.0[0])) }
    };
    x + mean - m
}

/// Two corrections of high order to an eccentric anomaly.
#[inline(always)]
fn improved<const W: usize>(e: f64, m: Dual<W>, mut x: Dual<W>, careful: bool) -> Dual<W> {
    for _ in 0..2 {
        let (s, c) = x.sin_cos();
        let (fdd, fddd) = (s * e, c * e);
        let (f, fd) = if careful {
            let half = (x * 0.5).sin_cos().0;
            (minus_e_sin(e, x) - m, half.square() * e * 2.0 + (-e + 1.0))
        } else { (x - fdd - m, -fddd + 1.0) };
        let dee = f * fd / (f * fdd * 0.5 - fd.square());
        let w = fd + dee * (fdd + dee * (fddd * (1.0 / 3.0))) * 0.5;
        let fd = fd + dee * (fdd + dee * fddd * 0.5);
        x = x - (f - dee * (fd - w)) / fd;
    }
    x
}

/// x - e sin(x) without cancellation, for one lane.
#[cold]
fn minus_e_sin<const W: usize>(e: f64, x: Dual<W>) -> Dual<W> {
    let mut sum = x.sin_cos().0 * (-e + 1.0);
    let square = -x.square();
    let (mut term, mut d) = (x, 0.0);
    while !sum.v.0[0].is_nan() {
        d += 2.0;
        term = term * (square * (1.0 / (d * (d + 1.0))));
        let last = sum;
        sum = sum - term;
        // the rate depends on how many terms are taken, so stop exactly where the reference does
        if sum.v.0[0].to_bits() == last.v.0[0].to_bits() { break; }
    }
    sum
}

#[inline(always)]
fn atan<const W: usize>(x: Dual<W>) -> Dual<W> {
    Dual { v: x.v.atan2(Lanes::splat(1.0)), d: 1.0 / (1.0 + x.v * x.v) * x.d }
}

#[inline(always)]
fn pick<const W: usize>(mask: Mask<W>, yes: Dual<W>, no: Dual<W>) -> Dual<W> {
    Dual { v: mask.pick(yes.v, no.v), d: mask.pick(yes.d, no.d) }
}
