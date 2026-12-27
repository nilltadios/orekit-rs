//! The orbit model shared by all messages with Keplerian elements. Velocity is the derivative of position, carried along.
use super::{wrapped, Broadcast};
use crate::analytical::dual::{motion, Dual, Solving};
use crate::analytical::Model;
use crate::math::fast::TWO_PI;
use crate::math::lanes::Lanes;
use crate::math::second::Second;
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
        let p: [Dual<W>; 3] = self.position(mu, dt);
        // Orekit also differentiates the root of 1 - e^2, although e does not change
        let rooted = self.elements[1] != 1.0;
        from_fn(|i| from_fn(|k| if k < 3 { p[k].v.0[i] } else if rooted { p[k - 3].d.0[i] } else { f64::NAN }))
    }

    /// Earth-fixed position, velocity and acceleration some seconds after the reference date.
    pub(super) fn motion_with(&self, mu: f64, dt: f64) -> crate::attitude::State { motion(self.position::<Second, 1>(mu, Lanes([dt]))) }

    #[inline(always)]
    fn position<T: Solving<W>, const W: usize>(&self, mu: f64, dt: Lanes<W>) -> [T; 3] {
        let [a, e, i, perigee, node, anomaly] = self.elements;
        let [a_rate, i_rate, node_rate] = self.rates;
        let [dn, dn_rate] = self.motion;
        let earth_rate = self.system.earth_rate();
        let mean_motion = (mu / a.abs()).sqrt() / a.abs();
        let beta = e * (1.0 / ((-(e * e) + 1.0).sqrt() + 1.0));

        // Orekit derives the true anomaly by the eccentricity too, which gives rates that are not numbers for a parabola
        let t = T::new(dt.map(|t| wrapped(t, self.system.cycle())), if e * e == 1.0 { f64::NAN } else { 1.0 });
        let n = t * (dn_rate * 0.5) + dn + mean_motion;
        let x = eccentric(e, t * n + anomaly);
        let (s, c) = x.sin_cos();
        let truth = x + (s * beta / -(c * beta - 1.0)).atan() * 2.0;
        let latitude = truth + perigee;
        let (s2, c2) = (latitude * 2.0).sin_cos();
        let [latitude_wave, radius_wave, i_wave] = self.harmonics.map(|[cos, sin]| c2 * cos + s2 * sin);
        let (su, cu) = (latitude + latitude_wave).sin_cos();
        let r = (c * -e + 1.0) * (t * a_rate + a) + radius_wave;
        let (si, ci) = (t * i_rate + i + i_wave).sin_cos();
        let (x, y) = (cu * r, su * r);
        let (sn, cn) = (t * (node_rate - earth_rate) + (node - earth_rate * self.toe.seconds)).sin_cos();
        [x * cn - y * sn * ci, x * sn + y * cn * ci, y * si]
    }
}

/// Solves Kepler's equation like `orbits::convert_anomaly`, with the rounding of derivatives.
#[inline(always)]
fn eccentric<T: Solving<W>, const W: usize>(e: f64, mean: T) -> T {
    const K1: f64 = 3.0 * PI + 2.0;
    const K2: f64 = PI - 1.0;
    const K3: f64 = 6.0 * PI - 1.0;
    const A: f64 = 3.0 * K2 * K2 / K1;
    const B: f64 = K3 * K3 / (6.0 * K1);
    let m = mean.with(mean.value() - ((mean.value() + PI) * (1.0 / TWO_PI)).map(f64::floor) * TWO_PI);
    let left = m.value().lt(Lanes::splat(0.0));
    let w = T::pick(left, m + PI, -m + PI);
    let q = w * A / (-w + B);
    let mut x = m + T::pick(left, q - PI - m, -q - m + PI) * e;
    let near = m.value().abs().lt(Lanes::splat(1.0 / 6.0));
    if near.any() {
        // away from the lanes that need it, any argument other than 0 will do
        let root = (m.with(near.pick(m.value(), Lanes::splat(1.0))) * 6.0).cbrt();
        x = T::pick(near, T::pick(m.value().abs().lt(Lanes::splat(f64::MIN_POSITIVE)), m, m + (root - m) * e), x);
    }
    // near perigee of a very eccentric orbit, E - e sin(E) loses digits
    let e1 = -e + 1.0;
    let v = x.value();
    x = if Lanes::splat(0.1).le(e1 + v * v / 6.0).all() { improved(e, m, x, false) } else {
        T::join(|i| {
            let safe = e1 + v.0[i] * v.0[i] / 6.0 >= 0.1;
            improved(e, m.lane(i), x.lane(i), !safe)
        })
    };
    x + mean - m
}

/// Two corrections of high order to an eccentric anomaly.
#[inline(always)]
fn improved<T: Solving<W>, const W: usize>(e: f64, m: T, mut x: T, careful: bool) -> T {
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
fn minus_e_sin<T: Solving<W>, const W: usize>(e: f64, x: T) -> T {
    let mut sum = x.sin_cos().0 * (-e + 1.0);
    let square = -x.square();
    let (mut term, mut d) = (x, 0.0);
    while !sum.value().0[0].is_nan() {
        d += 2.0;
        term = term * (square * (1.0 / (d * (d + 1.0))));
        let last = sum;
        sum = sum - term;
        // the rate depends on how many terms are taken, so stop exactly where the reference does
        if sum.value().0[0].to_bits() == last.value().0[0].to_bits() { break; }
    }
    sum
}
