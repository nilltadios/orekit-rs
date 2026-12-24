//! Deep-space part of SDP4 with derivatives; see [`crate::tle`]'s module of the same name.
use super::{Common, Elements};
use crate::analytical::partials::{normalized, number};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::sin_cos;
use crate::math::gradient::Gradient;
use crate::orbits::smooth::Smooth;
use crate::time::DateTime;
use crate::tle::deep::{cubics, Sky, STEP, THDT, ZEL, ZES, ZNL, ZNS};
use std::f64::consts::PI;

/// Direction of the perturbing body's orbit, relative to the satellite's node.
struct Body<const N: usize> { cc: f64, ze: f64, zn: f64, sing: f64, cosg: f64, sini: f64, cosi: f64, sinh: Gradient<N>, cosh: Gradient<N> }

/// Secular rates due to one body, and the coefficients of its periodic terms.
struct Pull<const N: usize> {
    se: Gradient<N>, si: Gradient<N>, sl: Gradient<N>, sgh: Gradient<N>, sh: Gradient<N>,
    e: [Gradient<N>; 2], i: [Gradient<N>; 2], l: [Gradient<N>; 3], gh: [Gradient<N>; 3], h: [Gradient<N>; 2],
}

enum Resonance<const N: usize> {
    None,
    /// 24-hour orbits.
    Synchronous([Gradient<N>; 3]),
    /// 12-hour eccentric orbits: d2201, d2211, d3210, d3222, d4410, d4422, d5220, d5232, d5421, d5433.
    HalfDay { d: [Gradient<N>; 10], omegaq: Gradient<N>, omgdot: Gradient<N> },
}

pub(super) struct Deep<const N: usize> {
    sun: Pull<N>, moon: Pull<N>, zmos: f64, zmol: f64,
    sse: Gradient<N>, ssi: Gradient<N>, ssl: Gradient<N>, ssg: Gradient<N>, ssh: Gradient<N>,
    resonance: Resonance<N>, thgr: f64, xlamo: Gradient<N>, xfact: Gradient<N>, xnq: Gradient<N>,
}

/// Elements while the deep-space corrections are being applied.
pub(super) struct Slow<const N: usize> { pub xll: Gradient<N>, pub omgadf: Gradient<N>, pub xnode: Gradient<N>, pub em: Gradient<N>, pub xinc: Gradient<N>, pub xn: Gradient<N> }

/// Last whole resonance step reached, for reuse at a later time in the same direction; it does not change results.
#[derive(Clone, Copy)]
pub(super) struct Cursor<const N: usize> { time: f64, xli: Gradient<N>, xni: Gradient<N> }

impl<const N: usize> Default for Cursor<N> { fn default() -> Self { Self { time: 0.0, xli: Gradient::ZERO, xni: Gradient::ZERO } } }

fn pull<const N: usize>(b: &Body<N>, tle: &Elements<N>, c: &Common<N>) -> Pull<N> {
    let &Common { e0sq, cosi0, sini0, beta0, beta02, .. } = c;
    let (sing, cosg) = tle.pa.sin_cos();
    let a1 = b.cosh * b.cosg + b.sinh * b.sing * b.cosi;
    let a3 = b.cosh * -b.sing + b.sinh * b.cosg * b.cosi;
    let a7 = -b.sinh * b.cosg + b.cosh * b.cosi * b.sing;
    let a8 = b.sing * b.sini;
    let a9 = b.sinh * b.sing + b.cosh * b.cosi * b.cosg;
    let a10 = b.cosg * b.sini;
    let a2 = cosi0 * a7 + sini0 * a8;
    let a4 = cosi0 * a9 + sini0 * a10;
    let a5 = -sini0 * a7 + cosi0 * a8;
    let a6 = -sini0 * a9 + cosi0 * a10;
    let x1 = a1 * cosg + a2 * sing;
    let x2 = a3 * cosg + a4 * sing;
    let x3 = -a1 * sing + a2 * cosg;
    let x4 = -a3 * sing + a4 * cosg;
    let (x5, x6, x7, x8) = (a5 * sing, a6 * sing, a5 * cosg, a6 * cosg);
    let z31 = x1.square() * 12.0 - x3.square() * 3.0;
    let z32 = x1 * x2 * 24.0 - x3 * x4 * 6.0;
    let z33 = x2.square() * 12.0 - x4.square() * 3.0;
    let z11 = a1 * -6.0 * a5 + e0sq * (x1 * x7 * -24.0 + x3 * x5 * -6.0);
    let z12 = (a1 * a6 + a3 * a5) * -6.0 + e0sq * ((x2 * x7 + x1 * x8) * -24.0 + (x3 * x6 + x4 * x5) * -6.0);
    let z13 = a3 * a6 * -6.0 + e0sq * (x2 * x8 * -24.0 - x4 * x6 * 6.0);
    let z21 = a2 * a5 * 6.0 + e0sq * (x1 * x5 * 24.0 - x3 * x7 * 6.0);
    let z22 = (a4 * a5 + a2 * a6) * 6.0 + e0sq * ((x2 * x5 + x1 * x6) * 24.0 - (x4 * x7 + x3 * x8) * 6.0);
    let z23 = a4 * a6 * 6.0 + e0sq * (x2 * x6 * 24.0 - x4 * x8 * 6.0);
    let s3 = c.xn0dp.inverse() * b.cc;
    let s2 = beta0.inverse() * (s3 * -0.5);
    let s4 = s3 * beta0;
    let s1 = tle.e * s4 * -15.0;
    let s5 = x1 * x3 + x2 * x4;
    let s6 = x2 * x3 + x1 * x4;
    let s7 = x2 * x4 - x1 * x3;
    let z1 = (a1.square() + a2.square()) * 3.0 + z31 * e0sq;
    let z2 = (a1 * a3 + a2 * a4) * 6.0 + z32 * e0sq;
    let z3 = (a3.square() + a4.square()) * 3.0 + z33 * e0sq;
    let z1 = z1 + z1 + beta02 * z31;
    let z2 = z2 + z2 + beta02 * z32;
    let z3 = z3 + z3 + beta02 * z33;
    Pull {
        se: s1 * b.zn * s5,
        si: s2 * b.zn * (z11 + z13),
        sl: s3 * -b.zn * ((z1 + z3).plus(-14.0) - e0sq * 6.0),
        sgh: s4 * b.zn * (z31 + z33).plus(-6.0),
        sh: if tle.i.v < PI / 60.0 { Gradient::ZERO } else { s2 * -b.zn * (z21 + z23) },
        e: [s1 * s6 * 2.0, s1 * s7 * 2.0],
        i: [s2 * z12 * 2.0, s2 * (z13 - z11) * 2.0],
        l: [s3 * z2 * -2.0, s3 * (z3 - z1) * -2.0, s3 * (e0sq * -9.0).plus(-21.0) * b.ze * -2.0],
        gh: [s4 * z32 * 2.0, s4 * (z33 - z31) * 2.0, s4 * b.ze * -18.0],
        h: [s2 * z22 * -2.0, s2 * (z23 - z21) * -2.0],
    }
}

impl<const N: usize> Deep<N> {
    pub fn new(tle: &Elements<N>, c: &Common<N>, epoch: &DateTime) -> Self {
        let &Common { cosi0, sini0, xmdot, omgdot, xnodot, xn0dp: xnq, .. } = c;
        let (sinq, cosq) = tle.raan.sin_cos();
        let sky = Sky::at(epoch);
        let sun = pull(&Body { cc: 2.9864797E-6, ze: ZES, zn: ZNS, sing: -0.98088458, cosg: 0.1945905, sini: 0.39785416, cosi: 0.91744867, sinh: sinq, cosh: cosq }, tle, c);
        let moon = pull(&Body { cc: 4.7968065E-7, ze: ZEL, zn: ZNL, sing: sky.sing, cosg: sky.cosg, sini: sky.sini, cosi: sky.cosi,
            sinh: sinq * sky.cosh - cosq * sky.sinh, cosh: cosq * sky.cosh + sinq * sky.sinh }, tle, c);
        let unless_flat = |x: Gradient<N>| if tle.i.v < PI / 60.0 { Gradient::ZERO } else { x };
        let ssh = unless_flat(sun.sh / sini0);
        let ssg = sun.sgh - cosi0 * ssh + moon.sgh - unless_flat(cosi0 / sini0 * moon.sh);
        let ssh = ssh + unless_flat(moon.sh / sini0);
        let ssl = sun.sl + moon.sl;
        let thgr = sky.thgr;
        let (resonance, xlamo, bfact) = if (0.00826..=0.00924).contains(&xnq.v) && tle.e.v >= 0.5 {
            (half_day(tle, c), (tle.anomaly + tle.raan + tle.raan).plus(-(thgr + thgr)), (xmdot + xnodot + xnodot).plus(-(THDT + THDT)) + ssl + ssh + ssh)
        } else if xnq.v < 0.0052359877 && xnq.v > 0.0034906585 {
            (synchronous(c), (tle.anomaly + tle.raan + tle.pa).plus(-thgr), (xmdot + omgdot + xnodot).plus(-THDT) + ssl + ssg + ssh)
        } else {
            (Resonance::None, Gradient::ZERO, Gradient::ZERO)
        };
        Self { zmos: sky.zmos, zmol: sky.zmol, sse: sun.se + moon.se, ssi: sun.si + moon.si, ssl, ssg, ssh, sun, moon, resonance, thgr, xlamo, xfact: bfact - xnq, xnq }
    }

    pub fn secular(&self, t: f64, tle: &Elements<N>, c: &Common<N>, cursor: &mut Cursor<N>) -> Slow<N> {
        let mut s = Slow {
            xll: tle.anomaly + c.xmdot * t + self.ssl * t,
            omgadf: tle.pa + c.omgdot * t + self.ssg * t,
            xnode: tle.raan + c.xnodot * t + c.xnodcf * (t * t) + self.ssh * t,
            em: tle.e + self.sse * t, xinc: tle.i + self.ssi * t, xn: c.xn0dp,
        };
        if matches!(self.resonance, Resonance::None) { return s; }
        let (xli, xni) = self.integrate(t, cursor);
        let temp = (-s.xnode).plus(self.thgr).plus(t * THDT);
        s.xll = xli + temp + if matches!(self.resonance, Resonance::Synchronous(_)) { -s.omgadf } else { temp };
        s.xn = xni;
        s
    }

    /// Integrates the resonance equations from the epoch to `t` in whole steps plus a remainder.
    fn integrate(&self, t: f64, cur: &mut Cursor<N>) -> (Gradient<N>, Gradient<N>) {
        if !(cur.time > 0.0 && t > cur.time || cur.time < 0.0 && t < cur.time) { *cur = Cursor { time: 0.0, xli: self.xlamo, xni: self.xnq }; }
        loop {
            let left = t - cur.time;
            let last = left.abs() <= STEP;
            let dt = if last { left } else { STEP.copysign(left) };
            let (d0, d1) = self.derivatives(cur.xli, cur.time);
            let xldot = cur.xni + self.xfact;
            let half_sq = dt * (dt / 2.0);
            let xli = cur.xli + xldot * dt + d0 * half_sq;
            let xni = cur.xni + d0 * dt + d1 * xldot * half_sq;
            if last { return (xli, xni); }
            *cur = Cursor { time: cur.time + dt, xli, xni };
        }
    }

    fn derivatives(&self, xli: Gradient<N>, time: f64) -> (Gradient<N>, Gradient<N>) {
        type Angle<const N: usize> = (Gradient<N>, Gradient<N>);
        // sine and cosine of a sum, of a difference, and of an angle less a constant
        let sum = |(s, c): Angle<N>, (so, co): Angle<N>| (s * co + so * c, c * co - so * s);
        let less = |(s, c): Angle<N>, (so, co): Angle<N>| (s * co - so * c, c * co + so * s);
        let term = |k: Gradient<N>, (s, c): Angle<N>, (cp, sp): (f64, f64)| (k * (s * cp - c * sp), k * (c * cp + s * sp));
        let twice = |(s, c): Angle<N>| (s * c * 2.0, (c * c * 2.0).plus(-1.0));
        let one = xli.sin_cos();
        let two = twice(one);
        match &self.resonance {
            Resonance::None => (Gradient::ZERO, Gradient::ZERO),
            Resonance::Synchronous(del) => {
                let a = term(del[0], one, (0.99139134268488593, 0.13093206501640101));
                let b = term(del[1], two, (0.87051638752972937, -0.49213943048915526));
                let c = term(del[2], sum(two, one), (0.43258117585763334, 0.90159499016666422));
                (a.0 + b.0 + c.0, a.1 + b.1 * 2.0 + c.1 * 3.0)
            }
            Resonance::HalfDay { d, omegaq, omgdot } => {
                const G22: (f64, f64) = (0.87051638752972937, -0.49213943048915526);
                const G32: (f64, f64) = (0.57972190187001149, 0.81481440616389245);
                const G44: (f64, f64) = (-0.22866241528815548, 0.97350577801807991);
                const G52: (f64, f64) = (0.49684831179884198, 0.86783740128127729);
                const G54: (f64, f64) = (-0.29695209575316894, -0.95489237761529999);
                let omega = (*omegaq + *omgdot * time).sin_cos();
                let omega2 = twice(omega);
                let (plus, minus) = (sum(one, omega), less(one, omega));
                let add = |a: Angle<N>, b: Angle<N>| (a.0 + b.0, a.1 + b.1);
                let first = [term(d[1], one, G22), term(d[2], plus, G32), term(d[3], minus, G32), term(d[6], plus, G52), term(d[7], minus, G52)]
                    .into_iter().fold(term(d[0], sum(one, omega2), G22), add);
                let second = [term(d[5], two, G44), term(d[8], sum(two, omega), G54), term(d[9], less(two, omega), G54)]
                    .into_iter().fold(term(d[4], sum(two, omega2), G44), add);
                (first.0 + second.0, first.1 + second.1 * 2.0)
            }
        }
    }

    /// Lunar and solar periodic terms.
    pub fn periodic(&self, t: f64, s: &mut Slow<N>) {
        let effects = |p: &Pull<N>, zm: f64, ze: f64| {
            let (sinzf, coszf) = sin_cos(zm + sin_cos(zm).0 * (2.0 * ze));
            let (f2, f3) = (sinzf * sinzf * 0.5 - 0.25, sinzf * coszf * -0.5);
            let two = |c: &[Gradient<N>]| c[0] * f2 + c[1] * f3;
            [two(&p.e), two(&p.i), two(&p.l) + p.l[2] * sinzf, two(&p.gh) + p.gh[2] * sinzf, two(&p.h)]
        };
        let a = effects(&self.sun, t * ZNS + self.zmos, ZES);
        let b = effects(&self.moon, t * ZNL + self.zmol, ZEL);
        let [pe, pinc, pl, pgh, ph] = std::array::from_fn(|k| a[k] + b[k]);

        let xinc = s.xinc + pinc;
        let (sinis, cosis) = xinc.sin_cos();
        s.em = s.em + pe;
        s.xll = s.xll + pl;
        s.omgadf = s.omgadf + pgh;
        s.xinc = normalized(xinc, 0.0);
        if s.xinc.v.abs() >= 0.2 {
            let v = ph / sinis;
            s.omgadf = s.omgadf - cosis * v;
            s.xnode = s.xnode + v;
        } else {
            // near-equatorial orbits: apply the node change in Cartesian form
            let (sinok, cosok) = s.xnode.sin_cos();
            let k = pinc * cosis + sinis;
            let (alfdp, betdp) = (ph * cosok + k * sinok, -ph * sinok + k * cosok);
            let delta = normalized(alfdp.atan2(betdp) - s.xnode, 0.0);
            let dls = -s.xnode * sinis * pinc;
            s.omgadf = s.omgadf + (dls - cosis * delta);
            s.xnode = s.xnode + delta;
        }
    }
}

fn synchronous<const N: usize>(c: &Common<N>) -> Resonance<N> {
    let &Common { e0sq, cosi0, sini0, xn0dp, .. } = c;
    let aqnv = c.a0dp.inverse();
    let p1 = cosi0.plus(1.0);
    let g200 = (e0sq * (e0sq * 0.8125).plus(-2.5)).plus(1.0);
    let g300 = (e0sq * (e0sq * 6.60937).plus(-6.0)).plus(1.0);
    let f311 = sini0 * 0.9375 * (sini0 * (cosi0 * 3.0).plus(1.0)) - p1 * 0.75;
    let g310 = (e0sq * 2.0).plus(1.0);
    let f220 = p1 * p1 * 0.75;
    let f330 = f220 * p1 * 2.5;
    let base = xn0dp * xn0dp * aqnv * aqnv * 3.0;
    Resonance::Synchronous([base * f311 * g310 * 2.1460748E-6 * aqnv, base * f220 * g200 * (2.0 * 1.7891679E-6), base * f330 * g300 * aqnv * (3.0 * 2.2123015E-7)])
}

fn half_day<const N: usize>(tle: &Elements<N>, c: &Common<N>) -> Resonance<N> {
    let (e, e2, ci, si, theta2) = (tle.e, c.e0sq, c.cosi0, c.sini0, c.theta2);
    let e3 = e * e2;
    let g201 = (-e.plus(-0.64) * 0.440).plus(-0.306);
    let s2 = si * si;
    let f220 = (ci * 2.0 + theta2).plus(1.0) * 0.75;
    let f221 = s2 * 1.5;
    let f321 = si * 1.875 * (-(ci * 2.0) - theta2 * 3.0).plus(1.0);
    let f322 = si * -1.875 * (ci * 2.0 - theta2 * 3.0).plus(1.0);
    let f441 = s2 * f220 * 35.0;
    let f442 = s2 * s2 * 39.3750;
    let f522 = si * 9.84375 * (s2 * (ci * -2.0 + theta2 * -5.0).plus(1.0) + (ci * 4.0 + theta2 * 6.0).plus(-2.0) * 0.33333333);
    let f523 = si * (s2 * (ci * -4.0 + theta2 * 10.0).plus(-2.0) * 4.92187512 + (ci * 2.0 - theta2 * 3.0).plus(1.0) * 6.56250012);
    let f542 = si * 29.53125 * ((ci * -8.0).plus(2.0) + theta2 * (ci * 8.0 + theta2 * 10.0).plus(-12.0));
    let f543 = si * 29.53125 * ((ci * -8.0).plus(-2.0) + theta2 * (ci * 8.0 - theta2 * 10.0).plus(12.0));
    let [g211, g310, g322, g410, g422, g520, g533, g521, g532] = cubics(e.v).map(|k| (e * k[1] + e2 * k[2] + e3 * k[3]) + number(k[0]));
    let aqnv = c.a0dp.inverse();
    let t2 = c.xn0dp * c.xn0dp * aqnv * aqnv * 3.0;
    let t3 = t2 * aqnv;
    let t4 = t3 * aqnv;
    let t5 = t4 * aqnv;
    let (k22, k32, k44, k52, k54) = (t2 * 1.7891679E-6, t3 * 3.7393792E-7, t4 * (2.0 * 7.3636953E-9), t5 * 1.1428639E-7, t5 * (2.0 * 2.1765803E-9));
    Resonance::HalfDay { omegaq: tle.pa, omgdot: c.omgdot, d: [k22 * f220 * g201, k22 * f221 * g211, k32 * f321 * g310, k32 * f322 * g322,
        k44 * f441 * g410, k44 * f442 * g422, k52 * f522 * g520, k52 * f523 * g532, k54 * f542 * g521, k54 * f543 * g533] }
}
