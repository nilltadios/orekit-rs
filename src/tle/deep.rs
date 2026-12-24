//! Deep-space part of SDP4: lunar and solar perturbations, and geopotential resonance for
//! 12-hour and 24-hour orbits.
use super::model::Common;
use super::Tle;
use crate::math::fast::{atan2, normalize_angle, sin_cos, TWO_PI};
use crate::math::lanes::Lanes;
use crate::time::{Date, DateTime, TimeOffset};
use std::f64::consts::PI;

pub(super) const ZNS: f64 = 1.19459E-5;
pub(super) const ZES: f64 = 0.01675;
pub(super) const ZNL: f64 = 1.5835218E-4;
pub(super) const ZEL: f64 = 0.05490;
pub(super) const THDT: f64 = 4.37526908801129966E-3;
/// Integration step for the resonance terms, minutes.
pub(super) const STEP: f64 = 720.0;

/// Direction of the perturbing body's orbit, relative to the satellite's node.
struct Body { cc: f64, ze: f64, zn: f64, sing: f64, cosg: f64, sini: f64, cosi: f64, sinh: f64, cosh: f64 }

/// Secular rates and periodic coefficients due to one body.
#[derive(Clone, Debug, Default)]
struct Pull {
    se: f64, si: f64, sl: f64, sgh: f64, sh: f64,
    e2: f64, e3: f64, i2: f64, i3: f64, l2: f64, l3: f64, l4: f64, gh2: f64, gh3: f64, gh4: f64, h2: f64, h3: f64,
}

#[derive(Clone, Debug)]
enum Resonance {
    None,
    /// 24-hour orbits.
    Synchronous { del: [f64; 3] },
    /// 12-hour eccentric orbits: d2201, d2211, d3210, d3222, d4410, d4422, d5220, d5232, d5421, d5433.
    HalfDay { d: [f64; 10], omegaq: f64, omgdot: f64 },
}

#[derive(Clone, Debug)]
pub(super) struct Deep {
    sun: Pull, moon: Pull,
    zmos: f64, zmol: f64,
    sse: f64, ssi: f64, ssl: f64, ssg: f64, ssh: f64,
    resonance: Resonance,
    thgr: f64, xlamo: f64, xfact: f64, xnq: f64,
}

/// Elements while the deep-space corrections are being applied.
pub(super) struct Elements<const W: usize> {
    pub xll: Lanes<W>, pub omgadf: Lanes<W>, pub xnode: Lanes<W>, pub em: Lanes<W>, pub xinc: Lanes<W>, pub xn: Lanes<W>,
}

/// Last whole resonance step reached, for reuse at a later time in the same direction.
#[derive(Clone, Copy, Debug, Default)]
pub struct ResonanceCursor { time: f64, xli: f64, xni: f64 }

/// Seconds between a UTC calendar date and noon of 1 January 4713 BC, ignoring leap seconds.
fn seconds_since_julian_epoch(t: &DateTime) -> f64 {
    let days = t.date.j2000_day() - Date { year: -4712, month: 1, day: 1 }.j2000_day();
    let in_day = t.second + TimeOffset { seconds: t.hour as i64 * 3600 + t.minute as i64 * 60 - 43200, attos: 0 };
    86400.0 * days as f64 + in_day.to_f64()
}

/// Greenwich sidereal angle as used by the SDP4 reference implementation.
fn theta_g(jd: f64) -> f64 {
    let ut = (jd + 0.5) % 1.0;
    let t = (jd - ut - 2451545.0) / 36525.0;
    let gmst = 24110.54841 + t * (8640184.812866 + t * (0.093104 - t * 6.2E-6));
    let mut gmst = (gmst + 86400.0 * 1.00273790934 * ut) % 86400.0;
    if gmst < 0.0 { gmst += 86400.0; }
    TWO_PI * gmst / 86400.0
}

/// Sidereal angle, mean anomalies of moon and sun, and orientation of the lunar orbit.
pub(super) struct Sky { pub thgr: f64, pub zmol: f64, pub zmos: f64, pub sing: f64, pub cosg: f64, pub sini: f64, pub cosi: f64, pub sinh: f64, pub cosh: f64 }

impl Sky {
    pub fn at(utc: &DateTime) -> Self {
        let jd = seconds_since_julian_epoch(utc) / 86400.0;
        let days = jd - 2415020.0;
        let xnodce = 4.5236020 - 9.2422029e-4 * days;
        let (stem, ctem) = sin_cos(xnodce);
        let c_minus_gam = 0.228027132 * days - 1.1151842;
        let gam = 5.8351514 + 0.0019443680 * days;
        let cosi = 0.91375164 - 0.03568096 * ctem;
        let sini = (1.0 - cosi * cosi).sqrt();
        let sinh = 0.089683511 * stem / sini;
        let cosh = (1.0 - sinh * sinh).sqrt();
        let zx = 0.39785416 * stem / sini;
        let zy = cosh * ctem + 0.91744867 * sinh * stem;
        let (sing, cosg) = sin_cos(atan2(zx, zy) + gam - xnodce);
        Self { thgr: theta_g(jd), zmol: normalize_angle(c_minus_gam, PI), zmos: normalize_angle(6.2565837 + 0.017201977 * days, PI), sing, cosg, sini, cosi, sinh, cosh }
    }
}

fn pull(b: &Body, tle: &Tle, c: &Common, sing: f64, cosg: f64) -> Pull {
    let (e0sq, cosi0, sini0) = (c.e0sq, c.cosi0, c.sini0);
    let a1 = b.cosg * b.cosh + b.sing * b.cosi * b.sinh;
    let a3 = -b.sing * b.cosh + b.cosg * b.cosi * b.sinh;
    let a7 = -b.cosg * b.sinh + b.sing * b.cosi * b.cosh;
    let a8 = b.sing * b.sini;
    let a9 = b.sing * b.sinh + b.cosg * b.cosi * b.cosh;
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
    let z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3;
    let z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4;
    let z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4;
    let z11 = -6.0 * a1 * a5 + e0sq * (-24.0 * x1 * x7 - 6.0 * x3 * x5);
    let z12 = -6.0 * (a1 * a6 + a3 * a5) + e0sq * (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5));
    let z13 = -6.0 * a3 * a6 + e0sq * (-24.0 * x2 * x8 - 6.0 * x4 * x6);
    let z21 = 6.0 * a2 * a5 + e0sq * (24.0 * x1 * x5 - 6.0 * x3 * x7);
    let z22 = 6.0 * (a4 * a5 + a2 * a6) + e0sq * (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8));
    let z23 = 6.0 * a4 * a6 + e0sq * (24.0 * x2 * x6 - 6.0 * x4 * x8);
    let s3 = b.cc / c.xn0dp;
    let s2 = -0.5 * s3 / c.beta0;
    let s4 = s3 * c.beta0;
    let s1 = -15.0 * tle.e * s4;
    let s5 = x1 * x3 + x2 * x4;
    let s6 = x2 * x3 + x1 * x4;
    let s7 = x2 * x4 - x1 * x3;
    let z1 = 3.0 * (a1 * a1 + a2 * a2) + z31 * e0sq;
    let z2 = 6.0 * (a1 * a3 + a2 * a4) + z32 * e0sq;
    let z3 = 3.0 * (a3 * a3 + a4 * a4) + z33 * e0sq;
    let z1 = z1 + z1 + c.beta02 * z31;
    let z2 = z2 + z2 + c.beta02 * z32;
    let z3 = z3 + z3 + c.beta02 * z33;
    Pull {
        se: s1 * b.zn * s5,
        si: s2 * b.zn * (z11 + z13),
        sl: -b.zn * s3 * (z1 + z3 - 14.0 - 6.0 * e0sq),
        sgh: s4 * b.zn * (z31 + z33 - 6.0),
        sh: if tle.i < PI / 60.0 { 0.0 } else { -b.zn * s2 * (z21 + z23) },
        e2: 2.0 * s1 * s6, e3: 2.0 * s1 * s7,
        i2: 2.0 * s2 * z12, i3: 2.0 * s2 * (z13 - z11),
        l2: -2.0 * s3 * z2, l3: -2.0 * s3 * (z3 - z1), l4: -2.0 * s3 * (-21.0 - 9.0 * e0sq) * b.ze,
        gh2: 2.0 * s4 * z32, gh3: 2.0 * s4 * (z33 - z31), gh4: -18.0 * s4 * b.ze,
        h2: -2.0 * s2 * z22, h3: -2.0 * s2 * (z23 - z21),
    }
}

impl Deep {
    pub fn new(tle: &Tle, c: &Common) -> Self {
        let (cosi0, sini0) = (c.cosi0, c.sini0);
        let (sing, cosg) = sin_cos(tle.pa);
        let (sinq, cosq) = sin_cos(tle.raan);
        let Sky { thgr, zmol, zmos, sing: zsingl, cosg: zcosgl, sini: zsinil, cosi: zcosil, sinh: zsinhl, cosh: zcoshl } = Sky::at(&tle.epoch_utc);

        let sun = pull(&Body { cc: 2.9864797E-6, ze: ZES, zn: ZNS, sing: -0.98088458, cosg: 0.1945905,
            sini: 0.39785416, cosi: 0.91744867, sinh: sinq, cosh: cosq }, tle, c, sing, cosg);
        let moon = pull(&Body { cc: 4.7968065E-7, ze: ZEL, zn: ZNL, sing: zsingl, cosg: zcosgl, sini: zsinil, cosi: zcosil,
            sinh: sinq * zcoshl - cosq * zsinhl, cosh: zcoshl * cosq + zsinhl * sinq }, tle, c, sing, cosg);
        let flat = tle.i < PI / 60.0;
        let mut ssh = if flat { 0.0 } else { sun.sh / sini0 };
        let mut ssg = sun.sgh - cosi0 * ssh;
        ssg += moon.sgh - if flat { 0.0 } else { cosi0 / sini0 * moon.sh };
        ssh += if flat { 0.0 } else { moon.sh / sini0 };
        let ssl = sun.sl + moon.sl;

        let xnq = c.xn0dp;
        let (resonance, xlamo, bfact) = if (0.00826..=0.00924).contains(&xnq) && tle.e >= 0.5 {
            let mut b = c.xmdot + c.xnodot + c.xnodot - THDT - THDT;
            b += ssl + ssh + ssh;
            (half_day(tle, c), tle.mean_anomaly + tle.raan + tle.raan - thgr - thgr, b)
        } else if xnq < 0.0052359877 && xnq > 0.0034906585 {
            let b = c.xmdot + c.omgdot + c.xnodot - THDT;
            (synchronous(c), tle.mean_anomaly + tle.raan + tle.pa - thgr, b + ssl + ssg + ssh)
        } else {
            (Resonance::None, 0.0, 0.0)
        };
        Self { zmos, zmol,
            sse: sun.se + moon.se, ssi: sun.si + moon.si, ssl, ssg, ssh,
            sun, moon, resonance, thgr, xlamo, xfact: bfact - xnq, xnq }
    }

    #[inline(always)]
    pub fn secular<const W: usize>(&self, t: [f64; W], tle: &Tle, c: &Common, cursor: &mut ResonanceCursor) -> Elements<W> {
        let resonant = !matches!(self.resonance, Resonance::None);
        let r = t.map(|t| if resonant { self.integrate(t, cursor) } else { (0.0, c.xn0dp) });
        let t = Lanes(t);
        let mut s = Elements {
            xll: tle.mean_anomaly + c.xmdot * t + self.ssl * t,
            omgadf: tle.pa + c.omgdot * t + self.ssg * t,
            xnode: tle.raan + c.xnodot * t + c.xnodcf * (t * t) + self.ssh * t,
            em: tle.e + self.sse * t, xinc: tle.i + self.ssi * t, xn: Lanes(r.map(|v| v.1)),
        };
        if resonant {
            let temp = -s.xnode + self.thgr + t * THDT;
            let last = if matches!(self.resonance, Resonance::Synchronous { .. }) { -s.omgadf } else { temp };
            s.xll = Lanes(r.map(|v| v.0)) + temp + last;
        }
        s
    }

    /// Integrates the resonance equations from the element epoch to `t` in whole steps plus a remainder.
    fn integrate(&self, t: f64, cur: &mut ResonanceCursor) -> (f64, f64) {
        // a saved step is on the path to t only if t lies strictly beyond it on the same side
        if !(cur.time > 0.0 && t > cur.time || cur.time < 0.0 && t < cur.time) {
            *cur = ResonanceCursor { time: 0.0, xli: self.xlamo, xni: self.xnq };
        }
        loop {
            let left = t - cur.time;
            let last = left.abs() <= STEP;
            let dt = if last { left } else { STEP.copysign(left) };
            let (d0, d1) = self.derivatives(cur.xli, cur.time);
            let xldot = cur.xni + self.xfact;
            let half_sq = dt * (dt / 2.0);
            let xli = cur.xli + dt * xldot + half_sq * d0;
            let xni = cur.xni + dt * d0 + half_sq * (d1 * xldot);
            if last { return (xli, xni); }
            *cur = ResonanceCursor { time: cur.time + dt, xli, xni };
        }
    }

    fn derivatives(&self, xli: f64, time: f64) -> (f64, f64) {
        // sin(a - phase) and cos(a - phase) from the sines and cosines of both
        let sd = |s: f64, c: f64, (cp, sp): (f64, f64)| s * cp - c * sp;
        let cd = |s: f64, c: f64, (cp, sp): (f64, f64)| c * cp + s * sp;
        let (s1, c1) = sin_cos(xli);
        let s2 = 2.0 * s1 * c1;
        let c2 = 2.0 * c1 * c1 - 1.0;
        match &self.resonance {
            Resonance::None => (0.0, 0.0),
            Resonance::Synchronous { del } => {
                const P1: (f64, f64) = (0.99139134268488593, 0.13093206501640101);
                const P2: (f64, f64) = (0.87051638752972937, -0.49213943048915526);
                const P3: (f64, f64) = (0.43258117585763334, 0.90159499016666422);
                let s3 = s2 * c1 + c2 * s1;
                let c3 = c2 * c1 - s2 * s1;
                (del[0] * sd(s1, c1, P1) + del[1] * sd(s2, c2, P2) + del[2] * sd(s3, c3, P3),
                 del[0] * cd(s1, c1, P1) + 2.0 * del[1] * cd(s2, c2, P2) + 3.0 * del[2] * cd(s3, c3, P3))
            }
            Resonance::HalfDay { d, omegaq, omgdot } => {
                const G22: (f64, f64) = (0.87051638752972937, -0.49213943048915526);
                const G32: (f64, f64) = (0.57972190187001149, 0.81481440616389245);
                const G44: (f64, f64) = (-0.22866241528815548, 0.97350577801807991);
                const G52: (f64, f64) = (0.49684831179884198, 0.86783740128127729);
                const G54: (f64, f64) = (-0.29695209575316894, -0.95489237761529999);
                let (so, co) = sin_cos(omegaq + omgdot * time);
                let (lm, lp) = ((s1 * co - so * c1, c1 * co + so * s1), (s1 * co + so * c1, c1 * co - so * s1));
                let so2 = 2.0 * so * co;
                let co2 = 2.0 * co * co - 1.0;
                let (l2m, l2p) = ((s2 * co - so * c2, c2 * co + so * s2), (s2 * co + so * c2, c2 * co - so * s2));
                let l2p2 = (s2 * co2 + so2 * c2, c2 * co2 - so2 * s2);
                let lp2 = (s1 * co2 + so2 * c1, c1 * co2 - so2 * s1);
                let first = [(d[0], lp2, G22), (d[1], (s1, c1), G22), (d[2], lp, G32), (d[3], lm, G32), (d[6], lp, G52), (d[7], lm, G52)];
                let second = [(d[4], l2p2, G44), (d[5], (s2, c2), G44), (d[8], l2p, G54), (d[9], l2m, G54)];
                let sum = |t: &[(f64, (f64, f64), (f64, f64))], f: &dyn Fn(f64, f64, (f64, f64)) -> f64| {
                    let mut it = t.iter().map(|&(k, (s, c), p)| k * f(s, c, p));
                    let head = it.next().unwrap_or(0.0);
                    it.fold(head, |a, v| a + v)
                };
                (sum(&first, &sd) + sum(&second, &sd), sum(&first, &cd) + 2.0 * sum(&second, &cd))
            }
        }
    }

    /// Lunar and solar periodic terms.
    #[inline(always)]
    pub fn periodic<const W: usize>(&self, t: Lanes<W>, s: &mut Elements<W>) {
        let terms = |zm: Lanes<W>, ze: f64| {
            let (sinzf, coszf) = (zm + 2.0 * ze * zm.sin_cos().0).sin_cos();
            (0.5 * sinzf * sinzf - 0.25, -0.5 * sinzf * coszf, sinzf)
        };
        let effects = |p: &Pull, (f2, f3, sinzf): (Lanes<W>, Lanes<W>, Lanes<W>)| {
            [p.e2 * f2 + p.e3 * f3, p.i2 * f2 + p.i3 * f3, p.l2 * f2 + p.l3 * f3 + p.l4 * sinzf,
             p.gh2 * f2 + p.gh3 * f3 + p.gh4 * sinzf, p.h2 * f2 + p.h3 * f3]
        };
        let a = effects(&self.sun, terms(self.zmos + ZNS * t, ZES));
        let b = effects(&self.moon, terms(self.zmol + ZNL * t, ZEL));
        let [pe, pinc, pl, pgh, ph] = std::array::from_fn(|k| a[k] + b[k]);

        let xinc = s.xinc + pinc;
        let (sinis, cosis) = xinc.sin_cos();
        s.em = s.em + pe;
        s.xll = s.xll + pl;
        s.omgadf = s.omgadf + pgh;
        s.xinc = xinc.normalize_angle(0.0);
        let steep = !s.xinc.abs().lt(Lanes::splat(0.2));
        let v = ph / sinis;
        let mut omgadf = s.omgadf - cosis * v;
        let mut xnode = s.xnode + v;
        if !steep.all() {
            // near-equatorial orbits: apply the node change in Cartesian form
            let (sinok, cosok) = s.xnode.sin_cos();
            let k = pinc * cosis + sinis;
            let alfdp = ph * cosok + k * sinok;
            let betdp = -ph * sinok + k * cosok;
            let delta = (alfdp.atan2(betdp) - s.xnode).normalize_angle(0.0);
            let dls = -s.xnode * sinis * pinc;
            omgadf = steep.pick(omgadf, s.omgadf + (dls - cosis * delta));
            xnode = steep.pick(xnode, s.xnode + delta);
        }
        s.omgadf = omgadf;
        s.xnode = xnode;
    }
}

fn synchronous(c: &Common) -> Resonance {
    let (e0sq, cosi0, sini0) = (c.e0sq, c.cosi0, c.sini0);
    let aqnv = 1.0 / c.a0dp;
    let p1 = 1.0 + cosi0;
    let g200 = 1.0 + e0sq * (-2.5 + 0.8125 * e0sq);
    let g300 = 1.0 + e0sq * (-6.0 + 6.60937 * e0sq);
    let f311 = 0.9375 * sini0 * sini0 * (1.0 + 3.0 * cosi0) - 0.75 * p1;
    let g310 = 1.0 + 2.0 * e0sq;
    let f220 = 0.75 * p1 * p1;
    let f330 = 2.5 * f220 * p1;
    let base = 3.0 * c.xn0dp * c.xn0dp * aqnv * aqnv;
    Resonance::Synchronous { del: [base * f311 * g310 * 2.1460748E-6 * aqnv, 2.0 * base * f220 * g200 * 1.7891679E-6,
        3.0 * base * f330 * g300 * 2.2123015E-7 * aqnv] }
}

fn half_day(tle: &Tle, c: &Common) -> Resonance {
    let (e, e2, ci, si, theta2) = (tle.e, c.e0sq, c.cosi0, c.sini0, c.theta2);
    let e3 = e * e2;
    // cubic in the eccentricity, summed from the constant term up
    let cubic = |k: [f64; 4]| k[0] + k[1] * e + k[2] * e2 + k[3] * e3;
    let g201 = -0.306 - (e - 0.64) * 0.440;
    let s2 = si * si;
    let f220 = 0.75 * (1.0 + 2.0 * ci + theta2);
    let f221 = 1.5 * s2;
    let f321 = 1.875 * si * (1.0 - 2.0 * ci - 3.0 * theta2);
    let f322 = -1.875 * si * (1.0 + 2.0 * ci - 3.0 * theta2);
    let f441 = 35.0 * s2 * f220;
    let f442 = 39.3750 * s2 * s2;
    let f522 = 9.84375 * si * (s2 * (1.0 - 2.0 * ci - 5.0 * theta2) + 0.33333333 * (-2.0 + 4.0 * ci + 6.0 * theta2));
    let f523 = si * (4.92187512 * s2 * (-2.0 - 4.0 * ci + 10.0 * theta2) + 6.56250012 * (1.0 + 2.0 * ci - 3.0 * theta2));
    let f542 = 29.53125 * si * (2.0 - 8.0 * ci + theta2 * (-12.0 + 8.0 * ci + 10.0 * theta2));
    let f543 = 29.53125 * si * (-2.0 - 8.0 * ci + theta2 * (12.0 + 8.0 * ci - 10.0 * theta2));
    let [g211, g310, g322, g410, g422, g520, g533, g521, g532] = cubics(e).map(cubic);
    let aqnv = 1.0 / c.a0dp;
    let t2 = 3.0 * c.xn0dp * c.xn0dp * aqnv * aqnv;
    let t3 = t2 * aqnv;
    let t4 = t3 * aqnv;
    let t5 = t4 * aqnv;
    let (k22, k32, k44, k52, k54) = (t2 * 1.7891679E-6, t3 * 3.7393792E-7, 2.0 * t4 * 7.3636953E-9, t5 * 1.1428639E-7, 2.0 * t5 * 2.1765803E-9);
    Resonance::HalfDay { omegaq: tle.pa, omgdot: c.omgdot, d: [k22 * f220 * g201, k22 * f221 * g211, k32 * f321 * g310, k32 * f322 * g322,
        k44 * f441 * g410, k44 * f442 * g422, k52 * f522 * g520, k52 * f523 * g532, k54 * f542 * g521, k54 * f543 * g533] }
}

/// Coefficients of the polynomials in the eccentricity `e` for 12-hour orbits, from the constant term up: g211, g310, g322, g410, g422, g520,
/// g533, g521 and g532.
pub(super) fn cubics(e: f64) -> [[f64; 4]; 9] {
    let [g211, g310, g322, g410, g422, g520] = if e <= 0.65 {
        [[3.616, -13.247, 16.290, 0.0], [-19.302, 117.390, -228.419, 156.591], [-18.9068, 109.7927, -214.6334, 146.5816],
         [-41.122, 242.694, -471.094, 313.953], [-146.407, 841.880, -1629.014, 1083.435], [-532.114, 3017.977, -5740.032, 3708.276]]
    } else {
        [[-72.099, 331.819, -508.738, 266.724], [-346.844, 1582.851, -2415.925, 1246.113], [-342.585, 1554.908, -2366.899, 1215.972],
         [-1052.797, 4758.686, -7193.992, 3651.957], [-3581.69, 16178.11, -24462.77, 12422.52],
         if e <= 0.715 { [1464.74, -4664.75, 3763.64, 0.0] } else { [-5149.66, 29936.92, -54087.36, 31324.56] }]
    };
    let [g533, g521, g532] = if e < 0.7 {
        [[-919.2277, 4988.61, -9064.77, 5542.21], [-822.71072, 4568.6173, -8491.4146, 5337.524], [-853.666, 4690.25, -8624.77, 5341.4]]
    } else {
        [[-37995.78, 161616.52, -229838.2, 109377.94], [-51752.104, 218913.95, -309468.16, 146349.42], [-40023.88, 170470.89, -242699.48, 115605.82]]
    };
    [g211, g310, g322, g410, g422, g520, g533, g521, g532]
}
