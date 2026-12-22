use super::deep::{Deep, ResonanceCursor};
use super::Tle;
use crate::math::fast::{atan2, cbrt, cos, normalize_angle, pow, sin, sin_cos, TWO_PI};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

pub(super) const XKE: f64 = 0.0743669161331734132;
const EARTH_RADIUS: f64 = 6378.135;
const CK2: f64 = 0.5 * 1.082616e-3 * 1.0 * 1.0;
const CK4: f64 = -0.375 * -1.65597e-6;
const A3OVK2: f64 = 2.53881e-6 / CK2;

/// The eccentricity has grown past the model's validity (usually a decayed orbit).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TooEccentric(pub f64);

/// Drag terms that apply above 220 km perigee.
#[derive(Clone, Debug)]
struct HighDrag { eta: f64, del_m0: f64, d2: f64, d3: f64, d4: f64, t3: f64, t4: f64, t5: f64, sin_m0: f64, omg: f64, xm: f64, c5: f64 }

#[derive(Clone, Debug)]
enum Regime { Near(Option<HighDrag>), Deep(Box<Deep>) }

/// Quantities shared by the near-Earth and deep-space models.
#[derive(Clone, Debug)]
pub(super) struct Common {
    pub cosi0: f64, pub sini0: f64, pub theta2: f64, pub e0sq: f64, pub beta0: f64, pub beta02: f64,
    pub xn0dp: f64, pub a0dp: f64, pub xmdot: f64, pub omgdot: f64, pub xnodot: f64,
    c1: f64, c4: f64, xnodcf: f64, t2cof: f64,
}

/// Osculating-ready elements at one instant.
struct State { a: f64, e: f64, i: f64, omega: f64, xl: f64, xnode: f64, cosi0: f64, sini0: f64 }

/// An initialized SGP4 or SDP4 model. It never changes after creation, so it can be shared by threads.
#[derive(Clone, Debug)]
pub struct Sgp4 { tle: Tle, c: Common, regime: Regime }

impl Sgp4 {
    /// Picks the deep-space model for periods of 225 minutes and more.
    pub fn new(tle: Tle) -> Self {
        let (e, bstar) = (tle.e, tle.bstar);
        let (sini0, cosi0) = sin_cos(tle.i);
        let ratio = XKE / (tle.mean_motion * 60.0);
        let a1 = cbrt(ratio * ratio);
        let theta2 = cosi0 * cosi0;
        let x3thm1 = 3.0 * theta2 - 1.0;
        let e0sq = e * e;
        let beta02 = 1.0 - e0sq;
        let beta0 = beta02.sqrt();
        let tval = CK2 * 1.5 * x3thm1 / (beta0 * beta02);
        let delta1 = tval / (a1 * a1);
        let a0 = a1 * (1.0 - delta1 * (1.0 / 3.0 + delta1 * (1.0 + 134.0 / 81.0 * delta1)));
        let delta0 = tval / (a0 * a0);
        let xn0dp = tle.mean_motion * 60.0 / (delta0 + 1.0);
        let a0dp = a0 / (1.0 - delta0);

        // atmospheric density profile, adjusted for low perigees
        let perigee = (a0dp * (1.0 - e) - 1.0) * EARTH_RADIUS;
        let (mut s4, mut q0ms24) = (1.0 + 78.0 / EARTH_RADIUS, 1.880279159015270643865e-9);
        if perigee < 156.0 {
            s4 = if perigee <= 98.0 { 20.0 } else { perigee - 78.0 };
            let v = (120.0 - s4) * 1.0 / EARTH_RADIUS;
            let v2 = v * v;
            q0ms24 = v2 * v2;
            s4 = s4 / EARTH_RADIUS + 1.0;
        }
        let pinv = 1.0 / (a0dp * beta02);
        let pinvsq = pinv * pinv;
        let tsi = 1.0 / (a0dp - s4);
        let eta = a0dp * e * tsi;
        let etasq = eta * eta;
        let eeta = e * eta;
        let psisq = (1.0 - etasq).abs();
        let tsi2 = tsi * tsi;
        let coef = q0ms24 * tsi2 * tsi2;
        let coef1 = coef / pow(psisq, 3.5);
        let c2 = coef1 * xn0dp * (a0dp * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq))
            + 0.75 * CK2 * tsi / psisq * x3thm1 * (8.0 + 3.0 * etasq * (8.0 + etasq)));
        let c1 = bstar * c2;
        let x1mth2 = 1.0 - theta2;
        let c4 = 2.0 * xn0dp * coef1 * a0dp * beta02 * (eta * (2.0 + 0.5 * etasq) + e * (0.5 + 2.0 * etasq)
            - 2.0 * CK2 * tsi / (a0dp * psisq) * (-3.0 * x3thm1 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta))
                + 0.75 * x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) * cos(2.0 * tle.pa)));
        let theta4 = theta2 * theta2;
        let temp1 = 3.0 * CK2 * pinvsq * xn0dp;
        let temp2 = temp1 * CK2 * pinvsq;
        let temp3 = 1.25 * CK4 * pinvsq * pinvsq * xn0dp;
        let xmdot = xn0dp + 0.5 * temp1 * beta0 * x3thm1
            + 0.0625 * temp2 * beta0 * (13.0 - 78.0 * theta2 + 137.0 * theta4);
        let omgdot = -0.5 * temp1 * (1.0 - 5.0 * theta2)
            + 0.0625 * temp2 * (7.0 - 114.0 * theta2 + 395.0 * theta4)
            + temp3 * (3.0 - 36.0 * theta2 + 49.0 * theta4);
        let xhdot1 = -temp1 * cosi0;
        let xnodot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * theta2) + 2.0 * temp3 * (3.0 - 7.0 * theta2)) * cosi0;
        let c = Common { cosi0, sini0, theta2, e0sq, beta0, beta02, xn0dp, a0dp, xmdot, omgdot, xnodot,
            c1, c4, xnodcf: 3.5 * beta02 * xhdot1 * c1, t2cof: 1.5 * c1 };

        let regime = if is_deep(&tle, cosi0, a1) {
            Regime::Deep(Box::new(Deep::new(&tle, &c)))
        } else if perigee < 220.0 {
            Regime::Near(None)
        } else {
            let (sin_m0, cos_m0) = sin_cos(tle.mean_anomaly);
            let c1sq = c1 * c1;
            let mut del_m0 = 1.0 + eta * cos_m0;
            del_m0 *= del_m0 * del_m0;
            let d2 = 4.0 * a0dp * tsi * c1sq;
            let temp = d2 * tsi * c1 / 3.0;
            let d3 = (17.0 * a0dp + s4) * temp;
            let d4 = 0.5 * temp * a0dp * tsi * (221.0 * a0dp + 31.0 * s4) * c1;
            let (omg, xm) = if e <= 1e-4 { (0.0, 0.0) } else {
                let c3 = coef * tsi * A3OVK2 * xn0dp * 1.0 * sini0 / e;
                (bstar * c3 * cos(tle.pa), -(2.0 / 3.0) * coef * bstar * 1.0 / eeta)
            };
            Regime::Near(Some(HighDrag { eta, del_m0, d2, d3, d4, t3: d2 + 2.0 * c1sq,
                t4: 0.25 * (3.0 * d3 + c1 * (12.0 * d2 + 10.0 * c1sq)),
                t5: 0.2 * (3.0 * d4 + 12.0 * c1 * d3 + 6.0 * d2 * d2 + 15.0 * c1sq * (2.0 * d2 + c1sq)),
                sin_m0, omg, xm,
                c5: 2.0 * coef1 * a0dp * beta02 * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq) }))
        };
        Self { tle, c, regime }
    }

    pub fn tle(&self) -> &Tle { &self.tle }
    pub fn is_deep_space(&self) -> bool { matches!(self.regime, Regime::Deep(_)) }

    /// Position (m) and velocity (m/s) in TEME.
    pub fn at(&self, date: Epoch) -> Result<(Vector3, Vector3), TooEccentric> {
        self.at_minutes(date.since(self.tle.epoch) / 60.0, &mut ResonanceCursor::default())
    }

    /// Same, `t` minutes after the element epoch. Reusing `cursor` over increasing (or decreasing)
    /// times skips resonance steps already integrated; it never changes the result.
    pub fn at_minutes(&self, t: f64, cursor: &mut ResonanceCursor) -> Result<(Vector3, Vector3), TooEccentric> {
        let s = match &self.regime {
            Regime::Near(h) => self.near(t, h.as_ref()),
            Regime::Deep(d) => self.deep(t, d, cursor),
        };
        s.position_velocity()
    }

    #[inline(always)]
    fn near(&self, t: f64, high: Option<&HighDrag>) -> State {
        let (c, bstar) = (&self.c, self.tle.bstar);
        let xmdf = self.tle.mean_anomaly + c.xmdot * t;
        let omgadf = self.tle.pa + c.omgdot * t;
        let xn0ddf = self.tle.raan + c.xnodot * t;
        let mut omega = omgadf;
        let mut xmp = xmdf;
        let tsq = t * t;
        let xnode = xn0ddf + c.xnodcf * tsq;
        let mut tempa = 1.0 - c.c1 * t;
        let mut tempe = bstar * c.c4 * t;
        let mut templ = c.t2cof * tsq;
        if let Some(h) = high {
            let delm = 1.0 + h.eta * cos(xmdf);
            let delm = h.xm * (delm * delm * delm - h.del_m0);
            let temp = h.omg * t + delm;
            xmp = xmdf + temp;
            omega = omgadf - temp;
            let tcube = tsq * t;
            let tfour = t * tcube;
            tempa = tempa - h.d2 * tsq - h.d3 * tcube - h.d4 * tfour;
            tempe += bstar * h.c5 * (sin(xmp) - h.sin_m0);
            templ = templ + h.t3 * tcube + tfour * (h.t4 + t * h.t5);
        }
        let mut e = self.tle.e - tempe;
        if e < 1e-6 { e = 1e-6; }
        State { a: c.a0dp * tempa * tempa, e, i: self.tle.i, omega, xl: xmp + omega + xnode + c.xn0dp * templ, xnode,
            cosi0: c.cosi0, sini0: c.sini0 }
    }

    fn deep(&self, t: f64, d: &Deep, cursor: &mut ResonanceCursor) -> State {
        let (c, tle) = (&self.c, &self.tle);
        let t2 = t * t;
        let mut s = d.secular(t, tle, c, cursor, tle.pa + c.omgdot * t, tle.raan + c.xnodot * t + c.xnodcf * t2,
            tle.mean_anomaly + c.xmdot * t);
        let tempa = 1.0 - c.c1 * t;
        let ratio = XKE / s.xn;
        let a = cbrt(ratio * ratio) * tempa * tempa;
        s.em -= tle.bstar * c.c4 * t;
        s.xll += c.xn0dp * c.t2cof * t2;
        d.periodic(t, &mut s);
        let (sini0, cosi0) = sin_cos(s.xinc);
        State { a, e: s.em, i: s.xinc, omega: s.omgadf, xl: s.xll + s.omgadf + s.xnode, xnode: s.xnode, cosi0, sini0 }
    }
}

fn is_deep(tle: &Tle, cosi0: f64, a1: f64) -> bool {
    let om_e2 = 1.0 - tle.e * tle.e;
    let temp = CK2 * 1.5 * (3.0 * cosi0 * cosi0 - 1.0) / (om_e2 * om_e2.sqrt());
    let delta1 = temp / (a1 * a1);
    let a0 = a1 * (1.0 - delta1 * (1.0 / 3.0 + delta1 * (delta1 * 134.0 / 81.0 + 1.0)));
    let delta0 = temp / (a0 * a0);
    let xn0dp = tle.mean_motion * 60.0 / (delta0 + 1.0);
    TWO_PI / (xn0dp * 1440.0) >= 1.0 / 6.4
}

impl State {
    /// Long- and short-period corrections, Kepler's equation, and conversion to Cartesian.
    #[inline(always)]
    fn position_velocity(self) -> Result<(Vector3, Vector3), TooEccentric> {
        let State { a, e, i, omega, xl, xnode, cosi0, sini0 } = self;
        let (sin_omega, cos_omega) = sin_cos(omega);
        let axn = e * cos_omega;
        let temp = 1.0 / (a * (1.0 - e * e));
        let xlcof = 0.125 * A3OVK2 * sini0 * (3.0 + 5.0 * cosi0) / (1.0 + cosi0);
        let aycof = 0.25 * A3OVK2 * sini0;
        let xlt = xl + temp * xlcof * axn;
        let ayn = e * sin_omega + temp * aycof;
        let elsq = axn * axn + ayn * ayn;
        let capu = normalize_angle(xlt - xnode, PI);
        let cosi0sq = cosi0 * cosi0;
        let x3thm1 = 3.0 * cosi0sq - 1.0;
        let x1mth2 = 1.0 - cosi0sq;
        let x7thm1 = 7.0 * cosi0sq - 1.0;
        if e > 1.0 - 1e-6 { return Err(TooEccentric(e)); }

        let mut epw = capu;
        let (mut ecos, mut esin, mut sinepw, mut cosepw) = (0.0, 0.0, 0.0, 0.0);
        for j in 0..10 {
            (sinepw, cosepw) = sin_cos(epw);
            ecos = axn * cosepw + ayn * sinepw;
            esin = axn * sinepw - ayn * cosepw;
            let f = capu - epw + esin;
            if f.abs() < 1e-12 { break; }
            let fdot = 1.0 - ecos;
            let mut delta = f / fdot;
            let limit = 1.25 * e.abs();
            // the first step is limited; unlimited steps get a second-order correction
            if j == 0 && delta > limit { delta = limit; }
            else if j == 0 && delta < -limit { delta = -limit; }
            else { delta = f / (fdot + 0.5 * esin * delta); }
            epw += delta;
        }
        let temp = 1.0 - elsq;
        let pl = a * temp;
        let r = a * (1.0 - ecos);
        let ar = a / r;
        let betal = temp.sqrt();
        let temp = esin / (1.0 + betal);
        let cosu = ar * (cosepw - axn + ayn * temp);
        let sinu = ar * (sinepw - ayn - axn * temp);
        let u = atan2(sinu, cosu);
        let sin2u = 2.0 * sinu * cosu;
        let cos2u = 2.0 * cosu * cosu - 1.0;
        let temp1 = CK2 / pl;
        let temp2 = temp1 / pl;
        let rk = r * (1.0 - 1.5 * temp2 * betal * x3thm1) + 0.5 * temp1 * x1mth2 * cos2u;
        let uk = u - 0.25 * temp2 * x7thm1 * sin2u;
        let xnodek = xnode + 1.5 * temp2 * cosi0 * sin2u;
        let xinck = i + 1.5 * temp2 * cosi0 * sini0 * cos2u;
        let ((su, cu), (si, ci), (sn, cn)) = (sin_cos(uk), sin_cos(xinck), sin_cos(xnodek));
        let (xmx, xmy) = (-sn * ci, cn * ci);
        let (ux, uy, uz) = (xmx * su + cn * cu, xmy * su + sn * cu, si * su);
        let cr = 1000.0 * rk * EARTH_RADIUS;
        let rdot = XKE * a.sqrt() * esin / r;
        let rfdot = XKE * pl.sqrt() / r;
        let xn = XKE / (a * a.sqrt());
        let rdotk = rdot - xn * temp1 * x1mth2 * sin2u;
        let rfdotk = rfdot + xn * temp1 * (x1mth2 * cos2u + 1.5 * x3thm1);
        let (vx, vy, vz) = (xmx * cu - cn * su, xmy * cu - sn * su, si * cu);
        const CV: f64 = 1000.0 * EARTH_RADIUS / 60.0;
        Ok((Vector3::new(cr * ux, cr * uy, cr * uz),
            Vector3::new(CV * (rdotk * ux + rfdotk * vx), CV * (rdotk * uy + rfdotk * vy), CV * (rdotk * uz + rfdotk * vz))))
    }
}

/// Propagates every model to every date on `threads` threads. `out` holds x, y, z, vx, vy, vz per
/// (model, date), dates varying fastest; failed points are NaN. Returns the number of failures.
pub fn propagate_grid(models: &[Sgp4], dates: &[Epoch], out: &mut [f64], threads: usize) -> usize {
    let row = 6 * dates.len();
    assert_eq!(out.len(), row * models.len());
    if row == 0 || models.is_empty() { return 0; }
    let run = |models: &[Sgp4], out: &mut [f64]| {
        let mut failed = 0;
        for (m, out) in models.iter().zip(out.chunks_exact_mut(row)) {
            let mut cursor = ResonanceCursor::default();
            for (&d, o) in dates.iter().zip(out.chunks_exact_mut(6)) {
                match m.at_minutes(d.since(m.tle.epoch) / 60.0, &mut cursor) {
                    Ok((p, v)) => o.copy_from_slice(&[p.x, p.y, p.z, v.x, v.y, v.z]),
                    Err(_) => { o.fill(f64::NAN); failed += 1; }
                }
            }
        }
        failed
    };
    let share = models.len().div_ceil(threads.max(1));
    if share == models.len() { return run(models, out); }
    std::thread::scope(|s| {
        let jobs: Vec<_> = models.chunks(share).zip(out.chunks_mut(share * row))
            .map(|(m, o)| s.spawn(move || run(m, o))).collect();
        jobs.into_iter().map(|j| j.join().unwrap()).sum()
    })
}
