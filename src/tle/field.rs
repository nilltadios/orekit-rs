//! SGP4 and SDP4 with derivatives at any date, as `FieldTLEPropagator` with `FieldSGP4` and `FieldDeepSDP4`. They round in another order than the models without derivatives.
use super::deep::{cubics, sky, Sky, STEP, THDT, ZEL, ZES, ZNL, ZNS};
use super::model::{A3OVK2, CK2, CK4, EARTH_RADIUS, MAX_E, XKE};
use super::{Tle, TooEccentric, MU};
use crate::errors::Error;
use crate::coordinates::{FieldPlace, Triple};
use crate::math::gradient::{Gradient, Real};
use crate::math::matrix::Matrix6;
use crate::math::scalar::Scalar;
use crate::orbits::field::normalize_angle;
use crate::time::{FieldEpoch, Scale, Utc};
use std::f64::consts::{PI, TAU};

/// Mean elements of a two-line element set with derivatives, in SI units and radians.
#[derive(Clone, Debug)]
pub struct FieldTle<T> { pub at: FieldEpoch<T>, pub mean_motion: T, pub e: T, pub i: T, pub pa: T, pub raan: T, pub mean_anomaly: T, pub bstar: T }

impl<T: Scalar> FieldTle<T> {
    /// The same with angles between -π and π, as Orekit takes numbers that do not come from lines.
    pub fn normalized(self) -> Self {
        let [pa, raan, mean_anomaly] = [self.pa, self.raan, self.mean_anomaly].map(|x| normalize_angle(x, T::from(PI)));
        Self { pa, raan, mean_anomaly, ..self }
    }

    /// Reads both lines. Nothing has derivatives, but the mean motion can have another last digit than that of [`Tle::parse`].
    pub fn parse(line1: &str, line2: &str, utc: &Utc) -> Result<Self, Error> {
        let tle = Tle::parse(line1, line2, utc)?;
        let mean_motion = T::from(PI) * Tle::turns(line2)? / 43200.0;
        let [e, i, pa, raan, mean_anomaly, bstar] = [tle.e, tle.i, tle.pa, tle.raan, tle.mean_anomaly, tle.bstar].map(T::from);
        Ok(Self { at: tle.epoch.into(), mean_motion, e, i, pa, raan, mean_anomaly, bstar })
    }

    /// The elements that the lines of a set say, which is how `FieldTLE` takes one without derivatives. An error if they do not fit in lines.
    pub fn of(tle: &Tle, utc: &Utc) -> Result<Self, Error> {
        let [first, second] = tle.lines("1 00000U 00001A   00001.00000000  .00000000  00000-0  00000-0 0    03")?;
        Self::parse(&first, &second, utc)
    }

    /// Semi-major axis (m) that goes with the mean motion.
    pub fn semi_major_axis(&self) -> T { (self.mean_motion.square().inverse() * MU).cbrt() }

    /// How many turns the satellite has made at the epoch if it had made those of `former` at the epoch of that.
    pub fn revolution(&self, former: &Tle) -> i32 {
        let turns = (normalize_angle(self.mean_anomaly, T::from(PI)) + self.at.since(&former.epoch.into()) * self.mean_motion) / TAU;
        (f64::from(former.revolution) + turns.value().floor()) as i32
    }

    /// The values alone, with all that has no derivatives from another set of elements.
    pub fn plain(&self, other: &Tle, revolution: i32, utc: &Utc) -> Tle {
        let [mean_motion, e, i, pa, raan, mean_anomaly, bstar] = [self.mean_motion, self.e, self.i, self.pa, self.raan, self.mean_anomaly, self.bstar].map(T::value);
        Tle { epoch: self.at.date, epoch_utc: Scale::Utc(utc).to_date_time(self.at.date), mean_motion, e, i, pa, raan, mean_anomaly, bstar, revolution, ..other.clone() }
    }

    /// Both lines, as [`Tle::lines`] writes them. Only the values can be in them.
    pub fn lines(&self, other: &Tle, revolution: i32, first: &str, utc: &Utc) -> Result<[String; 2], Error> { self.plain(other, revolution, utc).written(first, |x, unit| x / PI * unit) }
}

impl super::Tle {
    /// Derivatives of position and velocity in TEME at the epoch by the mean motion, the eccentricity, the inclination, the argument of the perigee, the node and the mean anomaly (`getJacobianWrtParameters`).
    pub fn by_elements(&self, utc: &Utc) -> Result<Matrix6, Error> {
        let of = |i, x| Gradient::<6>::variable(i, x);
        let tle = FieldTle { at: self.epoch.into(), mean_motion: of(0, self.mean_motion), e: of(1, self.e), i: of(2, self.i), pa: of(3, self.pa), raan: of(4, self.raan), mean_anomaly: of(5, self.mean_anomaly), bstar: self.bstar.into() };
        let (at, bstar) = (tle.at, tle.bstar);
        let there = FieldSgp4::new(tle.normalized(), utc).at(&at, bstar)?;
        Ok(std::array::from_fn(|i| if i < 3 { there.position.0[i].d } else { there.velocity.0[i - 3].d }))
    }
}

/// What both models need.
#[derive(Clone, Debug)]
struct Common<T> { cosi0: T, sini0: T, theta2: T, e0sq: T, beta02: T, beta0: T, xn0dp: T, a0dp: T, xmdot: T, omgdot: T, xnodot: T, c1: T, c4: T, xnodcf: T, t2cof: T }

/// Drag from 220 km of perigee on.
#[derive(Clone, Debug)]
struct High<T> { eta: T, del_m0: T, d2: T, d3: T, d4: T, t3: T, t4: T, t5: T, sin_m0: T, omg: T, xm: T, c5: T }

#[derive(Clone, Debug)]
enum Regime<T> { Low, High(Box<High<T>>), Deep(Box<Deep<T>>) }

/// SGP4 or SDP4 for one set of elements.
#[derive(Clone, Debug)]
pub struct FieldSgp4<T> { tle: FieldTle<T>, c: Common<T>, regime: Regime<T> }

/// Elements at a date before the short-period corrections.
struct Now<T> { a: T, e: T, i: T, omega: T, xl: T, xnode: T, cosi0: T, sini0: T }

/// Whether the period is 225 minutes or more.
fn is_deep<T: Scalar>(tle: &FieldTle<T>) -> bool {
    let ratio = (tle.mean_motion * 60.0).inverse() * XKE;
    let a1 = (ratio * ratio).cbrt();
    let cosi0 = tle.i.cos();
    let temp1 = (cosi0 * (cosi0 * 3.0) - 1.0) * (1.5 * CK2);
    let om_e2 = -(tle.e * tle.e) + 1.0;
    let temp = temp1 / (om_e2 * om_e2.sqrt());
    let delta1 = temp / (a1 * a1);
    let a0 = a1 * (-(delta1 * (delta1 * (delta1 * (134.0 / 81.0) + 1.0) + 1.0 / 3.0)) + 1.0);
    let delta0 = temp / (a0 * a0);
    let xn0dp = tle.mean_motion * 60.0 / (delta0 + 1.0);
    TAU / (xn0dp * 1440.0).value() >= 1.0 / 6.4
}

impl<T: Scalar> FieldSgp4<T> {
    pub fn new(tle: FieldTle<T>, utc: &Utc) -> Self { let deep = is_deep(&tle); Self::with(tle, utc, deep) }

    /// SDP4 if `deep`, otherwise SGP4, whatever the period is.
    pub fn with(tle: FieldTle<T>, utc: &Utc, deep: bool) -> Self {
        let e = tle.e;
        let ratio = (tle.mean_motion * 60.0).inverse() * XKE;
        let a1 = (ratio * ratio).cbrt();
        let cosi0 = tle.i.cos();
        let theta2 = cosi0 * cosi0;
        let x3thm1 = theta2 * 3.0 - 1.0;
        let e0sq = e.square();
        let beta02 = -e0sq + 1.0;
        let beta0 = beta02.sqrt();
        let tval = x3thm1 * (1.5 * CK2) / (beta0 * beta02);
        let delta1 = tval / (a1 * a1);
        let a0 = a1 * (-(delta1 * ((delta1 * (134.0 / 81.0) + 1.0) * delta1 + 1.0 / 3.0)) + 1.0);
        let delta0 = tval / (a0 * a0);
        let xn0dp = tle.mean_motion * 60.0 / (delta0 + 1.0);
        let a0dp = a0 / (-delta0 + 1.0);

        // atmospheric density profile, adjusted for low perigees
        let perigee = (a0dp * (-e + 1.0) - 1.0) * EARTH_RADIUS;
        let (mut s4, mut q0ms24) = (T::from(1.0 + 78.0 / EARTH_RADIUS), T::from(1.880279159015270643865e-9));
        if perigee.value() < 156.0 {
            s4 = if perigee.value() <= 98.0 { T::from(20.0) } else { perigee - 78.0 };
            let v = (-s4 + 120.0) * (1.0 / EARTH_RADIUS);
            q0ms24 = (v * v).square();
            s4 = s4 / EARTH_RADIUS + 1.0;
        }
        let pinvsq = (a0dp * beta02).inverse().square();
        let tsi = (a0dp - s4).inverse();
        let eta = a0dp * e * tsi;
        let etasq = eta.square();
        let eeta = e * eta;
        let psisq = Real::abs(-etasq + 1.0);
        let coef = q0ms24 * (tsi * tsi).square();
        let coef1 = coef / Scalar::pow(psisq, 3.5);
        let c2 = coef1 * xn0dp * (a0dp * (etasq * 1.5 + eeta * (etasq + 4.0) + 1.0) + tsi / psisq * x3thm1 * (0.75 * CK2) * (etasq * (etasq + 8.0) * 3.0 + 8.0));
        let c1 = tle.bstar * c2;
        let sini0 = tle.i.sin();
        let x1mth2 = -theta2 + 1.0;
        let c4 = xn0dp * coef1 * a0dp * 2.0 * beta02 * (eta * (etasq * 0.5 + 2.0) + e * (etasq * 2.0 + 0.5)
            - tsi / (a0dp * psisq) * (2.0 * CK2) * (x3thm1 * -3.0 * (etasq * (eeta * -0.5 + 1.5) + eeta * -2.0 + 1.0)
                + x1mth2 * 0.75 * (etasq * 2.0 - eeta * (etasq + 1.0)) * (tle.pa * 2.0).cos()));
        let theta4 = theta2 * theta2;
        let temp1 = pinvsq * xn0dp * (3.0 * CK2);
        let temp2 = temp1 * pinvsq * CK2;
        let temp3 = pinvsq * pinvsq * xn0dp * (1.25 * CK4);
        let xmdot = xn0dp + temp1 * 0.5 * beta0 * x3thm1 + temp2 * 0.0625 * beta0 * (-(theta2 * 78.0) + 13.0 + theta4 * 137.0);
        let omgdot = temp1 * -0.5 * (-(theta2 * 5.0) + 1.0) + temp2 * 0.0625 * (-(theta2 * 114.0) + theta4 * 395.0 + 7.0) + temp3 * (-(theta2 * 36.0) + theta4 * 49.0 + 3.0);
        let xhdot1 = -temp1 * cosi0;
        let xnodot = xhdot1 + (temp2 * 0.5 * (-(theta2 * 19.0) + 4.0) + temp3 * 2.0 * (-(theta2 * 7.0) + 3.0)) * cosi0;
        let c = Common { cosi0, sini0, theta2, e0sq, beta02, beta0, xn0dp, a0dp, xmdot, omgdot, xnodot, c1, c4, xnodcf: beta02 * xhdot1 * c1 * 3.5, t2cof: c1 * 1.5 };

        let regime = if deep { Regime::Deep(Box::new(Deep::new(&tle, &c, utc))) } else if perigee.value() < 220.0 { Regime::Low } else {
            let (sin_m0, cos_m0) = tle.mean_anomaly.sin_cos();
            let c1sq = c1.square();
            let del_m0 = eta * cos_m0 + 1.0;
            let d2 = a0dp * tsi * c1sq * 4.0;
            let temp = d2 * tsi * c1 / 3.0;
            let d3 = (a0dp * 17.0 + s4) * temp;
            let d4 = temp * 0.5 * a0dp * tsi * (a0dp * 221.0 + s4 * 31.0) * c1;
            let (omg, xm) = if e.value() <= 1e-4 { (T::ZERO, T::ZERO) } else {
                let c3 = coef * tsi * xn0dp * A3OVK2 * (sini0 / e);
                (tle.bstar * c3 * tle.pa.cos(), coef * tle.bstar / eeta * (-2.0 / 3.0))
            };
            Regime::High(Box::new(High { eta, del_m0: del_m0 * del_m0 * del_m0, d2, d3, d4, t3: d2 + c1sq * 2.0,
                t4: (d3 * 3.0 + c1 * (d2 * 12.0 + c1sq * 10.0)) * 0.25,
                t5: (d4 * 3.0 + c1 * 12.0 * d3 + d2 * d2 * 6.0 + c1sq * 15.0 * (d2 * 2.0 + c1sq)) * 0.2,
                sin_m0, omg, xm, c5: coef1 * 2.0 * a0dp * beta02 * ((etasq + eeta) * 2.75 + eeta * etasq + 1.0) }))
        };
        Self { tle, c, regime }
    }

    pub fn tle(&self) -> &FieldTle<T> { &self.tle }
    pub fn is_deep_space(&self) -> bool { matches!(self.regime, Regime::Deep(_)) }

    /// Position (m) and velocity (m/s) in TEME. Part of the drag takes `bstar` in place of that of the elements, which can have other derivatives.
    pub fn at(&self, at: &FieldEpoch<T>, bstar: T) -> Result<FieldPlace<T>, TooEccentric> {
        let t = at.since(&self.tle.at) / 60.0;
        let now = match &self.regime {
            Regime::Low => self.near(t, bstar, None),
            Regime::High(high) => self.near(t, bstar, Some(high)),
            Regime::Deep(deep) => deep.at(t, bstar, &self.tle, &self.c),
        };
        now.place()
    }

    fn near(&self, t: T, bstar: T, high: Option<&High<T>>) -> Now<T> {
        let (tle, c) = (&self.tle, &self.c);
        let xmdf = tle.mean_anomaly + c.xmdot * t;
        let omgadf = tle.pa + c.omgdot * t;
        let xn0ddf = tle.raan + c.xnodot * t;
        let (mut omega, mut xmp) = (omgadf, xmdf);
        let tsq = t.square();
        let xnode = xn0ddf + c.xnodcf * tsq;
        let mut tempa = -(c.c1 * t) + 1.0;
        let mut tempe = bstar * c.c4 * t;
        let mut templ = c.t2cof * tsq;
        if let Some(h) = high {
            let delm = h.eta * xmdf.cos() + 1.0;
            let temp = h.omg * t + h.xm * (delm.square() * delm - h.del_m0);
            xmp = xmdf + temp;
            omega = omgadf - temp;
            let tcube = tsq * t;
            let tfour = t * tcube;
            tempa = tempa - h.d2 * tsq - h.d3 * tcube - h.d4 * tfour;
            tempe = tempe + bstar * h.c5 * (xmp.sin() - h.sin_m0);
            templ = templ + h.t3 * tcube + tfour * (h.t4 + t * h.t5);
        }
        let mut e = tle.e - tempe;
        if e.value() < 1e-6 { e = T::from(1e-6); }
        Now { a: c.a0dp * tempa * tempa, e, i: tle.i, omega, xl: xmp + omega + xnode + c.xn0dp * templ, xnode, cosi0: c.cosi0, sini0: c.sini0 }
    }
}

impl<T: Scalar> Now<T> {
    /// Long- and short-period corrections, Kepler's equation, and position and velocity.
    fn place(self) -> Result<FieldPlace<T>, TooEccentric> {
        let Self { a, e, i, omega, xl, xnode, cosi0, sini0 } = self;
        let axn = e * omega.cos();
        let temp = (a * (-(e * e) + 1.0)).inverse();
        let xlcof = sini0 * (0.125 * A3OVK2) * ((cosi0 * 5.0 + 3.0) / (cosi0 + 1.0));
        let aycof = sini0 * (0.25 * A3OVK2);
        let xlt = xl + temp * xlcof * axn;
        let ayn = e * omega.sin() + temp * aycof;
        let elsq = axn.square() + ayn.square();
        let capu = normalize_angle(xlt - xnode, T::from(PI));
        let cosi0_sq = cosi0.square();
        let x3thm1 = cosi0_sq * 3.0 - 1.0;
        let x1mth2 = -cosi0_sq + 1.0;
        let x7thm1 = cosi0_sq * 7.0 - 1.0;
        if e.value() > MAX_E { return Err(TooEccentric(e.value())); }

        let mut epw = capu;
        let [mut ecos, mut esin, mut sinepw, mut cosepw] = [T::ZERO; 4];
        for j in 0..10 {
            (sinepw, cosepw) = (epw.sin(), epw.cos());
            ecos = axn * cosepw + ayn * sinepw;
            esin = axn * sinepw - ayn * cosepw;
            let f = capu - epw + esin;
            if f.value().abs() < 1e-12 { break; }
            let fdot = -ecos + 1.0;
            let mut delta = f / fdot;
            // the first step is limited; only steps within the limit get the correction of second order
            let limit = Real::abs(e) * 1.25;
            if j == 0 && delta.value() > limit.value() { delta = limit; }
            else if j == 0 && delta.value() < -limit.value() { delta = -limit; }
            else { delta = f / (fdot + esin * 0.5 * delta); }
            epw = epw + delta;
        }
        let temp = -elsq + 1.0;
        let pl = a * temp;
        let r = a * (-ecos + 1.0);
        let ar = a / r;
        let betal = temp.sqrt();
        let temp = esin / (betal + 1.0);
        let cosu = ar * (cosepw - axn + ayn * temp);
        let sinu = ar * (sinepw - ayn - axn * temp);
        let u = sinu.atan2(cosu);
        let sin2u = sinu * cosu * 2.0;
        let cos2u = cosu * cosu * 2.0 - 1.0;
        let temp1 = pl.inverse() * CK2;
        let temp2 = temp1 / pl;
        let rk = r * (temp2 * betal * x3thm1 * -1.5 + 1.0) + temp1 * x1mth2 * cos2u * 0.5;
        let uk = u - temp2 * x7thm1 * sin2u * 0.25;
        let xnodek = xnode + temp2 * cosi0 * sin2u * 1.5;
        let xinck = i + temp2 * cosi0 * sini0 * cos2u * 1.5;
        let [(su, cu), (si, ci), (sn, cn)] = [uk, xinck, xnodek].map(|x| (x.sin(), x.cos()));
        let (xmx, xmy) = (-sn * ci, cn * ci);
        let (ux, uy, uz) = (xmx * su + cn * cu, xmy * su + sn * cu, si * su);
        let cr = rk * (1000.0 * EARTH_RADIUS);
        let sqrt_a = a.sqrt();
        let rdot = sqrt_a * (esin / r) * XKE;
        let rfdot = pl.sqrt() / r * XKE;
        let xn = (a * sqrt_a).inverse() * XKE;
        let rdotk = rdot - xn * temp1 * x1mth2 * sin2u;
        let rfdotk = rfdot + xn * temp1 * (x1mth2 * cos2u + x3thm1 * 1.5);
        let (vx, vy, vz) = (xmx * cu - cn * su, xmy * cu - sn * su, si * cu);
        const CV: f64 = 1000.0 * EARTH_RADIUS / 60.0;
        let speed = |u: T, v: T| (rdotk * u + rfdotk * v) * CV;
        Ok(FieldPlace { position: Triple([cr * ux, cr * uy, cr * uz]), velocity: Triple([speed(ux, vx), speed(uy, vy), speed(uz, vz)]), acceleration: Triple::ZERO })
    }
}

/// Periodic coefficients due to the Sun or the Moon.
#[derive(Clone, Copy, Debug)]
struct Pull<T> { e: [T; 2], i: [T; 2], l: [T; 3], gh: [T; 3], h: [T; 2] }

#[derive(Clone, Debug)]
enum Resonance<T> {
    None,
    /// 24-hour orbits.
    Synchronous([T; 3]),
    /// 12-hour eccentric orbits: d2201, d2211, d3210, d3222, d4410, d4422, d5220, d5232, d5421, d5433.
    HalfDay([T; 10]),
}

/// Influence of the Sun, the Moon and the uneven Earth on high orbits.
#[derive(Clone, Debug)]
struct Deep<T> { pulls: [Pull<T>; 2], anomalies: [f64; 2], greenwich: f64, sse: T, ssi: T, ssl: T, ssg: T, ssh: T, resonance: Resonance<T>, xlamo: T, xfact: T }

impl<T: Scalar> Deep<T> {
    fn new(tle: &FieldTle<T>, c: &Common<T>, utc: &Utc) -> Self {
        let &Common { cosi0, sini0, e0sq, beta02, beta0, xn0dp: xnq, .. } = c;
        let (sing, cosg) = tle.pa.sin_cos();
        let (sinq, cosq) = tle.raan.sin_cos();
        let aqnv = c.a0dp.inverse();
        let Sky { greenwich, anomalies, bodies } = sky(&tle.at.reading(Scale::Utc(utc)));
        let flat = tle.i.value() < (T::from(PI) / 60.0).value();
        let [mut sse, mut ssi, mut ssl, mut ssg, mut ssh] = [T::ZERO; 5];
        let pulls = std::array::from_fn(|k| {
            let b = &bodies[k];
            let [zcosg, zsing, zcosi, zsini] = [b.cosg, b.sing, b.cosi, b.sini].map(T::from);
            let (zsinh, zcosh) = if k == 0 { (sinq, cosq) } else { (sinq * b.cosh - cosq * b.sinh, cosq * b.cosh + sinq * b.sinh) };
            let a1 = zcosh * zcosg + zsinh * zsing * zcosi;
            let a3 = zcosh * -zsing + zsinh * zcosg * zcosi;
            let a7 = -zsinh * zcosg + zcosh * zcosi * zsing;
            let a8 = zsing * zsini;
            let a9 = zsinh * zsing + zcosh * zcosi * zcosg;
            let a10 = zcosg * zsini;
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
            let s3 = xnq.inverse() * b.cc;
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
            let se = s1 * b.zn * s5;
            let si = s2 * b.zn * (z11 + z13);
            let sl = s3 * -b.zn * (z1 + z3 - 14.0 - e0sq * 6.0);
            let sgh = s4 * b.zn * (z31 + z33 - 6.0);
            let sh = if flat { T::ZERO } else { s2 * -b.zn * (z21 + z23) };
            if k == 0 {
                (sse, ssi, ssl) = (se, si, sl);
                ssh = if flat { T::ZERO } else { sh / sini0 };
                ssg = sgh - cosi0 * ssh;
            } else {
                (sse, ssi, ssl) = (sse + se, ssi + si, ssl + sl);
                ssg = ssg + sgh - if flat { T::ZERO } else { cosi0 / sini0 * sh };
                ssh = ssh + if flat { T::ZERO } else { sh / sini0 };
            }
            Pull { e: [s1 * s6 * 2.0, s1 * s7 * 2.0], i: [s2 * z12 * 2.0, s2 * (z13 - z11) * 2.0],
                l: [s3 * z2 * -2.0, s3 * (z3 - z1) * -2.0, s3 * (e0sq * -9.0 + -21.0) * b.ze * -2.0],
                gh: [s4 * z32 * 2.0, s4 * (z33 - z31) * 2.0, s4 * b.ze * -18.0], h: [s2 * z22 * -2.0, s2 * (z23 - z21) * -2.0] }
        });

        let n = xnq.value();
        let (resonance, xlamo, bfact) = if (0.00826..=0.00924).contains(&n) && tle.e.value() >= 0.5 {
            let bfact = c.xmdot + c.xnodot + c.xnodot - (THDT + THDT) + ssl + ssh + ssh;
            (Resonance::HalfDay(half_day(tle, c, aqnv)), tle.mean_anomaly + tle.raan + tle.raan - (greenwich + greenwich), bfact)
        } else if n < 0.0052359877 && n > 0.0034906585 {
            let more = cosi0 + 1.0;
            let g200 = e0sq * (e0sq * 0.8125 + -2.5) + 1.0;
            let g300 = e0sq * (e0sq * 6.60937 + -6.0) + 1.0;
            let f311 = sini0 * 0.9375 * (sini0 * (cosi0 * 3.0 + 1.0)) - more * 0.75;
            let g310 = e0sq * 2.0 + 1.0;
            let f220 = more * more * 0.75;
            let f330 = f220 * more * 2.5;
            let base = xnq * xnq * aqnv * aqnv * 3.0;
            let del = [base * f311 * g310 * 2.1460748E-6 * aqnv, base * f220 * g200 * (2.0 * 1.7891679E-6), base * f330 * g300 * aqnv * (3.0 * 2.2123015E-7)];
            (Resonance::Synchronous(del), tle.mean_anomaly + tle.raan + tle.pa - greenwich, c.xmdot + c.omgdot + c.xnodot - THDT + ssl + ssg + ssh)
        } else { (Resonance::None, T::ZERO, T::ZERO) };
        Self { pulls, anomalies, greenwich, sse, ssi, ssl, ssg, ssh, resonance, xlamo, xfact: bfact - xnq }
    }

    fn at(&self, t: T, bstar: T, tle: &FieldTle<T>, c: &Common<T>) -> Now<T> {
        let omgadf = tle.pa + c.omgdot * t;
        let tsq = t.square();
        let xnode = tle.raan + c.xnodot * t + c.xnodcf * tsq;
        let xll = tle.mean_anomaly + c.xmdot * t;
        let mut xn = c.xn0dp;

        // what grows with time
        let mut xll = xll + self.ssl * t;
        let omgadf = omgadf + self.ssg * t;
        let xnode = xnode + self.ssh * t;
        let em = tle.e + self.sse * t;
        let xinc = tle.i + self.ssi * t;
        if !matches!(self.resonance, Resonance::None) {
            let xli;
            (xli, xn) = self.integrate(t, tle, c);
            let temp = -xnode + self.greenwich + t * THDT;
            xll = xli + temp + if matches!(self.resonance, Resonance::Synchronous(_)) { -omgadf } else { temp };
        }

        let tempa = -(c.c1 * t) + 1.0;
        let ratio = xn.inverse() * XKE;
        let a = (ratio * ratio).cbrt() * tempa * tempa;
        let em = em - bstar * c.c4 * t;
        let xll = xll + c.xn0dp * c.t2cof * tsq;

        // what comes back
        let effects = |k: usize, zn: f64, ze: f64| {
            let zm = t * zn + self.anomalies[k];
            let (sinzf, coszf) = (zm + zm.sin() * (2.0 * ze)).sin_cos();
            let f2 = sinzf * sinzf * 0.5 - 0.25;
            let f3 = sinzf * coszf * -0.5;
            let p = &self.pulls[k];
            let two = |c: [T; 2]| c[0] * f2 + c[1] * f3;
            let three = |c: [T; 3]| c[0] * f2 + c[1] * f3 + c[2] * sinzf;
            [two(p.e), two(p.i), three(p.l), three(p.gh), two(p.h)]
        };
        let (sun, moon) = (effects(0, ZNS, ZES), effects(1, ZNL, ZEL));
        let [pe, pinc, pl, pgh, ph]: [T; 5] = std::array::from_fn(|k| sun[k] + moon[k]);
        let xinc = xinc + pinc;
        let (sinis, cosis) = xinc.sin_cos();
        let em = em + pe;
        let xll = xll + pl;
        let omgadf = omgadf + pgh;
        let xinc = normalize_angle(xinc, T::ZERO);
        let (omgadf, xnode) = if xinc.value().abs() >= 0.2 {
            let v = ph / sinis;
            (omgadf - cosis * v, xnode + v)
        } else {
            let (sinok, cosok) = xnode.sin_cos();
            let alfdp = ph * cosok + (pinc * cosis + sinis) * sinok;
            let betdp = -ph * sinok + (pinc * cosis + sinis) * cosok;
            let delta = normalize_angle(alfdp.atan2(betdp) - xnode, T::ZERO);
            let dls = -xnode * sinis * pinc;
            (omgadf + (dls - cosis * delta), xnode + delta)
        };
        let (sini0, cosi0) = xinc.sin_cos();
        Now { a, e: em, i: xinc, omega: omgadf, xl: xll + omgadf + xnode, xnode, cosi0, sini0 }
    }

    /// Longitude and mean motion under resonance, from the epoch on in steps of half a day and a last one without derivatives of its length.
    fn integrate(&self, t: T, tle: &FieldTle<T>, c: &Common<T>) -> (T, T) {
        let (mut time, mut xli, mut xni) = (T::ZERO, self.xlamo, c.xn0dp);
        loop {
            let left = (t - time).value();
            let last = !(left > STEP || left < -STEP);
            let dt = if last { left } else { STEP.copysign(left) };
            let (d0, d1) = self.slopes(xli, tle.pa + c.omgdot * time);
            let xldot = xni + self.xfact;
            let half = dt * (dt / 2.0);
            let d1 = d1 * (T::ONE * xldot);
            xli = xli + xldot * dt + d0 * half;
            xni = xni + d0 * dt + d1 * half;
            if last { return (xli, xni); }
            time = time + dt;
        }
    }

    fn slopes(&self, xli: T, xomi: T) -> (T, T) {
        type Phase = (f64, f64);
        let sd = |(s, c): (T, T), (cp, sp): Phase| s * cp - c * sp;
        let cd = |(s, c): (T, T), (cp, sp): Phase| c * cp + s * sp;
        let one @ (s1, c1) = xli.sin_cos();
        let two @ (s2, c2) = (s1 * c1 * 2.0, c1 * c1 * 2.0 - 1.0);
        match &self.resonance {
            Resonance::None => (T::ZERO, T::ZERO),
            Resonance::Synchronous(del) => {
                const P: [Phase; 3] = [(0.99139134268488593, 0.13093206501640101), (0.87051638752972937, -0.49213943048915526), (0.43258117585763334, 0.90159499016666422)];
                let three = (s2 * c1 + c2 * s1, c2 * c1 - s2 * s1);
                (del[0] * sd(one, P[0]) + del[1] * sd(two, P[1]) + del[2] * sd(three, P[2]), del[0] * cd(one, P[0]) + del[1] * cd(two, P[1]) * 2.0 + del[2] * cd(three, P[2]) * 3.0)
            }
            Resonance::HalfDay(d) => {
                const G22: Phase = (0.87051638752972937, -0.49213943048915526);
                const G32: Phase = (0.57972190187001149, 0.81481440616389245);
                const G44: Phase = (-0.22866241528815548, 0.97350577801807991);
                const G52: Phase = (0.49684831179884198, 0.86783740128127729);
                const G54: Phase = (-0.29695209575316894, -0.95489237761529999);
                let (so, co) = xomi.sin_cos();
                let less = (s1 * co - so * c1, c1 * co + so * s1);
                let more = (s1 * co + so * c1, c1 * co - so * s1);
                let (so2, co2) = (so * co * 2.0, co * co * 2.0 - 1.0);
                let two_less = (s2 * co - so * c2, c2 * co + so * s2);
                let two_more = (s2 * co + so * c2, c2 * co - so * s2);
                let both_twice = (s2 * co2 + so2 * c2, c2 * co2 - so2 * s2);
                let more_twice = (s1 * co2 + so2 * c1, c1 * co2 - so2 * s1);
                let first = [(d[0], more_twice, G22), (d[1], one, G22), (d[2], more, G32), (d[3], less, G32), (d[6], more, G52), (d[7], less, G52)];
                let second = [(d[4], both_twice, G44), (d[5], two, G44), (d[8], two_more, G54), (d[9], two_less, G54)];
                let sum = |terms: &[(T, (T, T), Phase)], f: &dyn Fn((T, T), Phase) -> T| terms.iter().map(|&(k, x, p)| k * f(x, p)).reduce(|a, b| a + b).unwrap_or(T::ZERO);
                (sum(&first, &sd) + sum(&second, &sd), sum(&first, &cd) + sum(&second, &cd) * 2.0)
            }
        }
    }
}

fn half_day<T: Scalar>(tle: &FieldTle<T>, c: &Common<T>, aqnv: T) -> [T; 10] {
    let (e, e2, ci, si, theta2) = (tle.e, c.e0sq, c.cosi0, c.sini0, c.theta2);
    let g201 = -(e - 0.64) * 0.440 + -0.306;
    let e3 = e * e2;
    let s2 = si * si;
    let f220 = (ci * 2.0 + theta2 + 1.0) * 0.75;
    let f221 = s2 * 1.5;
    let f321 = si * 1.875 * (-(ci * 2.0) - theta2 * 3.0 + 1.0);
    let f322 = si * -1.875 * (ci * 2.0 - theta2 * 3.0 + 1.0);
    let f441 = s2 * f220 * 35.0;
    let f442 = s2 * s2 * 39.3750;
    let f522 = si * 9.84375 * (s2 * (ci * -2.0 + theta2 * -5.0 + 1.0) + (ci * 4.0 + theta2 * 6.0 + -2.0) * 0.33333333);
    let f523 = si * (s2 * (ci * -4.0 + theta2 * 10.0 + -2.0) * 4.92187512 + (ci * 2.0 - theta2 * 3.0 + 1.0) * 6.56250012);
    let f542 = si * 29.53125 * (ci * -8.0 + 2.0 + theta2 * (ci * 8.0 + theta2 * 10.0 + -12.0));
    let f543 = si * 29.53125 * (ci * -8.0 + -2.0 + theta2 * (ci * 8.0 - theta2 * 10.0 + 12.0));
    // where there is no cubic term Orekit adds none, not even a zero
    let [g211, g310, g322, g410, g422, g520, g533, g521, g532] = cubics(e.value()).map(|k| {
        let sum = e * k[1] + e2 * k[2];
        (if k[3] == 0.0 { sum } else { sum + e3 * k[3] }) + k[0]
    });
    let t2 = c.xn0dp * c.xn0dp * aqnv * aqnv * 3.0;
    let t3 = t2 * aqnv;
    let t4 = t3 * aqnv;
    let t5 = t4 * aqnv;
    let (k22, k32, k44, k52, k54) = (t2 * 1.7891679E-6, t3 * 3.7393792E-7, t4 * (2.0 * 7.3636953E-9), t5 * 1.1428639E-7, t5 * (2.0 * 2.1765803E-9));
    [k22 * f220 * g201, k22 * f221 * g211, k32 * f321 * g310, k32 * f322 * g322, k44 * f441 * g410, k44 * f442 * g422, k52 * f522 * g520, k52 * f523 * g532, k54 * f542 * g521, k54 * f543 * g533]
}
