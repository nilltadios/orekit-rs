//! Derivatives of the states of SGP4 and SDP4: by the position and velocity at the epoch, by the drag term, and by the elements.
//!
//! The models are written again for numbers that carry derivatives, because Orekit rounds those differently.
mod deep;

use super::model::{A3OVK2, CK2, CK4, EARTH_RADIUS, MAX_E, XKE};
use super::{Sgp4, Tle, MU};
use crate::analytical::partials::{equinoctial_from_state, mean_elements, normalized, number, rows, state, Keplerian, Rows, Start, State};
use crate::analytical::Rejected;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{pow, TWO_PI};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::orbits::smooth::Smooth;
use crate::orbits::Anomaly;
use crate::time::{DateTime, Epoch};
use deep::{Cursor, Deep};
use std::f64::consts::PI;

/// Writes the derivatives of position and velocity in TEME at every date by those at the epoch of the elements and, with `N` = 7, by
/// the drag term in a last column. As for the other models (see [`crate::analytical::partials::kepler`]) they depend on the dates asked for before.
/// Like Orekit, this looks for the elements again that give the state at the epoch.
pub fn matrices<const N: usize>(model: &Sgp4, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Rejected> {
    const { assert!(N == 6 || N == 7) };
    let tle = model.tle();
    let (position, velocity) = model.at(tle.epoch).map_err(|_| Rejected::TooEccentric)?;
    matrices_from(&Start { date: tle.epoch, position, velocity, mu: MU }, tle.bstar, &tle.epoch_utc, dates, out)
}

/// The same for the elements that give any state, whose date in UTC is `epoch`, with this drag term.
pub(crate) fn matrices_from<const N: usize>(start: &Start, bstar: f64, epoch: &DateTime, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Rejected> {
    let drag = if N == 7 { Gradient::variable(6, bstar) } else { number(bstar) };
    let model = Model::new(Elements::from_state(start.state(), drag, epoch)?, epoch);
    model.state(0.0, &mut Cursor::default())?;
    let mut cursor = Cursor::default();
    rows(start, dates, out, |dt| model.state(dt / 60.0, &mut cursor).ok());
    Ok(())
}

/// Derivatives of position and velocity at the epoch by the mean motion, eccentricity, inclination, argument of perigee, node and mean anomaly.
pub fn by_elements(tle: &Tle) -> Result<Rows<6>, Rejected> {
    let v = Gradient::variable;
    let elements = Elements::new(v(0, tle.mean_motion), v(1, tle.e), v(2, tle.i), v(3, tle.pa), v(4, tle.raan), v(5, tle.mean_anomaly), number(tle.bstar));
    let [p, v] = Model::new(elements, &tle.epoch_utc).state(0.0, &mut Cursor::default())?;
    Ok(std::array::from_fn(|i| if i < 3 { p.0[i] } else { v.0[i - 3] }.d))
}

/// The elements of a set that the models use.
struct Elements<const N: usize> { n: Gradient<N>, e: Gradient<N>, i: Gradient<N>, pa: Gradient<N>, raan: Gradient<N>, anomaly: Gradient<N>, bstar: Gradient<N> }

impl<const N: usize> Elements<N> {
    fn new(n: Gradient<N>, e: Gradient<N>, i: Gradient<N>, pa: Gradient<N>, raan: Gradient<N>, anomaly: Gradient<N>, bstar: Gradient<N>) -> Self {
        let [pa, raan, anomaly] = [pa, raan, anomaly].map(|x| normalized(x, PI));
        Self { n, e, i, pa, raan, anomaly, bstar }
    }

    fn from_kepler(k: &Keplerian<N>, bstar: Gradient<N>) -> Self {
        let a = k.a.abs();
        Self::new((a.inverse() * number(MU)).sqrt() / a, k.e, k.i, k.perigee, k.node, k.angle(Anomaly::Mean), bstar)
    }

    /// Those that give this state at the epoch; see [`Tle::from_state`].
    fn from_state(given: State<N>, bstar: Gradient<N>, epoch: &DateTime) -> Result<Self, Rejected> {
        let kepler = Keplerian::from_state(given, MU);
        let theory = |k: &Keplerian<N>| equinoctial_from_state(Model::new(Self::from_kepler(k, number(0.0)), epoch).state(0.0, &mut Cursor::default())?, MU);
        let mean = mean_elements(kepler, kepler.equinoctial(), 6378135.0, Tle::SEARCH, theory, |x| Keplerian::from_state(state(x, MU), MU))?;
        Ok(Self::from_kepler(&mean, bstar))
    }
}

/// Quantities shared by the near-Earth and deep-space models.
struct Common<const N: usize> {
    cosi0: Gradient<N>, sini0: Gradient<N>, theta2: Gradient<N>, e0sq: Gradient<N>, beta0: Gradient<N>, beta02: Gradient<N>, xn0dp: Gradient<N>, a0dp: Gradient<N>,
    xmdot: Gradient<N>, omgdot: Gradient<N>, xnodot: Gradient<N>, c1: Gradient<N>, c4: Gradient<N>, xnodcf: Gradient<N>, t2cof: Gradient<N>,
}

/// Drag terms that apply above 220 km perigee.
struct HighDrag<const N: usize> {
    eta: Gradient<N>, del_m0: Gradient<N>, d2: Gradient<N>, d3: Gradient<N>, d4: Gradient<N>, t3: Gradient<N>, t4: Gradient<N>, t5: Gradient<N>,
    sin_m0: Gradient<N>, omg: Gradient<N>, xm: Gradient<N>, c5: Gradient<N>,
}

enum Regime<const N: usize> { Near(Option<HighDrag<N>>), Deep(Box<Deep<N>>) }

struct Model<const N: usize> { tle: Elements<N>, c: Common<N>, regime: Regime<N> }

/// Elements at a date, before the short-period corrections.
struct Now<const N: usize> {
    a: Gradient<N>, e: Gradient<N>, i: Gradient<N>, omega: Gradient<N>, xl: Gradient<N>, xnode: Gradient<N>, cosi0: Gradient<N>, sini0: Gradient<N>,
}

impl<const N: usize> Model<N> {
    fn new(tle: Elements<N>, epoch: &DateTime) -> Self {
        let Elements { n, e, i, pa, anomaly, bstar, .. } = tle;
        let ratio = (n * 60.0).inverse() * XKE;
        let a1 = (ratio * ratio).cbrt();
        let (sini0, cosi0) = i.sin_cos();
        let theta2 = cosi0 * cosi0;
        let x3thm1 = (theta2 * 3.0).plus(-1.0);
        let e0sq = e.square();
        let beta02 = (-e0sq).plus(1.0);
        let beta0 = beta02.sqrt();
        let tval = x3thm1 * (1.5 * CK2) / (beta0 * beta02);
        let delta1 = tval / (a1 * a1);
        let a0 = a1 * (-(delta1 * ((delta1 * (134.0 / 81.0)).plus(1.0) * delta1).plus(1.0 / 3.0))).plus(1.0);
        let delta0 = tval / (a0 * a0);
        let xn0dp = n * 60.0 / delta0.plus(1.0);
        let a0dp = a0 / (-delta0).plus(1.0);

        // atmospheric density profile, adjusted for low perigees
        let perigee = (a0dp * (-e).plus(1.0)).plus(-1.0) * EARTH_RADIUS;
        let (mut s4, mut q0ms24) = (number(1.0 + 78.0 / EARTH_RADIUS), number(1.880279159015270643865e-9));
        if perigee.v < 156.0 {
            s4 = if perigee.v <= 98.0 { number(20.0) } else { perigee.plus(-78.0) };
            let x = (-s4).plus(120.0) * (1.0 / EARTH_RADIUS);
            q0ms24 = (x * x).square();
            s4 = (s4 / EARTH_RADIUS).plus(1.0);
        }
        let pinvsq = (a0dp * beta02).inverse().square();
        let tsi = (a0dp - s4).inverse();
        let eta = a0dp * e * tsi;
        let etasq = eta.square();
        let eeta = e * eta;
        let psisq = (-etasq).plus(1.0).abs();
        let coef = q0ms24 * (tsi * tsi).square();
        let slope = pow(psisq.v, 2.5);
        let coef1 = coef / psisq.compose(slope * psisq.v, 3.5 * slope);
        let c2 = coef1 * xn0dp * (a0dp * (etasq * 1.5 + eeta * etasq.plus(4.0)).plus(1.0)
            + tsi / psisq * x3thm1 * (0.75 * CK2) * (etasq * etasq.plus(8.0) * 3.0).plus(8.0));
        let c1 = bstar * c2;
        let x1mth2 = (-theta2).plus(1.0);
        let c4 = xn0dp * coef1 * a0dp * 2.0 * beta02 * (eta * (etasq * 0.5).plus(2.0) + e * (etasq * 2.0).plus(0.5)
            - tsi / (a0dp * psisq) * (2.0 * CK2) * (x3thm1 * -3.0 * (etasq * (eeta * -0.5).plus(1.5) + eeta * -2.0).plus(1.0)
                + x1mth2 * 0.75 * (etasq * 2.0 - eeta * etasq.plus(1.0)) * (pa * 2.0).sin_cos().1));
        let theta4 = theta2 * theta2;
        let temp1 = pinvsq * xn0dp * (3.0 * CK2);
        let temp2 = temp1 * pinvsq * CK2;
        let temp3 = pinvsq * pinvsq * xn0dp * (1.25 * CK4);
        let xmdot = xn0dp + temp1 * 0.5 * beta0 * x3thm1 + temp2 * 0.0625 * beta0 * ((-(theta2 * 78.0)).plus(13.0) + theta4 * 137.0);
        let omgdot = temp1 * -0.5 * (-(theta2 * 5.0)).plus(1.0) + temp2 * 0.0625 * (-(theta2 * 114.0) + theta4 * 395.0).plus(7.0)
            + temp3 * (-(theta2 * 36.0) + theta4 * 49.0).plus(3.0);
        let xhdot1 = -temp1 * cosi0;
        let xnodot = xhdot1 + (temp2 * 0.5 * (-(theta2 * 19.0)).plus(4.0) + temp3 * 2.0 * (-(theta2 * 7.0)).plus(3.0)) * cosi0;
        let c = Common { cosi0, sini0, theta2, e0sq, beta0, beta02, xn0dp, a0dp, xmdot, omgdot, xnodot, c1, c4, xnodcf: beta02 * xhdot1 * c1 * 3.5, t2cof: c1 * 1.5 };

        let regime = if tle.is_deep(cosi0, a1) {
            Regime::Deep(Box::new(Deep::new(&tle, &c, epoch)))
        } else if perigee.v < 220.0 {
            Regime::Near(None)
        } else {
            let (sin_m0, cos_m0) = anomaly.sin_cos();
            let c1sq = c1.square();
            let del_m0 = (eta * cos_m0).plus(1.0);
            let d2 = a0dp * tsi * c1sq * 4.0;
            let temp = d2 * tsi * c1 / 3.0;
            let d3 = (a0dp * 17.0 + s4) * temp;
            let d4 = temp * 0.5 * a0dp * tsi * (a0dp * 221.0 + s4 * 31.0) * c1;
            let (omg, xm) = if e.v <= 1e-4 { (Gradient::ZERO, Gradient::ZERO) } else {
                let c3 = coef * tsi * xn0dp * A3OVK2 * (sini0 / e);
                (bstar * c3 * pa.sin_cos().1, coef * bstar / eeta * (-2.0 / 3.0))
            };
            Regime::Near(Some(HighDrag { eta, del_m0: del_m0 * del_m0 * del_m0, d2, d3, d4, t3: d2 + c1sq * 2.0,
                t4: (d3 * 3.0 + c1 * (d2 * 12.0 + c1sq * 10.0)) * 0.25,
                t5: (d4 * 3.0 + c1 * 12.0 * d3 + d2 * d2 * 6.0 + c1sq * 15.0 * (d2 * 2.0 + c1sq)) * 0.2,
                sin_m0, omg, xm, c5: coef1 * 2.0 * a0dp * beta02 * ((etasq + eeta) * 2.75 + eeta * etasq).plus(1.0) }))
        };
        Self { tle, c, regime }
    }

    /// Position and velocity `t` minutes after the epoch.
    fn state(&self, t: f64, cursor: &mut Cursor<N>) -> Result<State<N>, Rejected> {
        match &self.regime {
            Regime::Near(h) => self.near(t, h.as_ref()),
            Regime::Deep(d) => self.deep(t, d, cursor),
        }.state()
    }

    fn near(&self, t: f64, high: Option<&HighDrag<N>>) -> Now<N> {
        let (c, tle) = (&self.c, &self.tle);
        let xmdf = tle.anomaly + c.xmdot * t;
        let omgadf = tle.pa + c.omgdot * t;
        let t2 = t * t;
        let xnode = tle.raan + c.xnodot * t + c.xnodcf * t2;
        let (mut omega, mut xmp) = (omgadf, xmdf);
        let mut tempa = (-(c.c1 * t)).plus(1.0);
        let mut tempe = tle.bstar * c.c4 * t;
        let mut templ = c.t2cof * t2;
        if let Some(h) = high {
            let delm = (h.eta * xmdf.sin_cos().1).plus(1.0);
            let temp = h.omg * t + h.xm * (delm.square() * delm - h.del_m0);
            (xmp, omega) = (xmdf + temp, omgadf - temp);
            let t3 = t2 * t;
            let t4 = t * t3;
            tempa = tempa - h.d2 * t2 - h.d3 * t3 - h.d4 * t4;
            tempe = tempe + tle.bstar * h.c5 * (xmp.sin_cos().0 - h.sin_m0);
            templ = templ + h.t3 * t3 + (h.t4 + h.t5 * t) * t4;
        }
        let e = tle.e - tempe;
        Now { a: c.a0dp * tempa * tempa, e: if e.v < 1e-6 { number(1e-6) } else { e }, i: tle.i, omega, xl: xmp + omega + xnode + c.xn0dp * templ, xnode, cosi0: c.cosi0, sini0: c.sini0 }
    }

    fn deep(&self, t: f64, d: &Deep<N>, cursor: &mut Cursor<N>) -> Now<N> {
        let (c, tle) = (&self.c, &self.tle);
        let mut s = d.secular(t, tle, c, cursor);
        let tempa = (-(c.c1 * t)).plus(1.0);
        let ratio = s.xn.inverse() * XKE;
        let a = (ratio * ratio).cbrt() * tempa * tempa;
        s.em = s.em - tle.bstar * c.c4 * t;
        s.xll = s.xll + c.xn0dp * c.t2cof * (t * t);
        d.periodic(t, &mut s);
        let (sini0, cosi0) = s.xinc.sin_cos();
        Now { a, e: s.em, i: s.xinc, omega: s.omgadf, xl: s.xll + s.omgadf + s.xnode, xnode: s.xnode, cosi0, sini0 }
    }
}

impl<const N: usize> Elements<N> {
    fn is_deep(&self, cosi0: Gradient<N>, a1: Gradient<N>) -> bool {
        let n = self.n * 60.0;
        let om_e2 = (-(self.e * self.e)).plus(1.0);
        let temp = (cosi0 * (cosi0 * 3.0)).plus(-1.0) * (1.5 * CK2) / (om_e2 * om_e2.sqrt());
        let delta1 = temp / (a1 * a1);
        let a0 = a1 * (-(delta1 * (delta1 * (delta1 * (134.0 / 81.0)).plus(1.0)).plus(1.0 / 3.0))).plus(1.0);
        TWO_PI / ((n / (temp / (a0 * a0)).plus(1.0)).v * 1440.0) >= 1.0 / 6.4
    }
}

impl<const N: usize> Now<N> {
    /// Long- and short-period corrections, Kepler's equation, and conversion to position and velocity.
    fn state(&self) -> Result<State<N>, Rejected> {
        let &Self { a, e, i, omega, xl, xnode, cosi0, sini0 } = self;
        let (sin_omega, cos_omega) = omega.sin_cos();
        let axn = e * cos_omega;
        let temp = (a * (-(e * e)).plus(1.0)).inverse();
        let xlcof = sini0 * (0.125 * A3OVK2) * ((cosi0 * 5.0).plus(3.0) / cosi0.plus(1.0));
        let aycof = sini0 * (0.25 * A3OVK2);
        let xlt = xl + temp * xlcof * axn;
        let ayn = e * sin_omega + temp * aycof;
        let elsq = axn.square() + ayn.square();
        let capu = normalized(xlt - xnode, PI);
        if e.v > MAX_E { return Err(Rejected::TooEccentric); }

        let mut epw = capu;
        let mut now = [Gradient::ZERO; 4];
        for j in 0..10 {
            let (s, c) = epw.sin_cos();
            let (ecos, esin) = (axn * c + ayn * s, axn * s - ayn * c);
            now = [ecos, esin, s, c];
            let f = capu - epw + esin;
            if f.v.abs() < 1e-12 { break; }
            let fdot = (-ecos).plus(1.0);
            let first = f / fdot;
            let limit = e.abs() * 1.25;
            epw = epw + if j == 0 && first.v > limit.v { limit } else if j == 0 && first.v < -limit.v { -limit } else { f / (fdot + esin * 0.5 * first) };
        }
        let [ecos, esin, sinepw, cosepw] = now;
        let temp = (-elsq).plus(1.0);
        let pl = a * temp;
        let r = a * (-ecos).plus(1.0);
        let ar = a / r;
        let betal = temp.sqrt();
        let temp = esin / betal.plus(1.0);
        let cosu = ar * (cosepw - axn + ayn * temp);
        let sinu = ar * (sinepw - ayn - axn * temp);
        let u = sinu.atan2(cosu);
        let sin2u = sinu * cosu * 2.0;
        let cos2u = (cosu * cosu * 2.0).plus(-1.0);
        let cosi0sq = cosi0.square();
        let [x3thm1, x7thm1] = [3.0, 7.0].map(|k| (cosi0sq * k).plus(-1.0));
        let x1mth2 = (-cosi0sq).plus(1.0);
        let temp1 = pl.inverse() * CK2;
        let temp2 = temp1 / pl;
        let rk = r * (temp2 * betal * x3thm1 * -1.5).plus(1.0) + temp1 * x1mth2 * cos2u * 0.5;
        let uk = u - temp2 * x7thm1 * sin2u * 0.25;
        let xnodek = xnode + temp2 * cosi0 * sin2u * 1.5;
        let xinck = i + temp2 * cosi0 * sini0 * cos2u * 1.5;
        let ((su, cu), (si, ci), (sn, cn)) = (uk.sin_cos(), xinck.sin_cos(), xnodek.sin_cos());
        let (xmx, xmy) = (-sn * ci, cn * ci);
        let (ux, uy, uz) = (xmx * su + cn * cu, xmy * su + sn * cu, si * su);
        let (vx, vy, vz) = (xmx * cu - cn * su, xmy * cu - sn * su, si * cu);
        let cr = rk * (1000.0 * EARTH_RADIUS);
        let root = a.sqrt();
        let rdot = root * (esin / r) * XKE;
        let rfdot = pl.sqrt() / r * XKE;
        let xn = (a * root).inverse() * XKE;
        let rdotk = rdot - xn * temp1 * x1mth2 * sin2u;
        let rfdotk = rfdot + xn * temp1 * (x1mth2 * cos2u + x3thm1 * 1.5);
        const CV: f64 = 1000.0 * EARTH_RADIUS / 60.0;
        let speed = |u: Gradient<N>, v: Gradient<N>| (rdotk * u + rfdotk * v) * CV;
        Ok([Triple([cr * ux, cr * uy, cr * uz]), Triple([speed(ux, vx), speed(uy, vy), speed(uz, vz)])])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Vector3;
    use crate::time::Utc;

    /// Near the Earth, and with both kinds of resonance.
    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let sets = [("1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927", "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537", 0.01),
            ("1 11801U          80230.29629788  .01431103  00000-0  14311-1 0    13", "2 11801  46.7916 230.4354 7318036  47.4722  10.4117  2.28537848    13", 0.7318036),
            ("1 11801U          80230.29629788  .01431103  00000-0  14311-1 0    13", "2 11801  46.7916 230.4354 7318036  47.4722  10.4117  2.28537848    13", 0.6),
            ("1 11801U          80230.29629788  .01431103  00000-0  14311-1 0    13", "2 11801  46.7916 230.4354 7318036  47.4722  10.4117  2.28537848    13", 0.01)];
        for (k, (a, b, e)) in sets.into_iter().enumerate() {
            let mut tle = Tle { e, ..Tle::parse(a, b, &utc).unwrap() };
            if k > 1 { tle.mean_motion = [2.006, 1.002][k - 2] * PI / 43200.0; }
            let model = Sgp4::new(tle.clone());
            let date = tle.epoch.shifted(150000.0);
            let mut out = [[[0.0; 7]; 6]; 2];
            matrices(&model, &[tle.epoch, date], &mut out).unwrap();
            assert_eq!(out[0][4], [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
            let given = model.at(tle.epoch).unwrap();
            let search = crate::analytical::Search { tolerance: 1e-13, ..Tle::SEARCH };
            let by_state = |j: usize, h: f64| {
                let (mut x, mut t) = ([given.0.x, given.0.y, given.0.z, given.1.x, given.1.y, given.1.z], tle.clone());
                if j < 6 { x[j] += h } else { t.bstar += h }
                let t = Tle::from_state(&t, tle.epoch, Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5]), &utc, search).unwrap();
                Sgp4::new(t).at(date).unwrap().0
            };
            compare(&out[1], [50.0, 50.0, 50.0, 0.05, 0.05, 0.05, [1e-6, 1e-6, 1e-3, 1.0][k]], by_state);
            compare(&by_elements(&tle).unwrap(), [1e-9, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6], |j, h| {
                let mut t = tle.clone();
                *[&mut t.mean_motion, &mut t.e, &mut t.i, &mut t.pa, &mut t.raan, &mut t.mean_anomaly][j] += h;
                Sgp4::new(t).at(tle.epoch).unwrap().0
            });
        }
    }

    /// The rows of the position, against differences for these steps.
    fn compare<const N: usize>(rows: &Rows<N>, steps: [f64; N], position: impl Fn(usize, f64) -> Vector3) {
        for (j, h) in steps.into_iter().enumerate() {
            let d = (position(j, h) - position(j, -h)).scale(0.5 / h);
            let error = (Vector3::new(rows[0][j], rows[1][j], rows[2][j]) - d).norm() / d.norm();
            assert!(error < 1e-3, "column {j}: {error}");
        }
    }
}
