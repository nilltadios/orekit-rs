//! NRLMSISE-00 with derivatives; see the version without.
use crate::atmosphere::msis::{narrow, wide, Seasons, AMU, DAY, DEG, FLUX_REF, HOUR, MASS as MASSES, MIN_TEMP, R_GAS, SEC, ZLB, ZMIX, ZN1, ZN2, ZN3};
use crate::atmosphere::tables::*;
use crate::atmosphere::Activity;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{cos, exp};
use crate::math::gradient::Gradient;
use std::array::from_fn;

/// Where and when, in the units of the model.
pub(super) struct Place<const N: usize> {
    pub day_of_year: i32, /// Seconds in the day.
    pub sec: Gradient<N>, /// Degrees.
    pub latitude: Gradient<N>, pub longitude: Gradient<N>, /// Hours.
    pub solar_time: Gradient<N>, /// Kilometres.
    pub altitude: Gradient<N>,
}

struct Model<'a, const N: usize> {
    at: &'a Place<N>, activity: &'a Activity, seasons: &'a Seasons,
    /// Gravity at the surface and effective Earth radius at this latitude.
    g_lat: Gradient<N>, r_lat: Gradient<N>,
    /// Legendre polynomials by order and degree.
    plg: [[Gradient<N>; 8]; 4],
    /// (sin, cos) of one, two and three times the solar time angle, and of the longitude.
    tide: [(Gradient<N>, Gradient<N>); 3], lon: (Gradient<N>, Gradient<N>), angle: Gradient<N>,
    /// Magnetic activity term of the last set used by `globe`.
    magnetic: f64,
}

/// Temperatures between 72.5 and 123 km for given exospheric values.
struct Profile<const N: usize> { t_inf: Gradient<N>, t_lb: Gradient<N>, s: Gradient<N>, top: Gradient<N>, spline: Spline<5, N>, span: Gradient<N> }

/// Temperature and height integrals at one height.
struct Level<const N: usize> { below: bool, zg2: Gradient<N>, tt: Gradient<N>, tz: Gradient<N>, integral: Gradient<N> }

struct Spline<const M: usize, const N: usize> { x: [Gradient<N>; M], y: [Gradient<N>; M], y2: [Gradient<N>; M] }

impl<const M: usize, const N: usize> Spline<M, N> {
    fn new(x: [Gradient<N>; M], y: [Gradient<N>; M], first: Gradient<N>, last: Gradient<N>) -> Self {
        let (mut y2, mut u) = ([Gradient::ZERO; M], [Gradient::ZERO; M]);
        if first.v < 1e30 {
            y2[0] = Gradient::constant_of(-0.5);
            let (dx, dy) = (x[1] - x[0], y[1] - y[0]);
            u[0] = dx.inverse() * 3.0 * (dy / dx - first);
        }
        for i in 1..M - 1 {
            let (dx, dy, wide) = (x[i] - x[i - 1], y[i] - y[i - 1], x[i + 1] - x[i - 1]);
            let sig = dx / wide;
            let p = sig * y2[i - 1] + 2.0;
            y2[i] = (sig - 1.0) / p;
            u[i] = (((y[i + 1] - y[i]) / (x[i + 1] - x[i]) - dy / dx) * 6.0 / wide - sig * u[i - 1]) / p;
        }
        let (mut qn, mut un) = (0.0, Gradient::ZERO);
        if last.v < 1e30 {
            let (dx, dy) = (x[M - 1] - x[M - 2], y[M - 1] - y[M - 2]);
            qn = 0.5;
            un = dx.inverse() * 3.0 * (last - dy / dx);
        }
        y2[M - 1] = (un - u[M - 2] * qn) / (y2[M - 2] * qn + 1.0);
        for k in (0..M - 1).rev() { y2[k] = y2[k] * y2[k + 1] + u[k]; }
        Self { x, y, y2 }
    }

    fn at(&self, x: Gradient<N>) -> Gradient<N> {
        let (mut lo, mut hi) = (0, M - 1);
        while hi - lo > 1 {
            let k = (hi + lo) / 2;
            if self.x[k].v > x.v { hi = k } else { lo = k }
        }
        let h = self.x[hi] - self.x[lo];
        let (a, b) = ((self.x[hi] - x) / h, (x - self.x[lo]) / h);
        a * self.y[lo] + b * self.y[hi] + ((a.square() * a - a) * self.y2[lo] + (b * b * b - b) * self.y2[hi]) * h * h / 6.0
    }

    /// Integral from the first node to `x`.
    fn integral(&self, x: Gradient<N>) -> Gradient<N> {
        let mut sum = Gradient::ZERO;
        for hi in 1..M {
            let lo = hi - 1;
            if x.v <= self.x[lo].v { break; }
            let xx = if hi < M - 1 && x.v >= self.x[hi].v { self.x[hi] } else { x };
            let h = self.x[hi] - self.x[lo];
            let (a, b) = ((self.x[hi] - xx) / h, (xx - self.x[lo]) / h);
            let (a2, b2) = (a.square(), b.square());
            let bend = (a2 / 2.0 - (a2.square() + 1.0) / 4.0) * self.y2[lo] + (b2 * b2 / 4.0 - b2 / 2.0) * self.y2[hi];
            sum = sum + ((-a2 + 1.0) * self.y[lo] / 2.0 + b2 * self.y[hi] / 2.0 + bend * h * h / 6.0) * h;
        }
        sum
    }
}

/// The number, but not more than the limit for exponents.
fn limited<const N: usize>(x: Gradient<N>) -> Gradient<N> { if x.v > MIN_TEMP { Gradient::constant_of(MIN_TEMP) } else { x } }

/// Correction for chemistry and dissociation.
fn correction<const N: usize>(alt: Gradient<N>, r: Gradient<N>, h: f64, zh: f64) -> Gradient<N> {
    let e = (alt - zh) / h;
    if e.v > 70.0 { Gradient::ONE } else if e.v < -70.0 { r.exp() } else { (r / (e.exp() + 1.0)).exp() }
}

/// The same with two scale heights.
fn correction2<const N: usize>(alt: Gradient<N>, r: f64, h1: f64, zh: f64, h2: f64) -> Gradient<N> {
    let (e1, e2) = ((alt - zh) / h1, (alt - zh) / h2);
    if e1.v > 70.0 || e2.v > 70.0 { Gradient::ONE }
    else if e1.v < -70.0 && e2.v < -70.0 { Gradient::constant_of(exp(r)) }
    else { (((e1.exp() + e2.exp()) * 0.5 + 1.0).inverse() * r).exp() }
}

/// Joins the diffusive density `dd` and the mixed density `dm` at the turbopause.
fn join<const N: usize>(dd: Gradient<N>, dm: Gradient<N>, zhm: f64, xmm: f64, xm: f64) -> Gradient<N> {
    if !(dm.v > 0.0 && dd.v > 0.0) {
        if dm.v == 0.0 { return if dd.v == 0.0 { Gradient::ONE } else { dd }; }
        if dd.v == 0.0 { return dm; }
    }
    let a = zhm / (xmm - xm);
    let y = (dm / dd).log() * a;
    if y.v < -10.0 { dd } else if y.v > 10.0 { dm } else { (y.exp() + 1.0).pow(1.0 / a) * dd }
}

impl<'a, const N: usize> Model<'a, N> {
    fn new(at: &'a Place<N>, activity: &'a Activity, seasons: &'a Seasons) -> Self {
        let c2 = (at.latitude * (2.0 * DEG)).cos();
        let g_lat = (c2 * -0.0026373 + 1.0) * 980.616;
        let r_lat = g_lat * 2.0 / (c2 * 2.27e-9 + 3.085462e-6) * 1.0e-5;
        let (c, s) = (at.latitude * DEG).sin_cos();
        let mut p = [[Gradient::ZERO; 8]; 4];
        let next = |p: &[Gradient<N>; 8], degree: usize, a: f64, b: f64, d: f64| (c * a * p[degree - 1] - p[degree - 2] * b) / d;
        p[0][1] = c;
        p[0][2] = (c * 3.0 * c - 1.0) / 2.0;
        for (n, a, b, d) in [(3, 5.0, 2.0, 3.0), (4, 7.0, 3.0, 4.0), (5, 9.0, 4.0, 5.0), (6, 11.0, 5.0, 6.0)] { p[0][n] = next(&p[0], n, a, b, d); }
        p[1][1] = s;
        p[1][2] = c * 3.0 * s;
        for (n, a, b, d) in [(3, 5.0, 3.0, 2.0), (4, 7.0, 4.0, 3.0), (5, 9.0, 5.0, 4.0), (6, 11.0, 6.0, 5.0)] { p[1][n] = next(&p[1], n, a, b, d); }
        p[2][2] = s * 3.0 * s;
        p[2][3] = c * 5.0 * p[2][2];
        for (n, a, b, d) in [(4, 7.0, 5.0, 2.0), (5, 9.0, 6.0, 3.0), (6, 11.0, 7.0, 4.0), (7, 13.0, 8.0, 5.0)] { p[2][n] = next(&p[2], n, a, b, d); }
        p[3][3] = s * 5.0 * p[2][2];
        p[3][4] = c * 7.0 * p[3][3];
        for (n, a, b, d) in [(5, 9.0, 7.0, 2.0), (6, 11.0, 8.0, 3.0)] { p[3][n] = next(&p[3], n, a, b, d); }
        let add = |a: (Gradient<N>, Gradient<N>), b: (Gradient<N>, Gradient<N>)| (Gradient::combine([a.0, a.1], [b.1, b.0]), Gradient::combine([a.1, -a.0], [b.1, b.0]));
        let one = (at.solar_time * HOUR).sin_cos();
        let two = add(one, one);
        let angle = at.longitude * DEG;
        Self { at, activity, seasons, g_lat, r_lat, plg: p, tide: [one, two, add(one, two)], lon: angle.sin_cos(), angle, magnetic: 0.0 }
    }

    /// Global variation of set `i` with place, season, solar time and activity.
    fn globe(&mut self, i: usize) -> Gradient<N> {
        let (p, l) = (wide(i), &self.plg);
        let [cd32, cd18, cd14, cd39] = self.seasons.wide[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let Place { sec, longitude: lon, solar_time: hl, .. } = *self.at;
        // odd or even degrees of one order
        let row = |m: usize, [n1, n2, n3]: [usize; 3], [k1, k2, k3]: [usize; 3]| l[m][n1] * p[k1] + l[m][n2] * p[k2] + l[m][n3] * p[k3];
        let wave = |x: Gradient<N>, k: usize, rate: f64| ((x - p[k]) * rate).cos();
        let df = self.activity.flux - self.activity.mean_flux;
        let dfa = self.activity.mean_flux - FLUX_REF;
        let t0 = Gradient::constant_of(p[19] * df * (1.0 + p[59] * dfa) + p[20] * df * df + p[21] * dfa + p[29] * dfa * dfa);
        let f1 = 1.0 + (p[47] * dfa + p[19] * df + p[20] * df * df);
        let f2 = 1.0 + (p[49] * dfa + p[19] * df + p[20] * df * df);
        let t1 = row(0, [2, 4, 6], [1, 2, 22]) + l[0][2] * (p[14] * dfa) + l[0][1] * p[26];
        let t2 = Gradient::constant_of(p[18] * cd32);
        let t3 = (l[0][2] * p[16] + p[15]) * cd18;
        let t4 = (l[0][1] * p[9] + l[0][3] * p[10]) * (f1 * cd14);
        let t5 = l[0][1] * (p[37] * cd39);
        let (t71, t72) = (l[1][2] * (p[11] * cd14), l[1][2] * (p[12] * cd14));
        let t6 = ((row(1, [1, 3, 5], [3, 4, 27]) + t71) * c1 + (row(1, [1, 3, 5], [6, 7, 28]) + t72) * s1) * f2;
        let t81 = (l[2][3] * p[23] + l[2][5] * p[35]) * cd14;
        let t82 = (l[2][3] * p[33] + l[2][5] * p[36]) * cd14;
        let t7 = ((l[2][2] * p[5] + l[2][4] * p[41] + t81) * c2 + (l[2][2] * p[8] + l[2][4] * p[42] + t82) * s2) * f2;
        let third = |a: usize, b: usize, c: usize| l[3][3] * p[a] + (l[3][4] * p[b] + l[3][6] * p[c]) * cd14;
        let t13 = (third(39, 93, 46) * s3 + third(40, 94, 48) * c3) * f2;
        let apd = self.activity.ap - 4.0;
        let p44 = if p[43] < 0.0 { 1.0e-5 } else { p[43] };
        let ap = apd + (p[44] - 1.0) * (apd + (exp(-p44 * apd) - 1.0) / p44);
        self.magnetic = ap;
        let odd = [1, 3, 5];
        let t8 = (l[0][2] * p[45] + l[0][4] * p[34] + p[32] + row(0, odd, [100, 101, 102]) * cd14 + row(1, odd, [121, 122, 123]) * wave(hl, 124, HOUR)) * ap;
        let (sl, cl) = self.lon;
        // sums go on from term to term
        let east = |[a, b, c, d, e, f]: [usize; 6], odd: [usize; 3]|
            row(1, [2, 4, 6], [a, b, c]) + l[1][1] * p[d] + l[1][3] * p[e] + l[1][5] * p[f] + row(1, [1, 3, 5], odd) * cd14;
        let t10 = (east([64, 65, 66, 103, 104, 105], [109, 110, 111]) * cl + east([90, 91, 92, 106, 107, 108], [112, 113, 114]) * sl) * (1.0 + p[80] * dfa);
        let t11 = (l[0][1] * p[95] + 1.0) * (1.0 + p[81] * dfa) * (l[0][1] * (p[119] * cd14) + 1.0) * row(0, odd, [68, 69, 70]) * wave(sec, 71, SEC);
        let t11 = t11 + row(2, [3, 5, 7], [76, 77, 78]) * (1.0 + p[137] * dfa) * ((sec - p[79]) * SEC + self.angle * 2.0).cos();
        let t12 = (l[0][1] * p[120] + 1.0) * ap * row(1, [2, 4, 6], [60, 61, 62]) * wave(lon, 63, DEG)
            + row(1, odd, [115, 116, 117]) * (ap * cd14) * wave(lon, 118, DEG)
            + row(0, odd, [83, 84, 85]) * ap * wave(sec, 75, SEC);
        [t0, t1, t2, t3, t4, t5, t6, t7, t8, t10, t11, t12, t13].into_iter().fold(Gradient::constant_of(p[30]), |sum, t| sum + t)
    }

    /// The same for the coefficient sets of the lower atmosphere.
    fn region(&self, i: usize) -> Gradient<N> {
        let (p, l) = (narrow(i), &self.plg);
        let [cd32, cd18, cd14, cd39, a, b, c, d] = self.seasons.narrow[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let row = |m: usize, [n1, n2, n3]: [usize; 3], [k1, k2, k3]: [usize; 3]| l[m][n1] * p[k1] + l[m][n2] * p[k2] + l[m][n3] * p[k3];
        let t0 = Gradient::constant_of(p[21] * (self.activity.mean_flux - FLUX_REF));
        let t1 = row(0, [2, 4, 6], [1, 2, 22]) + l[0][1] * p[26] + l[0][3] * p[14] + l[0][5] * p[59];
        let t2 = (l[0][2] * p[47] + l[0][4] * p[29] + p[18]) * cd32;
        let t3 = (l[0][2] * p[16] + l[0][4] * p[30] + p[15]) * cd18;
        let t4 = row(0, [1, 3, 5], [9, 10, 20]) * cd14;
        let t5 = l[0][1] * p[37] * cd39;
        let (t71, t72) = (l[1][2] * p[11] * cd14, l[1][2] * p[12] * cd14);
        let t6 = (l[1][1] * p[3] + l[1][3] * p[4] + t71) * c1 + (l[1][1] * p[6] + l[1][3] * p[7] + t72) * s1;
        let t81 = (l[2][3] * p[23] + l[2][5] * p[35]) * cd14;
        let t82 = (l[2][3] * p[33] + l[2][5] * p[36]) * cd14;
        let t7 = (l[2][2] * p[5] + l[2][4] * p[41] + t81) * c2 + (l[2][2] * p[8] + l[2][4] * p[42] + t82) * s2;
        let t13 = l[3][3] * p[39] * s3 + l[3][3] * p[40] * c3;
        let t8 = (l[0][2] * p[45] + p[32]) * self.magnetic;
        let (sl, cl) = self.lon;
        let east = |[a, b, c, d, e, f]: [usize; 6]| row(1, [2, 4, 6], [a, b, c]) + l[1][1] * p[d] + l[1][3] * p[e] + l[1][5] * p[f];
        let t10 = (l[0][1] * (p[80] * a + p[85] * b) + (1.0 + p[83] * c + p[87] * d)) * (east([64, 65, 66, 74, 75, 76]) * cl + east([90, 91, 92, 77, 78, 79]) * sl);
        [t0, t1, t2, t3, t4, t5, t6, t7, t8, t10, t13].into_iter().fold(Gradient::ZERO, |sum, t| sum + t)
    }

    /// Geopotential height difference.
    fn zeta(&self, z: Gradient<N>, base: f64) -> Gradient<N> { (z - base) * (self.r_lat + base) / (self.r_lat + z) }
    fn fixed(&self, z: f64, base: f64) -> Gradient<N> { self.zeta(Gradient::constant_of(z), base) }
    fn gravity(&self, alt: f64) -> Gradient<N> { self.g_lat / (Gradient::constant_of(alt) / self.r_lat + 1.0).square() }

    fn profile(&self, t_inf: Gradient<N>, t_lb: Gradient<N>, s: Gradient<N>, tn1: &[Gradient<N>; 5], gradient: Gradient<N>) -> Profile<N> {
        let top = t_inf - (t_inf - t_lb) * (-s * self.fixed(ZN1[0], ZLB)).exp();
        let p = (self.r_lat + ZLB) / (self.r_lat + ZN1[0]);
        let top_gradient = (t_inf - top) * s * p.square();
        let (spline, span) = self.nodes(&ZN1, &[top, tn1[1], tn1[2], tn1[3], tn1[4]], top_gradient, gradient);
        Profile { t_inf, t_lb, s, top, spline, span }
    }

    /// Spline of the inverse temperature through nodes at heights `z`, and its extent in geopotential height.
    fn nodes<const M: usize>(&self, z: &[f64; M], t: &[Gradient<N>; M], first: Gradient<N>, last: Gradient<N>) -> (Spline<M, N>, Gradient<N>) {
        let span = self.fixed(z[M - 1], z[0]);
        let q = (self.r_lat + z[M - 1]) / (self.r_lat + z[0]);
        let d1 = -first / t[0].square() * span;
        // the lowest layer squares by itself
        let d2 = -last / t[M - 1].square() * span;
        let d2 = if z[M - 1] == 0.0 { d2 * q * q } else { d2 * q.square() };
        (Spline::new(z.map(|z1| self.fixed(z1, z[0]) / span), t.map(Gradient::inverse), d1, d2), span)
    }

    fn level(&self, alt: Gradient<N>, p: &Profile<N>) -> Level<N> {
        let below = alt.v < ZN1[0];
        let zg2 = if alt.v > ZN1[0] { self.zeta(alt, ZLB) } else { self.fixed(ZN1[0], ZLB) };
        let tt = if below { p.top } else { p.t_inf - (p.t_inf - p.t_lb) * (-p.s * zg2).exp() };
        if !below { return Level { below, zg2, tt, tz: tt, integral: Gradient::ZERO }; }
        let x = if alt.v > ZN1[4] { self.zeta(alt, ZN1[0]) } else { self.fixed(ZN1[4], ZN1[0]) } / p.span;
        Level { below, zg2, tt, tz: p.spline.at(x).inverse(), integral: p.spline.integral(x) }
    }

    /// Density at a level of a gas of mass `xm` whose density at the lower boundary is `base`.
    fn density(&self, l: &Level<N>, p: &Profile<N>, base: Gradient<N>, xm: f64, alpha: f64) -> Gradient<N> {
        let gamma = self.gravity(ZLB) / (p.s * p.t_inf) * (xm / R_GAS);
        let e = if l.tt.v <= 0.0 { Gradient::constant_of(MIN_TEMP) } else { limited((-p.s * gamma * l.zg2).exp()) };
        let mut d = base * e * (p.t_lb / l.tt).power(gamma + (alpha + 1.0));
        if !d.v.is_finite() {
            // the reference gives up when the exponent is at its limit
            if e.v >= MIN_TEMP { return super::none(); }
            d = base * ((p.t_lb / l.tt).log() * (gamma + (alpha + 1.0)) - p.s * gamma * l.zg2).exp();
        }
        if l.below {
            let gamma = self.gravity(ZN1[0]) * p.span * (xm / R_GAS);
            let e = if l.tz.v <= 0.0 { Gradient::constant_of(MIN_TEMP) } else { limited(gamma * l.integral) };
            d = d * ((p.top / l.tz).pow(alpha + 1.0) * (-e).exp());
        }
        d
    }

    fn total(&mut self) -> Gradient<N> {
        let ground = self.at.altitude;
        let k = Gradient::constant_of;
        let alt = if ground.v > ZN2[0] { ground } else { k(ZN2[0]) };
        let xmm = PDM[2][4];
        let mut t_inf = k(PTM[0] * PT[0]);
        if alt.v > ZN1[0] { t_inf = t_inf * (self.globe(0) + 1.0); }
        let mut g0 = k(PTM[3] * PS[0]);
        if alt.v > ZN1[4] { g0 = g0 * (self.globe(1) + 1.0); }
        let t_lb = k(PTM[1] * PD[3][0]) * (self.globe(5) + 1.0);
        let s = g0 / (t_inf - t_lb);
        let mut tn1 = [0.0, PTM[6] * PTL[0][0], PTM[2] * PTL[1][0], PTM[7] * PTL[2][0], PTM[4] * PTL[3][0]].map(k);
        let mut gradient = k(PTM[8] * PMA[8][0]);
        if alt.v < 300.0 {
            let r = PTM[4] * PTL[3][0];
            for (i, t) in tn1[1..].iter_mut().enumerate() { *t = *t / (-self.region(i) + 1.0); }
            gradient = gradient * (self.region(4 + 8) + 1.0);
            gradient = gradient * (tn1[4] * tn1[4] / (r * r));
        }
        let p = self.profile(t_inf, t_lb, s, &tn1, gradient);
        let here = self.level(alt, &p);

        // molecular nitrogen first: the other gases refer to it
        let g28 = self.globe(4);
        let db28 = g28.exp() * (PDM[2][0] * PD[2][0]);
        let mut n2 = self.density(&here, &p, db28, 28.0, 0.0);
        let zhf = ((self.at.latitude * DEG).sin() * (PDL[0][24] * cos(DAY * (self.at.day_of_year as f64 - PT[13]))) + 1.0) * PDL[1][24];
        let zhm = PDM[2][3] * PDL[1][5];
        let b28 = self.density(&self.level(zhf * PDM[2][2], &p), &p, db28, 28.0 - xmm, -1.0);
        let mut dm28 = Gradient::ZERO;
        if alt.v <= 160.0 {
            dm28 = self.density(&here, &p, b28, xmm, 0.0);
            n2 = join(n2, dm28, zhm, xmm, 28.0);
        }
        // the turbopause, at the same height for most of the other gases
        let turbo = self.level(k(PDM[1][2]), &p);
        // diffusive density of a gas, joined with the mixed one below `limit`; and the latter's base value
        let gas = |me: &mut Self, set: usize, row: usize, mass: f64, alpha: f64, limit: f64| {
            let base = me.globe(2 + set).exp() * (PDM[row][0] * PD[set][0]);
            let d = me.density(&here, &p, base, mass, alpha);
            if alt.v > limit { return (d, None); }
            let b = if PDM[row][2] == PDM[1][2] { me.density(&turbo, &p, base, mass - xmm, alpha - 1.0) }
                else { me.density(&me.level(k(PDM[row][2]), &p), &p, base, mass - xmm, alpha - 1.0) };
            (join(d, me.density(&here, &p, b, xmm, 0.0), zhm, xmm, mass), Some(b))
        };
        let dissociation = 1.0 + PDL[0][23] * (self.activity.mean_flux - FLUX_REF);

        let (mut he, b) = gas(self, 0, 0, 4.0, -0.38, 200.0);
        if let Some(b) = b { he = he * correction(alt, (b28 * PDM[0][1] / b).log(), PDM[0][5] * PDL[1][1], PDM[0][4] * PDL[1][0]); }

        let (mut o, b) = gas(self, 1, 1, 16.0, 0.0, 300.0);
        if b.is_some() {
            let rl = PDM[1][1] * PDL[1][16] * dissociation;
            o = o * correction2(alt, rl, PDM[1][5] * PDL[1][3], PDM[1][4] * PDL[1][2], PDM[1][5] * PDL[1][4]);
            o = o * correction(alt, k(PDM[1][3] * PDL[1][14]), PDM[1][7] * PDL[1][13], PDM[1][6] * PDL[1][12]);
        }

        let (mut o2, b) = gas(self, 4, 3, 32.0, 0.0, 250.0);
        if let Some(b) = b { o2 = o2 * correction(alt, (b28 * PDM[3][1] / b).log(), PDM[3][5] * PDL[1][7], PDM[3][4] * PDL[1][6]); }
        o2 = o2 * correction2(alt, PDM[3][3] * PDL[1][23] * dissociation, PDM[3][7] * PDL[1][22], PDM[3][6] * PDL[1][21], PDM[3][7] * PDL[0][22]);

        let (mut ar, b) = gas(self, 5, 4, 40.0, 0.17, 240.0);
        if let Some(b) = b { ar = ar * correction(alt, (b28 * PDM[4][1] / b).log(), PDM[4][5] * PDL[1][9], PDM[4][4] * PDL[1][8]); }

        let (mut h, b) = gas(self, 6, 5, 1.0, -0.38, 320.0);
        if let Some(b) = b {
            h = h * correction(alt, (b28 * (PDM[5][1] * (PDL[1][17] * PDL[1][17]).sqrt()) / b).log(), PDM[5][5] * PDL[1][11], PDM[5][4] * PDL[1][10]);
            h = h * correction(alt, k(PDM[5][3] * PDL[1][20]), PDM[5][7] * PDL[1][19], PDM[5][6] * PDL[1][18]);
        }

        let (mut n, b) = gas(self, 7, 6, 14.0, 0.0, 450.0);
        if let Some(b) = b {
            n = n * correction(alt, (b28 * (PDM[6][1] * PDL[0][2]) / b).log(), PDM[6][5] * PDL[0][1], PDM[6][4] * PDL[0][0]);
            n = n * correction(alt, k(PDM[6][3] * PDL[0][5]), PDM[6][7] * PDL[0][4], PDM[6][6] * PDL[0][3]);
        }

        // atomic oxygen that is hotter than its surroundings
        let hot_base = self.globe(10).exp() * (PDM[7][0] * PD[8][0]);
        if ground.v < ZN2[0] { return self.lower([he, n2, o2, ar].map(|d| d * 1.0e6), dm28 * 1.0e6, &tn1, gradient); }
        let t_hot = PDM[7][9] * PDL[0][6];
        let hp = self.profile(k(t_hot), k(t_hot), s, &tn1, gradient);
        let (zsht, zmho) = (PDM[7][5], PDM[7][4]);
        let zsho = (self.g_lat / (self.r_lat.inverse() * zmho + 1.0).square()).inverse() * (R_GAS * t_hot / 16.0);
        let hot = self.density(&self.level(alt, &hp), &hp, hot_base, 16.0, 0.0) * ((((-alt + zmho) / zsht).exp() - 1.0) * -zsht / zsho).exp();
        mass([he, o, n2, o2, ar, h, n].map(|d| d * 1.0e6)) + hot * 1.0e6 * (AMU * 16.0)
    }

    /// Below 72.5 km, where the gases are mixed. `at72`: helium, nitrogen, oxygen and argon at 72.5 km.
    fn lower(&self, at72: [Gradient<N>; 4], dm28: Gradient<N>, tn1: &[Gradient<N>; 5], gradient: Gradient<N>) -> Gradient<N> {
        let alt = self.at.altitude;
        let node = |i: usize, v: usize| (-self.region(4 + i) + 1.0).inverse() * (PMA[i][0] * PAVGM[v]);
        let slope = |i: usize, v: usize, t: Gradient<N>, r: f64| (self.region(4 + i) + 1.0) * (PMA[i][0] * PAVGM[v]) * t * t / (r * r);
        let tn2 = [tn1[4], node(0, 0), node(1, 1), node(2, 2)];
        let slope2 = slope(9, 8, tn2[3], PMA[2][0] * PAVGM[2]);
        let xm = PDM[2][4];
        let mut d = dm28;
        let (s2, span) = self.nodes(&ZN2, &tn2, gradient, slope2);
        let mut layer = |s: &dyn Fn(Gradient<N>) -> (Gradient<N>, Gradient<N>), x: Gradient<N>, span: Gradient<N>, base: f64, t: Gradient<N>| {
            let (inverse, integral) = s(x / span);
            let gamma = self.gravity(base) * span * (xm / R_GAS);
            d = d * (t / inverse.inverse() * (-limited(gamma * integral)).exp());
        };
        let x = if alt.v > ZN2[3] { self.zeta(alt, ZN2[0]) } else { self.fixed(ZN2[3], ZN2[0]) };
        layer(&|x| (s2.at(x), s2.integral(x)), x, span, ZN2[0], tn2[0]);
        if alt.v <= ZN3[0] {
            let tn3 = [tn2[3], node(3, 3), node(4, 4), node(5, 5), node(6, 6)];
            let slope3 = slope(7, 7, tn3[4], PMA[6][0] * PAVGM[6]);
            let (s3, span) = self.nodes(&ZN3, &tn3, slope2, slope3);
            layer(&|x| (s3.at(x), s3.integral(x)), self.zeta(alt, ZN3[0]), span, ZN3[0], tn3[0]);
        }
        let fade = if alt.v > ZMIX { (alt - ZN2[0]) / (ZN2[0] - ZMIX) + 1.0 } else { Gradient::ZERO };
        let [he, dz28, o2, ar] = at72;
        let n2 = d * ((dz28 / dm28 - 1.0) * fade + 1.0);
        let share = |d: Gradient<N>, part: f64| n2 * part * ((d / (dz28 * part) - 1.0) * fade + 1.0);
        let none = Gradient::ZERO;
        mass([share(he, PDM[0][1]), none, n2, share(o2, PDM[3][1]), share(ar, PDM[4][1]), none, none])
    }
}

/// Mass density of helium, atomic oxygen, nitrogen, oxygen, argon, hydrogen and atomic nitrogen.
fn mass<const N: usize>(d: [Gradient<N>; 7]) -> Gradient<N> {
    let parts: [Gradient<N>; 7] = from_fn(|i| d[i] * MASSES[i]);
    parts[1..].iter().fold(parts[0], |sum, &p| sum + p) * AMU
}

/// Total mass density (kg/m^3).
pub(super) fn density<const N: usize>(at: &Place<N>, activity: &Activity, seasons: &mut Seasons) -> Gradient<N> {
    seasons.update(at.day_of_year);
    Model::new(at, activity, seasons).total()
}
