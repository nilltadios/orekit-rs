//! NRLMSISE-00 with derivatives; see the version without.
use crate::atmosphere::msis::{faded, if_on, narrow, wide, Seasons, Settings, AMU, DAY, DEG, FLUX_REF, HOUR, MASS as MASSES, MIN_TEMP, R_GAS, SEC, ZLB, ZMIX, ZN1, ZN2, ZN3};
use crate::atmosphere::tables::*;
use crate::atmosphere::Activity;
use crate::math::fast::{cos, exp};
use crate::math::scalar::Scalar;
use std::array::from_fn;

/// Where and when, in the units of the model.
pub(super) struct Place<T: Scalar> {
    pub day_of_year: i32, /// Seconds in the day.
    pub sec: T, /// Degrees.
    pub latitude: T, pub longitude: T, /// Hours.
    pub solar_time: T, /// Kilometres.
    pub altitude: T,
}

struct Model<'a, T: Scalar, const USUAL: bool> {
    at: &'a Place<T>, activity: &'a Activity, settings: &'a Settings<'a>, history: &'a [f64; 7], seasons: &'a Seasons,
    /// Gravity at the surface and effective Earth radius at this latitude.
    g_lat: T, r_lat: T,
    /// Legendre polynomials by order and degree.
    plg: [[T; 8]; 4],
    /// (sin, cos) of one, two and three times the solar time angle, and of the longitude.
    tide: [(T, T); 3], lon: (T, T), angle: T,
    /// Magnetic activity term of the last set used by `globe`.
    magnetic: f64,
    /// The same if it is that of the last days.
    faded: T,
}

/// Temperatures between 72.5 and 123 km for given exospheric values.
struct Profile<T: Scalar> { t_inf: T, t_lb: T, s: T, top: T, spline: Spline<5, T>, span: T }

/// Temperature and height integrals at one height.
struct Level<T: Scalar> { below: bool, zg2: T, tt: T, tz: T, integral: T }

struct Spline<const M: usize, T: Scalar> { x: [T; M], y: [T; M], y2: [T; M] }

impl<const M: usize, T: Scalar> Spline<M, T> {
    fn new(x: [T; M], y: [T; M], first: T, last: T) -> Self {
        let (mut y2, mut u) = ([T::ZERO; M], [T::ZERO; M]);
        if first.value() < 1e30 {
            y2[0] = T::from(-0.5);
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
        let (mut qn, mut un) = (0.0, T::ZERO);
        if last.value() < 1e30 {
            let (dx, dy) = (x[M - 1] - x[M - 2], y[M - 1] - y[M - 2]);
            qn = 0.5;
            un = dx.inverse() * 3.0 * (last - dy / dx);
        }
        y2[M - 1] = (un - u[M - 2] * qn) / (y2[M - 2] * qn + 1.0);
        for k in (0..M - 1).rev() { y2[k] = y2[k] * y2[k + 1] + u[k]; }
        Self { x, y, y2 }
    }

    fn at(&self, x: T) -> T {
        let (mut lo, mut hi) = (0, M - 1);
        while hi - lo > 1 {
            let k = (hi + lo) / 2;
            if self.x[k].value() > x.value() { hi = k } else { lo = k }
        }
        let h = self.x[hi] - self.x[lo];
        let (a, b) = ((self.x[hi] - x) / h, (x - self.x[lo]) / h);
        a * self.y[lo] + b * self.y[hi] + ((a.square() * a - a) * self.y2[lo] + (b * b * b - b) * self.y2[hi]) * h * h / 6.0
    }

    /// Integral from the first node to `x`.
    fn integral(&self, x: T) -> T {
        let mut sum = T::ZERO;
        for hi in 1..M {
            let lo = hi - 1;
            if x.value() <= self.x[lo].value() { break; }
            let xx = if hi < M - 1 && x.value() >= self.x[hi].value() { self.x[hi] } else { x };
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
fn limited<T: Scalar>(x: T) -> T { if x.value() > MIN_TEMP { T::from(MIN_TEMP) } else { x } }

/// Correction for chemistry and dissociation.
fn correction<T: Scalar>(alt: T, r: T, h: f64, zh: f64) -> T {
    let e = (alt - zh) / h;
    if e.value() > 70.0 { T::ONE } else if e.value() < -70.0 { r.exp() } else { (r / (e.exp() + 1.0)).exp() }
}

/// The same with two scale heights.
fn correction2<T: Scalar>(alt: T, r: f64, h1: f64, zh: f64, h2: f64) -> T {
    let (e1, e2) = ((alt - zh) / h1, (alt - zh) / h2);
    if e1.value() > 70.0 || e2.value() > 70.0 { T::ONE }
    else if e1.value() < -70.0 && e2.value() < -70.0 { T::from(exp(r)) }
    else { (((e1.exp() + e2.exp()) * 0.5 + 1.0).inverse() * r).exp() }
}

/// Joins the diffusive density `dd` and the mixed density `dm` at the turbopause.
fn join<T: Scalar>(dd: T, dm: T, zhm: f64, xmm: f64, xm: f64) -> T {
    if !(dm.value() > 0.0 && dd.value() > 0.0) {
        if dm.value() == 0.0 { return if dd.value() == 0.0 { T::ONE } else { dd }; }
        if dd.value() == 0.0 { return dm; }
    }
    let a = zhm / (xmm - xm);
    let y = (dm / dd).log() * a;
    if y.value() < -10.0 { dd } else if y.value() > 10.0 { dm } else { (y.exp() + 1.0).pow(1.0 / a) * dd }
}

impl<'a, T: Scalar, const USUAL: bool> Model<'a, T, USUAL> {
    fn new(at: &'a Place<T>, activity: &'a Activity, settings: &'a Settings<'a>, history: &'a [f64; 7], seasons: &'a Seasons) -> Self {
        let c2 = (if settings.of::<USUAL>(2) == 0.0 { T::from(45.0) } else { at.latitude } * (2.0 * DEG)).cos();
        let g_lat = (c2 * -0.0026373 + 1.0) * 980.616;
        let r_lat = g_lat * 2.0 / (c2 * 2.27e-9 + 3.085462e-6) * 1.0e-5;
        let (c, s) = (at.latitude * DEG).sin_cos();
        let mut p = [[T::ZERO; 8]; 4];
        let next = |p: &[T; 8], degree: usize, a: f64, b: f64, d: f64| (c * a * p[degree - 1] - p[degree - 2] * b) / d;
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
        let add = |a: (T, T), b: (T, T)| (T::combine([a.0, a.1], [b.1, b.0]), T::combine([a.1, -a.0], [b.1, b.0]));
        let one = (at.solar_time * HOUR).sin_cos();
        let two = add(one, one);
        let angle = at.longitude * DEG;
        Self { at, activity, settings, history, seasons, g_lat, r_lat, plg: p, tide: [one, two, add(one, two)], lon: angle.sin_cos(), angle, magnetic: 0.0, faded: T::ZERO }
    }

    /// Global variation of set `i` with place, season, solar time and activity.
    fn globe(&mut self, i: usize) -> T {
        let (p, l) = (wide(i), &self.plg);
        let [cd32, cd18, cd14, cd39] = self.seasons.wide[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let Place { sec, longitude: lon, solar_time: hl, .. } = *self.at;
        // odd or even degrees of one order
        let row = |m: usize, [n1, n2, n3]: [usize; 3], [k1, k2, k3]: [usize; 3]| l[m][n1] * p[k1] + l[m][n2] * p[k2] + l[m][n3] * p[k3];
        let wave = |x: T, k: usize, rate: f64| ((x - p[k]) * rate).cos();
        let (on, cross) = (|i| self.settings.of::<USUAL>(i), |i| self.settings.in_others::<USUAL>(i));
        let daily = cd14 * cross(5);
        let df = self.activity.flux - self.activity.mean_flux;
        let dfa = self.activity.mean_flux - FLUX_REF;
        let t0 = T::from(p[19] * df * (1.0 + p[59] * dfa) + p[20] * df * df + p[21] * dfa + p[29] * dfa * dfa);
        let f1 = 1.0 + (p[47] * dfa + p[19] * df + p[20] * df * df) * cross(1);
        let f2 = 1.0 + (p[49] * dfa + p[19] * df + p[20] * df * df) * cross(1);
        let t1 = row(0, [2, 4, 6], [1, 2, 22]) + l[0][2] * (p[14] * dfa * cross(1)) + l[0][1] * p[26];
        let t2 = T::from(p[18] * cd32);
        let t3 = (l[0][2] * p[16] + p[15]) * cd18;
        let t4 = (l[0][1] * p[9] + l[0][3] * p[10]) * (f1 * cd14);
        let t5 = l[0][1] * (p[37] * cd39);
        let (t71, t72) = (l[1][2] * (p[11] * daily), l[1][2] * (p[12] * daily));
        let t6 = ((row(1, [1, 3, 5], [3, 4, 27]) + t71) * c1 + (row(1, [1, 3, 5], [6, 7, 28]) + t72) * s1) * f2;
        let t81 = (l[2][3] * p[23] + l[2][5] * p[35]) * daily;
        let t82 = (l[2][3] * p[33] + l[2][5] * p[36]) * daily;
        let t7 = ((l[2][2] * p[5] + l[2][4] * p[41] + t81) * c2 + (l[2][2] * p[8] + l[2][4] * p[42] + t82) * s2) * f2;
        let third = |a: usize, b: usize, c: usize| l[3][3] * p[a] + (l[3][4] * p[b] + l[3][6] * p[c]) * daily;
        let t13 = (third(39, 93, 46) * s3 + third(40, 94, 48) * c3) * f2;
        let apd = self.activity.ap - 4.0;
        let p44 = if p[43] < 0.0 { 1.0e-5 } else { p[43] };
        let ap = apd + (p[44] - 1.0) * (apd + (exp(-p44 * apd) - 1.0) / p44);
        let odd = [1, 3, 5];
        let t8 = (l[0][2] * p[45] + l[0][4] * p[34] + p[32] + row(0, odd, [100, 101, 102]) * daily + row(1, odd, [121, 122, 123]) * cross(7) * wave(hl, 124, HOUR)) * ap;
        let (sl, cl) = self.lon;
        // sums go on from term to term
        let east = |[a, b, c, d, e, f]: [usize; 6], odd: [usize; 3]|
            row(1, [2, 4, 6], [a, b, c]) + l[1][1] * p[d] + l[1][3] * p[e] + l[1][5] * p[f] + row(1, [1, 3, 5], odd) * daily;
        let t10 = (east([64, 65, 66, 103, 104, 105], [109, 110, 111]) * cl + east([90, 91, 92, 106, 107, 108], [112, 113, 114]) * sl) * (1.0 + p[80] * dfa * cross(1));
        let t11 = (l[0][1] * p[95] + 1.0) * (1.0 + p[81] * dfa * cross(1)) * (l[0][1] * (p[119] * daily) + 1.0) * row(0, odd, [68, 69, 70]) * wave(sec, 71, SEC);
        let t11 = t11 + row(2, [3, 5, 7], [76, 77, 78]) * (cross(11) * (1.0 + p[137] * dfa * cross(1))) * ((sec - p[79]) * SEC + self.angle * 2.0).cos();
        let t12 = (l[0][1] * p[120] + 1.0) * (ap * cross(11)) * row(1, [2, 4, 6], [60, 61, 62]) * wave(lon, 63, DEG)
            + row(1, odd, [115, 116, 117]) * (ap * cross(11) * daily) * wave(lon, 118, DEG)
            + row(0, odd, [83, 84, 85]) * (ap * cross(12)) * wave(sec, 75, SEC);
        let (faded, t8, t12) = if USUAL || !self.settings.by_history() { (self.faded, t8, t12) } else if p[51] == 0.0 { (self.faded, T::ZERO, T::ZERO) } else {
            let ap = self.of_last_days(p);
            (ap, (l[0][2] * p[96] + l[0][4] * p[54] + p[50] + row(0, odd, [125, 126, 127]) * daily + row(1, odd, [128, 129, 130]) * cross(7) * wave(hl, 131, HOUR)) * ap,
                ap * cross(11) * (l[0][1] * p[132] + 1.0) * row(1, [2, 4, 6], [52, 98, 67]) * wave(lon, 97, DEG)
                    + ap * (cross(11) * daily) * row(1, odd, [133, 134, 135]) * wave(lon, 136, DEG)
                    + ap * cross(12) * row(0, odd, [55, 56, 57]) * wave(sec, 58, SEC))
        };
        let (east, if_on) = (on(10), if_on::<USUAL, T>);
        let all = [t0 * on(1), t1 * on(2), t2 * on(3), t3 * on(4), t4 * on(5), t5 * on(6), if_on(t6, on(7)), if_on(t7, on(8)), if_on(t8, on(9)), if_on(t10, east * on(11)), if_on(t11, east * on(12)), if_on(t12, east * on(13)), if_on(t13, on(14))];
        (self.magnetic, self.faded) = (ap, faded);
        all.into_iter().fold(T::from(p[30]), |sum, t| sum + t)
    }

    /// The magnetic activity of the last days.
    fn of_last_days(&self, p: &[f64; 150]) -> T {
        let ex = (((-self.at.latitude.abs() + 45.0) * p[138] + 1.0).inverse() * (-10800.0 * p[51].abs())).exp();
        let ex = if ex.value() > 0.99999 { T::from(0.99999) } else { ex };
        let [_, g1, g2, g3, g4, g5, g6] = self.history.map(|ap| faded(ap, p[24].max(1.0e-4), p[25]));
        let ex2 = ex.square();
        let (ex3, ex4) = (ex * ex2, ex2.square());
        let ex8 = ex4.square();
        let ex12 = ex4 * ex8;
        let later = ex * g2 + ex2 * g3 + ex3 * g4;
        let days = ex4 * g5 + ex12 * g6;
        let rest = -ex + 1.0;
        let sum = (-(ex3 * ex4 * ex12) + 1.0) / rest * ex.sqrt() + 1.0;
        ((-ex8 + 1.0) * days / rest + later + g1) / sum
    }

    /// The same for the coefficient sets of the lower atmosphere.
    fn region(&self, i: usize) -> T {
        let (p, l) = (narrow(i), &self.plg);
        let [cd32, cd18, cd14, cd39, a, b, c, d] = self.seasons.narrow[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let row = |m: usize, [n1, n2, n3]: [usize; 3], [k1, k2, k3]: [usize; 3]| l[m][n1] * p[k1] + l[m][n2] * p[k2] + l[m][n3] * p[k3];
        let (on, cross) = (|i| self.settings.of::<USUAL>(i), |i| self.settings.in_others::<USUAL>(i));
        let daily = cd14 * cross(5);
        let t0 = T::from(p[21] * (self.activity.mean_flux - FLUX_REF));
        let t1 = row(0, [2, 4, 6], [1, 2, 22]) + l[0][1] * p[26] + l[0][3] * p[14] + l[0][5] * p[59];
        let t2 = (l[0][2] * p[47] + l[0][4] * p[29] + p[18]) * cd32;
        let t3 = (l[0][2] * p[16] + l[0][4] * p[30] + p[15]) * cd18;
        let t4 = row(0, [1, 3, 5], [9, 10, 20]) * cd14;
        let t5 = l[0][1] * p[37] * cd39;
        let (t71, t72) = (l[1][2] * p[11] * daily, l[1][2] * p[12] * daily);
        let t6 = (l[1][1] * p[3] + l[1][3] * p[4] + t71) * c1 + (l[1][1] * p[6] + l[1][3] * p[7] + t72) * s1;
        let t81 = (l[2][3] * p[23] + l[2][5] * p[35]) * daily;
        let t82 = (l[2][3] * p[33] + l[2][5] * p[36]) * daily;
        let t7 = (l[2][2] * p[5] + l[2][4] * p[41] + t81) * c2 + (l[2][2] * p[8] + l[2][4] * p[42] + t82) * s2;
        let t13 = l[3][3] * p[39] * s3 + l[3][3] * p[40] * c3;
        let t8 = if USUAL || !self.settings.by_history() { (l[0][2] * (p[45] * cross(2)) + p[32]) * self.magnetic } else { (l[0][2] * (p[96] * cross(2)) + p[50]) * self.faded };
        let ((sl, cl), if_on) = (self.lon, if_on::<USUAL, T>);
        let east = |[a, b, c, d, e, f]: [usize; 6]| row(1, [2, 4, 6], [a, b, c]) + l[1][1] * p[d] + l[1][3] * p[e] + l[1][5] * p[f];
        let t10 = (l[0][1] * (p[80] * cross(5) * a + p[85] * cross(6) * b) + (1.0 + p[83] * cross(3) * c + p[87] * cross(4) * d)) * (east([64, 65, 66, 74, 75, 76]) * cl + east([90, 91, 92, 77, 78, 79]) * sl);
        [t0 * on(1), t1 * on(2), t2 * on(3), t3 * on(4), t4 * on(5), t5 * on(6), if_on(t6, on(7)), if_on(t7, on(8)), if_on(t8, on(9)), if_on(t10, on(10) * on(11)), if_on(t13, on(14))].into_iter().fold(T::ZERO, |sum, t| sum + t)
    }

    /// Geopotential height difference.
    fn zeta(&self, z: T, base: f64) -> T { (z - base) * (self.r_lat + base) / (self.r_lat + z) }
    fn fixed(&self, z: f64, base: f64) -> T { self.zeta(T::from(z), base) }
    fn gravity(&self, alt: f64) -> T { self.g_lat / (T::from(alt) / self.r_lat + 1.0).square() }

    fn profile(&self, t_inf: T, t_lb: T, s: T, tn1: &[T; 5], gradient: T) -> Profile<T> {
        let top = t_inf - (t_inf - t_lb) * (-s * self.fixed(ZN1[0], ZLB)).exp();
        let p = (self.r_lat + ZLB) / (self.r_lat + ZN1[0]);
        let top_gradient = (t_inf - top) * s * p.square();
        let (spline, span) = self.nodes(&ZN1, &[top, tn1[1], tn1[2], tn1[3], tn1[4]], top_gradient, gradient);
        Profile { t_inf, t_lb, s, top, spline, span }
    }

    /// Spline of the inverse temperature through nodes at heights `z`, and its extent in geopotential height.
    fn nodes<const M: usize>(&self, z: &[f64; M], t: &[T; M], first: T, last: T) -> (Spline<M, T>, T) {
        let span = self.fixed(z[M - 1], z[0]);
        let q = (self.r_lat + z[M - 1]) / (self.r_lat + z[0]);
        // the lowest layer squares by itself
        let lowest = z[M - 1] == 0.0;
        let square = |x: T| if lowest { x * x } else { x.square() };
        let d1 = -first / square(t[0]) * span;
        let d2 = -last / square(t[M - 1]) * span;
        let d2 = if lowest { d2 * q * q } else { d2 * q.square() };
        (Spline::new(z.map(|z1| self.fixed(z1, z[0]) / span), t.map(T::inverse), d1, d2), span)
    }

    fn level(&self, alt: T, p: &Profile<T>) -> Level<T> {
        let below = alt.value() < ZN1[0];
        let zg2 = if alt.value() > ZN1[0] { self.zeta(alt, ZLB) } else { self.fixed(ZN1[0], ZLB) };
        let tt = if below { p.top } else { p.t_inf - (p.t_inf - p.t_lb) * (-p.s * zg2).exp() };
        if !below { return Level { below, zg2, tt, tz: tt, integral: T::ZERO }; }
        let x = if alt.value() > ZN1[4] { self.zeta(alt, ZN1[0]) } else { self.fixed(ZN1[4], ZN1[0]) } / p.span;
        Level { below, zg2, tt, tz: p.spline.at(x).inverse(), integral: p.spline.integral(x) }
    }

    /// Density at a level of a gas of mass `xm` whose density at the lower boundary is `base`.
    fn density(&self, l: &Level<T>, p: &Profile<T>, base: T, xm: f64, alpha: f64) -> T {
        let gamma = self.gravity(ZLB) / (p.s * p.t_inf) * (xm / R_GAS);
        let e = if l.tt.value() <= 0.0 { T::from(MIN_TEMP) } else { limited((-p.s * gamma * l.zg2).exp()) };
        let mut d = base * e * (p.t_lb / l.tt).power(gamma + (alpha + 1.0));
        if !d.value().is_finite() {
            // the reference gives up when the exponent is at its limit
            if e.value() >= MIN_TEMP { return T::from(f64::NAN); }
            d = base * ((p.t_lb / l.tt).log() * (gamma + (alpha + 1.0)) - p.s * gamma * l.zg2).exp();
        }
        if l.below {
            let gamma = self.gravity(ZN1[0]) * p.span * (xm / R_GAS);
            let e = if l.tz.value() <= 0.0 { T::from(MIN_TEMP) } else { limited(gamma * l.integral) };
            d = d * ((p.top / l.tz).pow(alpha + 1.0) * (-e).exp());
        }
        d
    }

    fn total(&mut self) -> T {
        let ground = self.at.altitude;
        let k = T::from;
        let alt = if ground.value() > ZN2[0] { ground } else { k(ZN2[0]) };
        let xmm = PDM[2][4];
        let settings = self.settings;
        let on = |i| settings.of::<USUAL>(i);
        let mixed = on(15) != 0.0;
        let mut t_inf = k(PTM[0] * PT[0]);
        if alt.value() > ZN1[0] { t_inf = t_inf * (self.globe(0) * on(16) + 1.0); }
        let mut g0 = k(PTM[3] * PS[0]);
        if alt.value() > ZN1[4] { g0 = g0 * (self.globe(1) * on(19) + 1.0); }
        let t_lb = k(PTM[1] * PD[3][0]) * (self.globe(5) * on(17) + 1.0);
        let s = g0 / (t_inf - t_lb);
        let mut tn1 = [0.0, PTM[6] * PTL[0][0], PTM[2] * PTL[1][0], PTM[7] * PTL[2][0], PTM[4] * PTL[3][0]].map(k);
        let mut gradient = k(PTM[8] * PMA[8][0]);
        if alt.value() < 300.0 {
            let r = PTM[4] * PTL[3][0];
            for (i, t) in tn1[1..].iter_mut().enumerate() { *t = *t / (-(self.region(i) * (on(18) * if i < 3 { 1.0 } else { on(20) })) + 1.0); }
            gradient = gradient * (self.region(4 + 8) * (on(18) * on(20)) + 1.0);
            gradient = gradient * (tn1[4] * tn1[4] / (r * r));
        }
        let p = self.profile(t_inf, t_lb, s, &tn1, gradient);
        let here = self.level(alt, &p);

        // molecular nitrogen first: the other gases refer to it
        let g28 = self.globe(4) * on(21);
        let db28 = g28.exp() * (PDM[2][0] * PD[2][0]);
        let mut n2 = self.density(&here, &p, db28, 28.0, 0.0);
        let zhf = ((self.at.latitude * DEG).sin() * (on(5) * PDL[0][24] * cos(DAY * (self.at.day_of_year as f64 - PT[13]))) + 1.0) * PDL[1][24];
        let zhm = PDM[2][3] * PDL[1][5];
        let b28 = self.density(&self.level(zhf * PDM[2][2], &p), &p, db28, 28.0 - xmm, -1.0);
        let mut dm28 = T::ZERO;
        if mixed && alt.value() <= 160.0 {
            dm28 = self.density(&here, &p, b28, xmm, 0.0);
            n2 = join(n2, dm28, zhm, xmm, 28.0);
        }
        // the turbopause, at the same height for most of the other gases
        let turbo = self.level(k(PDM[1][2]), &p);
        // diffusive density of a gas, joined with the mixed one below `limit`; and the latter's base value
        let gas = |me: &mut Self, set: usize, row: usize, mass: f64, alpha: f64, limit: f64| {
            let base = (me.globe(2 + set) * on(21)).exp() * (PDM[row][0] * PD[set][0]);
            let d = me.density(&here, &p, base, mass, alpha);
            if !mixed || alt.value() > limit { return (d, None); }
            let b = if PDM[row][2] == PDM[1][2] { me.density(&turbo, &p, base, mass - xmm, alpha - 1.0) }
                else { me.density(&me.level(k(PDM[row][2]), &p), &p, base, mass - xmm, alpha - 1.0) };
            (join(d, me.density(&here, &p, b, xmm, 0.0), zhm, xmm, mass), Some(b))
        };
        let dissociation = 1.0 + on(1) * PDL[0][23] * (self.activity.mean_flux - FLUX_REF);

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
        if mixed { o2 = o2 * correction2(alt, PDM[3][3] * PDL[1][23] * dissociation, PDM[3][7] * PDL[1][22], PDM[3][6] * PDL[1][21], PDM[3][7] * PDL[0][22]); }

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
        let hot_base = (self.globe(10) * on(21)).exp() * (PDM[7][0] * PD[8][0]);
        if ground.value() < ZN2[0] { return self.lower([he, n2, o2, ar].map(|d| d * 1.0e6), dm28 * 1.0e6, &tn1, gradient); }
        let t_hot = PDM[7][9] * PDL[0][6];
        let hp = self.profile(k(t_hot), k(t_hot), s, &tn1, gradient);
        let (zsht, zmho) = (PDM[7][5], PDM[7][4]);
        let zsho = (self.g_lat / (self.r_lat.inverse() * zmho + 1.0).square()).inverse() * (R_GAS * t_hot / 16.0);
        let hot = self.density(&self.level(alt, &hp), &hp, hot_base, 16.0, 0.0) * ((((-alt + zmho) / zsht).exp() - 1.0) * -zsht / zsho).exp();
        mass([he, o, n2, o2, ar, h, n].map(|d| d * 1.0e6)) + hot * 1.0e6 * (AMU * 16.0)
    }

    /// Below 72.5 km, where the gases are mixed. `at72`: helium, nitrogen, oxygen and argon at 72.5 km.
    fn lower(&self, at72: [T; 4], dm28: T, tn1: &[T; 5], gradient: T) -> T {
        let alt = self.at.altitude;
        let on = |i: usize| { let on = |i| self.settings.of::<USUAL>(i); match i { 0 | 1 => on(20), 2 | 9 => on(20) * on(22), _ => on(22) } };
        let node = |i: usize, v: usize| (-(self.region(4 + i) * on(i)) + 1.0).inverse() * (PMA[i][0] * PAVGM[v]);
        let slope = |i: usize, v: usize, t: T, r: f64| (self.region(4 + i) * on(i) + 1.0) * (PMA[i][0] * PAVGM[v]) * t * t / (r * r);
        let tn2 = [tn1[4], node(0, 0), node(1, 1), node(2, 2)];
        let slope2 = slope(9, 8, tn2[3], PMA[2][0] * PAVGM[2]);
        let xm = PDM[2][4];
        let mut d = dm28;
        let (s2, span) = self.nodes(&ZN2, &tn2, gradient, slope2);
        let mut layer = |s: &dyn Fn(T) -> (T, T), x: T, span: T, base: f64, t: T| {
            let (inverse, integral) = s(x / span);
            let gamma = self.gravity(base) * span * (xm / R_GAS);
            d = d * (t / inverse.inverse() * (-limited(gamma * integral)).exp());
        };
        let x = if alt.value() > ZN2[3] { self.zeta(alt, ZN2[0]) } else { self.fixed(ZN2[3], ZN2[0]) };
        layer(&|x| (s2.at(x), s2.integral(x)), x, span, ZN2[0], tn2[0]);
        if alt.value() <= ZN3[0] {
            let tn3 = [tn2[3], node(3, 3), node(4, 4), node(5, 5), node(6, 6)];
            let slope3 = slope(7, 7, tn3[4], PMA[6][0] * PAVGM[6]);
            let (s3, span) = self.nodes(&ZN3, &tn3, slope2, slope3);
            layer(&|x| (s3.at(x), s3.integral(x)), self.zeta(alt, ZN3[0]), span, ZN3[0], tn3[0]);
        }
        let fade = if alt.value() > ZMIX { (alt - ZN2[0]) / (ZN2[0] - ZMIX) + 1.0 } else { T::ZERO };
        let [he, dz28, o2, ar] = at72;
        let n2 = d * ((dz28 / dm28 - 1.0) * fade + 1.0);
        let share = |d: T, part: f64| n2 * part * ((d / (dz28 * part) - 1.0) * fade + 1.0);
        let none = T::ZERO;
        mass([share(he, PDM[0][1]), none, n2, share(o2, PDM[3][1]), share(ar, PDM[4][1]), none, none])
    }
}

/// Mass density of helium, atomic oxygen, nitrogen, oxygen, argon, hydrogen and atomic nitrogen.
fn mass<T: Scalar>(d: [T; 7]) -> T {
    let parts: [T; 7] = from_fn(|i| d[i] * MASSES[i]);
    parts[1..].iter().fold(parts[0], |sum, &p| sum + p) * AMU
}

/// Total mass density (kg/m^3); none where the reference gives up.
pub(super) fn density<T: Scalar>(at: &Place<T>, activity: &Activity, seasons: &mut Seasons) -> Option<T> {
    seasons.update(at.day_of_year);
    Some(Model::<T, true>::new(at, activity, &Settings::USUAL, &[0.0; 7], seasons).total()).filter(|d| !d.value().is_nan())
}

/// The same with other settings and the indices of the last days.
pub(super) fn density_by<T: Scalar>(at: &Place<T>, activity: &Activity, settings: &Settings, history: &[f64; 7], seasons: &mut Seasons) -> Option<T> {
    seasons.update(at.day_of_year);
    Some(Model::<T, false>::new(at, activity, settings, history, seasons).total()).filter(|d| !d.value().is_nan())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// At the limit itself the temperature still changes.
    #[test]
    fn the_coldest_air_has_derivatives() {
        let d = |t: f64| limited(crate::math::gradient::Gradient::<1>::variable(0, t)).d[0];
        assert_eq!([MIN_TEMP.next_down(), MIN_TEMP, MIN_TEMP.next_up()].map(d), [1.0, 1.0, 0.0]);
    }
}
