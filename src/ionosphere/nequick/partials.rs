//! The same content with derivatives with respect to the place of the satellite. The receiver stays where it is.
use super::super::partials::G;
use super::{third_order_terms, Day, NeQuick, Series, Terms, Version, BE_BOTTOM, HM_E, RE};
use crate::ellipsoid::Geodetic;
use crate::frames::dual::Timed;
use crate::geodetic;
use crate::lof::Number;
use crate::math::fast::{to_radians, TWO_PI};
use crate::math::gradient::Real;
use std::array::from_fn;
use std::f64::consts::{FRAC_PI_2, PI};

type Turn = (G, G);

fn number(v: f64) -> G { G::constant(v) }

fn clip_exp(x: G) -> G { if x.v > 80.0 { number(5.5406E34) } else if x.v < -80.0 { number(1.8049E-35) } else { x.exp() } }

/// The same as `a * b`; a plain loop, which the compiler turns into vectors also where it does not see through closures.
#[inline(always)]
fn product(a: G, b: G) -> G {
    let mut p = number(a.v * b.v);
    for i in 0..6 { p.d[i] = a.d[i] * b.v + a.v * b.d[i]; }
    p
}

/// Goes smoothly from `b` to `a` as `x` grows through 0.
fn join(a: G, b: G, steepness: f64, x: G) -> G {
    let e = clip_exp(x * steepness);
    (a * e + b) / (e + 1.0)
}

/// Density at height `h` of an Epstein layer.
fn epstein(amplitude: G, peak: G, thickness: G, h: G) -> G {
    let e = clip_exp((h - peak) / thickness);
    let one = e + 1.0;
    amplitude * e / (one * one)
}

/// Sines and cosines of the first multiples of an angle.
fn multiples(angle: G) -> [Turn; 8] {
    let first @ (s0, c0) = angle.sin_cos();
    let mut all = [first; 8];
    for i in 1..8 {
        let (s, c) = all[i - 1];
        all[i] = (G::combine([s0, c0], [c, s]), G::combine([c0, -s0], [c, s]));
    }
    all
}

/// Coefficients whose values are those of a [`Series`], and their derivatives if the ionization level has some.
struct Coefficients<'a> { terms: &'a Terms, level: G, sunspots: G, slopes: Option<[Terms; 6]> }

impl<'a> Coefficients<'a> {
    fn new(day: &Day, series: &'a Series, level: G) -> Self {
        let sunspots = ((level - 63.7) * 1123.6 + 167273.0).sqrt() - 408.99;
        let high = sunspots * 0.01;
        let slopes = (level.d != [0.0; 6]).then(|| high.d.map(|d| Terms::new(day.month, &day.turns, -d, d)));
        Self { terms: &series.terms, level, sunspots, slopes }
    }

    /// One of the coefficients that `of` takes from a series.
    #[inline(always)]
    fn term<const N: usize, const CONSTANT: bool>(&self, of: impl Fn(&Terms) -> &[f64; N], i: usize) -> G {
        let mut term = number(of(self.terms)[i]);
        if let (false, Some(all)) = (CONSTANT, &self.slopes) { for k in 0..6 { term.d[k] = of(&all[k])[i]; } }
        term
    }

    /// See the function of this name for plain numbers.
    fn spherical<const N: usize>(&self, of: impl Fn(&Terms) -> &[f64; N] + Copy, counts: &[usize], sine: G, cosine: G, longitudes: &[Turn; 8]) -> G {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.spherical_avx2(of, counts, sine, cosine, longitudes) };
        }
        self.spherical_impl(of, counts, sine, cosine, longitudes)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn spherical_avx2<const N: usize>(&self, of: impl Fn(&Terms) -> &[f64; N] + Copy, counts: &[usize], sine: G, cosine: G, longitudes: &[Turn; 8]) -> G {
        self.spherical_impl(of, counts, sine, cosine, longitudes)
    }

    #[inline(always)]
    fn spherical_impl<const N: usize>(&self, of: impl Fn(&Terms) -> &[f64; N] + Copy, counts: &[usize], sine: G, cosine: G, longitudes: &[Turn; 8]) -> G {
        if self.slopes.is_some() { self.sum::<N, false>(of, counts, sine, cosine, longitudes) } else { self.sum::<N, true>(of, counts, sine, cosine, longitudes) }
    }

    #[inline(always)]
    fn sum<const N: usize, const CONSTANT: bool>(&self, of: impl Fn(&Terms) -> &[f64; N] + Copy, counts: &[usize], sine: G, cosine: G, longitudes: &[Turn; 8]) -> G {
        let mut powers = [G::ONE; 12];
        for i in 1..12 { powers[i] = product(sine, powers[i - 1]); }
        let mut sum = self.term::<N, CONSTANT>(of, 0);
        let mut add = |a: G, i: usize| {
            let k = self.term::<N, CONSTANT>(of, i);
            sum.v += a.v * k.v;
            for j in 0..6 { sum.d[j] += if CONSTANT { a.d[j] * k.v } else { a.d[j] * k.v + a.v * k.d[j] }; }
        };
        for (i, &m) in powers.iter().enumerate().take(counts[0]).skip(1) { add(m, i); }
        let (mut c, mut next) = (cosine, counts[0]);
        for (&(sin, cos), &n) in longitudes.iter().zip(&counts[1..]) {
            let (cos, sin) = (product(c, cos), product(c, sin));
            for &m in &powers[..n] {
                add(product(m, cos), next);
                add(product(m, sin), next + 1);
                next += 2;
            }
            c = product(c, cosine);
        }
        sum
    }
}

/// See the type of this name for plain numbers.
struct Profile {
    sunspots: G, fo_f2: G, nm_f2: G, hm_f2: G, hm_f1: G,
    b2: G, b1_top: G, b1_bottom: G, be_top: G,
    amplitudes: [G; 3],
}

impl Profile {
    fn new(day: &Day, coefficients: &Coefficients, latitude: G, longitude: G, modip: G) -> Self {
        let fo_e = Self::fo_e(day, coefficients.level, latitude, longitude);
        let nm_e = fo_e * fo_e * 0.124;
        let turns = multiples(longitude);
        let (sine, cosine) = (modip.to_radians().sin(), latitude.cos());
        let fo_f2 = coefficients.spherical(|s| &s.f2, &[12, 12, 9, 5, 2, 1, 1, 1, 1], sine, cosine, &turns);
        let m = coefficients.spherical(|s| &s.m3, &[7, 8, 6, 3, 2, 1, 1], sine, cosine, &turns);
        let nm_f2 = fo_f2 * fo_f2 * 0.124;
        let hm_f2 = Self::hm_f2(fo_f2 / fo_e, fo_e, m);
        let fo_f1 = Self::fo_f1(fo_e, fo_f2);
        let nm_f1 = fo_f1 * fo_f1 * 0.124;
        let hm_f1 = (hm_f2 + HM_E) * 0.5;
        let slope = clip_exp((fo_f2 * fo_f2).log() * 0.857 + m.log() * 2.02 - 3.467) * 0.01;
        let b1_bottom = (hm_f1 - HM_E) * 0.5;
        let mut p = Self {
            sunspots: coefficients.sunspots, fo_f2, nm_f2, hm_f2, hm_f1, b2: nm_f2 / slope * 0.385, b1_top: (hm_f2 - hm_f1) * 0.3, b1_bottom,
            be_top: b1_bottom.at_least(7.0), amplitudes: [G::ZERO; 3],
        };
        p.amplitudes = p.layer_amplitudes(nm_e, nm_f1, fo_f1);
        p
    }

    fn fo_e(day: &Day, level: G, latitude: G, longitude: G) -> G {
        let local = longitude / to_radians(15.0) + day.hours;
        let ((sl, cl), (sd, cd)) = (latitude.sin_cos(), day.declination);
        let c = sl * sd + cl * cd * ((-local + 12.0) * (PI / 12.0)).cos();
        let zenith = (-(c * c) + 1.0).sqrt().atan2(c).to_degrees();
        let effective = join(-(clip_exp(-(zenith * 0.2) + 20.0) * 0.24) + 90.0, zenith, 12.0, zenith - 86.23292796211615).to_radians();
        let e = clip_exp(latitude.to_degrees() * 0.3);
        let k = -((e - 1.0) / (e + 1.0) * day.season() * 0.019) + 1.112;
        (k * k * level.sqrt() * effective.cos().pow(0.6) + 0.49).sqrt()
    }

    fn hm_f2(ratio: G, fo_e: G, m: G) -> G {
        let ratio = join(ratio, number(1.75), 20.0, ratio - 1.75);
        let delta = if fo_e.v >= 1e-30 { ((ratio - 1.215) / 0.253).inverse() - 0.012 } else { number(-0.012) };
        let m2 = m.square();
        m * 1490.0 * ((m2 * 0.0196 + 1.0) / (m2 * 1.2967 - 1.0)).sqrt() / (m + delta) - 176.0
    }

    fn fo_f1(fo_e: G, fo_f2: G) -> G {
        let a = join(fo_e * 1.4, G::ZERO, 1000.0, fo_e - 2.0);
        let b = join(G::ZERO, a, 1000.0, fo_e - a);
        join(b, b * 0.85, 60.0, fo_f2 * 0.85 - b)
    }

    fn layer_amplitudes(&self, nm_e: G, nm_f1: G, fo_f1: G) -> [G; 3] {
        let f2 = self.nm_f2 * 4.0;
        let hm_e = number(HM_E);
        let f2_at_e = epstein(f2, self.hm_f2, self.b2, hm_e);
        if fo_f1.v < 0.5 { return [f2, G::ZERO, (nm_e - f2_at_e) * 4.0]; }
        let without_f2 = nm_f1 - epstein(f2, self.hm_f2, self.b2, self.hm_f1);
        let (mut f1, mut e) = (G::ZERO, nm_e * 4.0);
        for _ in 0..5 {
            f1 = (without_f2 - epstein(e, hm_e, self.be_top, self.hm_f1)) * 4.0;
            f1 = join(f1, nm_f1 * 0.8, 1.0, f1 - nm_f1 * 0.8);
            e = (nm_e - epstein(f1, self.hm_f1, self.b1_bottom, hm_e) - f2_at_e) * 4.0;
        }
        [f2, f1, join(e, number(0.05), 60.0, e - 0.005)]
    }

    fn thickness(&self, h: f64) -> [G; 3] {
        [self.b2, if h > self.hm_f1.v { self.b1_top } else { self.b1_bottom }, if h > HM_E { self.be_top } else { number(BE_BOTTOM) }]
    }
}

impl NeQuick {
    /// Electron content (TECU) with its derivatives.
    pub(crate) fn content_with_derivatives(&self, day: &Day, receiver: &Geodetic, satellite: [G; 3]) -> G {
        let ray = Ray::new(receiver, satellite);
        match self.0 { Version::Galileo(_) => self.galileo(day, &ray), Version::Itu(_) => self.itu(day, &ray) }
    }

    fn density_with_derivatives(&self, day: &Day, [latitude, longitude, altitude]: [G; 3]) -> G {
        let modip = self.modip_with_derivatives(latitude, longitude);
        let level = match self.0 {
            Version::Itu(flux) => number(flux),
            Version::Galileo([0.0, 0.0, 0.0]) => number(63.7),
            Version::Galileo([a, b, c]) => ((modip * c + b) * modip + a).at_least(0.0).at_most(400.0),
        };
        match &day.fixed {
            Some(series) => self.density_from(day, &Coefficients::new(day, series, level), [latitude, longitude, altitude], modip),
            None => self.density_from(day, &Coefficients::new(day, &Series::new(day, level.v), level), [latitude, longitude, altitude], modip),
        }
    }

    /// See the method of this name for plain numbers.
    pub(crate) fn density_at_level_with_derivatives(&self, day: &Day, level: G, p: [G; 3]) -> G {
        self.density_from(day, &Coefficients::new(day, &Series::new(day, level.v), level), p, self.modip_with_derivatives(p[0], p[1]))
    }

    fn density_from(&self, day: &Day, coefficients: &Coefficients, [latitude, longitude, altitude]: [G; 3], modip: G) -> G {
        let profile = Profile::new(day, coefficients, latitude, longitude, modip);
        let h = altitude / 1000.0;
        if h.v <= profile.hm_f2.v { self.bottom_with_derivatives(h, &profile) } else { self.top_with_derivatives(h, day.month, &profile) }
    }

    fn bottom_with_derivatives(&self, h: G, p: &Profile) -> G {
        let thickness = p.thickness(h.v);
        let galileo = matches!(self.0, Version::Galileo(_));
        let clipped = if galileo { h.at_least(100.0) } else { h };
        let fade = clip_exp((Real::abs(clipped - p.hm_f2) + 1.0).inverse() * 10.0);
        let peaks = [p.hm_f2, p.hm_f1, number(HM_E)];
        let (mut s, mut ds) = ([G::ZERO; 3], [G::ZERO; 3]);
        for i in 0..3 {
            let mut x = (clipped - peaks[i]) / thickness[i];
            if i > 0 { x = x * fade; }
            if !galileo && h.v < 90.0 { x = x * (-h + (5.0 + 90.0)) / 5.0; }
            if x.v.abs() > 25.0 { continue; }
            let e = clip_exp(x);
            let one = e + 1.0;
            s[i] = p.amplitudes[i] * (e / (one * one));
            ds[i] = thickness[i].inverse() * ((-e + 1.0) / one);
        }
        let sum = s[0] + s[1] + s[2];
        if !galileo || h.v >= 100.0 { return sum * 1.0e11; }
        let bc = -(G::combine3(s, ds) / sum * 10.0) + 1.0;
        let z = (h - 100.0) * 0.1;
        sum * clip_exp(-(bc * z + clip_exp(-z)) + 1.0) * 1.0e11
    }

    fn top_with_derivatives(&self, h: G, month: usize, p: &Profile) -> G {
        let dh = h - p.hm_f2;
        let h0 = self.topside_with_derivatives(month, p);
        let e = clip_exp(dh / (h0 * (dh * 100.0 * 0.125 / (h0 * 100.0 + dh * 0.125) + 1.0)));
        let peak = p.nm_f2 * 4.0;
        if e.v > 1.0e11 { return peak / e * 1.0e11; }
        let one = e + 1.0;
        peak * e / (one * one) * 1.0e11
    }

    /// Thickness of the layer above the F2 peak.
    fn topside_with_derivatives(&self, month: usize, p: &Profile) -> G {
        if let Version::Itu(_) = self.0 {
            let k = p.fo_f2 * -0.0538 - p.hm_f2 * 0.00664 + p.hm_f2 * 0.113 / p.b2 + p.sunspots * 0.00257 + 3.22;
            return p.b2 * join(k, number(1.0), 2.0, k - 1.0);
        }
        let ka = if (4..10).contains(&month) { -(p.sunspots * 0.014 + p.hm_f2 * 0.008) + 6.705 } else {
            let ratio = p.hm_f2 / p.b2;
            ratio * ratio * 0.097 + p.nm_f2 * 0.153 - 7.77
        };
        let kb = join(ka, number(2.0), 1.0, ka - 2.0);
        let ha = join(number(8.0), kb, 1.0, kb - 8.0) * p.b2;
        let x = (ha - 150.0) * 0.01;
        ha / ((x * 0.041163 - 0.183981) * x + 1.424472)
    }

    fn modip_with_derivatives(&self, latitude: G, longitude: G) -> G {
        // not an angle
        if !(latitude.v.abs() < 10.0 && longitude.v.abs() < 10.0) { return number(f64::NAN); }
        let (columns, rows) = self.cells();
        let x = (latitude + FRAC_PI_2) / (PI / rows) + 1.0;
        if x.v < 1.0 { return number(-90.0); }
        if x.v >= rows + 1.0 { return number(90.0); }
        let mut y = (longitude + PI) / (TWO_PI / columns) + 1.0;
        while y.v < 1.0 { y = y + columns; }
        while y.v >= columns + 1.0 { y = y - columns; }
        let (i, j) = (x.v.floor(), y.v.floor());
        let (dx, dy, i, j) = (x - i, y - j, i as usize, j as usize);
        third_order(from_fn(|b| third_order(from_fn(|a| number(self.node(i + a - 1, j + b - 1))), dx)), dy)
    }

    /// See the method of this name for plain numbers; the points and the size of a step.
    fn sum_with_derivatives(&self, day: &Day, ray: &Ray, n: usize, from: G, to: G) -> (G, G) {
        let step = (to - from) / n as f64;
        let g = step * 0.5773502691896;
        let start = from + (step - g) * 0.5;
        let mut sum = G::ZERO;
        for i in 0..n {
            let s = start + step * i as f64;
            for s in [s, s + g] { sum = sum + self.density_with_derivatives(day, ray.at(s)); }
        }
        (sum, step)
    }

    fn galileo(&self, day: &Day, ray: &Ray) -> G {
        let tolerance = if ray.receiver < 1.0e6 { 0.001 } else { 0.01 };
        let integral = |n| { let (sum, step) = self.sum_with_derivatives(day, ray, n, ray.s1, ray.s2); step * sum * 0.5 };
        let mut n = 16;
        let (mut a, mut b) = (integral(8), integral(n));
        while (b.v - a.v).abs() > a.v.abs() * tolerance {
            n *= 2;
            // Orekit gives up here
            if n > 8 << 19 { return number(f64::NAN); }
            (a, b) = (b, integral(n));
        }
        (b + (b - a) / 15.0) * 1.0e-16
    }

    fn itu(&self, day: &Day, ray: &Ray) -> G {
        let at = |h: f64| (-(ray.perigee * ray.perigee) + (RE + h) * (RE + h)).sqrt();
        let piece = |eps, from, to| self.integrate_with_derivatives(day, ray, eps, from, to);
        let (low, high) = (ray.receiver < 1.0e6, ray.receiver < 2.0e6);
        match (ray.satellite <= 2.0e6, low, high) {
            (true, false, _) | (false, _, false) => piece(1.0e-3, ray.s1, ray.s2),
            (true, true, _) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), ray.s2),
            (false, false, true) => piece(1.0e-3, ray.s1, at(2.0e6)) + piece(1.0e-3, at(2.0e6), ray.s2),
            (false, true, true) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), at(2.0e6)) + piece(1.0e-2, at(2.0e6), ray.s2),
        }
    }

    fn integrate_with_derivatives(&self, day: &Day, ray: &Ray, eps: f64, from: G, to: G) -> G {
        let (mut a, mut b) = (number(f64::NAN), number(f64::NAN));
        let mut n = 8;
        while n <= 1024 {
            let (sum, step) = self.sum_with_derivatives(day, ray, n, from, to);
            (a, b) = (b, sum * 0.5 * step);
            if (a.v - b.v).abs() <= (a.v * eps).abs() { break; }
            n *= 2;
        }
        (b + (b - a) / 15.0) / 1.0e16
    }
}

fn third_order(z: [G; 4], x: G) -> G {
    if x.v < 5e-11 { return z[1]; }
    let d = x * 2.0 - 1.0;
    let [a0, a1, a2, a3] = third_order_terms(z);
    (((d * a3 + a2) * d + a1) * d + a0) * 0.0625
}

/// See the type of this name for plain numbers.
struct Ray {
    receiver: f64, satellite: f64,
    s1: G, s2: G, perigee: G,
    latitude: G, longitude: G,
    turn: Turn, azimuth: Turn,
}

impl Ray {
    fn new(receiver: &Geodetic, [latitude2, longitude2, altitude2]: [G; 3]) -> Self {
        const SMALL: f64 = 1.0e-10;
        let polar = |latitude: f64| (latitude.abs() - PI * 0.5).abs() < SMALL;
        let (r1, r2) = (number(receiver.altitude + RE), altitude2 + RE);
        let (latitude1, longitude1) = (number(receiver.latitude), number(receiver.longitude));
        let ((s_sat, c_sat), (s_rec, c_rec)) = (latitude2.sin_cos(), latitude1.sin_cos());
        let (sl, cl) = (longitude2 - longitude1).sin_cos();
        // angle at the centre of the Earth, then zenith angle at the receiver
        let cos_d = (s_rec * s_sat + c_rec * c_sat * cl).at_most(1.0);
        let (east, north) = (c_sat * sl, s_sat * c_rec - c_sat * s_rec * cl);
        let sin_d = (east * east + north * north).sqrt();
        let (u, v) = (r2 * sin_d, r2 * cos_d - r1);
        let inverse = (u * u + v * v).sqrt().inverse();
        let (sin_z, cos_z) = (u * inverse, v * inverse);
        let perigee = r1 * sin_z;
        let vertical = sin_z.v.abs() < SMALL;

        let (latitude, longitude) = if polar(receiver.latitude) {
            (Timed::copysign(u.atan2(v), receiver.latitude), longitude2 + PI)
        } else if vertical { (latitude1, longitude1) } else {
            let sin_az = sl * c_sat / sin_d;
            let cos_az = (s_sat - cos_d * s_rec) / (sin_d * c_rec);
            let s = s_rec * sin_z - c_rec * cos_z * cos_az;
            let c = (-(s * s) + 1.0).sqrt();
            let longitude = if c.v < SMALL { G::ZERO } else { (-sin_az * cos_z / c).atan2((sin_z - s_rec * s) / (c_rec * c)) + longitude1 };
            (s.atan2(c), longitude)
        };
        let turn @ (s, c) = latitude.sin_cos();
        let azimuth = if polar(latitude.v) || vertical { (G::ZERO, number(-1f64.copysign(latitude.v))) } else {
            let (sl, cl) = (longitude2 - longitude).sin_cos();
            let cos_psi = s * s_sat + c * c_sat * cl;
            let (s_psi, c_psi) = (-(cos_psi * cos_psi) + 1.0).sqrt().atan2(cos_psi).sin_cos();
            (c_sat * sl / s_psi, (s_sat - s * c_psi) / (c * s_psi))
        };
        let along = |r: G| (r * r - perigee * perigee).sqrt();
        Self { receiver: receiver.altitude, satellite: altitude2.v, s1: along(r1), s2: along(r2), perigee, latitude, longitude, turn, azimuth }
    }

    /// Latitude, longitude and altitude at some distance from the closest point.
    fn at(&self, s: G) -> [G; 3] {
        let height = (s * s + self.perigee * self.perigee).sqrt() - RE;
        // Orekit has another limit here than for plain numbers
        if self.perigee.v < 1.0e-3 { return geodetic::normalized([self.latitude, self.longitude, height]); }
        let tan = s / self.perigee;
        let cos = (tan * tan + 1.0).sqrt().inverse();
        let sin = tan * cos;
        let (sp, cp) = self.turn;
        let sin_latitude = sp * cos + cp * sin * self.azimuth.1;
        let latitude = sin_latitude.atan2((-(sin_latitude * sin_latitude) + 1.0).sqrt());
        geodetic::normalized([latitude, (sin * self.azimuth.0 * cp).atan2(cos - sp * sin_latitude) + self.longitude, height])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::{Epoch, Utc};

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let receiver = Geodetic { latitude: 0.7, longitude: 0.3, altitude: 200.0 };
        let satellite = [0.9, 0.6, 2.0e7];
        for model in [NeQuick(Version::Itu(150.0)), NeQuick(Version::Galileo([80.0, 1.5, 0.0]))] {
            let day = model.day(&utc, Epoch::J2000);
            let at = |[latitude, longitude, altitude]: [f64; 3]| model.content(&day, &receiver, &Geodetic { latitude, longitude, altitude });
            let content = model.content_with_derivatives(&day, &receiver, from_fn(|i| G { v: satellite[i], d: from_fn(|k| if k == i { 1.0 } else { 0.0 }) }));
            assert!((content.v / at(satellite) - 1.0).abs() < 1e-12);
            for (i, step) in [1e-5, 1e-5, 1e3].into_iter().enumerate() {
                let moved = |by: f64| { let mut s = satellite; s[i] += by; at(s) };
                let slope = (moved(step) - moved(-step)) / (2.0 * step);
                assert!((content.d[i] - slope).abs() < 1e-5 * slope.abs(), "{model:?}, {i}: {} for {slope}", content.d[i]);
            }
        }
    }
}
