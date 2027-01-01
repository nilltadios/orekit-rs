//! The same content with derivatives, rounded as Orekit does with numbers that carry them.
use super::{third_order_terms, Day, NeQuick, Terms, Version, BE_BOTTOM, HM_E, RE};
use crate::ellipsoid::field::FieldGeodetic;
use crate::errors::Error;
use crate::math::fast::{to_radians, TWO_PI};
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use crate::troposphere::at_most;
use std::array::from_fn;
use std::borrow::Cow;
use std::f64::consts::{FRAC_PI_2, PI};

fn clip_exp<T: Scalar>(x: T) -> T { if x.value() > 80.0 { T::from(5.5406E34) } else if x.value() < -80.0 { T::from(1.8049E-35) } else { x.exp() } }

/// Goes smoothly from `b` to `a` as `x` grows through 0.
fn join<T: Scalar>(a: T, b: T, steepness: f64, x: T) -> T {
    let e = clip_exp(T::from(steepness) * x);
    (a * e + b) / (e + 1.0)
}

/// Density at height `h` of an Epstein layer.
fn epstein<T: Scalar>(amplitude: T, peak: T, thickness: T, h: T) -> T {
    let e = clip_exp((h - peak) / thickness);
    let one = e + 1.0;
    amplitude * e / (one * one)
}

/// Sines and cosines of the first multiples of an angle.
fn multiples<T: Scalar>(angle: T) -> [(T, T); 8] {
    let first @ (s0, c0) = angle.sin_cos();
    let mut all = [first; 8];
    for i in 1..8 {
        let (s, c) = all[i - 1];
        all[i] = (T::combine([s0, c0], [c, s]), T::combine([c0, -s0], [c, s]));
    }
    all
}

/// Coefficients for a date and an ionization level. They have derivatives if the level has some.
struct Coefficients<'a, T> { level: T, sunspots: T, terms: Cow<'a, Terms>, varying: Option<Box<([T; 76], [T; 49])>> }

impl<'a, T: Scalar> Coefficients<'a, T> {
    fn new(day: &'a Day, level: T) -> Self {
        let sunspots = ((level - 63.7) * 1123.6 + 167273.0).sqrt() - 408.99;
        let high = sunspots * 0.01;
        let low = -high + 1.0;
        // a coefficient is a sum of these two with constant weights, so each derivative of it is that of theirs
        let part = |k: usize| Terms::new(day.month, &day.turns, low.nth(k), high.nth(k));
        let terms = match &day.fixed { Some(series) if series.level == level.value() => Cow::Borrowed(&series.terms), _ => Cow::Owned(part(0)) };
        let varying = (1..T::COUNT).any(|k| high.nth(k) != 0.0).then(|| {
            let mut all = Box::new((terms.f2.map(T::from), terms.m3.map(T::from)));
            for k in 1..T::COUNT {
                let slopes = part(k);
                for (c, &d) in all.0.iter_mut().zip(&slopes.f2) { c.set_nth(k, d); }
                for (c, &d) in all.1.iter_mut().zip(&slopes.m3) { c.set_nth(k, d); }
            }
            all
        });
        Self { level, sunspots, terms, varying }
    }

    /// The critical frequency of the F2 layer and the transmission factor.
    fn at(&self, sine: T, cosine: T, longitudes: &[(T, T); 8]) -> [T; 2] {
        const F2: [usize; 9] = [12, 12, 9, 5, 2, 1, 1, 1, 1];
        const M3: [usize; 7] = [7, 8, 6, 3, 2, 1, 1];
        match &self.varying {
            Some(all) => [spherical(&all.0, all.0[0], T::plus_product, &F2, sine, cosine, longitudes), spherical(&all.1, all.1[0], T::plus_product, &M3, sine, cosine, longitudes)],
            None => {
                let Terms { f2, m3 } = &*self.terms;
                [spherical(f2, f2[0].into(), T::plus_scaled, &F2, sine, cosine, longitudes), spherical(m3, m3[0].into(), T::plus_scaled, &M3, sine, cosine, longitudes)]
            }
        }
    }
}

/// See the function of this name for plain numbers. The sum starts with `first`, and `plus` adds the product of a number and a coefficient to it.
fn spherical<T: Scalar, K: Copy>(coefficients: &[K], first: T, plus: impl Fn(T, T, K) -> T, counts: &[usize], sine: T, cosine: T, longitudes: &[(T, T); 8]) -> T {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        // SAFETY: AVX2 support was just checked
        return unsafe { spherical_avx2(coefficients, first, plus, counts, sine, cosine, longitudes) };
    }
    spherical_impl(coefficients, first, plus, counts, sine, cosine, longitudes)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn spherical_avx2<T: Scalar, K: Copy>(coefficients: &[K], first: T, plus: impl Fn(T, T, K) -> T, counts: &[usize], sine: T, cosine: T, longitudes: &[(T, T); 8]) -> T {
    spherical_impl(coefficients, first, plus, counts, sine, cosine, longitudes)
}

#[inline(always)]
fn spherical_impl<T: Scalar, K: Copy>(coefficients: &[K], first: T, plus: impl Fn(T, T, K) -> T, counts: &[usize], sine: T, cosine: T, longitudes: &[(T, T); 8]) -> T {
    let mut powers = [T::ONE; 12];
    for i in 1..12 { powers[i] = sine.product(powers[i - 1]); }
    let mut sum = first;
    for i in 1..counts[0] { sum = plus(sum, powers[i], coefficients[i]); }
    let (mut c, mut next) = (cosine, counts[0]);
    for (&(sin, cos), &n) in longitudes.iter().zip(&counts[1..]) {
        let (cos, sin) = (c.product(cos), c.product(sin));
        for &m in &powers[..n] {
            sum = plus(sum, m.product(cos), coefficients[next]);
            sum = plus(sum, m.product(sin), coefficients[next + 1]);
            next += 2;
        }
        c = c.product(cosine);
    }
    sum
}

/// See the type of this name for plain numbers.
struct Profile<T> {
    sunspots: T, fo_f2: T, nm_f2: T, hm_f2: T, hm_f1: T,
    b2: T, b1_top: T, b1_bottom: T, be_top: T,
    amplitudes: [T; 3],
}

impl<T: Scalar> Profile<T> {
    fn new(day: &Day, coefficients: &Coefficients<T>, latitude: T, longitude: T, modip: T) -> Self {
        let fo_e = Self::fo_e(day, coefficients.level, latitude, longitude);
        let nm_e = fo_e * fo_e * 0.124;
        let turns = multiples(longitude);
        let (sine, cosine) = (Scalar::sin(modip.to_radians()), Scalar::cos(latitude));
        let [fo_f2, m] = coefficients.at(sine, cosine, &turns);
        let nm_f2 = fo_f2 * fo_f2 * 0.124;
        let hm_f2 = Self::hm_f2(fo_f2 / fo_e, fo_e, m);
        let fo_f1 = Self::fo_f1(fo_e, fo_f2);
        let nm_f1 = fo_f1 * fo_f1 * 0.124;
        let hm_f1 = (hm_f2 + T::from(HM_E)) * 0.5;
        let slope = clip_exp((fo_f2 * fo_f2).log() * 0.857 + m.log() * 2.02 - 3.467) * 0.01;
        let b1_bottom = (hm_f1 - T::from(HM_E)) * 0.5;
        let mut p = Self {
            sunspots: coefficients.sunspots, fo_f2, nm_f2, hm_f2, hm_f1, b2: nm_f2 / slope * 0.385, b1_top: (hm_f2 - hm_f1) * 0.3, b1_bottom,
            be_top: b1_bottom.at_least(7.0), amplitudes: [T::ZERO; 3],
        };
        p.amplitudes = p.layer_amplitudes(nm_e, nm_f1, fo_f1);
        p
    }

    fn fo_e(day: &Day, level: T, latitude: T, longitude: T) -> T {
        let local = longitude / to_radians(15.0) + day.hours;
        let ((sl, cl), (sd, cd)) = (latitude.sin_cos(), day.declination);
        let c = sl * sd + cl * cd * Scalar::cos((-local + 12.0) * (PI / 12.0));
        let zenith = (-(c * c) + 1.0).sqrt().atan2(c).to_degrees();
        let effective = join(-(clip_exp(-(zenith * 0.2) + 20.0) * 0.24) + 90.0, zenith, 12.0, zenith - 86.23292796211615).to_radians();
        let e = clip_exp(latitude.to_degrees() * 0.3);
        let k = -((e - 1.0) / (e + 1.0) * day.season() * 0.019) + 1.112;
        (k * k * level.sqrt() * Scalar::cos(effective).pow(0.6) + 0.49).sqrt()
    }

    fn hm_f2(ratio: T, fo_e: T, m: T) -> T {
        let ratio = join(ratio, T::from(1.75), 20.0, ratio - 1.75);
        let mut delta = T::from(-0.012);
        if fo_e.value() >= 1e-30 { delta = delta + ((ratio - 1.215) / 0.253).inverse(); }
        let m2 = m.square();
        m * 1490.0 * ((m2 * 0.0196 + 1.0) / (m2 * 1.2967 - 1.0)).sqrt() / (m + delta) - 176.0
    }

    fn fo_f1(fo_e: T, fo_f2: T) -> T {
        let a = join(fo_e * 1.4, T::ZERO, 1000.0, fo_e - 2.0);
        let b = join(T::ZERO, a, 1000.0, fo_e - a);
        join(b, b * 0.85, 60.0, fo_f2 * 0.85 - b)
    }

    fn layer_amplitudes(&self, nm_e: T, nm_f1: T, fo_f1: T) -> [T; 3] {
        let f2 = self.nm_f2 * 4.0;
        let hm_e = T::from(HM_E);
        let f2_at_e = epstein(f2, self.hm_f2, self.b2, hm_e);
        if fo_f1.value() < 0.5 { return [f2, T::ZERO, (nm_e - f2_at_e) * 4.0]; }
        let without_f2 = nm_f1 - epstein(f2, self.hm_f2, self.b2, self.hm_f1);
        let (mut f1, mut e) = (T::ZERO, nm_e * 4.0);
        for _ in 0..5 {
            f1 = (without_f2 - epstein(e, hm_e, self.be_top, self.hm_f1)) * 4.0;
            f1 = join(f1, nm_f1 * 0.8, 1.0, f1 - nm_f1 * 0.8);
            e = (nm_e - epstein(f1, self.hm_f1, self.b1_bottom, hm_e) - f2_at_e) * 4.0;
        }
        [f2, f1, join(e, T::from(0.05), 60.0, e - 0.005)]
    }

    fn thickness(&self, h: f64) -> [T; 3] {
        [self.b2, if h > self.hm_f1.value() { self.b1_top } else { self.b1_bottom }, if h > HM_E { self.be_top } else { T::from(BE_BOTTOM) }]
    }
}

impl NeQuick {
    /// Electron content (TECU) between two points; an error where Orekit gives up.
    pub fn field_content<T: Scalar>(&self, day: &Day, receiver: &FieldGeodetic<T>, satellite: &FieldGeodetic<T>) -> Result<T, Error> {
        let ray = Ray::new(receiver, satellite);
        let content = match self.0 { Version::Galileo(_) => self.field_galileo(day, &ray)?, Version::Itu(_) => self.field_itu(day, &ray) };
        if content.value().is_nan() { Err(self.fault(false)) } else { Ok(content) }
    }

    /// Electron density (per m3) at an ionization level, a latitude, a longitude and an altitude, which are taken as they are: for Galileo the effective level, for ITU the solar flux. An error if
    /// one of the angles is no number.
    pub fn field_density_at_level<T: Scalar>(&self, day: &Day, level: T, p: [T; 3]) -> Result<T, Error> {
        let modip = self.field_modip(p[0], p[1]);
        if modip.value().is_nan() { Err(self.fault(false)) } else { Ok(self.density_from(day, &Coefficients::new(day, level), p, modip)) }
    }

    fn field_density<T: Scalar>(&self, day: &Day, p: [T; 3]) -> T {
        let modip = self.field_modip(p[0], p[1]);
        let level = match self.0 {
            Version::Itu(flux) => T::from(flux),
            Version::Galileo([0.0, 0.0, 0.0]) => T::from(63.7),
            Version::Galileo([a, b, c]) => at_most(((modip * c + b) * modip + a).at_least(0.0), 400.0),
        };
        self.density_from(day, &Coefficients::new(day, level), p, modip)
    }

    fn density_from<T: Scalar>(&self, day: &Day, coefficients: &Coefficients<T>, [latitude, longitude, altitude]: [T; 3], modip: T) -> T {
        let profile = Profile::new(day, coefficients, latitude, longitude, modip);
        let h = altitude / 1000.0;
        if h.value() <= profile.hm_f2.value() { self.field_bottom(h, &profile) } else { self.field_top(h, day.month, &profile) }
    }

    fn field_bottom<T: Scalar>(&self, h: T, p: &Profile<T>) -> T {
        let thickness = p.thickness(h.value());
        let galileo = matches!(self.0, Version::Galileo(_));
        let clipped = if galileo { h.at_least(100.0) } else { h };
        let fade = clip_exp((Real::abs(clipped - p.hm_f2) + 1.0).inverse() * 10.0);
        let peaks = [p.hm_f2, p.hm_f1, T::from(HM_E)];
        let (mut s, mut ds) = ([T::ZERO; 3], [T::ZERO; 3]);
        for i in 0..3 {
            let mut x = (clipped - peaks[i]) / thickness[i];
            if i > 0 { x = x * fade; }
            if !galileo && h.value() < 90.0 { x = x * (-h + (5.0 + 90.0)) / 5.0; }
            if x.value().abs() > 25.0 { continue; }
            let e = clip_exp(x);
            let one = e + 1.0;
            s[i] = p.amplitudes[i] * (e / (one * one));
            ds[i] = thickness[i].inverse() * ((-e + 1.0) / one);
        }
        let sum = s[0] + s[1] + s[2];
        if !galileo || h.value() >= 100.0 { return sum * 1.0e11; }
        let bc = -(T::combine3(s, ds) / sum * 10.0) + 1.0;
        let z = (h - 100.0) * 0.1;
        sum * clip_exp(-(bc * z + clip_exp(-z)) + 1.0) * 1.0e11
    }

    fn field_top<T: Scalar>(&self, h: T, month: usize, p: &Profile<T>) -> T {
        let dh = h - p.hm_f2;
        let h0 = self.field_topside(month, p);
        let e = clip_exp(dh / (h0 * (dh * 100.0 * 0.125 / (h0 * 100.0 + dh * 0.125) + 1.0)));
        let peak = p.nm_f2 * 4.0;
        if e.value() > 1.0e11 { return peak / e * 1.0e11; }
        let one = e + 1.0;
        peak * e / (one * one) * 1.0e11
    }

    /// Thickness of the layer above the F2 peak.
    fn field_topside<T: Scalar>(&self, month: usize, p: &Profile<T>) -> T {
        if let Version::Itu(_) = self.0 {
            let k = p.fo_f2 * -0.0538 - p.hm_f2 * 0.00664 + p.hm_f2 * 0.113 / p.b2 + p.sunspots * 0.00257 + 3.22;
            return p.b2 * join(k, T::from(1.0), 2.0, k - 1.0);
        }
        let ka = if (4..10).contains(&month) { -(p.sunspots * 0.014 + p.hm_f2 * 0.008) + 6.705 } else {
            let ratio = p.hm_f2 / p.b2;
            ratio * ratio * 0.097 + p.nm_f2 * 0.153 - 7.77
        };
        let kb = join(ka, T::from(2.0), 1.0, ka - 2.0);
        let ha = join(T::from(8.0), kb, 1.0, kb - 8.0) * p.b2;
        let x = (ha - 150.0) * 0.01;
        ha / ((x * 0.041163 - 0.183981) * x + 1.424472)
    }

    pub(super) fn field_modip<T: Scalar>(&self, latitude: T, longitude: T) -> T {
        let (columns, rows) = self.cells();
        let x = (latitude + FRAC_PI_2) / (PI / rows) + 1.0;
        // at the poles Orekit does not look at the longitude
        if x.value() < 1.0 { return T::from(-90.0); }
        if x.value() >= rows + 1.0 { return T::from(90.0); }
        let mut y = (longitude + PI) / (TWO_PI / columns) + 1.0;
        if x.value().is_nan() || !(y.value().abs() < 1.0e5) { return T::from(f64::NAN); }
        while y.value() < 1.0 { y = y + columns; }
        while y.value() >= columns + 1.0 { y = y - columns; }
        let (i, j) = (x.value().floor(), y.value().floor());
        let (dx, dy, i, j) = (x - i, y - j, i as usize, j as usize);
        third_order(from_fn(|b| third_order(from_fn(|a| T::from(self.node(i + a - 1, j + b - 1))), dx)), dy)
    }

    /// See the method of this name for plain numbers; the points and the size of a step.
    fn field_sum<T: Scalar>(&self, day: &Day, ray: &Ray<T>, n: usize, from: T, to: T) -> (T, T) {
        let step = (to - from) / n as f64;
        let g = step * 0.5773502691896;
        let start = from + (step - g) * 0.5;
        let mut sum = T::ZERO;
        for i in 0..n {
            let s = start + step * i as f64;
            for s in [s, s + g] { sum = sum + self.field_density(day, ray.at(s)); }
        }
        (sum, step)
    }

    fn field_galileo<T: Scalar>(&self, day: &Day, ray: &Ray<T>) -> Result<T, Error> {
        let tolerance = if ray.receiver < 1.0e6 { 0.001 } else { 0.01 };
        let integral = |n| { let (sum, step) = self.field_sum(day, ray, n, ray.s1, ray.s2); step * sum * 0.5 };
        let mut n = 16;
        let (mut a, mut b) = (integral(8), integral(n));
        while (b.value() - a.value()).abs() > a.value().abs() * tolerance {
            n *= 2;
            if n > 8 << 19 { return Err(self.fault(true)); }
            (a, b) = (b, integral(n));
        }
        Ok((b + (b - a) / 15.0) * 1.0e-16)
    }

    fn field_itu<T: Scalar>(&self, day: &Day, ray: &Ray<T>) -> T {
        let at = |h: f64| (-(ray.perigee * ray.perigee) + (RE + h) * (RE + h)).sqrt();
        let piece = |eps, from, to| self.field_integrate(day, ray, eps, from, to);
        let (low, high) = (ray.receiver < 1.0e6, ray.receiver < 2.0e6);
        match (ray.satellite <= 2.0e6, low, high) {
            (true, false, _) | (false, _, false) => piece(1.0e-3, ray.s1, ray.s2),
            (true, true, _) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), ray.s2),
            (false, false, true) => piece(1.0e-3, ray.s1, at(2.0e6)) + piece(1.0e-3, at(2.0e6), ray.s2),
            (false, true, true) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), at(2.0e6)) + piece(1.0e-2, at(2.0e6), ray.s2),
        }
    }

    fn field_integrate<T: Scalar>(&self, day: &Day, ray: &Ray<T>, eps: f64, from: T, to: T) -> T {
        let (mut a, mut b) = (T::from(f64::NAN), T::from(f64::NAN));
        let mut n = 8;
        while n <= 1024 {
            let (sum, step) = self.field_sum(day, ray, n, from, to);
            (a, b) = (b, sum * 0.5 * step);
            if (a.value() - b.value()).abs() <= (a.value() * eps).abs() { break; }
            n *= 2;
        }
        (b + (b - a) / 15.0) / 1.0e16
    }
}

fn third_order<T: Scalar>(z: [T; 4], x: T) -> T {
    if x.value() < 5e-11 { return z[1]; }
    let d = x * 2.0 - 1.0;
    let [a0, a1, a2, a3] = third_order_terms(z);
    (((d * a3 + a2) * d + a1) * d + a0) * 0.0625
}

fn point<T: Scalar>(latitude: T, longitude: T, altitude: T) -> [T; 3] {
    let p = FieldGeodetic::normalized(latitude, longitude, altitude);
    [p.latitude, p.longitude, p.altitude]
}

/// See the type of this name for plain numbers.
struct Ray<T> {
    receiver: f64, satellite: f64,
    s1: T, s2: T, perigee: T,
    latitude: T, longitude: T,
    turn: (T, T), azimuth: (T, T),
}

impl<T: Scalar> Ray<T> {
    fn new(receiver: &FieldGeodetic<T>, satellite: &FieldGeodetic<T>) -> Self {
        const SMALL: f64 = 1.0e-10;
        let polar = |latitude: T| (latitude.value().abs() - PI * 0.5).abs() < SMALL;
        let (r1, r2) = (receiver.altitude + RE, satellite.altitude + RE);
        let (latitude1, longitude1, latitude2, longitude2) = (receiver.latitude, receiver.longitude, satellite.latitude, satellite.longitude);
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
        let vertical = sin_z.value().abs() < SMALL;

        let (latitude, longitude) = if polar(latitude1) {
            (Real::copysign(u.atan2(v), latitude1), longitude2 + T::from(PI))
        } else if vertical { (latitude1, longitude1) } else {
            let sin_az = sl * c_sat / sin_d;
            let cos_az = (s_sat - cos_d * s_rec) / (sin_d * c_rec);
            let s = s_rec * sin_z - c_rec * cos_z * cos_az;
            let c = (-(s * s) + 1.0).sqrt();
            let longitude = if c.value() < SMALL { T::ZERO } else { (-sin_az * cos_z / c).atan2((sin_z - s_rec * s) / (c_rec * c)) + longitude1 };
            (s.atan2(c), longitude)
        };
        let turn @ (s, c) = latitude.sin_cos();
        let azimuth = if polar(latitude) || vertical { (T::ZERO, -Real::copysign(T::ONE, latitude)) } else {
            let (sl, cl) = (longitude2 - longitude).sin_cos();
            let cos_psi = s * s_sat + c * c_sat * cl;
            let (s_psi, c_psi) = (-(cos_psi * cos_psi) + 1.0).sqrt().atan2(cos_psi).sin_cos();
            (c_sat * sl / s_psi, (s_sat - s * c_psi) / (c * s_psi))
        };
        let along = |r: T| (r * r - perigee * perigee).sqrt();
        Self { receiver: receiver.altitude.value(), satellite: satellite.altitude.value(), s1: along(r1), s2: along(r2), perigee, latitude, longitude, turn, azimuth }
    }

    /// Latitude, longitude and altitude at some distance from the closest point.
    fn at(&self, s: T) -> [T; 3] {
        let height = (s * s + self.perigee * self.perigee).sqrt() - RE;
        // Orekit has another limit here than for plain numbers
        if self.perigee.value() < 1.0e-3 { return point(self.latitude, self.longitude, height); }
        let tan = s / self.perigee;
        let cos = (tan * tan + 1.0).sqrt().inverse();
        let sin = tan * cos;
        let (sp, cp) = self.turn;
        let sin_latitude = sp * cos + cp * sin * self.azimuth.1;
        let latitude = sin_latitude.atan2((-(sin_latitude * sin_latitude) + 1.0).sqrt());
        point(latitude, (sin * self.azimuth.0 * cp).atan2(cos - sp * sin_latitude) + self.longitude, height)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ellipsoid::Geodetic;
    use crate::math::gradient::Gradient;
    use crate::time::{Epoch, Utc};

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let receiver = Geodetic { latitude: 0.7, longitude: 0.3, altitude: 200.0 };
        let satellite = [0.9, 0.6, 2.0e7];
        for model in [NeQuick(Version::Itu(150.0)), NeQuick(Version::Galileo([80.0, 1.5, 0.0]))] {
            let day = model.day(&utc, Epoch::J2000);
            let at = |[latitude, longitude, altitude]: [f64; 3]| model.content(&day, &receiver, &Geodetic { latitude, longitude, altitude });
            let content = model.field_content(&day, &FieldGeodetic::fixed(&receiver), &FieldGeodetic { latitude: Gradient::<3>::variable(0, satellite[0]), longitude: Gradient::variable(1, satellite[1]), altitude: Gradient::variable(2, satellite[2]) }).unwrap();
            assert!((content.v / at(satellite) - 1.0).abs() < 1e-12);
            for (i, step) in [1e-5, 1e-5, 1e3].into_iter().enumerate() {
                let moved = |by: f64| { let mut s = satellite; s[i] += by; at(s) };
                let slope = (moved(step) - moved(-step)) / (2.0 * step);
                assert!((content.d[i] - slope).abs() < 1e-5 * slope.abs(), "{model:?}, {i}: {} for {slope}", content.d[i]);
            }
        }
    }
}
