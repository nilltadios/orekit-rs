//! The same delays with derivatives, rounded as Orekit does with numbers that carry them.
use super::ionex::{File, TURN};
use super::vtec::{RADIUS, SIZE};
use super::{slant, Interpolation, Ionex, Klobuchar, Path, ToEarth};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::dual::Timed;
use crate::geodetic;
use crate::gnss::rtcm::{Ionosphere, Layer};
use crate::lof::Number;
use crate::math::fast::{powi, sin_cos, TWO_PI};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::{apply, revert};
use crate::math::Vector3;
use crate::time::Epoch;
use crate::troposphere::legendre_with_derivatives;
use std::f64::consts::{FRAC_PI_2, PI};

pub(crate) type G = Gradient<6>;
type V = Triple<G>;

fn number(v: f64) -> G { <G as Real>::constant(v) }

fn normalize_angle(a: G, center: f64) -> G { G { v: crate::math::fast::normalize_angle(a.v, center), ..a } }

/// What tells how large the delays are.
#[derive(Clone, Copy, Debug)]
pub enum Source<'a> {
    Klobuchar(Klobuchar),
    /// The same content (TECU) at all zeniths, in a layer at some height (m).
    Layer { height: f64, content: f64 },
    Maps(&'a Ionex, Interpolation),
    /// The SSR message 201 of the IGS.
    Message(&'a Ionosphere),
}

/// See [`slant`].
fn slant_with_derivatives(elevation: G, radius: f64, height: f64) -> G {
    let k = (number(PI * 0.5) - elevation).abs().sin_cos().0 * (radius / (radius + height));
    (-(k * k) + G::ONE).sqrt().inverse()
}

/// Radius (m) of the sphere below a [`Source::Layer`].
const LAYER: f64 = 6371e3;

/// From the azimuth's tangent to an angle from 0 to a whole turn.
fn azimuth(p: V) -> G {
    let a = p.0[0].atan2(p.0[1]);
    if a.v < 0.0 { a + number(TWO_PI) } else { a }
}

impl Source<'_> {
    /// Delay (m) of a signal of some frequency (Hz) between two points on or above the Earth. None outside the dates of maps, or if there is no lowest point on the way.
    pub fn delay(&self, earth: &Ellipsoid, date: Epoch, ends: [Vector3; 2], frequency: f64) -> Option<f64> {
        let base = earth.lowest_between(ends[0], ends[1])?;
        let to_earth = ToEarth::new(earth, &base);
        let back = to_earth.0.inverse();
        let path = Path { base, ends: ends.map(|p| back.local(p)) };
        let delay = match self {
            Self::Klobuchar(k) => k.path_delay(date, &path, frequency),
            &Self::Layer { height, content } => path.delay(|_, elevation| 40.3e16 / (frequency * frequency) * (content * slant(elevation, LAYER, height))),
            Self::Maps(maps, how) => maps.path_delay(earth, &to_earth, *how, date, &path, frequency),
            Self::Message(m) => m.path_delay(&path, frequency),
        };
        (!delay.is_nan()).then_some(delay)
    }

    /// The same with its derivatives, and that with respect to the content of a layer. The second end stays where it is.
    pub(crate) fn delay_with_derivatives(&self, earth: &Ellipsoid, date: Epoch, moving: V, fixed: Vector3, frequency: f64) -> Option<(G, f64)> {
        let [x, y, z] = moving.0.map(|c| c.v);
        let base = earth.lowest_between(Vector3::new(x, y, z), fixed)?;
        let to_earth = ToEarth::new(earth, &base);
        let q = [to_earth.0.rotation.q0, to_earth.0.rotation.q1, to_earth.0.rotation.q2, to_earth.0.rotation.q3].map(number);
        let shift = apply(q, V::from(to_earth.0.offset).0).map(|c| -c);
        let ends = [moving, fixed.into()].map(|p| Triple(apply(revert(q), (Triple(shift) + p).0)));
        let path = Path { base, ends: ends.map(|p| { let [x, y, z] = p.0.map(|c| c.v); Vector3::new(x, y, z) }) };
        // Orekit brings the coordinates to the usual ranges once more here
        let point = Geodetic::normalized(base.latitude, base.longitude, base.altitude);
        let mut sum = (G::ZERO, 0.0);
        for (p, passes) in ends.into_iter().zip(path.passes()) {
            if !passes { continue; }
            let sine = p.0[2] / p.norm();
            let elevation = Real::asin(sine);
            let (delay, by_content) = match self {
                Self::Klobuchar(k) => (k.with_derivatives(date, &point, azimuth(p), elevation, frequency), 0.0),
                &Self::Layer { height, content } => {
                    let (ratio, k) = (slant_with_derivatives(elevation, LAYER, height), 40.3e16 / (frequency * frequency));
                    // at the zenith, Orekit has no derivatives at all
                    (ratio * content * k, ratio.v * k + 0.0 / (1.0 - sine.v * sine.v).sqrt())
                }
                Self::Maps(maps, how) => {
                    let sight = Triple(apply(q, (V::from(to_earth.0.offset) + p).0)) - to_earth.position(Vector3::ZERO).into();
                    (maps.with_derivatives(earth, &to_earth, *how, date, sight.normalize(), elevation, frequency)?, 0.0)
                }
                Self::Message(m) => (m.with_derivatives(azimuth(p), elevation, &point, frequency), 0.0),
            };
            sum = (sum.0 + delay, sum.1 + by_content);
        }
        (!sum.0.v.is_nan()).then_some(sum)
    }
}

impl Klobuchar {
    /// See [`Self::delay`].
    fn with_derivatives(&self, date: Epoch, point: &Geodetic, azimuth: G, elevation: G, frequency: f64) -> G {
        const PER_SEMICIRCLE: f64 = 1.0 / PI;
        let (s, c) = azimuth.sin_cos();
        let angle = elevation / number(PI);
        let psi = ((angle + number(0.11)) / 0.0137).inverse() - number(0.022);
        let latitude = (number(point.latitude * PER_SEMICIRCLE) + psi * c).at_least(-0.416).at_most(0.416);
        let longitude = number(point.longitude * PER_SEMICIRCLE) + psi * s / (latitude * PI).sin_cos().1;
        let magnetic = latitude + ((longitude - number(1.617)) * PI).sin_cos().1 * 0.064;
        let polynomial = |k: &[f64; 4]| magnetic * (magnetic * (magnetic * k[3] + number(k[2])) + number(k[1])) + number(k[0]);

        let t = longitude * 43200.0 + number(Self::time_of_week(date));
        let local = t - number((t.v / 86400.0).floor() * 86400.0);

        let slant = (-angle + number(0.53)).powi(3) * 16.0 + G::ONE;
        let period = polynomial(&self.beta).at_least(72000.0);
        let x = (local - number(50400.0)) * (PI * 2.0) / period;
        let mut seconds = slant * (5.0 * 1e-9);
        if x.v.abs() < 1.570 { seconds = seconds + slant * (polynomial(&self.alpha).at_least(0.0) * (G::ONE - x.powi(2) * 0.5 + x.powi(4) / 24.0)); }
        seconds * 299792458.0 * powi(1575.42e6 / frequency, 2)
    }
}

impl Ionosphere {
    fn with_derivatives(&self, azimuth: G, elevation: G, point: &Geodetic, frequency: f64) -> G {
        let content = self.layers.iter().fold(G::ZERO, |sum, layer| sum + layer.with_derivatives(self.header.time, elevation, azimuth, point));
        content * 40.3e16 / (frequency * frequency)
    }
}

impl Layer {
    /// See [`Self::slant`].
    fn with_derivatives(&self, time: f64, elevation: G, azimuth: G, point: &Geodetic) -> G {
        if self.degree.max(self.order) >= SIZE { return number(f64::NAN); }
        let ratio = (point.altitude + RADIUS) / (RADIUS + self.height);
        let psi = number(PI * 0.5) - elevation - Real::asin(elevation.sin_cos().1 * ratio);
        let ((sa, ca), (sl, cl), (sp, cp)) = (azimuth.sin_cos(), sin_cos(point.latitude), psi.sin_cos());
        let latitude = Real::asin(cp * sl + sp * cl * ca);
        let east = Real::asin(sp * sa / latitude.sin_cos().1);
        let longitude = if self.beyond_pole(psi.v, ca.v, point.latitude) { number(point.longitude + PI) - east } else { number(point.longitude) + east };
        let in_day = time - (time / 86400.0).floor() * 86400.0;
        let from_sun = normalize_angle(longitude + number(PI * (in_day - 50400.0) / 43200.0), PI);

        let p = legendre_with_derivatives::<SIZE, 6>(latitude.sin_cos().0);
        let turns: [_; SIZE] = std::array::from_fn(|m| if m <= self.order { (from_sun * m as f64).sin_cos() } else { (G::ZERO, G::ZERO) });
        let mut content = G::ZERO;
        for n in 0..=self.degree {
            for m in 0..=n.min(self.order) { content = content + (p[n][m] * turns[m].1 * self.cos[n][m] + p[n][m] * turns[m].0 * self.sin[n][m]); }
        }
        content.at_least(0.0) / (elevation + psi).sin_cos().0
    }
}

impl Ionex {
    #[allow(clippy::too_many_arguments)]
    fn with_derivatives(&self, earth: &Ellipsoid, to_earth: &ToEarth, how: Interpolation, date: Epoch, sight: V, elevation: G, frequency: f64) -> Option<G> {
        let (file, before) = self.find(date)?;
        let Some(p) = at_altitude(earth, to_earth.position(Vector3::ZERO), sight, file.height) else { return Some(G::ZERO) };
        let content = file.with_derivatives(before, how, date, Real::asin(p.0[2] / p.norm()), p.0[1].atan2(p.0[0]));
        let content = if file.slanted { content } else { content * slant_with_derivatives(elevation, file.radius, file.height) };
        Some(content * (40.3e16 / (frequency * frequency)))
    }
}

/// See the function of this name for plain numbers.
fn at_altitude(earth: &Ellipsoid, from: Vector3, sight: V, altitude: f64) -> Option<V> {
    let from = V::from(from);
    let along = V::combine([G::ONE, number(1.0e6)], [from, sight]) - from;
    let norm2 = along.norm_sq();
    let direction = along.scale(norm2.sqrt().inverse());
    let closest = V::combine([G::ONE, -from.dot(along) / norm2], [from, along]);
    let radius = altitude + earth.radius;
    let square = number(radius * radius) - closest.norm_sq();
    if square.v < 0.0 { return None; }
    let mut k = Real::copysign(square.sqrt(), (from - closest).dot(direction));
    for _ in 0..100 {
        let p = V::combine([G::ONE, k], [closest, direction]);
        let [latitude, longitude, height] = geodetic::coordinates(earth, p.0);
        let missing = number(altitude) - height;
        if missing.v.abs() <= 1.0e-6 { return Some(p); }
        let ((sp, cp), (sl, cl)) = (latitude.sin_cos(), longitude.sin_cos());
        k = k + missing / Triple([cl * cp, sl * cp, sp]).dot(direction);
    }
    None
}

impl File {
    fn with_derivatives(&self, before: usize, how: Interpolation, date: Epoch, latitude: G, longitude: G) -> G {
        // of a point on a sphere, so never beyond a pole
        let (latitude, longitude) = (normalize_angle(latitude, FRAC_PI_2), normalize_angle(longitude, 0.0));
        let maps = [&self.maps[before], &self.maps[before + 1]];
        let dt = maps.map(|m| date.since(m.date));
        let at = |i: usize, longitude: G| self.interpolate_with_derivatives(&maps[i].content, latitude, longitude);
        let linear = |c: [G; 2]| (c[1] * dt[0] - c[0] * dt[1]) / number(dt[0] - dt[1]);
        match how {
            Interpolation::Nearest => at(if dt[0].abs() <= dt[1].abs() { 0 } else { 1 }, longitude),
            Interpolation::Linear => linear([at(0, longitude), at(1, longitude)]),
            Interpolation::Rotated => linear([0, 1].map(|i| at(i, normalize_angle(number(dt[i] * TURN) + longitude, 0.0)))),
        }
    }

    fn interpolate_with_derivatives(&self, content: &[f64], x: G, y: G) -> G {
        let ([x0, x1, y0, y1], [z00, z01, z10, z11]) = self.around(content, x.v, y.v);
        let (dx0, dx1, dy0, dy1) = (x - number(x0), x - number(x1), y - number(y0), y - number(y1));
        ((dy0 * z11 - dy1 * z10) * dx0 - (dy0 * z01 - dy1 * z00) * dx1) / ((x1 - x0) * (y1 - y0))
    }
}
