//! The same delays with derivatives, rounded as Orekit does with numbers that carry them.
use super::ionex::{File, Map, TURN};
use super::vtec::{RADIUS, SIZE};
use super::{larger, slant, Interpolation, Ionex, Klobuchar, NeQuick, Path, ToEarth};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::Error;
use crate::frames::{Chain, FieldStaticTransform};
use crate::gnss::rtcm::{Ionosphere, Layer};
use crate::math::fast::TWO_PI;
use crate::math::field_line::FieldLine;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::orbits::field::normalize_angle;
use crate::time::{Epoch, FieldEpoch, Utc};
use crate::troposphere::field_legendre;
use std::array::from_fn;
use std::f64::consts::PI;

/// What tells how large the delays are. The content of a layer may have derivatives itself.
#[derive(Clone, Copy, Debug)]
pub enum Source<'a, T = f64> {
    Klobuchar(Klobuchar),
    /// The same content (TECU) at all zeniths, in a layer at some height (m).
    Layer { height: f64, content: T },
    Maps(&'a Ionex, Interpolation),
    /// The SSR message 201 of the IGS.
    Message(&'a Ionosphere),
    NeQuick(NeQuick, &'a Utc),
}

/// Ratio of the content along a line of sight to that at zenith, for a layer at some height (m) above a sphere.
pub fn field_slant<T: Scalar>(elevation: T, radius: f64, height: f64) -> T {
    let k = Scalar::sin(Real::abs(T::from(PI) * 0.5 - elevation)) * (radius / (radius + height));
    (-(k * k) + 1.0).sqrt().inverse()
}

/// Radius (m) of the sphere below a [`Source::Layer`].
pub(crate) const LAYER: f64 = 6371e3;

/// From the azimuth's tangent to an angle from 0 to a whole turn.
pub(crate) fn azimuth<T: Scalar>(p: Triple<T>) -> T {
    let a = p.0[0].atan2(p.0[1]);
    if a.value() < 0.0 { a + TWO_PI } else { a }
}

impl<'a> Source<'a> {
    /// The same source for numbers with derivatives, where the content of a layer becomes such a number.
    pub fn with<T: Scalar>(&self, number: impl FnOnce(f64) -> T) -> Source<'a, T> {
        match *self {
            Self::Klobuchar(k) => Source::Klobuchar(k),
            Self::Layer { height, content } => Source::Layer { height, content: number(content) },
            Self::Maps(maps, how) => Source::Maps(maps, how),
            Self::Message(m) => Source::Message(m),
            Self::NeQuick(m, utc) => Source::NeQuick(m, utc),
        }
    }

    /// Delay (m) of a signal of some frequency (Hz) between two points on or above the Earth. An error outside the dates of maps, if there is no lowest point on the way, or where NeQuick gives up.
    pub fn delay(&self, earth: &Ellipsoid, date: Epoch, ends: [Vector3; 2], frequency: f64) -> Result<f64, Error> {
        let base = earth.lowest_between(ends[0], ends[1])?;
        let to_earth = ToEarth::new(earth, &base);
        // there and back, as Orekit has it
        let back = to_earth.0.inverse();
        let path = Path { base, ends: ends.map(|p| back.local(p)) };
        Ok(match self {
            Self::Klobuchar(k) => k.path_delay(date, &path, frequency),
            &Self::Layer { height, content } => path.delay(|_, elevation| 40.3e16 / (frequency * frequency) * (content * slant(elevation, LAYER, height))),
            Self::Maps(maps, how) => maps.path_delay(earth, &to_earth, *how, date, &path, frequency)?,
            Self::Message(m) => m.path_delay(&path, frequency),
            Self::NeQuick(m, utc) => {
                let delay = m.path_delay(earth, &to_earth, &m.day(utc, date), &path, frequency);
                if delay.is_nan() { return Err(m.fault(ends.iter().all(|p| p.norm().is_finite()))); }
                delay
            }
        })
    }

    /// The same with its derivatives, and that with respect to the content of a layer. The second end stays where it is.
    pub(crate) fn delay_with_derivatives(&self, earth: &Ellipsoid, date: Epoch, moving: Triple<Gradient<6>>, fixed: Vector3, frequency: f64) -> Result<(Gradient<6>, f64), Error> {
        if let Self::Layer { .. } = self {
            let wider = Triple(moving.0.map(|c| Gradient { v: c.v, d: from_fn(|i| if i < 6 { c.d[i] } else { 0.0 }) }));
            let Gradient { v, d } = self.with(|content| Gradient::<7>::variable(6, content)).field_delay(earth, &date.into(), wider, fixed, frequency)?;
            return Ok((Gradient { v, d: from_fn(|i| d[i]) }, d[6]));
        }
        self.with(Gradient::constant).field_delay(earth, &date.into(), moving, fixed, frequency).map(|delay| (delay, 0.0))
    }
}

impl<T: Scalar> Source<'_, T> {
    /// Delay (m) of a signal of some frequency (Hz) between two points on or above the Earth, given in its frame. The second one has no derivatives, as in Orekit. An error outside the
    /// dates of maps, if there is no lowest point on the way, or where NeQuick gives up.
    pub fn field_delay(&self, earth: &Ellipsoid, date: &FieldEpoch<T>, moving: Triple<T>, fixed: Vector3, frequency: f64) -> Result<T, Error> {
        let base = earth.lowest_between(moving.plain(), fixed)?;
        let back = to_earth(earth, &base, date)?.inverse();
        self.field_path_delay(earth, date, &base, [back.position(moving), back.position_fixed(fixed)], frequency)
    }

    /// The same for the two ends as seen from the base of the signal, which has no derivatives (see [`Path`]).
    pub fn field_path_delay(&self, earth: &Ellipsoid, date: &FieldEpoch<T>, base: &Geodetic, ends: [Triple<T>; 2], frequency: f64) -> Result<T, Error> {
        let turn = to_earth(earth, base, date)?;
        // Orekit brings the coordinates to the usual ranges once more here
        let point = FieldGeodetic::fixed(base);
        let passes = Path { base: *base, ends: ends.map(Triple::plain) }.passes();
        let delay = |i: usize| {
            if !passes[i] { return Ok(T::ZERO); }
            let (p, elevation) = (ends[i], ends[i].delta());
            Ok::<T, Error>(match self {
                Self::Klobuchar(k) => k.field_delay(date, &point, azimuth(p), elevation, frequency),
                &Self::Layer { height, content } => content * field_slant(elevation, LAYER, height) * (40.3e16 / (frequency * frequency)),
                Self::Maps(maps, how) => {
                    // the base itself always comes from the plain frame
                    let from = if date.has_zero_field() { turn.plain() } else { ToEarth::new(earth, base).frame::<T>().plain() }.position(Vector3::ZERO);
                    maps.field_delay(earth, from, turn.position(p), *how, date, elevation, frequency)?
                }
                Self::Message(m) => m.field_delay(azimuth(p), elevation, &point, frequency),
                Self::NeQuick(m, utc) => m.field_content(&m.day(utc, date.date), &point, &earth.field_geodetic(turn.position(p)))? * (40.3e16 / (frequency * frequency)),
            })
        };
        Ok(delay(0)? + delay(1)?)
    }
}

/// From positions around a base to the Earth-fixed frame. Although the base has no derivatives, Orekit computes the frame in another way, with other last bits, at dates that have some.
fn to_earth<T: Scalar>(earth: &Ellipsoid, base: &Geodetic, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, Error> {
    if date.has_zero_field() { return Ok(ToEarth::new(earth, base).frame()); }
    Ok(earth.field_station(&FieldGeodetic::fixed(base))?.inverse())
}

impl Ionosphere {
    /// Delay (m) of a signal of some frequency (Hz) that arrives at a point from a direction; NaN for layers of a higher degree than messages can have.
    pub fn field_delay<T: Scalar>(&self, azimuth: T, elevation: T, point: &FieldGeodetic<T>, frequency: f64) -> T {
        let content = self.layers.iter().fold(T::ZERO, |sum, layer| sum + layer.field_slant(self.header.time, elevation, azimuth, point));
        content * 40.3e16 / (frequency * frequency)
    }
}

impl Layer {
    /// See [`Self::slant`].
    fn field_slant<T: Scalar>(&self, time: f64, elevation: T, azimuth: T, point: &FieldGeodetic<T>) -> T {
        if self.degree.max(self.order) >= SIZE { return T::from(f64::NAN); }
        let pi = T::from(PI);
        let ratio = (point.altitude + RADIUS) / (RADIUS + self.height);
        let psi = pi * 0.5 - elevation - Real::asin(ratio * Scalar::cos(elevation));
        let ((sa, ca), (sl, cl), (sp, cp)) = (azimuth.sin_cos(), point.latitude.sin_cos(), psi.sin_cos());
        let latitude = Real::asin(sl * cp + cl * sp * ca);
        let east = Real::asin(sp * sa / Scalar::cos(latitude));
        let longitude = if self.beyond_pole(psi.value(), ca.value(), point.latitude.value()) { point.longitude + pi - east } else { point.longitude + east };
        let in_day = time - (time / 86400.0).floor() * 86400.0;
        let from_sun = normalize_angle(longitude + pi * (in_day - 50400.0) / 43200.0, pi);

        let p = field_legendre::<_, SIZE>(Scalar::sin(latitude));
        let turns: [_; SIZE] = from_fn(|m| if m <= self.order { (from_sun * m as f64).sin_cos() } else { (T::ZERO, T::ZERO) });
        let mut content = T::ZERO;
        for n in 0..=self.degree {
            for m in 0..=n.min(self.order) { content = content + (p[n][m] * turns[m].1 * self.cos[n][m] + p[n][m] * turns[m].0 * self.sin[n][m]); }
        }
        larger(0.0, content) / Scalar::sin(elevation + psi)
    }
}

impl Ionex {
    /// The delay between a point below the signal and another point, both Earth-fixed, with the elevation of the latter.
    #[allow(clippy::too_many_arguments)]
    fn field_delay<T: Scalar>(&self, earth: &Ellipsoid, from: Vector3, to: Triple<T>, how: Interpolation, date: &FieldEpoch<T>, elevation: T, frequency: f64) -> Result<T, Error> {
        let Triple([x, y, z]) = to;
        let sight = Triple([x - from.x, y - from.y, z - from.z]).unit()?;
        let from = Triple::fixed(from);
        let line = FieldLine::through(from, Triple::sum_of([1.0, 1.0e6], [from, sight]))?;
        let (file, before) = self.find(date.date).ok_or_else(|| Self::no_maps(date.date))?;
        let Ok(crossing) = earth.field_at_altitude(&line, T::from(file.height), from, None) else { return Ok(T::ZERO) };
        let content = file.field_content(before, how, date, crossing.delta(), crossing.alpha());
        let content = if file.slanted { content } else { content * field_slant(elevation, file.radius, file.height) };
        Ok(content * (40.3e16 / (frequency * frequency)))
    }
}

impl File {
    fn field_content<T: Scalar>(&self, before: usize, how: Interpolation, date: &FieldEpoch<T>, latitude: T, longitude: T) -> T {
        let FieldGeodetic { latitude, longitude, .. } = FieldGeodetic::normalized(latitude, longitude, T::ZERO);
        let maps = [&self.maps[before], &self.maps[before + 1]];
        let dt = maps.map(|m| date.since_epoch(m.date));
        let at = |i: usize, longitude: T| self.field_interpolate(maps[i], latitude, longitude);
        let linear = |c: [T; 2]| (dt[0] * c[1] - dt[1] * c[0]) / (dt[0] - dt[1]);
        match how {
            Interpolation::Nearest => at(if dt[0].value().abs() <= dt[1].value().abs() { 0 } else { 1 }, longitude),
            Interpolation::Linear => linear([at(0, longitude), at(1, longitude)]),
            Interpolation::Rotated => linear([0, 1].map(|i| at(i, normalize_angle(dt[i] * TURN + longitude, T::ZERO)))),
        }
    }

    fn field_interpolate<T: Scalar>(&self, map: &Map, x: T, y: T) -> T {
        let ([x0, x1, y0, y1], [z00, z01, z10, z11]) = self.around(map, x.value(), y.value());
        let (dx0, dx1, dy0, dy1) = (x - x0, x - x1, y - y0, y - y1);
        ((dy0 * z11 - dy1 * z10) * dx0 - (dy0 * z01 - dy1 * z00) * dx1) / ((x1 - x0) * (y1 - y0))
    }
}
