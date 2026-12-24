//! Air density with its derivatives. They go through the same operations as Orekit's versions for fields, which round differently from those
//! for plain numbers, also in the values.
mod dtm2000;
mod jacchia_bowman;
mod msis;

use super::{jacchia_bowman::Version, tables::ALT_RHO, Atmosphere, Known};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::frames::dual::Timed;
use crate::frames::{Earth, Spin};
use crate::geodetic;
use crate::lof::Number;
use crate::math::fast::{log, normalize_angle, sin_cos, to_radians};
use crate::math::gradient::{Gradient, Triple};
use crate::math::quaternion::{apply, turned};
use crate::math::Rotation;
use crate::time::{Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::f64::consts::PI;

/// A date with its derivatives (s) with respect to `N` variables.
#[derive(Clone, Copy, Debug)]
pub struct Instant<const N: usize> { pub date: Epoch, pub d: [f64; N] }

/// A position with its derivatives.
pub type Place<const N: usize> = [Gradient<N>; 3];

impl<const N: usize> From<Epoch> for Instant<N> { fn from(date: Epoch) -> Self { Self { date, d: [0.0; N] } } }

impl<const N: usize> Instant<N> {
    fn seconds(&self, v: f64) -> Gradient<N> { Gradient { v, d: self.d } }

    /// Turns a position in GCRF into the Earth-fixed one; `spin` is the change of frame at the date.
    pub fn to_earth(&self, spin: &Spin, p: Place<N>) -> Place<N> {
        let q: [Gradient<N>; 4] = constant(spin.rotation);
        // Orekit has no derivatives of a frame for a date without them
        if self.d == [0.0; N] { return apply(q, p); }
        apply(turned(q, Triple::from(spin.rate).0, self.seconds(0.0)), p)
    }

    /// Earth-fixed position of the Sun, NaN outside the span of the ephemeris.
    pub fn sun(&self, ephemeris: &Ephemeris, spin: &Spin) -> Place<N> {
        self.to_earth(spin, ephemeris.position_moving(Body::Sun, Moment::new(self.date), self.d).0)
    }
}

fn constant<const N: usize>(q: Rotation) -> [Gradient<N>; 4] { [q.q0, q.q1, q.q2, q.q3].map(Gradient::constant) }

impl Atmosphere<'_> {
    /// Density (kg/m^3) with derivatives at an Earth-fixed position; NaN where the density without derivatives is. `spin` is the change from
    /// GCRF to Earth-fixed at the date.
    pub fn density_with_derivatives<const N: usize>(&self, earth: &Earth, ellipsoid: &Ellipsoid, at: Instant<N>, p: Place<N>, spin: &Spin,
            seasons: &mut super::msis::Seasons) -> Gradient<N> {
        let (date, utc) = (at.date, &earth.utc);
        match self {
            Self::HarrisPriester { ephemeris, exponent } => harris_priester(ellipsoid, *exponent, at.sun(ephemeris, spin), p),
            Self::JacchiaBowman { version, ephemeris, activity } => {
                let Some(indices) = (match activity { Known::Table(t) => t.at(date), Known::Always(i) => Some(*i) }) else { return none() };
                jacchia_bowman(*version, utc, ellipsoid, at, p, at.sun(ephemeris, spin), &indices)
            }
            Self::Dtm2000 { ephemeris, activity } => {
                let Some(indices) = (match activity { Known::Table(t) => t.for_dtm2000(utc, date), Known::Always(i) => Some(*i) }) else { return none() };
                dtm2000(utc, ellipsoid, date, p, at.sun(ephemeris, spin), &indices, &mut seasons.dtm2000)
            }
            Self::Exponential { density, altitude, scale } => exponential(ellipsoid, *density, *altitude, *scale, p),
            Self::Nrlmsise00(activities) => {
                let Some(activity) = activities.at(utc, date) else { return none() };
                let day = seasons.day_of(earth, date);
                let sec = at.seconds(date.since(day.midnight));
                let [latitude, longitude, altitude] = coordinates(ellipsoid, p);
                let (latitude, longitude) = (latitude.to_degrees(), longitude.to_degrees());
                let solar_time = sec / 3600.0 + longitude / 15.0;
                let solar_time = solar_time - (solar_time.v / 24.0).floor() * 24.0;
                msis::density(&msis::Place { day_of_year: day.of_year, sec, latitude, longitude, solar_time, altitude: altitude / 1000.0 }, &activity, seasons)
            }
        }
    }

    /// The same at a position in GCRF. Harris-Priester turns it as if the date had no derivatives, as Orekit does.
    pub fn density_with_derivatives_in_gcrf<const N: usize>(&self, earth: &Earth, ellipsoid: &Ellipsoid, at: Instant<N>, p: Place<N>, spin: &Spin,
            seasons: &mut super::msis::Seasons) -> Gradient<N> {
        let turn = if matches!(self, Self::HarrisPriester { .. }) { Instant::from(at.date) } else { at };
        self.density_with_derivatives(earth, ellipsoid, at, turn.to_earth(spin, p), spin, seasons)
    }
}

/// Latitude, longitude from -pi to less than pi, and altitude.
fn coordinates<const N: usize>(ellipsoid: &Ellipsoid, p: Place<N>) -> [Gradient<N>; 3] {
    let [latitude, longitude, altitude] = geodetic::coordinates(ellipsoid, p);
    [latitude, Gradient { v: normalize_angle(longitude.v, 0.0), ..longitude }, altitude]
}

fn none<const N: usize>() -> Gradient<N> { Gradient { v: f64::NAN, d: [f64::NAN; N] } }

/// Density by Harris and Priester from the Earth-fixed positions of the Sun and the satellite; NaN below the table and 0 above it.
pub fn harris_priester<const N: usize>(earth: &Ellipsoid, exponent: f64, sun: Place<N>, p: Place<N>) -> Gradient<N> {
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let (sun, p) = (Triple(sun), Triple(p));
    let r = p.norm();
    let cl2 = -(p.0[2] / r).square() + 1.0;
    let altitude = r - ((cl2 * -e2 + 1.0).inverse() * (1.0 - e2)).sqrt() * earth.radius;
    if altitude.v > ALT_RHO[ALT_RHO.len() - 1][0] { return Gradient::ZERO; }
    if !(altitude.v >= ALT_RHO[0][0]) { return none(); }
    let (sin_lag, cos_lag) = sin_cos(to_radians(30.0));
    let [x, y, z] = sun.normalize().0;
    let bulge = Triple([x * cos_lag - y * sin_lag, x * sin_lag + y * cos_lag, z]);
    let half2 = (p.normalize().dot(bulge.normalize()) + 1.0) / 2.0;
    let half = half2.sqrt();
    let day = if half.v > 1.0e-12 { half2 * half.pow(exponent - 2.0) } else { Gradient::ZERO };
    let i = ALT_RHO[1..ALT_RHO.len() - 1].partition_point(|row| altitude.v > row[0]);
    let (low, high) = (&ALT_RHO[i], &ALT_RHO[i + 1]);
    let part = (-altitude + low[0]) / (low[0] - high[0]);
    let between = |k: usize| (part * log(high[k] / low[k])).exp() * low[k];
    let night = between(1);
    if day.v == 0.0 { return night; }
    night + (between(2) - night) * day
}

/// Density at an Earth-fixed position that falls exponentially from `density` at `altitude`.
pub fn exponential<const N: usize>(ellipsoid: &Ellipsoid, density: f64, altitude: f64, scale: f64, p: Place<N>) -> Gradient<N> {
    let [_, _, h] = coordinates(ellipsoid, p);
    ((h - altitude) / -scale).exp() * density
}

/// Density by JB2006 or JB2008 at an Earth-fixed position, with that of the Sun; NaN below 90 km.
pub fn jacchia_bowman<const N: usize>(version: Version, utc: &Utc, ellipsoid: &Ellipsoid, at: Instant<N>, p: Place<N>, sun: Place<N>,
        indices: &super::jacchia_bowman::Indices) -> Gradient<N> {
    let now = Scale::Utc(utc).to_date_time(at.date);
    let in_day = TimeOffset::new((now.hour * 3600 + now.minute * 60) as i64, 0) + now.second;
    let mjd = at.seconds(in_day.to_f64()) / JULIAN_DAY + now.date.mjd() as f64;
    let [latitude, longitude, _] = coordinates(ellipsoid, sun);
    jacchia_bowman::density(version, mjd, [longitude, latitude], coordinates(ellipsoid, p), indices)
}

/// Density by DTM2000 at an Earth-fixed position, with that of the Sun; NaN below 120 km. `season` is kept between calls.
pub fn dtm2000<const N: usize>(utc: &Utc, ellipsoid: &Ellipsoid, date: Epoch, p: Place<N>, sun: Place<N>, indices: &super::dtm2000::Indices,
        season: &mut Option<super::dtm2000::Season>) -> Gradient<N> {
    let season = super::season(season, utc, date);
    let ([x, y, _], [sx, sy, _]) = (p, sun);
    let hour_angle = (y * sx - x * sy).atan2(x * sx + y * sy) + PI;
    dtm2000::density(season, coordinates(ellipsoid, p), hour_angle, indices)
}
