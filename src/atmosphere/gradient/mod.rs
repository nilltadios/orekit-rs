//! Air density with derivatives. It goes through the same operations as Orekit's versions for fields, which round differently from those for plain numbers, also in the
//! values. One code serves all numbers with derivatives; the forces have a way of their own into it, for dates that move with constant rates.
mod dtm2000;
mod jacchia_bowman;
mod msis;

use super::{tables::ALT_RHO, too_low, unknown, Atmosphere, Known};
use crate::bodies::{Body, BodyFrame, Center, Ephemeris, Moment};
use crate::coordinates::Triple;
use crate::ellipsoid::field::FieldGeodetic;
use crate::errors::{Error, Hipparchus};
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Earth, FieldKinematicTransform, FieldStaticTransform, Spin};
use crate::geodetic;
use crate::math::fast::{normalize_angle, sin_cos, to_radians};
use crate::math::gradient::Gradient;
use crate::math::quaternion::{apply, turned};
use crate::math::scalar::Scalar;
use crate::math::Rotation;
use crate::time::{Epoch, FieldEpoch, Scale, TimeOffset, Utc, JULIAN_DAY};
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

/// Where the density is asked for, Earth-fixed; the geodetic coordinates are found by the caller's own way.
struct Site<'a, T: Scalar, C: Fn(Triple<T>) -> FieldGeodetic<T>> { earth: &'a Earth, ellipsoid: &'a Ellipsoid, date: FieldEpoch<T>, position: Triple<T>, geodetic: C }

impl Atmosphere<'_> {
    /// Density (kg/m^3) at a date and position with any derivatives; the position is Earth-fixed, and `to_earth` leads there from GCRF at the date. An error below the lowest altitude of a
    /// model, and outside the dates of its tables and of the ephemeris.
    pub fn field_density<T: Scalar>(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: &FieldEpoch<T>, p: Triple<T>, to_earth: &FieldStaticTransform<T>, seasons: &mut super::msis::Seasons)
            -> Result<T, Error> {
        let site = Site { earth, ellipsoid, date: *date, position: p, geodetic: |p| ellipsoid.field_geodetic(p) };
        self.density_at(&site, |e| Ok(to_earth.position(e.field_position_in(Center::Sun, BodyFrame::GCRF, date)?)), seasons)
    }

    /// The same at a position in GCRF. For Harris-Priester Orekit turns it as if the date had no derivatives.
    pub fn field_density_in_gcrf<T: Scalar>(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: &FieldEpoch<T>, p: Triple<T>, to_earth: &FieldStaticTransform<T>,
            seasons: &mut super::msis::Seasons) -> Result<T, Error> {
        let fixed = if matches!(self, Self::HarrisPriester { .. }) { to_earth.plain().field_position(p) } else { to_earth.position(p) };
        self.field_density(earth, ellipsoid, date, fixed, to_earth, seasons)
    }

    fn density_at<T: Scalar, C: Fn(Triple<T>) -> FieldGeodetic<T>>(&self, at: &Site<'_, T, C>, sun: impl Fn(&Ephemeris) -> Result<Triple<T>, Error>, seasons: &mut super::msis::Seasons) -> Result<T, Error> {
        let (date, utc) = (at.date.date, &at.earth.utc);
        match self {
            Self::HarrisPriester { ephemeris, exponent } => harris_priester(at.ellipsoid, *exponent, sun(ephemeris)?, at.position),
            Self::JacchiaBowman { version, ephemeris, activity } => {
                let indices = match activity { Known::Table(t) => t.at(date).map_err(|e| unknown(e, t.dates(), date))?, Known::Always(i) => *i };
                let (sun, p) = ((at.geodetic)(sun(ephemeris)?), (at.geodetic)(at.position));
                jacchia_bowman::density(*version, days(utc, &at.date), [sun.longitude, sun.latitude], [p.latitude, p.longitude, p.altitude], &indices)
            }
            Self::Dtm2000 { ephemeris, activity } => {
                let indices = match activity { Known::Table(t) => t.for_dtm2000(utc, date).map_err(|e| unknown(e, t.dates(), date))?, Known::Always(i) => *i };
                let (Triple([x, y, _]), Triple([sx, sy, _])) = (at.position, sun(ephemeris)?);
                let hour_angle = (y * sx - x * sy).atan2(x * sx + y * sy) + PI;
                dtm2000::density(super::season(&mut seasons.dtm2000, utc, date), &(at.geodetic)(at.position), hour_angle, &indices)
            }
            Self::Exponential { density, altitude, scale } => Ok((((at.geodetic)(at.position).altitude - *altitude) / -scale).exp() * *density),
            Self::Nrlmsise00(activities) | Self::Nrlmsise00By(activities, _) => {
                let activity = activities.at(utc, date).map_err(|e| unknown(e, activities.dates(), date))?;
                let day = seasons.day_of(at.earth, date);
                let sec = at.date.shift + date.since(day.midnight);
                let p = (at.geodetic)(at.position);
                let (latitude, longitude) = (p.latitude.to_degrees(), p.longitude.to_degrees());
                let solar_time = sec / 3600.0 + longitude / 15.0;
                let solar_time = solar_time - (solar_time.value() / 24.0).floor() * 24.0;
                let mut place = msis::Place { day_of_year: day.of_year, sec, latitude, longitude, solar_time, altitude: p.altitude / 1000.0 };
                let Self::Nrlmsise00By(_, settings) = self else { return msis::density(&place, &activity, seasons) };
                if let Some(ephemeris) = settings.sun {
                    let (Triple([x, y, _]), Triple([sx, sy, _])) = (at.position, sun(ephemeris)?);
                    place.solar_time = ((y * sx - x * sy).atan2(x * sx + y * sy) + PI) / T::from(PI) * 12.0;
                }
                let history = if settings.by_history() { activities.history(utc, date)? } else { [0.0; 7] };
                msis::density_by(&place, &activity, settings, &history, seasons)
            }
        }
    }

    /// Density (kg/m^3) with derivatives at an Earth-fixed position; NaN where the density without derivatives is. `spin` is the change from
    /// GCRF to Earth-fixed at the date.
    pub fn density_with_derivatives<const N: usize>(&self, earth: &Earth, ellipsoid: &Ellipsoid, at: Instant<N>, p: Place<N>, spin: &Spin,
            seasons: &mut super::msis::Seasons) -> Gradient<N> {
        let geodetic = |p: Triple<Gradient<N>>| { let [latitude, longitude, altitude] = coordinates(ellipsoid, p.0); FieldGeodetic { latitude, longitude, altitude } };
        let site = Site { earth, ellipsoid, date: FieldEpoch { date: at.date, shift: at.seconds(0.0) }, position: Triple(p), geodetic };
        self.density_at(&site, |e| Ok(Triple(at.sun(e, spin))), seasons).unwrap_or(Gradient { v: f64::NAN, d: [f64::NAN; N] })
    }

    /// The same at a position in GCRF. Harris-Priester turns it as if the date had no derivatives, as Orekit does.
    pub fn density_with_derivatives_in_gcrf<const N: usize>(&self, earth: &Earth, ellipsoid: &Ellipsoid, at: Instant<N>, p: Place<N>, spin: &Spin,
            seasons: &mut super::msis::Seasons) -> Gradient<N> {
        let turn = if matches!(self, Self::HarrisPriester { .. }) { Instant::from(at.date) } else { at };
        self.density_with_derivatives(earth, ellipsoid, at, turn.to_earth(spin, p), spin, seasons)
    }
}

/// The modified Julian day in UTC with its fraction, which has the derivatives.
fn days<T: Scalar>(utc: &Utc, date: &FieldEpoch<T>) -> T {
    let now = Scale::Utc(utc).to_date_time(date.date);
    let in_day = TimeOffset::new((now.hour * 3600 + now.minute * 60) as i64, 0) + now.second;
    (date.shift + in_day.to_f64()) / JULIAN_DAY + now.date.mjd() as f64
}

/// Density by JB2008 at a modified Julian day in UTC and geodetic coordinates, with the Sun over some longitude and latitude; an error below 90 km.
pub fn jb2008<T: Scalar>(utc: &Utc, mjd: T, sun: [T; 2], p: &FieldGeodetic<T>, indices: &super::jacchia_bowman::Indices) -> Result<T, Error> {
    let day = mjd.value().floor();
    let date = FieldEpoch::from_modified_julian_date(day as i32, (mjd - day) * JULIAN_DAY, Scale::Utc(utc));
    jacchia_bowman::density(super::jacchia_bowman::Version::Jb2008, days(utc, &date), sun, [p.latitude, p.longitude, p.altitude], indices)
}

/// Density by DTM2000 at geodetic coordinates with a local hour angle (rad, 0 at midnight), on the day that `season` was made for; an error below 120 km.
pub fn dtm2000<T: Scalar>(season: &super::dtm2000::Season, p: &FieldGeodetic<T>, hour_angle: T, indices: &super::dtm2000::Indices) -> Result<T, Error> {
    dtm2000::density(season, p, hour_angle, indices)
}

/// Velocity of the air, which turns with the Earth, at a position in some frame; `from_earth` leads there from the Earth-fixed one, as a
/// [`crate::frames::FieldTree`] gives it.
pub fn field_wind<T: Scalar>(from_earth: &FieldKinematicTransform<T>, p: Triple<T>) -> Triple<T> {
    from_earth.position_velocity(from_earth.at_rest().static_inverse().position(p), Triple::ZERO).1
}

/// Latitude, longitude from -pi to less than pi, and altitude.
fn coordinates<const N: usize>(ellipsoid: &Ellipsoid, p: Place<N>) -> [Gradient<N>; 3] {
    let [latitude, longitude, altitude] = geodetic::coordinates(ellipsoid, p);
    [latitude, Gradient { v: normalize_angle(longitude.v, 0.0), ..longitude }, altitude]
}

/// Density by Harris and Priester from the Earth-fixed positions of the Sun and the satellite; an error below the table and 0 above it.
pub fn harris_priester<T: Scalar>(earth: &Ellipsoid, exponent: f64, sun: Triple<T>, p: Triple<T>) -> Result<T, Error> {
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let r = p.norm();
    let cl2 = -(p.0[2] / r).square() + 1.0;
    let altitude = r - ((cl2 * -e2 + 1.0).inverse() * (1.0 - e2)).sqrt() * earth.radius;
    let height = altitude.value();
    if height > ALT_RHO[ALT_RHO.len() - 1][0] { return Ok(T::ZERO); }
    if height < ALT_RHO[0][0] { return Err(too_low(height, ALT_RHO[0][0])); }
    // around the Sun or the center of the Earth Orekit finds no direction
    if sun.norm().value() == 0.0 || r.value() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
    let (sin_lag, cos_lag) = sin_cos(to_radians(30.0));
    let [x, y, z] = sun.normalize().0;
    let bulge = Triple([x * cos_lag - y * sin_lag, x * sin_lag + y * cos_lag, z]);
    let half2 = (p.normalize().dot(bulge.normalize()) + 1.0) / 2.0;
    let half = half2.sqrt();
    let day = if half.value() > 1.0e-12 { half2 * half.pow(exponent - 2.0) } else { T::ZERO };
    let i = ALT_RHO[1..ALT_RHO.len() - 1].partition_point(|row| height > row[0]);
    let (low, high) = (&ALT_RHO[i], &ALT_RHO[i + 1]);
    let part = (-altitude + low[0]) / (low[0] - high[0]);
    let between = |k: usize| T::from(high[k] / low[k]).power(part) * low[k];
    let night = between(1);
    if day.value().abs() <= f64::from_bits(1) { return Ok(night); }
    Ok(night + (between(2) - night) * day)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_density_around_the_sun() {
        let earth = Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257 };
        let at = |x: f64| harris_priester(&earth, 4.0, Triple([x, 0.0, 0.0].map(Gradient::<1>::constant)), Triple([6.8e6, 0.0, 0.0].map(Gradient::constant)));
        assert_eq!(at(1.0e11).map(|rho| rho.v), Ok(5.02190637214091e-12));
        assert!(at(0.0).unwrap_err().is(Hipparchus::CannotNormalizeAZeroNormVector));
    }

    #[test]
    fn harris_priester_cos_pow_min_subnormal_and_nan_position() {
        let earth = Ellipsoid { radius: 6378137.0, flattening: 0.0 };
        let sun = Triple([1.0e11, 0.0, 0.0].map(Gradient::<1>::constant));
        let (sl, cl) = sin_cos(to_radians(30.0));
        let bulge = [cl, sl, 0.0];
        let perp = [-sl, cl, 0.0];
        let r = earth.radius + 300_000.0;
        let alpha = 2.0e-8_f64;
        let dir = [-bulge[0] * alpha.cos() + perp[0] * alpha.sin(), -bulge[1] * alpha.cos() + perp[1] * alpha.sin(), 0.0];
        let norm = (dir[0] * dir[0] + dir[1] * dir[1]).sqrt();
        let u = [dir[0] / norm, dir[1] / norm, 0.0];
        let tangent = [-u[1] * 1.0e15, u[0] * 1.0e15, 0.0];
        let c2 = (u[0] * bulge[0] + u[1] * bulge[1] + 1.0) / 2.0;
        let c = c2.sqrt();
        let exponent = (f64::from_bits(1) / c2).ln() / c.ln() + 2.0;
        let p = Triple(std::array::from_fn(|k| Gradient { v: u[k] * r, d: [tangent[k]] }));
        let rho = harris_priester(&earth, exponent, sun, p).unwrap();
        assert_eq!(rho.d[0].to_bits(), 0);
        // NaN position gives one that is no number, a zero position is an error
        let nan_p = Triple([f64::NAN, 0.0, 0.0].map(Gradient::<1>::constant));
        assert!(harris_priester(&earth, 4.0, sun, nan_p).unwrap().v.is_nan());
        let zero_p = Triple([0.0, 0.0, 0.0].map(Gradient::<1>::constant));
        assert!(harris_priester(&earth, 4.0, sun, zero_p).is_err());
    }
}
