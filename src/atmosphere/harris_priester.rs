//! Harris-Priester density: a table by altitude with a day-night bulge (Montenbruck and Gill, 2000).
use super::tables::ALT_RHO;
use crate::ellipsoid::Ellipsoid;
use crate::math::fast::{pow, sin_cos, to_radians};
use crate::math::Vector3;

/// The altitude that the table is for: that above the surface below the place, on the line from the center.
#[inline(always)]
pub(super) fn altitude(earth: &Ellipsoid, p: Vector3) -> f64 {
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let r = p.norm();
    let sl = p.z / r;
    r - earth.radius * ((1.0 - e2) / (1.0 - e2 * (1.0 - sl * sl))).sqrt()
}

/// Density from the Earth-fixed positions of the Sun and the satellite; NaN below the table and 0 above it.
pub fn density(earth: &Ellipsoid, exponent: f64, sun: Vector3, p: Vector3) -> f64 {
    let altitude = altitude(earth, p);
    if altitude > ALT_RHO[ALT_RHO.len() - 1][0] { return 0.0; }
    if !(altitude >= ALT_RHO[0][0]) { return f64::NAN; }
    // the bulge lags the Sun by two hours
    let (sin_lag, cos_lag) = sin_cos(to_radians(30.0));
    // around the Sun itself Orekit finds no direction
    if sun == Vector3::ZERO { return f64::NAN; }
    let s = sun.normalize();
    let bulge = Vector3::new(s.x * cos_lag - s.y * sin_lag, s.x * sin_lag + s.y * cos_lag, s.z);
    let half2 = (1.0 + bulge.normalize().dot(p.normalize())) / 2.0;
    let half = half2.sqrt();
    let day = if half > 1.0e-12 { half2 * pow(half, exponent - 2.0) } else { 0.0 };
    let i = ALT_RHO[1..ALT_RHO.len() - 1].partition_point(|row| altitude > row[0]);
    let (low, high) = (&ALT_RHO[i], &ALT_RHO[i + 1]);
    let part = (low[0] - altitude) / (low[0] - high[0]);
    let night = low[1] * pow(high[1] / low[1], part);
    if day.abs() <= f64::from_bits(1) { return night; }
    night + (low[2] * pow(high[2] / low[2], part) - night) * day
}
