//! Position of the Sun from a short series, for use without an ephemeris file.
use super::moon::julian_date;
use crate::frames::gcrf_to_eme2000;
use crate::math::fast::{sin_cos, to_radians};
use crate::math::Vector3;
use crate::time::{Epoch, Utc};

/// Position in EME2000 (m), as Orekit's `AnalyticalSolarPositionProvider` gives it.
pub fn position_eme2000(date: Epoch, utc: &Utc) -> Vector3 {
    let tt = (julian_date(date, utc) - 2451545.0) / 36525.0;
    let mean = to_radians(357.5256 + 35999.049 * tt);
    let ((s, c), (s2, c2)) = (sin_cos(mean), sin_cos(mean * 2.0));
    let r = (149.619 - 2.499 * c - 0.021 * c2) * 1.0e9;
    let longitude = to_radians(282.9400) + mean + to_radians(6892.0 * s + 72.0 * s2) / 3600.0;
    let ((s, c), (se, ce)) = (sin_cos(longitude), sin_cos(to_radians(23.43929111)));
    Vector3::new(r * c, r * s * ce, r * s * se)
}

/// The same in GCRF.
pub fn position(date: Epoch, utc: &Utc) -> Vector3 { gcrf_to_eme2000().apply_inverse(position_eme2000(date, utc)) }
