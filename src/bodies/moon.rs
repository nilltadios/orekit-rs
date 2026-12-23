//! Position of the Moon from a short series, for use without an ephemeris file.
use crate::frames::gcrf_to_eme2000;
use crate::math::fast::{cos, sin, sin_cos, to_radians};
use crate::math::Vector3;
use crate::time::{Date, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::f64::consts::PI;

/// Julian date in UTC.
pub(super) fn julian_date(date: Epoch, utc: &Utc) -> f64 {
    let noon = Date { year: -4712, month: 1, day: 1 }.j2000_day() as i64 * 86400;
    (date.0 + Scale::Utc(utc).offset_from_tai(date) - TimeOffset { seconds: noon, attos: 0 }).to_f64() / JULIAN_DAY
}

/// Position in EME2000 (m), as Orekit's `AnalyticalLunarPositionProvider` gives it.
pub fn position_eme2000(date: Epoch, utc: &Utc) -> Vector3 {
    let tt = (julian_date(date, utc) - 2451545.0) / 36525.0;
    let mean = to_radians(218.31617 + 481267.88088 * tt - 1.3972 * tt);
    let l = to_radians(134.96292 + 477198.86753 * tt);
    let lp = to_radians(357.52543 + 35999.04944 * tt);
    let f = to_radians(93.27283 + 483202.01873 * tt);
    let d = to_radians(297.85207 + 445267.11135 * tt);
    let distance = 385000.0 - 20905.0 * cos(l) - 3699.0 * cos(2.0 * d - l) - 2956.0 * cos(2.0 * d) - 570.0 * cos(2.0 * l)
        + 246.0 * cos(2.0 * l - 2.0 * d) - 205.0 * cos(lp - 2.0 * d) - 171.0 * cos(l + 2.0 * d) - 152.0 * cos(l + lp - 2.0 * d);
    const ARC_SECONDS: f64 = 180.0 * 3600.0;
    let longitude = mean + (22640.0 * sin(l) + 769.0 * sin(2.0 * l) - 4586.0 * sin(l - 2.0 * d) + 2370.0 * sin(2.0 * d) - 668.0 * sin(lp)
        - 412.0 * sin(2.0 * f) - 212.0 * sin(2.0 * l - 2.0 * d) - 206.0 * sin(l + lp - 2.0 * d) + 192.0 * sin(l + 2.0 * d) - 165.0 * sin(lp - 2.0 * d)
        + 148.0 * sin(l - lp) - 125.0 * sin(d) - 110.0 * sin(l + lp) - 55.0 * sin(2.0 * f - 2.0 * d)) * PI / ARC_SECONDS;
    let latitude = (18520.0 * sin(f + longitude - mean + 412.0 * sin(2.0 * f) * PI / ARC_SECONDS + 541.0 * sin(lp) * PI / ARC_SECONDS)
        - 526.0 * sin(f - 2.0 * d) + 44.0 * sin(l + f - 2.0 * d) - 31.0 * sin(-l + f - 2.0 * d) - 25.0 * sin(-2.0 * l + f) - 23.0 * sin(lp + f - 2.0 * d)
        + 21.0 * sin(-l + f) + 11.0 * sin(-lp + f - 2.0 * d)) * PI / ARC_SECONDS;
    let p = Vector3::from_angles(longitude, latitude).scale(distance);
    let (s, c) = sin_cos(to_radians(23.43929111));
    Vector3::new(p.x, c * p.y - s * p.z, s * p.y + c * p.z).scale(1e3)
}

/// The same in GCRF.
pub fn position(date: Epoch, utc: &Utc) -> Vector3 { gcrf_to_eme2000().apply_inverse(position_eme2000(date, utc)) }
