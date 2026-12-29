//! Position of the Moon from a short series, for use without an ephemeris file.
use crate::frames::gcrf_to_eme2000;
use crate::math::fast::{cos, sin, sin_cos, to_radians};
use crate::math::field_vector::Triple;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::time::{Date, Epoch, FieldEpoch, Scale, TimeOffset, Utc, JULIAN_DAY};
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

/// The same with derivatives, in the order in which Orekit adds up then.
pub fn field_position_eme2000<T: Scalar>(date: &FieldEpoch<T>, utc: &Utc) -> Triple<T> {
    const FACTOR: f64 = PI / (180.0 * 3600.0);
    let tt = (date.julian_date(Scale::Utc(utc)) - 2451545.0) / 36525.0;
    let mean = Scalar::to_radians(tt * 481267.88088 - tt * 1.3972 + 218.31617);
    let [l, lp, f, d] = [[477198.86753, 134.96292], [35999.04944, 357.52543], [483202.01873, 93.27283], [445267.11135, 297.85207]].map(|[rate, start]| Scalar::to_radians(tt * rate + start));
    let [d2, l2, f2] = [d, l, f].map(|x| x * 2.0);
    let sum = |start: T, terms: &[(f64, T)]| terms.iter().fold(start, |sum, &(size, x)| if size < 0.0 { sum - x * -size } else { sum + x * size });
    let cosines = [(-20905.0, l), (-3699.0, d2 - l), (-2956.0, d2), (-570.0, l2), (246.0, l2 - d2), (-205.0, lp - d2), (-171.0, l + d2), (-152.0, l + lp - d2)];
    let distance = sum(T::from(385000.0), &cosines.map(|(size, x)| (size, x.cos())));
    let sines = [(769.0, l2), (-4586.0, l - d2), (2370.0, d2), (-668.0, lp), (-412.0, f2), (-212.0, l2 - d2), (-206.0, l + lp - d2), (192.0, l + d2), (-165.0, lp - d2), (148.0, l - lp), (-125.0, d), (-110.0, l + lp), (-55.0, f2 - d2)];
    let longitude = mean + sum(T::from(22640.0) * l.sin(), &sines.map(|(size, x)| (size, x.sin()))) * FACTOR;
    let along = f + longitude - mean + f2.sin() * (412.0 * FACTOR) + lp.sin() * (541.0 * FACTOR);
    let sines = [(-526.0, f - d2), (44.0, l + f - d2), (-31.0, -l + f - d2), (-25.0, l * -2.0 + f), (-23.0, lp + f - d2), (21.0, f - l), (11.0, -lp + f - d2)];
    let latitude = sum(T::from(18520.0) * along.sin(), &sines.map(|(size, x)| (size, x.sin()))) * FACTOR;
    let Triple([x, y, z]) = Triple::from_angles(longitude, latitude).by(distance);
    let (s, c) = sin_cos(to_radians(23.43929111));
    Triple([x, y * c - z * s, y * s + z * c]).times(1e3)
}

/// The position in GCRF.
pub fn position(date: Epoch, utc: &Utc) -> Vector3 { gcrf_to_eme2000().apply_inverse(position_eme2000(date, utc)) }
