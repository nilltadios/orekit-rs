//! Orientation of the Moon, after the working group of the IAU, as Orekit uses it for shadows.
use crate::frames::{Spin, Transform};
use crate::math::fast::{sin, sin_cos, to_radians};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, Scale, JULIAN_CENTURY, JULIAN_DAY};

/// Angle and daily rate (degrees), then what its sine adds to the right ascension of the pole, its cosine to the
/// declination and its sine to the prime meridian.
const TERMS: [[f64; 5]; 13] = [
    [125.045, -0.0529921, -3.8787, 1.5419, 3.5610], [250.089, -0.1059842, -0.1204, 0.0239, 0.1208],
    [260.008, 13.0120009, 0.0700, -0.0278, -0.0642], [176.625, 13.3407154, -0.0172, 0.0068, 0.0158],
    [357.529, 0.9856003, 0.0, 0.0, 0.0252], [311.589, 26.4057084, 0.0072, -0.0029, -0.0066],
    [134.963, 13.0649930, 0.0, 0.0009, -0.0047], [276.617, 0.3287146, 0.0, 0.0, -0.0046],
    [34.226, 1.7484877, 0.0, 0.0, 0.0028], [15.134, -0.1589763, -0.0052, 0.0008, 0.0052],
    [119.743, 0.0036096, 0.0, 0.0, 0.0040], [239.961, 0.1643573, 0.0, 0.0, 0.0019],
    [25.053, 12.9590088, 0.0043, -0.0009, -0.0044],
];

/// From GCRF to axes turning with the Moon, whose centre is at `position`. The rates in the result mean nothing.
pub(super) fn fixed(position: Vector3, date: Epoch) -> Transform {
    let tdb = |date| Scale::Tdb.offset_from_tai(date);
    let since = (date.since_exact(Epoch::J2000) + (tdb(date) - tdb(Epoch::J2000))).to_f64();
    let (t, d) = (since / JULIAN_CENTURY, since / JULIAN_DAY);
    let angle = |k: &[f64; 5]| to_radians(d * k[1] + k[0]);
    let (mut right, mut up) = (t * 0.0031 + 269.9949, t * 0.0130 + 66.5392);
    let mut turned = d * (d * -1.4e-12 + 13.17635815) + 38.3213;
    for k in &TERMS {
        let (s, c) = sin_cos(angle(k));
        if k[2] != 0.0 { right += s * k[2]; }
        if k[3] != 0.0 { up += c * k[3]; }
        turned += sin(angle(k)) * k[4];
    }
    let pole = Vector3::from_angles(to_radians(right), to_radians(up));
    let axes = Rotation::aligning([pole, Vector3::PLUS_K.cross(pole)], [Vector3::PLUS_K, Vector3::PLUS_I]);
    let turn = Rotation::from_axis_angle(Vector3::PLUS_K, to_radians(turned), Convention::FrameTransform);
    let still = |rotation| Transform::from(Spin { rotation, rate: Vector3::ZERO });
    Transform { translation: -position, ..Transform::IDENTITY }.then(&still(axes).then(&still(turn)))
}
