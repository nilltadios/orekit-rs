//! Sidereal time and the arguments of nutation and tides at dates with derivatives. Orekit adds up the formulas in another order than for plain dates.
use super::conventions::Conventions;
use super::series::GMST_MINUS_ERA;
use super::tables::GMST_MINUS_ERA_2003;
use super::{ERA_1A, ERA_1B, ERA_RATE};
use crate::math::fast::TWO_PI;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch, JULIAN_CENTURY, JULIAN_DAY};
use std::array::from_fn;
use std::f64::consts::PI;

/// A polynomial in Julian centuries.
pub(crate) fn polynomial<T: Scalar>(c: &[f64], t: T) -> T { c.iter().rev().fold(T::ZERO, |p, &a| p * t + a) }

/// Its derivative by the seconds.
pub(crate) fn polynomial_rate<T: Scalar>(c: &[f64], t: T) -> T { c.iter().enumerate().skip(1).rev().fold(T::ZERO, |p, (i, &a)| p * t + i as f64 * a) / JULIAN_CENTURY }

/// Julian centuries since J2000.0.
pub(crate) fn centuries<T: Scalar>(date: &FieldEpoch<T>) -> T { date.since_epoch(Epoch::J2000) / JULIAN_CENTURY }

/// Earth rotation angle at a date with derivatives, given UT1-TAI in seconds, which has none here, as in Orekit.
pub fn earth_rotation_angle<T: Scalar>(date: &FieldEpoch<T>, ut1_tai: f64) -> T {
    let dt = date.since_epoch(Epoch::J2000_TAI);
    let whole = 86400.0 * (dt.value() as i64 / 86400) as f64;
    let rest = dt - whole + ut1_tai;
    (rest + whole) * ERA_1B + rest * ERA_1A + TWO_PI * 0.7790572732640
}

/// Seconds since the date from which sidereal time of 1982 is counted, in UT1.
fn ut1_1982<T: Scalar>(date: &FieldEpoch<T>, ut1_tai: f64) -> T { date.since_epoch(Epoch::J2000_TAI) + ut1_tai }

const PER_SECOND: f64 = TWO_PI / JULIAN_DAY;
const GMST_1982: [f64; 4] = [24110.54841, 8640184.812866, 0.093104, -6.2e-6];

impl Conventions {
    fn gmst_minus_era(self) -> &'static [f64] { if self == Self::Iers2003 { GMST_MINUS_ERA_2003 } else { GMST_MINUS_ERA } }

    /// Greenwich mean sidereal time (rad), given UT1-TAI in seconds, which has no derivatives here, as in Orekit.
    pub fn sidereal_time_at<T: Scalar>(self, date: &FieldEpoch<T>, ut1_tai: f64) -> T {
        if self != Self::Iers1996 { return earth_rotation_angle(date, ut1_tai) + polynomial(self.gmst_minus_era(), centuries(date)); }
        let ut1 = ut1_1982(date, ut1_tai);
        let t = ut1 / JULIAN_CENTURY;
        let in_day = (ut1 + JULIAN_DAY / 2.0).remainder_of(JULIAN_DAY);
        let [a, b, c, d] = GMST_1982;
        (((t * d + c) * t + b) * t + a + in_day) * PER_SECOND
    }

    /// Its rate (rad/s).
    pub fn sidereal_rate_at<T: Scalar>(self, date: &FieldEpoch<T>, ut1_tai: f64) -> T {
        if self != Self::Iers1996 { return polynomial_rate(self.gmst_minus_era(), centuries(date)) + ERA_RATE; }
        let t = ut1_1982(date, ut1_tai) / JULIAN_CENTURY;
        let [_, b, c, d] = GMST_1982;
        (((t * (3.0 * d) + 2.0 * c) * t + b) / JULIAN_CENTURY + 1.0) * PER_SECOND
    }

    /// The first `N` arguments of nutation and tides (rad) and their rates (rad/s): sidereal time plus half a turn, mean anomalies of the Moon and the Sun, the
    /// Moon's argument of latitude, elongation and node, longitudes of the planets from Mercury to Neptune, and precession. There are 15 of them.
    pub fn arguments_at<T: Scalar, const N: usize>(self, date: &FieldEpoch<T>, ut1_tai: f64) -> [[T; N]; 2] {
        let (t, c) = (centuries(date), self.arguments());
        [from_fn(|i| if i == 0 { self.sidereal_time_at(date, ut1_tai) + T::from(PI) } else { polynomial(c[i - 1], t) }),
         from_fn(|i| if i == 0 { self.sidereal_rate_at(date, ut1_tai) } else { polynomial_rate(c[i - 1], t) })]
    }
}
