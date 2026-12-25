//! Time scales at dates with derivatives. Orekit's formulas for them have another order than those for plain dates, so the last digits may differ.
use super::scales::ORIGIN;
use super::{Date, DateTime, Epoch, FieldEpoch, Scale, TimeOffset, Utc, JULIAN_CENTURY, JULIAN_DAY};
use crate::clocks::Clock;
use crate::math::fast;
use crate::math::scalar::Scalar;

/// A time scale for dates with derivatives. Offsets from TAI have the derivatives of the date, but as in Orekit not all: UTC has none, not even before 1972, when it
/// drifted against TAI.
pub struct FieldScale<'a, T> {
    scale: Scale<'a>,
    ut1_utc: Option<&'a dyn Fn(&FieldEpoch<T>) -> T>,
    /// Where sidereal time is counted from: noon of 2000-01-01 in UT1.
    noon: Epoch,
    clock: Option<(Box<Self>, Clock<T>)>,
}

/// UT1-UTC has no derivatives here; [`FieldScale::with_ut1`] takes them.
impl<'a, T: Scalar> From<Scale<'a>> for FieldScale<'a, T> { fn from(scale: Scale<'a>) -> Self { Self::new(scale, None) } }

impl<'a, T: Scalar> FieldScale<'a, T> {
    /// A scale that depends on UT1-UTC (s), which for these dates mostly comes from [`Eop::ut1_utc`](crate::frames::Eop::ut1_utc). What the scale itself has
    /// for plain dates serves only to read them.
    pub fn with_ut1(scale: Scale<'a>, ut1_utc: &'a dyn Fn(&FieldEpoch<T>) -> T) -> Self { Self::new(scale, Some(ut1_utc)) }

    fn new(scale: Scale<'a>, ut1_utc: Option<&'a dyn Fn(&FieldEpoch<T>) -> T>) -> Self {
        let noon = match scale {
            Scale::Gmst(utc, dut1) => Scale::Ut1(utc, dut1).to_epoch(&DateTime { date: Date { year: 2000, month: 1, day: 1 }, hour: 12, minute: 0, second: TimeOffset::ZERO }),
            _ => Epoch::J2000,
        };
        let clock = if let Scale::Clock(c) = scale { Some((Box::new(Self::new(c.reference, ut1_utc)), c.clock.map(&|v| T::from(v)))) } else { None };
        Self { scale, ut1_utc, noon, clock }
    }

    /// The same scale for plain dates.
    pub fn scale(&self) -> Scale<'a> { self.scale }

    /// Offset to add to a TAI reading to get a reading in this scale.
    pub fn offset_from_tai(&self, date: &FieldEpoch<T>) -> T {
        let plain = || self.scale.offset_from_tai(date.date).to_f64();
        match self.scale {
            Scale::Tai | Scale::Tt | Scale::Gps | Scale::Beidou => T::from(plain()),
            Scale::Tdb => tdb(date),
            Scale::Tcg => date.since_epoch(ORIGIN) * 6.969290134e-10 + 32.184,
            Scale::Tcb => tdb(date) + date.since_epoch(ORIGIN) * 1.550519768e-8,
            Scale::Utc(history) => utc(history, date.date),
            Scale::Glonass(history) => utc::<T>(history, date.date) + 10800.0,
            Scale::Ut1(history, dut1) => self.ut1(history, dut1, date),
            Scale::Gmst(history, dut1) => {
                let t = date.since_epoch(self.noon) / JULIAN_CENTURY;
                let gmst = ((t * -0.0000062 + 0.093104) * t + 8640184.812866) * t + 24110.54841;
                let offset = gmst + self.ut1(history, dut1, date);
                offset - JULIAN_DAY * ((offset.value() + 43200.0) / JULIAN_DAY).floor()
            }
            Scale::Satellite(clock) => clock.field_offset_from_tai(date),
            Scale::Clock(_) => {
                let Some((reference, clock)) = &self.clock else { return T::from(f64::NAN) };
                reference.offset_from_tai(date) + clock.offset(date).map_or(T::from(f64::NAN), |o| o.bias)
            }
        }
    }

    fn ut1(&self, history: &Utc, plain: &dyn Fn(Epoch) -> f64, date: &FieldEpoch<T>) -> T {
        utc::<T>(history, date.date) + self.ut1_utc.map_or_else(|| T::from(plain(date.date)), |f| f(date))
    }

    /// How far this scale is ahead of another at a date.
    pub fn ahead_of(&self, other: &Self, date: &FieldEpoch<T>) -> T { self.offset_from_tai(date) - other.offset_from_tai(date) }

    /// The size of the last leap (s), whether or not it is over.
    pub fn leap(&self, date: &FieldEpoch<T>) -> T { T::from(self.scale.leap(date.date).to_f64()) }
}

/// UTC-TAI.
fn utc<T: Scalar>(history: &Utc, date: Epoch) -> T { history.tai_ahead(date).map_or(T::ZERO, |offset| -T::from(offset.to_f64())) }

fn tdb<T: Scalar>(date: &FieldEpoch<T>) -> T {
    let days = date.since_epoch(Epoch::J2000) / JULIAN_DAY;
    let (s, c) = (days * fast::to_radians(0.9856003) + fast::to_radians(357.53)).sin_cos();
    T::from(32.184) + s * (c * (2.0 * 0.000014) + 0.001658)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::scalar::Derivative1;

    #[test]
    fn derivatives_are_those_of_the_plain_offsets() {
        let date = Epoch::J2000.shifted(5e8);
        let moving = FieldEpoch::<f64>::from(date).moving();
        for (i, scale) in [Scale::Tai, Scale::Tt, Scale::Tdb, Scale::Tcg, Scale::Tcb, Scale::Gps].into_iter().enumerate() {
            let offset: Derivative1 = FieldScale::from(scale).offset_from_tai(&moving);
            let plain = |h: f64| scale.offset_from_tai(date.shifted(h)).to_f64();
            assert!((offset.v - plain(0.0)).abs() < 1e-14, "scale {i}");
            assert!((offset.d - (plain(1e4) - plain(-1e4)) / 2e4).abs() <= 1e-5 * offset.d.abs(), "scale {i}");
        }
    }
}
