//! Time scales that are kept by a clock: Orekit's `SatelliteClockScale` and `ClockTimeScale`.
use super::{DateTime, Epoch, FieldEpoch, Scale, TimeOffset};
use crate::clocks::Clock;
use crate::math::scalar::Scalar;

/// A clock that counts seconds at a constant rate, for [`Scale::Satellite`].
#[derive(Clone, Copy, Debug)]
pub struct SatelliteClock { epoch: Epoch, reading: DateTime, offset: TimeOffset, count: f64, drift: f64 }

impl SatelliteClock {
    /// At `epoch`, where `scale` gives the date, the clock shows `count` seconds. It gains `drift` seconds per second.
    pub fn new(epoch: Epoch, scale: Scale, count: f64, drift: f64) -> Self {
        Self { epoch, reading: epoch.reading(scale), offset: scale.offset_from_tai(epoch) + TimeOffset::from_f64(count), count, drift }
    }

    /// The date at which the clock shows a count.
    pub fn date_at_count(&self, count: f64) -> Epoch { self.epoch.shifted((count - self.count) / (1.0 + self.drift)) }

    /// What the clock shows at a date (s).
    pub fn count_at_date(&self, date: Epoch) -> f64 { self.count + (1.0 + self.drift) * date.since(self.epoch) }

    pub(super) fn offset_from_tai(&self, date: Epoch) -> TimeOffset { self.offset + TimeOffset::from_f64(self.drift * date.since(self.epoch)) }

    pub(super) fn field_offset_from_tai<T: Scalar>(&self, date: &FieldEpoch<T>) -> T { date.since_epoch(self.epoch) * self.drift + self.offset.to_f64() }

    pub(super) fn offset_to_tai(&self, t: &DateTime, from_utc: i32) -> TimeOffset {
        let days = i64::from(t.date.j2000_day() - self.reading.date.j2000_day()) * 86400;
        let elapsed = days as f64 + (t.utc_time(from_utc) - self.reading.utc_time(0)).to_f64();
        -(self.offset + TimeOffset::from_f64(self.drift * ((elapsed - self.count) / (1.0 + self.drift))))
    }
}

/// A scale and the clock that is ahead of it, for [`Scale::Clock`]. Where the clock has no offset the date is not a number, where Orekit throws an exception.
#[derive(Clone, Copy)]
pub struct ClockScale<'a> { pub reference: Scale<'a>, pub clock: &'a Clock<f64> }

impl ClockScale<'_> {
    pub(super) fn offset_from_tai(&self, date: Epoch) -> TimeOffset {
        self.reference.offset_from_tai(date) + self.clock.offset(&date.into()).map_or(TimeOffset::NAN, |o| TimeOffset::from_f64(o.bias))
    }
}
