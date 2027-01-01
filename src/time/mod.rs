//! Exact dates, durations, calendar conversion and time scales.
mod calendar;
mod clock_scales;
mod codes;
mod field;
mod field_scales;
mod interpolation;
mod iso;
mod leaps;
mod offset;
mod scales;
mod spans;
mod text;
mod timeline;
mod unit;
pub use calendar::{Date, DateTime};
pub use clock_scales::{ClockScale, SatelliteClock};
pub use codes::{calendar_segmented, day_segmented, unsegmented};
pub use field::FieldEpoch;
pub use field_scales::FieldScale;
pub use interpolation::{time_parameter, Dated, Interpolation, Moving, Paired, Stamped};
pub(crate) use interpolation::{beyond, too_few};
pub(crate) use leaps::unexpected_end;
pub use offset::TimeOffset;
pub use scales::{Leap, Scale, Utc};
pub use spans::FieldSpans;
pub use text::{duration_text, month_name, parse_month, zone_text, Interval};
pub use timeline::{GiveUp, Limits, Timeline};
pub(crate) use timeline::given_up;
pub use unit::Unit;

pub const JULIAN_DAY: f64 = 86400.0;
pub const JULIAN_CENTURY: f64 = 36525.0 * JULIAN_DAY;
pub const JULIAN_YEAR: f64 = 31557600.0;

/// An instant: exact time elapsed since 2000-01-01T12:00:00 TAI.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[repr(transparent)]
pub struct Epoch(pub TimeOffset);

impl Epoch {
    /// 2000-01-01T12:00:00 TAI, the origin of the internal count.
    pub const J2000_TAI: Self = Self(TimeOffset::ZERO);
    /// J2000.0, i.e. 2000-01-01T12:00:00 TT.
    pub const J2000: Self = Self(TimeOffset::new(-33, 816_000_000_000_000_000));

    pub const PAST_INFINITY: Self = Self(TimeOffset::NEG_INFINITY);
    pub const FUTURE_INFINITY: Self = Self(TimeOffset::POS_INFINITY);

    /// For sorting as in Orekit, where a date that is not a number is the greatest.
    pub fn chronological(self) -> (bool, Self) { (self.0.is_nan(), self) }

    #[inline] pub fn shifted(self, dt: f64) -> Self { Self(self.0 + TimeOffset::from_f64(dt)) }
    #[inline] pub fn shifted_exact(self, dt: TimeOffset) -> Self { Self(self.0 + dt) }
    /// Elapsed seconds since `other`, rounded once from the exact difference.
    #[inline] pub fn since(self, other: Self) -> f64 { (self.0 - other.0).to_f64() }
    #[inline] pub fn since_exact(self, other: Self) -> TimeOffset { self.0 - other.0 }
    pub fn is_finite(self) -> bool { self.0.is_finite() }
}
