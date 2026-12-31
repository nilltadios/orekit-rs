//! Durations as whole numbers of a unit.
use super::TimeOffset;

/// Units of time in which durations can be counted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unit { Days, Hours, Minutes, Seconds, Milliseconds, Microseconds, Nanoseconds }

impl Unit {
    /// Seconds of one unit, or how many units a second has.
    fn size(self) -> Result<i64, i64> {
        match self {
            Self::Days => Ok(86400), Self::Hours => Ok(3600), Self::Minutes => Ok(60), Self::Seconds => Ok(1),
            Self::Milliseconds => Err(1_000), Self::Microseconds => Err(1_000_000), Self::Nanoseconds => Err(1_000_000_000),
        }
    }
}

const ATTOS: i64 = 1_000_000_000_000_000_000;

impl TimeOffset {
    /// So many units, infinite where the seconds of days, hours or minutes do not fit.
    pub fn of(count: i64, unit: Unit) -> Self {
        match unit.size() {
            Ok(1) => Self { seconds: count, attos: 0 },
            Ok(size) => {
                let limit = (i64::MAX - size / 2) / size;
                if count < -limit { Self::NEG_INFINITY } else if count > limit { Self::POS_INFINITY } else { Self { seconds: count * size, attos: 0 } }
            }
            Err(parts) => Self { seconds: count.div_euclid(parts), attos: count.rem_euclid(parts) * (ATTOS / parts) },
        }
    }

    /// The nearest whole number of units. As in Orekit, fractions of a second do not count for units longer than that, numbers that are too large wrap around, and
    /// what is not finite gives the largest number, or the smallest for minus infinity.
    pub fn rounded(self, unit: Unit) -> i64 {
        if self.attos < 0 { return if self.is_nan() || self.seconds >= 0 { i64::MAX } else { i64::MIN }; }
        match unit.size() {
            Ok(1) => self.seconds.wrapping_add(i64::from(self.attos >= ATTOS / 2)),
            Ok(size) => {
                let sign = if self.seconds < 0 { -1_i64 } else { 1 };
                sign * (sign.wrapping_mul(self.seconds).wrapping_add(size / 2) / size)
            }
            Err(parts) => self.seconds.wrapping_mul(parts).wrapping_add((self.attos + ATTOS / parts / 2) / (ATTOS / parts)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seconds_wrap_at_half_a_second() {
        let offset = TimeOffset::new(i64::MAX, ATTOS / 2);
        assert_eq!(offset.rounded(Unit::Seconds), i64::MIN);
    }
}
