use crate::math::fast::rint;
use std::cmp::Ordering;
use std::ops::{Add, Neg, Sub};

const ATTOS: i64 = 1_000_000_000_000_000_000;

/// Exact duration as whole seconds plus attoseconds in [0, 1e18).
///
/// NaN and infinities use negative attosecond markers, with the values Java Orekit uses,
/// so both sides of the bridge can exchange the raw pair.
///
/// Infinite ones are before and after all finite ones, and NaN is the greatest of all.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(C)]
pub struct TimeOffset { pub seconds: i64, pub attos: i64 }

impl TimeOffset {
    pub const ZERO: Self = Self { seconds: 0, attos: 0 };
    pub const DAY: Self = Self { seconds: 86400, attos: 0 };
    pub const NAN: Self = Self { seconds: 0, attos: -0xFF };
    pub const POS_INFINITY: Self = Self { seconds: i64::MAX, attos: -0xFF00 };
    pub const NEG_INFINITY: Self = Self { seconds: i64::MIN, attos: -0xFF0000 };

    /// Builds a normalized value from any finite pair.
    #[inline]
    pub const fn new(seconds: i64, attos: i64) -> Self {
        Self { seconds: seconds.wrapping_add(attos.div_euclid(ATTOS)), attos: attos.rem_euclid(ATTOS) }
    }

    pub fn from_f64(t: f64) -> Self {
        if t.is_nan() { return Self::NAN; }
        if t < i64::MIN as f64 { return Self::NEG_INFINITY; }
        if t > i64::MAX as f64 { return Self::POS_INFINITY; }
        let whole = rint(t);
        let sub = (t - whole) * ATTOS as f64;
        // round half up
        let floor = sub.floor();
        let attos = floor as i64 + (sub - floor >= 0.5) as i64;
        if t < whole { Self { seconds: whole as i64 - 1, attos: attos + ATTOS } }
        else { Self { seconds: whole as i64, attos } }
    }

    /// What is left of a number of seconds after rounding to whole attoseconds and back, as where Orekit takes a plain number for a duration: the last digit can be another one.
    #[inline]
    pub(crate) fn held(t: f64) -> f64 {
        // from a second on, both roundings together are less than half of the last digit
        if (1.0..1e15).contains(&t.abs()) { t } else { Self::from_f64(t).to_f64() }
    }

    /// Nearest double, computed from the closest whole second to limit rounding.
    #[inline]
    pub fn to_f64(self) -> f64 {
        if self.attos < 0 { return self.special_to_f64(); }
        let up = (self.attos > ATTOS / 2) as i64;
        self.seconds.wrapping_add(up) as f64 + (self.attos - up * ATTOS) as f64 / ATTOS as f64
    }

    #[cold]
    fn special_to_f64(self) -> f64 {
        if self == Self::NAN { f64::NAN } else { f64::INFINITY.copysign(self.seconds as f64) }
    }

    #[inline] pub fn is_finite(self) -> bool { self.attos >= 0 }
    pub fn is_nan(self) -> bool { self == Self::NAN }

    fn total(self) -> i128 { self.seconds as i128 * ATTOS as i128 + self.attos as i128 }
    fn from_total(t: i128) -> Self {
        Self { seconds: t.div_euclid(ATTOS as i128) as i64, attos: t.rem_euclid(ATTOS as i128) as i64 }
    }

    /// Exact product with a non-negative factor, of which the caller knows that it fits.
    pub(crate) fn mul(self, p: i64) -> Self {
        debug_assert!(p >= 0);
        if !self.is_finite() { return if p == 0 { Self::NAN } else { self }; }
        Self::from_total(self.total() * p as i128)
    }

    /// The product, or nothing where Orekit has an error: for a negative factor, and where the product could be too large, which depends on the parts of both factors.
    pub fn times(self, p: i64) -> Option<Self> { if p < 0 { None } else { self.mul_checked(p) } }

    /// The sum of times that are each taken so often, which may be a negative number here. `None` where [`Self::times`] is.
    pub fn sum_of(products: &[(i64, Self)]) -> Option<Self> {
        let each = |&(p, t): &(i64, Self)| if p < 0 { Some(-t.times(p.wrapping_neg())?) } else { t.times(p) };
        let mut all = products.iter().map(each);
        let first = all.next().unwrap_or(Some(Self::new(0, 0)))?;
        all.try_fold(first, |sum, t| Some(sum + t?))
    }

    /// The same for a factor of any sign, of which only the size counts.
    pub(crate) fn mul_checked(self, p: i64) -> Option<Self> {
        const SPLIT: u64 = 1_000_000_000;
        let (p, s) = (p.unsigned_abs(), if !self.is_finite() { 0 } else if self.seconds < 0 { (-self).seconds.unsigned_abs() } else { self.seconds as u64 });
        let high = (p / SPLIT) * (s % SPLIT) + (p % SPLIT) * (s / SPLIT);
        if p >= SPLIT && s >= SPLIT || high >= SPLIT { return None; }
        let abs = if self.is_finite() && self.seconds < 0 { -self } else { self };
        // Orekit does not notice that this can be too large for a whole number of 64 bits (F499 in docs/UPSTREAM-FINDINGS.md)
        if self.is_finite() && (p / SPLIT) * (abs.attos as u64 % SPLIT) + (p % SPLIT) * (abs.attos as u64 / SPLIT) > i64::MAX as u64 {
            let wrong = Self::from_total(abs.total() * p as i128 - (1i128 << 64) * SPLIT as i128);
            return Some(if self.seconds < 0 { -wrong } else { wrong });
        }
        Some(self.mul(p as i64))
    }

    /// The order that Orekit's `compareTo` gives. It is that of [`Ord`], except that an infinite one equals the finite ones with the last or first second that there is when it is asked
    /// about them, and not when they are asked about it.
    pub fn compare_to(self, o: Self) -> Ordering {
        if !self.is_finite() && !self.is_nan() && o.is_finite() { self.seconds.cmp(&o.seconds) } else { self.cmp(&o) }
    }

    #[cold]
    fn cmp_special(self, o: Self) -> Ordering {
        let place = |t: Self| if t.is_finite() { 1 } else if t.is_nan() { 3 } else if t.seconds < 0 { 0 } else { 2 };
        place(self).cmp(&place(o))
    }

    /// Quotient by a positive divisor. The sub-attosecond remainder is dropped the way Java Orekit
    /// drops it, which for negative durations is not always a plain floor.
    pub fn div(self, q: i64) -> Self {
        debug_assert!(q > 0);
        if !self.is_finite() { return self; }
        let (s_quot, s_rem) = (self.seconds / q, self.seconds % q);
        let (k_quot, k_rem) = (ATTOS / q, ATTOS % q);
        let tail = self.attos.wrapping_add(s_rem.wrapping_mul(k_rem)) / q;
        Self::from_total(s_quot as i128 * ATTOS as i128 + s_rem as i128 * k_quot as i128 + tail as i128)
    }

    #[cold]
    fn add_special(self, o: Self) -> Self {
        let has = |v| self == v || o == v;
        let (pos, neg) = (has(Self::POS_INFINITY), has(Self::NEG_INFINITY));
        if self.is_nan() || o.is_nan() || pos && neg { Self::NAN }
        else if neg { Self::NEG_INFINITY } else { Self::POS_INFINITY }
    }

    /// Parses a plain decimal such as "-3.4401300" or "1.5e-3" without going through binary.
    pub fn parse(s: &str) -> Option<Self> { Self::parse_any(s.trim()).filter(|t| t.is_finite() && s.contains(|c: char| c.is_ascii_digit())) }

    /// The same for numbers that may be too large for a duration: like Orekit, which has an infinite one for some and digits that are not those of the number for others. A sign,
    /// a point or an exponent on its own is zero. What is infinite or no number has the text that Orekit writes for it.
    pub fn parse_any(s: &str) -> Option<Self> {
        match s {
            "-∞" => return Some(Self::NEG_INFINITY),
            "+∞" => return Some(Self::POS_INFINITY),
            _ if s.eq_ignore_ascii_case("NaN") => return Some(Self::NAN),
            _ => {}
        }
        let (negative, body) = match s.as_bytes().first()? { b'-' => (true, &s[1..]), b'+' => (false, &s[1..]), _ => (false, s) };
        let (mantissa, power) = body.split_once(['e', 'E']).unwrap_or((body, ""));
        let (whole, part) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        let digits = |t: &str| t.bytes().all(|b| b.is_ascii_digit());
        let (down, power) = (power.starts_with('-'), power.strip_prefix(['+', '-']).unwrap_or(power));
        if !digits(whole) || !digits(part) || !digits(power) || whole.len() > 19 || power.len() > 10 { return None; }
        let number = |t: &str| if t.is_empty() { Some(0) } else { t.parse::<i64>().ok() };
        // Orekit sees an exponent that is too large for 32 bits only if it becomes negative (F479 in docs/UPSTREAM-FINDINGS.md)
        let power = power.bytes().try_fold(0i32, |x, b| Some(x.wrapping_mul(10).wrapping_add((b - b'0') as i32)).filter(|x| *x >= 0))?;
        let (before, power) = (number(whole)?, power as usize);
        // digits of less than an attosecond do not count
        let part = &part[..part.len().min(18)];
        let (mut after, mut length) = (number(part)?, part.len());
        let scale = |n: usize| 10i64.pow(n as u32);
        let (seconds, attos) = if down && power > 18 { (0, if power > 36 { 0 } else { before / scale(power - 18) }) }
        else if down {
            while length + power > 18 { after /= 10; length -= 1; }
            (before / scale(power), before % scale(power) * scale(18 - power) + after * scale(18 - power - length))
        } else if power > 18 { return Some(if before == 0 && after == 0 { Self::ZERO } else if negative { Self::NEG_INFINITY } else { Self::POS_INFINITY }) }
        else {
            let seconds = before.wrapping_mul(scale(power));
            if power > length { (seconds.wrapping_add(after * scale(power - length)), 0) }
            else { (seconds.wrapping_add(after / scale(length - power)), after % scale(length - power) * scale(18 - length + power)) }
        };
        let sign = if negative { -1 } else { 1 };
        let (seconds, attos) = (seconds.wrapping_mul(sign), attos * sign);
        Some(Self::new(seconds, attos))
    }
}

impl Ord for TimeOffset {
    #[inline]
    fn cmp(&self, o: &Self) -> Ordering {
        if self.attos < 0 || o.attos < 0 { return self.cmp_special(*o); }
        self.seconds.cmp(&o.seconds).then(self.attos.cmp(&o.attos))
    }
}
impl PartialOrd for TimeOffset {
    #[inline]
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) }
}
impl Add for TimeOffset {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        if self.attos < 0 || o.attos < 0 { return self.add_special(o); }
        Self::new(self.seconds.wrapping_add(o.seconds), self.attos + o.attos)
    }
}
impl Neg for TimeOffset {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        if self.attos < 0 {
            return if self.is_nan() { self } else if self.seconds < 0 { Self::POS_INFINITY } else { Self::NEG_INFINITY };
        }
        Self::new(self.seconds.wrapping_neg(), -self.attos)
    }
}
impl Sub for TimeOffset {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        if self.attos < 0 || o.attos < 0 { return self.add_special(-o); }
        Self::new(self.seconds.wrapping_sub(o.seconds), self.attos - o.attos)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Orekit adds up the digits of an exponent in 32 bits: these are 1 and a negative number there.
    #[test]
    fn exponents_beyond_32_bits() {
        assert_eq!((TimeOffset::parse("1e4294967297"), TimeOffset::parse("1e2147483648")), (Some(TimeOffset::new(10, 0)), None));
    }

    #[test]
    fn closest_second_wraps_as_in_orekit() {
        let offset = TimeOffset::new(i64::MAX, ATTOS / 2 + 1);
        assert_eq!(offset.to_f64().to_bits(), (i64::MIN as f64).to_bits());
    }

    #[test]
    fn multiples_of_what_is_not_finite() {
        let infinite = TimeOffset::POS_INFINITY;
        assert_eq!((infinite.mul(2), infinite.mul(0).is_nan(), TimeOffset::NAN.mul(3).is_nan()), (infinite, true, true));
        assert!(TimeOffset::parse("1.5").is_some() && TimeOffset::parse("x").is_none() && TimeOffset::parse("").is_none());
    }

    #[test]
    fn plain_numbers_lose_what_is_below_an_attosecond() {
        assert_eq!(TimeOffset::held(1e-6 / 3.0), 3.33333333333e-7);
        assert_eq!(TimeOffset::held(-1e-19), 0.0);
        assert_eq!(TimeOffset::held(1234.5), 1234.5);
        assert!(TimeOffset::held(f64::NAN).is_nan());
        assert_eq!(TimeOffset::held(-1e30), f64::NEG_INFINITY);
    }

    #[test]
    fn plain_numbers_from_a_second_on_stay() {
        let mut bits = 1u64;
        let check = |t: f64| for t in [t, -t] { assert_eq!(TimeOffset::from_f64(t).to_f64().to_bits(), t.to_bits(), "{t:e}"); };
        for power in 0..50 {
            let start = f64::from(power).exp2();
            for k in 0..64 { check(f64::from_bits(start.to_bits() + k)); check(f64::from_bits((2.0 * start).to_bits() - 1 - k)); }
            for part in [0.25, 0.5, 0.75].map(|part| start + part) { for k in 0..64 { check(f64::from_bits(part.to_bits() + k)); check(f64::from_bits((part.to_bits() - k).max(start.to_bits()))); } }
            for _ in 0..40_000 {
                bits = bits.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                check(f64::from_bits(start.to_bits() | bits >> 12));
            }
        }
    }

    #[test]
    fn order_of_special_values() {
        let (last, first) = (TimeOffset::new(i64::MAX, 5), TimeOffset::new(i64::MIN, 5));
        let sorted = [TimeOffset::NEG_INFINITY, first, TimeOffset::ZERO, last, TimeOffset::POS_INFINITY, TimeOffset::NAN];
        for (i, a) in sorted.iter().enumerate() { for (j, b) in sorted.iter().enumerate() { assert_eq!(a.cmp(b), i.cmp(&j)); } }
        assert_eq!(last.compare_to(TimeOffset::POS_INFINITY), Ordering::Less);
        assert_eq!(TimeOffset::POS_INFINITY.compare_to(last), Ordering::Equal);
        assert_eq!(TimeOffset::NEG_INFINITY.compare_to(first), Ordering::Equal);
    }

    #[test]
    fn products_that_orekit_refuses() {
        let t = TimeOffset::new(1_000_000_000, 0);
        assert_eq!(t.times(1_000_000_000), None);
        assert_eq!(t.times(-1), None);
        assert_eq!(t.times(999_999_999), Some(TimeOffset::new(999_999_999_000_000_000, 0)));
        // numbers of Orekit, which loses 2^64 ns here
        let t = TimeOffset::new(0, 999_999_999_999_999_998);
        assert_eq!(t.times(8_801_211_426_567_599_550), Some(TimeOffset::new(8_801_211_408_120_855_458, 688_025_530_864_800_900)));
    }
}
