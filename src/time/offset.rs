use crate::math::fast::rint;
use std::ops::{Add, Neg, Sub};

const ATTOS: i64 = 1_000_000_000_000_000_000;

/// Exact duration as whole seconds plus attoseconds in [0, 1e18).
///
/// NaN and infinities use negative attosecond markers, with the values Java Orekit uses,
/// so both sides of the bridge can exchange the raw pair.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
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
        Self { seconds: seconds + attos.div_euclid(ATTOS), attos: attos.rem_euclid(ATTOS) }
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

    /// Nearest double, computed from the closest whole second to limit rounding.
    #[inline]
    pub fn to_f64(self) -> f64 {
        if self.attos < 0 { return self.special_to_f64(); }
        let up = (self.attos > ATTOS / 2) as i64;
        (self.seconds + up) as f64 + (self.attos - up * ATTOS) as f64 / ATTOS as f64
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

    /// Exact product with a non-negative factor.
    pub fn mul(self, p: i64) -> Self {
        debug_assert!(p >= 0);
        if !self.is_finite() { return if p == 0 { Self::NAN } else { self }; }
        Self::from_total(self.total() * p as i128)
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
    pub fn parse(s: &str) -> Option<Self> {
        let s = s.trim();
        let (neg, body) = match s.as_bytes().first()? {
            b'-' => (true, &s[1..]), b'+' => (false, &s[1..]), _ => (false, s),
        };
        let (mantissa, exp) = match body.find(['e', 'E']) {
            Some(i) => (&body[..i], body[i + 1..].parse::<i32>().ok()?), None => (body, 0),
        };
        let (int, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        if int.is_empty() && frac.is_empty() { return None; }
        let mut v: i128 = 0;
        // digit weights are 10^(18 + position + exponent) attoseconds
        for (i, c) in int.bytes().chain(frac.bytes()).enumerate() {
            let d = (c as char).to_digit(10)? as i128;
            let p = 17 + int.len() as i32 - i as i32 + exp;
            if (0..38).contains(&p) { v = v.checked_add(d.checked_mul(10i128.pow(p as u32))?)?; }
        }
        Some(Self::from_total(if neg { -v } else { v }))
    }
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
        Self::new(-self.seconds, -self.attos)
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
