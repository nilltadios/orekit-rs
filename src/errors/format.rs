//! Messages with numbers, as Java's `MessageFormat` and `DecimalFormat` write them.
use super::language::Signs;
use super::{Language, Part};
use crate::time::{Epoch, Scale, Utc};
use std::cmp::Ordering;

/// What `MessageFormat` uses for numbers without a pattern of their own.
const USUAL: &str = "#,##0.###";

/// A number as Java's `String.valueOf` writes it.
#[cold]
pub(crate) fn plain(x: f64) -> String {
    if x.is_infinite() { return if x < 0.0 { "-Infinity".into() } else { "Infinity".into() }; }
    if x == 0.0 || x.is_nan() || (1.0e-3..1.0e7).contains(&x.abs()) { return format!("{x:?}"); }
    let text = format!("{x:E}");
    if text.contains('.') { text } else { text.replacen('E', ".0E", 1) }
}

/// The text of a pattern with its parts; None where Java throws an exception. A part that is missing leaves its number in braces.
pub(super) fn message(pattern: &str, parts: &[Part], language: Language, utc: Option<&Utc>) -> Option<String> {
    let (mut text, mut rest, mut quoted) = (String::new(), pattern, false);
    while let Some(c) = rest.chars().next() {
        rest = &rest[c.len_utf8()..];
        match c {
            // two of them stand for one, a single one begins or ends a text that is taken as it is
            '\'' => if let Some(after) = rest.strip_prefix('\'') { text.push('\''); rest = after; } else { quoted = !quoted; },
            '{' if !quoted => {
                let (place, after) = rest.split_once('}')?;
                rest = after;
                let (number, style) = place.split_once(',').unwrap_or((place, ""));
                let style = match style.split_once(',') { Some((_, style)) => Some(style), None => (!style.is_empty()).then_some(USUAL) };
                match parts.get(number.trim().parse::<usize>().ok()?) {
                    Some(part) => text.push_str(&write(part, style, &language.signs(), utc)?),
                    None => { text.push('{'); text.push_str(number.trim()); text.push('}'); }
                }
            }
            c => text.push(c),
        }
    }
    Some(text)
}

/// A part, in the pattern for numbers if there is one, which takes nothing else.
fn write(part: &Part, style: Option<&str>, signs: &Signs, utc: Option<&Utc>) -> Option<String> {
    let style = match (part, style) { (Part::Whole(_) | Part::Number(_), style) => Style::new(style.unwrap_or(USUAL)), (_, Some(_)) => return None, _ => Style::new(USUAL) };
    Some(match part {
        Part::Whole(n) => { let (digits, point) = style.whole_digits(n.unsigned_abs(), false); style.number(*n < 0, &digits, point, signs) }
        Part::Number(x) if x.is_nan() => "NaN".into(),
        Part::Number(x) if x.is_infinite() => if *x < 0.0 { format!("{}\u{221e}", signs.minus) } else { "\u{221e}".into() },
        Part::Number(x) => { let (digits, point) = style.digits(x.abs()); style.number(x.is_sign_negative(), &digits, point, signs) }
        Part::Text(text) => text.to_string(),
        Part::Date(date) => date_text(*date, utc),
        Part::File => "<unnamed>".into(),
    })
}

/// The digits of a positive number and how many are before the point, as Java's `FloatingDecimal` finds them: until they can mean no other number, but at least two of large and small ones. Where numbers
/// of 64 bits have room for it, Java uses these, and two sums that are too large for them make the last digit one too small.
fn digits(x: f64) -> (String, i32) {
    const FRACTION: u64 = (1 << 52) - 1;
    let (bits, exponent) = (x.to_bits() & FRACTION, (x.to_bits() >> 52) as i32);
    let lost = if exponent == 0 { bits.leading_zeros() as i32 - 11 } else { 0 };
    let (fraction, binary) = if exponent == 0 { (bits << lost, -1022 - lost) } else { (bits | 1 << 52, exponent - 1023) };
    let zeros = fraction.trailing_zeros() as i32;
    let used = 53 - zeros;
    let tiny = (used - binary - 1).max(0);
    let first = f64::from_bits(1023 << 52 | fraction & FRACTION);
    let point = ((first - 1.5) * 0.289529654 + 0.176091259 + binary as f64 * 0.301029995663981).floor() as i32;
    // the number, what it is divided by, and half the distance to the next number, as powers of 2 and 5
    let (five, by_five) = ((-point).max(0) as u32, point.max(0) as u32);
    let (two, by_two) = (five as i32 + tiny + binary - used + 1, by_five as i32 + tiny);
    let half = five as i32 + tiny + binary - 53 + lost - i32::from(used == 1);
    let common = two.min(by_two).min(half);
    let [two, by_two, half] = [two, by_two, half].map(|n| (n - common) as u32);
    let size = |power: u32| if power == 0 { 0 } else if power < 27 { 5_u128.pow(power).ilog2() + 1 } else { 3 * power };
    let (up, down) = (used as u32 + two + size(five), by_two + 1 + size(by_five + 1));
    let fraction = fraction >> zeros;
    if up < 64 && down < 64 {
        let cut = |n: i64| if up < 32 && down < 32 { n as i32 as i64 } else { n };
        let (mut rest, by, mut half) = ((fraction as i64 * 5_i64.pow(five)) << two, 5_i64.pow(by_five) << by_two, 5_i64.pow(five) << half);
        let (ten, mut later) = (10 * by, false);
        develop(point, || {
            let digit = (rest / by) as u8;
            (rest, half) = (cut((rest % by).wrapping_mul(10)), cut(half.wrapping_mul(10)));
            let full = std::mem::replace(&mut later, true) && half <= 0;
            (digit, full || rest < half, full || cut(rest.wrapping_add(half)) > ten, cut(cut(rest.wrapping_mul(2)).wrapping_sub(ten)).cmp(&0))
        })
    } else {
        let (mut rest, by, mut half) = (Large::new(fraction, five, two), Large::new(1, by_five, by_two), Large::new(1, five, half));
        let ten = by.times(10);
        develop(point, || {
            let mut digit = 0;
            while rest.cmp(&by).is_ge() { rest = rest.minus(&by); digit += 1; }
            (rest, half) = (rest.times(10), half.times(10));
            (digit, rest.cmp(&half).is_lt(), rest.plus(&half).cmp(&ten).is_ge(), rest.times(2).cmp(&ten))
        })
    }
}

/// Takes digits until one may be the last, and rounds it. Each comes with whether it may be that, whether the next higher one may be, and how the rest compares with the half of one.
fn develop(mut point: i32, mut next: impl FnMut() -> (u8, bool, bool, Ordering)) -> (String, i32) {
    let (digit, low, high, over) = next();
    let mut digits = Vec::new();
    if digit == 0 && !high { point -= 1; } else { digits.push(digit); }
    let (mut low, mut high, mut over) = if (-3..8).contains(&point) { (low, high, over) } else { (false, false, over) };
    while !low && !high {
        let digit;
        (digit, low, high, over) = next();
        digits.push(digit);
    }
    if high && (!low || over.is_gt() || over.is_eq() && digits.last().is_some_and(|d| d % 2 == 1)) {
        while digits.last() == Some(&9) { digits.pop(); }
        match digits.last_mut() { Some(d) => *d += 1, None => { digits.push(1); point += 1; } }
    }
    let text: String = digits.iter().map(|d| (b'0' + d) as char).collect();
    (text.trim_end_matches('0').into(), point + 1)
}

/// A whole number of any size, in parts of 32 bits with the lowest first and none that is 0 at the end.
struct Large(Vec<u32>);

impl Large {
    fn new(n: u64, five: u32, two: u32) -> Self {
        let mut large = Self(vec![n as u32, (n >> 32) as u32]).times(1);
        for _ in 0..five { large = large.times(5); }
        for _ in 0..two { large = large.times(2); }
        large
    }

    fn made(parts: impl Iterator<Item = i64>) -> Self {
        let mut rest = 0;
        let mut all: Vec<u32> = parts.map(|p| { rest += p; let low = rest as u32; rest >>= 32; low }).collect();
        if rest > 0 { all.push(rest as u32); }
        while all.last() == Some(&0) { all.pop(); }
        Self(all)
    }

    fn times(&self, n: i64) -> Self { Self::made(self.0.iter().map(|&p| p as i64 * n)) }
    fn with(&self, other: &Self, sign: i64) -> Self { Self::made((0..self.0.len().max(other.0.len())).map(|i| [self, other].map(|n| n.0.get(i).map_or(0, |&p| p as i64))).map(|[a, b]| a + sign * b)) }
    fn plus(&self, other: &Self) -> Self { self.with(other, 1) }
    /// The other one must not be larger.
    fn minus(&self, other: &Self) -> Self { self.with(other, -1) }
    fn cmp(&self, other: &Self) -> Ordering { self.0.len().cmp(&other.0.len()).then_with(|| self.0.iter().rev().cmp(other.0.iter().rev())) }
}

/// As `AbsoluteDate.toString` with and without leap seconds in the default data.
fn date_text(date: Epoch, utc: Option<&Utc>) -> String { match utc { Some(utc) => date.utc_text(utc), None => date.reading(Scale::Tai).text() + " TAI" } }

/// What a pattern of `DecimalFormat` says.
struct Style {
    grouped: bool,
    /// Least and largest number of digits before and after the point; the largest one before it counts only with an exponent.
    whole: [usize; 2],
    decimals: [usize; 2],
    exponent: Option<usize>,
}

impl Style {
    fn new(pattern: &str) -> Self {
        let (number, exponent) = pattern.split_once('E').map_or((pattern, None), |(number, e)| (number, Some(e.len())));
        let (whole, decimals) = number.split_once('.').unwrap_or((number, ""));
        let count = |text: &str| [text.matches('0').count(), text.matches(['0', '#']).count()];
        Self { grouped: whole.contains(','), whole: count(whole), decimals: count(decimals), exponent }
    }

    /// The digits of a whole number, without zeros at the end, and how many of them are before the point. With an exponent they may be too many, and are rounded, half of the last place to the even digit or up.
    fn whole_digits(&self, n: u64, up: bool) -> (String, i32) {
        if n == 0 { return (String::new(), 0); }
        let (most, count) = ((self.whole[1] + self.decimals[1]) as u32, n.ilog10() + 1);
        if self.exponent.is_none() || count <= most { return (n.to_string().trim_end_matches('0').into(), count as i32); }
        let unit = 10_u64.pow(count - most);
        let (kept, rest) = (n / unit, n % unit);
        let kept = kept + u64::from(rest > unit / 2 || rest == unit / 2 && (up || kept % 2 == 1));
        (kept.to_string().trim_end_matches('0').into(), (count - most + kept.ilog10() + 1) as i32)
    }

    /// The same for a number that is not negative. Its digits are the shortest ones that mean the number; if the pattern has less, the number itself is rounded, not these digits.
    fn digits(&self, x: f64) -> (String, i32) {
        if x == 0.0 { return (String::new(), 0); }
        const TWO_TO_53: f64 = (1_u64 << 53) as f64;
        if x < 1024.0 * TWO_TO_53 && x.fract() == 0.0 {
            // Java takes more digits than needed for large ones, all but the last one or two, and does not know that they are all: of two numbers that are equally near it takes the larger one
            let unit = if x < 32.0 * TWO_TO_53 { 1 } else if x < 256.0 * TWO_TO_53 { 10 } else { 100 };
            return self.whole_digits((x as u64 + unit / 2) / unit * unit, true);
        }
        let parts = |text: String| {
            let (digits, e) = text.split_once('e').unwrap_or((&text, "0"));
            (digits.replace('.', "").trim_end_matches('0').to_string(), e.parse::<i32>().unwrap_or(0) + 1)
        };
        let (digits, point) = digits(x);
        let most = if self.exponent.is_some() { (self.whole[1] + self.decimals[1]) as i32 } else { point + self.decimals[1] as i32 };
        if digits.len() as i32 <= most { return (digits, point); }
        if self.exponent.is_some() { return parts(format!("{x:.*e}", most as usize - 1)); }
        let rounded = format!("{x:.*}", self.decimals[1]);
        let (whole, decimals) = rounded.split_once('.').unwrap_or((&rounded, ""));
        if whole != "0" { return ((whole.to_string() + decimals).trim_end_matches('0').into(), whole.len() as i32); }
        let digits = decimals.trim_start_matches('0');
        // nothing is left of a small number
        if digits.is_empty() { (String::new(), 0) } else { (digits.trim_end_matches('0').into(), digits.len() as i32 - decimals.len() as i32) }
    }

    fn number(&self, negative: bool, digits: &str, point: i32, signs: &Signs) -> String {
        let (digits, mut text) = (digits.as_bytes(), String::new());
        if negative { text.push(signs.minus); }
        let digit = |i: i32| usize::try_from(i).ok().and_then(|i| digits.get(i)).map_or('0', |&d| d as char);
        if let Some(least) = self.exponent {
            let [low, high] = self.whole;
            // with more digits before the point than needed, the exponent is a multiple of their number
            let step = high as i32;
            let (exponent, low_here) = if digits.is_empty() { (0, low) } else if high > 1 && high > low { ((point - 1).div_euclid(step) * step, 1) } else { (point - low as i32, low) };
            let whole = if digits.is_empty() { low_here as i32 } else { point - exponent };
            let all = (digits.len() as i32).max((low + self.decimals[0]) as i32).max(whole);
            for i in 0..all { if i == whole { text.push(signs.point); } text.push(digit(i)); }
            text.push(signs.exponent);
            if exponent < 0 { text.push(signs.minus); }
            return text + &format!("{:0least$}", exponent.abs());
        }
        let whole = point.max(self.whole[0] as i32);
        for i in (point - whole)..point {
            text.push(digit(i));
            if self.grouped && i + 1 < point && (point - 1 - i) % 3 == 0 { text.push(signs.group); }
        }
        let decimals = (digits.len() as i32 - point).clamp(self.decimals[0] as i32, self.decimals[1] as i32);
        if decimals > 0 { text.push(signs.point); for i in point..point + decimals { text.push(digit(i)); } }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(x: f64, pattern: &str) -> String { write(&x.into(), Some(pattern), &Language::English.signs(), None).unwrap() }

    #[test]
    fn numbers() {
        assert_eq!([1234567.8915, -0.0004, 0.0125, 0.0375, 999.9996, 1.0e23, 0.25].map(|x| text(x, USUAL)), ["1,234,567.891", "-0", "0.013", "0.037", "1,000", "99,999,999,999,999,990,000,000", "0.25"]);
        assert_eq!([0.0, 1.5e-7, 123456.0, 1.0 / 3.0].map(|x| text(x, "0.0##############E0")), ["0.0E0", "1.5E-7", "1.23456E5", "3.333333333333333E-1"]);
        assert_eq!([1.5e-7, 123456.0, 12.0].map(|x| text(x, "##0.################E0")), ["150E-9", "123.456E3", "12E0"]);
        assert_eq!([7.0, -7.0, 12345.0].map(|x| text(x, "00")), ["07", "-07", "12345"]);
        assert_eq!(text(1.2345e-5, "0.00E00"), "1.23E-05");
    }
}
