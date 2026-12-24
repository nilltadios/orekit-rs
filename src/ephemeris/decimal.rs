//! Numbers as text, with the fewest digits that identify them: the Ryu algorithm (Ulf Adams, 2018), as in Hipparchus.

/// The 121 highest bits of 5^i.
static POWERS: [u128; 326] = powers();
/// 2^(b + 121) / 5^i rounded up, where b is the number of bits of 5^i.
static INVERSES: [u128; 291] = inverses();

const LIMBS: usize = 13;

const fn powers() -> [u128; 326] {
    let (mut out, mut big, mut i) = ([0; 326], [0u64; LIMBS], 0);
    big[0] = 1;
    while i < 326 {
        let shift = bits(i as i32) - 121;
        out[i] = if shift < 0 { (big[0] as u128 | (big[1] as u128) << 64) << -shift } else { above(&big, shift as usize) };
        let (mut k, mut carry) = (0, 0);
        while k < LIMBS {
            let v = big[k] as u128 * 5 + carry;
            (big[k], carry) = (v as u64, v >> 64);
            k += 1;
        }
        i += 1;
    }
    out
}

const fn inverses() -> [u128; 291] {
    // 2^831 divided by five again and again
    let (mut out, mut big, mut i) = ([0; 291], [0u64; LIMBS], 0);
    big[LIMBS - 1] = 1 << 63;
    while i < 291 {
        out[i] = above(&big, (831 - bits(i as i32) - 121) as usize) + 1;
        let (mut k, mut rest) = (LIMBS, 0);
        while k > 0 {
            k -= 1;
            let v = (rest as u128) << 64 | big[k] as u128;
            (big[k], rest) = ((v / 5) as u64, (v % 5) as u64);
        }
        i += 1;
    }
    out
}

/// A large number without its lowest bits.
const fn above(big: &[u64; LIMBS], shift: usize) -> u128 {
    let (mut out, mut k) = (0u128, 0);
    while k < 3 {
        let i = shift / 64 + k;
        if i < LIMBS {
            let limb = big[i] as u128;
            if k == 0 { out |= limb >> (shift % 64); } else if 64 * k - shift % 64 < 128 { out |= limb << (64 * k - shift % 64); }
        }
        k += 1;
    }
    out
}

/// Number of bits of 5^e.
const fn bits(e: i32) -> i32 { ((e * 1217359) >> 19) + 1 }

/// m p / 2^shift, for a shift of more than 64.
fn scaled(m: u64, p: u128, shift: i32) -> u64 { ((((m as u128 * (p as u64) as u128) >> 64) + m as u128 * (p >> 64)) >> (shift - 64)) as u64 }

fn divisible_by_power_of_5(mut v: u64, q: i32) -> bool { (0..q).all(|_| { let fits = v.is_multiple_of(5); v /= 5; fits }) }

/// Digits of a positive number as an integer, and the exponent of the first of them. At least two digits are found if the
/// number is to be written with an exponent.
fn digits(value: f64) -> (u64, i32) {
    let (raw, fraction) = (((value.to_bits() >> 52) & 0x7ff) as i32, value.to_bits() & ((1 << 52) - 1));
    let (m, e2) = if raw == 0 { (fraction, -1076) } else { (fraction | 1 << 52, raw - 1077) };
    let even = m & 1 == 0;
    let wide = m != 1 << 52 || raw <= 1;
    // four times the number and the ends of the interval that is rounded to it
    let of = [4 * m, 4 * m + 2, 4 * m - 1 - wide as u64];
    let (mut low_exact, mut exact) = (false, false);
    let ([mut v, mut high, mut low], e10) = if e2 >= 0 {
        let q = (((e2 * 78913) >> 18) - 1).max(0);
        let shift = 121 + bits(q) - e2 + q;
        let mut found = of.map(|m| scaled(m, INVERSES[q as usize], shift));
        if q <= 21 {
            if of[0].is_multiple_of(5) { exact = divisible_by_power_of_5(of[0], q); }
            else if even { low_exact = divisible_by_power_of_5(of[2], q); }
            else if divisible_by_power_of_5(of[1], q) { found[1] -= 1; }
        }
        (found, q)
    } else {
        let q = (((-e2 * 732923) >> 20) - 1).max(0);
        let i = -e2 - q;
        let mut found = of.map(|m| scaled(m, POWERS[i as usize], q - bits(i) + 121));
        if q <= 1 {
            exact = true;
            if even { low_exact = wide; } else { found[1] -= 1; }
        } else if q < 63 { exact = of[0].trailing_zeros() as i32 >= q - 1; }
        (found, q + e2)
    };
    let exponent = e10 + high.checked_ilog10().unwrap_or(0) as i32;
    let least = if (-3..7).contains(&exponent) { 0 } else { 100 };
    let mut last = 0;
    if !low_exact && !exact {
        while high / 100 > low / 100 && high / 10 >= least {
            last = v / 10 % 10;
            (v, high, low) = (v / 100, high / 100, low / 100);
        }
    }
    while high / 10 > low / 10 && high >= least {
        low_exact &= low.is_multiple_of(10);
        exact &= last == 0;
        last = v % 10;
        (v, high, low) = (v / 10, high / 10, low / 10);
    }
    if low_exact && even {
        while low.is_multiple_of(10) && high >= least {
            exact &= last == 0;
            last = v % 10;
            (v, high, low) = (v / 10, high / 10, low / 10);
        }
    }
    // a tie goes to the even digit
    let up = last > 5 || last == 5 && !(exact && v.is_multiple_of(2));
    (v + (v == low && !(low_exact && even) || up) as u64, exponent)
}

/// Appends a number as Java writes it: with an exponent below 1e-3 and from 1e7 on.
pub(crate) fn push_number(out: &mut String, value: f64) {
    if value.is_nan() { return out.push_str("NaN"); }
    if value.is_sign_negative() { out.push('-'); }
    if value.is_infinite() { return out.push_str("Infinity"); }
    if value == 0.0 { return out.push_str("0.0"); }
    let (number, exponent) = digits(value.abs());
    let mut buffer = [0; 20];
    let text = decimal(number, &mut buffer);
    let zeros = |out: &mut String, n: i32| (0..n).for_each(|_| out.push('0'));
    if (0..7).contains(&exponent) {
        let point = exponent as usize + 1;
        out.push_str(&text[..point.min(text.len())]);
        zeros(out, point as i32 - text.len() as i32);
        out.push('.');
        out.push_str(if text.len() > point { &text[point..] } else { "0" });
    } else if (-3..0).contains(&exponent) {
        out.push_str("0.");
        zeros(out, -1 - exponent);
        out.push_str(text);
    } else {
        out.push_str(&text[..1]);
        out.push('.');
        out.push_str(if text.len() > 1 { &text[1..] } else { "0" });
        out.push('E');
        if exponent < 0 { out.push('-'); }
        out.push_str(decimal(exponent.unsigned_abs() as u64, &mut buffer));
    }
}

/// Text of an integer.
pub(crate) fn decimal(mut v: u64, buffer: &mut [u8; 20]) -> &str {
    let mut i = buffer.len();
    loop {
        i -= 1;
        buffer[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 { return std::str::from_utf8(&buffer[i..]).unwrap_or_default(); }
    }
}

/// Appends a number with a fixed count of decimals at the right of a field, as Java's `Formatter` writes it: the shortest digits that
/// identify the number are rounded half up.
pub(crate) fn push_fixed(out: &mut String, value: f64, width: usize, places: usize) {
    let start = out.len();
    if value.is_sign_negative() && !value.is_nan() { out.push('-'); }
    if value.is_nan() { out.push_str("NaN"); } else if value.is_infinite() { out.push_str("Infinity"); } else {
        let (number, exponent) = if value == 0.0 { (0, 0) } else { digits(value.abs()) };
        // the last decimal of the text over that of the number
        let shift = places as i32 + exponent - number.checked_ilog10().unwrap_or(0) as i32;
        let units = match shift {
            0.. => number as u128 * 10_u128.pow(shift.min(20) as u32),
            -19.. => { let power = 10_u64.pow(-shift as u32); ((number + power / 2) / power) as u128 }
            _ => 0,
        };
        let mut text = format!("{units:0least$}", least = places + 1);
        text.extend((20..shift).map(|_| '0'));
        let point = text.len() - places;
        out.push_str(&text[..point]);
        if places > 0 { out.push('.'); out.push_str(&text[point..]); }
    }
    let blanks = (start + width).saturating_sub(out.len());
    out.insert_str(start, &" ".repeat(blanks));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(v: f64) -> String {
        let mut out = String::new();
        push_number(&mut out, v);
        out
    }

    #[test]
    fn numbers_are_written_like_in_java() {
        for (value, expected) in [(0.0, "0.0"), (-0.0, "-0.0"), (12.0, "12.0"), (1.0e-3, "0.001"), (9.0e-4, "9.0E-4"), (1.25e-7, "1.25E-7"), (9999999.5, "9999999.5"),
            (1.0e7, "1.0E7"), (-1.2345678e22, "-1.2345678E22"), (4.9e-324, "4.9E-324"), (f64::MAX, "1.7976931348623157E308"), (f64::NAN, "NaN"),
            (120000.0, "120000.0"), (9007199254740991.0, "9.007199254740991E15"), (1.0e23, "1.0E23")] {
            assert_eq!(text(value), expected);
        }
        // halfway between two texts of the same length, the last digit is even
        assert_eq!(text(-90.554718017578125), "-90.55471801757812");
        assert_eq!(text(653.97247314453125), "653.9724731445312");
    }

    #[test]
    fn texts_are_short_and_give_the_number_back() {
        let mut bits = 0x9e3779b97f4a7c15u64;
        for i in 0..2_000_000 {
            bits = bits.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let any = f64::from_bits(bits ^ bits >> 29);
            let v = if i % 2 == 0 { any } else { (bits >> 40) as f64 / 1.0e3 };
            if !v.is_finite() { continue; }
            let text = text(v);
            assert_eq!(text.parse::<f64>().map(f64::to_bits), Ok(v.to_bits()), "{text}");
            let digits = |t: &str| t.split(['e', 'E']).next().unwrap_or("").replace(['.', '-'], "").trim_matches('0').len();
            assert!(digits(&text) <= digits(&format!("{v:e}")).max(2), "{text}");
        }
    }
}
