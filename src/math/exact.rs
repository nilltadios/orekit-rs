//! Numbers without rounding, for the few places where Hipparchus calculates with fractions.
use super::fast::scalb;
use std::cmp::Ordering;

/// An integer times a power of two. The digits have 64 bits, the lowest first and none of the highest 0; they are odd, or there are none.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Exact { negative: bool, digits: Vec<u64>, exponent: i64 }

fn trimmed(mut digits: Vec<u64>) -> Vec<u64> { while digits.last() == Some(&0) { digits.pop(); } digits }
fn bits(d: &[u64]) -> i64 { d.last().map_or(0, |top| 64 * d.len() as i64 - i64::from(top.leading_zeros())) }
fn compare(a: &[u64], b: &[u64]) -> Ordering { a.len().cmp(&b.len()).then_with(|| a.iter().rev().cmp(b.iter().rev())) }

fn left(d: &[u64], by: i64) -> Vec<u64> {
    let (words, by) = ((by / 64) as usize, by % 64);
    let mut out = vec![0; words + d.len() + 1];
    for (i, x) in d.iter().enumerate() {
        out[words + i] |= x << by;
        if by > 0 { out[words + i + 1] = x >> (64 - by); }
    }
    trimmed(out)
}
fn right(d: &[u64], by: i64) -> Vec<u64> {
    let (words, by) = ((by / 64) as usize, by % 64);
    let part = |i: usize| d.get(i).copied().unwrap_or(0);
    trimmed((words..d.len()).map(|i| part(i) >> by | if by > 0 { part(i + 1) << (64 - by) } else { 0 }).collect())
}
fn zeros(d: &[u64]) -> i64 { d.iter().position(|&x| x != 0).map_or(0, |i| 64 * i as i64 + i64::from(d[i].trailing_zeros())) }

fn sum(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut carry = false;
    trimmed((0..=a.len().max(b.len())).map(|i| {
        let (s, c) = a.get(i).unwrap_or(&0).carrying_add(*b.get(i).unwrap_or(&0), carry);
        carry = c;
        s
    }).collect())
}
/// `a` must not be less than `b`.
fn difference(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut borrow = false;
    trimmed(a.iter().enumerate().map(|(i, x)| {
        let (s, c) = x.borrowing_sub(*b.get(i).unwrap_or(&0), borrow);
        borrow = c;
        s
    }).collect())
}

/// Greatest common divisor of two odd numbers.
fn common(mut a: Vec<u64>, mut b: Vec<u64>) -> Vec<u64> {
    loop {
        match compare(&a, &b) { Ordering::Equal => return a, Ordering::Less => std::mem::swap(&mut a, &mut b), Ordering::Greater => {} }
        a = difference(&a, &b);
        a = right(&a, zeros(&a));
    }
}

/// `a / b` for an odd `b` that divides it, from the lowest digit on.
fn quotient(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut inverse = b[0];
    for _ in 0..6 { inverse = inverse.wrapping_mul(2u64.wrapping_sub(b[0].wrapping_mul(inverse))); }
    let mut rest = a.to_vec();
    let mut out = Vec::new();
    for i in 0..a.len() {
        let q = rest[i].wrapping_mul(inverse);
        out.push(q);
        let mut carry = 0;
        for (j, digit) in rest[i..].iter_mut().enumerate() {
            let taken = u128::from(q) * u128::from(b.get(j).copied().unwrap_or(0)) + carry;
            let (d, under) = digit.overflowing_sub(taken as u64);
            *digit = d;
            carry = (taken >> 64) + u128::from(under);
        }
    }
    trimmed(out)
}

/// The closest double, or infinity.
fn rounded(d: &[u64]) -> f64 {
    let shift = (bits(d) - 64).max(0);
    if shift > 1024 { return f64::INFINITY; }
    let mut top = right(d, shift).first().copied().unwrap_or(0);
    if zeros(d) < shift { top |= 1; }
    scalb(top as f64, shift as i32)
}

impl Exact {
    /// `None` for infinity and not numbers.
    pub fn new(x: f64) -> Option<Self> {
        if !x.is_finite() { return None; }
        let bits = x.to_bits();
        let (power, fraction) = ((bits >> 52 & 0x7ff) as i64, bits & ((1 << 52) - 1));
        let digit = if power > 0 { fraction | 1 << 52 } else { fraction };
        Some(Self::from(x < 0.0, trimmed(vec![digit]), power.max(1) - 1075))
    }
    fn from(negative: bool, digits: Vec<u64>, exponent: i64) -> Self {
        let n = zeros(&digits);
        Self { negative, digits: right(&digits, n), exponent: exponent + n }
    }
    pub fn times(&self, b: &Self) -> Self {
        let mut digits = vec![0; self.digits.len() + b.digits.len()];
        for (i, x) in self.digits.iter().enumerate() {
            let mut carry = 0;
            for (j, y) in b.digits.iter().enumerate() {
                let s = u128::from(*x) * u128::from(*y) + u128::from(digits[i + j]) + carry;
                digits[i + j] = s as u64;
                carry = s >> 64;
            }
            digits[i + b.digits.len()] = carry as u64;
        }
        Self::from(self.negative != b.negative, trimmed(digits), self.exponent + b.exponent)
    }
    pub fn plus(&self, b: &Self) -> Self {
        if b.digits.is_empty() { return self.clone(); }
        if self.digits.is_empty() { return b.clone(); }
        let exponent = self.exponent.min(b.exponent);
        let [x, y] = [self, b].map(|n| left(&n.digits, n.exponent - exponent));
        if self.negative == b.negative { return Self::from(self.negative, sum(&x, &y), exponent); }
        if compare(&x, &y) == Ordering::Less { Self::from(b.negative, difference(&y, &x), exponent) } else { Self::from(self.negative, difference(&x, &y), exponent) }
    }
    pub fn minus(&self, b: &Self) -> Self { self.plus(&Self { negative: !b.negative, ..b.clone() }) }

    /// The quotient of the rounded numerator and denominator of the reduced fraction, as `BigFraction.doubleValue`. `None` for division by 0.
    pub fn over(&self, b: &Self) -> Option<f64> {
        if b.digits.is_empty() { return None; }
        if self.digits.is_empty() { return Some(0.0); }
        let shared = common(self.digits.clone(), b.digits.clone());
        let power = self.exponent - b.exponent;
        let numerator = left(&quotient(&self.digits, &shared), power.max(0));
        let denominator = left(&quotient(&b.digits, &shared), (-power).max(0));
        let negative = self.negative != b.negative;
        let mut value = rounded(&numerator) / rounded(&denominator);
        if !value.is_finite() {
            let shift = bits(&numerator).max(bits(&denominator)) - 1023;
            let mut top = right(&numerator, shift);
            // a shift in Java rounds down
            if negative && zeros(&numerator) < shift { top = sum(&top, &[1]); }
            value = rounded(&top) / rounded(&right(&denominator, shift));
        }
        Some(if negative { -value } else { value })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sums_products_and_quotients_are_exact() {
        let [a, b, c] = [1e-30, -0.1, 3.0].map(|x| Exact::new(x).unwrap());
        assert_eq!(a.plus(&b).minus(&b), a);
        assert_eq!(a.times(&c).over(&a), Some(3.0));
        // (a + b)^2 - a^2 - b^2 = 2ab
        let s = a.plus(&b);
        let twice = s.times(&s).minus(&a.times(&a)).minus(&b.times(&b));
        assert_eq!(twice, a.times(&b).plus(&a.times(&b)));
        assert_eq!(twice.over(&b), Some(2e-30));
        assert_eq!(Exact::new(1.0).unwrap().over(&c), Some(1.0 / 3.0));
        // beyond the largest double
        let tiny = [1e-200; 6].iter().fold(Exact::new(1.0).unwrap(), |p, x| p.times(&Exact::new(*x).unwrap()));
        assert_eq!(tiny.times(&c).over(&tiny.times(&b)), Some(3.0 / -0.1));
        assert_eq!(c.over(&c.minus(&c)), None);
    }

    /// Expected values from Hipparchus's `BigFraction`.
    #[test]
    fn numbers_next_to_ties_and_limits_are_rounded_as_in_hipparchus() {
        let exact = |x: f64| Exact::new(x).unwrap();
        let power = |b: f64, n: usize| (0..n).fold(exact(1.0), |p, _| p.times(&exact(b)));
        // bits below the first 64
        assert_eq!(power(2.0, 100).plus(&power(2.0, 47)).plus(&exact(1.0)).over(&exact(1.0)), Some(1.2676506002282297e30));
        // beyond the largest double, where negative numbers are rounded down
        let (tie, below) = (power(2.0, 1100).plus(&power(2.0, 1047)).plus(&exact(1.0)), power(3.0, 600));
        assert_eq!(tie.over(&below), Some(7.24840412057269e44));
        assert_eq!(exact(0.0).minus(&tie).over(&below), Some(-7.248404120572691e44));
        assert_eq!(power(2.0, 1200).minus(&exact(1.0)).over(&below), Some(9.18844383414074e74));
        assert_eq!(power(2.0, 1200).minus(&exact(1.0)).over(&power(3.0, 128)), Some(1.4604079679189102e300));
        // subnormal numbers
        assert_eq!(exact(5e-324).times(&power(2.0, 52)), exact(f64::MIN_POSITIVE));
    }
}
