//! Whole numbers of any size, for linear equations with an exact solution.
use std::cmp::Ordering;

/// A sign and 32 bits at a time, the lowest first, without zeros at the end.
#[derive(Clone, Debug, PartialEq)]
pub struct Whole { negative: bool, digits: Vec<u32> }

impl Whole {
    fn trimmed(negative: bool, mut digits: Vec<u32>) -> Self {
        while digits.last() == Some(&0) { digits.pop(); }
        Self { negative: negative && !digits.is_empty(), digits }
    }

    pub fn is_zero(&self) -> bool { self.digits.is_empty() }

    pub fn times(&self, o: &Self) -> Self {
        let mut all = vec![0; self.digits.len() + o.digits.len()];
        for (i, &a) in self.digits.iter().enumerate() {
            let mut carry = 0;
            for (k, x) in all[i..].iter_mut().enumerate() {
                carry += *x as u64 + a as u64 * *o.digits.get(k).unwrap_or(&0) as u64;
                *x = carry as u32;
                carry >>= 32;
            }
        }
        Self::trimmed(self.negative != o.negative, all)
    }

    pub fn minus(&self, o: &Self) -> Self {
        if self.negative != o.negative {
            let mut carry = 0;
            let digits = (0..=self.digits.len().max(o.digits.len())).map(|i| {
                carry = (carry >> 32) + *self.digits.get(i).unwrap_or(&0) as u64 + *o.digits.get(i).unwrap_or(&0) as u64;
                carry as u32
            }).collect();
            return Self::trimmed(self.negative, digits);
        }
        let less = compare(&self.digits, &o.digits) == Ordering::Less;
        let (mut large, small) = if less { (o.digits.clone(), &self.digits) } else { (self.digits.clone(), &o.digits) };
        subtract(&mut large, small);
        Self::trimmed(self.negative != less, large)
    }

    /// The quotient of a multiple of `o`, from its lowest digits up.
    fn over(&self, o: &Self) -> Self {
        let shift = trailing(&o.digits);
        let (mut rest, by) = (shifted(&self.digits, shift), shifted(&o.digits, shift));
        // the inverse of the lowest digit, with twice as many correct bits each time
        let inverse = (0..5).fold(1u32, |x, _| x.wrapping_mul(2u32.wrapping_sub(by[0].wrapping_mul(x))));
        let mut all = vec![0; (rest.len() + 1).saturating_sub(by.len())];
        for (i, q) in all.iter_mut().enumerate() {
            *q = rest[i].wrapping_mul(inverse);
            let mut borrow = 0;
            for (k, x) in rest[i..].iter_mut().enumerate() {
                let less = *q as u64 * *by.get(k).unwrap_or(&0) as u64 + borrow;
                borrow = (less >> 32) + (*x < less as u32) as u64;
                *x = x.wrapping_sub(less as u32);
            }
        }
        Self::trimmed(self.negative != o.negative, all)
    }

    /// The closest number with 53 bits, the even one of two.
    fn value(&self) -> f64 {
        let (n, d) = (self.digits.len(), &self.digits);
        let Some(&top) = d.last() else { return 0.0 };
        let at = |i: usize| if n >= i { d[n - i] as u128 } else { 0 };
        let first = (at(1) << 64 | at(2) << 32 | at(3)) << top.leading_zeros();
        // what is below only says on which side of the middle it is
        let rest = d[..n.saturating_sub(3)].iter().any(|&x| x != 0) || first as u32 != 0;
        let x = ((first >> 32) as u64 | rest as u64) as f64;
        let mut size = 32 * n as i32 - 64 - top.leading_zeros() as i32;
        let mut x = if self.negative { -x } else { x };
        while size > 0 { let s = size.min(1000); x *= f64::from_bits((1023 + s as u64) << 52); size -= s; }
        if size < 0 { x * f64::from_bits(((1023 + size) as u64) << 52) } else { x }
    }
}

impl From<i32> for Whole { fn from(x: i32) -> Self { Self::trimmed(x < 0, vec![x.unsigned_abs()]) } }

fn compare(a: &[u32], b: &[u32]) -> Ordering { a.len().cmp(&b.len()).then_with(|| a.iter().rev().cmp(b.iter().rev())) }

fn subtract(a: &mut [u32], b: &[u32]) {
    let mut borrow = false;
    for (i, x) in a.iter_mut().enumerate() {
        let less = *b.get(i).unwrap_or(&0) as u64 + borrow as u64;
        borrow = (*x as u64) < less;
        *x = x.wrapping_sub(less as u32);
    }
}

/// How many bits at the end are zero.
fn trailing(a: &[u32]) -> usize { a.iter().position(|&x| x != 0).map_or(0, |i| 32 * i + a[i].trailing_zeros() as usize) }

fn shifted(a: &[u32], by: usize) -> Vec<u32> {
    let a = a.get(by / 32..).unwrap_or(&[]);
    let mut all: Vec<u32> = (0..a.len()).map(|i| ((a[i] as u64 | (*a.get(i + 1).unwrap_or(&0) as u64) << 32) >> (by % 32)) as u32).collect();
    while all.last() == Some(&0) { all.pop(); }
    all
}

/// The quotient of two numbers as that of the closest ones to them once they have nothing in common.
fn quotient(a: &Whole, b: &Whole) -> f64 {
    if a.is_zero() { return 0.0; }
    let (mut x, mut y) = (shifted(&a.digits, trailing(&a.digits)), shifted(&b.digits, trailing(&b.digits)));
    loop {
        match compare(&x, &y) { Ordering::Equal => break, Ordering::Less => std::mem::swap(&mut x, &mut y), Ordering::Greater => () }
        subtract(&mut x, &y);
        x = shifted(&x, trailing(&x));
    }
    let twos = trailing(&a.digits).min(trailing(&b.digits));
    let odd = Whole::trimmed(false, x);
    let reduced = |n: &Whole| Whole::trimmed(n.negative, shifted(&n.digits, twos)).over(&odd).value();
    let (a, b) = (reduced(a), reduced(b));
    if b < 0.0 { -a / -b } else { a / b }
}

/// Solves linear equations, whose right sides follow the square matrix in each row; `None` if they have no single solution.
pub fn solve(mut rows: Vec<Vec<Whole>>) -> Option<Vec<Vec<f64>>> {
    let n = rows.len();
    let mut last = Whole::from(1);
    for k in 0..n {
        let pivot = (k..n).find(|&i| !rows[i][k].is_zero())?;
        rows.swap(k, pivot);
        let row = rows[k].clone();
        for other in rows.iter_mut().enumerate().filter(|(i, _)| *i != k).map(|(_, other)| other) {
            let by = other[k].clone();
            // the determinants of parts of the matrix, for which each step divides without a rest
            for (x, p) in other.iter_mut().zip(&row) { *x = x.times(&row[k]).minus(&by.times(p)).over(&last); }
        }
        last = row[k].clone();
    }
    Some(rows.iter().map(|row| row[n..].iter().map(|x| quotient(x, &last)).collect()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn large(x: i128) -> Whole { (0..4).rev().fold(Whole::from(0), |sum, i| sum.times(&Whole::trimmed(false, vec![0, 1])).minus(&Whole::trimmed(x > 0, vec![(x.unsigned_abs() >> (32 * i)) as u32]))) }

    #[test]
    fn agree_with_numbers_of_128_bits() {
        let mut state = 1u64;
        let mut next = |bits: u32| { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (state as i64 >> (64 - bits)) as i128 };
        for bits in (5..62).cycle().take(3000) {
            let (a, b) = (next(bits), next(1 + (bits * 7) % 61).max(1));
            assert_eq!(large(a).times(&large(b)), large(a * b));
            assert_eq!(large(a).minus(&large(b)), large(a - b));
            assert_eq!(large(a * b).over(&large(b)), large(a));
            assert_eq!(large(a * b).value(), (a * b) as f64);
            assert_eq!(quotient(&large(a * 12), &large(b * 12)), quotient(&large(a), &large(b)));
        }
        assert_eq!(quotient(&large(10), &large(-4)), -2.5);
    }

    #[test]
    fn solves_exactly() {
        let rows = |m: [[i32; 3]; 2]| m.iter().map(|row| row.iter().map(|&x| x.into()).collect()).collect();
        assert_eq!(solve(rows([[0, 3, 1], [7, 1, 2]])), Some(vec![vec![5.0 / 21.0], vec![1.0 / 3.0]]));
        assert_eq!(solve(rows([[1, 2, 1], [2, 4, 2]])), None);
    }

    #[test]
    fn bits_go_over_to_the_next_part() {
        assert_eq!(shifted(&[0x8000_0000, 1], 31), [3]);
        assert_eq!((shifted(&[7, 5, 6], 32), shifted(&[7, 5, 6], 34), shifted(&[7], 64)), (vec![5, 6], vec![0x8000_0001, 1], vec![]));
    }
}
