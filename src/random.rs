//! Random numbers with the bits that Hipparchus gives them, and errors of several numbers that belong together.
use crate::math::fast::{log, sin_cos, TWO_PI};

const WORDS: usize = 624;

/// The generator WELL19937a, as `Well19937a` in Hipparchus.
#[derive(Clone, Debug)]
pub struct Well { words: [u32; WORDS], at: usize, spare: Option<f64> }

impl Well {
    pub fn new(seed: i64) -> Self { Self::from_words(&[(seed >> 32) as u32, seed as u32]) }

    /// What a longer seed has more than 624 words does not matter.
    pub fn from_words(seed: &[u32]) -> Self {
        let mut words = [0; WORDS];
        let n = seed.len().min(WORDS);
        words[..n].copy_from_slice(&seed[..n]);
        for i in n..WORDS {
            // Java widens the word with its sign
            let l = words[i - n] as i32 as i64;
            words[i] = 1_812_433_253_i64.wrapping_mul(l ^ (l >> 30)).wrapping_add(i as i64) as u32;
        }
        Self { words, at: 0, spare: None }
    }

    pub fn next_word(&mut self) -> u32 {
        let (v, at) = (&mut self.words, self.at);
        let later = |k: usize| (at + k) % WORDS;
        let (before, second) = (later(WORDS - 1), later(WORDS - 2));
        let (v0, m1, m2, m3) = (v[at], v[later(70)], v[later(179)], v[later(449)]);
        let z0 = v[before] & 0x8000_0000 ^ v[second] & 0x7fff_ffff;
        let z1 = v0 ^ v0 << 25 ^ m1 ^ m1 >> 27;
        let z2 = m2 >> 9 ^ m3 ^ m3 >> 1;
        let z3 = z1 ^ z2;
        let z4 = z0 ^ z1 ^ z1 << 9 ^ z2 ^ z2 << 21 ^ z3 ^ z3 >> 21;
        v[at] = z3;
        v[before] = z4;
        v[second] &= 0x8000_0000;
        self.at = before;
        z4
    }

    /// From 0 to less than 1.
    pub fn next_number(&mut self) -> f64 {
        let (high, low) = (self.next_word() >> 6, self.next_word() >> 6);
        ((high as u64) << 26 | low as u64) as f64 * f64::EPSILON
    }

    /// From a normal distribution with mean 0 and standard deviation 1: `nextGaussian`, and what a `GaussianRandomGenerator` gives.
    pub fn next_normal(&mut self) -> f64 {
        if let Some(x) = self.spare.take() { return x; }
        let (turn, size) = (TWO_PI * self.next_number(), (-2.0 * log(self.next_number())).sqrt());
        let (sin, cos) = sin_cos(turn);
        self.spare = Some(size * sin);
        size * cos
    }
}

/// Errors with a mean and a covariance: the counterpart of `CorrelatedRandomVectorGenerator`.
#[derive(Clone, Debug)]
pub struct Correlated { mean: Vec<f64>, /** By rows, of `rank` numbers each. */ root: Vec<f64>, rank: usize }

impl Correlated {
    /// Given the covariance by rows. A variance up to `small` that is left counts as none. None if the covariance has another size or is negative in some direction.
    pub fn new(mean: &[f64], covariance: &[f64], small: f64) -> Option<Self> {
        let n = mean.len();
        if covariance.len() != n * n { return None; }
        let (mut c, mut b, mut order) = (covariance.to_vec(), vec![0.0; n * n], (0..n).collect::<Vec<_>>());
        let mut rank = 0;
        while rank < n {
            let r = rank;
            let mut most = r;
            for i in r + 1..n { if c[order[i] * (n + 1)] > c[order[most] * (n + 1)] { most = i; } }
            order.swap(r, most);
            for k in 0..n { b.swap(r * n + k, most * n + k); }
            let own = order[r];
            let left = c[own * (n + 1)];
            if left <= small {
                if r == 0 || order[r..].iter().any(|&i| c[i * (n + 1)] < -small) { return None; }
                break;
            }
            let root = left.sqrt();
            let (inverse, inverse_square) = (1.0 / root, 1.0 / left);
            b[r * n + r] = root;
            for i in r + 1..n {
                let row = order[i];
                let e = inverse * c[row * n + own];
                b[i * n + r] = e;
                c[row * (n + 1)] -= c[row * n + own] * c[row * n + own] * inverse_square;
                for j in r + 1..i {
                    let f = c[row * n + order[j]] - e * b[j * n + r];
                    (c[row * n + order[j]], c[order[j] * n + row]) = (f, f);
                }
            }
            rank += 1;
        }
        let mut root = vec![0.0; n * rank];
        for (i, &row) in order.iter().enumerate() { root[row * rank..][..rank].copy_from_slice(&b[i * n..][..rank]); }
        Some(Self { mean: mean.to_vec(), root, rank })
    }

    /// How many normalized numbers each vector takes.
    pub fn rank(&self) -> usize { self.rank }

    /// Of the vectors.
    pub fn size(&self) -> usize { self.mean.len() }

    /// The vector made of the next `rank` numbers that `normal` gives, from a normal distribution with mean 0 and standard deviation 1.
    pub fn draw(&self, normal: impl FnMut() -> f64) -> Vec<f64> {
        let normalized: Vec<f64> = std::iter::repeat_with(normal).take(self.rank).collect();
        self.mean.iter().enumerate().map(|(i, &mean)| self.root[i * self.rank..][..self.rank].iter().zip(&normalized).fold(mean, |sum, (r, x)| sum + r * x)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_have_the_covariance() {
        let covariance = [4.0, 1.2, 0.0, 1.2, 1.0, 0.3, 0.0, 0.3, 2.0];
        let c = Correlated::new(&[1.0, 2.0, 3.0], &covariance, 0.0).unwrap();
        let (mut well, n) = (Well::new(1), 40_000);
        let mut sum = [0.0; 9];
        for _ in 0..n {
            let x = c.draw(|| well.next_normal());
            let y = [x[0] - 1.0, x[1] - 2.0, x[2] - 3.0];
            for k in 0..9 { sum[k] += y[k / 3] * y[k % 3]; }
        }
        for k in 0..9 { assert!((sum[k] / n as f64 - covariance[k]).abs() < 0.1, "{k}: {}", sum[k] / n as f64); }
        // two numbers that always have the same error
        assert_eq!(Correlated::new(&[0.0; 2], &[1.0; 4], 1e-12).unwrap().rank(), 1);
        assert!(Correlated::new(&[0.0; 2], &[1.0, 2.0, 2.0, 1.0], 0.0).is_none());
    }
}
