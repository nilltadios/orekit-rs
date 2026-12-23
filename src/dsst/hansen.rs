//! Hansen coefficients of the mean elements: polynomials of chi = 1 / sqrt(1 - e^2) that lead from a few of them to the next ones.
use crate::math::fast::powi;
use crate::math::polynomial::Polynomial;

/// After this many recurrences the coefficients themselves are computed, and the polynomials start anew.
const SLICE: i32 = 10;

type Matrix<const K: usize> = [[Polynomial; K]; K];

fn zeros<const K: usize>() -> Matrix<K> { std::array::from_fn(|_| std::array::from_fn(|_| Polynomial::constant(0.0))) }
fn identity<const K: usize>() -> Matrix<K> { std::array::from_fn(|i| std::array::from_fn(|j| Polynomial::constant(if i == j { 1.0 } else { 0.0 }))) }

/// b a
fn before<const K: usize>(a: &Matrix<K>, b: &Matrix<K>) -> Matrix<K> {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..K).fold(Polynomial::constant(0.0), |sum, k| sum.plus(&b[i][k].times(&a[k][j])))))
}
fn sum<const K: usize>(a: &Matrix<K>, b: &Matrix<K>) -> Matrix<K> { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j].plus(&b[i][j]))) }

fn single(power: usize, c: f64) -> Polynomial {
    let mut coefficients = vec![0.0; power + 1];
    coefficients[power] = c;
    Polynomial::new(coefficients)
}

/// Those of the zonal harmonics, K_0^(-n-1, s).
pub struct Zonal { s: i32, offset: i32, slices: i32, values: Vec<[Polynomial; 2]>, slopes: Vec<[Polynomial; 2]> }

/// The same for one eccentricity.
pub struct ZonalAt<'a> { of: &'a Zonal, chi: f64, roots: Vec<[f64; 2]>, slopes: Vec<[f64; 2]> }

impl Zonal {
    pub fn new(max: i32, s: i32) -> Self {
        let size = max - s - 1;
        let offset = max + 1;
        let empty = || std::array::from_fn(|_| Polynomial::constant(0.0));
        let (mut values, mut slopes) = (vec![empty(); size as usize], vec![empty(); size as usize]);
        let mut step = zeros::<2>();
        step[0][1] = Polynomial::constant(1.0);
        let mut twice = zeros::<2>();
        twice[1][1] = Polynomial::constant(2.0);
        let (mut a, mut d, mut e) = (identity::<2>(), zeros::<2>(), identity::<2>());
        for (count, i) in (-max - 1..=-(s + 2) - 1).rev().enumerate() {
            let below = ((i + 2 - s) * (i + 2 + s)) as f64;
            step[1] = [single(2, -(((i + 2) * (i + 3)) as f64) / below), single(2, ((i + 2) * (2 * i + 5)) as f64 / below)];
            a = before(&a, &step);
            e = before(&e, &step);
            d = sum(&before(&d, &step), &before(&e, &twice));
            values[(i + offset) as usize] = a[1].clone();
            slopes[(i + offset) as usize] = d[1].clone();
            if (count as i32 + 1) % SLICE == 0 { (a, d, e) = (identity(), zeros(), identity()); }
        }
        Self { s, offset, slices: ((size + SLICE - 1) / SLICE).max(1), values, slopes }
    }

    pub fn at(&self, chi: f64) -> ZonalAt<'_> {
        let (s, power) = (self.s, powi(2.0, self.s as i64));
        let mut roots = vec![[0.0, powi(chi, 2 * s as i64 + 1) / power]];
        let mut slopes = vec![[0.0, (2 * s + 1) as f64 / power * powi(chi, 2 * s as i64)]];
        for i in 1..self.slices {
            let (last, slope) = (roots[i as usize - 1], slopes[i as usize - 1]);
            let next: [[f64; 2]; 2] = std::array::from_fn(|j| {
                let at = (-s - 1 - i * SLICE - j as i32 + self.offset) as usize;
                let (v, d) = (self.values[at].each_ref().map(|p| p.value(chi)), self.slopes[at].each_ref().map(|p| p.value(chi)));
                [v[1] * last[1] + v[0] * last[0], v[1] * slope[1] + v[0] * slope[0] + (d[1] * last[1] + d[0] * last[0]) / chi]
            });
            roots.push(next.map(|n| n[0]));
            slopes.push(next.map(|n| n[1]));
        }
        ZonalAt { of: self, chi, roots, slopes }
    }
}

impl ZonalAt<'_> {
    /// The coefficient for -n - 1 and its derivative with respect to chi.
    pub fn get(&self, n: i32) -> (f64, f64) {
        let Zonal { s, offset, slices, .. } = *self.of;
        let (slice, place) = ((n - s) / SLICE, (n - s) % SLICE);
        if slice < slices && place <= 1 { return (self.roots[slice as usize][place as usize], self.slopes[slice as usize][place as usize]); }
        let slice = slice.min(slices - 1) as usize;
        let at = (offset - n - 1) as usize;
        let [v0, v1] = self.of.values[at].each_ref().map(|p| p.value(self.chi));
        let [d0, d1] = self.of.slopes[at].each_ref().map(|p| p.value(self.chi));
        let ([r0, r1], [s0, s1]) = (self.roots[slice], self.slopes[slice]);
        // terms that are zero are left out
        let two = |a: f64, b: f64, c: f64, d: f64| if d != 0.0 { a * b + c * d } else { a * b };
        (two(v1, r1, v0, r0), two(v1, s1, v0, s0) + two(d1, r1, d0, r0) / self.chi)
    }
}

/// Those of a third body, K_0^(n, s), whose polynomials are of B = sqrt(1 - e^2) instead.
pub struct ThirdBody { s: i32, slices: i32, first: f64, values: Vec<[Polynomial; 2]>, slopes: Vec<[Polynomial; 2]> }

pub struct ThirdBodyAt<'a> { of: &'a ThirdBody, b: f64, roots: Vec<[f64; 2]>, slopes: Vec<[f64; 2]> }

impl ThirdBody {
    pub fn new(max: i32, s: i32) -> Self {
        let empty = || std::array::from_fn(|_| Polynomial::constant(0.0));
        let (mut values, mut slopes) = (vec![empty(); max as usize + 1], vec![empty(); max as usize + 1]);
        let recurrence = |n: i32| {
            let square = ((n + s) * (n - s)) as f64;
            [single(2, -square / (n * (n + 1)) as f64), Polynomial::new(vec![(2 * n + 1) as f64 / (n + 1) as f64])]
        };
        let mut step = zeros::<2>();
        step[0][1] = Polynomial::constant(1.0);
        let mut last = zeros::<2>();
        let (mut a, mut d, mut e) = (identity::<2>(), zeros::<2>(), identity::<2>());
        for (count, n) in (s + 2..=max).enumerate() {
            step[1] = recurrence(n);
            a = before(&a, &step);
            d = before(&d, &step);
            if count as i32 % SLICE != 0 {
                step[1] = recurrence(n - 1);
                e = before(&e, &step);
            }
            last[1][0] = single(3, (2 * (n + s) * (n - s)) as f64 / (n * (n + 1)) as f64);
            d = sum(&d, &before(&e, &last));
            values[n as usize] = a[1].clone();
            slopes[n as usize] = d[1].clone();
            if (count as i32 + 1) % SLICE == 0 { (a, d, e) = (identity(), zeros(), identity()); }
        }
        let first = (1..=s).rev().fold(if s % 2 == 0 { 1.0 } else { -1.0 }, |f, i| f * ((2.0 * i as f64 + 1.0) / (i as f64 + 1.0)));
        Self { s, slices: ((max - s + SLICE - 2) / SLICE).max(1), first, values, slopes }
    }

    pub fn at(&self, b: f64) -> ThirdBodyAt<'_> {
        let (s, second) = (self.s, self.first / (self.s as f64 + 2.0));
        let b2 = b * b;
        let mut roots = vec![[self.first, second * ((2 * s + 3) as f64 - b2)]];
        let mut slopes = vec![[0.0, 2.0 * second * (b2 * b)]];
        for i in 1..self.slices {
            let (last, slope) = (roots[i as usize - 1], slopes[i as usize - 1]);
            let next: [[f64; 2]; 2] = std::array::from_fn(|j| {
                let at = (s + i * SLICE) as usize + j;
                let (v, d) = (self.values[at].each_ref().map(|p| p.value(b)), self.slopes[at].each_ref().map(|p| p.value(b)));
                [v[1] * last[1] + v[0] * last[0], v[1] * slope[1] + v[0] * slope[0] + d[1] * last[1] + d[0] * last[0]]
            });
            roots.push(next.map(|n| n[0]));
            slopes.push(next.map(|n| n[1]));
        }
        ThirdBodyAt { of: self, b, roots, slopes }
    }
}

impl ThirdBodyAt<'_> {
    /// The coefficient for n and its derivative with respect to chi, divided by chi^3.
    pub fn get(&self, n: i32) -> (f64, f64) {
        let ThirdBody { s, slices, .. } = *self.of;
        let (slice, place) = ((n - s) / SLICE, (n - s) % SLICE);
        if slice < slices && place <= 1 { return (self.roots[slice as usize][place as usize], self.slopes[slice as usize][place as usize]); }
        let slice = slice.min(slices - 1) as usize;
        let [v0, v1] = self.of.values[n as usize].each_ref().map(|p| p.value(self.b));
        let [d0, d1] = self.of.slopes[n as usize].each_ref().map(|p| p.value(self.b));
        let ([r0, r1], [s0, s1]) = (self.roots[slice], self.slopes[slice]);
        let add = |sum: f64, a: f64, b: f64| if b != 0.0 { sum + a * b } else { sum };
        (add(v1 * r1, v0, r0), add(add(v1 * s1, v0, s0) + d1 * r1, d0, r0))
    }
}

/// Those of the tesseral harmonics, K_j^(-n-1, s).
pub struct Tesseral { n0: i32, offset: i32, slices: i32, series: Vec<(i32, Polynomial)>, values: Vec<[Polynomial; 4]>, slopes: Vec<[Polynomial; 4]> }

pub struct TesseralAt<'a> { of: &'a Tesseral, chi: f64, roots: Vec<[f64; 4]>, slopes: Vec<[f64; 4]> }

impl Tesseral {
    /// `first` is the smallest n, `terms` the number of terms of the series in e^2 after the first, and `newcomb` gives a Newcomb operator for rho, sigma, n and s.
    pub fn new(max: i32, s: i32, j: i32, first: i32, terms: i32, mut newcomb: impl FnMut(i32, i32, i32, i32) -> f64) -> Self {
        let (offset, min, n0) = (max + 1, -max - 1, -first - 4);
        let series = (0..4.min(n0 - min + 4)).map(|i| {
            let n = n0 - i + 3;
            (n, Polynomial::new((0..=terms).map(|t| newcomb(t + (j - s).max(0), t + (s - j).max(0), n, s)).collect()))
        }).collect();
        let size = n0 - min;
        let empty = || std::array::from_fn(|_| Polynomial::constant(0.0));
        let (mut values, mut slopes) = (vec![empty(); size.max(0) as usize], vec![empty(); size.max(0) as usize]);
        let (zero, one) = (Polynomial::constant(0.0), Polynomial::constant(1.0));
        let mut step = zeros::<4>();
        for i in 0..3 { step[i][i + 1] = one.clone(); }
        let mut change = zeros::<4>();
        let (jf, sf) = (j as f64, s as f64);
        let (mut a, mut d) = (identity::<4>(), zeros::<4>());
        for (count, i) in (min..n0).rev().enumerate() {
            let n = i as f64;
            let r = (2.0 + n + sf) * (2.0 + n - sf);
            let square = (n + 4.0) * (2.0 + n + sf) * (2.0 + n - sf);
            step[3] = [
                single(2, (j * j) as f64 * (n + 2.0) / square), zero.clone(),
                Polynomial::new(vec![0.0, -((n + 3.0) * 2.0 * jf * sf / (r * (n + 4.0))), -((n + 3.0) * (n + 2.0) / r)]),
                single(2, (n + 2.0) * (2.0 * n + 5.0) / r),
            ];
            a = before(&a, &step);
            d = before(&d, &step);
            change[3] = [zero.clone(), single(3, (n + 3.0) * jf * sf / square), zero.clone(), single(2, 1.0)];
            d = sum(&d, &before(&a, &change));
            values[(i + offset) as usize] = a[3].clone();
            slopes[(i + offset) as usize] = d[3].clone();
            if (count as i32 + 1) % SLICE == 0 { (a, d) = (identity(), zeros()); }
        }
        Self { n0, offset, slices: ((size + SLICE - 1) / SLICE).max(1), series, values, slopes }
    }

    pub fn at(&self, e2: f64, chi: f64) -> TesseralAt<'_> {
        let chi2 = chi * chi;
        let (mut roots, mut slopes) = (vec![[0.0; 4]; self.slices as usize], vec![[0.0; 4]; self.slices as usize]);
        for (i, (n, series)) in self.series.iter().enumerate() {
            let (value, slope) = series.value_and_slope(e2);
            let power = powi(chi2, (-n - 1) as i64);
            roots[0][i] = power * value / chi;
            slopes[0][i] = -(*n as f64 + 1.5) * chi2 * roots[0][i] + power * slope / chi;
        }
        for i in 1..self.slices as usize {
            for k in 0..4 {
                let at = (self.n0 - i as i32 * SLICE - k as i32 + 3 + self.offset) as usize;
                (roots[i][k], slopes[i][k]) = self.next(at, chi, &roots[i - 1], &slopes[i - 1]);
            }
        }
        TesseralAt { of: self, chi, roots, slopes }
    }

    fn next(&self, at: usize, chi: f64, roots: &[f64; 4], slopes: &[f64; 4]) -> (f64, f64) {
        let (v, d) = (self.values[at].each_ref().map(|p| p.value(chi)), self.slopes[at].each_ref().map(|p| p.value(chi)));
        (v[3] * roots[3] + v[2] * roots[2] + v[1] * roots[1] + v[0] * roots[0],
            v[3] * slopes[3] + v[2] * slopes[2] + v[1] * slopes[1] + v[0] * slopes[0] + d[3] * roots[3] + d[2] * roots[2] + d[1] * roots[1] + d[0] * roots[0])
    }
}

impl TesseralAt<'_> {
    /// The coefficient for -n - 1 and its derivative with respect to e^2; not numbers below the first n.
    pub fn get(&self, n: i32) -> (f64, f64) {
        let Tesseral { n0, offset, slices, .. } = *self.of;
        if n + n0 + 4 < 0 { return (f64::NAN, f64::NAN); }
        let (slice, place) = ((n + n0 + 4) / SLICE, (n + n0 + 4) % SLICE);
        if slice < slices && place <= 3 { return (self.roots[slice as usize][place as usize], self.slopes[slice as usize][place as usize]); }
        let slice = slice.min(slices - 1) as usize;
        self.of.next((offset - n - 1) as usize, self.chi, &self.roots[slice], &self.slopes[slice])
    }
}
