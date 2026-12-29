//! Zonal harmonics, as `DSSTZonal`.
use super::coefficients::{factorial, g_h, hansen_bound, inclination_bound, q, v, Powers};
use super::term::Term;
use super::field::Field;
use super::{hansen, Auxiliary, Context, Harmonics};
use crate::math::fast::hypot;
use crate::math::gradient::Triple;
use crate::time::Epoch;

/// For orbits whose eccentricity is about that of the first one, which decides how many terms count.
pub struct Zonal<'a> { pub(super) field: Field<'a>, v: Vec<Vec<f64>>, pub(super) powers: usize, hansen: Vec<hansen::Zonal>,
    /// The highest power of the eccentricity for which there are derivatives.
    pub(super) reach: usize }

/// The averaged potential and its derivatives.
struct Potential<T> { value: T, a: T, k: T, h: T, alpha: T, beta: T, gamma: T }

impl<'a> Zonal<'a> {
    /// `pole` is the axis of the Earth in the frame of the orbit; `short` if short-period terms are wanted too.
    pub fn new(field: &'a Harmonics, date: Epoch, first: &Auxiliary, mu: f64, pole: Triple<f64>, short: bool) -> Self {
        let mut field = Field::new(field);
        field.at(date, |_| true);
        let powers = powers(&field, first, &Context::new(first, mu, field.radius, pole), mu);
        let last = if short { powers.max(short_powers(&field)) } else { powers };
        Self { v: v(field.degree + 1), powers, reach: last, hansen: (0..=last).map(|s| hansen::Zonal::new(field.degree as i32, s as i32)).collect(), field }
    }

    pub(crate) fn rates<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, pole: Triple<T>) -> [T; 6] {
        self.field.at(date, |m| m == 0);
        let c = Context::new(x, mu, self.field.radius, pole);
        rates(x, &c, &self.potential(x, &c))
    }

    /// Terms of the difference between osculating and mean elements: a constant one, the factor of the true less the mean longitude, and then the factors of the cosine and
    /// the sine of j times the true longitude for j = 1, 2, ...
    pub(crate) fn short_period<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, pole: Triple<T>) -> Vec<[T; 6]> {
        self.field.at(date, |m| m == 0);
        let c = Context::new(x, mu, self.field.radius, pole);
        let u = self.potential(x, &c);
        let n = x.mean_motion(mu);
        let one = ((x.a.abs() * mu).sqrt() * n).inverse();
        let mut centre = rates(x, &c, &u).map(|r| r / n);
        centre[5] = centre[5] + T::either(|| u.value * -3.0 * one, || one * u.value * 2.0 * -1.5);
        let fourier = self.fourier(x, &c);
        let rho_sigma = rho_sigma(x, fourier.len() - 1);
        let mut constant = [T::ZERO; 6];
        let mut all = vec![constant, centre];
        for j in 1..fourier.len() {
            let terms = self.terms(x, &c, &u, one, &fourier, j);
            for i in 0..6 { constant[i] = constant[i] - (terms[0][i] * rho_sigma[j][0] + terms[1][i] * rho_sigma[j][1]); }
            all.extend(terms);
        }
        all[0] = constant;
        all
    }

    /// Factors of the cosine and the sine of j times the true longitude; `one` is 1 / (n^2 a^2).
    fn terms<T: Term>(&self, x: &Auxiliary<T>, c: &Context<T>, u: &Potential<T>, one: T, fourier: &[[[T; 7]; 2]], j: usize) -> [[T; 6]; 2] {
        let (degree, last) = (self.field.degree, fourier.len() - 1);
        let at = |j: usize| (fourier[j][0][0], fourier[j][1][0]);
        let u0 = u.value;
        let (h, k, chi) = (x.h, x.k, c.chi);
        let hk = h * k;
        let kk_hh = k * k - h * h;
        let half = kk_hh / 2.0;
        let (mut by_cos, mut by_sin) = ([T::ZERO; 6], [T::ZERO; 6]);
        let mut add = |cos: [T; 4], sin: [T; 4]| for (i, slot) in [0, 1, 2, 5].into_iter().enumerate() {
            by_cos[slot] = by_cos[slot] + cos[i];
            by_sin[slot] = by_sin[slot] + sin[i];
        };
        if j == 1 {
            let (c, s) = at(1);
            let c1 = k * 4.0 * u0 - hk * c + half * s;
            let c2 = h * 4.0 * u0 + half * c + hk * s;
            let c3 = (k * c + h * s) / 4.0;
            let c4 = (u0 * 8.0 - h * c + k * s) / 4.0;
            add([c1, c4, -c3, -(c2 / 2.0)], [c2, c3, c4, c1 / 2.0]);
        }
        if j == 2 {
            let (c1, c2, c3, c4) = (kk_hh * u0, hk * 2.0 * u0, h * u0 / 2.0, k * u0 / 2.0);
            add([c1, c4, -c3, -(c2 / 2.0)], [c2, c3, c4, c1 / 2.0]);
        }
        if j + 3 <= 2 * degree && j + 2 < last {
            let ((c, s), n) = (at(j + 2), (j + 2) as f64);
            let c1 = (-hk * c + half * s) * n;
            let c2 = (half * c + hk * s) * n;
            let c3 = (k * c + h * s) * n / 4.0;
            let c4 = (h * c - k * s) * n / 4.0;
            add([c1, -c4, -c3, -(c2 / 2.0)], [-c2, -c3, c4, -c1 / 2.0]);
        }
        if j + 2 <= 2 * degree && j + 1 < last {
            let ((c, s), n) = (at(j + 1), (j + 1) as f64);
            let c1 = (-h * c + k * s) * (2.0 * n);
            let c2 = (k * c + h * s) * (2.0 * n);
            add([c1, s * n, -(c * n), -(c2 / 2.0)], [-c2, -(c * n), -(s * n), -c1 / 2.0]);
        }
        if j >= 2 && j <= 2 * degree && j - 1 < last {
            let ((c, s), n) = (at(j - 1), (j - 1) as f64);
            let c1 = (h * c + k * s) * (2.0 * n);
            let c2 = (k * c - h * s) * (2.0 * n);
            add([c1, s * n, c * n, c2 / 2.0], [-c2, -(c * n), s * n, c1 / 2.0]);
        }
        if j >= 3 && j <= 2 * degree + 1 && j - 2 < last {
            let ((c, s), n) = (at(j - 2), (j - 2) as f64);
            let c1 = (hk * c + half * s) * n;
            let c2 = (-half * c + hk * s) * n;
            let c3 = (k * c - h * s) * n / 4.0;
            let c4 = (h * c + k * s) * n / 4.0;
            let c5 = (half * c - hk * s) * n;
            add([c1, c4, c3, c5 / 2.0], [c2, -c3, c4, c1 / 2.0]);
        }
        let chi_one = chi * one;
        let first = chi * c.chi2 * (x.a * one);
        let scale = [first, chi_one, chi_one, T::ONE, T::ONE, chi_one * chi / (chi + T::ONE)];
        for i in 0..6 {
            by_cos[i] = by_cos[i] * scale[i];
            by_sin[i] = by_sin[i] * scale[i];
        }
        if j < 2 * degree && j < last {
            let [[c0, ca, ch, ck, cal, cbe, cga], [s0, sa, sh, sk, sal, sbe, sga]] = fourier[j];
            let (n, b2) = (j as f64, x.b * x.b);
            let half_c = chi_one * x.c / 2.0;
            let size = first * (T::constant(3.0) - b2) * n;
            // both parts are alike, up to the signs of what comes from the other part
            let part = |out: &mut [T; 6], [a, h_, k_, al, be, ga]: [T; 6], own: T, other: T| {
                let ag = c.alpha * ga - c.gamma * al;
                let ab = c.alpha * be - c.beta * al;
                let bg = c.beta * ga - c.gamma * be;
                let hk = h * k_ - k * h_;
                let last = x.p * ag - x.q * bg;
                out[0] = out[0] + size * other;
                out[1] = out[1] - chi_one * (h * last + b2 * h_ - k * 1.5 * n * other);
                out[2] = out[2] + chi_one * (k * last + b2 * k_ + h * 1.5 * n * other);
                let rest = hk - ab - other * n;
                out[3] = half_c * (-ag + x.q * rest);
                out[4] = half_c * (-bg + x.p * rest);
                out[5] = out[5] + one * (x.a * -2.0 * a + (h * h_ + k * k_) / (chi + T::ONE) + chi * last - own * 3.0);
            };
            part(&mut by_cos, [ca, ch, ck, cal, cbe, cga], c0, s0);
            part(&mut by_sin, [sa, sh, sk, sal, sbe, sga], s0, -c0);
        }
        [by_cos, by_sin]
    }

    /// Fourier coefficients by the true longitude: for each j those of the cosine and the sine, and of each the value and the derivatives with respect to a, h, k, alpha, beta and gamma.
    fn fourier<T: Term>(&self, x: &Auxiliary<T>, c: &Context<T>) -> Vec<[[T; 7]; 2]> {
        let degree = self.field.degree;
        let most = short_powers(&self.field);
        let chi3 = c.chi * c.chi2;
        let (hx, kx) = (x.h * chi3, x.k * chi3);
        let q = q(c.gamma, degree, degree);
        let ratio = ratios(c.r_a, degree);
        let hansen: Vec<_> = self.hansen[..=most].iter().map(|h| h.at(c.chi)).collect();
        let (kh, ab) = (Powers::new(x.k, x.h, degree + 1), Powers::new(c.alpha, c.beta, 2 * degree + 1));
        let mut all = vec![[[T::ZERO; 7]; 2]; 2 * degree + 2];
        for (j, sums) in all.iter_mut().enumerate().skip(1) {
            // terms with K^s and (alpha + i beta)^m; `opposite` if one of the two is conjugate, and `sign` is that of the cosine
            let mut add = |s: usize, n: usize, m: usize, opposite: bool, sign: f64| {
                if (n + m) % 2 != 0 { return; }
                let product = |[c, s]: [T; 2], [ca, sa]: [T; 2]| if opposite { [c * sa - s * ca, c * ca + s * sa] } else { [c * sa + s * ca, c * ca - s * sa] };
                let (si, mi) = (s as i32, m as i32);
                let value = product(kh.get(si), ab.get(mi));
                let (by_h, by_k) = (product(kh.by_h(si), ab.get(mi)), product(kh.by_k(si), ab.get(mi)));
                let (by_alpha, by_beta) = (product(kh.get(si), ab.by_k(mi)), product(kh.get(si), ab.by_h(mi)));
                let (kns, slope) = hansen[s].get(n as i32);
                let l = ratio[n] * self.v[n][m];
                let c0 = if m == 0 { 1.0 } else { 2.0 } * -self.field.c[n][0];
                let c1 = l * q[n][m] * c0;
                let c2 = c1 * kns;
                for p in 0..2 {
                    let whole = c2 * value[p];
                    let terms = [whole, whole * (n + 1) as f64, c1 * (kns * by_h[p] + value[p] * hx * slope), c1 * (kns * by_k[p] + value[p] * kx * slope),
                        c2 * by_alpha[p], c2 * by_beta[p], if n == m { T::ZERO } else { l * q[n][m + 1] * c0 * kns * value[p] }];
                    for (sum, t) in sums[p].iter_mut().zip(terms) { *sum = *sum + if p == 0 { t * sign } else { t }; }
                }
            };
            if j < degree {
                for s in j..=most.min(degree - 1) { for n in s + 1..=degree { add(s, n, s - j, true, 1.0); } }
                for s in 0..=most.min(degree - j) { for n in (j + s).max(j + 1)..=degree { add(s, n, j + s, true, -1.0); } }
                for s in 1..=most.min(j) { for n in j + 1..=degree { add(s, n, j - s, false, -1.0); } }
            }
            if (2..=degree).contains(&j) {
                add(0, j, j, true, -1.0);
                for s in 1..=most.min(j - 1) { add(s, j, j - s, false, -1.0); }
            }
            if j >= 3 && j < 2 * degree {
                let top = degree.min(j - 1);
                let middle = j / 2;
                let low = (j - top..=most.min(middle - 1)).flat_map(|s| (j - s..=top).map(move |n| (s, n)));
                let high = (middle..=most.min(top - 1)).flat_map(|s| (s + 1..=top).map(move |n| (s, n)));
                // Orekit takes them in this order
                if j % 2 == 0 { for (s, n) in low.chain(high) { add(s, n, j - s, false, -1.0); } } else { for (s, n) in high.chain(low) { add(s, n, j - s, false, -1.0); } }
            }
            for sum in sums.as_flattened_mut().chunks_mut(7) {
                for (i, s) in sum.iter_mut().enumerate() { *s = *s * if i == 1 { c.mu_a / (x.a * j as f64) } else { -c.mu_a / j as f64 }; }
            }
        }
        all
    }
}

/// Largest power of the eccentricity in short-period terms.
fn short_powers(field: &Harmonics) -> usize { 4.min(field.degree - 1) }

/// Mean values of the cosine and the sine of -j times the true longitude, for j up to `last`.
pub(super) fn rho_sigma<T: Term>(x: &Auxiliary<T>, last: usize) -> Vec<[T; 2]> {
    let powers = Powers::new(x.k, x.h, last);
    let b = (x.b + T::ONE).inverse();
    let mut power = T::ONE;
    let mut all = vec![[T::ZERO; 2]];
    for j in 1..=last {
        power = power * -b;
        all.push(powers.get(j as i32).map(|p| power * (x.b * j as f64 + T::ONE) * p));
    }
    all
}

fn rates<T: Term>(x: &Auxiliary<T>, c: &Context<T>, u: &Potential<T>) -> [T; 6] {
    let ag = c.alpha * u.gamma - c.gamma * u.alpha;
    let bg = c.beta * u.gamma - c.gamma * u.beta;
    let last = (x.p * ag - x.q * bg) * c.o_ab;
    let (by_a, by_e) = (-c.ax2_a * u.a, c.b_ab1 * (x.h * u.h + x.k * u.k));
    [T::ZERO, -c.b_a * u.h - x.h * last, c.b_a * u.k + x.k * last, -c.c_2ab * ag, -c.c_2ab * bg, T::either(|| by_a + by_e + last, || last + by_a + by_e)]
}

impl Zonal<'_> {
    fn potential<T: Term>(&self, x: &Auxiliary<T>, c: &Context<T>) -> Potential<T> {
        let degree = self.field.degree;
        let chi3 = c.chi * c.chi2;
        let gs = g_h([x.k, x.h], [c.alpha, c.beta], self.powers);
        let q = q(c.gamma, degree, self.powers);
        let ratio = ratios(c.r_a, degree);
        let mut u = Potential { value: T::ZERO, a: T::ZERO, k: T::ZERO, h: T::ZERO, alpha: T::ZERO, beta: T::ZERO, gamma: T::ZERO };
        for s in 0..=self.powers {
            let hansen = self.hansen[s].at(c.chi);
            let g = gs[s][0];
            let (mut by_h, mut by_k, mut by_alpha, mut by_beta) = (T::ZERO, T::ZERO, T::ZERO, T::ZERO);
            if s > 0 {
                let [g, h] = gs[s - 1].map(|x| x * s as f64);
                by_h = c.beta * g - c.alpha * h;
                by_k = c.alpha * g + c.beta * h;
                by_alpha = x.k * g - x.h * h;
                by_beta = x.h * g + x.k * h;
            }
            let twice = if s == 0 { 1.0 } else { 2.0 };
            for n in (s + 2..=degree).step_by(2) {
                let (kns, slope) = hansen.get(n as i32);
                let c0 = ratio[n] * twice * self.v[n][s] * -self.field.c[n][0];
                let c1 = c0 * q[n][s];
                let c2 = c1 * kns;
                let whole = c2 * g;
                // the part by the eccentricity
                let by_e = |e: T| T::either(|| e * chi3 * g * slope, || e * chi3 * slope * g);
                u.value = u.value + whole;
                u.a = u.a + whole * (n + 1) as f64;
                u.k = u.k + c1 * (kns * by_k + by_e(x.k));
                u.h = u.h + c1 * (kns * by_h + by_e(x.h));
                u.alpha = u.alpha + c2 * by_alpha;
                u.beta = u.beta + c2 * by_beta;
                u.gamma = u.gamma + c0 * kns * q[n][s + 1] * g;
            }
        }
        Potential { value: -c.mu_a * u.value, a: T::either(|| u.a * c.mu_a / x.a, || u.a * (c.mu_a / x.a)), k: u.k * -c.mu_a, h: u.h * -c.mu_a, alpha: u.alpha * -c.mu_a, beta: u.beta * -c.mu_a, gamma: u.gamma * -c.mu_a }
    }
}

/// Powers of the Earth's radius over the semi-major axis.
pub(super) fn ratios<T: Term>(ratio: T, degree: usize) -> Vec<T> {
    let mut all = vec![T::ONE];
    for i in 0..degree { all.push(ratio * all[i]); }
    all
}

/// The largest power of the eccentricity that counts.
fn powers(field: &Harmonics, x: &Auxiliary, c: &Context<f64>, mu: f64) -> usize {
    /// Smallest term that counts.
    const TOLERANCE: f64 = 1e-4;
    let degree = field.degree as i32;
    if degree == 2 { return 0; }
    let up = 2.0 * x.a / field.radius;
    let (e, chi) = (f64::max(0.0025, x.e / 2.0), c.chi2 / 2.0);
    let mut size = mu / x.a;
    let (mut e_power, mut chi_power, mut half_power) = (vec![1.0], vec![c.chi], vec![1.0]);
    for i in 0..degree as usize {
        e_power.push(e_power[i] * e);
        chi_power.push(chi_power[i] * chi);
        half_power.push(half_power[i] * 0.5);
        size /= up;
    }
    let mut powers = 0;
    let mut n = degree;
    loop {
        for m in 0..=n.min(field.order as i32) {
            let (cnm, snm) = (field.c[n as usize][m as usize], field.s[n as usize][m as usize]);
            let coefficient = hypot(cnm, snm);
            if coefficient == 0.0 { break; }
            let mut last = 0.0;
            let mut half = (n - powers - 1) / 2;
            let mut l = n - 2 * half;
            let mut term;
            loop {
                let factorials = factorial(half) * factorial(half + l);
                let bound = hansen_bound(c.chi2, chi_power[l as usize], n, l);
                term = if m < l {
                    coefficient * size * (factorial(n - l) / factorial(n - m)) * (factorial(n + l) / factorials) * e_power[l as usize] * bound
                        * (inclination_bound(c.gamma, n, l, m, 1) + inclination_bound(c.gamma, n, l, m, -1))
                } else {
                    coefficient * size * (factorial(n + m) / factorials) * e_power[l as usize] * half_power[(m - l) as usize] * bound
                        * (inclination_bound(c.gamma, n, m, l, 1) + inclination_bound(c.gamma, n, m, l, -1))
                };
                if term >= TOLERANCE { powers = l; } else if term < last { break; }
                last = term;
                l += 2;
                half -= 1;
                if l >= n { break; }
            }
            if term >= TOLERANCE { return powers.min(degree - 2) as usize; }
        }
        size *= up;
        n -= 1;
        if n <= powers + 2 { return powers.min(degree - 2) as usize; }
    }
}
