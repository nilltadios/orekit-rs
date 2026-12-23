//! Zonal harmonics, as `DSSTZonal`.
use super::coefficients::{factorial, g_h, hansen_bound, inclination_bound, q, v, Powers};
use super::{hansen, Auxiliary, Context, Elements, Harmonics};
use crate::math::fast::hypot;
use crate::math::Vector3;

/// For orbits whose eccentricity is about that of the first one, which decides how many terms count.
pub struct Zonal<'a> { field: &'a Harmonics, v: Vec<Vec<f64>>, powers: usize, hansen: Vec<hansen::Zonal> }

/// The averaged potential and its derivatives.
struct Potential { value: f64, a: f64, k: f64, h: f64, alpha: f64, beta: f64, gamma: f64 }

impl<'a> Zonal<'a> {
    /// `pole` is the axis of the Earth in the frame of the orbit; `short` if short-period terms are wanted too.
    pub fn new(field: &'a Harmonics, first: &Auxiliary, mu: f64, pole: Vector3, short: bool) -> Self {
        let powers = powers(field, first, &Context::new(first, mu, field.radius, pole), mu);
        let last = if short { powers.max(short_powers(field)) } else { powers };
        Self { field, v: v(field.degree + 1), powers, hansen: (0..=last).map(|s| hansen::Zonal::new(field.degree as i32, s as i32)).collect() }
    }

    pub fn rates(&self, x: &Auxiliary, mu: f64, pole: Vector3) -> Elements {
        let c = Context::new(x, mu, self.field.radius, pole);
        rates(x, &c, &self.potential(x, &c))
    }

    /// Terms of the difference between osculating and mean elements: a constant one, the factor of the true less the mean longitude, and then the factors of the cosine and
    /// the sine of j times the true longitude for j = 1, 2, ...
    pub fn short_period(&self, x: &Auxiliary, mu: f64, pole: Vector3) -> Vec<Elements> {
        let c = Context::new(x, mu, self.field.radius, pole);
        let u = self.potential(x, &c);
        let n = (mu / x.a.abs()).sqrt() / x.a.abs();
        let one = 1.0 / ((mu * x.a.abs()).sqrt() * n);
        let mut centre = rates(x, &c, &u).map(|r| r / n);
        centre[5] += -3.0 * u.value * one;
        let fourier = self.fourier(x, &c);
        let rho_sigma = rho_sigma(x, fourier.len() - 1);
        let mut constant = [0.0; 6];
        let mut all = vec![constant, centre];
        for j in 1..fourier.len() {
            let terms = self.terms(x, &c, &u, one, &fourier, j);
            for i in 0..6 { constant[i] -= terms[0][i] * rho_sigma[j][0] + terms[1][i] * rho_sigma[j][1]; }
            all.extend(terms);
        }
        all[0] = constant;
        all
    }

    /// Factors of the cosine and the sine of j times the true longitude; `one` is 1 / (n^2 a^2).
    fn terms(&self, x: &Auxiliary, c: &Context, u: &Potential, one: f64, fourier: &[[[f64; 7]; 2]], j: usize) -> [Elements; 2] {
        let (degree, last) = (self.field.degree, fourier.len() - 1);
        let at = |j: usize| (fourier[j][0][0], fourier[j][1][0]);
        let u0 = u.value;
        let (h, k, chi) = (x.h, x.k, c.chi);
        let hk = h * k;
        let kk_hh = k * k - h * h;
        let half = kk_hh / 2.0;
        let (mut by_cos, mut by_sin) = ([0.0; 6], [0.0; 6]);
        let mut add = |cos: [f64; 4], sin: [f64; 4]| for (i, slot) in [0, 1, 2, 5].into_iter().enumerate() {
            by_cos[slot] += cos[i];
            by_sin[slot] += sin[i];
        };
        if j == 1 {
            let (c, s) = at(1);
            let c1 = 4.0 * k * u0 - hk * c + half * s;
            let c2 = 4.0 * h * u0 + half * c + hk * s;
            let c3 = (k * c + h * s) / 4.0;
            let c4 = (8.0 * u0 - h * c + k * s) / 4.0;
            add([c1, c4, -c3, -(c2 / 2.0)], [c2, c3, c4, c1 / 2.0]);
        }
        if j == 2 {
            let (c1, c2, c3, c4) = (kk_hh * u0, 2.0 * hk * u0, h * u0 / 2.0, k * u0 / 2.0);
            add([c1, c4, -c3, -(c2 / 2.0)], [c2, c3, c4, c1 / 2.0]);
        }
        if j + 3 <= 2 * degree && j + 2 < last {
            let ((c, s), n) = (at(j + 2), (j + 2) as f64);
            let c1 = n * (-hk * c + half * s);
            let c2 = n * (half * c + hk * s);
            let c3 = n * (k * c + h * s) / 4.0;
            let c4 = n * (h * c - k * s) / 4.0;
            add([c1, -c4, -c3, -(c2 / 2.0)], [-c2, -c3, c4, -c1 / 2.0]);
        }
        if j + 2 <= 2 * degree && j + 1 < last {
            let ((c, s), n) = (at(j + 1), (j + 1) as f64);
            let c1 = 2.0 * n * (-h * c + k * s);
            let c2 = 2.0 * n * (k * c + h * s);
            add([c1, n * s, -(n * c), -(c2 / 2.0)], [-c2, -(n * c), -(n * s), -c1 / 2.0]);
        }
        if j >= 2 && j <= 2 * degree && j - 1 < last {
            let ((c, s), n) = (at(j - 1), (j - 1) as f64);
            let c1 = 2.0 * n * (h * c + k * s);
            let c2 = 2.0 * n * (k * c - h * s);
            add([c1, n * s, n * c, c2 / 2.0], [-c2, -(n * c), n * s, c1 / 2.0]);
        }
        if j >= 3 && j <= 2 * degree + 1 && j - 2 < last {
            let ((c, s), n) = (at(j - 2), (j - 2) as f64);
            let c1 = n * (hk * c + half * s);
            let c2 = n * (-half * c + hk * s);
            let c3 = n * (k * c - h * s) / 4.0;
            let c4 = n * (h * c + k * s) / 4.0;
            let c5 = n * (half * c - hk * s);
            add([c1, c4, c3, c5 / 2.0], [c2, -c3, c4, c1 / 2.0]);
        }
        let chi_one = chi * one;
        let first = chi * c.chi2 * (x.a * one);
        let scale = [first, chi_one, chi_one, 1.0, 1.0, chi_one * chi / (chi + 1.0)];
        for i in 0..6 {
            by_cos[i] *= scale[i];
            by_sin[i] *= scale[i];
        }
        if j < 2 * degree && j < last {
            let [[c0, ca, ch, ck, cal, cbe, cga], [s0, sa, sh, sk, sal, sbe, sga]] = fourier[j];
            let (n, b2) = (j as f64, x.b * x.b);
            let half_c = chi_one * x.c / 2.0;
            let size = first * (3.0 - b2) * n;
            // both parts are alike, up to the signs of what comes from the other part
            let part = |out: &mut Elements, [a, h_, k_, al, be, ga]: [f64; 6], own: f64, other: f64| {
                let ag = c.alpha * ga - c.gamma * al;
                let ab = c.alpha * be - c.beta * al;
                let bg = c.beta * ga - c.gamma * be;
                let hk = h * k_ - k * h_;
                let last = x.p * ag - x.q * bg;
                out[0] += size * other;
                out[1] -= chi_one * (h * last + b2 * h_ - 1.5 * k * n * other);
                out[2] += chi_one * (k * last + b2 * k_ + 1.5 * h * n * other);
                let rest = hk - ab - n * other;
                out[3] = half_c * (-ag + x.q * rest);
                out[4] = half_c * (-bg + x.p * rest);
                out[5] += one * (-2.0 * x.a * a + (h * h_ + k * k_) / (chi + 1.0) + chi * last - 3.0 * own);
            };
            part(&mut by_cos, [ca, ch, ck, cal, cbe, cga], c0, s0);
            part(&mut by_sin, [sa, sh, sk, sal, sbe, sga], s0, -c0);
        }
        [by_cos, by_sin]
    }

    /// Fourier coefficients by the true longitude: for each j those of the cosine and the sine, and of each the value and the derivatives with respect to a, h, k, alpha, beta and gamma.
    fn fourier(&self, x: &Auxiliary, c: &Context) -> Vec<[[f64; 7]; 2]> {
        let degree = self.field.degree;
        let most = short_powers(self.field);
        let chi3 = c.chi * c.chi2;
        let (hx, kx) = (x.h * chi3, x.k * chi3);
        let q = q(c.gamma, degree, degree);
        let ratio = ratios(c.r_a, degree);
        let hansen: Vec<_> = self.hansen[..=most].iter().map(|h| h.at(c.chi)).collect();
        let (kh, ab) = (Powers::new(x.k, x.h, degree + 1), Powers::new(c.alpha, c.beta, 2 * degree + 1));
        let mut all = vec![[[0.0; 7]; 2]; 2 * degree + 2];
        for (j, sums) in all.iter_mut().enumerate().skip(1) {
            // terms with K^s and (alpha + i beta)^m; `opposite` if one of the two is conjugate, and `sign` is that of the cosine
            let mut add = |s: usize, n: usize, m: usize, opposite: bool, sign: f64| {
                if (n + m) % 2 != 0 { return; }
                let product = |[c, s]: [f64; 2], [ca, sa]: [f64; 2]| if opposite { [c * sa - s * ca, c * ca + s * sa] } else { [c * sa + s * ca, c * ca - s * sa] };
                let (si, mi) = (s as i32, m as i32);
                let value = product(kh.get(si), ab.get(mi));
                let (by_h, by_k) = (product(kh.by_h(si), ab.get(mi)), product(kh.by_k(si), ab.get(mi)));
                let (by_alpha, by_beta) = (product(kh.get(si), ab.by_k(mi)), product(kh.get(si), ab.by_h(mi)));
                let (kns, slope) = hansen[s].get(n as i32);
                let l = ratio[n] * self.v[n][m];
                let c0 = if m == 0 { 1.0 } else { 2.0 } * -self.field.c[n][0];
                let c1 = c0 * (l * q[n][m]);
                let c2 = c1 * kns;
                for p in 0..2 {
                    let whole = c2 * value[p];
                    let terms = [whole, whole * (n + 1) as f64, c1 * (kns * by_h[p] + value[p] * hx * slope), c1 * (kns * by_k[p] + value[p] * kx * slope),
                        c2 * by_alpha[p], c2 * by_beta[p], if n == m { 0.0 } else { c0 * (l * q[n][m + 1]) * kns * value[p] }];
                    for (sum, t) in sums[p].iter_mut().zip(terms) { *sum += if p == 0 { sign * t } else { t }; }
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
                for (i, s) in sum.iter_mut().enumerate() { *s *= if i == 1 { c.mu_a / (j as f64 * x.a) } else { -c.mu_a / j as f64 }; }
            }
        }
        all
    }
}

/// Largest power of the eccentricity in short-period terms.
fn short_powers(field: &Harmonics) -> usize { 4.min(field.degree - 1) }

/// Mean values of the cosine and the sine of -j times the true longitude, for j up to `last`.
pub(super) fn rho_sigma(x: &Auxiliary, last: usize) -> Vec<[f64; 2]> {
    let powers = Powers::new(x.k, x.h, last);
    let b = 1.0 / (1.0 + x.b);
    let mut power = 1.0;
    let mut all = vec![[0.0; 2]];
    for j in 1..=last {
        power *= -b;
        all.push(powers.get(j as i32).map(|p| (1.0 + j as f64 * x.b) * power * p));
    }
    all
}

fn rates(x: &Auxiliary, c: &Context, u: &Potential) -> Elements {
    let ag = c.alpha * u.gamma - c.gamma * u.alpha;
    let bg = c.beta * u.gamma - c.gamma * u.beta;
    let last = (x.p * ag - x.q * bg) * c.o_ab;
    [0.0, -c.b_a * u.h - x.h * last, c.b_a * u.k + x.k * last, -c.c_2ab * ag, -c.c_2ab * bg,
        -c.ax2_a * u.a + c.b_ab1 * (x.h * u.h + x.k * u.k) + last]
}

impl Zonal<'_> {
    fn potential(&self, x: &Auxiliary, c: &Context) -> Potential {
        let degree = self.field.degree;
        let chi3 = c.chi * c.chi2;
        let gs = g_h([x.k, x.h], [c.alpha, c.beta], self.powers);
        let q = q(c.gamma, degree, self.powers);
        let ratio = ratios(c.r_a, degree);
        let mut u = Potential { value: 0.0, a: 0.0, k: 0.0, h: 0.0, alpha: 0.0, beta: 0.0, gamma: 0.0 };
        for s in 0..=self.powers {
            let hansen = self.hansen[s].at(c.chi);
            let g = gs[s][0];
            let (mut by_h, mut by_k, mut by_alpha, mut by_beta) = (0.0, 0.0, 0.0, 0.0);
            if s > 0 {
                let [g, h] = gs[s - 1].map(|x| s as f64 * x);
                by_h = c.beta * g - c.alpha * h;
                by_k = c.alpha * g + c.beta * h;
                by_alpha = x.k * g - x.h * h;
                by_beta = x.h * g + x.k * h;
            }
            let twice = if s == 0 { 1.0 } else { 2.0 };
            for n in (s + 2..=degree).step_by(2) {
                let (kns, slope) = hansen.get(n as i32);
                let c0 = twice * ratio[n] * self.v[n][s] * -self.field.c[n][0];
                let c1 = c0 * q[n][s];
                let c2 = c1 * kns;
                u.value += c2 * g;
                u.a += c2 * g * (n + 1) as f64;
                u.k += c1 * (kns * by_k + x.k * chi3 * g * slope);
                u.h += c1 * (kns * by_h + x.h * chi3 * g * slope);
                u.alpha += c2 * by_alpha;
                u.beta += c2 * by_beta;
                u.gamma += c0 * kns * q[n][s + 1] * g;
            }
        }
        Potential { value: -c.mu_a * u.value, a: u.a * c.mu_a / x.a, k: u.k * -c.mu_a, h: u.h * -c.mu_a, alpha: u.alpha * -c.mu_a, beta: u.beta * -c.mu_a, gamma: u.gamma * -c.mu_a }
    }
}

/// Powers of the Earth's radius over the semi-major axis.
pub(super) fn ratios(ratio: f64, degree: usize) -> Vec<f64> {
    let mut all = vec![1.0];
    for i in 0..degree { all.push(ratio * all[i]); }
    all
}

/// The largest power of the eccentricity that counts.
fn powers(field: &Harmonics, x: &Auxiliary, c: &Context, mu: f64) -> usize {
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
