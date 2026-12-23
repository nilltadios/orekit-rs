//! Attraction of the Moon or the Sun, as `DSSTThirdBody`.
use super::coefficients::{self, factorial, g_h, hansen_bound, q, v, value_and_slope, Powers};
use super::zonal::ratios;
use super::term::Term;
use super::{hansen, Auxiliary};
use crate::math::gradient::Triple;
use crate::math::polynomial::Polynomial;
use crate::math::Vector3;
use std::collections::HashMap;

/// Highest power of the ratio of distances that Orekit has.
const MAX_POWER: usize = 22;
/// Largest power of the eccentricity in short-period terms.
const SHORT_POWERS: usize = 4;

/// For orbits of about the size and shape of the first one, which decide how many terms count.
pub struct ThirdBody { gm: f64, powers: usize, e_powers: usize, v: Vec<Vec<f64>>, hansen: Vec<hansen::ThirdBody>, jacobi: HashMap<[i32; 3], Polynomial> }

impl ThirdBody {
    /// `body` is where the body is in the frame of the orbit at the start.
    pub fn new(gm: f64, first: &Auxiliary, body: Vector3) -> Self {
        let (powers, e_powers) = truncation(gm, first, body.norm());
        Self { gm, powers, e_powers, v: v(MAX_POWER), hansen: (0..=e_powers).map(|s| hansen::ThirdBody::new(MAX_POWER as i32, s as i32)).collect(), jacobi: HashMap::new() }
    }

    pub(crate) fn rates<T: Term>(&self, x: &Auxiliary<T>, mu: f64, body: Vector3) -> [T; 6] {
        let c = Context::new(x, self.gm, mu, body);
        let u = self.potential(x, &c, &self.q(&c));
        let ag = c.alpha * u.gamma - c.gamma * u.alpha;
        let bg = c.beta * u.gamma - c.gamma * u.beta;
        let last = (x.p * ag - x.q * bg) * c.o_ab;
        let (by_a, by_e) = (c.m2a_a * u.a, c.b_ab1 * (x.h * u.h + x.k * u.k));
        [T::ZERO, -c.b_a * u.h - x.h * last, c.b_a * u.k + x.k * last, c.c_2ab * ag, c.c_2ab * bg, T::either(|| by_a + by_e + last, || last + by_a + by_e)]
    }

    fn q<T: Term>(&self, c: &Context<T>) -> Vec<Vec<T>> { q(c.gamma, self.powers, self.e_powers.max(SHORT_POWERS)) }

    fn potential<T: Term>(&self, x: &Auxiliary<T>, c: &Context<T>, q: &[Vec<T>]) -> Potential<T> {
        let gs = g_h([x.k, x.h], [c.alpha, c.beta], self.e_powers);
        let ratio = ratios(x.a / c.r, self.powers);
        let mut u = Potential { value: T::ZERO, a: T::ZERO, k: T::ZERO, h: T::ZERO, alpha: T::ZERO, beta: T::ZERO, gamma: T::ZERO };
        for s in 0..=self.e_powers {
            let hansen = self.hansen[s].at(x.b);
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
            for n in (s..=self.powers).step_by(2).filter(|&n| n >= 2) {
                let (kns, slope) = hansen.get(n as i32);
                let c0 = ratio[n] * twice * self.v[n][s];
                let c1 = c0 * q[n][s];
                let c2 = c1 * kns;
                let next = if n == s { T::ZERO } else { q[n][s + 1] };
                u.value = u.value + c2 * g;
                u.a = u.a + c2 * n as f64 * g;
                u.h = u.h + c1 * (kns * by_h + c.h_chi3 * g * slope);
                u.k = u.k + c1 * (kns * by_k + c.k_chi3 * g * slope);
                u.alpha = u.alpha + c2 * by_alpha;
                u.beta = u.beta + c2 * by_beta;
                u.gamma = u.gamma + c0 * kns * next * g;
            }
        }
        Potential { value: u.value * c.size, a: T::either(|| u.a * c.size / x.a, || u.a * (c.size / x.a)), k: u.k * c.size, h: u.h * c.size, alpha: u.alpha * c.size, beta: u.beta * c.size, gamma: u.gamma * c.size }
    }

    /// Terms of the difference between osculating and mean elements: a constant one, and then the factors of the cosine and the sine of j times the eccentric longitude
    /// for j = 1, 2, ...
    pub(crate) fn short_period<T: Term>(&mut self, x: &Auxiliary<T>, mu: f64, body: Vector3) -> Vec<[T; 6]> {
        let c = Context::new(x, self.gm, mu, body);
        let q = self.q(&c);
        let u = self.potential(x, &c, &q);
        let (mut fourier, by_longitude) = self.fourier(x, &c, &q);
        let last = self.powers + 1;
        // derivatives with respect to the mean longitude, zero out of range
        let slope = |j: usize| if j >= 1 && j < last { by_longitude[j] } else { [T::ZERO; 2] };
        let constant = x.k * by_longitude[1][0] / 2.0 + x.h * by_longitude[1][1] / 2.0;
        for (j, [cos, sin]) in fourier.iter_mut().enumerate().skip(1) {
            let ([c0, s0], [c2, s2]) = (slope(j - 1), slope(j + 1));
            cos[2] = cos[2] - (s0 - s2) / 2.0;
            cos[3] = cos[3] - (c0 + c2) / 2.0;
            sin[2] = sin[2] + (c0 - c2) / 2.0;
            sin[3] = sin[3] - (s0 + s2) / 2.0;
            if j == 1 {
                let u = [u.value, u.a, u.k, u.h, u.alpha, u.beta, u.gamma];
                for i in 0..7 {
                    cos[i] = cos[i] + if i == 3 { -(x.h * u[3] + u[0] + constant) } else { -x.h * u[i] };
                    sin[i] = sin[i] + if i == 2 { x.k * u[2] + u[0] + constant } else { x.k * u[i] };
                }
            }
        }

        let n = x.mean_motion(mu);
        let ax2 = -c.m2a_a / n;
        let (b_a, o_ab, c_2ab, b_ab1) = (c.b_a / n, c.o_ab / n, -c.c_2ab / n, c.b_ab1 / n);
        let to_longitude = T::either(|| (c.big_a * n).under(-3.0), || (c.big_a * n / -3.0).inverse());
        let mut all = vec![[T::ZERO; 6]];
        for (j, parts) in fourier.iter().enumerate().skip(1) {
            for (&[value, a, k, h, alpha, beta, gamma], l) in parts.iter().zip(slope(j)) {
                let ag = c.alpha * gamma - c.gamma * alpha;
                let ab = c.alpha * beta - c.beta * alpha;
                let bg = c.beta * gamma - c.gamma * beta;
                let hk = x.h * k - x.k * h;
                let last = (x.p * ag - x.q * bg) * o_ab;
                let rest = hk - ab - l;
                all.push([ax2 * l, -(b_a * h + x.h * last + x.k * b_ab1 * l), b_a * k + x.k * last - x.h * b_ab1 * l,
                    c_2ab * (x.q * rest - ag), c_2ab * (x.p * rest - bg), -ax2 * a + b_ab1 * (x.h * h + x.k * k) + last + to_longitude * value]);
            }
        }
        all[0] = std::array::from_fn(|i| all[1][i] * x.k / 2.0 + all[2][i] * x.h / 2.0);
        all
    }

    /// Fourier coefficients by the eccentric longitude: for each j those of the cosine and the sine, and of each the value and the derivatives with respect to a, k, h, alpha, beta
    /// and gamma. Then those of the derivative with respect to the mean longitude.
    #[allow(clippy::type_complexity)]
    fn fourier<T: Term>(&mut self, x: &Auxiliary<T>, c: &Context<T>, q: &[Vec<T>]) -> (Vec<[[T; 7]; 2]>, Vec<[T; 2]>) {
        let last = self.powers + 1;
        let ratio = ratios(x.a / c.r, self.powers);
        let w = Eccentric::new(x, c, 2 * last);
        let (kh, ab) = (Powers::new(x.k, x.h, last + SHORT_POWERS), Powers::new(c.alpha, c.beta, SHORT_POWERS));
        let (mut all, mut by_longitude) = (vec![[[T::ZERO; 7]; 2]; last + 1], vec![[T::ZERO; 2]; last + 1]);
        for j in 1..=last {
            for s in 0..=SHORT_POWERS {
                let (ji, si) = (j as i32, s as i32);
                // A and D, B and E
                let sign = if j < s { -1.0 } else { 1.0 };
                let near = |[ca, sa]: [T; 2], [ck, sk]: [T; 2]| [ca * sk * sign + sa * ck, ca * ck - sa * sk * sign];
                let far = |[ca, sa]: [T; 2], [ck, sk]: [T; 2]| [ca * sk - sa * ck, ca * ck + sa * sk];
                let all_of = |f: &dyn Fn([T; 2], [T; 2]) -> [T; 2], i: i32| [f(ab.get(si), kh.get(i)), f(ab.get(si), kh.by_k(i)), f(ab.get(si), kh.by_h(i)), f(ab.by_k(si), kh.get(i)), f(ab.by_h(si), kh.get(i))];
                let (near, far) = (all_of(&near, (ji - si).abs()), all_of(&far, ji + si));
                for n in (s..=self.powers).step_by(2).filter(|&n| n >= 2 && n + 1 >= j) {
                    let c0 = ratio[n] * if s == 0 { 1.0 } else { 2.0 } * self.v[n][s] * c.size;
                    let g = c0 * q[n][s];
                    let (by_a, by_gamma) = (g * n as f64 / x.a, c0 * if n == s { T::ZERO } else { q[n][s + 1] });
                    let (plus, minus) = (w.get(&mut self.jacobi, ji, si, n as i32 + 1), w.get(&mut self.jacobi, -ji, si, n as i32 + 1));
                    for p in 0..2 {
                        let whole = plus[0] * near[0][p] + minus[0] * far[0][p];
                        let whole = if p == 0 { -whole } else { whole };
                        let g_p = if p == 0 { -g } else { g };
                        let slope = |i: usize| plus[i] * near[0][p] + plus[0] * near[i][p] + minus[i] * far[0][p] + minus[0] * far[i][p];
                        let terms = [g * whole, by_a * whole, g_p * slope(1), g_p * slope(2), g_p * (plus[0] * near[3][p] + minus[0] * far[3][p]),
                            g_p * (plus[0] * near[4][p] + minus[0] * far[4][p]), by_gamma * whole];
                        for (sum, t) in all[j][p].iter_mut().zip(terms) { *sum = *sum + t; }
                    }
                    if n >= j && j < last {
                        let (plus, minus) = (w.get(&mut self.jacobi, ji, si, n as i32)[0], w.get(&mut self.jacobi, -ji, si, n as i32)[0]);
                        by_longitude[j][0] = by_longitude[j][0] + g * (plus * near[0][1] + minus * far[0][1]);
                        by_longitude[j][1] = by_longitude[j][1] + g * (plus * near[0][0] + minus * far[0][0]);
                    }
                }
            }
            for part in &mut all[j] { for x in part { *x = *x / j as f64; } }
        }
        (all, by_longitude)
    }
}

struct Potential<T> { value: T, a: T, k: T, h: T, alpha: T, beta: T, gamma: T }

struct Context<T> { big_a: T, r: T,
    /// Direction of the body in the equinoctial frame.
    alpha: T, beta: T, gamma: T,
    /// Coefficient of the body over its distance.
    size: T, h_chi3: T, k_chi3: T, m2a_a: T, b_a: T, o_ab: T, c_2ab: T, b_ab1: T, chi: T }

/// The functions W of (j, s, n), with the powers of 1 - c^2, 1 + c^2 and b that they need.
struct Eccentric<T> { c: T, chi: T, by_k: Slopes<T>, by_h: Slopes<T>, less: Vec<T>, more: Vec<T>, b: Vec<T> }

/// Derivatives of b, c and chi with respect to k or h.
struct Slopes<T> { b: T, c: T, chi: T }

impl<T: Term> Context<T> {
    fn new(x: &Auxiliary<T>, gm: f64, mu: f64, body: Vector3) -> Self {
        let big_a = (x.a * mu).sqrt();
        let (r, direction) = (T::constant(body.norm()), Triple::from(body.normalize()));
        let chi = x.b.inverse();
        let chi3 = chi * (chi * chi);
        let (b_a, o_ab) = (x.b / big_a, (big_a * x.b).inverse());
        Self { big_a, r, alpha: direction.dot(x.f), beta: direction.dot(x.g), gamma: direction.dot(x.w), size: T::either(|| r.under(gm), || (r / T::constant(gm)).inverse()), h_chi3: x.h * chi3, k_chi3: x.k * chi3,
            m2a_a: x.a * -2.0 / big_a, b_a, o_ab, c_2ab: -x.c * o_ab / 2.0, b_ab1: b_a / (x.b + T::ONE), chi }
    }
}

impl<T: Term> Eccentric<T> {
    fn new(x: &Auxiliary<T>, context: &Context<T>, last: usize) -> Self {
        let b = (x.b + T::ONE).inverse();
        let c = x.e * b;
        let by = |own: T, circular: T| {
            let by_b = own * (b * b * context.chi);
            Slopes { b: by_b, c: x.e * by_b + if x.e.value() == 0.0 { circular } else { b * own / x.e }, chi: own * (context.chi * (context.chi * context.chi)) }
        };
        let powers = |base: T| (0..last).fold(vec![T::ONE], |mut all, i| { all.push(all[i] * base); all });
        Self { c, chi: context.chi, by_k: by(x.k, T::ZERO), by_h: by(x.h, b), less: powers(T::ONE - c * c), more: powers(c * c + T::ONE), b: powers(b) }
    }

    /// Value and derivatives with respect to k and h.
    fn get(&self, jacobi: &mut HashMap<[i32; 3], Polynomial>, j: i32, s: i32, n: i32) -> [T; 3] {
        let (minus, plus) = ((j - s).abs(), (j + s).abs());
        let factor = if s.abs() > j.abs() { factorial(n + s) / factorial(n + j) * (factorial(n - s) / factorial(n - j)) } else { 1.0 };
        let l = n - s.abs().max(j.abs());
        let sign = if minus % 2 != 0 { -1.0 } else { 1.0 };
        let c1 = self.less[l as usize] / self.more[n as usize];
        let c2 = self.b[minus as usize] * sign;
        let polynomial = jacobi.entry([l, minus, plus]).or_insert_with(|| coefficients::jacobi(l, minus, plus).unwrap_or(Polynomial::constant(f64::NAN)));
        let (value, slope) = value_and_slope(polynomial, self.chi);
        let over = |x: T, i: i32| T::either(|| x.under(i as f64), || x.inverse() * i as f64);
        let c1_by_c = -c1 * 2.0 * self.c * (over(self.more[1], n) + over(self.less[1], l));
        let c2_by_b = if minus == 0 { T::ZERO } else { self.b[minus as usize - 1] * (sign * minus as f64) };
        let (t1, t2, t3) = (c1 * factor * c2, c1 * factor * value, c2 * factor * value);
        let [by_k, by_h] = [&self.by_k, &self.by_h].map(|by| c1_by_c * by.c * t3 + c2_by_b * by.b * t2 + slope * by.chi * t1);
        [t1 * value, by_k, by_h]
    }
}

/// The highest powers of the ratio of distances and of the eccentricity that count.
fn truncation(gm: f64, x: &Auxiliary, r: f64) -> (usize, usize) {
    let fact = |n: usize| (1..=n).fold(1.0, |f, i| i as f64 * f);
    let chi = 1.0 / x.b;
    let ratio = x.a / r;
    let tolerance = if ratio > 0.3 || ratio > 0.15 && x.e > 0.25 { 1e-1 } else { 1.9e-6 };
    let (e, half) = (f64::max(0.0025, 0.5 * x.e), 0.5 * chi * chi);
    let (mut e_power, mut chi_power) = (vec![1.0], vec![chi]);
    for i in 1..MAX_POWER {
        e_power.push(e_power[i - 1] * e);
        chi_power.push(chi_power[i - 1] * half);
    }
    let factor = ratio / (2.0 * chi * chi);
    let mut size = factor * factor * gm / (chi * r);
    let (mut powers, mut e_powers) = (2, 0);
    let (mut n, mut m, mut half) = (2, 2, 0);
    while n < MAX_POWER {
        let term = size * (fact(n + m) / (fact(half) * fact(half + m))) * (fact(n + m + 1) / (fact(m) * fact(n + 1))) * (fact(n - m + 1) / fact(n + 1))
            * e_power[m] * hansen_bound(chi * chi, chi_power[m], n as i32 + 2, m as i32);
        if term >= tolerance {
            (powers, e_powers) = (n, e_powers.max(m));
            size *= factor;
            (n, m) = (n + 1, m + 1);
        } else if m >= 2 {
            m -= 2;
            half += 1;
        } else if m == 1 {
            size *= factor;
            (n, m, half) = (n + 1, 0, half + 1);
        } else { break; }
    }
    (powers, e_powers.min(powers))
}
