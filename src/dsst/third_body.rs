//! Attraction of the Moon or the Sun, as `DSSTThirdBody`.
use super::coefficients::{g_h, hansen_bound, q, v};
use super::zonal::ratios;
use super::{hansen, Auxiliary, Elements};
use crate::math::Vector3;

/// Highest power of the ratio of distances that Orekit has.
const MAX_POWER: usize = 22;

/// For orbits of about the size and shape of the first one, which decide how many terms count.
pub struct ThirdBody { gm: f64, powers: usize, e_powers: usize, v: Vec<Vec<f64>>, hansen: Vec<hansen::ThirdBody> }

impl ThirdBody {
    /// `body` is where the body is in the frame of the orbit at the start.
    pub fn new(gm: f64, first: &Auxiliary, body: Vector3) -> Self {
        let (powers, e_powers) = truncation(gm, first, body.norm());
        Self { gm, powers, e_powers, v: v(MAX_POWER), hansen: (0..=e_powers).map(|s| hansen::ThirdBody::new(MAX_POWER as i32, s as i32)).collect() }
    }

    pub fn rates(&self, x: &Auxiliary, mu: f64, body: Vector3) -> Elements {
        let big_a = (mu * x.a).sqrt();
        let (r, direction) = (body.norm(), body.normalize());
        let (alpha, beta, gamma) = (direction.dot(x.f), direction.dot(x.g), direction.dot(x.w));
        let chi = 1.0 / x.b;
        let chi3 = chi * (chi * chi);
        let (b_a, o_ab) = (x.b / big_a, 1.0 / (big_a * x.b));
        let c_2ab = -x.c * o_ab / 2.0;

        let gs = g_h([x.k, x.h], [alpha, beta], self.e_powers);
        let q = q(gamma, self.powers, self.e_powers.max(4));
        let ratio = ratios(x.a / r, self.powers);
        let (mut ua, mut uk, mut uh, mut ual, mut ube, mut uga) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for s in 0..=self.e_powers {
            let hansen = self.hansen[s].at(x.b);
            let g = gs[s][0];
            let (mut by_h, mut by_k, mut by_alpha, mut by_beta) = (0.0, 0.0, 0.0, 0.0);
            if s > 0 {
                let [g, h] = gs[s - 1].map(|x| s as f64 * x);
                by_h = beta * g - alpha * h;
                by_k = alpha * g + beta * h;
                by_alpha = x.k * g - x.h * h;
                by_beta = x.h * g + x.k * h;
            }
            let twice = if s == 0 { 1.0 } else { 2.0 };
            for n in (s..=self.powers).step_by(2).filter(|&n| n >= 2) {
                let (kns, slope) = hansen.get(n as i32);
                let c0 = twice * ratio[n] * self.v[n][s];
                let c1 = c0 * q[n][s];
                let c2 = c1 * kns;
                let next = if n == s { 0.0 } else { q[n][s + 1] };
                ua += c2 * n as f64 * g;
                uh += c1 * (kns * by_h + x.h * chi3 * g * slope);
                uk += c1 * (kns * by_k + x.k * chi3 * g * slope);
                ual += c2 * by_alpha;
                ube += c2 * by_beta;
                uga += c0 * kns * next * g;
            }
        }
        let size = self.gm / r;
        let (ua, uk, uh, ual, ube, uga) = (ua * size / x.a, uk * size, uh * size, ual * size, ube * size, uga * size);

        let ag = alpha * uga - gamma * ual;
        let bg = beta * uga - gamma * ube;
        let last = (x.p * ag - x.q * bg) * o_ab;
        [0.0, -b_a * uh - x.h * last, b_a * uk + x.k * last, c_2ab * ag, c_2ab * bg,
            -2.0 * x.a / big_a * ua + b_a / (1.0 + x.b) * (x.h * uh + x.k * uk) + last]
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
