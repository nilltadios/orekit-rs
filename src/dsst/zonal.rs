//! Zonal harmonics, as `DSSTZonal`.
use super::coefficients::{factorial, g_h, hansen_bound, inclination_bound, q, v};
use super::{hansen, Auxiliary, Context, Elements, Harmonics};
use crate::math::fast::hypot;
use crate::math::Vector3;

/// For orbits whose eccentricity is about that of the first one, which decides how many terms count.
pub struct Zonal<'a> { field: &'a Harmonics, v: Vec<Vec<f64>>, powers: usize, hansen: Vec<hansen::Zonal> }

/// The averaged potential and its derivatives.
struct Potential { a: f64, k: f64, h: f64, alpha: f64, beta: f64, gamma: f64 }

impl<'a> Zonal<'a> {
    /// `pole` is the axis of the Earth in the frame of the orbit.
    pub fn new(field: &'a Harmonics, first: &Auxiliary, mu: f64, pole: Vector3) -> Self {
        let powers = powers(field, first, &Context::new(first, mu, field.radius, pole), mu);
        Self { field, v: v(field.degree + 1), powers, hansen: (0..=powers).map(|s| hansen::Zonal::new(field.degree as i32, s as i32)).collect() }
    }

    pub fn rates(&self, x: &Auxiliary, mu: f64, pole: Vector3) -> Elements {
        let c = Context::new(x, mu, self.field.radius, pole);
        let u = self.potential(x, &c);
        let ag = c.alpha * u.gamma - c.gamma * u.alpha;
        let bg = c.beta * u.gamma - c.gamma * u.beta;
        let last = (x.p * ag - x.q * bg) * c.o_ab;
        [0.0, -c.b_a * u.h - x.h * last, c.b_a * u.k + x.k * last, -c.c_2ab * ag, -c.c_2ab * bg,
            -c.ax2_a * u.a + c.b_ab1 * (x.h * u.h + x.k * u.k) + last]
    }

    fn potential(&self, x: &Auxiliary, c: &Context) -> Potential {
        let degree = self.field.degree;
        let chi3 = c.chi * c.chi2;
        let gs = g_h([x.k, x.h], [c.alpha, c.beta], self.powers);
        let q = q(c.gamma, degree, self.powers);
        let ratio = ratios(c.r_a, degree);
        let mut u = Potential { a: 0.0, k: 0.0, h: 0.0, alpha: 0.0, beta: 0.0, gamma: 0.0 };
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
                u.a += c2 * g * (n + 1) as f64;
                u.k += c1 * (kns * by_k + x.k * chi3 * g * slope);
                u.h += c1 * (kns * by_h + x.h * chi3 * g * slope);
                u.alpha += c2 * by_alpha;
                u.beta += c2 * by_beta;
                u.gamma += c0 * kns * q[n][s + 1] * g;
            }
        }
        Potential { a: u.a * c.mu_a / x.a, k: u.k * -c.mu_a, h: u.h * -c.mu_a, alpha: u.alpha * -c.mu_a, beta: u.beta * -c.mu_a, gamma: u.gamma * -c.mu_a }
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
