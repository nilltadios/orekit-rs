//! Tides of the solid Earth: its deformation by the Sun and the Moon and by the motion of the pole.
use super::tables::{ANNUAL_POLE, LOVE, PERMANENT_TIDE, SOLID, SOLID_1996};
use super::{pole_wobble, ARC_SECOND};
use crate::bodies::Center;
use crate::errors::Error;
use crate::frames::poisson::{Arguments, Series};
use crate::frames::{Conventions, EopValues};
use crate::math::hermite::Hermite;
use crate::math::Vector3;
use crate::time::{Epoch, TimeOffset, JULIAN_YEAR};
use crate::propagation::Gravity;

type Table = [[f64; 5]; 5];

/// How a body yields to tides: Love numbers by degree and order, as real and imaginary part and, for degree 2, the effect on degree 4.
#[derive(Clone, Debug)]
pub struct Love { size: usize, numbers: [[[f64; 3]; 5]; 5] }

impl Love {
    /// Those of the IERS conventions.
    fn iers() -> Self {
        let mut numbers = [[[0.0; 3]; 5]; 5];
        for (row, love) in numbers[2..].iter_mut().zip(&LOVE) { row[..4].copy_from_slice(love); }
        Self { size: 4, numbers }
    }

    /// From rows for the degrees from 0 up, each with the orders from 0 to the degree. Orekit takes 2 to 5 of them; those for the degrees 0 and 1 have no effect.
    pub fn new(rows: &[&[[f64; 3]]]) -> Result<Self, Error> {
        if !(2..=5).contains(&rows.len()) || rows.iter().enumerate().any(|(n, row)| row.len() != n + 1) { return Err(Error::unchecked("Love numbers for other degrees and orders than the tides have")); }
        let mut love = Self { size: rows.len(), numbers: [[[0.0; 3]; 5]; 5] };
        for (to, row) in love.numbers.iter_mut().zip(rows) { to[..row.len()].copy_from_slice(row); }
        Ok(love)
    }
}

/// What the IERS conventions add to the tides by Love numbers.
#[derive(Clone, Debug)]
struct Iers { conventions: Conventions, /// Taken off C20, because the main gravity field has it already.
    permanent: f64, pole: bool }

impl Iers {
    fn series(&self) -> &'static Series<5> {
        if self.conventions == Conventions::Iers1996 { &SOLID_1996 } else { &SOLID }
    }

    /// Changes of C21 and S21 by the motion of the pole.
    fn pole_tide(&self, date: Epoch, e: &EopValues) -> [f64; 2] {
        const FACTOR: f64 = -1.333e-9 / ARC_SECOND;
        match self.conventions {
            Conventions::Iers1996 => {
                const FACTOR: f64 = -1.348e-9 / ARC_SECOND;
                [FACTOR * (e.x + 0.0112 * e.y), FACTOR * (0.0112 * e.x - e.y)]
            }
            Conventions::Iers2003 => {
                let Some([x, y]) = mean_pole_2003(date) else { return [0.0; 2] };
                let (m1, m2) = (e.x - x, y - e.y);
                // these signs are thought to be wrong, but Orekit keeps them as published
                [FACTOR * (m1 - 0.0115 * m2), FACTOR * (m2 + 0.0115 * m1)]
            }
            Conventions::Iers2010 => {
                let [m1, m2] = pole_wobble(date, e);
                [FACTOR * (m1 + 0.0115 * m2), FACTOR * (m2 - 0.0115 * m1)]
            }
        }
    }
}

/// Coordinates of the mean pole (rad) in the 2003 conventions, from 1900 on: interpolated between the values given for some years, and then linear.
fn mean_pole_2003(date: Epoch) -> Option<[f64; 2]> {
    let of = |&(seconds, attos, _, _): &(i64, i64, f64, f64)| Epoch(TimeOffset { seconds, attos });
    if date <= of(&ANNUAL_POLE[0]) { return None; }
    if date > of(&ANNUAL_POLE[ANNUAL_POLE.len() - 1]) {
        let t = date.since(Epoch::J2000);
        return Some([0.054 * ARC_SECOND + t * (0.00083 * ARC_SECOND / JULIAN_YEAR), 0.357 * ARC_SECOND + t * (0.00395 * ARC_SECOND / JULIAN_YEAR)]);
    }
    let i = (ANNUAL_POLE.partition_point(|p| of(p) <= date) - 1).min(ANNUAL_POLE.len() - 2);
    let mut table = Hermite::<2, 2>::new();
    for p in &ANNUAL_POLE[i..i + 2] { table.add(of(p).since(date), &[[p.2, p.3]]); }
    Some(table.at(0.0))
}

/// Changes of the gravity field up to degree and order 4.
#[derive(Clone, Debug)]
pub struct SolidTides {
    pub(crate) field: Gravity,
    /// The central attraction to which that of the bodies is compared.
    own: f64,
    love: Love,
    iers: Option<Iers>,
    /// The bodies that raise the tides, in the order in which Orekit adds them.
    pub(super) raised_by: Vec<Center>,
    /// Factors of the recursion for Legendre functions, by degree and order; the last ones by order.
    a: Table, b: Table, d: [f64; 5],
}

impl SolidTides {
    pub const TERMS: usize = 12;

    /// `ae` and `mu` are those of the main gravity field, and `zero_tide` tells whether it contains the permanent tide.
    /// `pole` adds the solid Earth pole tide. The Sun and the Moon raise these tides.
    pub fn new(ae: f64, mu: f64, zero_tide: bool, pole: bool) -> Self { Self::iers(ae, mu, zero_tide, pole, Conventions::Iers2010, vec![Center::Sun, Center::Moon]) }

    /// The same by other conventions, raised by other bodies.
    pub fn iers(ae: f64, mu: f64, zero_tide: bool, pole: bool, conventions: Conventions, raised_by: Vec<Center>) -> Self {
        Self { iers: Some(Iers { conventions, permanent: if zero_tide { PERMANENT_TIDE } else { 0.0 }, pole }), ..Self::with_love_numbers(ae, mu, Love::iers(), raised_by) }
    }

    /// Tides by Love numbers alone, for the Earth or any other body.
    pub fn with_love_numbers(ae: f64, mu: f64, love: Love, raised_by: Vec<Center>) -> Self {
        let table = |f: &dyn Fn(f64, f64) -> f64| std::array::from_fn(|n| std::array::from_fn(|m| if m < n { f(n as f64, m as f64) } else { 0.0 }));
        Self {
            field: Gravity::without_coefficients(4, 4, ae, mu), own: mu, love, iers: None, raised_by,
            a: table(&|n, m| ((2.0 * n - 1.0) * (2.0 * n + 1.0) / ((n - m) * (n + m))).sqrt()),
            b: table(&|n, m| ((2.0 * n + 1.0) * (n + m - 1.0) * (n - m - 1.0) / ((n - m) * (n + m) * (2.0 * n - 3.0))).sqrt()),
            d: std::array::from_fn(|m| ((2 * m + 1) as f64 / (2.0 * m as f64)).sqrt()),
        }
    }

    /// The same rise of the tides, but another central attraction for what they do to a satellite, as when Orekit's parameter of that changes.
    pub(crate) fn attracting(&self, mu: f64) -> Self {
        let mut new = self.clone();
        new.field.mu = mu;
        new
    }
    pub(crate) fn mu(&self) -> f64 { self.field.mu }

    /// The conventions that ask for the arguments of nutation.
    pub(super) fn conventions(&self) -> Option<Conventions> { self.iers.as_ref().map(|i| i.conventions) }

    /// Normalized Legendre functions up to the orders of the Love numbers for the cosine `t` and sine `u` of the polar angle.
    fn legendre(&self, t: f64, u: f64) -> Table {
        let (a, b) = (&self.a, &self.b);
        let mut p = [[0.0; 5]; 5];
        p[0][0] = 1.0;
        p[1][0] = a[1][0] * t;
        p[1][1] = 3f64.sqrt() * u;
        for m in 2..self.love.size {
            p[m][m - 1] = a[m][m - 1] * t * p[m - 1][m - 1];
            p[m][m] = self.d[m] * u * p[m - 1][m - 1];
        }
        for m in 0..self.love.size {
            for n in m + 2..5 { p[n][m] = a[n][m] * t * p[n - 1][m] - b[n][m] * p[n - 2][m]; }
        }
        p
    }

    /// Adds the tide raised by one body, given its position in the frame of this one and gravitational coefficient (equations 6.6 and 6.7).
    fn raise(&self, position: Vector3, gm: f64, c: &mut Table, s: &mut Table) {
        let Vector3 { x, y, z } = position;
        let r = (x * x + y * y + z * z).sqrt();
        let rho = (x * x + y * y).sqrt();
        let p = self.legendre(z / r, rho / r);
        let (cos, sin) = (x / rho, y / rho);
        let ratio = self.field.ae / r;
        let mut start = gm / self.own;
        let (mut cos_m, mut sin_m) = (1.0, 0.0);
        for m in 0..self.love.size {
            let mut power = start;
            for n in m..self.love.size {
                power *= ratio;
                if n < 2 { continue; }
                let k = power / (2 * n + 1) as f64 * p[n][m];
                let (k_cos, k_sin) = (k * cos_m, k * sin_m);
                let [real, imaginary, plus] = self.love.numbers[n][m];
                c[n][m] += real * k_cos + imaginary * k_sin;
                s[n][m] += real * k_sin - imaginary * k_cos;
                if n == 2 {
                    c[4][m] += plus * k_cos;
                    s[4][m] += plus * k_sin;
                }
            }
            (cos_m, sin_m) = (cos_m * cos - sin_m * sin, sin_m * cos + cos_m * sin);
            start *= ratio;
        }
    }

    /// Coefficients for the bodies (position in the frame of this one and gravitational coefficient) that raise the tides.
    pub(super) fn coefficients(&self, bodies: impl Iterator<Item = (Vector3, f64)>, arguments: &Arguments, date: Epoch, e: &EopValues) -> [[f64; 2]; Self::TERMS] {
        let (mut c, mut s) = ([[0.0; 5]; 5], [[0.0; 5]; 5]);
        for (position, gm) in bodies { self.raise(position, gm, &mut c, &mut s); }
        if let Some(iers) = &self.iers {
            let [c20, c21, s21, c22, s22] = iers.series().value(arguments);
            c[2][0] += c20;
            c[2][1] += c21;
            s[2][1] += s21;
            c[2][2] += c22;
            s[2][2] += s22;
            c[2][0] -= iers.permanent;
            if iers.pole {
                let [c21, s21] = iers.pole_tide(date, e);
                c[2][1] += c21;
                s[2][1] += s21;
            }
        }
        let mut out = [[0.0; 2]; Self::TERMS];
        for (o, (n, m)) in out.iter_mut().zip(self.field.terms()) { *o = [c[n][m], s[n][m]]; }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_mean_pole_of_2003_goes_from_year_to_year() {
        let year = |y: i64| Epoch::J2000.shifted((y - 2000) as f64 * JULIAN_YEAR);
        assert_eq!(mean_pole_2003(year(1899)), None);
        for y in 1901..2020 {
            let [a, b] = [y, y + 1].map(|y| mean_pole_2003(year(y)).unwrap());
            assert!((a[0] - b[0]).abs() < 0.06 * ARC_SECOND && (a[1] - b[1]).abs() < 0.06 * ARC_SECOND, "{y}");
        }
    }

    #[test]
    fn love_numbers_need_a_triangle_of_two_to_five_degrees() {
        let rows: [&[[f64; 3]]; 6] = [&[[0.0; 3]; 1], &[[0.0; 3]; 2], &[[0.0; 3]; 3], &[[0.0; 3]; 4], &[[0.0; 3]; 5], &[[0.0; 3]; 6]];
        for n in 0..=6 { assert_eq!(Love::new(&rows[..n]).is_ok(), (2..=5).contains(&n)); }
        assert!(Love::new(&[rows[0], rows[2]]).is_err());
    }
}
