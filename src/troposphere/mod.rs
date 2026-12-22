//! Delay of signals in the troposphere: zenith and slant delays, mapping functions and the weather they need.
mod delays;
mod gpt;
mod mapping;
mod tables;
mod vienna;
mod weather;
pub use delays::{slant, MendesPavlis, Model};
pub use gpt::{pressure_temperature, Climate, Gpt, Seasonal};
pub use mapping::{Mapping, Site};
pub use vienna::ViennaGrid;
pub use weather::{Humidity, Weather};

use crate::math::fast::{pow, powi};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::sync::LazyLock;

/// Delays as distances (m): hydrostatic and wet, at zenith and along the line of sight.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Delay { pub zenith: [f64; 2], pub slant: [f64; 2] }

/// Days since noon of the last day of the previous year.
pub fn day_of_year(utc: &Utc, date: Epoch) -> f64 {
    let year = Scale::Utc(utc).to_date_time(date).date.year;
    let eve = DateTime { date: Date { year: year - 1, month: 12, day: 31 }, hour: 12, minute: 0, second: TimeOffset::ZERO };
    date.since(Scale::Utc(utc).to_epoch(&eve)) / JULIAN_DAY
}

/// Fields of a line, separated by blanks.
fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// A plain number, unlike `parse`, which also takes "inf" and "nan".
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|_| s.bytes().all(|c| matches!(c, b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E'))) }

/// Line `k` from `x[i]` to `x[i + 1]`; the first and last go on outside.
fn interval(x: &[f64], v: f64) -> usize { x.partition_point(|&k| k <= v).clamp(1, x.len() - 1) - 1 }

fn linear(x: &[f64], y: &[f64], v: f64) -> f64 {
    let i = interval(x, v);
    (v - x[i]) * ((y[i + 1] - y[i]) / (x[i + 1] - x[i])) + y[i]
}

/// Between two values of x and two of y; `z` is z(x0, y0), z(x0, y1), z(x1, y0), z(x1, y1).
fn bilinear([x0, x1]: [f64; 2], [y0, y1]: [f64; 2], [z00, z01, z10, z11]: [f64; 4], x: f64, y: f64) -> f64 {
    let (dx0, dx1, dy0, dy1) = (x - x0, x1 - x, y - y0, y1 - y);
    (dx0 * (dy0 * z11 + dy1 * z10) + dx1 * (dy0 * z01 + dy1 * z00)) / ((x1 - x0) * (y1 - y0))
}

/// Largest degree of a spherical harmonic here.
const DEGREE: usize = 12;

/// Factors of the powers of t in the Legendre functions, by degree, order and number of the term.
static LEGENDRE: LazyLock<[[[f64; DEGREE / 2 + 1]; DEGREE + 1]; DEGREE + 1]> = LazyLock::new(|| {
    // the reference computes factorials beyond 20 with logarithms
    let factorial = |n: usize| match n { 22 => FACTORIAL_22, 24 => FACTORIAL_24, _ => (1..=n as u64).product::<u64>() as f64 };
    let mut all = [[[0.0; DEGREE / 2 + 1]; DEGREE + 1]; DEGREE + 1];
    for n in 0..=DEGREE {
        for m in 0..=n {
            for k in 0..=(n - m) / 2 {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                all[n][m][k] = sign * factorial(2 * n - 2 * k) / (factorial(k) * factorial(n - k) * factorial(n - m - 2 * k));
            }
        }
    }
    all
});
const FACTORIAL_22: f64 = 1.1240007277776115E21;
const FACTORIAL_24: f64 = 6.20448401733248E23;

/// Legendre functions by degree and order, both below `N`.
fn legendre<const N: usize>(t: f64) -> [[f64; N]; N] {
    let powers: [f64; N] = std::array::from_fn(|k| powi(t, k as i64));
    let cosines: [f64; N] = std::array::from_fn(|m| pow(1.0 - t * t, 0.5 * m as f64));
    let mut p = [[0.0; N]; N];
    for (n, (p, factors)) in p.iter_mut().zip(&*LEGENDRE).enumerate() {
        let half = powi(2.0, -(n as i64));
        for (m, (p, factors)) in p.iter_mut().zip(factors).enumerate().take(n + 1) {
            let sum = (0..=(n - m) / 2).fold(0.0, |sum, k| sum + factors[k] * powers[n - m - 2 * k]);
            *p = half * cosines[m] * sum;
        }
    }
    p
}
